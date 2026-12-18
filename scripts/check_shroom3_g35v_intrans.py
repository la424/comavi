#!/usr/bin/env python3
"""Pre-registered falsifiable SHROOM3 G35V in-trans phasing test (Workstream 3A).

Scans the entire available SHROOM3 locus in Trio GB-F0048 (GB-0079 proband, GB-0080 maternal
carrier, GB-0098 father) from Wave 1 PLINK/ANNOVAR archives (strictly read-only on inputs),
phases every non-reference proband variant by Mendelian inheritance, and saves the complete
de-identified phasing readout to:
    reference_outputs/chd_wave1_g35v_intrans_phasing_v12.csv

Note on Wave 1 PLINK extract scope:
  - Per-sample DP/GQ/AB and SV/CNV calls are not retained in PLINK .pvar/.recodes.raw exports
    (site-level QUAL, DP, QD, FS, MQ from .pvar are reported; per-sample DP/AB and SV/CNV
    are explicitly marked UNAVAILABLE_IN_WAVE1_PLINK_EXTRACT for Wave 2 CRAM/VCF follow-up).
  - Exact covered genomic span of SHROOM3.chr4.pvar is reported transparently.
"""
from __future__ import annotations

import argparse
import csv
import math
import re
import tarfile
from pathlib import Path
from typing import Any

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RO_DIR = REPO / "reference_outputs"
DEFAULT_V2A = Path.home() / "Downloads" / "Luke_GENES_v2A.tar.gz"
DEFAULT_GT = Path.home() / "Downloads" / "Luke_GENES_genesGT.tar.gz"

# Verified Trio GB-F0048 participants (already authorized GB-* IDs in Paper 2 Table 2; zero PHI)
TRIO_DEFAULT = {
    "family_id": "GB-F0048",
    "proband_id": "GB-0079",
    "mother_id": "GB-0080",
    "father_id": "GB-0098",
}
G35V_POS = 76436156  # chr4:76436156 G>T (NM_020859.4:p.Gly35Val)


def _parse_info(info_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for tok in info_str.split(";"):
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = v
    return out


def _alt_dosage(raw_val: str, counted_allele: str, ref: str, alt: str) -> int | None:
    """Convert PLINK --recode A allele count into ALT allele dosage (0=hom_ref, 1=het, 2=hom_alt)."""
    s = raw_val.strip()
    if s in ("", "NA", "-9", "."):
        return None
    try:
        cnt = int(float(s))
    except ValueError:
        return None
    if counted_allele == ref:
        return 2 - cnt
    if counted_allele == alt:
        return cnt
    return None


def _gt_str(dosage: int | None) -> str:
    if dosage is None:
        return "./."
    return {0: "0/0", 1: "0/1", 2: "1/1"}.get(dosage, "./.")


def phase_mendelian(prob_alt: int | None, mat_alt: int | None, pat_alt: int | None) -> str:
    """Phase a proband non-reference allele relative to maternal SHROOM3 G35V.

    Returns one of:
      - 'paternal_in_trans'
      - 'maternal_in_cis'
      - 'both_parents_transmitted_hom_alt'
      - 'ambiguous_both_parents_het'
      - 'candidate_de_novo'
      - 'mendelian_inconsistent_or_missing'
    """
    if prob_alt is None or prob_alt == 0:
        return "proband_ref_or_missing"
    if mat_alt is None or pat_alt is None:
        return "mendelian_inconsistent_or_missing"
    if prob_alt == 2:
        if mat_alt >= 1 and pat_alt >= 1:
            return "both_parents_transmitted_hom_alt"
        return "mendelian_inconsistent_or_missing"
    # prob_alt == 1 (heterozygous)
    if mat_alt == 0 and pat_alt == 0:
        return "candidate_de_novo"
    if pat_alt >= 1 and mat_alt == 0:
        return "paternal_in_trans"
    if mat_alt >= 1 and pat_alt == 0:
        return "maternal_in_cis"
    if mat_alt == 2 and pat_alt == 2:
        return "mendelian_inconsistent_or_missing"
    if mat_alt == 2 and pat_alt == 1:
        return "maternal_in_cis"  # mother must transmit ALT (mat=2) and proband is het -> father transmitted REF
    if pat_alt == 2 and mat_alt == 1:
        return "paternal_in_trans"  # father must transmit ALT (pat=2) and proband is het -> mother transmitted REF
    return "ambiguous_both_parents_het"


def _parse_float(s: str) -> float:
    s = (s or "").strip()
    if s in ("", ".", "NA", "nan"):
        return math.nan
    try:
        return float(s)
    except ValueError:
        return math.nan


def run_wave1_phasing(
    v2a_tar: Path,
    gt_tar: Path,
    proband_id: str,
    mother_id: str,
    father_id: str,
    family_id: str,
) -> tuple[pd.DataFrame, dict[str, Any]]:
    # 1. Load SHROOM3.chr4.pvar and SHROOM3.chr4.tab from Luke_GENES_v2A.tar.gz
    pvar_by_key: dict[tuple[int, str, str], dict[str, Any]] = {}
    tab_by_key: dict[tuple[int, str, str], dict[str, str]] = {}
    pvar_positions: list[int] = []

    with tarfile.open(v2a_tar) as tf:
        pvar_lines = tf.extractfile("SHROOM3.chr4.pvar").read().decode("utf-8", "replace").splitlines()
        for ln in pvar_lines:
            if ln.startswith("#"):
                continue
            parts = ln.split("\t")
            pos = int(parts[1])
            ref, alt = parts[3].upper(), parts[4].upper()
            qual = _parse_float(parts[5])
            info = _parse_info(parts[6]) if len(parts) > 6 else {}
            pvar_positions.append(pos)
            pvar_by_key[(pos, ref, alt)] = {
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "qual": qual,
                "site_dp": _parse_float(info.get("DP", "")),
                "site_qd": _parse_float(info.get("QD", "")),
                "site_fs": _parse_float(info.get("FS", "")),
                "site_mq": _parse_float(info.get("MQ", "")),
                "cohort_ac": info.get("AC", ""),
                "cohort_an": info.get("AN", ""),
            }

        tab_lines = tf.extractfile("SHROOM3.chr4.tab").read().decode("utf-8", "replace").splitlines()
        tab_hdr = tab_lines[0].split("\t")
        tci = {h: i for i, h in enumerate(tab_hdr)}
        for ln in tab_lines[1:]:
            parts = ln.split("\t")
            if len(parts) <= tci["Alt"]:
                continue
            pos = int(parts[tci["Start"]])
            ref = parts[tci["Ref"]].upper()
            alt = parts[tci["Alt"]].upper()
            rec = {h: parts[i] if i < len(parts) else "" for h, i in tci.items()}
            tab_by_key[(pos, ref, alt)] = rec
            # Also index by pos alone for indel coordinate normalization fallback
            tab_by_key.setdefault((pos, "*", "*"), rec)

    # 2. Load SHROOM3.chr4.recodes.raw for Trio members + count G35V carriers across ALL 745 individuals
    trio_gts: dict[str, list[str]] = {}
    g35v_carriers: list[tuple[str, int]] = []
    with tarfile.open(gt_tar) as tf:
        raw_lines = tf.extractfile("SHROOM3.chr4.recodes.raw").read().decode("utf-8", "replace").splitlines()
    raw_hdr = raw_lines[0].split()
    var_cols = raw_hdr[6:]  # FID IID PAT MAT SEX PHENO <var1> <var2> ...

    # Parse column headers: CHR:POS:REF:ALT_COUNTED
    parsed_cols: list[tuple[int, int, str, str, str]] = []
    g35v_col_idx = None
    for idx, col_name in enumerate(var_cols):
        m = re.match(r"^([^:]+):(\d+):([^:]+):([^_]+)_(.+)$", col_name)
        if not m:
            continue
        pos = int(m.group(2))
        ref, alt, counted = m.group(3).upper(), m.group(4).upper(), m.group(5).upper()
        parsed_cols.append((idx, pos, ref, alt, counted))
        if pos == G35V_POS and ref == "G" and alt == "T":
            g35v_col_idx = idx

    assert g35v_col_idx is not None, f"SHROOM3 G35V (chr4:{G35V_POS}:G:T) not found in SHROOM3.chr4.recodes.raw!"

    n_samples = 0
    for ln in raw_lines[1:]:
        parts = ln.split()
        if len(parts) < 7:
            continue
        n_samples += 1
        iid = parts[1]
        gt_vals = parts[6:]
        # Check G35V carrier across entire Wave 1 cohort
        _, _, g_ref, g_alt, g_cnt = [x for x in parsed_cols if x[0] == g35v_col_idx][0]
        d_g35 = _alt_dosage(gt_vals[g35v_col_idx], g_cnt, g_ref, g_alt)
        if d_g35 is not None and d_g35 > 0:
            g35v_carriers.append((iid, d_g35))
        if iid in (proband_id, mother_id, father_id):
            trio_gts[iid] = gt_vals

    for pid in (proband_id, mother_id, father_id):
        assert pid in trio_gts, f"Trio member {pid} not found in SHROOM3.chr4.recodes.raw!"

    # 3. Scan every SHROOM3 variant where proband carries >= 1 ALT allele (plus any father/mother rare functional check)
    rows: list[dict[str, Any]] = []
    for idx, pos, ref, alt, counted in parsed_cols:
        dp_val = _alt_dosage(trio_gts[proband_id][idx], counted, ref, alt)
        dm_val = _alt_dosage(trio_gts[mother_id][idx], counted, ref, alt)
        df_val = _alt_dosage(trio_gts[father_id][idx], counted, ref, alt)
        if dp_val is None or dp_val == 0:
            continue

        phase = phase_mendelian(dp_val, dm_val, df_val)
        pv = pvar_by_key.get((pos, ref, alt), {})
        # Match ANNOVAR tab (exact SNV, or VCF-to-ANNOVAR indel offset: deletion pos+1, insertion pos)
        tb = tab_by_key.get((pos, ref, alt))
        if tb is None and len(ref) > 1 and len(alt) == 1:
            tb = tab_by_key.get((pos + 1, ref[1:], "-"))
        if tb is None and len(alt) > 1 and len(ref) == 1:
            tb = tab_by_key.get((pos, "-", alt[1:]))
        if tb is None:
            tb = tab_by_key.get((pos, "*", "*"), {})

        g_af = _parse_float(tb.get("gnomad41_genome_AF", ""))
        e_af = _parse_float(tb.get("gnomad41_exome_AF", ""))
        g_grpmax = _parse_float(tb.get("gnomad41_genome_AF_grpmax", ""))
        af_vals = [x for x in (g_af, e_af) if not math.isnan(x)]
        gnomad_af = max(af_vals) if af_vals else 0.0
        gnomad_af_known = len(af_vals) > 0

        func = tb.get("Func.refGeneWithVer", "")
        exonic = tb.get("ExonicFunc.refGeneWithVer", "")
        aachange = tb.get("AAChange.refGeneWithVer", "")
        gdetail = tb.get("GeneDetail.refGeneWithVer", "")
        clnsig = tb.get("CLNSIG", "")

        is_functional = any(
            k in (func + " " + exonic).lower()
            for k in ("exonic", "splicing", "utr5", "utr3", "upstream", "nonsynonymous", "stopgain", "frameshift", "nonframeshift")
        )
        rows.append({
            "family_id": family_id,
            "proband_id": proband_id,
            "mother_id": mother_id,
            "father_id": father_id,
            "chrom": "chr4",
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "is_g35v": (pos == G35V_POS and ref == "G" and alt == "T"),
            "proband_gt": _gt_str(dp_val),
            "mother_gt": _gt_str(dm_val),
            "father_gt": _gt_str(df_val),
            "phase_vs_g35v": phase,
            "func_refgene": func,
            "exonic_func": exonic,
            "aa_change": aachange,
            "gene_detail": gdetail,
            "clinvar_sig": clnsig,
            "gnomad41_af_max": round(gnomad_af, 8) if gnomad_af_known else math.nan,
            "gnomad41_genome_af": round(g_af, 8) if not math.isnan(g_af) else math.nan,
            "gnomad41_exome_af": round(e_af, 8) if not math.isnan(e_af) else math.nan,
            "gnomad41_grpmax": round(g_grpmax, 8) if not math.isnan(g_grpmax) else math.nan,
            "is_rare_lt_1pct": (not gnomad_af_known) or (gnomad_af < 0.01),
            "is_functional_or_utr": is_functional,
            "cohort_ac_an": f"{pv.get('cohort_ac', '')}/{pv.get('cohort_an', '')}",
            "site_qual": pv.get("qual", math.nan),
            "site_dp": pv.get("site_dp", math.nan),
            "site_qd": pv.get("site_qd", math.nan),
            "site_fs": pv.get("site_fs", math.nan),
            "sample_dp_ab_status": "UNAVAILABLE_IN_WAVE1_PLINK_EXTRACT",
            "sv_cnv_status": "UNAVAILABLE_IN_WAVE1_PLINK_EXTRACT",
        })

    df = pd.DataFrame(rows).sort_values("pos").reset_index(drop=True)
    meta = {
        "n_wave1_samples_scanned": n_samples,
        "n_pvar_variants": len(pvar_by_key),
        "n_recodes_variants": len(parsed_cols),
        "pvar_span": f"chr4:{min(pvar_positions):,}..{max(pvar_positions):,}",
        "g35v_all_wave1_carriers": g35v_carriers,
        "n_proband_nonref_total": len(df),
        "phase_counts": df["phase_vs_g35v"].value_counts().to_dict(),
    }
    return df, meta


def main() -> int:
    ap = argparse.ArgumentParser(description="Pre-registered SHROOM3 G35V in-trans phasing test.")
    ap.add_argument("--v2a-tar", type=Path, default=DEFAULT_V2A)
    ap.add_argument("--gt-tar", type=Path, default=DEFAULT_GT)
    ap.add_argument("--proband", default=TRIO_DEFAULT["proband_id"])
    ap.add_argument("--mother", default=TRIO_DEFAULT["mother_id"])
    ap.add_argument("--father", default=TRIO_DEFAULT["father_id"])
    ap.add_argument("--family", default=TRIO_DEFAULT["family_id"])
    ap.add_argument("--out", type=Path, default=RO_DIR / "chd_wave1_g35v_intrans_phasing_v12.csv")
    args = ap.parse_args()

    df, meta = run_wave1_phasing(args.v2a_tar, args.gt_tar, args.proband, args.mother, args.father, args.family)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(args.out, index=False)

    print("=== SHROOM3 G35V IN-TRANS PHASING AUDIT (TRIO GB-F0048) ===")
    print(f"Wave 1 samples scanned: {meta['n_wave1_samples_scanned']} | SHROOM3 pvar variants: {meta['n_pvar_variants']} ({meta['pvar_span']}) | biallelic recodes: {meta['n_recodes_variants']}")
    print(f"ALL Wave 1 SHROOM3 G35V carriers (chr4:{G35V_POS} G>T): {meta['g35v_all_wave1_carriers']}")
    print(f"GB-0079 non-ref SHROOM3 variants: {meta['n_proband_nonref_total']} | Phase breakdown: {meta['phase_counts']}")

    cols = ["pos", "ref", "alt", "proband_gt", "mother_gt", "father_gt", "phase_vs_g35v", "func_refgene", "exonic_func", "aa_change", "gnomad41_af_max", "cohort_ac_an", "site_qual", "site_qd"]

    rare_trans = df[df["phase_vs_g35v"].isin(["paternal_in_trans", "candidate_de_novo", "both_parents_transmitted_hom_alt"]) & df["is_rare_lt_1pct"]]
    print(f"\n--- A. ALL RARE (gnomAD AF < 1% or absent) PATERNAL (in trans) / DE NOVO SHROOM3 VARIANTS (n={len(rare_trans)}) ---")
    if len(rare_trans):
        print(rare_trans[cols].to_string(index=False))

    rare_ambig_func = df[(df["phase_vs_g35v"] == "ambiguous_both_parents_het") & df["is_rare_lt_1pct"]]
    print(f"\n--- B. RARE AMBIGUOUS (both parents het) SHROOM3 VARIANTS (n={len(rare_ambig_func)}) ---")
    if len(rare_ambig_func):
        print(rare_ambig_func[cols].to_string(index=False))

    func_all = df[df["is_functional_or_utr"]]
    print(f"\n--- C. ALL EXONIC / SPLICE / UTR / UPSTREAM SHROOM3 VARIANTS IN GB-0079 (ANY AF, n={len(func_all)}) ---")
    if len(func_all):
        print(func_all[cols].to_string(index=False))

    print(f"\nSaved full phased table ({len(df)} rows) to: {args.out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
