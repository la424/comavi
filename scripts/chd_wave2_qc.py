#!/usr/bin/env python3
"""Pre-unblinding Wave 2 joint-calling QC harness for the 11-gene CHD network.

Implements all 7 pre-registered genomic QC gates from
``docs/chd_wave2_preregistration_draft.md`` (Section 2):

1. ``norm-vcf``          — Indel left-alignment / multiallelic-splitting audit
                           (and optional ``bcftools norm -m -both -f`` wrapper).
2. ``check-relatedness`` — KING / PLINK kinship audit for declared trio
                           parent-offspring pairs, cross-wave duplicates
                           (kinship >= 0.354), and cryptic relatedness (>= 0.0884).
3. ``check-sex``         — Genetic sex / chrX heterozygosity concordance and
                           male non-PAR chrX heterozygous-call blocker (e.g. ZIC3).
4. ``check-depth``       — Per-gene canonical CDS exon depth & callability audit
                           (DP >= 15, GQ >= 20) + GC-rich sentinel loci
                           (including SHROOM3 c.-2G>C and exon 1).
5. ``check-trios``       — Trio Mendelian error rate (< 1%) and strict de novo
                           AB/DP/GQ/parent-alt filter.
6. ``check-wave-parity`` — Wave 1 vs. Wave 2 per-individual synonymous and
                           common-variant (AF >= 0.01) burden parity gate.
7. ``build-repeat-mask`` — GRCh38 BED generator for RepeatMasker + carrier-sharing
                           low-complexity hot windows (>= 3 rare variants within
                           100 bp sharing >= 1 common carrier).
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import math
import subprocess
import sys
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Set, Tuple

import numpy as np
import pandas as pd
from scipy.stats import ks_2samp, mannwhitneyu

REPO_ROOT = Path(__file__).resolve().parents[1]
ENSEMBL_CDS_DIR = REPO_ROOT / "inputs" / "chd" / "idr_refs" / "ensembl"

CHD_11_GENES: Tuple[str, ...] = (
    "CDH2",
    "CTNNB1",
    "DVL2",
    "GLI3",
    "KPNA1",
    "KPNA6",
    "MDFI",
    "ROCK2",
    "SHROOM3",
    "TCF7L1",
    "ZIC3",
)

# GRCh38 non-PAR chrX coordinates (PAR1: 10,001-2,781,479; PAR2: 155,701,383-156,030,895)
GRCH38_CHRX_NONPAR_START = 2_781_480
GRCH38_CHRX_NONPAR_END = 155_701_382

# Sentinel GC-rich / high-priority loci explicitly audited in Gate 4
DEFAULT_SENTINEL_LOCI: Tuple[Dict[str, Any], ...] = (
    {
        "name": "SHROOM3_c.-2G>C",
        "gene": "SHROOM3",
        "chrom": "chr4",
        "start": 76436051,
        "end": 76436051,
        "note": "5' UTR splice/Kozak-adjacent sentinel site",
    },
    {
        "name": "SHROOM3_exon1_GC_rich",
        "gene": "SHROOM3",
        "chrom": "chr4",
        "start": 76436053,
        "end": 76436220,
        "note": "GC-rich SHROOM3 CDS exon 1 (includes G35V at chr4:76436156)",
    },
    {
        "name": "ZIC3_exon1_GC_rich",
        "gene": "ZIC3",
        "chrom": "chrX",
        "start": 137566304,
        "end": 137567500,
        "note": "GC-rich X-linked ZIC3 CDS exon 1",
    },
)

VALID_BASES = set("ACGTN")


def _norm_chrom(chrom: str) -> str:
    c = str(chrom).strip()
    if not c:
        return c
    if not c.lower().startswith("chr"):
        return f"chr{c}"
    return "chr" + c[3:]


def _open_text(path: Path):
    if str(path).endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


# ---------------------------------------------------------------------------
# Gate 1: VCF normalization (multiallelic splitting & parsimony/left-alignment)
# ---------------------------------------------------------------------------


def is_parsimonious_allele(ref: str, alt: str) -> bool:
    """Return True if a biallelic (ref, alt) pair is minimally represented (parsimonious)."""
    r = ref.upper()
    a = alt.upper()
    if not r or not a or r == a:
        return False
    if r == "*" or a == "*":
        return True
    if len(r) == 1 and len(a) == 1:
        return True
    # Right-padded: shares trailing base when both alleles have length > 1
    if len(r) > 1 and len(a) > 1 and r[-1] == a[-1]:
        return False
    # Left-padded: shares leading base when both alleles have length > 1
    if len(r) > 1 and len(a) > 1 and r[0] == a[0]:
        return False
    return True


def check_vcf_normalized(vcf_path: Path) -> Dict[str, Any]:
    """Audit a VCF/VCF.GZ file for multiallelic records, non-parsimonious indels, and ordering."""
    vcf_path = Path(vcf_path)
    n_records = 0
    multiallelic_sites: List[str] = []
    non_parsimonious_sites: List[str] = []
    invalid_allele_sites: List[str] = []
    unsorted_sites: List[str] = []

    prev_chrom: Optional[str] = None
    prev_pos: int = -1
    seen_chroms: Set[str] = set()

    with _open_text(vcf_path) as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 5:
                continue
            n_records += 1
            chrom, pos_s, _vid, ref, alt = parts[0], parts[1], parts[2], parts[3], parts[4]
            pos = int(pos_s)
            site_id = f"{chrom}:{pos}:{ref}>{alt}"

            if prev_chrom is not None:
                if chrom == prev_chrom:
                    if pos < prev_pos:
                        unsorted_sites.append(site_id)
                else:
                    if chrom in seen_chroms:
                        unsorted_sites.append(site_id)
                    seen_chroms.add(prev_chrom)
            prev_chrom, prev_pos = chrom, pos

            if "," in alt:
                multiallelic_sites.append(site_id)
                continue

            r_up, a_up = ref.upper(), alt.upper()
            if (not set(r_up).issubset(VALID_BASES)) or (
                a_up != "*" and not set(a_up).issubset(VALID_BASES)
            ):
                invalid_allele_sites.append(site_id)
                continue

            if not is_parsimonious_allele(r_up, a_up):
                non_parsimonious_sites.append(site_id)

    passed = (
        len(multiallelic_sites) == 0
        and len(non_parsimonious_sites) == 0
        and len(invalid_allele_sites) == 0
        and len(unsorted_sites) == 0
    )
    return {
        "gate": "norm-vcf",
        "status": "PASS" if passed else "FAIL",
        "vcf_path": str(vcf_path),
        "n_records": n_records,
        "n_multiallelic": len(multiallelic_sites),
        "n_non_parsimonious": len(non_parsimonious_sites),
        "n_invalid_alleles": len(invalid_allele_sites),
        "n_unsorted": len(unsorted_sites),
        "examples_multiallelic": multiallelic_sites[:10],
        "examples_non_parsimonious": non_parsimonious_sites[:10],
        "examples_invalid_alleles": invalid_allele_sites[:10],
        "examples_unsorted": unsorted_sites[:10],
    }


def run_bcftools_norm(
    input_vcf: Path,
    output_vcf: Path,
    ref_fasta: Path,
    bcftools_bin: str = "bcftools",
) -> List[str]:
    """Execute ``bcftools norm -m -both -f <ref_fasta>`` and return the command list."""
    cmd = [
        bcftools_bin,
        "norm",
        "-m",
        "-both",
        "-f",
        str(ref_fasta),
        "-Oz" if str(output_vcf).endswith(".gz") else "-Ov",
        "-o",
        str(output_vcf),
        str(input_vcf),
    ]
    subprocess.run(cmd, check=True)
    return cmd


# ---------------------------------------------------------------------------
# Gate 2: Relatedness & cross-wave duplicate check (KING / PLINK kinship)
# ---------------------------------------------------------------------------


def _pair_key(a: str, b: str) -> Tuple[str, str]:
    a_s, b_s = str(a).strip(), str(b).strip()
    return (a_s, b_s) if a_s <= b_s else (b_s, a_s)


def check_relatedness(
    kinship_df: pd.DataFrame,
    pedigree_df: Optional[pd.DataFrame] = None,
    duplicate_threshold: float = 0.354,
    cryptic_threshold: float = 0.0884,
    po_kinship_min: float = 0.177,
    po_kinship_max: float = 0.354,
    po_ibs0_max: float = 0.005,
) -> Dict[str, Any]:
    """Audit KING/PLINK pairwise kinship against declared trio pedigrees."""
    cols_lower = {c.lower(): c for c in kinship_df.columns}
    id1_col = cols_lower.get("id1") or cols_lower.get("iid1") or cols_lower.get("sample1")
    id2_col = cols_lower.get("id2") or cols_lower.get("iid2") or cols_lower.get("sample2")
    kin_col = cols_lower.get("kinship") or cols_lower.get("phi") or cols_lower.get("pi_hat")
    ibs0_col = cols_lower.get("ibs0")
    if not (id1_col and id2_col and kin_col):
        raise ValueError(
            "kinship table must contain ID1/IID1, ID2/IID2, and Kinship/PHI/PI_HAT columns"
        )
    # PLINK PI_HAT is 2 * kinship; convert if column is explicitly pi_hat
    scale = 0.5 if kin_col.lower() == "pi_hat" else 1.0

    declared_po: Set[Tuple[str, str]] = set()
    declared_family_pairs: Set[Tuple[str, str]] = set()
    if pedigree_df is not None and len(pedigree_df) > 0:
        pcols = {c.lower(): c for c in pedigree_df.columns}
        fam_col = pcols.get("family_id") or pcols.get("fid")
        sid_col = pcols.get("sample_id") or pcols.get("iid")
        fat_col = pcols.get("father_id") or pcols.get("pat")
        mot_col = pcols.get("mother_id") or pcols.get("mat")
        if not sid_col:
            raise ValueError("pedigree table must contain sample_id / IID column")
        fam_members: Dict[str, List[str]] = {}
        for _, row in pedigree_df.iterrows():
            sid = str(row[sid_col]).strip()
            if fam_col and pd.notna(row[fam_col]) and str(row[fam_col]).strip() not in ("", "0", "NA"):
                fam = str(row[fam_col]).strip()
                fam_members.setdefault(fam, []).append(sid)
            for pcol in (fat_col, mot_col):
                if pcol and pd.notna(row[pcol]):
                    pid = str(row[pcol]).strip()
                    if pid and pid not in ("0", "NA", "nan", "None"):
                        declared_po.add(_pair_key(sid, pid))
        for members in fam_members.values():
            for i in range(len(members)):
                for j in range(i + 1, len(members)):
                    declared_family_pairs.add(_pair_key(members[i], members[j]))

    duplicates: List[Dict[str, Any]] = []
    cryptic_pairs: List[Dict[str, Any]] = []
    po_mismatches: List[Dict[str, Any]] = []
    seen_po: Set[Tuple[str, str]] = set()

    for _, row in kinship_df.iterrows():
        s1 = str(row[id1_col]).strip()
        s2 = str(row[id2_col]).strip()
        if s1 == s2:
            continue
        pk = _pair_key(s1, s2)
        kin = float(row[kin_col]) * scale
        ibs0 = float(row[ibs0_col]) if (ibs0_col and pd.notna(row[ibs0_col])) else None

        if kin >= duplicate_threshold:
            duplicates.append(
                {"id1": pk[0], "id2": pk[1], "kinship": round(kin, 4), "ibs0": ibs0}
            )
            continue

        if pk in declared_po:
            seen_po.add(pk)
            bad_kin = not (po_kinship_min <= kin < po_kinship_max)
            bad_ibs0 = ibs0 is not None and ibs0 > po_ibs0_max
            if bad_kin or bad_ibs0:
                po_mismatches.append(
                    {
                        "id1": pk[0],
                        "id2": pk[1],
                        "kinship": round(kin, 4),
                        "ibs0": ibs0,
                        "reason": "parent_offspring_kinship_or_ibs0_out_of_range",
                    }
                )
        elif pk not in declared_family_pairs and kin >= cryptic_threshold:
            cryptic_pairs.append(
                {"id1": pk[0], "id2": pk[1], "kinship": round(kin, 4), "ibs0": ibs0}
            )

    missing_po = sorted(declared_po - seen_po)
    for a, b in missing_po:
        po_mismatches.append(
            {
                "id1": a,
                "id2": b,
                "kinship": None,
                "ibs0": None,
                "reason": "declared_parent_offspring_pair_absent_from_kinship_table",
            }
        )

    passed = len(duplicates) == 0 and len(cryptic_pairs) == 0 and len(po_mismatches) == 0
    return {
        "gate": "check-relatedness",
        "status": "PASS" if passed else "FAIL",
        "n_pairs_checked": int(len(kinship_df)),
        "n_declared_po_pairs": len(declared_po),
        "n_duplicates": len(duplicates),
        "n_cryptic_related": len(cryptic_pairs),
        "n_po_mismatches": len(po_mismatches),
        "duplicates": duplicates,
        "cryptic_related": cryptic_pairs,
        "po_mismatches": po_mismatches,
    }


# ---------------------------------------------------------------------------
# Gate 3: Genetic sex concordance & male non-PAR chrX het blocker
# ---------------------------------------------------------------------------


def _canonical_sex(val: Any) -> str:
    s = str(val).strip().upper()
    if s in ("M", "MALE", "1"):
        return "M"
    if s in ("F", "FEMALE", "2"):
        return "F"
    return "U"


def _is_het_gt(gt: str) -> bool:
    g = str(gt).strip()
    if not g or "." in g:
        return False
    sep = "/" if "/" in g else ("|" if "|" in g else None)
    if sep is None:
        return False
    alleles = g.split(sep)
    return len(alleles) == 2 and alleles[0] != alleles[1]


def check_sex(
    sex_df: pd.DataFrame,
    chrx_calls_df: Optional[pd.DataFrame] = None,
    male_fx_min: float = 0.80,
    female_fx_max: float = 0.20,
    male_het_rate_max: float = 0.02,
) -> Dict[str, Any]:
    """Audit genetic sex vs. reported sex and block male heterozygous calls on non-PAR chrX."""
    cols = {c.lower(): c for c in sex_df.columns}
    sid_col = cols.get("sample_id") or cols.get("iid")
    rep_col = cols.get("reported_sex") or cols.get("sex") or cols.get("pedsex")
    fx_col = cols.get("f_x") or cols.get("f")
    het_rate_col = cols.get("chrx_het_rate") or cols.get("het_rate")
    if not (sid_col and rep_col) or (fx_col is None and het_rate_col is None):
        raise ValueError(
            "sex table must include sample_id, reported_sex, and f_x or chrx_het_rate"
        )

    sex_mismatches: List[Dict[str, Any]] = []
    ambiguous_sex: List[Dict[str, Any]] = []
    sample_sex: Dict[str, str] = {}

    for _, row in sex_df.iterrows():
        sid = str(row[sid_col]).strip()
        rep = _canonical_sex(row[rep_col])
        fx = float(row[fx_col]) if (fx_col and pd.notna(row[fx_col])) else None
        hr = float(row[het_rate_col]) if (het_rate_col and pd.notna(row[het_rate_col])) else None

        inferred = "U"
        if fx is not None:
            if fx >= male_fx_min and (hr is None or hr <= male_het_rate_max):
                inferred = "M"
            elif fx <= female_fx_max:
                inferred = "F"
            else:
                inferred = "AMBIG"
        elif hr is not None:
            inferred = "M" if hr <= male_het_rate_max else "F"

        sample_sex[sid] = inferred if inferred in ("M", "F") else rep

        if inferred == "AMBIG":
            ambiguous_sex.append(
                {"sample_id": sid, "reported_sex": rep, "f_x": fx, "chrx_het_rate": hr}
            )
        elif rep in ("M", "F") and inferred in ("M", "F") and rep != inferred:
            sex_mismatches.append(
                {
                    "sample_id": sid,
                    "reported_sex": rep,
                    "inferred_sex": inferred,
                    "f_x": fx,
                    "chrx_het_rate": hr,
                }
            )

    male_nonpar_hets: List[Dict[str, Any]] = []
    if chrx_calls_df is not None and len(chrx_calls_df) > 0:
        ccols = {c.lower(): c for c in chrx_calls_df.columns}
        csid = ccols.get("sample_id") or ccols.get("iid")
        cchr = ccols.get("chrom") or ccols.get("chr")
        cpos = ccols.get("pos") or ccols.get("position")
        cgt = ccols.get("gt") or ccols.get("genotype")
        if not (csid and cchr and cpos and cgt):
            raise ValueError("chrX calls table must include sample_id, chrom/chr, pos, gt")
        for _, row in chrx_calls_df.iterrows():
            sid = str(row[csid]).strip()
            chrom = _norm_chrom(row[cchr])
            pos = int(row[cpos])
            gt = str(row[cgt]).strip()
            if (
                sample_sex.get(sid) == "M"
                and chrom == "chrX"
                and GRCH38_CHRX_NONPAR_START <= pos <= GRCH38_CHRX_NONPAR_END
                and _is_het_gt(gt)
            ):
                male_nonpar_hets.append(
                    {
                        "sample_id": sid,
                        "chrom": chrom,
                        "pos": pos,
                        "gt": gt,
                        "gene": str(row.get(ccols.get("gene", ""), "")),
                    }
                )

    passed = (
        len(sex_mismatches) == 0
        and len(ambiguous_sex) == 0
        and len(male_nonpar_hets) == 0
    )
    return {
        "gate": "check-sex",
        "status": "PASS" if passed else "FAIL",
        "n_samples": int(len(sex_df)),
        "n_sex_mismatches": len(sex_mismatches),
        "n_ambiguous_sex": len(ambiguous_sex),
        "n_male_nonpar_chrx_hets": len(male_nonpar_hets),
        "sex_mismatches": sex_mismatches,
        "ambiguous_sex": ambiguous_sex,
        "male_nonpar_chrx_hets": male_nonpar_hets,
    }


# ---------------------------------------------------------------------------
# Gate 4: Per-gene canonical CDS exon depth & GC-rich sentinel callability
# ---------------------------------------------------------------------------


def load_11gene_cds_exons(ensembl_dir: Path = ENSEMBL_CDS_DIR) -> List[Dict[str, Any]]:
    """Load canonical GRCh38 CDS exon intervals for all 11 CHD genes."""
    exons: List[Dict[str, Any]] = []
    for gene in CHD_11_GENES:
        p = Path(ensembl_dir) / f"{gene}_cds_map.json"
        if not p.exists():
            continue
        with open(p, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        chrom = _norm_chrom(data["chrom"])
        for idx, (s, e) in enumerate(data.get("cds_exons", []), start=1):
            start, end = (int(s), int(e)) if int(s) <= int(e) else (int(e), int(s))
            exons.append(
                {
                    "gene": gene,
                    "exon_index": idx,
                    "chrom": chrom,
                    "start": start,
                    "end": end,
                    "length_bp": end - start + 1,
                    "transcript_id": data.get("transcript_id", ""),
                }
            )
    return exons


def check_depth(
    depth_df: pd.DataFrame,
    min_dp: int = 15,
    min_gq: int = 20,
    min_callable_frac: float = 0.90,
    sentinel_loci: Sequence[Dict[str, Any]] = DEFAULT_SENTINEL_LOCI,
) -> Dict[str, Any]:
    """Audit per-exon and sentinel-locus callable depth/GQ across the 11 genes.

    Supports two tabular input schemas:
    - Aggregated per-interval schema: ``chrom, start, end, frac_callable`` (or
      ``mean_dp, median_dp, frac_dp15_gq20``) with optional ``gene, region_name``.
    - Per-sample site/interval schema: ``chrom, pos (or start, end), sample_id, dp, gq``
      (evaluated against ``dp >= min_dp`` and ``gq >= min_gq``).
    """
    cols = {c.lower(): c for c in depth_df.columns}
    chrom_col = cols.get("chrom") or cols.get("chr")
    if not chrom_col:
        raise ValueError("depth table must contain chrom/chr column")

    df = depth_df.copy()
    df["_chrom"] = df[chrom_col].map(_norm_chrom)

    is_per_sample = "dp" in cols and "sample_id" in cols
    low_callability_regions: List[Dict[str, Any]] = []
    sentinel_audit: List[Dict[str, Any]] = []

    if is_per_sample:
        dp_col = cols["dp"]
        gq_col = cols.get("gq")
        pos_col = cols.get("pos") or cols.get("start")
        end_col = cols.get("end") or pos_col
        region_col = cols.get("region_name") or cols.get("exon") or cols.get("gene")
        df["_start"] = df[pos_col].astype(int)
        df["_end"] = df[end_col].astype(int)
        df["_callable"] = df[dp_col].astype(float) >= min_dp
        if gq_col:
            df["_callable"] = df["_callable"] & (df[gq_col].astype(float) >= min_gq)

        group_cols = ["_chrom", "_start", "_end"]
        if region_col:
            group_cols.append(region_col)
        for keys, grp in df.groupby(group_cols, dropna=False):
            frac = float(grp["_callable"].mean())
            if frac < min_callable_frac:
                low_callability_regions.append(
                    {
                        "chrom": keys[0],
                        "start": int(keys[1]),
                        "end": int(keys[2]),
                        "region": str(keys[3]) if region_col else f"{keys[0]}:{keys[1]}-{keys[2]}",
                        "callable_frac": round(frac, 4),
                        "mean_dp": round(float(grp[dp_col].mean()), 2),
                    }
                )
        for sent in sentinel_loci:
            sc = _norm_chrom(sent["chrom"])
            sub = df[
                (df["_chrom"] == sc)
                & (df["_end"] >= int(sent["start"]))
                & (df["_start"] <= int(sent["end"]))
            ]
            if len(sub) == 0:
                sentinel_audit.append(
                    {
                        "name": sent["name"],
                        "chrom": sc,
                        "start": sent["start"],
                        "end": sent["end"],
                        "status": "MISSING",
                        "callable_frac": 0.0,
                        "n_obs": 0,
                    }
                )
            else:
                frac = float(sub["_callable"].mean())
                sentinel_audit.append(
                    {
                        "name": sent["name"],
                        "chrom": sc,
                        "start": sent["start"],
                        "end": sent["end"],
                        "status": "PASS" if frac >= min_callable_frac else "FAIL",
                        "callable_frac": round(frac, 4),
                        "mean_dp": round(float(sub[dp_col].mean()), 2),
                        "n_obs": int(len(sub)),
                    }
                )
    else:
        start_col = cols.get("start") or cols.get("pos")
        end_col = cols.get("end") or start_col
        frac_col = cols.get("frac_callable") or cols.get("frac_dp15_gq20") or cols.get("callable_frac")
        region_col = cols.get("region_name") or cols.get("exon") or cols.get("gene")
        if not (start_col and frac_col):
            raise ValueError(
                "aggregated depth table must include start/pos and frac_callable (or frac_dp15_gq20)"
            )
        df["_start"] = df[start_col].astype(int)
        df["_end"] = df[end_col].astype(int)
        df["_frac"] = df[frac_col].astype(float)

        for _, row in df.iterrows():
            if row["_frac"] < min_callable_frac:
                low_callability_regions.append(
                    {
                        "chrom": row["_chrom"],
                        "start": int(row["_start"]),
                        "end": int(row["_end"]),
                        "region": str(row[region_col]) if region_col else f"{row['_chrom']}:{row['_start']}-{row['_end']}",
                        "callable_frac": round(float(row["_frac"]), 4),
                    }
                )

        for sent in sentinel_loci:
            sc = _norm_chrom(sent["chrom"])
            sub = df[
                (df["_chrom"] == sc)
                & (df["_end"] >= int(sent["start"]))
                & (df["_start"] <= int(sent["end"]))
            ]
            if len(sub) == 0:
                sentinel_audit.append(
                    {
                        "name": sent["name"],
                        "chrom": sc,
                        "start": sent["start"],
                        "end": sent["end"],
                        "status": "MISSING",
                        "callable_frac": 0.0,
                        "n_obs": 0,
                    }
                )
            else:
                frac = float(sub["_frac"].min())
                sentinel_audit.append(
                    {
                        "name": sent["name"],
                        "chrom": sc,
                        "start": sent["start"],
                        "end": sent["end"],
                        "status": "PASS" if frac >= min_callable_frac else "FAIL",
                        "callable_frac": round(frac, 4),
                        "n_obs": int(len(sub)),
                    }
                )

    sentinel_failures = [s for s in sentinel_audit if s["status"] != "PASS"]
    passed = len(low_callability_regions) == 0 and len(sentinel_failures) == 0
    return {
        "gate": "check-depth",
        "status": "PASS" if passed else "FAIL",
        "min_dp": min_dp,
        "min_gq": min_gq,
        "min_callable_frac": min_callable_frac,
        "n_low_callability_regions": len(low_callability_regions),
        "n_sentinel_failures": len(sentinel_failures),
        "low_callability_regions": low_callability_regions[:25],
        "sentinel_audit": sentinel_audit,
    }


# ---------------------------------------------------------------------------
# Gate 5: Trio Mendelian error rate (< 1%) & strict de novo QC filter
# ---------------------------------------------------------------------------


def _gt_alleles(gt: str) -> Optional[Tuple[int, int]]:
    g = str(gt).strip()
    if not g or "." in g:
        return None
    sep = "/" if "/" in g else ("|" if "|" in g else None)
    if sep is None:
        return None
    parts = g.split(sep)
    if len(parts) != 2:
        return None
    return (int(parts[0]), int(parts[1]))


def is_mendelian_consistent(
    proband_gt: str, father_gt: str, mother_gt: str
) -> Optional[bool]:
    """Check diploid autosomal Mendelian consistency of a trio genotype call."""
    p = _gt_alleles(proband_gt)
    f = _gt_alleles(father_gt)
    m = _gt_alleles(mother_gt)
    if p is None or f is None or m is None:
        return None
    possible = {tuple(sorted((fa, ma))) for fa in f for ma in m}
    return tuple(sorted(p)) in possible


def check_trios(
    trio_calls_df: pd.DataFrame,
    max_mendelian_error_rate: float = 0.01,
    dn_ab_min: float = 0.25,
    dn_ab_max: float = 0.75,
    dn_proband_dp_min: int = 15,
    dn_proband_gq_min: int = 25,
    dn_parent_dp_min: int = 15,
    dn_parent_gq_min: int = 20,
    dn_parent_alt_max: int = 0,
) -> Dict[str, Any]:
    """Audit trio Mendelian error rates and strict de novo candidate quality filters."""
    cols = {c.lower(): c for c in trio_calls_df.columns}
    for req in ("trio_id", "proband_gt", "father_gt", "mother_gt"):
        if req not in cols:
            raise ValueError(f"trio calls table missing required column: {req}")

    trio_stats: Dict[str, Dict[str, int]] = {}
    denovo_pass: List[Dict[str, Any]] = []
    denovo_fail: List[Dict[str, Any]] = []

    for idx, row in trio_calls_df.iterrows():
        tid = str(row[cols["trio_id"]]).strip()
        st = trio_stats.setdefault(tid, {"n_tested": 0, "n_errors": 0, "n_putative_dn": 0})
        pgt = str(row[cols["proband_gt"]]).strip()
        fgt = str(row[cols["father_gt"]]).strip()
        mgt = str(row[cols["mother_gt"]]).strip()

        ok = is_mendelian_consistent(pgt, fgt, mgt)
        if ok is None:
            continue
        st["n_tested"] += 1
        if not ok:
            st["n_errors"] += 1

        pa, fa, ma = _gt_alleles(pgt), _gt_alleles(fgt), _gt_alleles(mgt)
        if pa in ((0, 1), (1, 0)) and fa == (0, 0) and ma == (0, 0):
            st["n_putative_dn"] += 1
            reasons: List[str] = []
            p_dp = float(row[cols["proband_dp"]]) if "proband_dp" in cols and pd.notna(row[cols["proband_dp"]]) else None
            p_gq = float(row[cols["proband_gq"]]) if "proband_gq" in cols and pd.notna(row[cols["proband_gq"]]) else None
            p_ab = float(row[cols["proband_ab"]]) if "proband_ab" in cols and pd.notna(row[cols["proband_ab"]]) else None
            if p_ab is None and "proband_ad_alt" in cols and p_dp and p_dp > 0:
                p_ab = float(row[cols["proband_ad_alt"]]) / p_dp
            f_dp = float(row[cols["father_dp"]]) if "father_dp" in cols and pd.notna(row[cols["father_dp"]]) else None
            f_gq = float(row[cols["father_gq"]]) if "father_gq" in cols and pd.notna(row[cols["father_gq"]]) else None
            f_alt = int(row[cols["father_ad_alt"]]) if "father_ad_alt" in cols and pd.notna(row[cols["father_ad_alt"]]) else None
            m_dp = float(row[cols["mother_dp"]]) if "mother_dp" in cols and pd.notna(row[cols["mother_dp"]]) else None
            m_gq = float(row[cols["mother_gq"]]) if "mother_gq" in cols and pd.notna(row[cols["mother_gq"]]) else None
            m_alt = int(row[cols["mother_ad_alt"]]) if "mother_ad_alt" in cols and pd.notna(row[cols["mother_ad_alt"]]) else None

            if p_ab is None or not (dn_ab_min <= p_ab <= dn_ab_max):
                reasons.append(f"proband_ab={p_ab}")
            if p_dp is None or p_dp < dn_proband_dp_min:
                reasons.append(f"proband_dp={p_dp}")
            if p_gq is None or p_gq < dn_proband_gq_min:
                reasons.append(f"proband_gq={p_gq}")
            if f_dp is None or f_dp < dn_parent_dp_min:
                reasons.append(f"father_dp={f_dp}")
            if f_gq is None or f_gq < dn_parent_gq_min:
                reasons.append(f"father_gq={f_gq}")
            if f_alt is None or f_alt > dn_parent_alt_max:
                reasons.append(f"father_ad_alt={f_alt}")
            if m_dp is None or m_dp < dn_parent_dp_min:
                reasons.append(f"mother_dp={m_dp}")
            if m_gq is None or m_gq < dn_parent_gq_min:
                reasons.append(f"mother_gq={m_gq}")
            if m_alt is None or m_alt > dn_parent_alt_max:
                reasons.append(f"mother_ad_alt={m_alt}")

            vid = str(row[cols["variant_id"]]) if "variant_id" in cols else f"row_{idx}"
            rec = {
                "trio_id": tid,
                "variant_id": vid,
                "proband_ab": p_ab,
                "proband_dp": p_dp,
                "proband_gq": p_gq,
                "father_ad_alt": f_alt,
                "mother_ad_alt": m_alt,
                "fail_reasons": reasons,
            }
            if reasons:
                denovo_fail.append(rec)
            else:
                denovo_pass.append(rec)

    failed_trios: List[Dict[str, Any]] = []
    per_trio_summary: List[Dict[str, Any]] = []
    for tid, st in sorted(trio_stats.items()):
        rate = (st["n_errors"] / st["n_tested"]) if st["n_tested"] > 0 else 0.0
        entry = {
            "trio_id": tid,
            "n_tested": st["n_tested"],
            "n_errors": st["n_errors"],
            "mendelian_error_rate": round(rate, 5),
            "n_putative_dn": st["n_putative_dn"],
        }
        per_trio_summary.append(entry)
        if rate >= max_mendelian_error_rate:
            failed_trios.append(entry)

    passed = len(failed_trios) == 0
    return {
        "gate": "check-trios",
        "status": "PASS" if passed else "FAIL",
        "max_mendelian_error_rate": max_mendelian_error_rate,
        "n_trios": len(trio_stats),
        "n_failed_trios": len(failed_trios),
        "failed_trios": failed_trios,
        "per_trio_summary": per_trio_summary,
        "n_denovo_pass": len(denovo_pass),
        "n_denovo_fail": len(denovo_fail),
        "denovo_pass": denovo_pass,
        "denovo_fail": denovo_fail,
    }


# ---------------------------------------------------------------------------
# Gate 6: Wave 1 vs. Wave 2 synonymous & common-variant burden parity
# ---------------------------------------------------------------------------


def _metric_parity(
    w1: np.ndarray,
    w2: np.ndarray,
    max_abs_smd: float = 0.25,
    alpha: float = 0.01,
    min_smd_for_pval_fail: float = 0.15,
) -> Dict[str, Any]:
    w1 = np.asarray(w1, dtype=float)
    w2 = np.asarray(w2, dtype=float)
    w1 = w1[np.isfinite(w1)]
    w2 = w2[np.isfinite(w2)]
    if len(w1) < 2 or len(w2) < 2:
        raise ValueError("need >= 2 observations per wave for parity test")

    m1, m2 = float(np.mean(w1)), float(np.mean(w2))
    s1, s2 = float(np.std(w1, ddof=1)), float(np.std(w2, ddof=1))
    pooled = math.sqrt(((len(w1) - 1) * s1 * s1 + (len(w2) - 1) * s2 * s2) / (len(w1) + len(w2) - 2))
    smd = (m2 - m1) / pooled if pooled > 0 else (0.0 if m1 == m2 else float("inf"))

    mw_stat, mw_p = mannwhitneyu(w1, w2, alternative="two-sided")
    ks_stat, ks_p = ks_2samp(w1, w2)

    failed = (abs(smd) > max_abs_smd) or (
        (mw_p < alpha or ks_p < alpha) and abs(smd) > min_smd_for_pval_fail
    )
    return {
        "status": "FAIL" if failed else "PASS",
        "wave1_n": int(len(w1)),
        "wave2_n": int(len(w2)),
        "wave1_mean": round(m1, 4),
        "wave2_mean": round(m2, 4),
        "wave1_median": round(float(np.median(w1)), 4),
        "wave2_median": round(float(np.median(w2)), 4),
        "smd": round(float(smd), 4),
        "mannwhitney_u": round(float(mw_stat), 4),
        "mannwhitney_p": float(mw_p),
        "ks_stat": round(float(ks_stat), 4),
        "ks_p": float(ks_p),
    }


def check_wave_parity(
    counts_df: pd.DataFrame,
    max_abs_smd: float = 0.25,
    alpha: float = 0.01,
) -> Dict[str, Any]:
    """Compare Wave 1 vs. Wave 2 per-individual synonymous & common-variant burdens."""
    cols = {c.lower(): c for c in counts_df.columns}
    wave_col = cols.get("wave")
    syn_col = cols.get("synonymous_count") or cols.get("n_synonymous")
    com_col = cols.get("common_af01_count") or cols.get("n_common_af01")
    if not (wave_col and syn_col and com_col):
        raise ValueError(
            "wave parity table must contain wave, synonymous_count, and common_af01_count"
        )

    w_norm = counts_df[wave_col].astype(str).str.strip().str.lower()
    w1_df = counts_df[w_norm.isin(("wave1", "w1", "1"))]
    w2_df = counts_df[w_norm.isin(("wave2", "w2", "2"))]
    if len(w1_df) < 2 or len(w2_df) < 2:
        raise ValueError("counts table must contain >= 2 Wave 1 and >= 2 Wave 2 samples")

    syn_res = _metric_parity(
        w1_df[syn_col].to_numpy(), w2_df[syn_col].to_numpy(), max_abs_smd=max_abs_smd, alpha=alpha
    )
    com_res = _metric_parity(
        w1_df[com_col].to_numpy(), w2_df[com_col].to_numpy(), max_abs_smd=max_abs_smd, alpha=alpha
    )
    passed = syn_res["status"] == "PASS" and com_res["status"] == "PASS"
    return {
        "gate": "check-wave-parity",
        "status": "PASS" if passed else "FAIL",
        "max_abs_smd": max_abs_smd,
        "alpha": alpha,
        "synonymous": syn_res,
        "common_af01": com_res,
    }


# ---------------------------------------------------------------------------
# Gate 7: RepeatMasker + carrier-sharing hot-window GRCh38 BED generator
# ---------------------------------------------------------------------------


def _parse_carriers(val: Any) -> Set[str]:
    if val is None or (isinstance(val, float) and math.isnan(val)):
        return set()
    s = str(val).strip()
    if not s or s.lower() == "nan":
        return set()
    return {x.strip() for x in s.replace(";", ",").split(",") if x.strip()}


def detect_hot_windows(
    variants_df: pd.DataFrame,
    max_gap_bp: int = 100,
    min_variants: int = 3,
    min_shared_per_carrier: int = 3,
    genes_filter: Optional[Sequence[str]] = None,
    pad_bp: int = 0,
) -> List[Dict[str, Any]]:
    """Detect clustered rare-variant hot windows (>= min_variants within max_gap_bp sharing a carrier).

    Returns GRCh38 0-based half-open BED interval dicts.
    """
    cols = {c.lower(): c for c in variants_df.columns}
    chr_col = cols.get("chr") or cols.get("chrom")
    pos_col = cols.get("pos") or cols.get("position")
    car_col = cols.get("carrier_ids") or cols.get("carriers")
    gene_col = cols.get("gene")
    if not (chr_col and pos_col and car_col):
        raise ValueError("variants table must contain chr/chrom, pos, and carrier_ids")

    df = variants_df.copy()
    df["_chrom"] = df[chr_col].map(_norm_chrom)
    df["_pos"] = df[pos_col].astype(int)
    if genes_filter is not None and gene_col:
        allowed = set(genes_filter)
        df = df[df[gene_col].isin(allowed)].copy()

    df = df.sort_values(["_chrom", "_pos"]).reset_index(drop=True)
    clusters: List[List[Dict[str, Any]]] = []
    cur: List[Dict[str, Any]] = []
    for _, row in df.iterrows():
        rec = {
            "chrom": row["_chrom"],
            "pos": int(row["_pos"]),
            "gene": str(row[gene_col]) if gene_col and pd.notna(row[gene_col]) else "NA",
            "carriers": _parse_carriers(row[car_col]),
        }
        if not cur:
            cur = [rec]
        elif rec["chrom"] == cur[-1]["chrom"] and (rec["pos"] - cur[-1]["pos"]) <= max_gap_bp:
            cur.append(rec)
        else:
            clusters.append(cur)
            cur = [rec]
    if cur:
        clusters.append(cur)

    windows: List[Dict[str, Any]] = []
    for cluster in clusters:
        if len(cluster) < min_variants:
            continue
        all_carriers = set().union(*(r["carriers"] for r in cluster)) if cluster else set()
        if not all_carriers:
            continue
        carrier_counts = {
            cid: sum(1 for r in cluster if cid in r["carriers"]) for cid in all_carriers
        }
        top_carrier, max_shared = max(carrier_counts.items(), key=lambda kv: kv[1])
        if max_shared < min_shared_per_carrier:
            continue
        start1 = min(r["pos"] for r in cluster)
        end1 = max(r["pos"] for r in cluster)
        start0 = max(0, start1 - 1 - pad_bp)
        end_bed = end1 + pad_bp
        genes_in_win = sorted({r["gene"] for r in cluster if r["gene"] != "NA"})
        gene_label = ",".join(genes_in_win) if genes_in_win else "UNKNOWN"
        windows.append(
            {
                "chrom": cluster[0]["chrom"],
                "start0": start0,
                "end1": end_bed,
                "name": f"{gene_label}_hotwin_{start1}_{end1}",
                "n_variants": len(cluster),
                "max_shared_by_single_carrier": max_shared,
                "top_carrier": top_carrier,
                "source": "hot_window",
            }
        )
    return windows


def merge_bed_intervals(intervals: Sequence[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """Sort and merge overlapping/adjacent 0-based half-open BED intervals."""
    if not intervals:
        return []
    ordered = sorted(intervals, key=lambda x: (x["chrom"], int(x["start0"]), int(x["end1"])))
    merged: List[Dict[str, Any]] = []
    for iv in ordered:
        c = _norm_chrom(iv["chrom"])
        s0, e1 = int(iv["start0"]), int(iv["end1"])
        if not merged or merged[-1]["chrom"] != c or s0 > merged[-1]["end1"]:
            merged.append(
                {
                    "chrom": c,
                    "start0": s0,
                    "end1": e1,
                    "name": str(iv.get("name", f"{c}:{s0}-{e1}")),
                    "n_variants": int(iv.get("n_variants", 0)),
                    "source": str(iv.get("source", "mask")),
                }
            )
        else:
            prev = merged[-1]
            prev["end1"] = max(prev["end1"], e1)
            prev["n_variants"] += int(iv.get("n_variants", 0))
            if str(iv.get("source", "")) not in prev["source"]:
                prev["source"] = prev["source"] + "+" + str(iv.get("source", ""))
    return merged


def write_bed(intervals: Sequence[Dict[str, Any]], out_bed: Path) -> None:
    """Write sorted 0-based half-open BED6 intervals."""
    out_bed = Path(out_bed)
    out_bed.parent.mkdir(parents=True, exist_ok=True)
    with open(out_bed, "w", encoding="utf-8", newline="\n") as fh:
        for iv in intervals:
            fh.write(
                f"{iv['chrom']}\t{int(iv['start0'])}\t{int(iv['end1'])}\t"
                f"{iv.get('name', '.')}\t{int(iv.get('n_variants', 0))}\t{iv.get('source', 'mask')}\n"
            )


def load_bed(bed_path: Path, source: str = "repeatmasker") -> List[Dict[str, Any]]:
    """Read a standard BED3+ file into interval dicts."""
    out: List[Dict[str, Any]] = []
    with _open_text(Path(bed_path)) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 3:
                continue
            out.append(
                {
                    "chrom": _norm_chrom(parts[0]),
                    "start0": int(parts[1]),
                    "end1": int(parts[2]),
                    "name": parts[3] if len(parts) > 3 else f"{parts[0]}:{parts[1]}-{parts[2]}",
                    "n_variants": int(parts[4]) if len(parts) > 4 and parts[4].isdigit() else 0,
                    "source": source,
                }
            )
    return out


def interval_overlaps_bed(
    chrom: str, start1: int, end1: int, intervals: Sequence[Dict[str, Any]]
) -> List[Dict[str, Any]]:
    """Return BED intervals overlapping 1-based closed query ``[start1, end1]``."""
    c = _norm_chrom(chrom)
    q0 = int(start1) - 1
    q1 = int(end1)
    return [
        iv
        for iv in intervals
        if _norm_chrom(iv["chrom"]) == c and int(iv["start0"]) < q1 and int(iv["end1"]) > q0
    ]


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def _emit(result: Dict[str, Any], out_json: Optional[str]) -> int:
    txt = json.dumps(result, indent=2)
    if out_json:
        p = Path(out_json)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(txt + "\n", encoding="utf-8")
    print(txt)
    return 0 if result.get("status", "PASS") == "PASS" else 2


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Pre-unblinding Wave 2 joint-calling QC harness (7 pre-registered gates)."
    )
    sub = parser.add_subparsers(dest="command", required=True)

    # 1. norm-vcf
    p1 = sub.add_parser("norm-vcf", help="Gate 1: Audit VCF normalization (or run bcftools norm).")
    p1.add_argument("--vcf", required=True, help="Input VCF or VCF.GZ")
    p1.add_argument("--run-bcftools", action="store_true", help="Run bcftools norm before auditing")
    p1.add_argument("--ref-fasta", help="GRCh38 reference FASTA (required with --run-bcftools)")
    p1.add_argument("--out-vcf", help="Normalized output VCF (required with --run-bcftools)")
    p1.add_argument("--out-json", help="Optional JSON report path")

    # 2. check-relatedness
    p2 = sub.add_parser("check-relatedness", help="Gate 2: KING/PLINK kinship & duplicate audit.")
    p2.add_argument("--kinship", required=True, help="KING .kin0/.kin or PLINK kinship TSV")
    p2.add_argument("--pedigree", help="Optional pedigree TSV (family_id, sample_id, father_id, mother_id)")
    p2.add_argument("--out-json", help="Optional JSON report path")

    # 3. check-sex
    p3 = sub.add_parser("check-sex", help="Gate 3: Genetic sex concordance & male non-PAR chrX het blocker.")
    p3.add_argument("--sex-table", required=True, help="Sample sex-check TSV (sample_id, reported_sex, f_x)")
    p3.add_argument("--chrx-calls", help="Optional chrX genotype calls TSV (sample_id, chrom, pos, gt)")
    p3.add_argument("--out-json", help="Optional JSON report path")

    # 4. check-depth
    p4 = sub.add_parser("check-depth", help="Gate 4: Per-exon callable depth & GC-rich sentinel audit.")
    p4.add_argument("--depth-table", required=True, help="Depth/callability TSV")
    p4.add_argument("--min-dp", type=int, default=15)
    p4.add_argument("--min-gq", type=int, default=20)
    p4.add_argument("--min-callable-frac", type=float, default=0.90)
    p4.add_argument("--out-json", help="Optional JSON report path")

    # 5. check-trios
    p5 = sub.add_parser("check-trios", help="Gate 5: Trio Mendelian error (<1%) & strict de novo QC.")
    p5.add_argument("--trio-calls", required=True, help="Trio genotype calls TSV")
    p5.add_argument("--max-mendelian-error-rate", type=float, default=0.01)
    p5.add_argument("--out-json", help="Optional JSON report path")

    # 6. check-wave-parity
    p6 = sub.add_parser("check-wave-parity", help="Gate 6: Wave 1 vs Wave 2 synonymous & common burden parity.")
    p6.add_argument("--counts-table", required=True, help="Per-sample wave counts TSV")
    p6.add_argument("--max-abs-smd", type=float, default=0.25)
    p6.add_argument("--out-json", help="Optional JSON report path")

    # 7. build-repeat-mask
    p7 = sub.add_parser("build-repeat-mask", help="Gate 7: Build GRCh38 RepeatMasker + hot-window BED mask.")
    p7.add_argument("--variants", required=True, help="Rare variants TSV with chr, pos, gene, carrier_ids")
    p7.add_argument("--out-bed", required=True, help="Output GRCh38 BED path")
    p7.add_argument("--repeatmasker-bed", help="Optional RepeatMasker BED to union into mask")
    p7.add_argument("--max-gap-bp", type=int, default=100)
    p7.add_argument("--min-variants", type=int, default=3)
    p7.add_argument("--min-shared-per-carrier", type=int, default=3)
    p7.add_argument("--all-genes", action="store_true", help="Do not restrict to the 11 CHD genes")
    p7.add_argument("--out-json", help="Optional JSON report path")

    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    args = build_parser().parse_args(argv)

    if args.command == "norm-vcf":
        target = Path(args.vcf)
        if args.run_bcftools:
            if not args.ref_fasta or not args.out_vcf:
                raise SystemExit("--run-bcftools requires --ref-fasta and --out-vcf")
            run_bcftools_norm(target, Path(args.out_vcf), Path(args.ref_fasta))
            target = Path(args.out_vcf)
        return _emit(check_vcf_normalized(target), args.out_json)

    if args.command == "check-relatedness":
        kdf = pd.read_csv(args.kinship, sep=None, engine="python")
        pdf = pd.read_csv(args.pedigree, sep=None, engine="python") if args.pedigree else None
        return _emit(check_relatedness(kdf, pdf), args.out_json)

    if args.command == "check-sex":
        sdf = pd.read_csv(args.sex_table, sep=None, engine="python")
        xdf = pd.read_csv(args.chrx_calls, sep=None, engine="python") if args.chrx_calls else None
        return _emit(check_sex(sdf, xdf), args.out_json)

    if args.command == "check-depth":
        ddf = pd.read_csv(args.depth_table, sep=None, engine="python")
        return _emit(
            check_depth(
                ddf,
                min_dp=args.min_dp,
                min_gq=args.min_gq,
                min_callable_frac=args.min_callable_frac,
            ),
            args.out_json,
        )

    if args.command == "check-trios":
        tdf = pd.read_csv(args.trio_calls, sep=None, engine="python")
        return _emit(
            check_trios(tdf, max_mendelian_error_rate=args.max_mendelian_error_rate),
            args.out_json,
        )

    if args.command == "check-wave-parity":
        cdf = pd.read_csv(args.counts_table, sep=None, engine="python")
        return _emit(check_wave_parity(cdf, max_abs_smd=args.max_abs_smd), args.out_json)

    if args.command == "build-repeat-mask":
        vdf = pd.read_csv(args.variants, sep="\t", low_memory=False)
        genes_filter = None if args.all_genes else CHD_11_GENES
        hot = detect_hot_windows(
            vdf,
            max_gap_bp=args.max_gap_bp,
            min_variants=args.min_variants,
            min_shared_per_carrier=args.min_shared_per_carrier,
            genes_filter=genes_filter,
        )
        all_iv = list(hot)
        if args.repeatmasker_bed:
            all_iv.extend(load_bed(Path(args.repeatmasker_bed), source="repeatmasker"))
        merged = merge_bed_intervals(all_iv)
        write_bed(merged, Path(args.out_bed))

        rock2_hits = interval_overlaps_bed("chr2", 11330731, 11330772, merged)
        zic3_hits = interval_overlaps_bed("chrX", 137571013, 137571062, merged)
        res = {
            "gate": "build-repeat-mask",
            "status": "PASS",
            "out_bed": str(args.out_bed),
            "n_hot_windows": len(hot),
            "n_merged_intervals": len(merged),
            "total_masked_bp": sum(iv["end1"] - iv["start0"] for iv in merged),
            "captures_rock2_11330731_772": len(rock2_hits) > 0,
            "captures_zic3_137571013_062": len(zic3_hits) > 0,
            "rock2_overlap": rock2_hits,
            "zic3_overlap": zic3_hits,
        }
        return _emit(res, args.out_json)

    raise SystemExit(f"Unknown command: {args.command}")


if __name__ == "__main__":
    raise SystemExit(main())
