#!/usr/bin/env python3
"""Turnkey pre-registered OSF Endpoint E5 evaluator for Wave 2 AF3 minimal-domain jobs.

Scans a directory of downloaded AlphaFold Server ``.zip`` archives and/or unpacked
job folders, extracts confidence & clash metrics from ``*_summary_confidences_0.json``
and ``*_full_data_0.json`` (plus key-site CA pLDDT from ``*_model_0.cif`` or
``token_plddts`` using exact chain offsets from ``DOMAIN_OFFSETS_MANIFEST.json``),
applies the locked Endpoint E5 gate verbatim:

    ADOPT    iff iptm >= 0.55 AND pae_min < 5.0 AND has_clash == 0
    GATE_OUT otherwise

(with protein-chain-pair filtering so single-atom ZN ions cannot falsely inflate
inter-chain ipTM or deflate protein-protein PAE_min), writes
``reference_outputs/chd_wave2_af3_domain_gate_v12.csv``, and prints a pass/fail table.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import sys
import zipfile
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = (
    REPO_ROOT / "inputs" / "chd" / "af3_wave2_domain_staging" / "DOMAIN_OFFSETS_MANIFEST.json"
)
DEFAULT_AF3_DIR = Path.home() / "Desktop" / "COMAVI_AF3_Wave2_Domain_Outputs"
DEFAULT_OUT_CSV = REPO_ROOT / "reference_outputs" / "chd_wave2_af3_domain_gate_v12.csv"

# Locked Endpoint E5 thresholds (docs/chd_wave2_preregistration_draft.md Section 4)
E5_IPTM_MIN = 0.55
E5_PAE_MIN_MAX = 5.0
E5_HAS_CLASH_MAX = 0.0

# Key Wave 1 cohort/control residues per gene to report pLDDT on
KEY_COHORT_RESIDUES: Dict[str, List[Tuple[str, int]]] = {
    "ZIC3": [
        ("C253S", 253),
        ("H281Y", 281),
        ("H286R", 286),
        ("C297F", 297),
        ("H318N", 318),
        ("T323M", 323),
        ("R350G", 350),
        ("S402P", 402),
        ("K405E", 405),
    ],
    "KPNA1": [("I381L", 381)],
    "DVL2": [("R415Q", 415), ("D441Y", 441)],
}


def _normalize_job_key(name: str) -> str:
    s = name.strip().lower()
    if s.endswith(".zip"):
        s = s[:-4]
    if s.startswith("fold_"):
        s = s[5:]
    return s


def load_job_domain_specs(manifest_path: Path = DEFAULT_MANIFEST) -> Dict[str, List[Dict[str, Any]]]:
    """Map normalized staged job name -> ordered list of chain domain specs (chain A, B, ...)."""
    if not manifest_path or not Path(manifest_path).exists():
        return {}
    with open(manifest_path, "r", encoding="utf-8") as fh:
        manifest = json.load(fh)

    specs: Dict[str, List[Dict[str, Any]]] = {}
    for _fname, fentry in manifest.get("files", {}).items():
        doms = fentry.get("domains", [])
        by_label = {d["domain_label"]: d for d in doms}
        for job in fentry.get("jobs", []):
            jname = job["name"]
            # Match domains for each known job cleanly
            if jname.startswith("zic3_zf_kpna1_arm"):
                chain_doms = [by_label["ZIC3_ZF1_5"], by_label["KPNA1_ARM1_10_core"]]
            elif jname.startswith("zic3_zf_gli3_zf"):
                chain_doms = [by_label["ZIC3_ZF1_5"], by_label["GLI3_ZF1_5"]]
            elif jname == "dvl2_dep_vangl2_cterm":
                chain_doms = [by_label["DVL2_DEP"], by_label["VANGL2_Cterm_cyto"]]
            elif jname == "dvl2_dep_fzd7_7tm_icl3_ctail":
                chain_doms = [by_label["DVL2_DEP"], by_label["FZD7_7TM_ICL3_KTXXXW"]]
            elif jname == "dvl2_dep_fzd7_ctail_ktxxxw":
                chain_doms = [by_label["DVL2_DEP"], by_label["FZD7_KTXXXW_ctail_peptide"]]
            else:
                chain_doms = doms[: int(job.get("n_protein_chains", len(doms)))]
            specs[_normalize_job_key(jname)] = chain_doms
    return specs


def _identify_protein_chain_indices(
    summary: Dict[str, Any], full_data: Optional[Dict[str, Any]]
) -> List[int]:
    """Return 0-based indices of polymer protein chains (excluding single-atom ions)."""
    chain_ids = summary.get("chain_ids")
    chain_ptm = summary.get("chain_ptm")
    if isinstance(chain_ptm, list) and len(chain_ptm) > 0:
        prot_idx = [i for i, v in enumerate(chain_ptm) if v is not None]
        if prot_idx:
            return prot_idx

    if full_data and "token_chain_ids" in full_data:
        counts: Dict[str, int] = {}
        order: List[str] = []
        for cid in full_data["token_chain_ids"]:
            if cid not in counts:
                order.append(cid)
            counts[cid] = counts.get(cid, 0) + 1
        ref_order = list(chain_ids) if isinstance(chain_ids, list) and chain_ids else order
        prot_idx = [i for i, cid in enumerate(ref_order) if counts.get(cid, 0) >= 10]
        if prot_idx:
            return prot_idx

    if isinstance(chain_ids, list):
        return list(range(len(chain_ids)))
    return []


def compute_protein_interchain_pae_min(
    summary: Dict[str, Any], full_data: Optional[Dict[str, Any]]
) -> Optional[float]:
    """Compute exact minimum inter-chain PAE (Å) strictly across protein chains."""
    prot_indices = _identify_protein_chain_indices(summary, full_data)
    chain_ids = summary.get("chain_ids") or []
    prot_chain_set = (
        {chain_ids[i] for i in prot_indices if i < len(chain_ids)} if chain_ids else set()
    )

    if full_data and "pae" in full_data and "token_chain_ids" in full_data:
        tchains = full_data["token_chain_ids"]
        pae = full_data["pae"]
        if not prot_chain_set:
            counts: Dict[str, int] = {}
            for cid in tchains:
                counts[cid] = counts.get(cid, 0) + 1
            prot_chain_set = {c for c, n in counts.items() if n >= 10}
            if len(prot_chain_set) < 2:
                prot_chain_set = set(counts.keys())

        best: Optional[float] = None
        n = min(len(tchains), len(pae))
        for i in range(n):
            ci = tchains[i]
            if ci not in prot_chain_set:
                continue
            row = pae[i]
            for j in range(min(n, len(row))):
                cj = tchains[j]
                if cj == ci or cj not in prot_chain_set:
                    continue
                val = float(row[j])
                if best is None or val < best:
                    best = val
        if best is not None:
            return round(best, 4)

    # Fallback: summary_confidences chain_pair_pae_min restricted to protein chains
    cpm = summary.get("chain_pair_pae_min")
    if isinstance(cpm, list) and len(prot_indices) >= 2:
        best = None
        for i in prot_indices:
            for j in prot_indices:
                if i == j:
                    continue
                val = cpm[i][j]
                if val is not None:
                    fv = float(val)
                    if best is None or fv < best:
                        best = fv
        if best is not None:
            return round(best, 4)
    return None


def compute_protein_pair_iptm(summary: Dict[str, Any], full_data: Optional[Dict[str, Any]]) -> Optional[float]:
    """Extract protein-protein chain_pair_iptm (avoids ZN-ion inflation of global iptm)."""
    prot_indices = _identify_protein_chain_indices(summary, full_data)
    cp_iptm = summary.get("chain_pair_iptm")
    if isinstance(cp_iptm, list) and len(prot_indices) >= 2:
        vals: List[float] = []
        for i in prot_indices:
            for j in prot_indices:
                if i < j and cp_iptm[i][j] is not None:
                    vals.append(float(cp_iptm[i][j]))
        if vals:
            return round(max(vals), 4)
    return float(summary["iptm"]) if summary.get("iptm") is not None else None


def _extract_ca_plddt_from_cif_text(cif_text: str) -> Dict[Tuple[str, int], float]:
    """Parse CA atom B-factor (pLDDT) by (auth/label_asym_id, resseq) from mmCIF text."""
    from Bio.PDB import MMCIFParser

    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("af3", io.StringIO(cif_text))
    model = next(structure.get_models())
    out: Dict[Tuple[str, int], float] = {}
    for chain in model:
        for res in chain:
            if res.id[0] != " ":
                continue
            if "CA" in res:
                out[(chain.id, int(res.id[1]))] = round(float(res["CA"].get_bfactor()), 2)
    return out


def _extract_token_plddt_from_full_data(full_data: Optional[Dict[str, Any]]) -> Dict[Tuple[str, int], float]:
    """Optional fallback if full_data contains residue-level ``token_plddts``."""
    if not full_data:
        return {}
    if all(k in full_data for k in ("token_chain_ids", "token_res_ids", "token_plddts")):
        return {
            (str(c), int(r)): round(float(p), 2)
            for c, r, p in zip(
                full_data["token_chain_ids"],
                full_data["token_res_ids"],
                full_data["token_plddts"],
            )
        }
    return {}


def extract_key_site_plddts(
    job_name: str,
    plddt_map: Dict[Tuple[str, int], float],
    domain_specs: Dict[str, List[Dict[str, Any]]],
    chain_ids: Optional[Sequence[str]] = None,
) -> Dict[str, float]:
    """Look up pLDDT at key cohort residues using exact UniProt renumbering offsets."""
    if not plddt_map:
        return {}
    specs = domain_specs.get(_normalize_job_key(job_name))
    if not specs:
        return {}
    cids = list(chain_ids) if chain_ids else [chr(ord("A") + i) for i in range(len(specs))]
    hits: Dict[str, float] = {}
    for idx, dom in enumerate(specs):
        if idx >= len(cids):
            break
        cid = cids[idx]
        gene = dom["gene"]
        start = int(dom["uniprot_start"])
        end = int(dom["uniprot_end"])
        offset = int(dom["post_af3_renumber_offset"])
        for label, uniprot_pos in KEY_COHORT_RESIDUES.get(gene, []):
            if start <= uniprot_pos <= end:
                local_res = uniprot_pos - offset
                val = plddt_map.get((cid, local_res))
                if val is not None:
                    hits[f"{gene}_{label}"] = val
    return hits


def evaluate_e5_gate(
    iptm: Optional[float],
    protein_pair_iptm: Optional[float],
    pae_min: Optional[float],
    has_clash: Optional[float],
) -> Tuple[str, List[str]]:
    """Apply locked OSF Endpoint E5 gate: ADOPT iff iptm >= 0.55 AND pae_min < 5.0 AND has_clash == 0."""
    reasons: List[str] = []
    # For holo-ion complexes, both global iptm and protein-protein iptm must clear 0.55
    effective_iptm = iptm
    if iptm is not None and protein_pair_iptm is not None:
        effective_iptm = min(iptm, protein_pair_iptm)
    elif protein_pair_iptm is not None:
        effective_iptm = protein_pair_iptm

    if effective_iptm is None or effective_iptm < E5_IPTM_MIN:
        reasons.append(f"iptm={effective_iptm}<{E5_IPTM_MIN}")
    if pae_min is None or pae_min >= E5_PAE_MIN_MAX:
        reasons.append(f"pae_min={pae_min}>={E5_PAE_MIN_MAX}")
    if has_clash is None or float(has_clash) > E5_HAS_CLASH_MAX:
        reasons.append(f"has_clash={has_clash}!=0")

    return ("ADOPT" if not reasons else "GATE_OUT"), reasons


def evaluate_single_payload(
    job_name: str,
    source_path: str,
    summary: Dict[str, Any],
    full_data: Optional[Dict[str, Any]],
    cif_text: Optional[str],
    domain_specs: Dict[str, List[Dict[str, Any]]],
) -> Dict[str, Any]:
    """Evaluate one AlphaFold Server job payload against Endpoint E5."""
    iptm = float(summary["iptm"]) if summary.get("iptm") is not None else None
    ptm = float(summary["ptm"]) if summary.get("ptm") is not None else None
    ranking = float(summary["ranking_score"]) if summary.get("ranking_score") is not None else None
    frac_dis = (
        float(summary["fraction_disordered"])
        if summary.get("fraction_disordered") is not None
        else None
    )
    has_clash = float(summary["has_clash"]) if summary.get("has_clash") is not None else None

    prot_pair_iptm = compute_protein_pair_iptm(summary, full_data)
    pae_min = compute_protein_interchain_pae_min(summary, full_data)
    verdict, reasons = evaluate_e5_gate(iptm, prot_pair_iptm, pae_min, has_clash)

    plddt_map = (
        _extract_ca_plddt_from_cif_text(cif_text)
        if cif_text
        else _extract_token_plddt_from_full_data(full_data)
    )
    key_plddts = extract_key_site_plddts(
        job_name, plddt_map, domain_specs, summary.get("chain_ids")
    )

    return {
        "job_name": job_name,
        "source_path": source_path,
        "iptm": iptm,
        "protein_pair_iptm": prot_pair_iptm,
        "ptm": ptm,
        "ranking_score": ranking,
        "fraction_disordered": frac_dis,
        "has_clash": has_clash,
        "pae_min_angstrom": pae_min,
        "e5_verdict": verdict,
        "gate_reasons": ";".join(reasons) if reasons else "PASS_ALL_E5",
        "key_site_plddts": json.dumps(key_plddts, sort_keys=True) if key_plddts else "",
    }


def scan_af3_directory(
    af3_dir: Path, manifest_path: Path = DEFAULT_MANIFEST
) -> List[Dict[str, Any]]:
    """Scan a directory of AlphaFold Server .zip archives and/or unpacked job subdirectories."""
    af3_dir = Path(af3_dir)
    if not af3_dir.exists():
        raise FileNotFoundError(f"AF3 output directory not found: {af3_dir}")

    domain_specs = load_job_domain_specs(manifest_path)
    results: List[Dict[str, Any]] = []

    # 1. Process .zip archives
    for zpath in sorted(af3_dir.glob("*.zip")):
        with zipfile.ZipFile(zpath, "r") as zf:
            names = [n for n in zf.namelist() if not n.startswith("__MACOSX/")]
            sum_files = sorted(n for n in names if n.endswith("_summary_confidences_0.json"))
            for sf in sum_files:
                prefix = sf[: -len("_summary_confidences_0.json")]
                jname = Path(prefix).name
                summary = json.loads(zf.read(sf).decode("utf-8"))
                fd_name = f"{prefix}_full_data_0.json"
                full_data = (
                    json.loads(zf.read(fd_name).decode("utf-8")) if fd_name in names else None
                )
                cif_name = f"{prefix}_model_0.cif"
                cif_text = zf.read(cif_name).decode("utf-8") if cif_name in names else None
                results.append(
                    evaluate_single_payload(
                        jname, str(zpath), summary, full_data, cif_text, domain_specs
                    )
                )

    # 2. Process unpacked directories (recursively finding *_summary_confidences_0.json)
    for spath in sorted(af3_dir.rglob("*_summary_confidences_0.json")):
        if "__MACOSX" in spath.parts:
            continue
        prefix = spath.name[: -len("_summary_confidences_0.json")]
        summary = json.loads(spath.read_text(encoding="utf-8"))
        fd_path = spath.with_name(f"{prefix}_full_data_0.json")
        full_data = json.loads(fd_path.read_text(encoding="utf-8")) if fd_path.exists() else None
        cif_path = spath.with_name(f"{prefix}_model_0.cif")
        cif_text = cif_path.read_text(encoding="utf-8") if cif_path.exists() else None
        results.append(
            evaluate_single_payload(
                prefix, str(spath.parent), summary, full_data, cif_text, domain_specs
            )
        )

    return results


def write_gate_csv(rows: Sequence[Dict[str, Any]], out_csv: Path) -> None:
    fieldnames = [
        "job_name",
        "e5_verdict",
        "iptm",
        "protein_pair_iptm",
        "pae_min_angstrom",
        "has_clash",
        "ptm",
        "ranking_score",
        "fraction_disordered",
        "gate_reasons",
        "key_site_plddts",
        "source_path",
    ]
    out_csv = Path(out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})


def format_summary_table(rows: Sequence[Dict[str, Any]]) -> str:
    if not rows:
        return "No AlphaFold Server *_summary_confidences_0.json outputs found."
    header = (
        f"{'Job Name':<32} {'Verdict':<9} {'ipTM':>6} {'Prot-ipTM':>9} "
        f"{'PAE_min':>8} {'Clash':>6} {'pTM':>6}  Reasons"
    )
    lines = [header, "-" * len(header)]
    for r in rows:
        iptm_s = f"{r['iptm']:.2f}" if r["iptm"] is not None else "NA"
        piptm_s = f"{r['protein_pair_iptm']:.2f}" if r["protein_pair_iptm"] is not None else "NA"
        pae_s = f"{r['pae_min_angstrom']:.2f}" if r["pae_min_angstrom"] is not None else "NA"
        cl_s = f"{r['has_clash']:.0f}" if r["has_clash"] is not None else "NA"
        ptm_s = f"{r['ptm']:.2f}" if r["ptm"] is not None else "NA"
        lines.append(
            f"{r['job_name']:<32} {r['e5_verdict']:<9} {iptm_s:>6} {piptm_s:>9} "
            f"{pae_s:>8} {cl_s:>6} {ptm_s:>6}  {r['gate_reasons']}"
        )
    return "\n".join(lines)


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="Evaluate AlphaFold Server Wave 2 minimal-domain outputs against OSF Endpoint E5."
    )
    ap.add_argument(
        "--af3-dir",
        type=Path,
        default=DEFAULT_AF3_DIR,
        help="Directory containing AlphaFold Server .zip archives or unpacked job directories.",
    )
    ap.add_argument(
        "--manifest",
        type=Path,
        default=DEFAULT_MANIFEST,
        help="Path to DOMAIN_OFFSETS_MANIFEST.json for exact chain-offset pLDDT lookup.",
    )
    ap.add_argument(
        "--out-csv",
        type=Path,
        default=DEFAULT_OUT_CSV,
        help="Output audit CSV path.",
    )
    args = ap.parse_args(argv)

    rows = scan_af3_directory(args.af3_dir, manifest_path=args.manifest)
    write_gate_csv(rows, args.out_csv)
    print(format_summary_table(rows))
    print(f"\nWrote {len(rows)} rows -> {args.out_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
