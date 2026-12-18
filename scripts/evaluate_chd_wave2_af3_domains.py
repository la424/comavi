#!/usr/bin/env python3
"""Evaluate the AlphaFold 3 criteria of OSF Endpoint E5 for Wave 2 domain jobs.

Scans a directory of downloaded AlphaFold Server ``.zip`` archives (root-level or
nested subfolder layouts) and/or unpacked job folders, extracts confidence & clash
metrics from ``*_summary_confidences_0.json`` and ``*_full_data_0.json`` (plus
key-site CA pLDDT and minimum heavy-atom distance to partner protein chains from
``*_model_0.cif`` using exact chain offsets from ``DOMAIN_OFFSETS_MANIFEST.json``),
applies the locked AF3 criteria:

    ADOPT              iff effective_iptm >= 0.55 AND pae_min < 5.0 AND has_clash == 0
    GATE_OUT           otherwise
    PENDING_AF3_OUTPUT manifest job not yet present in --af3-dir (partial batches)

(with protein-chain-pair filtering so single-atom ZN ions cannot falsely inflate
inter-chain ipTM or deflate protein-protein PAE_min). The CSV and summary show the
AF3 verdict alongside the status of the separate FoldX RepairPDB requirement.
An AF3 ADOPT leaves RepairPDB pending until FoldX is available.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import zipfile
from collections import Counter
from pathlib import Path
from typing import Any, Dict, List, Optional, Sequence, Tuple

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = (
    REPO_ROOT / "inputs" / "chd" / "af3_wave2_domain_staging" / "DOMAIN_OFFSETS_MANIFEST.json"
)
DEFAULT_AF3_OUTPUTS_DIR = Path.home() / "Desktop" / "COMAVI_AF3_Wave2_Domain_Outputs"
DEFAULT_AF3_JOBS_DIR = Path.home() / "Desktop" / "COMAVI_AF3_Wave2_Domain_Jobs"
DEFAULT_OUT_CSV = REPO_ROOT / "reference_outputs" / "chd_wave2_af3_domain_gate_v12.csv"

# Locked Endpoint E5 thresholds (docs/chd_wave2_preregistration_draft.md Section 4)
E5_IPTM_MIN = 0.55
E5_PAE_MIN_MAX = 5.0
E5_HAS_CLASH_MAX = 0.0

# Key Wave 1 cohort/control residues per gene to report pLDDT & partner heavy-atom distance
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
    s = str(name).strip().lower()
    if s.endswith(".zip"):
        s = s[:-4]
    if s.startswith("fold_"):
        s = s[5:]
    return s


def _extract_job_request_name(job_request_text: Optional[str]) -> Optional[str]:
    if not job_request_text:
        return None
    try:
        payload = json.loads(job_request_text)
    except json.JSONDecodeError:
        return None
    if isinstance(payload, list) and payload and isinstance(payload[0], dict):
        payload = payload[0]
    if isinstance(payload, dict):
        name = payload.get("name")
        if isinstance(name, str) and name.strip():
            return name
    return None


def _resolve_job_key(
    raw_name: str, job_request_text: Optional[str], domain_specs: Dict[str, Any]
) -> str:
    key = _normalize_job_key(raw_name)
    if key in domain_specs:
        return key
    request_name = _extract_job_request_name(job_request_text)
    return _normalize_job_key(request_name) if request_name else key


def load_job_domain_specs(
    manifest_path: Path = DEFAULT_MANIFEST,
) -> Tuple[Dict[str, List[Dict[str, Any]]], List[str]]:
    """Map normalized staged job name -> ordered list of chain domain specs, plus ordered job list."""
    if not manifest_path or not Path(manifest_path).exists():
        return {}, []
    with open(manifest_path, "r", encoding="utf-8") as fh:
        manifest = json.load(fh)

    specs: Dict[str, List[Dict[str, Any]]] = {}
    ordered_jobs: List[str] = []
    for _fname, fentry in manifest.get("files", {}).items():
        doms = fentry.get("domains", [])
        by_label = {d["domain_label"]: d for d in doms}
        for job in fentry.get("jobs", []):
            jname = job["name"]
            norm = _normalize_job_key(jname)
            ordered_jobs.append(jname)
            if norm.startswith("zic3_zf_kpna1_arm"):
                chain_doms = [by_label["ZIC3_ZF1_5"], by_label["KPNA1_ARM1_10_core"]]
            elif norm.startswith("zic3_zf_gli3_zf"):
                chain_doms = [by_label["ZIC3_ZF1_5"], by_label["GLI3_ZF1_5"]]
            elif norm == "dvl2_dep_vangl2_cterm":
                chain_doms = [by_label["DVL2_DEP"], by_label["VANGL2_Cterm_cyto"]]
            elif norm == "dvl2_dep_fzd7_7tm_icl3_ctail":
                chain_doms = [by_label["DVL2_DEP"], by_label["FZD7_7TM_ICL3_KTXXXW"]]
            elif norm == "dvl2_dep_fzd7_ctail_ktxxxw":
                chain_doms = [by_label["DVL2_DEP"], by_label["FZD7_KTXXXW_ctail_peptide"]]
            else:
                chain_doms = doms[: int(job.get("n_protein_chains", len(doms)))]
            specs[norm] = chain_doms
    return specs, ordered_jobs


def _confidence_chain_ids(
    summary: Dict[str, Any], full_data: Optional[Dict[str, Any]]
) -> List[str]:
    return summary.get("chain_ids") or list(
        dict.fromkeys((full_data or {}).get("token_chain_ids", []))
    )


def _identify_protein_chain_indices(
    summary: Dict[str, Any], full_data: Optional[Dict[str, Any]]
) -> List[int]:
    """Identify staged protein chains using token counts and per-chain pTM."""
    chain_ids = _confidence_chain_ids(summary, full_data)
    token_counts = Counter((full_data or {}).get("token_chain_ids", []))
    chain_ptm = summary.get("chain_ptm") or []
    if token_counts:
        return [
            i for i, chain in enumerate(chain_ids)
            if token_counts[chain] > 1 and (i >= len(chain_ptm) or chain_ptm[i] is not None)
        ]
    return [i for i, ptm in enumerate(chain_ptm) if ptm is not None]


def compute_protein_interchain_pae_min(
    summary: Dict[str, Any], full_data: Optional[Dict[str, Any]]
) -> Optional[float]:
    """Compute exact minimum inter-chain PAE (Å) strictly across protein chains."""
    prot_indices = _identify_protein_chain_indices(summary, full_data)
    chain_ids = _confidence_chain_ids(summary, full_data)
    prot_chain_set = {chain_ids[i] for i in prot_indices if i < len(chain_ids)}

    if len(prot_chain_set) >= 2 and full_data and "pae" in full_data and "token_chain_ids" in full_data:
        tchains = full_data["token_chain_ids"]
        pae = full_data["pae"]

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
            return best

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
            return best
    return None


def compute_protein_pair_iptm(
    summary: Dict[str, Any], full_data: Optional[Dict[str, Any]]
) -> Optional[float]:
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
            return max(vals)
    return None


def _parse_cif_geometry(
    cif_text: str,
) -> Tuple[Dict[Tuple[str, int], float], Dict[str, Dict[int, Tuple[str, List[Tuple[float, float, float]]]]]]:
    """Parse CA pLDDT and heavy-atom coordinates per standard amino-acid residue from mmCIF text."""
    from Bio.PDB import MMCIFParser

    parser = MMCIFParser(auth_chains=False, auth_residues=False, QUIET=True)
    structure = parser.get_structure("af3", io.StringIO(cif_text))
    model = next(structure.get_models())
    plddt_map: Dict[Tuple[str, int], float] = {}
    heavy_coords: Dict[str, Dict[int, Tuple[str, List[Tuple[float, float, float]]]]] = {}

    for chain in model:
        cdict: Dict[int, Tuple[str, List[Tuple[float, float, float]]]] = {}
        for res in chain:
            if res.id[0] != " ":
                continue
            rnum = int(res.id[1])
            if "CA" in res:
                plddt_map[(chain.id, rnum)] = round(float(res["CA"].get_bfactor()), 2)
            coords: List[Tuple[float, float, float]] = []
            for atom in res:
                elem = (getattr(atom, "element", "") or "").strip().upper()
                if elem == "H" or atom.get_name().startswith("H"):
                    continue
                x, y, z = atom.get_coord()
                coords.append((float(x), float(y), float(z)))
            if coords:
                cdict[rnum] = (res.get_resname().strip(), coords)
        if cdict:
            heavy_coords[chain.id] = cdict
    return plddt_map, heavy_coords


def _extract_token_plddt_from_full_data(
    full_data: Optional[Dict[str, Any]],
) -> Dict[Tuple[str, int], float]:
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


def _min_heavy_atom_dist_to_partners(
    target_chain: str,
    local_res: int,
    heavy_coords: Dict[str, Dict[int, Tuple[str, List[Tuple[float, float, float]]]]],
    chain_to_domain: Dict[str, Dict[str, Any]],
) -> Optional[Dict[str, Any]]:
    """Compute min heavy-atom distance (Å) from (target_chain, local_res) to other protein chains."""
    t_res_map = heavy_coords.get(target_chain)
    if not t_res_map or local_res not in t_res_map:
        return None
    _, t_coords = t_res_map[local_res]
    best_sq: Optional[float] = None
    best_partner: Optional[str] = None

    for p_chain, p_res_map in heavy_coords.items():
        if p_chain == target_chain or p_chain not in chain_to_domain:
            continue
        p_dom = chain_to_domain[p_chain]
        p_gene = p_dom["gene"]
        p_offset = int(p_dom["post_af3_renumber_offset"])
        for p_rnum, (p_rname, p_coords) in p_res_map.items():
            for x1, y1, z1 in t_coords:
                for x2, y2, z2 in p_coords:
                    dx = x1 - x2
                    dy = y1 - y2
                    dz = z1 - z2
                    d2 = dx * dx + dy * dy + dz * dz
                    if best_sq is None or d2 < best_sq:
                        best_sq = d2
                        best_partner = f"{p_gene}:{p_rname}{p_rnum + p_offset}"
    if best_sq is None:
        return None
    return {"dist_A": round(math.sqrt(best_sq), 2), "nearest_partner": best_partner}


def extract_key_site_metrics(
    job_key: str,
    plddt_map: Dict[Tuple[str, int], float],
    heavy_coords: Dict[str, Dict[int, Tuple[str, List[Tuple[float, float, float]]]]],
    domain_specs: Dict[str, List[Dict[str, Any]]],
    chain_ids: Optional[Sequence[str]] = None,
) -> Tuple[Dict[str, float], Dict[str, Dict[str, Any]]]:
    """Look up pLDDT & min heavy-atom partner distance at key cohort residues via exact offsets."""
    specs = domain_specs.get(job_key)
    if not specs:
        return {}, {}
    cids = list(chain_ids) if chain_ids else [chr(ord("A") + i) for i in range(len(specs))]
    chain_to_domain = {cids[i]: specs[i] for i in range(min(len(specs), len(cids)))}

    plddt_hits: Dict[str, float] = {}
    dist_hits: Dict[str, Dict[str, Any]] = {}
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
                key = f"{gene}_{label}"
                val = plddt_map.get((cid, local_res))
                if val is not None:
                    plddt_hits[key] = val
                if heavy_coords:
                    dinfo = _min_heavy_atom_dist_to_partners(
                        cid, local_res, heavy_coords, chain_to_domain
                    )
                    if dinfo is not None:
                        dist_hits[key] = dinfo
    return plddt_hits, dist_hits


def evaluate_e5_gate(
    iptm: Optional[float],
    protein_pair_iptm: Optional[float],
    pae_min: Optional[float],
    has_clash: Optional[float],
) -> Tuple[str, List[str]]:
    """Apply the AF3 criteria of E5: effective_iptm >= 0.55, pae_min < 5.0, and no clash."""
    reasons: List[str] = []
    effective_iptm = protein_pair_iptm
    if protein_pair_iptm is not None and iptm is not None:
        effective_iptm = min(iptm, protein_pair_iptm)

    if effective_iptm is None or not math.isfinite(effective_iptm):
        reasons.append("effective_iptm=unavailable")
    elif effective_iptm < E5_IPTM_MIN:
        reasons.append(f"iptm={effective_iptm}<{E5_IPTM_MIN}")
    if pae_min is None or not math.isfinite(pae_min):
        reasons.append("pae_min=unavailable")
    elif pae_min >= E5_PAE_MIN_MAX:
        reasons.append(f"pae_min={pae_min}>={E5_PAE_MIN_MAX}")
    if has_clash != E5_HAS_CLASH_MAX:
        reasons.append(f"has_clash={has_clash}!=0")

    return ("ADOPT" if not reasons else "GATE_OUT"), reasons


def evaluate_single_payload(
    raw_job_name: str,
    source_path: str,
    summary: Dict[str, Any],
    full_data: Optional[Dict[str, Any]],
    cif_text: Optional[str],
    job_request_text: Optional[str],
    domain_specs: Dict[str, List[Dict[str, Any]]],
) -> Dict[str, Any]:
    """Evaluate one AlphaFold Server job against the AF3 criteria of Endpoint E5."""
    job_key = _resolve_job_key(raw_job_name, job_request_text, domain_specs)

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

    heavy_coords: Dict[str, Dict[int, Tuple[str, List[Tuple[float, float, float]]]]] = {}
    if cif_text:
        plddt_map, heavy_coords = _parse_cif_geometry(cif_text)
    else:
        plddt_map = _extract_token_plddt_from_full_data(full_data)

    key_plddts, key_dists = extract_key_site_metrics(
        job_key, plddt_map, heavy_coords, domain_specs, _confidence_chain_ids(summary, full_data)
    )

    d441_dist_info = key_dists.get("DVL2_D441Y") or {}
    r415_dist_info = key_dists.get("DVL2_R415Q") or {}

    return {
        "job_name": job_key,
        "job_key": job_key,
        "source_path": source_path,
        "iptm": iptm,
        "protein_pair_iptm": prot_pair_iptm,
        "ptm": ptm,
        "ranking_score": ranking,
        "fraction_disordered": frac_dis,
        "has_clash": has_clash,
        "pae_min_angstrom": pae_min,
        "e5_af3_verdict": verdict,
        "foldx_repair_status": "PENDING_FOLDX_RENEWAL" if verdict == "ADOPT" else "BLOCKED_AF3_GATE",
        "gate_reasons": ";".join(reasons) if reasons else "PASS_AF3_CRITERIA",
        "dvl2_d441_plddt": key_plddts.get("DVL2_D441Y", ""),
        "dvl2_d441_partner_dist_A": d441_dist_info.get("dist_A", ""),
        "dvl2_d441_nearest_partner": d441_dist_info.get("nearest_partner", ""),
        "dvl2_r415_plddt": key_plddts.get("DVL2_R415Q", ""),
        "dvl2_r415_partner_dist_A": r415_dist_info.get("dist_A", ""),
        "dvl2_r415_nearest_partner": r415_dist_info.get("nearest_partner", ""),
        "key_site_plddts": json.dumps(key_plddts, sort_keys=True) if key_plddts else "",
        "key_site_partner_dists": json.dumps(key_dists, sort_keys=True) if key_dists else "",
    }


def _pending_row(job_name: str) -> Dict[str, Any]:
    return {
        "job_name": job_name,
        "job_key": _normalize_job_key(job_name),
        "source_path": "",
        "iptm": None,
        "protein_pair_iptm": None,
        "ptm": None,
        "ranking_score": None,
        "fraction_disordered": None,
        "has_clash": None,
        "pae_min_angstrom": None,
        "e5_af3_verdict": "PENDING_AF3_OUTPUT",
        "foldx_repair_status": "PENDING_AF3_OUTPUT",
        "gate_reasons": "PENDING_AF3_OUTPUT",
        "dvl2_d441_plddt": "",
        "dvl2_d441_partner_dist_A": "",
        "dvl2_d441_nearest_partner": "",
        "dvl2_r415_plddt": "",
        "dvl2_r415_partner_dist_A": "",
        "dvl2_r415_nearest_partner": "",
        "key_site_plddts": "",
        "key_site_partner_dists": "",
    }


def scan_af3_directory(
    af3_dir: Path,
    manifest_path: Path = DEFAULT_MANIFEST,
    include_pending: bool = True,
) -> List[Dict[str, Any]]:
    """Scan a directory of AlphaFold Server .zip archives and/or unpacked job subdirectories."""
    af3_dir = Path(af3_dir).expanduser()
    if not af3_dir.is_dir():
        raise FileNotFoundError(f"AF3 output directory not found: {af3_dir}")

    domain_specs, ordered_manifest_jobs = load_job_domain_specs(manifest_path)
    results: List[Dict[str, Any]] = []
    seen_keys: set[str] = set()

    # 1. Process .zip archives (root-level OR nested subfolder layout)
    for zpath in sorted(p for p in af3_dir.iterdir() if p.is_file() and p.suffix.lower() == ".zip"):
        with zipfile.ZipFile(zpath, "r") as zf:
            names = {
                n for n in zf.namelist()
                if "__MACOSX" not in Path(n).parts and not Path(n).name.startswith("._")
            }
            sum_files = sorted(n for n in names if n.endswith("_summary_confidences_0.json"))
            for sf in sum_files:
                prefix = sf[: -len("_summary_confidences_0.json")]
                jname = Path(prefix).name
                req_name = f"{prefix}_job_request.json"
                req_text = zf.read(req_name).decode("utf-8") if req_name in names else None
                if _resolve_job_key(jname, req_text, domain_specs) in seen_keys:
                    continue
                summary = json.loads(zf.read(sf).decode("utf-8"))
                fd_name = f"{prefix}_full_data_0.json"
                full_data = (
                    json.loads(zf.read(fd_name).decode("utf-8")) if fd_name in names else None
                )
                cif_name = f"{prefix}_model_0.cif"
                cif_text = zf.read(cif_name).decode("utf-8") if cif_name in names else None
                rec = evaluate_single_payload(
                    jname, str(zpath), summary, full_data, cif_text, req_text, domain_specs
                )
                seen_keys.add(rec["job_key"])
                results.append(rec)

    # 2. Process unpacked directories (skip any job already loaded from zip to avoid duplicates)
    for spath in sorted(af3_dir.rglob("*_summary_confidences_0.json")):
        if "__MACOSX" in spath.parts or spath.name.startswith("._"):
            continue
        prefix = spath.name[: -len("_summary_confidences_0.json")]
        req_path = spath.with_name(f"{prefix}_job_request.json")
        req_text = req_path.read_text(encoding="utf-8") if req_path.exists() else None
        cand_key = _resolve_job_key(prefix, req_text, domain_specs)
        if cand_key in seen_keys:
            continue
        summary = json.loads(spath.read_text(encoding="utf-8"))
        fd_path = spath.with_name(f"{prefix}_full_data_0.json")
        full_data = json.loads(fd_path.read_text(encoding="utf-8")) if fd_path.exists() else None
        cif_path = spath.with_name(f"{prefix}_model_0.cif")
        cif_text = cif_path.read_text(encoding="utf-8") if cif_path.exists() else None
        rec = evaluate_single_payload(
            prefix, str(spath.parent), summary, full_data, cif_text, req_text, domain_specs
        )
        seen_keys.add(rec["job_key"])
        results.append(rec)

    # 3. Handle partial batches gracefully: append missing manifest jobs as PENDING_AF3_OUTPUT
    if include_pending and ordered_manifest_jobs:
        for mj in ordered_manifest_jobs:
            if _normalize_job_key(mj) not in seen_keys:
                results.append(_pending_row(mj))

    return results


def write_gate_csv(rows: Sequence[Dict[str, Any]], out_csv: Path) -> None:
    fieldnames = [
        "job_name",
        "e5_af3_verdict",
        "foldx_repair_status",
        "iptm",
        "protein_pair_iptm",
        "pae_min_angstrom",
        "has_clash",
        "ptm",
        "ranking_score",
        "fraction_disordered",
        "gate_reasons",
        "dvl2_d441_plddt",
        "dvl2_d441_partner_dist_A",
        "dvl2_d441_nearest_partner",
        "dvl2_r415_plddt",
        "dvl2_r415_partner_dist_A",
        "dvl2_r415_nearest_partner",
        "key_site_plddts",
        "key_site_partner_dists",
        "source_path",
    ]
    out_csv = Path(out_csv)
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    with open(out_csv, "w", encoding="utf-8", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: row.get(k, "") for k in fieldnames})


def format_summary_table(rows: Sequence[Dict[str, Any]]) -> str:
    if not rows:
        return "No AlphaFold Server *_summary_confidences_0.json outputs found."
    header = (
        f"{'Job Name':<30} {'AF3 Verdict':<18} {'FoldX RepairPDB':<22} {'ipTM':>5} {'P-ipTM':>6} "
        f"{'PAE_m':>6} {'Clsh':>4} {'pTM':>5} {'D441_pL':>7} {'D441_dA':>7} "
        f"{'R415_pL':>7} {'R415_dA':>7}  Partners / Reasons"
    )
    lines = [header, "-" * len(header)]
    for r in rows:
        iptm_s = f"{r['iptm']:.2f}" if r["iptm"] is not None else "-"
        piptm_s = f"{r['protein_pair_iptm']:.2f}" if r["protein_pair_iptm"] is not None else "-"
        pae_s = f"{r['pae_min_angstrom']:.2f}" if r["pae_min_angstrom"] is not None else "-"
        cl_s = f"{r['has_clash']:.0f}" if r["has_clash"] is not None else "-"
        ptm_s = f"{r['ptm']:.2f}" if r["ptm"] is not None else "-"
        d441_pl = f"{r['dvl2_d441_plddt']:.1f}" if r["dvl2_d441_plddt"] != "" else "-"
        d441_d = f"{r['dvl2_d441_partner_dist_A']:.2f}" if r["dvl2_d441_partner_dist_A"] != "" else "-"
        r415_pl = f"{r['dvl2_r415_plddt']:.1f}" if r["dvl2_r415_plddt"] != "" else "-"
        r415_d = f"{r['dvl2_r415_partner_dist_A']:.2f}" if r["dvl2_r415_partner_dist_A"] != "" else "-"
        partners = [
            f"{site.upper()}->{r[f'dvl2_{site}_nearest_partner']}"
            for site in ("d441", "r415") if r[f"dvl2_{site}_nearest_partner"]
        ]
        extra = " | ".join([*partners, r["gate_reasons"]])
        lines.append(
            f"{r['job_name']:<30} {r['e5_af3_verdict']:<18} {r['foldx_repair_status']:<22} "
            f"{iptm_s:>5} {piptm_s:>6} "
            f"{pae_s:>6} {cl_s:>4} {ptm_s:>5} {d441_pl:>7} {d441_d:>7} "
            f"{r415_pl:>7} {r415_d:>7}  {extra}"
        )
    return "\n".join(lines)


def _resolve_default_af3_dir(explicit_dir: Optional[Path]) -> Path:
    if explicit_dir is not None:
        return explicit_dir
    if DEFAULT_AF3_OUTPUTS_DIR.exists():
        return DEFAULT_AF3_OUTPUTS_DIR
    if DEFAULT_AF3_JOBS_DIR.exists():
        return DEFAULT_AF3_JOBS_DIR
    return DEFAULT_AF3_OUTPUTS_DIR


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="Evaluate the AlphaFold 3 criteria of OSF Endpoint E5 for Wave 2 domain jobs."
    )
    ap.add_argument(
        "--af3-dir",
        type=Path,
        default=None,
        help=(
            "Directory containing AlphaFold Server .zip archives or unpacked job directories "
            "(defaults to ~/Desktop/COMAVI_AF3_Wave2_Domain_Outputs, falling back to "
            "~/Desktop/COMAVI_AF3_Wave2_Domain_Jobs if Outputs does not exist)."
        ),
    )
    ap.add_argument(
        "--manifest",
        type=Path,
        default=DEFAULT_MANIFEST,
        help="Path to DOMAIN_OFFSETS_MANIFEST.json for exact chain-offset pLDDT/distance lookup.",
    )
    ap.add_argument(
        "--out-csv",
        type=Path,
        default=DEFAULT_OUT_CSV,
        help="Output audit CSV path.",
    )
    ap.add_argument(
        "--no-pending",
        action="store_true",
        help="Omit manifest jobs not yet downloaded from the output table.",
    )
    args = ap.parse_args(argv)

    target_dir = _resolve_default_af3_dir(args.af3_dir)
    rows = scan_af3_directory(
        target_dir,
        manifest_path=args.manifest,
        include_pending=not args.no_pending,
    )
    write_gate_csv(rows, args.out_csv)
    print(f"Scanned AF3 directory: {target_dir}")
    print(format_summary_table(rows))
    print(f"\nWrote {len(rows)} rows -> {args.out_csv}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
