#!/usr/bin/env python3
"""Stage minimal-domain AlphaFold Server v1 JSONs for CHD Wave 2 structural rescue.

Generates 3 verified batch JSONs + DOMAIN_OFFSETS_MANIFEST.json in both:
  - inputs/chd/af3_wave2_domain_staging/
  - ~/Desktop/COMAVI_AF3_Wave2_Domain_Jobs/

Schema matches Paper 1 ADR 0022 AlphaFold Server uploads
(validation/zn_pilot/af3_inputs/zic3_gli3_apo_vs_holo.json):
  dialect="alphafoldserver", version=1, modelSeeds=["42"],
  proteinChain / ion entries.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import urllib.request
from pathlib import Path
from typing import Any, Dict, List, Tuple

REPO_ROOT = Path(__file__).resolve().parents[1]
CANONICAL_SEQS_PATH = REPO_ROOT / "inputs" / "chd" / "idr_refs" / "canonical_sequences.json"
REPO_OUT_DIR = REPO_ROOT / "inputs" / "chd" / "af3_wave2_domain_staging"
DESKTOP_OUT_DIR = Path.home() / "Desktop" / "COMAVI_AF3_Wave2_Domain_Jobs"
PARTNERS_CACHE_PATH = REPO_OUT_DIR / "uniprot_partners_cache.json"

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")


def sha256_text(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fetch_uniprot_sequence(accession: str) -> Dict[str, Any]:
    url = f"https://rest.uniprot.org/uniprotkb/{accession}.json"
    req = urllib.request.Request(
        url,
        headers={"Accept": "application/json", "User-Agent": "COMAVI-AF3-Wave2-Stager/1.0"},
    )
    with urllib.request.urlopen(req, timeout=30) as resp:
        data = json.loads(resp.read().decode("utf-8"))
    gene_name = data["genes"][0]["geneName"]["value"]
    seq = data["sequence"]["value"]
    return {
        "gene": gene_name,
        "uniprot": accession,
        "length": len(seq),
        "sequence": seq,
        "sequence_sha256": sha256_text(seq),
        "source_url": url,
    }


def load_sequences(offline: bool = False) -> Dict[str, Dict[str, Any]]:
    with open(CANONICAL_SEQS_PATH, "r", encoding="utf-8") as fh:
        base = json.load(fh)

    seqs: Dict[str, Dict[str, Any]] = {}
    for g in ("ZIC3", "KPNA1", "GLI3", "DVL2"):
        entry = base[g]
        seqs[g] = {
            "gene": g,
            "uniprot": entry["uniprot"],
            "length": len(entry["sequence"]),
            "sequence": entry["sequence"],
            "sequence_sha256": sha256_text(entry["sequence"]),
        }

    if PARTNERS_CACHE_PATH.exists():
        with open(PARTNERS_CACHE_PATH, "r", encoding="utf-8") as fh:
            partners = json.load(fh)
    elif offline:
        raise RuntimeError(f"Offline mode requested but missing cache: {PARTNERS_CACHE_PATH}")
    else:
        partners = {
            "VANGL2": fetch_uniprot_sequence("Q9ULK5"),
            "FZD7": fetch_uniprot_sequence("O75084"),
        }
        REPO_OUT_DIR.mkdir(parents=True, exist_ok=True)
        PARTNERS_CACHE_PATH.write_text(json.dumps(partners, indent=2) + "\n", encoding="utf-8")

    seqs.update(partners)
    return seqs


def slice_domain(
    seq_info: Dict[str, Any],
    start_1based: int,
    end_1based: int,
    domain_label: str,
    rationale: str,
) -> Dict[str, Any]:
    full = seq_info["sequence"]
    if not (1 <= start_1based <= end_1based <= len(full)):
        raise ValueError(
            f"{seq_info['gene']} range {start_1based}-{end_1based} out of bounds (len={len(full)})"
        )
    sub = full[start_1based - 1 : end_1based]
    if not set(sub).issubset(STANDARD_AA):
        raise ValueError(f"Non-standard AA in {seq_info['gene']} {start_1based}-{end_1based}")
    return {
        "gene": seq_info["gene"],
        "uniprot": seq_info["uniprot"],
        "domain_label": domain_label,
        "uniprot_start": start_1based,
        "uniprot_end": end_1based,
        "length": len(sub),
        "post_af3_renumber_offset": start_1based - 1,
        "sequence": sub,
        "sequence_sha256": sha256_text(sub),
        "rationale": rationale,
    }


def make_af3_job(
    name: str,
    chain_domains: List[Dict[str, Any]],
    zn_count: int = 0,
    seed: str = "42",
) -> Dict[str, Any]:
    sequences: List[Dict[str, Any]] = [
        {"proteinChain": {"sequence": d["sequence"], "count": 1}} for d in chain_domains
    ]
    if zn_count > 0:
        sequences.append({"ion": {"ion": "ZN", "count": int(zn_count)}})
    return {
        "name": name,
        "modelSeeds": [str(seed)],
        "sequences": sequences,
        "dialect": "alphafoldserver",
        "version": 1,
    }


def validate_af3_batch(jobs: List[Dict[str, Any]], filename: str) -> None:
    if not isinstance(jobs, list) or len(jobs) == 0:
        raise ValueError(f"{filename}: top-level JSON must be a non-empty list")
    seen_names = set()
    for job in jobs:
        for req in ("name", "modelSeeds", "sequences", "dialect", "version"):
            if req not in job:
                raise ValueError(f"{filename}: job missing key '{req}'")
        if job["name"] in seen_names:
            raise ValueError(f"{filename}: duplicate job name '{job['name']}'")
        seen_names.add(job["name"])
        if job["dialect"] != "alphafoldserver" or job["version"] != 1:
            raise ValueError(f"{filename}: invalid dialect/version on {job['name']}")
        if not isinstance(job["modelSeeds"], list) or not all(
            isinstance(s, str) and s.isdigit() for s in job["modelSeeds"]
        ):
            raise ValueError(f"{filename}: modelSeeds must be list of numeric strings")
        for entity in job["sequences"]:
            if "proteinChain" in entity:
                pc = entity["proteinChain"]
                seq = pc["sequence"]
                if not seq or not set(seq).issubset(STANDARD_AA):
                    raise ValueError(f"{filename}: invalid AA sequence in {job['name']}")
                if pc.get("count", 0) < 1:
                    raise ValueError(f"{filename}: invalid proteinChain count in {job['name']}")
            elif "ion" in entity:
                ion = entity["ion"]
                if ion.get("ion") != "ZN" or int(ion.get("count", 0)) < 1:
                    raise ValueError(f"{filename}: invalid ion spec in {job['name']}")
            else:
                raise ValueError(f"{filename}: unexpected sequence entity {entity}")


def verify_key_residues(seqs: Dict[str, Dict[str, Any]]) -> None:
    checks = [
        ("ZIC3", 253, "C"),
        ("ZIC3", 281, "H"),
        ("ZIC3", 286, "H"),
        ("ZIC3", 297, "C"),
        ("ZIC3", 318, "H"),
        ("ZIC3", 323, "T"),
        ("ZIC3", 350, "R"),
        ("ZIC3", 402, "S"),
        ("ZIC3", 405, "K"),
        ("KPNA1", 381, "I"),
        ("GLI3", 482, "C"),
        ("GLI3", 505, "H"),
        ("GLI3", 609, "C"),
        ("GLI3", 632, "H"),
        ("DVL2", 415, "R"),
        ("DVL2", 441, "D"),
    ]
    for gene, pos, expected in checks:
        actual = seqs[gene]["sequence"][pos - 1]
        if actual != expected:
            raise AssertionError(f"{gene} pos {pos}: expected {expected}, got {actual}")
    assert seqs["FZD7"]["sequence"][551:557] == "KTLQSW", "FZD7 KTXXXW motif mismatch"
    assert seqs["VANGL2"]["sequence"][517:521] == "ETSV", "VANGL2 PDZ-binding motif mismatch"


def main(argv: List[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description="Stage Wave 2 minimal-domain AF3 server JSONs.")
    ap.add_argument("--offline", action="store_true", help="Require cached partner sequences only.")
    args = ap.parse_args(argv)

    seqs = load_sequences(offline=args.offline)
    verify_key_residues(seqs)

    # Exact pLDDT >= 50 / UniProt domain slices
    d_zic3_zf = slice_domain(
        seqs["ZIC3"],
        240,
        420,
        "ZIC3_ZF1_5",
        "UniProt ZF1-5 (251-410) + bipartite NLS (297-322, 330-352); matches Paper 1 ADR 0022 ZIC3 domain (240-420)",
    )
    d_kpna1_arm = slice_domain(
        seqs["KPNA1"],
        80,
        507,
        "KPNA1_ARM1_10_core",
        "Ordered ARM1-10 core (local kpna1.pdb pLDDT >= 50: 80-507; strips autoinhibitory IBB 1-57, flexible linker 58-79, and C-tail 508-538; covers I381L)",
    )
    d_gli3_zf = slice_domain(
        seqs["GLI3"],
        476,
        637,
        "GLI3_ZF1_5",
        "Ordered C2H2 ZF1-5 domain (local gli3.pdb pLDDT >= 50: 476-637; UniProt ZF1-5 480-632; strips N/C IDRs)",
    )
    d_dvl2_dep = slice_domain(
        seqs["DVL2"],
        414,
        511,
        "DVL2_DEP",
        "Ordered DEP domain (local fold_dvl2_model_0.cif pLDDT >= 50: 414-511; UniProt DEP 433-507 + ordered N-helix 414-432; covers D441Y and R415Q)",
    )
    d_vangl2_cterm = slice_domain(
        seqs["VANGL2"],
        239,
        521,
        "VANGL2_Cterm_cyto",
        "UniProt Q9ULK5 cytoplasmic C-terminal domain immediately post-TM4 (239-521, ending at ETSV PDZ-binding motif)",
    )
    d_fzd7_7tm_ctail = slice_domain(
        seqs["FZD7"],
        257,
        574,
        "FZD7_7TM_ICL3_KTXXXW",
        "UniProt O75084 7TM + cytoplasmic ICL3 (445-470) + C-tail (550-574, KTLQSW at 552-557) preserving native 3D DEP docking surface",
    )
    d_fzd7_ctail = slice_domain(
        seqs["FZD7"],
        545,
        574,
        "FZD7_KTXXXW_ctail_peptide",
        "UniProt O75084 minimal cytoplasmic C-tail (545-574; 5-aa TM7 exit anchor + KTLQSW motif 552-557 + C-term PDZ-binding motif)",
    )

    batches: Dict[str, Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]] = {
        "zic3_zf_kpna1_arm.json": (
            [
                make_af3_job("zic3_zf_kpna1_arm_holo5zn", [d_zic3_zf, d_kpna1_arm], zn_count=5),
                make_af3_job("zic3_zf_kpna1_arm_apo", [d_zic3_zf, d_kpna1_arm], zn_count=0),
            ],
            [d_zic3_zf, d_kpna1_arm],
        ),
        "zic3_zf_gli3_zf.json": (
            [
                make_af3_job("zic3_zf_gli3_zf_holo10zn", [d_zic3_zf, d_gli3_zf], zn_count=10),
                make_af3_job("zic3_zf_gli3_zf_apo", [d_zic3_zf, d_gli3_zf], zn_count=0),
            ],
            [d_zic3_zf, d_gli3_zf],
        ),
        "dvl2_dep_pcp_exploratory.json": (
            [
                make_af3_job("dvl2_dep_vangl2_cterm", [d_dvl2_dep, d_vangl2_cterm], zn_count=0),
                make_af3_job("dvl2_dep_fzd7_7tm_icl3_ctail", [d_dvl2_dep, d_fzd7_7tm_ctail], zn_count=0),
                make_af3_job("dvl2_dep_fzd7_ctail_ktxxxw", [d_dvl2_dep, d_fzd7_ctail], zn_count=0),
            ],
            [d_dvl2_dep, d_vangl2_cterm, d_fzd7_7tm_ctail, d_fzd7_ctail],
        ),
    }

    REPO_OUT_DIR.mkdir(parents=True, exist_ok=True)
    DESKTOP_OUT_DIR.mkdir(parents=True, exist_ok=True)

    manifest: Dict[str, Any] = {
        "schema_reference": "validation/zn_pilot/af3_inputs/zic3_gli3_apo_vs_holo.json",
        "dialect": "alphafoldserver",
        "version": 1,
        "model_seed": "42",
        "files": {},
    }

    for fname, (jobs, domains) in batches.items():
        validate_af3_batch(jobs, fname)
        repo_path = REPO_OUT_DIR / fname
        desk_path = DESKTOP_OUT_DIR / fname
        payload = json.dumps(jobs, indent=2) + "\n"
        repo_path.write_text(payload, encoding="utf-8")
        shutil.copy2(repo_path, desk_path)
        assert sha256_file(repo_path) == sha256_file(desk_path)

        manifest["files"][fname] = {
            "sha256": sha256_file(repo_path),
            "n_jobs": len(jobs),
            "jobs": [
                {
                    "name": j["name"],
                    "n_protein_chains": sum(1 for s in j["sequences"] if "proteinChain" in s),
                    "total_aa": sum(
                        len(s["proteinChain"]["sequence"])
                        for s in j["sequences"]
                        if "proteinChain" in s
                    ),
                    "zn_ions": sum(
                        int(s["ion"]["count"]) for s in j["sequences"] if "ion" in s
                    ),
                }
                for j in jobs
            ],
            "domains": [
                {k: v for k, v in d.items() if k != "sequence"} for d in domains
            ],
        }

    mpath_repo = REPO_OUT_DIR / "DOMAIN_OFFSETS_MANIFEST.json"
    mpath_desk = DESKTOP_OUT_DIR / "DOMAIN_OFFSETS_MANIFEST.json"
    mtxt = json.dumps(manifest, indent=2) + "\n"
    mpath_repo.write_text(mtxt, encoding="utf-8")
    shutil.copy2(mpath_repo, mpath_desk)

    print(mtxt)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
