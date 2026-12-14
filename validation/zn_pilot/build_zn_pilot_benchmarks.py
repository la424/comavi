#!/usr/bin/env python3
"""Programmatically curate and lock ADR-0022 Arm 1 & Arm 2 benchmarks with provenance and SHA-256 hashes.

Fetches all primary data from public APIs (gnomAD v4 GraphQL, NCBI ClinVar E-utilities,
EBI Proteins Variation API, MaveDB REST API, protddg-bench p53 / RCSB PDB) and verifies
every wild-type amino acid against local/downloaded 3D structures before writing frozen CSVs
and AlphaFold Server batch JSON inputs.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import pathlib
import re
import shutil
import urllib.parse
import urllib.request
from typing import Any

import numpy as np
from Bio.Data.IUPACData import protein_letters_3to1
from Bio.PDB import MMCIFParser, PDBParser
from Bio.PDB.SASA import ShrakeRupley

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
PILOT_DIR = pathlib.Path(__file__).resolve().parent
AF3_INPUTS_DIR = PILOT_DIR / "af3_inputs"
STRUCTURES_DIR = PILOT_DIR / "structures"

# Structures root: --structures-dir, else $COMAVI_STRUCTURES_DIR, else <repo>/structures
# (same resolution and layout as src/comavi/paths.py and the Zenodo bundle).
STRUCTURES_ENV = "COMAVI_STRUCTURES_DIR"
ZN_PILOT_SUBDIR = "zn_pilot_af3_structures"


def structures_root(cli_value: "str | os.PathLike[str] | None" = None) -> pathlib.Path:
    if cli_value:
        return pathlib.Path(cli_value).expanduser().resolve()
    env = os.environ.get(STRUCTURES_ENV)
    if env:
        return pathlib.Path(env).expanduser().resolve()
    return pathlib.Path(__file__).resolve().parents[2] / "structures"


def _rel(path: pathlib.Path) -> str:
    """Repository-relative path for the provenance manifest (no machine-specific prefix)."""
    try:
        return pathlib.Path(path).resolve().relative_to(REPO_ROOT).as_posix()
    except ValueError:
        return pathlib.Path(path).name


def af3_staging_dir(root: pathlib.Path) -> pathlib.Path:
    """Folder holding AF3 Server jobs/outputs for the pilot (copies of the AF3 JSON go here)."""
    return root / ZN_PILOT_SUBDIR


def zic3_cif_candidates(root: pathlib.Path) -> list[pathlib.Path]:
    return [root / ZN_PILOT_SUBDIR / "fold_zic3_model_0.cif", root / "table1_af3_structures" / "fold_zic3_model_0.cif"]


STRUCTURES_ROOT = structures_root()

UA = {"User-Agent": "COMAVI-v9-ZnPilot/1.0 (ADR-0022 reproducible benchmark curation)"}

THREE_TO_ONE = {k.upper(): v.upper() for k, v in protein_letters_3to1.items()}
AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}

# Tien et al. 2013 (PLoS ONE 8:e80635) theoretical maximum ASA (Å^2)
TIEN_MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "E": 223.0, "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}

# Exact Grantham (1974, Science 185:862-864) physicochemical distance matrix (subset for conservative checks)
GRANTHAM = {
    ("A", "V"): 64, ("V", "A"): 64,
    ("S", "A"): 99, ("A", "S"): 99,
    ("D", "E"): 45, ("E", "D"): 45,
    ("K", "R"): 26, ("R", "K"): 26,
    ("I", "V"): 29, ("V", "I"): 29,
    ("I", "L"): 5,  ("L", "I"): 5,
    ("L", "V"): 32, ("V", "L"): 32,
    ("N", "D"): 23, ("D", "N"): 23,
    ("Q", "E"): 29, ("E", "Q"): 29,
    ("S", "T"): 58, ("T", "S"): 58,
    ("M", "L"): 15, ("L", "M"): 15,
    ("M", "I"): 10, ("I", "M"): 10,
    ("Y", "F"): 22, ("F", "Y"): 22,
    ("Q", "R"): 43, ("R", "Q"): 43,
}

ZIC3_CANONICAL_ZFS: dict[str, tuple[tuple[int, str], ...]] = {
    "ZF1": ((253, "CYS"), (268, "CYS"), (281, "HIS"), (286, "HIS")),
    "ZF2": ((297, "CYS"), (302, "CYS"), (318, "HIS"), (322, "HIS")),
    "ZF3": ((330, "CYS"), (335, "CYS"), (348, "HIS"), (352, "HIS")),
    "ZF4": ((360, "CYS"), (365, "CYS"), (378, "HIS"), (382, "HIS")),
    "ZF5": ((390, "CYS"), (393, "CYS"), (406, "HIS"), (410, "HIS")),
}
ZIC3_COORD_POSITIONS = {pos for q in ZIC3_CANONICAL_ZFS.values() for pos, _ in q}

# Locked Arm 1 pathogenic controls (exact is_zn_ligand specification per ADR-0022)
ARM1_PATHOGENIC_CONTROLS = [
    ("C253S", True,  "ZF1", "ZF1 Zn-ligand (Cys); primary rescue target"),
    ("H281Y", True,  "ZF1", "ZF1 Zn-ligand (His); primary rescue target"),
    ("H286R", False, "ZF1", "ZF1 His / NLS-NES trafficking control (non-ligand per ADR-0022 role)"),
    ("C297F", True,  "ZF2", "ZF2 Zn-ligand (Cys); strongly destabilizing control"),
    ("H318N", True,  "ZF2", "ZF2 Zn-ligand (His); monomer rescue + gli3 binding"),
    ("T323M", False, "ZF2", "ZF2-ZF3 linker (non-ligand interface control)"),
    ("R350G", False, "ZF3", "ZF3 intra-His loop (non-ligand destabilizing/interface control)"),
    ("S402P", False, "ZF5", "ZF5 alpha-helix (non-ligand gli3 interface control)"),
    ("K405E", False, "ZF5", "ZF5 alpha-helix (non-ligand gli3 interface control)"),
]

# Pre-registered Domainome 1.0 C2H2 domains (MaveDB REST API)
ARM2A_DOMAINS = [
    {
        "urn": "urn:mavedb:00001188-a-1",
        "gene": "ZNF292",
        "zn_ligand_positions": [2, 7, 20, 24],
        "core_positions": [4, 6, 17],
        "surface_positions": [3, 12, 22],
    },
    {
        "urn": "urn:mavedb:00001190-a-1",
        "gene": "ZNF711",
        "zn_ligand_positions": [2, 5, 18, 22],
        "core_positions": [1, 9, 15],
        "surface_positions": [7, 12, 20],
    },
    {
        "urn": "urn:mavedb:00000808-a-1",
        "gene": "FEZF1",
        "zn_ligand_positions": [2, 5, 18, 22],
        "core_positions": [4, 9, 14],
        "surface_positions": [3, 10, 19],
    },
]


def sha256_file(path: pathlib.Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fetch_text(url: str, *, method: str = "GET", body: bytes | None = None, headers: dict[str, str] | None = None, timeout: int = 45) -> str:
    hdrs = dict(UA)
    if headers:
        hdrs.update(headers)
    req = urllib.request.Request(url, data=body, headers=hdrs, method=method)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def fetch_json(url: str, *, method: str = "GET", body: bytes | None = None, headers: dict[str, str] | None = None, timeout: int = 45) -> Any:
    return json.loads(fetch_text(url, method=method, body=body, headers=headers, timeout=timeout))


def _zf_of_pos(pos: int) -> str:
    if 251 <= pos <= 289:
        return "ZF1"
    if 290 <= pos <= 326:
        return "ZF2"
    if 327 <= pos <= 356:
        return "ZF3"
    if 357 <= pos <= 386:
        return "ZF4"
    if 387 <= pos <= 415:
        return "ZF5"
    return "OUT"


def build_arm1_zic3() -> tuple[pathlib.Path, dict[str, Any]]:
    candidates = zic3_cif_candidates(STRUCTURES_ROOT)
    cif_path = next((p for p in candidates if p.is_file()), None)
    if cif_path is None:
        raise FileNotFoundError(
            f"Could not find fold_zic3_model_0.cif in {[str(c) for c in candidates]}; "
            f"pass --structures-dir or set {STRUCTURES_ENV}"
        )
    cif_sha = sha256_file(cif_path)

    struct = MMCIFParser(QUIET=True).get_structure("zic3", str(cif_path))
    model = next(struct.get_models())
    chain = model["A"]
    ShrakeRupley().compute(model, level="R")

    # Compute the 5 canonical ZIC3 ZN pocket centroids from coordinating atoms (SG for CYS, NE2 for HIS)
    zf_centroids: dict[str, tuple[float, float, float]] = {}
    for zf, quartet in ZIC3_CANONICAL_ZFS.items():
        pts = []
        for pos, rname in quartet:
            res = chain[(" ", pos, " ")]
            if res.get_resname().strip().upper() != rname:
                raise ValueError(f"ZIC3 CIF mismatch at {pos}: expected {rname}, got {res.get_resname()}")
            aname = "SG" if rname == "CYS" else "NE2"
            pts.append(tuple(float(v) for v in res[aname].get_coord()))
        zf_centroids[zf] = tuple(sum(p[i] for p in pts) / len(pts) for i in range(3))

    def res_metrics(pos: int) -> tuple[str, float, float, float]:
        res = chain[(" ", pos, " ")]
        wt = THREE_TO_ONE[res.get_resname().strip().upper()]
        plddt = float(res["CA"].get_bfactor())
        rsasa = float(res.sasa) / TIEN_MAX_ASA[wt]
        min_d = min(
            math.dist(tuple(float(v) for v in atom.get_coord()), c)
            for atom in res
            if (atom.element or "").strip().upper() not in ("H", "D")
            for c in zf_centroids.values()
        )
        return wt, plddt, rsasa, min_d

    # 1. Query ClinVar E-utilities for Benign / Likely Benign missense alleles in ZIC3 (251-415)
    clinvar_benign: list[dict[str, Any]] = []
    clinvar_plp_set: set[str] = set()
    cv_term = urllib.parse.quote('ZIC3[gene] AND ("benign"[clinsig] OR "likely benign"[clinsig])')
    es = fetch_json(
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term={cv_term}&retmax=250&retmode=json"
    )
    cv_ids = es.get("esearchresult", {}).get("idlist", [])
    for start in range(0, len(cv_ids), 80):
        batch = cv_ids[start : start + 80]
        if not batch:
            continue
        sm = fetch_json(
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id={','.join(batch)}&retmode=json"
        ).get("result", {})
        for cid in batch:
            rec = sm.get(cid, {})
            title = rec.get("title", "")
            sig = (rec.get("germline_classification") or {}).get("description", "")
            m = re.search(r"NM_003413\.\d+\(ZIC3\):c\.[^ ]+ \(p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})\)", title)
            if not m:
                continue
            pos = int(m.group(2))
            if not (251 <= pos <= 415):
                continue
            wt, alt = AA3_TO_1.get(m.group(1), ""), AA3_TO_1.get(m.group(3), "")
            if not wt or not alt or wt == alt:
                continue
            mut = f"{wt}{pos}{alt}"
            if "pathogenic" in sig.lower():
                clinvar_plp_set.add(mut)
            elif "benign" in sig.lower() and "uncertain" not in sig.lower() and "conflicting" not in sig.lower():
                if pos not in ZIC3_COORD_POSITIONS:
                    cif_wt, plddt, rsasa, dzn = res_metrics(pos)
                    if cif_wt == wt:
                        clinvar_benign.append({
                            "mutation": mut,
                            "position": pos,
                            "wt_aa": wt,
                            "alt_aa": alt,
                            "clinvar_id": cid,
                            "clinvar_sig": sig,
                            "plddt": plddt,
                            "rsasa": rsasa,
                            "dzn": dzn,
                        })

    # Also query ClinVar P/LP to guarantee zero overlap with any selected negative control
    plp_term = urllib.parse.quote('ZIC3[gene] AND ("pathogenic"[clinsig] OR "likely pathogenic"[clinsig])')
    es_p = fetch_json(
        f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=clinvar&term={plp_term}&retmax=250&retmode=json"
    )
    plp_ids = es_p.get("esearchresult", {}).get("idlist", [])
    for start in range(0, len(plp_ids), 80):
        batch = plp_ids[start : start + 80]
        if not batch:
            continue
        sm = fetch_json(
            f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=clinvar&id={','.join(batch)}&retmode=json"
        ).get("result", {})
        for cid in batch:
            title = sm.get(cid, {}).get("title", "")
            m = re.search(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", title)
            if m and m.group(1) in AA3_TO_1 and m.group(3) in AA3_TO_1:
                clinvar_plp_set.add(f"{AA3_TO_1[m.group(1)]}{int(m.group(2))}{AA3_TO_1[m.group(3)]}")

    # 2. Query gnomAD v4 GraphQL for canonical ENST00000287538 missense alleles in 251-415
    gq = {
        "query": """
        query {
          gene(gene_symbol: "ZIC3", reference_genome: GRCh38) {
            canonical_transcript_id
            variants(dataset: gnomad_r4) {
              variant_id
              hgvsp
              hgvsc
              transcript_id
              consequence
              exome { ac an ac_hemi af }
              genome { ac an ac_hemi af }
            }
          }
        }
        """
    }
    gdata = fetch_json(
        "https://gnomad.broadinstitute.org/api",
        method="POST",
        body=json.dumps(gq).encode("utf-8"),
        headers={"Content-Type": "application/json"},
    )
    canon_tx = gdata["data"]["gene"]["canonical_transcript_id"]
    gnomad_candidates: list[dict[str, Any]] = []
    path_muts = {m for m, _, _, _ in ARM1_PATHOGENIC_CONTROLS}
    for v in gdata["data"]["gene"]["variants"]:
        if v.get("transcript_id") != canon_tx or v.get("consequence") != "missense_variant":
            continue
        m = re.search(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", v.get("hgvsp") or "")
        if not m:
            continue
        pos = int(m.group(2))
        if not (251 <= pos <= 415) or pos in ZIC3_COORD_POSITIONS:
            continue
        wt, alt = AA3_TO_1[m.group(1)], AA3_TO_1[m.group(3)]
        mut = f"{wt}{pos}{alt}"
        if mut in path_muts or mut in clinvar_plp_set:
            continue
        cif_wt, plddt, rsasa, dzn = res_metrics(pos)
        if cif_wt != wt:
            continue
        ex = v.get("exome") or {}
        ge = v.get("genome") or {}
        ac = (ex.get("ac") or 0) + (ge.get("ac") or 0)
        an = (ex.get("an") or 0) + (ge.get("an") or 0)
        hemi = (ex.get("ac_hemi") or 0) + (ge.get("ac_hemi") or 0)
        af = ac / an if an else 0.0
        # Strict high-confidence population negative filter: hemizygous male carrier(s), AC>=2,
        # distal from Zn pockets (>8 Å), ordered (pLDDT>=70), non-proline/non-cysteine substitution
        if hemi >= 1 and ac >= 2 and dzn > 8.0 and plddt >= 70.0 and wt not in ("C", "P") and alt not in ("C", "P"):
            gnomad_candidates.append({
                "mutation": mut,
                "position": pos,
                "wt_aa": wt,
                "alt_aa": alt,
                "variant_id": v["variant_id"],
                "ac": ac,
                "ac_hemi": hemi,
                "af": af,
                "plddt": plddt,
                "rsasa": rsasa,
                "dzn": dzn,
                "grantham": GRANTHAM.get((wt, alt), ""),
            })
    gnomad_candidates.sort(key=lambda x: (-x["ac_hemi"], -x["ac"], -x["rsasa"], x["position"]))

    # Select up to 3 cleanest gnomAD hemizygous controls (distinct residues, distal >8Å, ordered)
    selected_neg: list[dict[str, Any]] = []
    used_neg_pos: set[int] = set()

    for cb in clinvar_benign:
        if len(selected_neg) >= 8:
            break
        if cb["position"] in used_neg_pos:
            continue
        used_neg_pos.add(cb["position"])
        selected_neg.append({
            "mutation": cb["mutation"],
            "position": cb["position"],
            "wt_aa": cb["wt_aa"],
            "alt_aa": cb["alt_aa"],
            "zf_region": _zf_of_pos(cb["position"]),
            "role": "negative_control",
            "is_zn_ligand": False,
            "control_source": "clinvar_benign",
            "grch38_allele": f"ClinVar:{cb['clinvar_id']}",
            "gnomad_ac": "",
            "gnomad_ac_hemi": "",
            "gnomad_af": "",
            "grantham_distance": GRANTHAM.get((cb["wt_aa"], cb["alt_aa"]), ""),
            "plddt_apo_cif": round(cb["plddt"], 2),
            "rsasa_apo_cif": round(cb["rsasa"], 3),
            "min_zn_pocket_dist_angstrom": round(cb["dzn"], 2),
            "wt_verified_against_cif": True,
            "provenance_note": f"ClinVar {cb['clinvar_id']} ({cb['clinvar_sig']})",
        })

    # Add up to 3 cleanest gnomAD v4 hemizygous controls (distinct ZFs, distal >8 Å, ordered, rSASA >= 0.38)
    gnomad_cap = max(0, min(3, 8 - len(selected_neg)))
    used_gnomad_zfs: set[str] = set()
    for gc in gnomad_candidates:
        if len([x for x in selected_neg if x["control_source"] == "gnomad"]) >= gnomad_cap:
            break
        if gc["position"] in used_neg_pos:
            continue
        zf_g = _zf_of_pos(gc["position"])
        if gc["rsasa"] < 0.38 or zf_g in used_gnomad_zfs:
            continue
        used_gnomad_zfs.add(zf_g)
        used_neg_pos.add(gc["position"])
        selected_neg.append({
            "mutation": gc["mutation"],
            "position": gc["position"],
            "wt_aa": gc["wt_aa"],
            "alt_aa": gc["alt_aa"],
            "zf_region": _zf_of_pos(gc["position"]),
            "role": "negative_control",
            "is_zn_ligand": False,
            "control_source": "gnomad",
            "grch38_allele": f"chr{gc['variant_id']}",
            "gnomad_ac": gc["ac"],
            "gnomad_ac_hemi": gc["ac_hemi"],
            "gnomad_af": f"{gc['af']:.3e}",
            "grantham_distance": gc["grantham"],
            "plddt_apo_cif": round(gc["plddt"], 2),
            "rsasa_apo_cif": round(gc["rsasa"], 3),
            "min_zn_pocket_dist_angstrom": round(gc["dzn"], 2),
            "wt_verified_against_cif": True,
            "provenance_note": f"gnomAD v4 {canon_tx} AC={gc['ac']} ac_hemi={gc['ac_hemi']} AF={gc['af']:.2e}; non-ClinVar-P/LP",
        })

    # 3. Supplement up to 8 total negative controls with conservative solvent-exposed surface substitutions
    # Criteria: rSASA > 0.45, dZN > 8.0 Å from all 5 ZN pockets, Grantham <= 45, pLDDT >= 75, non-coord, non-pathogenic
    # One per ZF1-ZF5 for balanced ordered-ZF coverage
    surface_plan = [
        (265, "K", "R"),  # ZF1, Grantham=26
        (310, "K", "R"),  # ZF2, Grantham=26
        (356, "K", "R"),  # ZF3, Grantham=26
        (376, "K", "R"),  # ZF4, Grantham=26
        (411, "E", "D"),  # ZF5, Grantham=45
        (291, "E", "D"),  # ZF2 backup, Grantham=45
        (293, "N", "D"),  # ZF2 backup, Grantham=23
        (313, "Y", "F"),  # ZF2 backup, Grantham=22
    ]
    for pos, exp_wt, alt in surface_plan:
        if len(selected_neg) >= 8:
            break
        if pos in used_neg_pos or pos in ZIC3_COORD_POSITIONS:
            continue
        cif_wt, plddt, rsasa, dzn = res_metrics(pos)
        gdist = GRANTHAM[(exp_wt, alt)]
        assert cif_wt == exp_wt, f"Surface control WT mismatch at {pos}: {cif_wt} vs {exp_wt}"
        assert rsasa > 0.45, f"rSASA <= 0.45 at {pos}: {rsasa}"
        assert dzn > 8.0, f"dZN <= 8.0 at {pos}: {dzn}"
        assert gdist <= 45, f"Grantham > 45 for {exp_wt}->{alt}: {gdist}"
        assert plddt >= 75.0, f"pLDDT < 75 at {pos}: {plddt}"
        mut = f"{exp_wt}{pos}{alt}"
        assert mut not in clinvar_plp_set and mut not in path_muts
        used_neg_pos.add(pos)
        selected_neg.append({
            "mutation": mut,
            "position": pos,
            "wt_aa": exp_wt,
            "alt_aa": alt,
            "zf_region": _zf_of_pos(pos),
            "role": "negative_control",
            "is_zn_ligand": False,
            "control_source": "conservative_surface_control",
            "grch38_allele": "synthetic_surface_control",
            "gnomad_ac": "",
            "gnomad_ac_hemi": "",
            "gnomad_af": "",
            "grantham_distance": gdist,
            "plddt_apo_cif": round(plddt, 2),
            "rsasa_apo_cif": round(rsasa, 3),
            "min_zn_pocket_dist_angstrom": round(dzn, 2),
            "wt_verified_against_cif": True,
            "provenance_note": f"Ordered ZF surface control (rSASA={rsasa:.3f}>0.45, dZN={dzn:.2f}Å>8Å, Grantham={gdist}<=45)",
        })

    assert len(selected_neg) == 8, f"Expected 8 negative controls, got {len(selected_neg)}"

    # Assemble full Arm 1 rows: 9 pathogenic controls + 8 negative controls
    rows: list[dict[str, Any]] = []
    for mut, is_lig, zf, note in ARM1_PATHOGENIC_CONTROLS:
        wt, pos, alt = mut[0], int(mut[1:-1]), mut[-1]
        cif_wt, plddt, rsasa, dzn = res_metrics(pos)
        assert cif_wt == wt, f"Pathogenic control WT mismatch at {mut}: CIF has {cif_wt}"
        rows.append({
            "variant_id": f"ZIC3_{mut}",
            "gene": "ZIC3",
            "uniprot_id": "O60481",
            "chain_id": "A",
            "mutation": mut,
            "position": pos,
            "wt_aa": wt,
            "alt_aa": alt,
            "zf_region": zf,
            "role": "pathogenic_control",
            "is_zn_ligand": is_lig,
            "control_source": "chd_pathogenic_benchmark",
            "grch38_allele": "",
            "gnomad_ac": "",
            "gnomad_ac_hemi": "",
            "gnomad_af": "",
            "grantham_distance": "",
            "plddt_apo_cif": round(plddt, 2),
            "rsasa_apo_cif": round(rsasa, 3),
            "min_zn_pocket_dist_angstrom": round(dzn, 2),
            "wt_verified_against_cif": True,
            "structure_ref": cif_path.name,
            "structure_sha256": cif_sha[:16],
            "provenance_note": note,
        })

    selected_neg.sort(key=lambda r: r["position"])
    for neg in selected_neg:
        rows.append({
            "variant_id": f"ZIC3_{neg['mutation']}",
            "gene": "ZIC3",
            "uniprot_id": "O60481",
            "chain_id": "A",
            "structure_ref": cif_path.name,
            "structure_sha256": cif_sha[:16],
            **neg,
        })

    out_csv = PILOT_DIR / "arm1_zic3_variants.csv"
    fieldnames = [
        "variant_id", "gene", "uniprot_id", "chain_id", "mutation", "position", "wt_aa", "alt_aa",
        "zf_region", "role", "is_zn_ligand", "control_source", "grch38_allele",
        "gnomad_ac", "gnomad_ac_hemi", "gnomad_af", "grantham_distance",
        "plddt_apo_cif", "rsasa_apo_cif", "min_zn_pocket_dist_angstrom",
        "wt_verified_against_cif", "structure_ref", "structure_sha256", "provenance_note",
    ]
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)

    summary = {
        "csv": _rel(out_csv),
        "sha256": sha256_file(out_csv),
        "n_total": len(rows),
        "n_pathogenic": sum(1 for r in rows if r["role"] == "pathogenic_control"),
        "n_pathogenic_zn_ligand": sum(1 for r in rows if r["role"] == "pathogenic_control" and r["is_zn_ligand"]),
        "n_negative": sum(1 for r in rows if r["role"] == "negative_control"),
        "negative_by_source": {
            src: sum(1 for r in rows if r["control_source"] == src)
            for src in ("clinvar_benign", "gnomad", "conservative_surface_control")
        },
        "clinvar_benign_found_in_251_415": len(clinvar_benign),
        "gnomad_hemizygous_candidates_in_251_415": len(gnomad_candidates),
    }
    return out_csv, summary


def _pick_stratified_at_position(
    candidates: list[dict[str, Any]],
    target_quantile: float,
    preferred_alts: tuple[str, ...] = (),
) -> dict[str, Any]:
    """Deterministically choose a high-precision single missense mutation near target score quantile."""
    # Filter to well-measured variants (sigma <= 0.35), falling back if needed
    good = [c for c in candidates if c["sigma"] <= 0.35] or candidates
    good.sort(key=lambda c: (c["score"], c["alt_aa"]))
    scores = [c["score"] for c in good]
    q_val = float(np.quantile(scores, target_quantile))
    # Sort by closeness to target quantile, lightly breaking ties by preferred_alts / lower sigma
    good.sort(key=lambda c: (abs(c["score"] - q_val), 0 if c["alt_aa"] in preferred_alts else 1, c["sigma"], c["alt_aa"]))
    return good[0]


def build_arm2a_domainome() -> tuple[pathlib.Path, pathlib.Path, dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    af3_jobs: list[dict[str, Any]] = []
    per_domain_counts: dict[str, Any] = {}

    for spec in ARM2A_DOMAINS:
        urn = spec["urn"]
        gene = spec["gene"]
        meta = fetch_json(f"https://api.mavedb.org/api/v1/score-sets/{urn}")
        tg = meta["targetGenes"][0]
        seq = tg["targetSequence"]["sequence"].strip().upper()
        ext = (tg.get("externalIdentifiers") or [{}])[0]
        uniprot_id = (ext.get("identifier") or {}).get("identifier", "")
        uniprot_offset = int(ext.get("offset") or 0)
        pubs = meta.get("primaryPublicationIdentifiers") or [{}]
        primary_doi = pubs[0].get("doi", "10.1101/2024.04.26.591310")

        scores_txt = fetch_text(f"https://api.mavedb.org/api/v1/score-sets/{urn}/scores")
        parsed_by_pos: dict[int, list[dict[str, Any]]] = {}
        for rec in csv.DictReader(io.StringIO(scores_txt)):
            sc = rec.get("score", "")
            sg = rec.get("sigma", "")
            if sc in ("", "NA", "NaN") or sg in ("", "NA", "NaN"):
                continue
            m = re.fullmatch(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})", rec.get("hgvs_pro", ""))
            if not m:
                continue
            wt, pos, alt = AA3_TO_1.get(m.group(1), ""), int(m.group(2)), AA3_TO_1.get(m.group(3), "")
            if not wt or not alt or wt == alt:
                continue
            assert seq[pos - 1] == wt, f"Sequence mismatch {gene} {pos}: {seq[pos-1]} vs {wt}"
            parsed_by_pos.setdefault(pos, []).append({
                "accession": rec["accession"],
                "hgvs_pro": rec["hgvs_pro"],
                "position": pos,
                "wt_aa": wt,
                "alt_aa": alt,
                "mutation": f"{wt}{pos}{alt}",
                "score": float(sc),
                "sigma": float(sg),
                "raw_score": float(rec["raw_score"]) if rec.get("raw_score") not in ("", "NA", "NaN") else None,
            })

        # Select 4 Zn-coordinating mutations (1 per canonical Cys/His position: low, lower-mid, upper-mid, high quantile)
        lig_quantiles = [0.10, 0.30, 0.55, 0.80]
        domain_selected: list[tuple[dict[str, Any], bool, str]] = []
        for idx, lpos in enumerate(spec["zn_ligand_positions"]):
            assert seq[lpos - 1] in ("C", "H"), f"Expected C/H at {gene} pos {lpos}, got {seq[lpos-1]}"
            pref = ("S", "A", "R", "Y") if seq[lpos - 1] == "C" else ("Y", "N", "R", "A")
            picked = _pick_stratified_at_position(parsed_by_pos[lpos], lig_quantiles[idx], preferred_alts=pref)
            domain_selected.append((picked, True, "zn_coordinating_ligand"))

        # Select 3 hydrophobic-core / structural-turn mutations (strongly destabilizing, moderate, near-neutral)
        core_quantiles = [0.10, 0.40, 0.75]
        for idx, cpos in enumerate(spec["core_positions"]):
            assert cpos not in spec["zn_ligand_positions"]
            picked = _pick_stratified_at_position(parsed_by_pos[cpos], core_quantiles[idx])
            domain_selected.append((picked, False, "non_ligand_core"))

        # Select 3 surface mutations (destabilizing tail, median, benign/near-WT)
        surf_quantiles = [0.15, 0.50, 0.85]
        for idx, spos in enumerate(spec["surface_positions"]):
            assert spos not in spec["zn_ligand_positions"]
            picked = _pick_stratified_at_position(parsed_by_pos[spos], surf_quantiles[idx])
            domain_selected.append((picked, False, "non_ligand_surface"))

        domain_selected.sort(key=lambda item: (item[0]["position"], item[0]["alt_aa"]))
        for picked, is_lig, sclass in domain_selected:
            rows.append({
                "record_id": f"{gene}_A_{picked['mutation']}",
                "system_id": f"{gene}_{uniprot_id}_{uniprot_offset}",
                "gene": gene,
                "uniprot_id": uniprot_id,
                "uniprot_offset": uniprot_offset,
                "mavedb_urn": urn,
                "mavedb_accession": picked["accession"],
                "af3_apo_job_name": f"{gene.lower()}_c2h2_apo",
                "af3_holo_job_name": f"{gene.lower()}_c2h2_holo_1zn",
                "chain_id": "A",
                "domain_length": len(seq),
                "domain_sequence": seq,
                "mutation": picked["mutation"],
                "hgvs_pro": picked["hgvs_pro"],
                "position": picked["position"],
                "wt_aa": picked["wt_aa"],
                "alt_aa": picked["alt_aa"],
                "is_zn_ligand": is_lig,
                "structural_class": sclass,
                "mavedb_score": round(picked["score"], 6),
                "mavedb_sigma": round(picked["sigma"], 6),
                "mavedb_raw_score": round(picked["raw_score"], 6) if picked["raw_score"] is not None else "",
                "exp_destabilization_proxy": round(-picked["score"], 6),
                "score_sign_convention": "negative_mavedb_score_is_destabilizing;exp_destabilization_proxy=-mavedb_score",
                "assay_type": "DHFR_aPCA_cellular_abundance (Human Domainome 1.0)",
                "primary_doi": primary_doi,
            })

        # Append paired apo and holo (+1 ZN) AlphaFold Server jobs (string modelSeeds: ["42"])
        af3_jobs.append({
            "name": f"{gene.lower()}_c2h2_apo",
            "modelSeeds": ["42"],
            "sequences": [{"proteinChain": {"sequence": seq, "count": 1}}],
            "dialect": "alphafoldserver",
            "version": 1,
        })
        af3_jobs.append({
            "name": f"{gene.lower()}_c2h2_holo_1zn",
            "modelSeeds": ["42"],
            "sequences": [
                {"proteinChain": {"sequence": seq, "count": 1}},
                {"ion": {"ion": "ZN", "count": 1}},
            ],
            "dialect": "alphafoldserver",
            "version": 1,
        })

        per_domain_counts[gene] = {
            "urn": urn,
            "uniprot": uniprot_id,
            "length": len(seq),
            "n_total": len(domain_selected),
            "n_zn_ligand": sum(1 for _, lig, _ in domain_selected if lig),
            "n_non_ligand": sum(1 for _, lig, _ in domain_selected if not lig),
            "score_min": round(min(p["score"] for p, _, _ in domain_selected), 3),
            "score_max": round(max(p["score"] for p, _, _ in domain_selected), 3),
        }

    assert len(rows) == 30, f"Expected 30 Arm 2A mutations, got {len(rows)}"
    assert sum(1 for r in rows if r["is_zn_ligand"]) == 12
    assert sum(1 for r in rows if not r["is_zn_ligand"]) == 18

    out_csv = PILOT_DIR / "arm2_experimental_benchmark.csv"
    fieldnames = list(rows[0].keys())
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows)

    AF3_INPUTS_DIR.mkdir(parents=True, exist_ok=True)
    af3_json_path = AF3_INPUTS_DIR / "arm2_domainome_c2h2_apo_vs_holo.json"
    af3_json_path.write_text(json.dumps(af3_jobs, indent=2) + "\n", encoding="utf-8")

    staging = af3_staging_dir(STRUCTURES_ROOT)
    if staging.is_dir():
        shutil.copy2(af3_json_path, staging / af3_json_path.name)

    summary = {
        "csv": _rel(out_csv),
        "sha256": sha256_file(out_csv),
        "af3_json": _rel(af3_json_path),
        "af3_json_sha256": sha256_file(af3_json_path),
        "copied_to_af3_staging_dir": (staging / af3_json_path.name).is_file(),
        "n_total": len(rows),
        "n_zn_ligand": 12,
        "n_non_ligand": 18,
        "domains": per_domain_counts,
    }
    return out_csv, af3_json_path, summary


def build_arm2b_crystal_2ocj() -> tuple[pathlib.Path, dict[str, Any]]:
    STRUCTURES_DIR.mkdir(parents=True, exist_ok=True)
    pdb_path = STRUCTURES_DIR / "2OCJ.pdb"
    cif_path = STRUCTURES_DIR / "2OCJ.cif"
    pdb_path.write_text(fetch_text("https://files.rcsb.org/download/2OCJ.pdb"), encoding="utf-8")
    cif_path.write_text(fetch_text("https://files.rcsb.org/download/2OCJ.cif"), encoding="utf-8")
    pdb_sha = sha256_file(pdb_path)
    cif_sha = sha256_file(cif_path)

    struct = PDBParser(QUIET=True).get_structure("2OCJ", str(pdb_path))
    model = next(struct.get_models())
    chain = model["A"]
    zn_coords = [
        tuple(float(v) for v in atom.get_coord())
        for res in chain
        if res.get_resname().strip().upper() == "ZN"
        for atom in res
    ]
    assert len(zn_coords) == 1, f"Expected 1 ZN on 2OCJ chain A, got {len(zn_coords)}"

    # Fetch verified Fersht lab p53 DBD experimental urea denaturation ΔΔG_exp from protddg-bench
    p53_url = "https://protddg-bench.github.io/data/p53.csv"
    p53_txt = fetch_text(p53_url)
    p53_raw = list(csv.DictReader(io.StringIO(p53_txt)))
    mut_col = list(p53_raw[0].keys())[3]

    parsed: list[dict[str, Any]] = []
    for r in p53_raw:
        mut = r[mut_col].strip()
        wt, pos, alt = mut[0], int(mut[1:-1]), mut[-1]
        res = chain[(" ", pos, " ")]
        obs_wt = THREE_TO_ONE[res.get_resname().strip().upper()]
        assert obs_wt == wt, f"2OCJ WT mismatch for {mut}: observed {obs_wt}"
        min_d = min(
            math.dist(tuple(float(v) for v in atom.get_coord()), z)
            for atom in res
            if (atom.element or "").strip().upper() not in ("H", "D")
            for z in zn_coords
        )
        raw_ddg = float(r["DDG"])
        ddg_destab = -raw_ddg  # FoldX sign convention: > 0 is destabilizing
        is_lig = min_d <= 2.6
        shell = "direct_zn_ligand" if is_lig else ("zn_second_shell_lt8A" if min_d <= 8.0 else "distal_non_ligand")
        parsed.append({
            "mutation": mut,
            "position": pos,
            "wt_aa": wt,
            "alt_aa": alt,
            "is_zn_ligand": is_lig,
            "zn_shell_class": shell,
            "min_zn_dist_angstrom": round(min_d, 3),
            "raw_p53_ddg": round(raw_ddg, 3),
            "ddg_exp_kcal_mol": round(ddg_destab, 3),
        })

    # Select all 8 Zn-pocket mutations (1 direct Zn ligand C242S + 7 second-shell < 8 Å)
    # plus 20 evenly stratified distal non-ligand mutations across full ddg_exp range -> 28 total
    zn_pocket = [x for x in parsed if x["min_zn_dist_angstrom"] <= 8.0]
    distal = sorted([x for x in parsed if x["min_zn_dist_angstrom"] > 8.0], key=lambda x: (x["ddg_exp_kcal_mol"], x["position"]))
    idxs = sorted({int(round(i * (len(distal) - 1) / 19)) for i in range(20)})
    distal_selected = [distal[i] for i in idxs]
    selected = sorted(zn_pocket + distal_selected, key=lambda x: x["position"])
    assert len(selected) == 28, f"Expected 28 Arm 2B mutations, got {len(selected)}"

    rows: list[dict[str, Any]] = []
    for item in selected:
        rows.append({
            "record_id": f"2OCJ_A_{item['mutation']}",
            "system_id": "TP53_DBD_P04637",
            "gene": "TP53",
            "uniprot_id": "P04637",
            "pdb_id": "2OCJ",
            "pdb_resolution_angstrom": 2.05,
            "chain_id": "A",
            "mutation": item["mutation"],
            "position": item["position"],
            "wt_aa": item["wt_aa"],
            "alt_aa": item["alt_aa"],
            "is_zn_ligand": item["is_zn_ligand"],
            "zn_shell_class": item["zn_shell_class"],
            "min_zn_dist_angstrom": item["min_zn_dist_angstrom"],
            "raw_source_ddg_kcal_mol": item["raw_p53_ddg"],
            "ddg_exp_kcal_mol": item["ddg_exp_kcal_mol"],
            "score_sign_convention": "raw_source_negative_is_destabilizing;ddg_exp_kcal_mol=-raw_source_ddg(>0_destabilizing)",
            "assay_type": "Urea_denaturation_fluorescence (2.05A holo-ZN crystal control)",
            "primary_pmid": "9405613;10823943",
            "source_url": p53_url,
            "structure_pdb": "structures/2OCJ.pdb",
            "structure_pdb_sha256": pdb_sha[:16],
        })

    out_csv = PILOT_DIR / "arm2b_crystal_zn_benchmark.csv"
    with out_csv.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        w.writerows(rows)

    summary = {
        "csv": _rel(out_csv),
        "sha256": sha256_file(out_csv),
        "pdb": _rel(pdb_path),
        "pdb_sha256": pdb_sha,
        "cif": _rel(cif_path),
        "cif_sha256": cif_sha,
        "n_total": len(rows),
        "n_direct_zn_ligand": sum(1 for r in rows if r["is_zn_ligand"]),
        "n_zn_second_shell": sum(1 for r in rows if r["zn_shell_class"] == "zn_second_shell_lt8A"),
        "n_distal_non_ligand": sum(1 for r in rows if r["zn_shell_class"] == "distal_non_ligand"),
        "ddg_exp_min": min(r["ddg_exp_kcal_mol"] for r in rows),
        "ddg_exp_max": max(r["ddg_exp_kcal_mol"] for r in rows),
    }
    return out_csv, summary


def main(argv: list[str] | None = None) -> int:
    global STRUCTURES_ROOT
    ap = argparse.ArgumentParser(description="Build the ADR 0022 Zn-pilot benchmark tables.")
    ap.add_argument(
        "--structures-dir",
        default=None,
        help=f"Structures root (default: ${STRUCTURES_ENV} or <repo>/structures); "
        f"the ZIC3 AF3 model is read from <root>/{ZN_PILOT_SUBDIR}/fold_zic3_model_0.cif",
    )
    STRUCTURES_ROOT = structures_root(ap.parse_args(argv).structures_dir)
    arm1_csv, arm1_sum = build_arm1_zic3()
    arm2a_csv, arm2a_json, arm2a_sum = build_arm2a_domainome()
    arm2b_csv, arm2b_sum = build_arm2b_crystal_2ocj()

    manifest = {
        "arm1": arm1_sum,
        "arm2a_domainome_c2h2": arm2a_sum,
        "arm2b_crystal_2ocj": arm2b_sum,
    }
    manifest_path = PILOT_DIR / "benchmark_provenance_checksums.json"
    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(manifest, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
