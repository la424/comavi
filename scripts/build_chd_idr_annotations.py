#!/usr/bin/env python3
"""Controlled, annotation-only 7-layer IDR characterization module for Paper 2 (Workstream 1).

Strictly annotation-only: produces ZERO biophysical disruption or clinical pathogenicity calls,
never modifies ISDS-v1/ISDS-v2 or Wave 1 FoldX/ML tables, and evaluates patients and matched
control arms (C1: Cohort ClinVar B/LB IDR; C2: gnomAD v4.1.0 common IDR AF >= 0.01) identically.

Supports `--offline` re-runs directly from cached files in `inputs/chd/idr_refs/` with full
provenance and SHA-256 checksums recorded in `inputs/chd/idr_refs/MANIFEST_SHA256.json`.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import math
import re
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import gemmi
import numpy as np
import pandas as pd
import requests
from scipy.stats import fisher_exact

REPO = Path(__file__).resolve().parents[1]
REF_DIR = REPO / "inputs" / "chd" / "idr_refs"
RO_DIR = REPO / "reference_outputs"
DESK = Path.home() / "Desktop" / "COMAVI_for_Notebook"
OPEN_DDG_PY = REPO.parent / "venv-open-ddg" / "bin" / "python"
MPS_WORKER = REPO / "scripts" / "_chd_idr_mps_worker.py"

STRUCT_DIRS = [
    Path("/Users/lukearnce/mavis_v8/structures"),
    REPO.parent / "preflight" / "chd-isds-public-closeout" / "structure-view-github-contract-v1",
]

# Fixed 11-gene canonical UniProt + local monomer mapping
GENE_SPECS: dict[str, dict[str, str]] = {
    "CDH2": {"uniprot": "P19022", "monomer": "fold_cdh2_model_0.cif"},
    "CTNNB1": {"uniprot": "P35222", "monomer": "fold_ctnnb1_model_0.cif"},
    "DVL2": {"uniprot": "O14641", "monomer": "fold_dvl2_model_0.cif"},
    "GLI3": {"uniprot": "P10071", "monomer": "gli3.pdb"},
    "KPNA1": {"uniprot": "P52294", "monomer": "kpna1.pdb"},
    "KPNA6": {"uniprot": "O60684", "monomer": "kpna6.pdb"},
    "MDFI": {"uniprot": "Q99750", "monomer": "mdfi.pdb"},
    "ROCK2": {"uniprot": "O75116", "monomer": "rock2.pdb"},
    "SHROOM3": {"uniprot": "Q8TF72", "monomer": "fold_shroom3_model_0.cif"},
    "TCF7L1": {"uniprot": "Q9HCS4", "monomer": "tcf7l1.pdb"},
    "ZIC3": {"uniprot": "O60481", "monomer": "fold_zic3_model_0.cif"},
}

GPN_STAR_REV = "5c799b2ec6aa089f0caa8294ae72adb4510f81ae"
GPN_STAR_MODEL = "gpn-star-hg38-m447-200m"
ELM_MIRROR_URL = "https://raw.githubusercontent.com/fginob1/MotSASi2.0/main/ELM/elm_instances.tsv"

# Literature-supported ZIC3 NLS/NES boundaries with verified citations (Bedard 2007; Hatayama 2008).
# All fall inside ZF1-ZF4 (ordered pLDDT >= 50), recorded explicitly so localization boundaries are auditable.
ZIC3_LIT_SIGNALS: list[dict[str, Any]] = [
    {
        "gene": "ZIC3",
        "uniprot": "O60481",
        "signal_type": "NLS",
        "start": 250,
        "end": 291,
        "label": "ZIC3_NLS_ZF1 (Hatayama 2008; PMID:18544528; doi:10.1074/jbc.M802300200)",
    },
    {
        "gene": "ZIC3",
        "uniprot": "O60481",
        "signal_type": "NLS/NES",
        "start": 292,
        "end": 356,
        "label": "ZIC3_NLS_NES_ZF2_ZF3 (Bedard 2007 PMID:17164264 doi:10.1093/hmg/ddl457; Hatayama 2008 PMID:18544528)",
    },
    {
        "gene": "ZIC3",
        "uniprot": "O60481",
        "signal_type": "NLS",
        "start": 364,
        "end": 386,
        "label": "ZIC3_NLS_ZF4 (Bedard 2007 PMID:17164264; Hatayama 2008 PMID:18544528)",
    },
]

AA3_TO_1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}
AA3_TITLE_TO_1 = {k.title(): v for k, v in AA3_TO_1.items()}

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
COMP = str.maketrans("ACGTacgt", "TGCAtgca")


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# =============================================================================
# PURE, UNIT-TESTABLE CORE LOGIC (Layers 1, 4, 5, 6, 7 & Annotation-Only Gate)
# =============================================================================
def call_am_islands(
    per_residue_am: dict[int, float],
    per_residue_plddt: dict[int, float],
    delta: float = 0.20,
    min_len: int = 5,
    plddt_cutoff: float = 50.0,
) -> tuple[float, float, list[dict[str, Any]]]:
    """Compute gene_idr_am_median strictly over pLDDT < plddt_cutoff residues and call >=min_len islands.

    Computed purely from canonical full-gene sequences prior to inspecting any patient variants.
    Returns (gene_idr_am_median, threshold, islands_list).
    """
    idr_positions = sorted(pos for pos, pl in per_residue_plddt.items() if pl < plddt_cutoff and pos in per_residue_am)
    if not idr_positions:
        return math.nan, math.nan, []
    idr_vals = [per_residue_am[p] for p in idr_positions]
    median_am = float(np.median(idr_vals))
    thresh = median_am + float(delta)

    islands: list[dict[str, Any]] = []
    run: list[int] = []
    for pos in idr_positions:
        if per_residue_am[pos] >= thresh and (not run or pos == run[-1] + 1):
            run.append(pos)
        else:
            if len(run) >= min_len:
                islands.append({
                    "start": run[0],
                    "end": run[-1],
                    "length": len(run),
                    "mean_am": round(float(np.mean([per_residue_am[x] for x in run])), 4),
                    "max_am": round(float(np.max([per_residue_am[x] for x in run])), 4),
                    "mean_plddt": round(float(np.mean([per_residue_plddt[x] for x in run])), 2),
                })
            run = [pos] if per_residue_am[pos] >= thresh else []
    if len(run) >= min_len:
        islands.append({
            "start": run[0],
            "end": run[-1],
            "length": len(run),
            "mean_am": round(float(np.mean([per_residue_am[x] for x in run])), 4),
            "max_am": round(float(np.max([per_residue_am[x] for x in run])), 4),
            "mean_plddt": round(float(np.mean([per_residue_plddt[x] for x in run])), 2),
        })
    return median_am, thresh, islands


def filter_elm_human_instances(
    rows: list[dict[str, str]],
    target_accessions: set[str],
) -> list[dict[str, Any]]:
    """Filter ELM instance rows strictly to Organism == 'Homo sapiens' AND InstanceLogic == 'true positive'."""
    kept: list[dict[str, Any]] = []
    for r in rows:
        org = (r.get("Organism") or "").strip()
        logic = (r.get("InstanceLogic") or "").strip().lower()
        if org != "Homo sapiens" or logic != "true positive":
            continue
        prim = (r.get("Primary_Acc") or "").strip().split("-")[0]
        accs = {tok.strip().split("-")[0] for tok in (r.get("Accessions") or "").split() if tok.strip()}
        matched = ({prim} | accs) & target_accessions
        if not matched:
            continue
        try:
            start = int(r["Start"])
            end = int(r["End"])
        except (KeyError, ValueError):
            continue
        kept.append({
            "accession": r.get("Accession", "").strip(),
            "elm_type": r.get("ELMType", "").strip(),
            "elm_identifier": r.get("ELMIdentifier", "").strip(),
            "uniprot": sorted(matched)[0],
            "start": start,
            "end": end,
            "references": r.get("References", "").strip(),
            "pdb": r.get("PDB", "").strip(),
            "organism": org,
            "instance_logic": logic,
        })
    return kept


def filter_psp_ltp_sites(
    rows: list[dict[str, str]],
    target_accessions: set[str],
) -> list[dict[str, Any]]:
    """Filter PhosphoSitePlus rows strictly to ORGANISM == 'human' AND LT_LIT >= 1 (no HTP-only sites)."""
    kept: list[dict[str, Any]] = []
    for r in rows:
        org = (r.get("ORGANISM") or "").strip().lower()
        if org != "human":
            continue
        acc = (r.get("ACC_ID") or "").strip().split("-")[0]
        if acc not in target_accessions:
            continue
        lt_raw = (r.get("LT_LIT") or "").strip()
        try:
            lt_lit = int(float(lt_raw)) if lt_raw else 0
        except ValueError:
            lt_lit = 0
        if lt_lit < 1:
            continue
        mod_rsd = (r.get("MOD_RSD") or "").strip()
        m = re.match(r"^[A-Z](\d+)-([a-zA-Z0-9]+)", mod_rsd)
        if not m:
            continue
        kept.append({
            "uniprot": acc,
            "pos": int(m.group(1)),
            "mod_type": m.group(2),
            "mod_rsd": mod_rsd,
            "lt_lit": lt_lit,
        })
    return kept


def evaluate_idr_gate(
    *,
    plddt: float,
    aiupred_score: float,
    gpn_idr_pct: float | None,
    phylop_idr_pct: float | None,
    in_am_island_primary: bool,
    elm_human_instance_hit: bool,
    psp_ltp_hit: bool | None,
    psp_ltp_status: str,
    uniprot_nls_nes_hit: bool,
) -> dict[str, Any]:
    """Apply the locked pre-registered annotation-only IDR gate.

    Returns strictly annotation-only labels (ZERO disruption or pathogenicity labels):
      - 'candidate_functional_in_idr'
      - 'annotated_idr_below_gate'
      - 'not_confirmed_idr_disagreement'
      - 'ordered_excluded'
    """
    plddt_dis = bool(plddt < 50.0)
    aiu_dis = bool(aiupred_score >= 0.50)
    confirmed_disordered = plddt_dis and aiu_dis
    disorder_disagreement = plddt_dis != aiu_dis

    gpn_top10 = (gpn_idr_pct is not None and not math.isnan(gpn_idr_pct) and gpn_idr_pct >= 90.0)
    phylop_top10 = (phylop_idr_pct is not None and not math.isnan(phylop_idr_pct) and phylop_idr_pct >= 90.0)
    b1_constraint = gpn_top10 or phylop_top10
    b1_both = gpn_top10 and phylop_top10

    b2_am_island = bool(in_am_island_primary)

    if psp_ltp_status == "LOADED" and psp_ltp_hit is not None:
        b3_motif_ptm_nls = bool((elm_human_instance_hit and psp_ltp_hit) or uniprot_nls_nes_hit)
        b3_status = "COMPLETE"
        b3_pending_psp_upgrade = False
    else:
        b3_motif_ptm_nls = bool(uniprot_nls_nes_hit)
        b3_status = "PARTIAL_NO_PSP"
        b3_pending_psp_upgrade = bool(elm_human_instance_hit and not uniprot_nls_nes_hit)

    n_buckets = int(b1_constraint) + int(b2_am_island) + int(b3_motif_ptm_nls)
    if not plddt_dis:
        label = "ordered_excluded"
    elif disorder_disagreement:
        label = "not_confirmed_idr_disagreement"
    elif n_buckets >= 2:
        label = "candidate_functional_in_idr"
    else:
        label = "annotated_idr_below_gate"

    return {
        "confirmed_disordered": confirmed_disordered,
        "disorder_disagreement": disorder_disagreement,
        "gpn_top_decile": gpn_top10,
        "phylop_top_decile": phylop_top10,
        "B1_constraint": b1_constraint,
        "B1_both": b1_both,
        "B2_am_island": b2_am_island,
        "B3_motif_ptm_nls": b3_motif_ptm_nls,
        "B3_status": b3_status,
        "B3_pending_psp_upgrade": b3_pending_psp_upgrade,
        "n_buckets": n_buckets,
        "idr_annotation_label": label,
    }


# =============================================================================
# REFERENCE FETCHERS & SEQUENCE/COORDINATE VERIFIERS
# =============================================================================
def _find_monomer(fname: str) -> Path:
    for d in STRUCT_DIRS:
        p = d / fname
        if p.exists():
            return p
    raise FileNotFoundError(f"Monomer structure {fname} not found in {STRUCT_DIRS}")


def extract_monomer_seq_and_plddt(path: Path) -> tuple[str, dict[int, float]]:
    st = gemmi.read_structure(str(path))
    ch = st[0][0]
    seq_chars = []
    plddts: dict[int, float] = {}
    for res in ch:
        if res.name == "HOH" or res.name not in AA3_TO_1:
            continue
        pos = int(res.seqid.num)
        ca = res.find_atom("CA", "*")
        if ca is None:
            continue
        seq_chars.append((pos, AA3_TO_1[res.name]))
        plddts[pos] = float(ca.b_iso)
    seq_chars.sort(key=lambda x: x[0])
    assert [p for p, _ in seq_chars] == list(range(1, len(seq_chars) + 1)), f"Non-contiguous residue numbering in {path}"
    return "".join(c for _, c in seq_chars), plddts


def _http_get_cached(url: str, dst: Path, offline: bool, manifest: dict, key: str, headers: dict | None = None, timeout: int = 60) -> Path:
    dst.parent.mkdir(parents=True, exist_ok=True)
    if not dst.exists():
        if offline:
            raise FileNotFoundError(f"--offline requested but missing cache: {dst}")
        r = requests.get(url, headers=headers or {}, timeout=timeout)
        r.raise_for_status()
        dst.write_bytes(r.content)
    manifest[key] = {
        "path": str(dst.relative_to(REPO)),
        "url": url,
        "bytes": dst.stat().st_size,
        "sha256": sha256_file(dst),
        "cached_utc": datetime.fromtimestamp(dst.stat().st_mtime, tz=timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    return dst


def fetch_uniprot_and_verify_monomers(offline: bool, manifest: dict) -> dict[str, dict[str, Any]]:
    print("=== [1] Verifying 11 canonical UniProt sequences vs local monomers ===", flush=True)
    out: dict[str, dict[str, Any]] = {}
    for gene, spec in sorted(GENE_SPECS.items()):
        acc = spec["uniprot"]
        up_path = _http_get_cached(
            f"https://rest.uniprot.org/uniprotkb/{acc}.json",
            REF_DIR / "uniprot" / f"{gene}_{acc}.json",
            offline=offline,
            manifest=manifest,
            key=f"uniprot_{gene}",
        )
        uj = json.loads(up_path.read_text(encoding="utf-8"))
        up_seq = uj["sequence"]["value"]
        mono_path = _find_monomer(spec["monomer"])
        mono_seq, plddts = extract_monomer_seq_and_plddt(mono_path)
        assert mono_seq == up_seq, f"Sequence mismatch on {gene} ({acc}): mono len {len(mono_seq)} vs uniprot {len(up_seq)}"
        out[gene] = {
            "gene": gene,
            "uniprot": acc,
            "length": len(up_seq),
            "sequence": up_seq,
            "monomer_path": str(mono_path),
            "plddts": plddts,
            "uniprot_json": uj,
        }
        n_dis = sum(v < 50.0 for v in plddts.values())
        print(f"  {gene:8s} ({acc}): 100% AA match ({len(up_seq):4d} aa, pLDDT<50 = {n_dis:4d} [{100*n_dis/len(up_seq):4.1f}%])", flush=True)
    return out


def fetch_ensembl_cds_and_verify_translation(genes_info: dict[str, dict[str, Any]], offline: bool, manifest: dict) -> dict[str, dict[str, Any]]:
    print("=== [2] Fetching canonical Ensembl GRCh38 CDS exon maps & verifying 100% translation ===", flush=True)
    cds_maps: dict[str, dict[str, Any]] = {}
    for gene, info in sorted(genes_info.items()):
        cache_p = REF_DIR / "ensembl" / f"{gene}_cds_map.json"
        if cache_p.exists():
            cmap = json.loads(cache_p.read_text(encoding="utf-8"))
            manifest[f"ensembl_cds_{gene}"] = {
                "path": str(cache_p.relative_to(REPO)),
                "url": f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{gene}?expand=1",
                "bytes": cache_p.stat().st_size,
                "sha256": sha256_file(cache_p),
            }
            cds_maps[gene] = cmap
            continue
        if offline:
            raise FileNotFoundError(f"--offline requested but missing {cache_p}")

        r = requests.get(
            f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{gene}?expand=1",
            headers={"Accept": "application/json"},
            timeout=30,
        )
        r.raise_for_status()
        gj = r.json()
        chrom = str(gj["seq_region_name"])
        strand = int(gj["strand"])
        up_seq = info["sequence"]

        # Candidate transcripts: canonical first, then protein_coding matching length
        txs = sorted(
            [t for t in gj.get("Transcript", []) if t.get("biotype") == "protein_coding" and "Translation" in t],
            key=lambda t: (0 if t.get("is_canonical") else 1, abs(int(t["Translation"]["length"]) - len(up_seq))),
        )
        chosen = None
        chosen_cds_seq = ""
        for t in txs:
            if int(t["Translation"]["length"]) != len(up_seq):
                continue
            tid = t["id"]
            rs = requests.get(
                f"https://rest.ensembl.org/sequence/id/{tid}?type=cds",
                headers={"Accept": "application/json"},
                timeout=30,
            )
            if rs.status_code != 200:
                continue
            cseq = rs.json()["seq"].upper()
            prot = "".join(CODON_TABLE.get(cseq[i:i+3], "X") for i in range(0, len(cseq) - 2, 3))
            if prot.endswith("*"):
                prot = prot[:-1]
            if prot == up_seq:
                chosen = t
                chosen_cds_seq = cseq
                break
        assert chosen is not None, f"Could not find 100%-matching GRCh38 CDS transcript for {gene} ({info['uniprot']})"

        tr = chosen["Translation"]
        cds_start, cds_end = int(tr["start"]), int(tr["end"])
        exons = sorted(chosen["Exon"], key=lambda e: int(e["start"]), reverse=(strand == -1))
        cds_exons = []
        nt_positions: list[int] = []
        for ex in exons:
            es, ee = int(ex["start"]), int(ex["end"])
            cs, ce = max(es, cds_start), min(ee, cds_end)
            if cs <= ce:
                cds_exons.append([cs, ce])
                if strand == 1:
                    nt_positions.extend(range(cs, ce + 1))
                else:
                    nt_positions.extend(range(ce, cs - 1, -1))
        assert len(nt_positions) == len(chosen_cds_seq), (
            f"Exon CDS nt count {len(nt_positions)} != CDS seq len {len(chosen_cds_seq)} on {gene}"
        )
        # Map 1-based residue -> [nt1, nt2, nt3] & codon
        res_to_nt: dict[str, list[Any]] = {}
        for pos1 in range(1, len(up_seq) + 1):
            i0 = (pos1 - 1) * 3
            codon = chosen_cds_seq[i0:i0+3]
            assert CODON_TABLE[codon] == up_seq[pos1 - 1]
            res_to_nt[str(pos1)] = [nt_positions[i0], nt_positions[i0+1], nt_positions[i0+2], codon]

        cmap = {
            "gene": gene,
            "uniprot": info["uniprot"],
            "chrom": chrom,
            "strand": strand,
            "transcript_id": chosen["id"],
            "is_canonical": bool(chosen.get("is_canonical")),
            "cds_exons": cds_exons,
            "res_to_nt": res_to_nt,
        }
        cache_p.parent.mkdir(parents=True, exist_ok=True)
        cache_p.write_text(json.dumps(cmap) + "\n", encoding="utf-8")
        manifest[f"ensembl_cds_{gene}"] = {
            "path": str(cache_p.relative_to(REPO)),
            "url": f"https://rest.ensembl.org/lookup/symbol/homo_sapiens/{gene}?expand=1",
            "bytes": cache_p.stat().st_size,
            "sha256": sha256_file(cache_p),
        }
        cds_maps[gene] = cmap
        print(f"  {gene:8s}: chr{chrom} ({'+' if strand==1 else '-'}) {chosen['id']} ({len(cds_exons)} CDS exons; 100% translated match)", flush=True)
    return cds_maps


def compute_prefixed_am_islands(genes_info: dict[str, dict[str, Any]], offline: bool, manifest: dict) -> tuple[dict[str, dict[str, Any]], pd.DataFrame]:
    """Layer 4: Fetch full per-residue AFDB AM CSVs and call >=5-aa islands BEFORE viewing patient variants."""
    print("=== [3] Layer 4: Pre-fixed AlphaMissense IDR islands (computed before viewing patient variants) ===", flush=True)
    am_data: dict[str, dict[str, Any]] = {}
    island_rows: list[dict[str, Any]] = []
    for gene, info in sorted(genes_info.items()):
        acc = info["uniprot"]
        csv_p = _http_get_cached(
            f"https://alphafold.ebi.ac.uk/files/AF-{acc}-F1-aa-substitutions.csv",
            REF_DIR / "alphamissense" / f"{gene}_{acc}_am.csv",
            offline=offline,
            manifest=manifest,
            key=f"alphamissense_{gene}",
            timeout=60,
        )
        df = pd.read_csv(csv_p)
        # Columns: protein_variant (e.g. M1A), am_pathogenicity, am_class
        df["pos"] = df["protein_variant"].str.extract(r"^[A-Z](\d+)[A-Z]$")[0].astype(int)
        res_mean = df.groupby("pos")["am_pathogenicity"].mean().to_dict()
        var_score = dict(zip(df["protein_variant"], df["am_pathogenicity"]))

        med_20, thr_20, isl_20 = call_am_islands(res_mean, info["plddts"], delta=0.20, min_len=5)
        med_25, thr_25, isl_25 = call_am_islands(res_mean, info["plddts"], delta=0.25, min_len=5)

        pos_in_20 = {p for isl in isl_20 for p in range(isl["start"], isl["end"] + 1)}
        pos_in_25 = {p for isl in isl_25 for p in range(isl["start"], isl["end"] + 1)}

        am_data[gene] = {
            "gene_idr_am_median": med_20,
            "thresh_20": thr_20,
            "thresh_25": thr_25,
            "res_mean_am": res_mean,
            "var_am": var_score,
            "islands_20": isl_20,
            "islands_25": isl_25,
            "pos_in_20": pos_in_20,
            "pos_in_25": pos_in_25,
        }
        for cutoff_lbl, delta, thr, isls in [("primary_p20", 0.20, thr_20, isl_20), ("sensitivity_p25", 0.25, thr_25, isl_25)]:
            for idx, isl in enumerate(isls, 1):
                island_rows.append({
                    "gene": gene,
                    "uniprot": acc,
                    "cutoff_arm": cutoff_lbl,
                    "delta": delta,
                    "gene_idr_am_median": round(med_20, 4),
                    "island_threshold": round(thr, 4),
                    "island_idx": idx,
                    "start_aa": isl["start"],
                    "end_aa": isl["end"],
                    "length_aa": isl["length"],
                    "mean_am": isl["mean_am"],
                    "max_am": isl["max_am"],
                    "mean_plddt": isl["mean_plddt"],
                })
        print(
            f"  {gene:8s}: IDR_AM_med={med_20:.3f} | +0.20 (thr={thr_20:.3f}): {len(isl_20):2d} islands ({len(pos_in_20):3d} aa) | "
            f"+0.25 (thr={thr_25:.3f}): {len(isl_25):2d} islands ({len(pos_in_25):3d} aa)",
            flush=True,
        )
    isl_df = pd.DataFrame(island_rows)
    isl_df.to_csv(RO_DIR / "chd_idr_am_islands_v12.csv", index=False)
    return am_data, isl_df


def fetch_gnomad_common_idr_controls(
    genes_info: dict[str, dict[str, Any]],
    cds_maps: dict[str, dict[str, Any]],
    offline: bool,
    manifest: dict,
) -> list[dict[str, Any]]:
    """Fetch ALL gnomAD v4.1.0 common missense variants (AF >= 0.01) across the 11 genes, filtered to pLDDT < 50."""
    print("=== [4] Fetching gnomAD v4.1.0 common IDR missense controls (AF >= 0.01, pLDDT < 50) ===", flush=True)
    query = """
    query GeneVars($symbol: String!) {
      gene(gene_symbol: $symbol, reference_genome: GRCh38) {
        gene_id
        symbol
        canonical_transcript_id
        variants(dataset: gnomad_r4) {
          variant_id
          chrom
          pos
          ref
          alt
          consequence
          hgvsp
          hgvsc
          exome { ac an }
          genome { ac an }
          joint { ac an }
        }
      }
    }
    """
    controls: list[dict[str, Any]] = []
    for gene, info in sorted(genes_info.items()):
        cache_p = REF_DIR / "gnomad" / f"{gene}_gnomad_r4.json"
        if not cache_p.exists():
            if offline:
                raise FileNotFoundError(f"--offline requested but missing {cache_p}")
            r = requests.post(
                "https://gnomad.broadinstitute.org/api",
                json={"query": query, "variables": {"symbol": gene}},
                timeout=60,
            )
            r.raise_for_status()
            j = r.json()
            assert "errors" not in j, f"gnomAD GraphQL error on {gene}: {j['errors']}"
            cache_p.parent.mkdir(parents=True, exist_ok=True)
            cache_p.write_text(json.dumps(j) + "\n", encoding="utf-8")
            time.sleep(0.4)
        manifest[f"gnomad_r4_{gene}"] = {
            "path": str(cache_p.relative_to(REPO)),
            "url": "https://gnomad.broadinstitute.org/api (dataset: gnomad_r4, GRCh38)",
            "bytes": cache_p.stat().st_size,
            "sha256": sha256_file(cache_p),
        }
        j = json.loads(cache_p.read_text(encoding="utf-8"))
        vs = j["data"]["gene"]["variants"] or []
        seq = info["sequence"]
        plddts = info["plddts"]
        n_c2_gene = 0
        for v in vs:
            if (v.get("consequence") or "") != "missense_variant":
                continue
            if len(v["ref"]) != 1 or len(v["alt"]) != 1:
                continue
            # Compute joint AF (fallback to exome+genome sum)
            jnt = v.get("joint")
            if jnt and jnt.get("an", 0) > 0:
                af = float(jnt["ac"]) / float(jnt["an"])
            else:
                ac = (v.get("exome") or {}).get("ac", 0) + (v.get("genome") or {}).get("ac", 0)
                an = (v.get("exome") or {}).get("an", 0) + (v.get("genome") or {}).get("an", 0)
                af = float(ac) / float(an) if an > 0 else 0.0
            if af < 0.01:
                continue
            hgvsp = v.get("hgvsp") or ""
            m = re.search(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$", hgvsp)
            if not m:
                continue
            ref1 = AA3_TITLE_TO_1.get(m.group(1))
            alt1 = AA3_TITLE_TO_1.get(m.group(3))
            pos = int(m.group(2))
            if not ref1 or not alt1 or pos < 1 or pos > len(seq) or seq[pos - 1] != ref1 or ref1 == alt1:
                continue
            if plddts[pos] >= 50.0:
                continue
            controls.append({
                "gene": gene,
                "variant": f"{gene} {ref1}{pos}{alt1}",
                "ref": ref1,
                "pos": pos,
                "alt": alt1,
                "chrom": str(v["chrom"]).replace("chr", ""),
                "gpos": int(v["pos"]),
                "gref": v["ref"],
                "galt": v["alt"],
                "gnomad_af": af,
            })
            n_c2_gene += 1
        print(f"  {gene:8s}: {n_c2_gene:2d} common gnomAD v4.1.0 IDR missense controls (AF >= 0.01, pLDDT < 50)", flush=True)
    return controls


def fetch_gpn_star_idr_backgrounds(
    genes_info: dict[str, dict[str, Any]],
    cds_maps: dict[str, dict[str, Any]],
    offline: bool,
    manifest: dict,
) -> dict[str, pd.DataFrame]:
    """Layer 2a: Scan pinned GPN-Star mammalian Parquet shards over all pLDDT < 50 missense codons per gene."""
    print("=== [5] Layer 2a: GPN-Star (rev 5c799b2e) within-gene IDR missense backgrounds ===", flush=True)
    import polars as pl

    gpn_bgs: dict[str, pd.DataFrame] = {}
    for gene, info in sorted(genes_info.items()):
        cache_p = REF_DIR / "gpn_star" / f"{gene}_gpn_idr_bg.parquet"
        cmap = cds_maps[gene]
        chrom = cmap["chrom"]
        url = f"hf://datasets/songlab/gpn-star-scores@{GPN_STAR_REV}/data/{GPN_STAR_MODEL}/llr/llr_chr{chrom}.parquet"
        if not cache_p.exists():
            if offline:
                raise FileNotFoundError(f"--offline requested but missing {cache_p}")
            strand = int(cmap["strand"])
            plddts = info["plddts"]
            # Map genomic pos -> (protein_pos, codon_idx, codon_str, ref_aa)
            nt_meta: dict[int, tuple[int, int, str, str]] = {}
            for pos1, pl_val in plddts.items():
                if pl_val >= 50.0:
                    continue
                nt1, nt2, nt3, codon = cmap["res_to_nt"][str(pos1)]
                ref_aa = info["sequence"][pos1 - 1]
                nt_meta[nt1] = (pos1, 0, codon, ref_aa)
                nt_meta[nt2] = (pos1, 1, codon, ref_aa)
                nt_meta[nt3] = (pos1, 2, codon, ref_aa)
            want_pos = sorted(nt_meta.keys())
            t0 = time.time()
            lf = pl.scan_parquet(url).filter(pl.col("pos").is_in(want_pos)).select(["chrom", "pos", "ref", "alt", "llr_calibrated"])
            sub = lf.collect().to_pandas()
            # Filter strictly to missense substitutions on the canonical CDS
            miss_rows = []
            for r in sub.itertuples(index=False):
                gpos = int(r.pos)
                meta = nt_meta.get(gpos)
                if meta is None:
                    continue
                pos1, cidx, codon, ref_aa = meta
                alt_nt = r.alt.upper()
                if strand == -1:
                    alt_nt = alt_nt.translate(COMP)
                mut_codon = codon[:cidx] + alt_nt + codon[cidx + 1:]
                alt_aa = CODON_TABLE.get(mut_codon, "X")
                if alt_aa == ref_aa or alt_aa in ("*", "X"):
                    continue
                miss_rows.append((str(r.chrom).replace("chr", ""), gpos, r.ref.upper(), r.alt.upper(), pos1, ref_aa, alt_aa, float(r.llr_calibrated)))
            out_df = pd.DataFrame(miss_rows, columns=["chrom", "gpos", "gref", "galt", "pos", "ref_aa", "alt_aa", "llr_calibrated"])
            cache_p.parent.mkdir(parents=True, exist_ok=True)
            out_df.to_parquet(cache_p, index=False)
            print(f"  {gene:8s} (chr{chrom}): {len(out_df):5d} IDR missense GPN-Star rows ({time.time()-t0:.1f}s)", flush=True)
        else:
            out_df = pd.read_parquet(cache_p)
            print(f"  {gene:8s} (chr{chrom}): {len(out_df):5d} IDR missense GPN-Star rows (cached)", flush=True)
        manifest[f"gpn_star_{gene}"] = {
            "path": str(cache_p.relative_to(REPO)),
            "url": url,
            "bytes": cache_p.stat().st_size,
            "sha256": sha256_file(cache_p),
            "n_idr_missense_rows": len(out_df),
        }
        gpn_bgs[gene] = out_df
    return gpn_bgs


def fetch_phylop_idr_backgrounds(
    genes_info: dict[str, dict[str, Any]],
    cds_maps: dict[str, dict[str, Any]],
    offline: bool,
    manifest: dict,
) -> dict[str, dict[int, float]]:
    """Layer 2b: Query UCSC REST API hg38 phyloP100way across all IDR CDS exons per gene."""
    print("=== [6] Layer 2b: UCSC hg38 phyloP100way within-gene IDR coding-nt backgrounds ===", flush=True)
    phylop_maps: dict[str, dict[int, float]] = {}
    for gene, info in sorted(genes_info.items()):
        cache_p = REF_DIR / "phylop" / f"{gene}_phylop100way.json"
        cmap = cds_maps[gene]
        chrom = cmap["chrom"]
        if not cache_p.exists():
            if offline:
                raise FileNotFoundError(f"--offline requested but missing {cache_p}")
            plddts = info["plddts"]
            idr_nt_set: set[int] = set()
            for pos1, pl_val in plddts.items():
                if pl_val < 50.0:
                    nt1, nt2, nt3, _ = cmap["res_to_nt"][str(pos1)]
                    idr_nt_set.update((nt1, nt2, nt3))
            # Query only CDS exons that contain >= 1 IDR nucleotide
            scores: dict[str, float] = {}
            for cs, ce in cmap["cds_exons"]:
                if not any(cs <= x <= ce for x in idr_nt_set):
                    continue
                url = f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=phyloP100way;chrom=chr{chrom};start={cs - 1};end={ce}"
                r = requests.get(url, timeout=30)
                r.raise_for_status()
                j = r.json()
                entries = j.get(f"chr{chrom}") or j.get("phyloP100way") or []
                for it in entries:
                    val = float(it["value"])
                    # UCSC bigWig returns 0-based start, 1-based end
                    s1 = int(it["start"]) + 1
                    e1 = int(it["end"])
                    for gp in range(s1, e1 + 1):
                        if gp in idr_nt_set:
                            scores[str(gp)] = val
            cache_p.parent.mkdir(parents=True, exist_ok=True)
            cache_p.write_text(json.dumps({"gene": gene, "chrom": chrom, "n_idr_nts": len(scores), "scores": scores}) + "\n", encoding="utf-8")
            print(f"  {gene:8s} (chr{chrom}): {len(scores):5d}/{len(idr_nt_set):5d} IDR coding nts scored", flush=True)
        else:
            raw = json.loads(cache_p.read_text(encoding="utf-8"))
            scores = raw["scores"]
            print(f"  {gene:8s} (chr{chrom}): {len(scores):5d} IDR coding nts (cached)", flush=True)
        manifest[f"phylop100way_{gene}"] = {
            "path": str(cache_p.relative_to(REPO)),
            "url": f"https://api.genome.ucsc.edu/getData/track?genome=hg38;track=phyloP100way;chrom=chr{chrom}",
            "bytes": cache_p.stat().st_size,
            "sha256": sha256_file(cache_p),
            "n_idr_nts": len(scores),
        }
        phylop_maps[gene] = {int(k): float(v) for k, v in scores.items()}
    return phylop_maps


def load_elm_instances(target_accessions: set[str], offline: bool, manifest: dict) -> list[dict[str, Any]]:
    print("=== [7] Layer 5: ELM human true-positive instance-backed motifs ===", flush=True)
    elm_p = _http_get_cached(
        ELM_MIRROR_URL,
        REF_DIR / "elm" / "elm_instances.tsv",
        offline=offline,
        manifest=manifest,
        key="elm_instances",
    )
    lines = [ln for ln in elm_p.read_text(encoding="utf-8").splitlines() if not ln.startswith("#")]
    rows = list(csv.DictReader(lines, delimiter="\t"))
    kept = filter_elm_human_instances(rows, target_accessions)
    print(f"  ELM total rows: {len(rows)} -> Human true-positive on our 11 genes: {len(kept)}", flush=True)
    for k in kept:
        print(f"    {k['uniprot']} {k['start']}-{k['end']} {k['elm_identifier']} ({k['accession']})", flush=True)
    return kept


def load_psp_or_pending(target_accessions: set[str], manifest: dict) -> tuple[str, list[dict[str, Any]]]:
    print("=== [8] Layer 6: PhosphoSitePlus (LT_LIT >= 1 ONLY) ===", flush=True)
    psp_dir = REF_DIR / "phosphositeplus"
    psp_dir.mkdir(parents=True, exist_ok=True)
    files = sorted(list(psp_dir.glob("*_site_dataset.gz")) + list(psp_dir.glob("*_site_dataset")))
    if not files:
        print("  PhosphoSitePlus files absent -> explicitly flagging psp_ltp_status = PENDING_MANUAL_DOWNLOAD", flush=True)
        return "PENDING_MANUAL_DOWNLOAD", []
    all_kept: list[dict[str, Any]] = []
    for fp in files:
        manifest[f"psp_{fp.name}"] = {
            "path": str(fp.relative_to(REPO)),
            "url": "https://www.phosphosite.org/staticDownloads.action (manual academic download)",
            "bytes": fp.stat().st_size,
            "sha256": sha256_file(fp),
        }
        opener = gzip.open if fp.suffix == ".gz" else open
        with opener(fp, "rt", encoding="utf-8", errors="replace") as fh:
            raw_lines = fh.readlines()
        hdr_idx = next(i for i, ln in enumerate(raw_lines) if ln.startswith("GENE\t"))
        rows = list(csv.DictReader(raw_lines[hdr_idx:], delimiter="\t"))
        all_kept.extend(filter_psp_ltp_sites(rows, target_accessions))
    print(f"  PhosphoSitePlus LOADED ({len(files)} file(s)): {len(all_kept)} human LT_LIT >= 1 sites on 11 genes", flush=True)
    return "LOADED", all_kept


def extract_uniprot_nls_nes_and_exp_ptm(genes_info: dict[str, dict[str, Any]]) -> tuple[dict[str, list[dict]], dict[str, list[dict]]]:
    print("=== [9] Layer 7: UniProt NLS/NES + Literature ZIC3 NLS/NES (and diagnostic ECO:0000269 PTMs) ===", flush=True)
    signals_by_gene: dict[str, list[dict]] = {g: [] for g in genes_info}
    exp_ptm_by_gene: dict[str, list[dict]] = {g: [] for g in genes_info}

    for gene, info in sorted(genes_info.items()):
        uj = info["uniprot_json"]
        for feat in uj.get("features", []):
            ftype = feat.get("type", "")
            desc = (feat.get("description") or "").strip()
            loc = feat.get("location") or {}
            s_val = (loc.get("start") or {}).get("value")
            e_val = (loc.get("end") or {}).get("value")
            if s_val is None or e_val is None:
                continue
            s_i, e_i = int(s_val), int(e_val)
            # Layer 7: UniProt annotated NLS/NES
            if ftype in ("Motif", "Region") and re.search(r"\b(NLS|NES)\b|nuclear localization|nuclear export", desc, re.I):
                signals_by_gene[gene].append({
                    "gene": gene,
                    "uniprot": info["uniprot"],
                    "signal_type": "UniProt_" + ftype,
                    "start": s_i,
                    "end": e_i,
                    "label": f"{ftype}:{desc} ({s_i}-{e_i})",
                })
            # Diagnostic-only UniProt Modified residue with experimental ECO:0000269 evidence (excluded from gate)
            if ftype == "Modified residue":
                ev_codes = {ev.get("evidenceCode", "") for ev in feat.get("evidences", [])}
                if "ECO:0000269" in ev_codes:
                    exp_ptm_by_gene[gene].append({"pos": s_i, "desc": desc})

    for sig in ZIC3_LIT_SIGNALS:
        signals_by_gene["ZIC3"].append(sig)

    for gene in sorted(genes_info):
        sigs = signals_by_gene[gene]
        if sigs:
            plddts = genes_info[gene]["plddts"]
            for s in sigs:
                in_idr = any(plddts.get(p, 100.0) < 50.0 for p in range(s["start"], s["end"] + 1))
                print(f"  {gene:8s}: {s['start']}-{s['end']} {s['label']} (overlaps_IDR={in_idr})", flush=True)
    return signals_by_gene, exp_ptm_by_gene


def run_mps_worker(cmd: str, args_extra: list[str]) -> None:
    full_cmd = [str(OPEN_DDG_PY), str(MPS_WORKER), cmd, *args_extra]
    subprocess.run(full_cmd, check=True)


def fisher_or_ci(a: int, b: int, c: int, d: int) -> tuple[float, float, float, float]:
    """Two-sided Fisher exact p-value + Haldane-Anscombe OR and 95% CI for [[a, b], [c, d]]."""
    _, p = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    or_val = (aa * dd) / (bb * cc)
    se = math.sqrt(1.0 / aa + 1.0 / bb + 1.0 / cc + 1.0 / dd)
    lo = math.exp(math.log(or_val) - 1.96 * se)
    hi = math.exp(math.log(or_val) + 1.96 * se)
    return float(or_val), float(lo), float(hi), float(p)


def main() -> int:
    ap = argparse.ArgumentParser(description="Build controlled annotation-only 7-layer IDR tables for Paper 2.")
    ap.add_argument("--offline", action="store_true", help="Run strictly from local caches in inputs/chd/idr_refs/")
    args = ap.parse_args()

    REF_DIR.mkdir(parents=True, exist_ok=True)
    manifest: dict[str, Any] = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "gpn_star_revision": GPN_STAR_REV,
        "gpn_star_model": GPN_STAR_MODEL,
        "files": {},
    }
    mfiles = manifest["files"]

    # 1. Canonical sequence verification
    genes_info = fetch_uniprot_and_verify_monomers(args.offline, mfiles)
    seq_cache = REF_DIR / "canonical_sequences.json"
    seq_cache.write_text(
        json.dumps({g: {"uniprot": v["uniprot"], "length": v["length"], "sequence": v["sequence"]} for g, v in genes_info.items()}, indent=2) + "\n",
        encoding="utf-8",
    )

    # 2. Ensembl GRCh38 CDS exon maps (100% translated match asserted)
    cds_maps = fetch_ensembl_cds_and_verify_translation(genes_info, args.offline, mfiles)

    # 3. Layer 4: Pre-fixed AlphaMissense islands (computed strictly BEFORE reading patient variants!)
    am_data, isl_df = compute_prefixed_am_islands(genes_info, args.offline, mfiles)

    # 4. Layer 1b: AIUPred via venv-open-ddg
    aiu_cache = REF_DIR / "aiupred_scores.json"
    if not aiu_cache.exists():
        if args.offline:
            raise FileNotFoundError(f"--offline requested but missing {aiu_cache}")
        print("=== [Layer 1b] Running local AIUPred on all 11 canonical sequences (venv-open-ddg) ===", flush=True)
        run_mps_worker("aiupred", ["--seqs", str(seq_cache), "--out", str(aiu_cache)])
    aiu_raw = json.loads(aiu_cache.read_text(encoding="utf-8"))
    aiu_by_gene = {g: v["scores"] for g, v in aiu_raw["genes"].items()}
    mfiles["aiupred_scores"] = {"path": str(aiu_cache.relative_to(REPO)), "model": aiu_raw["model"], "bytes": aiu_cache.stat().st_size, "sha256": sha256_file(aiu_cache)}

    # 5. Layer 2a (GPN-Star) & Layer 2b (UCSC phyloP100way) full-gene IDR backgrounds
    gpn_bgs = fetch_gpn_star_idr_backgrounds(genes_info, cds_maps, args.offline, mfiles)
    phylop_bgs = fetch_phylop_idr_backgrounds(genes_info, cds_maps, args.offline, mfiles)

    # 6. Layers 5, 6, 7: ELM, PhosphoSitePlus (or pending), UniProt NLS/NES + lit ZIC3
    target_accs = {v["uniprot"] for v in genes_info.values()}
    elm_instances = load_elm_instances(target_accs, args.offline, mfiles)
    psp_status, psp_sites = load_psp_or_pending(target_accs, mfiles)
    signals_by_gene, exp_ptm_by_gene = extract_uniprot_nls_nes_and_exp_ptm(genes_info)

    # 7. Assemble ALL 4 arms (P-All n=99, P-NonBenign n=57, C1 n=43, C2 gnomAD AF >= 0.01)
    print("=== [10] Assembling 4 analysis arms (P-All, P-NonBenign, C1 ClinVar B/LB, C2 gnomAD Common) ===", flush=True)
    col = pd.read_csv(RO_DIR / "chd_concordance_v12_collapsed.csv")
    dna = pd.read_csv(DESK / "chd_dna_evidence_per_allele.csv")
    dna_chd = dna[dna["source_variant_id"].str.startswith("CHD_")].copy()
    dna_chd["vk"] = dna_chd["gene"].str.upper() + " " + dna_chd["hgvsp"].str.extract(r"p\.([A-Z]\d+[A-Z])")[0]
    dna_by_vk = dna_chd.drop_duplicates("vk").set_index("vk").to_dict(orient="index")

    # Also pull exact gnomAD v4.1.0 AF for cohort variants from gnomad_r4 cache
    gnomad_af_lookup: dict[tuple[str, int, str, str], float] = {}
    c2_controls = fetch_gnomad_common_idr_controls(genes_info, cds_maps, args.offline, mfiles)
    for gene in sorted(genes_info):
        gj = json.loads((REF_DIR / "gnomad" / f"{gene}_gnomad_r4.json").read_text(encoding="utf-8"))
        for v in gj["data"]["gene"]["variants"] or []:
            jnt = v.get("joint")
            if jnt and jnt.get("an", 0) > 0:
                af = float(jnt["ac"]) / float(jnt["an"])
            else:
                ac = (v.get("exome") or {}).get("ac", 0) + (v.get("genome") or {}).get("ac", 0)
                an = (v.get("exome") or {}).get("an", 0) + (v.get("genome") or {}).get("an", 0)
                af = float(ac) / float(an) if an > 0 else 0.0
            gnomad_af_lookup[(str(v["chrom"]).replace("chr", ""), int(v["pos"]), v["ref"].upper(), v["alt"].upper())] = af

    # Unified unique-variant table across cohort disordered (99 pat + 2 ZIC3 ref) + C2 common IDR controls
    var_records: dict[str, dict[str, Any]] = {}
    dis_cohort = col[~col["evaluable"]].copy()
    for _, r in dis_cohort.iterrows():
        vk = str(r["variant"])
        gene, pchange = vk.split(" ")
        m = re.match(r"^([A-Z])(\d+)([A-Z])$", pchange)
        assert m, f"Unexpected pchange {vk}"
        ref1, pos, alt1 = m.group(1), int(m.group(2)), m.group(3)
        drow = dna_by_vk.get(vk, {})
        chrom = str(drow.get("chromosome", "")).replace("chr", "")
        gpos = int(drow["position"]) if pd.notna(drow.get("position")) else -1
        gref = str(drow.get("reference", "")).upper()
        galt = str(drow.get("alternate", "")).upper()
        cv_cls = str(drow.get("clinvar_germline_classification", "")) if pd.notna(drow.get("clinvar_germline_classification")) else "Absent"
        cv_acc = str(drow.get("clinvar_accession", "")) if pd.notna(drow.get("clinvar_accession")) else ""
        is_cv_blb = bool(re.search(r"Benign|Likely benign", cv_cls, re.I))
        af = gnomad_af_lookup.get((chrom, gpos, gref, galt), 0.0)
        is_pat = (r["cohort"] == "patient_population")
        var_records[vk] = {
            "variant": vk,
            "gene": gene,
            "uniprot": genes_info[gene]["uniprot"],
            "ref": ref1,
            "pos": pos,
            "alt": alt1,
            "chrom": chrom,
            "gpos": gpos,
            "gref": gref,
            "galt": galt,
            "in_P_All": is_pat,
            "in_P_NonBenign": is_pat and (not is_cv_blb),
            "in_C1_ClinVar_BLB": is_cv_blb,
            "in_C2_gnomAD_Common": False,
            "cohort_source": r["cohort"],
            "clinvar_class": cv_cls,
            "clinvar_vcv": cv_acc,
            "franklin": str(r["franklin"]),
            "gnomad_v4_af": af,
            "gpn_from_dna_csv": float(drow["gpnstar_mammalian_llr_calibrated"]) if pd.notna(drow.get("gpnstar_mammalian_llr_calibrated")) else math.nan,
        }

    for c2 in c2_controls:
        vk = c2["variant"]
        if vk in var_records:
            var_records[vk]["in_C2_gnomAD_Common"] = True
            var_records[vk]["gnomad_v4_af"] = max(var_records[vk]["gnomad_v4_af"], c2["gnomad_af"])
        else:
            var_records[vk] = {
                "variant": vk,
                "gene": c2["gene"],
                "uniprot": genes_info[c2["gene"]]["uniprot"],
                "ref": c2["ref"],
                "pos": c2["pos"],
                "alt": c2["alt"],
                "chrom": c2["chrom"],
                "gpos": c2["gpos"],
                "gref": c2["gref"],
                "galt": c2["galt"],
                "in_P_All": False,
                "in_P_NonBenign": False,
                "in_C1_ClinVar_BLB": False,
                "in_C2_gnomAD_Common": True,
                "cohort_source": "gnomad_v4_common_control",
                "clinvar_class": "gnomAD_Common_Control",
                "clinvar_vcv": "",
                "franklin": "",
                "gnomad_v4_af": c2["gnomad_af"],
                "gpn_from_dna_csv": math.nan,
            }

    n_pall = sum(v["in_P_All"] for v in var_records.values())
    n_pnb = sum(v["in_P_NonBenign"] for v in var_records.values())
    n_c1 = sum(v["in_C1_ClinVar_BLB"] for v in var_records.values())
    n_c2 = sum(v["in_C2_gnomAD_Common"] for v in var_records.values())
    n_c1_c2 = sum(v["in_C1_ClinVar_BLB"] and v["in_C2_gnomAD_Common"] for v in var_records.values())
    print(f"  Arms assembled: P-All={n_pall}, P-NonBenign={n_pnb}, C1={n_c1}, C2={n_c2} (C1∩C2={n_c1_c2}); total unique IDR variants={len(var_records)}", flush=True)
    assert n_pall == 99 and n_pnb == 57 and n_c1 == 43, (n_pall, n_pnb, n_c1)

    # 8. Layer 3: ESM-2 (esm2_t33_650M_UR50D) on Apple MPS via venv-open-ddg
    esm_vars_p = REF_DIR / "esm2_variant_list.json"
    esm_cache_p = REF_DIR / "esm2_llr_cache.json"
    esm_var_list = [{"gene": v["gene"], "pos": v["pos"], "ref": v["ref"], "alt": v["alt"]} for v in var_records.values()]
    esm_vars_p.write_text(json.dumps(esm_var_list, indent=2) + "\n", encoding="utf-8")
    if not args.offline:
        print("=== [Layer 3] Running local ESM-2 (esm2_t33_650M_UR50D) masked-marginal LLRs on MPS ===", flush=True)
        run_mps_worker("esm2", ["--seqs", str(seq_cache), "--variants", str(esm_vars_p), "--out", str(esm_cache_p)])
    elif not esm_cache_p.exists():
        raise FileNotFoundError(f"--offline requested but missing {esm_cache_p}")
    esm_raw = json.loads(esm_cache_p.read_text(encoding="utf-8"))
    esm_scores = esm_raw["scores"]
    mfiles["esm2_llr_cache"] = {"path": str(esm_cache_p.relative_to(REPO)), "model": esm_raw["model"], "bytes": esm_cache_p.stat().st_size, "sha256": sha256_file(esm_cache_p)}

    # 9. Annotate every unique IDR variant identically across all 7 layers
    print("=== [11] Evaluating all 7 layers & annotation-only gate identically across patients & controls ===", flush=True)
    # Index ELM, PSP, GPN-Star, phyloP
    elm_by_acc: dict[str, list[dict]] = {}
    for e in elm_instances:
        elm_by_acc.setdefault(e["uniprot"], []).append(e)
    psp_by_acc: dict[str, list[dict]] = {}
    for s in psp_sites:
        psp_by_acc.setdefault(s["uniprot"], []).append(s)

    gpn_bg_arrays = {g: df["llr_calibrated"].to_numpy(dtype=float) for g, df in gpn_bgs.items()}
    gpn_allele_lookup: dict[tuple[str, int, str, str], float] = {}
    for g, df in gpn_bgs.items():
        for r in df.itertuples(index=False):
            gpn_allele_lookup[(str(r.chrom), int(r.gpos), str(r.gref), str(r.galt))] = float(r.llr_calibrated)
    phylop_bg_arrays = {g: np.array(list(mp.values()), dtype=float) for g, mp in phylop_bgs.items()}

    out_rows: list[dict[str, Any]] = []
    for vk, vr in sorted(var_records.items()):
        gene = vr["gene"]
        acc = vr["uniprot"]
        pos = vr["pos"]
        plddt = genes_info[gene]["plddts"][pos]
        aiupred_score = aiu_by_gene[gene][pos - 1]

        # Layer 2a: GPN-Star exact allele LLR & within-gene IDR percentile
        gpn_llr = gpn_allele_lookup.get((vr["chrom"], vr["gpos"], vr["gref"], vr["galt"]), vr["gpn_from_dna_csv"])
        bg_g = gpn_bg_arrays[gene]
        if not math.isnan(gpn_llr) and len(bg_g) > 0:
            gpn_idr_pct = float(100.0 * np.mean(bg_g >= gpn_llr))
        else:
            gpn_idr_pct = math.nan

        # Layer 2b: phyloP 100-way exact nucleotide & within-gene IDR percentile
        ph_val = phylop_bgs[gene].get(vr["gpos"], math.nan)
        bg_p = phylop_bg_arrays[gene]
        if not math.isnan(ph_val) and len(bg_p) > 0:
            phylop_idr_pct = float(100.0 * np.mean(bg_p <= ph_val))
        else:
            phylop_idr_pct = math.nan

        # Layer 3: ESM-2 LLR
        ekey = f"{gene}:{vr['ref']}{pos}{vr['alt']}"
        esm2_llr = float(esm_scores[ekey]["esm2_llr"]) if ekey in esm_scores else math.nan

        # Layer 4: Pre-fixed AM island
        am_info = am_data[gene]
        am_var_score = am_info["var_am"].get(f"{vr['ref']}{pos}{vr['alt']}", math.nan)
        am_res_mean = am_info["res_mean_am"].get(pos, math.nan)
        in_isl_20 = pos in am_info["pos_in_20"]
        in_isl_25 = pos in am_info["pos_in_25"]

        # Layer 5: ELM human true-positive instances
        elm_hits = [e for e in elm_by_acc.get(acc, []) if e["start"] <= pos <= e["end"]]
        elm_hit = len(elm_hits) > 0
        elm_ids = ";".join(sorted({f"{e['elm_identifier']}({e['start']}-{e['end']})" for e in elm_hits}))

        # Layer 6: PhosphoSitePlus LT_LIT >= 1 (exact residue or ±5 aa flanking window)
        if psp_status == "LOADED":
            psp_exact = [s for s in psp_by_acc.get(acc, []) if s["pos"] == pos]
            psp_win5 = [s for s in psp_by_acc.get(acc, []) if abs(s["pos"] - pos) <= 5]
            psp_hit: bool | None = len(psp_win5) > 0
            psp_detail = ";".join(sorted({f"{s['mod_rsd']}(LTP={s['lt_lit']})" for s in psp_win5}))
        else:
            psp_hit = None
            psp_detail = "PENDING_MANUAL_DOWNLOAD"

        # Diagnostic-only UniProt experimental PTM (ECO:0000269, ±5 aa, EXCLUDED from gate)
        up_ptms = [s for s in exp_ptm_by_gene[gene] if abs(s["pos"] - pos) <= 5]
        up_ptm_diag = ";".join(sorted({f"{s['pos']}:{s['desc']}" for s in up_ptms}))

        # Layer 7: UniProt NLS/NES + Literature ZIC3 NLS/NES
        sig_hits = [s for s in signals_by_gene[gene] if s["start"] <= pos <= s["end"]]
        nls_nes_hit = len(sig_hits) > 0
        nls_nes_detail = ";".join(sorted({s["label"] for s in sig_hits}))

        gate = evaluate_idr_gate(
            plddt=plddt,
            aiupred_score=aiupred_score,
            gpn_idr_pct=None if math.isnan(gpn_idr_pct) else gpn_idr_pct,
            phylop_idr_pct=None if math.isnan(phylop_idr_pct) else phylop_idr_pct,
            in_am_island_primary=in_isl_20,
            elm_human_instance_hit=elm_hit,
            psp_ltp_hit=psp_hit,
            psp_ltp_status=psp_status,
            uniprot_nls_nes_hit=nls_nes_hit,
        )

        out_rows.append({
            "variant": vk,
            "gene": gene,
            "uniprot": acc,
            "pos": pos,
            "ref": vr["ref"],
            "alt": vr["alt"],
            "chrom": vr["chrom"],
            "gpos": vr["gpos"],
            "gref": vr["gref"],
            "galt": vr["galt"],
            "in_P_All": vr["in_P_All"],
            "in_P_NonBenign": vr["in_P_NonBenign"],
            "in_P_NonBenign_Rare_1e3": vr["in_P_NonBenign"] and (vr["gnomad_v4_af"] < 1e-3),
            "in_C1_ClinVar_BLB": vr["in_C1_ClinVar_BLB"],
            "in_C2_gnomAD_Common": vr["in_C2_gnomAD_Common"],
            "cohort_source": vr["cohort_source"],
            "clinvar_class": vr["clinvar_class"],
            "clinvar_vcv": vr["clinvar_vcv"],
            "franklin": vr["franklin"],
            "gnomad_v4_af": round(vr["gnomad_v4_af"], 8),
            # Layer 1
            "plddt": round(plddt, 2),
            "aiupred_score": round(aiupred_score, 4),
            "confirmed_disordered": gate["confirmed_disordered"],
            "disorder_disagreement": gate["disorder_disagreement"],
            # Layer 2
            "gpn_star_mam_llr": round(gpn_llr, 4) if not math.isnan(gpn_llr) else math.nan,
            "gpn_star_idr_pct": round(gpn_idr_pct, 2) if not math.isnan(gpn_idr_pct) else math.nan,
            "gpn_top_decile": gate["gpn_top_decile"],
            "phylop100way": round(ph_val, 4) if not math.isnan(ph_val) else math.nan,
            "phylop_idr_pct": round(phylop_idr_pct, 2) if not math.isnan(phylop_idr_pct) else math.nan,
            "phylop_top_decile": gate["phylop_top_decile"],
            # Layer 3
            "esm2_llr": round(esm2_llr, 4) if not math.isnan(esm2_llr) else math.nan,
            # Layer 4
            "am_var_score": round(am_var_score, 4) if not math.isnan(am_var_score) else math.nan,
            "am_res_mean": round(am_res_mean, 4) if not math.isnan(am_res_mean) else math.nan,
            "gene_idr_am_median": round(am_info["gene_idr_am_median"], 4),
            "in_am_island_p20": in_isl_20,
            "in_am_island_p25": in_isl_25,
            # Layer 5
            "elm_human_instance_hit": elm_hit,
            "elm_human_instances": elm_ids,
            # Layer 6
            "psp_ltp_status": psp_status,
            "psp_ltp_hit": psp_hit if psp_hit is not None else math.nan,
            "psp_ltp_detail": psp_detail,
            "uniprot_exp_ptm_diagnostic": up_ptm_diag,
            # Layer 7
            "uniprot_nls_nes_hit": nls_nes_hit,
            "uniprot_nls_nes_detail": nls_nes_detail,
            # Gate outputs (strictly annotation-only)
            "B1_constraint": gate["B1_constraint"],
            "B1_both": gate["B1_both"],
            "B2_am_island": gate["B2_am_island"],
            "B3_motif_ptm_nls": gate["B3_motif_ptm_nls"],
            "B3_status": gate["B3_status"],
            "B3_pending_psp_upgrade": gate["B3_pending_psp_upgrade"],
            "n_buckets": gate["n_buckets"],
            "idr_annotation_label": gate["idr_annotation_label"],
        })

    ann_df = pd.DataFrame(out_rows)
    ann_out = RO_DIR / "chd_idr_annotations_v12.csv"
    ann_df.to_csv(ann_out, index=False)

    # 10. Build 4-arm control comparison table
    arms = [
        ("P_All", ann_df["in_P_All"]),
        ("P_NonBenign", ann_df["in_P_NonBenign"]),
        ("P_NonBenign_Rare_1e3", ann_df["in_P_NonBenign_Rare_1e3"]),
        ("C1_ClinVar_BLB", ann_df["in_C1_ClinVar_BLB"]),
        ("C2_gnomAD_Common", ann_df["in_C2_gnomAD_Common"]),
    ]
    metrics = [
        ("confirmed_disordered", lambda d: d["confirmed_disordered"]),
        ("disorder_disagreement", lambda d: d["disorder_disagreement"]),
        ("gpn_top_decile", lambda d: d["gpn_top_decile"]),
        ("phylop_top_decile", lambda d: d["phylop_top_decile"]),
        ("B1_constraint_either", lambda d: d["B1_constraint"]),
        ("B1_constraint_both", lambda d: d["B1_both"]),
        ("B2_am_island_p20", lambda d: d["in_am_island_p20"]),
        ("B2_am_island_p25", lambda d: d["in_am_island_p25"]),
        ("esm2_llr_le_neg7", lambda d: d["esm2_llr"] <= -7.0),
        ("elm_human_instance_hit", lambda d: d["elm_human_instance_hit"]),
        ("uniprot_nls_nes_hit", lambda d: d["uniprot_nls_nes_hit"]),
        ("B3_motif_ptm_nls", lambda d: d["B3_motif_ptm_nls"]),
        ("candidate_functional_in_idr", lambda d: d["idr_annotation_label"] == "candidate_functional_in_idr"),
        ("candidate_or_pending_psp", lambda d: (d["idr_annotation_label"] == "candidate_functional_in_idr") | (d["confirmed_disordered"] & (d["n_buckets"] == 1) & d["B3_pending_psp_upgrade"])),
    ]
    comp_rows = []
    for mname, fn in metrics:
        row: dict[str, Any] = {"metric": mname}
        counts: dict[str, tuple[int, int]] = {}
        for aname, mask in arms:
            sub = ann_df[mask]
            k = int(fn(sub).sum())
            n = len(sub)
            counts[aname] = (k, n)
            row[f"{aname}_k"] = k
            row[f"{aname}_n"] = n
            row[f"{aname}_pct"] = round(100.0 * k / n, 1) if n > 0 else math.nan
        # Fisher exact: P_NonBenign vs C1, P_NonBenign vs C2, and strictly disjoint P_NonBenign_Rare_1e3 vs C2
        k_p, n_p = counts["P_NonBenign"]
        for cname in ("C1_ClinVar_BLB", "C2_gnomAD_Common"):
            k_c, n_c = counts[cname]
            or_v, lo, hi, pv = fisher_or_ci(k_p, n_p - k_p, k_c, n_c - k_c)
            row[f"OR_PNB_vs_{cname}"] = round(or_v, 3)
            row[f"CI95_PNB_vs_{cname}"] = f"{lo:.2f}-{hi:.2f}"
            row[f"p_PNB_vs_{cname}"] = round(pv, 4)
        k_pr, n_pr = counts["P_NonBenign_Rare_1e3"]
        k_c2, n_c2 = counts["C2_gnomAD_Common"]
        or_r, lo_r, hi_r, pv_r = fisher_or_ci(k_pr, n_pr - k_pr, k_c2, n_c2 - k_c2)
        row["OR_PNB_Rare_1e3_vs_C2_gnomAD_Common"] = round(or_r, 3)
        row["CI95_PNB_Rare_1e3_vs_C2_gnomAD_Common"] = f"{lo_r:.2f}-{hi_r:.2f}"
        row["p_PNB_Rare_1e3_vs_C2_gnomAD_Common"] = round(pv_r, 4)
        comp_rows.append(row)

    comp_df = pd.DataFrame(comp_rows)
    comp_out = RO_DIR / "chd_idr_control_comparison_v12.csv"
    comp_df.to_csv(comp_out, index=False)

    # Write MANIFEST_SHA256.json
    manifest_p = REF_DIR / "MANIFEST_SHA256.json"
    manifest_p.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"\nWrote:\n  {RO_DIR / 'chd_idr_am_islands_v12.csv'}\n  {ann_out}\n  {comp_out}\n  {manifest_p}", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
