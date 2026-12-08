#!/usr/bin/env python3
"""Paired Apo-vs-Holo FoldX 5.1 Pilot Runner & ADR-0022 Adjudicator (validation/zn_pilot/).

DO NOT RUN until AlphaFold 3 Server .zip/.cif outputs are placed in ~/Desktop/COMAVI_Zn_Pilot/.

Workflow:
  1. Discover/extract AF3 .cif files from --af3-dir and convert every holo .cif via
     cif_to_foldx_pdb.py into three matched PDBs:
       - holo PDB         (all ZN HETATM records retained)
       - stripped-apo PDB (identical holo coordinates with ZN lines deleted; zero backbone drift)
       - af3-apo PDB      (matched apo AF3 .cif; full real-world AF3 apo vs. holo comparison)
  2. Enforce preflight_zn_check.py FIRST on ZIC3 holo monomer; abort immediately with a
     structured Z1/Z3 diagnostic if ZN atoms are dropped or Partial Covalent Bonds == 0.0.
  3. Execute canonical FoldX 5.1 RepairPDB + 5-replicate BuildModel (+ AnalyseComplex for
     zic3_gli3) with PR-1 QC gates (check_wt_clash, check_replicate_ci from comavi.qc.gates).
  4. Write Arm 1 and Arm 2 CSVs plus ADR0022_adjudication_summary.{json,md} evaluating exact
     Z1 / Z2 / Z3 pre-registered gates.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import pathlib
import re
import shutil
import statistics
import subprocess
import sys
import tempfile
import zipfile
from typing import Any

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser, Superimposer
from scipy import stats

PILOT_DIR = pathlib.Path(__file__).resolve().parent
REPO_ROOT = PILOT_DIR.parents[1]
SRC_DIR = REPO_ROOT / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))
if str(PILOT_DIR) not in sys.path:
    sys.path.insert(0, str(PILOT_DIR))

from cif_to_foldx_pdb import convert_cif_to_foldx_pdb  # noqa: E402
from preflight_zn_check import (  # noqa: E402
    _count_zn_hetatms,
    _find_col,
    _parse_dif_fxout,
    run_preflight_zn_check,
)
from comavi.qc.gates import check_replicate_ci, check_wt_clash  # noqa: E402


# ---------------------------------------------------------------------------
# PDB ZN-stripping & structural utilities
# ---------------------------------------------------------------------------

def strip_zn_from_pdb(holo_pdb: pathlib.Path, stripped_apo_pdb: pathlib.Path) -> dict[str, int]:
    """Delete ZN HETATM lines and their dedicated TER lines while keeping protein coords identical."""
    lines = holo_pdb.read_text(encoding="utf-8", errors="replace").splitlines(keepends=True)
    out_lines: list[str] = []
    removed_zn = 0
    removed_ter = 0
    retained_atoms = 0
    zn_chain_res: set[tuple[str, str]] = set()

    for line in lines:
        rec = line[:6].strip().upper()
        resname = line[17:20].strip().upper() if len(line) >= 20 else ""
        if rec == "HETATM" and resname == "ZN":
            chain = line[21:22].strip() if len(line) >= 22 else ""
            resseq = line[22:26].strip() if len(line) >= 26 else ""
            zn_chain_res.add((chain, resseq))
            removed_zn += 1
            continue
        if rec == "TER":
            chain = line[21:22].strip() if len(line) >= 22 else ""
            resseq = line[22:26].strip() if len(line) >= 26 else ""
            if resname == "ZN" or (chain, resseq) in zn_chain_res:
                removed_ter += 1
                continue
        if rec == "ATOM":
            retained_atoms += 1
        out_lines.append(line)

    stripped_apo_pdb.parent.mkdir(parents=True, exist_ok=True)
    stripped_apo_pdb.write_text("".join(out_lines), encoding="utf-8")
    return {
        "removed_zn_hetatm": removed_zn,
        "removed_zn_ter": removed_ter,
        "retained_atom_lines": retained_atoms,
    }


def compute_ca_rmsd(
    pdb_a: pathlib.Path,
    pdb_b: pathlib.Path,
    *,
    chain_id: str = "A",
    start_res: int = 251,
    end_res: int = 415,
) -> float:
    """Compute Kabsch-superimposed CA RMSD (Å) over a residue window."""
    parser = PDBParser(QUIET=True)
    m_a = next(parser.get_structure("a", str(pdb_a)).get_models())
    m_b = next(parser.get_structure("b", str(pdb_b)).get_models())
    ch_a, ch_b = m_a[chain_id], m_b[chain_id]
    atoms_a, atoms_b = [], []
    for pos in range(start_res, end_res + 1):
        key = (" ", pos, " ")
        if key in ch_a and key in ch_b and "CA" in ch_a[key] and "CA" in ch_b[key]:
            atoms_a.append(ch_a[key]["CA"])
            atoms_b.append(ch_b[key]["CA"])
    if len(atoms_a) < 3:
        raise ValueError(f"Insufficient shared CA atoms ({len(atoms_a)}) in {chain_id}:{start_res}-{end_res}")
    sup = Superimposer()
    sup.set_atoms(atoms_a, atoms_b)
    return round(float(sup.rms), 4)


def discover_af3_cifs(af3_dir: pathlib.Path, extract_dir: pathlib.Path) -> dict[str, pathlib.Path]:
    """Locate or extract *_model_0.cif files from AF3 Server downloads (.zip or unzipped dirs)."""
    extract_dir.mkdir(parents=True, exist_ok=True)
    for zp in sorted(af3_dir.glob("*.zip")):
        target = extract_dir / zp.stem
        if not target.exists():
            with zipfile.ZipFile(zp, "r") as zf:
                zf.extractall(target)

    found: dict[str, pathlib.Path] = {}
    search_roots = [af3_dir, extract_dir]
    for root in search_roots:
        for cif in sorted(root.rglob("*.cif")):
            stem = cif.stem.lower()
            # Prefer model_0 if multiple models exist
            if "model_" in stem and not stem.endswith("model_0"):
                continue
            # Normalize AF3 Server naming: fold_<job_name>_model_0.cif -> <job_name>
            job = re.sub(r"^fold_", "", stem)
            job = re.sub(r"_model_0$", "", job)
            found.setdefault(job, cif)
    return found


def prepare_paired_pdbs(
    *,
    holo_cif: pathlib.Path,
    apo_cif: pathlib.Path | None,
    out_dir: pathlib.Path,
    prefix: str,
    expected_zn: int,
    expected_zic3_zn: int = 0,
    zic3_chain: str = "A",
) -> dict[str, Any]:
    """Produce holo, stripped-apo, and (if provided) af3-apo PDBs from AF3 .cif inputs."""
    out_dir.mkdir(parents=True, exist_ok=True)
    holo_pdb = out_dir / f"{prefix}_holo.pdb"
    stripped_apo_pdb = out_dir / f"{prefix}_stripped_apo.pdb"
    af3_apo_pdb = out_dir / f"{prefix}_af3_apo.pdb" if apo_cif is not None else None

    holo_report = convert_cif_to_foldx_pdb(
        holo_cif,
        holo_pdb,
        zic3_chain=zic3_chain,
        expected_zn=expected_zn,
        expected_zic3_zn=expected_zic3_zn,
    )
    strip_report = strip_zn_from_pdb(holo_pdb, stripped_apo_pdb)
    apo_report = None
    if apo_cif is not None and af3_apo_pdb is not None:
        apo_report = convert_cif_to_foldx_pdb(
            apo_cif,
            af3_apo_pdb,
            zic3_chain=zic3_chain,
            expected_zn=0,
            expected_zic3_zn=0,
        )

    return {
        "holo_pdb": holo_pdb,
        "stripped_apo_pdb": stripped_apo_pdb,
        "af3_apo_pdb": af3_apo_pdb,
        "holo_cif_report": holo_report,
        "strip_report": strip_report,
        "apo_cif_report": apo_report,
    }


def prepare_crystal_holo_and_stripped(
    crystal_pdb: pathlib.Path,
    out_dir: pathlib.Path,
    *,
    chain_id: str = "A",
) -> tuple[pathlib.Path, pathlib.Path, int]:
    """Isolate target protein chain + its coordinated ZN ion(s) for Arm 2B crystal control."""
    out_dir.mkdir(parents=True, exist_ok=True)
    holo_out = out_dir / f"{crystal_pdb.stem}_{chain_id}_holo.pdb"
    stripped_out = out_dir / f"{crystal_pdb.stem}_{chain_id}_stripped_apo.pdb"

    lines = crystal_pdb.read_text(encoding="utf-8", errors="replace").splitlines(keepends=True)
    prot_lines: list[str] = []
    zn_lines: list[str] = []
    for line in lines:
        rec = line[:6].strip().upper()
        if rec == "ATOM" and len(line) >= 22 and line[21] == chain_id:
            altloc = line[16]
            if altloc in (" ", "A"):
                prot_lines.append(line[:16] + " " + line[17:])
        elif rec == "HETATM" and len(line) >= 22 and line[21] == chain_id and line[17:20].strip().upper() == "ZN":
            # Put ZN on disjoint ion chain Z for FoldX 5.1 consistency
            zline = line[:21] + "Z" + f"{501 + len(zn_lines):4d}" + line[26:]
            zn_lines.append(zline)

    holo_txt = "".join(prot_lines) + "TER\n" + "".join(z + "TER\n" for z in zn_lines) + "END\n"
    holo_out.write_text(holo_txt, encoding="utf-8")
    strip_zn_from_pdb(holo_out, stripped_out)
    return holo_out, stripped_out, len(zn_lines)


# ---------------------------------------------------------------------------
# FoldX 5.1 canonical execution helpers (RepairPDB, BuildModel, AnalyseComplex)
# ---------------------------------------------------------------------------

def _link_rotabase(work_dir: pathlib.Path, foldx_bin: pathlib.Path, rotabase: pathlib.Path | None) -> None:
    rb = rotabase or (foldx_bin.parent / "rotabase.txt")
    dst = work_dir / "rotabase.txt"
    if rb.is_file() and not dst.exists():
        os.symlink(rb, dst)


def run_foldx_repair(
    pdb_path: pathlib.Path,
    work_dir: pathlib.Path,
    foldx_bin: pathlib.Path,
    *,
    rotabase: pathlib.Path | None = None,
    timeout: float = 1800.0,
) -> pathlib.Path:
    work_dir.mkdir(parents=True, exist_ok=True)
    local_pdb = work_dir / pdb_path.name
    shutil.copy2(pdb_path, local_pdb)
    _link_rotabase(work_dir, foldx_bin, rotabase)
    cmd = [
        str(foldx_bin),
        "--command=RepairPDB",
        f"--pdb={local_pdb.name}",
        "--output-dir=.",
        "--repair_Interface=ALL",
        "--ionStrength=0.05",
        "--pH=7.0",
        "--temperature=298.0",
    ]
    proc = subprocess.run(cmd, cwd=work_dir, capture_output=True, text=True, timeout=timeout, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"RepairPDB failed for {pdb_path.name} (rc={proc.returncode}): {proc.stderr[-600:]}")
    repaired = work_dir / f"{local_pdb.stem}_Repair.pdb"
    if not repaired.is_file():
        raise RuntimeError(f"RepairPDB completed without creating {repaired}")
    return repaired


def _parse_analyse_complex_summary(summary_path: pathlib.Path) -> tuple[float, float | None]:
    """Parse FoldX Summary_*_AC.fxout for Interaction Energy and van der Waals clashes."""
    lines = summary_path.read_text(encoding="utf-8", errors="replace").splitlines()
    header: list[str] | None = None
    for line in lines:
        if not line.strip():
            continue
        if "Interaction Energy" in line and "\t" in line:
            header = [h.strip() for h in line.split("\t")]
            continue
        if header is not None:
            parts = line.split("\t")
            if len(parts) < len(header):
                continue
            row = {h: p.strip() for h, p in zip(header, parts)}
            ie = float(row["Interaction Energy"])
            vdw = None
            for cand in ("Van der Waals clashes", "van der Waals clashes", "IntraclashesGroup1"):
                if cand in row:
                    try:
                        vdw = float(row[cand])
                        break
                    except ValueError:
                        pass
            return ie, vdw
    raise RuntimeError(f"Could not parse Interaction Energy from {summary_path}")


def run_foldx_buildmodel_and_optional_ac(
    repaired_pdb: pathlib.Path,
    mutation: str,
    chain_id: str,
    work_dir: pathlib.Path,
    foldx_bin: pathlib.Path,
    *,
    replicates: int = 5,
    analyse_complex_chains: str | None = None,
    rotabase: pathlib.Path | None = None,
    timeout: float = 1800.0,
) -> dict[str, Any]:
    """Run canonical FoldX 5.1 BuildModel (n replicates) + optional AnalyseComplex with PR-1 QC."""
    work_dir.mkdir(parents=True, exist_ok=True)
    local_pdb = work_dir / repaired_pdb.name
    shutil.copy2(repaired_pdb, local_pdb)
    _link_rotabase(work_dir, foldx_bin, rotabase)

    mut_code = f"{mutation[0]}{chain_id}{mutation[1:-1]}{mutation[-1]};"
    (work_dir / "individual_list.txt").write_text(mut_code + "\n", encoding="utf-8")

    cmd = [
        str(foldx_bin),
        "--command=BuildModel",
        f"--pdb={local_pdb.name}",
        "--mutant-file=individual_list.txt",
        f"--numberOfRuns={replicates}",
        "--moveNeighbours=1",
        "--out-pdb=1",
        "--output-dir=.",
        "--ionStrength=0.05",
        "--pH=7.0",
        "--temperature=298.0",
    ]
    proc = subprocess.run(cmd, cwd=work_dir, capture_output=True, text=True, timeout=timeout, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"BuildModel failed for {mutation} (rc={proc.returncode}): {proc.stderr[-600:]}")

    dif_files = sorted(work_dir.glob("Dif_*.fxout"))
    if len(dif_files) != 1:
        raise RuntimeError(f"Expected 1 Dif_*.fxout in {work_dir}, found {len(dif_files)}")
    rows = _parse_dif_fxout(dif_files[0])
    ddg_reps = [_find_col(r, ("total energy",))[1] for r in rows]
    pcov_reps = [
        _find_col(r, ("Partial Covalent Bonds", "partial covalent bonds", "Partial Covalent Interactions"))[1]
        for r in rows
    ]
    ddg_mean = statistics.fmean(ddg_reps)
    ddg_sd = statistics.stdev(ddg_reps) if len(ddg_reps) >= 2 else 0.0
    pcov_mean = statistics.fmean(pcov_reps)
    ci_qc = check_replicate_ci(ddg_reps)

    result: dict[str, Any] = {
        "mutation": mutation,
        "foldx_code": mut_code,
        "ddg_mean": round(ddg_mean, 4),
        "ddg_sd": round(ddg_sd, 4),
        "partial_cov_mean": round(pcov_mean, 4),
        "n_replicates": len(ddg_reps),
        "replicate_ci_status": ci_qc.status,
        "replicate_ci_passed": ci_qc.passed,
        "ddg_bind_mean": None,
        "ddg_bind_sd": None,
        "wt_interaction_energy": None,
        "wt_vdw_clash": None,
        "wt_clash_qc_status": None,
        "binding_axis_retained": None,
    }

    if analyse_complex_chains:
        bind_reps: list[float] = []
        wt_ies: list[float] = []
        wt_vdws: list[float] = []
        for idx in range(len(ddg_reps)):
            mut_pdb = work_dir / f"{local_pdb.stem}_1_{idx}.pdb"
            wt_pdb = work_dir / f"WT_{local_pdb.stem}_1_{idx}.pdb"
            if not (mut_pdb.is_file() and wt_pdb.is_file()):
                continue
            ac_dir = work_dir / f"ac_{idx}"
            ac_dir.mkdir(exist_ok=True)
            _link_rotabase(ac_dir, foldx_bin, rotabase)
            for tag, src in (("wt", wt_pdb), ("mut", mut_pdb)):
                dst = ac_dir / f"{tag}.pdb"
                shutil.copy2(src, dst)
                ac_cmd = [
                    str(foldx_bin),
                    "--command=AnalyseComplex",
                    f"--pdb={dst.name}",
                    f"--analyseComplexChains={analyse_complex_chains}",
                    "--output-dir=.",
                    "--ionStrength=0.05",
                    "--pH=7.0",
                    "--temperature=298.0",
                ]
                ac_p = subprocess.run(ac_cmd, cwd=ac_dir, capture_output=True, text=True, timeout=timeout, check=False)
                if ac_p.returncode != 0:
                    raise RuntimeError(f"AnalyseComplex failed for {mutation} rep {idx}: {ac_p.stderr[-400:]}")
            wt_sum = next(ac_dir.glob("Summary_wt*_AC.fxout"))
            mut_sum = next(ac_dir.glob("Summary_mut*_AC.fxout"))
            wt_ie, wt_vdw = _parse_analyse_complex_summary(wt_sum)
            mut_ie, _ = _parse_analyse_complex_summary(mut_sum)
            wt_ies.append(wt_ie)
            if wt_vdw is not None:
                wt_vdws.append(wt_vdw)
            bind_reps.append(mut_ie - wt_ie)

        if bind_reps:
            wt_ie_mean = statistics.fmean(wt_ies)
            wt_vdw_mean = statistics.fmean(wt_vdws) if wt_vdws else None
            clash_qc = check_wt_clash(wt_ie_mean, wt_vdw_mean)
            result["wt_interaction_energy"] = round(wt_ie_mean, 4)
            result["wt_vdw_clash"] = round(wt_vdw_mean, 4) if wt_vdw_mean is not None else None
            result["wt_clash_qc_status"] = clash_qc.status
            result["binding_axis_retained"] = "protein_protein_binding" in clash_qc.retained_axes
            if result["binding_axis_retained"]:
                result["ddg_bind_mean"] = round(statistics.fmean(bind_reps), 4)
                result["ddg_bind_sd"] = round(statistics.stdev(bind_reps) if len(bind_reps) >= 2 else 0.0, 4)
    return result


# ---------------------------------------------------------------------------
# Pre-registered ADR-0022 Z1 / Z2 / Z3 Gate Evaluation (pure, offline-testable)
# ---------------------------------------------------------------------------

def _safe_spearman(x: np.ndarray, y: np.ndarray) -> float:
    mask = np.isfinite(x) & np.isfinite(y)
    if mask.sum() < 3:
        return float("nan")
    if np.std(x[mask]) == 0.0 or np.std(y[mask]) == 0.0:
        return float("nan")
    rho, _ = stats.spearmanr(x[mask], y[mask])
    return float(rho)


def _compute_auroc(scores: np.ndarray, labels: np.ndarray) -> float:
    """Compute exact Mann-Whitney AUROC without external sklearn dependency."""
    mask = np.isfinite(scores)
    s = scores[mask]
    y = labels[mask].astype(bool)
    n_pos = int(y.sum())
    n_neg = int((~y).sum())
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = stats.rankdata(s)
    pos_rank_sum = float(ranks[y].sum())
    return (pos_rank_sum - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)


def evaluate_gate_z1(
    *,
    cif_report: dict[str, Any],
    preflight_report: dict[str, Any],
    max_replicate_sd: float | None = None,
    zf_ca_rmsd: float | None = None,
) -> dict[str, Any]:
    """Evaluate ADR-0022 Gate Z1 (Technical & Coordination Integrity)."""
    c1 = bool(cif_report.get("all_5_zn_canonical_pass", False))
    c2 = bool(preflight_report.get("zn_retained_in_repair", False))
    c3 = bool(preflight_report.get("z1_preflight_pass", False))
    c4_sd = True if max_replicate_sd is None else (max_replicate_sd <= 0.5)
    c4_rmsd = True if zf_ca_rmsd is None else (zf_ca_rmsd <= 1.5)
    passed = c1 and c2 and c3 and c4_sd and c4_rmsd
    return {
        "gate": "Z1",
        "passed": passed,
        "criteria": {
            "all_5_zn_within_1p9_2p6A": c1,
            "all_5_zn_retained_in_repair": c2,
            "preflight_partial_cov_pass": c3,
            "replicate_sd_le_0p5": c4_sd,
            "zf_ca_rmsd_le_1p5A": c4_rmsd,
        },
        "metrics": {
            "max_replicate_sd": max_replicate_sd,
            "zf_ca_rmsd_angstrom": zf_ca_rmsd,
            "c253s_partial_cov": preflight_report.get("mutations", {}).get("ZIC3_C253S", {}).get("partial_covalent_bonds_ddg"),
            "t323m_partial_cov": preflight_report.get("mutations", {}).get("ZIC3_T323M", {}).get("partial_covalent_bonds_ddg"),
        },
        "outcome_if_fail": "HALT (Technical Block): FoldX 5.1 did not reliably parameterize AF3 ZN coordinates.",
    }


def evaluate_gate_z2(arm1_df: pd.DataFrame) -> dict[str, Any]:
    """Evaluate ADR-0022 Gate Z2 (Arm 1 Paired Biological Signal & Specificity)."""
    by_mut = arm1_df.set_index("mutation")

    # 1. Primary sensitivity rescue targets: C253S & H281Y
    rescue_details = {}
    rescue_pass = True
    for mut in ("C253S", "H281Y"):
        if mut not in by_mut.index:
            rescue_pass = False
            rescue_details[mut] = {"present": False}
            continue
        r = by_mut.loc[mut]
        holo = float(r["ddg_holo"])
        apo = float(r["ddg_af3_apo"]) if pd.notna(r.get("ddg_af3_apo")) else float(r["ddg_stripped_apo"])
        shift = holo - apo
        ok = (shift >= 1.5) and (holo >= 2.0)
        rescue_pass = rescue_pass and ok
        rescue_details[mut] = {
            "ddg_apo": round(apo, 4),
            "ddg_holo": round(holo, 4),
            "shift": round(shift, 4),
            "passed": ok,
        }

    # 2. Non-ligand interface controls: T323M, S402P, K405E
    nonlig_details = {}
    nonlig_pass = True
    for mut in ("T323M", "S402P", "K405E"):
        if mut not in by_mut.index:
            nonlig_pass = False
            nonlig_details[mut] = {"present": False}
            continue
        r = by_mut.loc[mut]
        holo = float(r["ddg_holo"])
        apo = float(r["ddg_af3_apo"]) if pd.notna(r.get("ddg_af3_apo")) else float(r["ddg_stripped_apo"])
        abs_shift = abs(holo - apo)
        mono_ok = abs_shift < 1.0
        # If zic3_gli3 binding is present, confirm disrupting signal preserved (|ddg_bind_holo| >= 1.0)
        bind_val = r.get("ddg_bind_holo")
        bind_ok = True if pd.isna(bind_val) else (abs(float(bind_val)) >= 1.0)
        ok = mono_ok and bind_ok
        nonlig_pass = nonlig_pass and ok
        nonlig_details[mut] = {
            "abs_monomer_shift": round(abs_shift, 4),
            "monomer_neutral_ok": mono_ok,
            "ddg_bind_holo": None if pd.isna(bind_val) else round(float(bind_val), 4),
            "binding_preserved_ok": bind_ok,
            "passed": ok,
        }

    # 3. Ordered-ZF negative controls specificity (>= 85% with ddg_holo < 2.0 and median |shift| < 0.5)
    neg = arm1_df[arm1_df["role"] == "negative_control"].copy()
    if len(neg) == 0:
        spec_rate = float("nan")
        med_abs_shift = float("nan")
        benign_pass = False
    else:
        apo_col = "ddg_af3_apo" if neg["ddg_af3_apo"].notna().all() else "ddg_stripped_apo"
        spec_rate = float((neg["ddg_holo"] < 2.0).mean())
        med_abs_shift = float((neg["ddg_holo"] - neg[apo_col]).abs().median())
        benign_pass = (spec_rate >= 0.85) and (med_abs_shift < 0.5)

    passed = rescue_pass and nonlig_pass and benign_pass
    return {
        "gate": "Z2",
        "passed": passed,
        "criteria": {
            "primary_ligand_rescue_pass": rescue_pass,
            "non_ligand_preservation_pass": nonlig_pass,
            "benign_specificity_pass": benign_pass,
        },
        "metrics": {
            "rescue": rescue_details,
            "non_ligand_controls": nonlig_details,
            "n_negative_controls": int(len(neg)),
            "negative_specificity": None if math.isnan(spec_rate) else round(spec_rate, 4),
            "negative_median_abs_shift": None if math.isnan(med_abs_shift) else round(med_abs_shift, 4),
        },
        "outcome_if_fail": "STOP AT PILOT (Diagnostic Only): Do not integrate into COMAVI scoring.",
    }


def evaluate_gate_z3(
    arm2_df: pd.DataFrame,
    *,
    n_bootstrap: int = 2000,
    seed: int = 20261208,
) -> dict[str, Any]:
    """Evaluate ADR-0022 Gate Z3 (Arm 2 Sign-Aligned Experimental Calibration & Bootstrap CI)."""
    df = arm2_df.copy()
    exp = df["exp_destabilization"].astype(float).to_numpy()
    holo = df["ddg_holo"].astype(float).to_numpy()
    apo = df["ddg_stripped_apo"].astype(float).to_numpy()
    is_lig = df["is_zn_ligand"].astype(bool).to_numpy()
    is_destab = df["is_destabilizing_exp"].astype(bool).to_numpy()

    rho_holo = _safe_spearman(holo, exp)
    rho_apo = _safe_spearman(apo, exp)
    delta_rho = rho_holo - rho_apo if (np.isfinite(rho_holo) and np.isfinite(rho_apo)) else float("nan")

    # Non-ligand rank-correlation preservation
    rho_holo_non = _safe_spearman(holo[~is_lig], exp[~is_lig])
    rho_apo_non = _safe_spearman(apo[~is_lig], exp[~is_lig])
    delta_rho_non = (
        rho_holo_non - rho_apo_non if (np.isfinite(rho_holo_non) and np.isfinite(rho_apo_non)) else float("nan")
    )

    # Bootstrap 95% CI for delta_rho (stratified by system_id when >=2 systems)
    rng = np.random.default_rng(seed)
    systems = df["system_id"].astype(str).to_numpy()
    unique_sys = sorted(set(systems))
    boot_deltas: list[float] = []
    if len(df) >= 6:
        idx_by_sys = {s: np.where(systems == s)[0] for s in unique_sys}
        for _ in range(n_bootstrap):
            if len(unique_sys) >= 2:
                sampled_sys = rng.choice(unique_sys, size=len(unique_sys), replace=True)
                idxs = np.concatenate([rng.choice(idx_by_sys[s], size=len(idx_by_sys[s]), replace=True) for s in sampled_sys])
            else:
                idxs = rng.choice(len(df), size=len(df), replace=True)
            rh = _safe_spearman(holo[idxs], exp[idxs])
            ra = _safe_spearman(apo[idxs], exp[idxs])
            if np.isfinite(rh) and np.isfinite(ra):
                boot_deltas.append(rh - ra)

    ci_low = float(np.quantile(boot_deltas, 0.025)) if boot_deltas else float("nan")
    ci_high = float(np.quantile(boot_deltas, 0.975)) if boot_deltas else float("nan")
    auroc_holo = _compute_auroc(holo, is_destab)
    auroc_apo = _compute_auroc(apo, is_destab)

    # Calibration slope (OLS: ddg_holo ~ slope * exp_destabilization + intercept)
    valid = np.isfinite(holo) & np.isfinite(exp)
    if valid.sum() >= 3 and np.std(exp[valid]) > 0:
        lr = stats.linregress(exp[valid], holo[valid])
        slope, intercept = float(lr.slope), float(lr.intercept)
    else:
        slope, intercept = float("nan"), float("nan")

    # Subcohort breakdown
    subcohort_metrics: dict[str, Any] = {}
    if "arm_subcohort" in df.columns:
        for sub, sdf in df.groupby("arm_subcohort"):
            se = sdf["exp_destabilization"].astype(float).to_numpy()
            sh = sdf["ddg_holo"].astype(float).to_numpy()
            sa = sdf["ddg_stripped_apo"].astype(float).to_numpy()
            sy = sdf["is_destabilizing_exp"].astype(bool).to_numpy()
            subcohort_metrics[str(sub)] = {
                "n": int(len(sdf)),
                "n_zn_ligand": int(sdf["is_zn_ligand"].astype(bool).sum()),
                "rho_holo": round(_safe_spearman(sh, se), 4),
                "rho_stripped_apo": round(_safe_spearman(sa, se), 4),
                "auroc_holo": round(_compute_auroc(sh, sy), 4),
                "auroc_stripped_apo": round(_compute_auroc(sa, sy), 4),
            }

    c1 = np.isfinite(delta_rho) and (delta_rho > 0.0) and np.isfinite(ci_low) and (ci_low > 0.0)
    c2 = np.isfinite(auroc_holo) and (auroc_holo >= 0.75)
    c3 = np.isfinite(delta_rho_non) and (delta_rho_non >= -0.03)
    passed = bool(c1 and c2 and c3)

    return {
        "gate": "Z3",
        "passed": passed,
        "criteria": {
            "delta_rho_gt_0_and_ci95_low_gt_0": bool(c1),
            "holo_auroc_ge_0p75": bool(c2),
            "non_ligand_delta_rho_ge_neg0p03": bool(c3),
        },
        "metrics": {
            "n_total": int(len(df)),
            "n_systems": len(unique_sys),
            "n_zn_ligand": int(is_lig.sum()),
            "rho_holo": None if math.isnan(rho_holo) else round(rho_holo, 4),
            "rho_stripped_apo": None if math.isnan(rho_apo) else round(rho_apo, 4),
            "delta_rho": None if math.isnan(delta_rho) else round(delta_rho, 4),
            "delta_rho_ci95": [
                None if math.isnan(ci_low) else round(ci_low, 4),
                None if math.isnan(ci_high) else round(ci_high, 4),
            ],
            "delta_rho_nonligand": None if math.isnan(delta_rho_non) else round(delta_rho_non, 4),
            "auroc_holo": None if math.isnan(auroc_holo) else round(auroc_holo, 4),
            "auroc_stripped_apo": None if math.isnan(auroc_apo) else round(auroc_apo, 4),
            "calibration_slope": None if math.isnan(slope) else round(slope, 4),
            "calibration_intercept": None if math.isnan(intercept) else round(intercept, 4),
            "subcohorts": subcohort_metrics,
        },
        "outcome_if_fail": "SCOPED ANNOTATION ONLY (Z2b): Emit qualitative zn_coordination_disrupted cofactor flag; do not alter ISDS-v1.",
    }


def adjudicate_adr0022(
    z1: dict[str, Any],
    z2: dict[str, Any] | None,
    z3: dict[str, Any] | None,
    *,
    diagnostic_note: str | None = None,
) -> dict[str, Any]:
    """Combine Z1, Z2, Z3 sequentially into final ADR-0022 decision record."""
    if not z1.get("passed"):
        decision = "HALT_TECHNICAL_BLOCK_Z1"
        rationale = diagnostic_note or z1["outcome_if_fail"]
    elif z2 is None or not z2.get("passed"):
        decision = "STOP_AT_PILOT_DIAGNOSTIC_Z2"
        rationale = diagnostic_note or (z2["outcome_if_fail"] if z2 else "Gate Z2 not evaluated.")
    elif z3 is None or not z3.get("passed"):
        decision = "SCOPED_ANNOTATION_ONLY_Z2B"
        rationale = diagnostic_note or (z3["outcome_if_fail"] if z3 else "Gate Z3 not evaluated.")
    else:
        decision = "PROMOTE_HOLO_ZN_AXIS_ADR0022"
        rationale = "All pre-registered gates (Z1, Z2, Z3) passed; eligible for ADR-0022 promotion proposal."

    return {
        "adr": "ADR-0022",
        "decision": decision,
        "rationale": rationale,
        "gates": {"Z1": z1, "Z2": z2, "Z3": z3},
    }


def write_adjudication_outputs(summary: dict[str, Any], results_dir: pathlib.Path) -> tuple[pathlib.Path, pathlib.Path]:
    results_dir.mkdir(parents=True, exist_ok=True)
    json_path = results_dir / "ADR0022_adjudication_summary.json"
    md_path = results_dir / "ADR0022_adjudication_summary.md"
    json_path.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")

    lines = [
        "# ADR-0022 Holo-Zn²⁺ Pilot Adjudication Summary",
        "",
        f"- **Decision:** `{summary['decision']}`",
        f"- **Rationale:** {summary['rationale']}",
        "",
        "## Gate Status",
        "",
        "| Gate | Status | Key Criteria |",
        "|---|---|---|",
    ]
    for gname in ("Z1", "Z2", "Z3"):
        g = summary["gates"].get(gname)
        if g is None:
            lines.append(f"| **{gname}** | `NOT_EVALUATED` | Blocked by upstream gate |")
        else:
            st = "PASS" if g["passed"] else "FAIL"
            crit = ", ".join(f"{k}={v}" for k, v in g.get("criteria", {}).items())
            lines.append(f"| **{gname}** | `{st}` | {crit} |")
    lines.append("")
    md_path.write_text("\n".join(lines), encoding="utf-8")
    return json_path, md_path


# ---------------------------------------------------------------------------
# End-to-End Orchestrator
# ---------------------------------------------------------------------------

def run_pilot(args: argparse.Namespace) -> int:
    pilot_dir = pathlib.Path(args.pilot_dir).resolve()
    af3_dir = pathlib.Path(args.af3_dir).expanduser().resolve()
    results_dir = pathlib.Path(args.results_dir).resolve() if args.results_dir else (pilot_dir / "results")
    foldx_bin = pathlib.Path(args.foldx).expanduser().resolve()
    rotabase = pathlib.Path(args.rotabase).expanduser().resolve() if args.rotabase else None

    if not foldx_bin.is_file():
        raise FileNotFoundError(f"FoldX 5.1 binary not found: {foldx_bin}")
    if not af3_dir.is_dir():
        raise FileNotFoundError(f"AF3 output directory not found: {af3_dir}")

    with tempfile.TemporaryDirectory(prefix="comavi_zn_pilot_run_") as tmp_s:
        tmp = pathlib.Path(tmp_s)
        cifs = discover_af3_cifs(af3_dir, tmp / "af3_extracted")

        for req_job in ("zic3_monomer_holo_5zn", "zic3_monomer_apo"):
            if req_job not in cifs:
                raise FileNotFoundError(
                    f"Required AF3 output '{req_job}' not found in {af3_dir}. Discovered: {sorted(cifs)}"
                )

        # 1. Prepare ZIC3 monomer holo, stripped-apo, and af3-apo PDBs
        zic3_mono = prepare_paired_pdbs(
            holo_cif=cifs["zic3_monomer_holo_5zn"],
            apo_cif=cifs["zic3_monomer_apo"],
            out_dir=tmp / "pdbs" / "zic3_monomer",
            prefix="zic3_monomer",
            expected_zn=5,
            expected_zic3_zn=5,
        )
        zf_rmsd = compute_ca_rmsd(zic3_mono["holo_pdb"], zic3_mono["af3_apo_pdb"], chain_id="A", start_res=251, end_res=415)

        # 2. Enforce preflight_zn_check.py FIRST; abort with structured Z1/Z3 diagnostic if failed
        preflight = run_preflight_zn_check(
            zic3_mono["holo_pdb"],
            foldx_bin,
            chain_id="A",
            expected_zn=5,
            rotabase_path=rotabase,
            timeout_seconds=args.timeout,
        )
        z1_pre = evaluate_gate_z1(
            cif_report=zic3_mono["holo_cif_report"],
            preflight_report=preflight,
            max_replicate_sd=None,
            zf_ca_rmsd=zf_rmsd,
        )
        if not z1_pre["passed"]:
            diag = (
                "Z3_DIAGNOSTIC / Z1_TECHNICAL_HALT: Pre-flight ZN check failed before full sweep "
                f"(zn_retained_in_repair={preflight['zn_retained_in_repair']}, "
                f"C253S_pcov={preflight['mutations']['ZIC3_C253S']['partial_covalent_bonds_ddg']}, "
                f"T323M_pcov={preflight['mutations']['ZIC3_T323M']['partial_covalent_bonds_ddg']}, "
                f"zf_ca_rmsd={zf_rmsd}Å)."
            )
            z3_abort = {
                "gate": "Z3",
                "passed": False,
                "criteria": {"preflight_z1_required": False},
                "metrics": {"diagnostic": diag, "preflight": preflight},
                "outcome_if_fail": diag,
            }
            summary = adjudicate_adr0022(z1_pre, None, z3_abort, diagnostic_note=diag)
            write_adjudication_outputs(summary, results_dir)
            print(diag, file=sys.stderr)
            return 2

        # 3. Run Arm 1 (ZIC3 monomer holo vs stripped-apo vs af3-apo, + optional zic3_gli3 AnalyseComplex)
        arm1_in = pd.read_csv(pilot_dir / "arm1_zic3_variants.csv")
        rep_mono_holo = run_foldx_repair(zic3_mono["holo_pdb"], tmp / "repair" / "zic3_holo", foldx_bin, rotabase=rotabase, timeout=args.timeout)
        rep_mono_strip = run_foldx_repair(zic3_mono["stripped_apo_pdb"], tmp / "repair" / "zic3_strip", foldx_bin, rotabase=rotabase, timeout=args.timeout)
        rep_mono_af3apo = run_foldx_repair(zic3_mono["af3_apo_pdb"], tmp / "repair" / "zic3_af3apo", foldx_bin, rotabase=rotabase, timeout=args.timeout)

        rep_gli3_holo = rep_gli3_af3apo = None
        if "zic3_gli3_holo_10zn" in cifs and "zic3_gli3_apo" in cifs:
            gli3_pdbs = prepare_paired_pdbs(
                holo_cif=cifs["zic3_gli3_holo_10zn"],
                apo_cif=cifs["zic3_gli3_apo"],
                out_dir=tmp / "pdbs" / "zic3_gli3",
                prefix="zic3_gli3",
                expected_zn=10,
                expected_zic3_zn=5,
            )
            rep_gli3_holo = run_foldx_repair(gli3_pdbs["holo_pdb"], tmp / "repair" / "gli3_holo", foldx_bin, rotabase=rotabase, timeout=args.timeout)
            rep_gli3_af3apo = run_foldx_repair(gli3_pdbs["af3_apo_pdb"], tmp / "repair" / "gli3_af3apo", foldx_bin, rotabase=rotabase, timeout=args.timeout)

        arm1_rows: list[dict[str, Any]] = []
        all_sds: list[float] = []
        for rec in arm1_in.to_dict(orient="records"):
            mut = rec["mutation"]
            ch = rec["chain_id"]
            r_holo = run_foldx_buildmodel_and_optional_ac(
                rep_mono_holo, mut, ch, tmp / "arm1" / mut / "holo", foldx_bin,
                replicates=args.replicates, rotabase=rotabase, timeout=args.timeout,
            )
            r_strip = run_foldx_buildmodel_and_optional_ac(
                rep_mono_strip, mut, ch, tmp / "arm1" / mut / "stripped_apo", foldx_bin,
                replicates=args.replicates, rotabase=rotabase, timeout=args.timeout,
            )
            r_af3apo = run_foldx_buildmodel_and_optional_ac(
                rep_mono_af3apo, mut, ch, tmp / "arm1" / mut / "af3_apo", foldx_bin,
                replicates=args.replicates, rotabase=rotabase, timeout=args.timeout,
            )
            all_sds.extend([r_holo["ddg_sd"], r_strip["ddg_sd"], r_af3apo["ddg_sd"]])

            bind_holo = bind_apo = clash_status_holo = None
            if rep_gli3_holo is not None and rep_gli3_af3apo is not None:
                rg_h = run_foldx_buildmodel_and_optional_ac(
                    rep_gli3_holo, mut, ch, tmp / "arm1_gli3" / mut / "holo", foldx_bin,
                    replicates=args.replicates, analyse_complex_chains="A,B", rotabase=rotabase, timeout=args.timeout,
                )
                rg_a = run_foldx_buildmodel_and_optional_ac(
                    rep_gli3_af3apo, mut, ch, tmp / "arm1_gli3" / mut / "af3_apo", foldx_bin,
                    replicates=args.replicates, analyse_complex_chains="A,B", rotabase=rotabase, timeout=args.timeout,
                )
                bind_holo = rg_h["ddg_bind_mean"]
                bind_apo = rg_a["ddg_bind_mean"]
                clash_status_holo = rg_h["wt_clash_qc_status"]

            arm1_rows.append({
                **rec,
                "ddg_holo": r_holo["ddg_mean"],
                "ddg_holo_sd": r_holo["ddg_sd"],
                "partial_cov_holo": r_holo["partial_cov_mean"],
                "replicate_ci_holo": r_holo["replicate_ci_status"],
                "ddg_stripped_apo": r_strip["ddg_mean"],
                "ddg_stripped_apo_sd": r_strip["ddg_sd"],
                "ddg_af3_apo": r_af3apo["ddg_mean"],
                "ddg_af3_apo_sd": r_af3apo["ddg_sd"],
                "delta_holo_minus_stripped_apo": round(r_holo["ddg_mean"] - r_strip["ddg_mean"], 4),
                "delta_holo_minus_af3_apo": round(r_holo["ddg_mean"] - r_af3apo["ddg_mean"], 4),
                "ddg_bind_holo": bind_holo,
                "ddg_bind_af3_apo": bind_apo,
                "gli3_wt_clash_qc": clash_status_holo,
            })

        arm1_out_df = pd.DataFrame(arm1_rows)
        results_dir.mkdir(parents=True, exist_ok=True)
        arm1_out_df.to_csv(results_dir / "arm1_zic3_apo_vs_holo.csv", index=False)

        # 4. Run Arm 2A (Domainome C2H2) and Arm 2B (2OCJ crystal control)
        arm2_rows: list[dict[str, Any]] = []

        arm2a_in = pd.read_csv(pilot_dir / "arm2_experimental_benchmark.csv")
        repaired_2a: dict[str, tuple[pathlib.Path, pathlib.Path, pathlib.Path | None]] = {}
        for gene, gdf in arm2a_in.groupby("gene"):
            h_job = str(gdf["af3_holo_job_name"].iloc[0]).lower()
            a_job = str(gdf["af3_apo_job_name"].iloc[0]).lower()
            if h_job not in cifs:
                continue
            pdbs_2a = prepare_paired_pdbs(
                holo_cif=cifs[h_job],
                apo_cif=cifs.get(a_job),
                out_dir=tmp / "pdbs" / f"arm2a_{gene}",
                prefix=str(gene).lower(),
                expected_zn=1,
                expected_zic3_zn=0,
            )
            rh = run_foldx_repair(pdbs_2a["holo_pdb"], tmp / "repair" / f"2a_{gene}_h", foldx_bin, rotabase=rotabase, timeout=args.timeout)
            rs = run_foldx_repair(pdbs_2a["stripped_apo_pdb"], tmp / "repair" / f"2a_{gene}_s", foldx_bin, rotabase=rotabase, timeout=args.timeout)
            ra = (
                run_foldx_repair(pdbs_2a["af3_apo_pdb"], tmp / "repair" / f"2a_{gene}_a", foldx_bin, rotabase=rotabase, timeout=args.timeout)
                if pdbs_2a["af3_apo_pdb"] is not None
                else None
            )
            repaired_2a[str(gene)] = (rh, rs, ra)

        for rec in arm2a_in.to_dict(orient="records"):
            gene = str(rec["gene"])
            if gene not in repaired_2a:
                continue
            rh, rs, ra = repaired_2a[gene]
            mut, ch = rec["mutation"], rec["chain_id"]
            mh = run_foldx_buildmodel_and_optional_ac(rh, mut, ch, tmp / "arm2a" / rec["record_id"] / "holo", foldx_bin, replicates=args.replicates, rotabase=rotabase, timeout=args.timeout)
            ms = run_foldx_buildmodel_and_optional_ac(rs, mut, ch, tmp / "arm2a" / rec["record_id"] / "strip", foldx_bin, replicates=args.replicates, rotabase=rotabase, timeout=args.timeout)
            ma = (
                run_foldx_buildmodel_and_optional_ac(ra, mut, ch, tmp / "arm2a" / rec["record_id"] / "af3apo", foldx_bin, replicates=args.replicates, rotabase=rotabase, timeout=args.timeout)
                if ra is not None
                else None
            )
            exp_val = float(rec["exp_destabilization_proxy"])
            arm2_rows.append({
                "arm_subcohort": "arm2a_domainome_c2h2",
                "record_id": rec["record_id"],
                "system_id": rec["system_id"],
                "gene": gene,
                "mutation": mut,
                "is_zn_ligand": bool(rec["is_zn_ligand"]),
                "exp_destabilization": exp_val,
                "is_destabilizing_exp": exp_val >= 0.50,
                "ddg_holo": mh["ddg_mean"],
                "ddg_holo_sd": mh["ddg_sd"],
                "partial_cov_holo": mh["partial_cov_mean"],
                "replicate_ci_holo": mh["replicate_ci_status"],
                "ddg_stripped_apo": ms["ddg_mean"],
                "ddg_stripped_apo_sd": ms["ddg_sd"],
                "ddg_af3_apo": ma["ddg_mean"] if ma else None,
                "ddg_af3_apo_sd": ma["ddg_sd"] if ma else None,
                "delta_holo_minus_stripped_apo": round(mh["ddg_mean"] - ms["ddg_mean"], 4),
            })

        arm2b_csv = pilot_dir / "arm2b_crystal_zn_benchmark.csv"
        if not args.skip_arm2b and arm2b_csv.is_file():
            arm2b_in = pd.read_csv(arm2b_csv)
            crys_holo, crys_strip, _ = prepare_crystal_holo_and_stripped(
                pilot_dir / "structures" / "2OCJ.pdb", tmp / "pdbs" / "arm2b_2OCJ", chain_id="A"
            )
            rh_b = run_foldx_repair(crys_holo, tmp / "repair" / "2b_2ocj_h", foldx_bin, rotabase=rotabase, timeout=args.timeout)
            rs_b = run_foldx_repair(crys_strip, tmp / "repair" / "2b_2ocj_s", foldx_bin, rotabase=rotabase, timeout=args.timeout)
            for rec in arm2b_in.to_dict(orient="records"):
                mut, ch = rec["mutation"], rec["chain_id"]
                mh = run_foldx_buildmodel_and_optional_ac(rh_b, mut, ch, tmp / "arm2b" / rec["record_id"] / "holo", foldx_bin, replicates=args.replicates, rotabase=rotabase, timeout=args.timeout)
                ms = run_foldx_buildmodel_and_optional_ac(rs_b, mut, ch, tmp / "arm2b" / rec["record_id"] / "strip", foldx_bin, replicates=args.replicates, rotabase=rotabase, timeout=args.timeout)
                exp_val = float(rec["ddg_exp_kcal_mol"])
                arm2_rows.append({
                    "arm_subcohort": "arm2b_crystal_2ocj",
                    "record_id": rec["record_id"],
                    "system_id": rec["system_id"],
                    "gene": rec["gene"],
                    "mutation": mut,
                    "is_zn_ligand": bool(rec["is_zn_ligand"]),
                    "exp_destabilization": exp_val,
                    "is_destabilizing_exp": exp_val >= 1.0,
                    "ddg_holo": mh["ddg_mean"],
                    "ddg_holo_sd": mh["ddg_sd"],
                    "partial_cov_holo": mh["partial_cov_mean"],
                    "replicate_ci_holo": mh["replicate_ci_status"],
                    "ddg_stripped_apo": ms["ddg_mean"],
                    "ddg_stripped_apo_sd": ms["ddg_sd"],
                    "ddg_af3_apo": None,
                    "ddg_af3_apo_sd": None,
                    "delta_holo_minus_stripped_apo": round(mh["ddg_mean"] - ms["ddg_mean"], 4),
                })

        arm2_out_df = pd.DataFrame(arm2_rows)
        arm2_out_df.to_csv(results_dir / "arm2_calibration_apo_vs_holo.csv", index=False)

        # 5. Final Z1 / Z2 / Z3 adjudication
        z1_final = evaluate_gate_z1(
            cif_report=zic3_mono["holo_cif_report"],
            preflight_report=preflight,
            max_replicate_sd=round(max(all_sds), 4) if all_sds else None,
            zf_ca_rmsd=zf_rmsd,
        )
        z2_final = evaluate_gate_z2(arm1_out_df)
        z3_final = evaluate_gate_z3(arm2_out_df) if len(arm2_out_df) >= 6 else None
        summary = adjudicate_adr0022(z1_final, z2_final, z3_final)
        json_p, md_p = write_adjudication_outputs(summary, results_dir)
        print(f"Adjudication complete: {summary['decision']} -> {json_p} / {md_p}")
    return 0


def build_arg_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description="Run paired apo-vs-holo FoldX 5.1 Zn pilot and evaluate ADR-0022 Z1/Z2/Z3 gates."
    )
    ap.add_argument(
        "--af3-dir",
        type=pathlib.Path,
        default=pathlib.Path.home() / "Desktop" / "COMAVI_Zn_Pilot",
        help="Directory containing AlphaFold 3 Server .zip or .cif outputs",
    )
    ap.add_argument(
        "--foldx",
        type=pathlib.Path,
        default=os.environ.get("FOLDX_BINARY"),
        required=os.environ.get("FOLDX_BINARY") is None,
        help="Path to FoldX 5.1 binary (or set FOLDX_BINARY)",
    )
    ap.add_argument("--pilot-dir", type=pathlib.Path, default=PILOT_DIR, help="Path to validation/zn_pilot/")
    ap.add_argument("--results-dir", type=pathlib.Path, default=None, help="Output results directory")
    ap.add_argument("--rotabase", type=pathlib.Path, default=None, help="Optional rotabase.txt path")
    ap.add_argument("--replicates", type=int, default=5, help="FoldX BuildModel replicates (default: 5)")
    ap.add_argument("--timeout", type=float, default=1800.0, help="Per-FoldX-call timeout in seconds")
    ap.add_argument("--skip-arm2b", action="store_true", help="Skip Arm 2B 2OCJ crystal control")
    return ap


def main(argv: list[str] | None = None) -> int:
    args = build_arg_parser().parse_args(argv)
    return run_pilot(args)


if __name__ == "__main__":
    raise SystemExit(main())
