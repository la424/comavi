#!/usr/bin/env python3
"""Re-aggregate canonical clean CHD tables (v1.2.0 FoldX RepairPDB + matched-WT + rescued AF3 domain complexes).

Produces:
  - reference_outputs/chd_concordance_v12_clean.csv     (variant x system, 384 rows)
  - reference_outputs/chd_concordance_v12_collapsed.csv (144 unique variants: 133 patient + 11 ZIC3 controls)

Enforces every Paper 1 + CHD audit rule:
  1. Repaired full-length monomers for SHROOM3 & ROCK2 (Stage A) + 9 clean monomers.
  2. 3 rescued high-confidence AF3 domain complexes (Stage B):
       - shroom3_pdz_ctnnb1     (SHROOM3 1-135, CTNNB1 1-781)
       - shroom3_pdz_dvl2       (SHROOM3 1-135, DVL2 1-520)
       - shroom3_asd2_rock2_sbd (SHROOM3 1650-1996, ROCK2 680-960 dimer B/C)
     with freshly computed pLDDT, inter_contacts, is_interface, SASA burial, clean fold DDG,
     and matched-WT binding DDG (IE(mut_i) - IE(WT_i)). Variants outside domain constructs
     are tagged 'out_of_construct' (monomer-only evaluated; never inherit full-length bonuses).
  3. 4 clean ZIC3 complexes (zic3_kpna1, zic3_kpna6, zic3_mdfi, zic3_tcf7l1) with matched-WT
     binding on zic3_kpna6 / zic3_mdfi / zic3_tcf7l1, and zic3_kpna1 binding explicitly gated
     under check_wt_clash (WT IE = +19.41, VdW clash = 72.34).
  4. Paper 1 ADR 0022 repaired zic3_gli3: af3_apo enters ISDS-v1 and primary apo concordance;
     holo_10zn is preserved strictly in separate non-ISDS columns (ddg_*_holo_zn).
  5. Low-confidence AF3 docks shroom3_cdh2_cyto (ipTM 0.19) and shroom3_actin (ipTM 0.26)
     have all complex/binding axes QC-gated; CDH2 res 21-717 tagged 'out_of_construct'.
  6. Universal positive = destabilizing sign convention, |DDG| >= 1.96 * SD per axis for
     energy calls, strict pLDDT >= 50 gating, and strict 4-way concordance at BOTH 2.0 and
     2.5 kcal/mol.
"""
from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser

REPO = Path(__file__).resolve().parents[1]
OUT_ROOT = Path("/Users/lukearnce/Documents/comavi-isds-release/foldx_chd_v12_recompute")

sys.path.insert(0, str(REPO / "scripts"))
from comavi_v7.concordance import std_franklin  # noqa: E402
from comavi_v7.isds import calculate_isds_v1  # noqa: E402
from comavi_v7.mechanism import assign_tier, compute_disruption_score  # noqa: E402
from comavi_v7.metrics import classify_burial, compute_sasa, count_interface  # noqa: E402


PARTNER_LABELS = [
    "actin", "cdh2", "ctnnb1", "dvl2", "gli3",
    "kpna1", "kpna6", "mdfi", "rock2", "shroom3", "tcf7l1", "zic3",
]

# Rescued Stage B domain construct spans (UniProt residue coordinates)
STAGE_B_SPECS = {
    "shroom3_ctnnb1": {
        "domain_name": "shroom3_pdz_ctnnb1",
        "chains": {"shroom3": ("A", 1, 135), "ctnnb1": ("B", 1, 781)},
        "partners": {"shroom3": ["B"], "ctnnb1": ["A"]},
        "partner_label": {"shroom3": "ctnnb1", "ctnnb1": "shroom3"},
    },
    "shroom3_dvl2": {
        "domain_name": "shroom3_pdz_dvl2",
        "chains": {"shroom3": ("A", 1, 135), "dvl2": ("B", 1, 520)},
        "partners": {"shroom3": ["B"], "dvl2": ["A"]},
        "partner_label": {"shroom3": "dvl2", "dvl2": "shroom3"},
    },
    "shroom3_rock2": {
        "domain_name": "shroom3_asd2_rock2_sbd",
        "chains": {"shroom3": ("A", 1650, 1996), "rock2": ("B", 680, 960)},
        "partners": {"shroom3": ["B", "C"], "rock2": ["A"]},
        "partner_label": {"shroom3": "rock2", "rock2": "shroom3"},
    },
}


def _finite(val) -> bool:
    if val is None or isinstance(val, bool):
        return False
    try:
        f = float(val)
    except (TypeError, ValueError):
        return False
    return not (math.isnan(f) or math.isinf(f))


def _sig_call(val, sd, cutoff: float) -> Optional[str]:
    """Positive = destabilizing; requires |ddg| >= cutoff AND |ddg| >= 1.96 * sd."""
    if not _finite(val):
        return None
    v = float(val)
    s = float(sd) if _finite(sd) else 0.0
    if abs(v) < cutoff:
        return None
    if abs(v) < 1.96 * s:
        return None
    return "destab" if v > 0 else "stab"


def _extract_domain_geometry(domain_name: str, spec: dict) -> dict:
    """Compute exact CA pLDDT (from raw AF3 PDB), SASA burial, and inter-chain contacts (from repaired PDB)."""
    raw_pdb = OUT_ROOT / "stage_b_domain_complexes" / domain_name / "input_pdb" / f"{domain_name}.pdb"
    rep_pdb = OUT_ROOT / "stage_b_domain_complexes" / domain_name / "repaired" / f"{domain_name}_Repair.pdb"
    raw_s = PDBParser(QUIET=True).get_structure("raw", str(raw_pdb))
    rep_s = PDBParser(QUIET=True).get_structure("rep", str(rep_pdb))

    plddt_map: Dict[str, Dict[int, float]] = {}
    for ch in raw_s[0]:
        plddt_map[ch.id] = {}
        for r in ch:
            if r.id[0] != " ":
                continue
            bf = float(r["CA"].get_bfactor()) if "CA" in r else float(list(r.get_atoms())[0].get_bfactor())
            plddt_map[ch.id][int(r.id[1])] = round(bf, 2)

    sasa_map: Dict[str, Dict[int, float]] = {}
    for ch in rep_s[0]:
        sasa_map[ch.id] = compute_sasa(rep_s, ch.id)

    contacts_map: Dict[str, Dict[int, int]] = {}
    iface_map: Dict[str, set] = {}
    for gene, (my_ch, _, _) in spec["chains"].items():
        agg_contacts: Dict[int, int] = {}
        agg_iface: set = set()
        for p_ch in spec["partners"][gene]:
            inter, iface = count_interface(rep_s, my_ch, p_ch)
            for pos, cnt in inter.items():
                agg_contacts[pos] = agg_contacts.get(pos, 0) + int(cnt)
            agg_iface |= set(iface)
        contacts_map[gene] = agg_contacts
        iface_map[gene] = agg_iface

    return {"plddt": plddt_map, "sasa": sasa_map, "contacts": contacts_map, "iface": iface_map}


def _classify_clean_mechanism(
    row: pd.Series,
    partner_labels: List[str],
    cutoff: float,
) -> Tuple[str, str, int]:
    """Classify mechanism & ddG vote strictly on QC-passing pLDDT>=50 axes with |DDG|>=cutoff and |DDG|>=1.96*SD."""
    if not bool(row.get("structure_evaluable", False)):
        return "Structure unevaluable", "", 0

    any_conf = bool(row.get("ddg_monomer_confident", False)) or any(
        bool(row.get(f"ddg_{pl}_confident", False)) for pl in partner_labels
    )
    if not any_conf:
        return "Structure low-confidence at variant site", "", 0

    fold_calls: List[Tuple[str, float, str]] = []  # (call, val, src)
    bind_calls: List[Tuple[str, float, str]] = []

    if bool(row.get("ddg_monomer_confident", False)):
        c = _sig_call(row.get("ddg_monomer"), row.get("ddg_monomer_sd"), cutoff)
        if c:
            fold_calls.append((c, float(row["ddg_monomer"]), "monomer"))

    for pl in partner_labels:
        if bool(row.get(f"ddg_{pl}_fold_confident", False)):
            c = _sig_call(row.get(f"ddg_fold_{pl}"), row.get(f"ddg_fold_{pl}_sd"), cutoff)
            if c:
                fold_calls.append((c, float(row[f"ddg_fold_{pl}"]), pl))
        if bool(row.get(f"ddg_{pl}_binding_confident", False)):
            c = _sig_call(row.get(f"ddg_binding_{pl}"), row.get(f"ddg_binding_{pl}_sd"), cutoff)
            if c:
                bind_calls.append((c, float(row[f"ddg_binding_{pl}"]), pl))

    has_fold_destab = any(c == "destab" for c, _, _ in fold_calls)
    has_fold_stab = any(c == "stab" for c, _, _ in fold_calls)
    has_bind_destab = any(c == "destab" for c, _, _ in bind_calls)
    has_bind_stab = any(c == "stab" for c, _, _ in bind_calls)

    any_ddg_call = 1 if (fold_calls or bind_calls) else 0
    best_partner = ""
    all_partner_calls = [(abs(v), src) for _, v, src in (bind_calls + fold_calls) if src != "monomer"]
    if all_partner_calls:
        best_partner = max(all_partner_calls, key=lambda x: x[0])[1]

    if has_fold_destab:
        if has_bind_destab:
            return "Fold + PPI destabilization", best_partner, any_ddg_call
        if has_bind_stab:
            return "Fold destab. + PPI stabilization (conflicting)", best_partner, any_ddg_call
        if int(row.get("n_interface_partners_gated", 0) or 0) > 0:
            return "Fold destabilization at interface", best_partner, any_ddg_call
        return "Fold destabilization", best_partner, any_ddg_call

    if has_fold_stab:
        if has_bind_stab:
            return "Fold + PPI stabilization", best_partner, any_ddg_call
        if has_bind_destab:
            return "Fold stab. + PPI destabilization (conflicting)", best_partner, any_ddg_call
        if int(row.get("n_interface_partners_gated", 0) or 0) > 0:
            return "Fold stabilization at interface", best_partner, any_ddg_call
        return "Fold stabilization", best_partner, any_ddg_call

    if has_bind_destab and has_bind_stab:
        return "PPI conflicting (mixed partner signals)", best_partner, any_ddg_call
    if has_bind_destab:
        return "PPI destabilization (mono neutral)", best_partner, any_ddg_call
    if has_bind_stab:
        return "PPI stabilization", best_partner, any_ddg_call

    if int(row.get("n_interface_partners_gated", 0) or 0) > 0:
        return "Interface variant (DDG neutral)", row.get("best_inter_partner", ""), 0
    if float(row.get("contact_disruption", 0) or 0) >= 6.0:
        return "Structural variant — contact-driven (DDG neutral)", "", 0
    if str(row.get("best_burial", "")) == "buried_core":
        return "Structural variant — burial-driven (DDG neutral)", "", 0
    return "No structural effect detected", "", 0


def main() -> int:
    # Load inputs
    clean_in = pd.read_csv(REPO / "inputs/chd/chd_input_final.csv")
    fixed = pd.read_csv(REPO / "reference_outputs/chd_concordance_results_FIXED.csv")
    old_coll = pd.read_csv(REPO / "reference_outputs/chd_concordance_collapsed.csv")

    stage_a = json.loads((OUT_ROOT / "stage_a_monomers/stage_a_results.json").read_text())
    stage_b = json.loads((OUT_ROOT / "stage_b_domain_complexes/stage_b_results.json").read_text())
    zic3_mwt = json.loads((OUT_ROOT / "stage_c_zic3_matched_wt_check/zic3_clean_matched_wt.json").read_text())
    arm1 = pd.read_csv(REPO / "validation/zn_pilot/results/arm1_zic3_apo_vs_holo.csv")

    # Index lookups
    stage_a_map = {(r["gene"].lower(), r["variant"]): r for r in stage_a["variants"]}
    stage_b_map = {(r["complex"], r["gene"].lower(), r["variant"]): r for r in stage_b["variants"]}
    zic3_mwt_map = {(r["system"], r["gene"].lower(), r["variant"]): r for r in zic3_mwt}
    arm1_map = {r["mutation"]: r for _, r in arm1.iterrows()}

    # Precompute clean geometry on the 3 rescued domain complexes
    dom_geom = {
        sys_name: _extract_domain_geometry(spec["domain_name"], spec)
        for sys_name, spec in STAGE_B_SPECS.items()
    }

    # Sync normalized AlphaMissense & franklin from clean_in onto fixed (same 384 rows, same order)
    df = fixed.copy()
    assert len(df) == len(clean_in), f"Row mismatch: {len(df)} vs {len(clean_in)}"
    norm_lookup = clean_in.set_index(["system", "gene", "ref_aa", "position", "alt_aa"])
    for idx, r in df.iterrows():
        key = (r["system"], r["gene"], r["ref_aa"], int(r["position"]), r["alt_aa"])
        nr = norm_lookup.loc[key]
        df.at[idx, "AlphaMissense"] = nr["AlphaMissense"]
        df.at[idx, "AlphaMissense_pathogenicity"] = float(nr["AlphaMissense_pathogenicity"])
        df.at[idx, "franklin"] = nr["franklin"]
        df.at[idx, "franklin_std"] = std_franklin(nr["franklin"])

    # Add audit provenance + separate non-ISDS holo zinc columns
    df["complex_structure_used"] = df["system"]
    df["complex_qc_status"] = "pass"
    df["binding_qc_status"] = "pass"
    df["multimer_construct_status"] = "in_construct"
    df["ddg_monomer_holo_zn"] = np.nan
    df["ddg_monomer_holo_zn_sd"] = np.nan
    df["ddg_fold_gli3_holo_zn"] = np.nan
    df["ddg_binding_gli3_holo_zn"] = np.nan
    df["ddg_binding_gli3_holo_zn_sd"] = np.nan

    # Add per-axis fold vs binding confidence flags (so zic3_kpna1 binding can be gated cleanly)
    for pl in PARTNER_LABELS:
        df[f"ddg_{pl}_fold_confident"] = False
        df[f"ddg_{pl}_binding_confident"] = False
        if f"multi_{pl}_burial" in df.columns:
            df[f"multi_{pl}_burial"] = df[f"multi_{pl}_burial"].astype(object)

    def clear_partner_cols(idx: int, pl: str, clear_fold: bool = True, clear_bind: bool = True, clear_geom: bool = True):
        if clear_geom:
            df.at[idx, f"multi_{pl}_plddt"] = np.nan
            df.at[idx, f"multi_{pl}_inter_contacts"] = np.nan
            df.at[idx, f"multi_{pl}_is_interface"] = False
            df.at[idx, f"multi_{pl}_burial"] = ""
        if clear_fold:
            df.at[idx, f"ddg_fold_{pl}"] = np.nan
            df.at[idx, f"ddg_fold_{pl}_sd"] = np.nan
            df.at[idx, f"ddg_{pl}_fold_confident"] = False
        if clear_bind:
            df.at[idx, f"ddg_binding_{pl}"] = np.nan
            df.at[idx, f"ddg_binding_{pl}_sd"] = np.nan
            df.at[idx, f"ddg_{pl}_binding_confident"] = False

    # Update every row strictly according to Stage A, Stage B, 4 clean ZIC3 complexes, ADR 0022 zic3_gli3, and QC gates
    for idx, r in df.iterrows():
        sysn = str(r["system"])
        gene = str(r["gene"]).lower()
        var = str(r["variant"])
        pos = int(r["position"])
        ref_aa = str(r["ref_aa"]).upper()

        # 1. Stage A repaired monomers (SHROOM3 & ROCK2)
        if (gene, var) in stage_a_map:
            sa = stage_a_map[(gene, var)]
            df.at[idx, "ddg_monomer"] = float(sa["ddg_monomer_new"])
            df.at[idx, "ddg_monomer_sd"] = float(sa["ddg_monomer_sd_new"])

        # Paper 1 ADR 0022 repaired ZIC3 monomer apo (plus separate non-ISDS holo)
        if gene == "zic3" and var in arm1_map:
            a = arm1_map[var]
            df.at[idx, "ddg_monomer"] = round(float(a["ddg_af3_apo"]), 4)
            df.at[idx, "ddg_monomer_sd"] = round(float(a["ddg_af3_apo_sd"]), 4)
            df.at[idx, "ddg_monomer_holo_zn"] = round(float(a["ddg_holo"]), 4)
            df.at[idx, "ddg_monomer_holo_zn_sd"] = round(float(a["ddg_holo_sd"]), 4)

        mono_pl = float(r["monomer_plddt"]) if _finite(r["monomer_plddt"]) else 0.0
        df.at[idx, "ddg_monomer_confident"] = (mono_pl >= 50.0) and _finite(df.at[idx, "ddg_monomer"])

        # Identify this system's single partner label for this row
        sys_parts = sysn.split("_")
        # Determine partner label used in fixed table for this row
        row_pl = None
        if sysn == "shroom3_cdh2_cyto":
            row_pl = "cdh2" if gene == "shroom3" else "shroom3"
        else:
            g1, g2 = sys_parts[0], sys_parts[1]
            row_pl = g2 if gene == g1 else g1

        # Clear any stray non-row partner columns (defensive)
        for pl in PARTNER_LABELS:
            if pl != row_pl:
                clear_partner_cols(idx, pl, clear_fold=True, clear_bind=True, clear_geom=True)

        # 2. Apply system-specific complex rules
        if sysn in ("shroom3_cdh2_cyto", "shroom3_actin"):
            df.at[idx, "complex_qc_status"] = "excluded_low_iptm"
            df.at[idx, "binding_qc_status"] = "excluded_low_iptm"
            if sysn == "shroom3_cdh2_cyto" and gene == "cdh2" and int(r["position_multi"]) <= 0:
                df.at[idx, "multimer_construct_status"] = "out_of_construct"
            clear_partner_cols(idx, row_pl, clear_fold=True, clear_bind=True, clear_geom=True)

        elif sysn in STAGE_B_SPECS:
            spec = STAGE_B_SPECS[sysn]
            dom_name = spec["domain_name"]
            df.at[idx, "complex_structure_used"] = dom_name
            my_ch, lo, hi = spec["chains"][gene]
            if pos < lo or pos > hi:
                df.at[idx, "multimer_construct_status"] = "out_of_construct"
                df.at[idx, "complex_qc_status"] = "out_of_construct"
                df.at[idx, "binding_qc_status"] = "out_of_construct"
                clear_partner_cols(idx, row_pl, clear_fold=True, clear_bind=True, clear_geom=True)
            else:
                geom = dom_geom[sysn]
                site_pl = geom["plddt"][my_ch].get(pos, np.nan)
                ic = int(geom["contacts"][gene].get(pos, 0))
                is_if = pos in geom["iface"][gene]
                sasa_val = geom["sasa"][my_ch].get(pos)
                bur = classify_burial(sasa_val, ref_aa) if sasa_val is not None else "unknown"

                df.at[idx, f"multi_{row_pl}_plddt"] = site_pl
                df.at[idx, f"multi_{row_pl}_inter_contacts"] = ic
                df.at[idx, f"multi_{row_pl}_is_interface"] = bool(is_if)
                df.at[idx, f"multi_{row_pl}_burial"] = bur

                sb = stage_b_map.get((dom_name, gene, var))
                if sb is not None:
                    df.at[idx, f"ddg_fold_{row_pl}"] = float(sb["ddg_fold"])
                    df.at[idx, f"ddg_fold_{row_pl}_sd"] = float(sb["ddg_fold_sd"])
                    df.at[idx, f"ddg_binding_{row_pl}"] = float(sb["ddg_bind"])
                    df.at[idx, f"ddg_binding_{row_pl}_sd"] = float(sb["ddg_bind_sd"])
                else:
                    # Low-pLDDT site inside construct (e.g., disordered residues not in Stage B evaluable set)
                    df.at[idx, f"ddg_fold_{row_pl}"] = np.nan
                    df.at[idx, f"ddg_fold_{row_pl}_sd"] = np.nan
                    df.at[idx, f"ddg_binding_{row_pl}"] = np.nan
                    df.at[idx, f"ddg_binding_{row_pl}_sd"] = np.nan

                pass_pl = _finite(site_pl) and float(site_pl) >= 50.0
                df.at[idx, f"ddg_{row_pl}_fold_confident"] = pass_pl and _finite(df.at[idx, f"ddg_fold_{row_pl}"])
                df.at[idx, f"ddg_{row_pl}_binding_confident"] = pass_pl and _finite(df.at[idx, f"ddg_binding_{row_pl}"])

        elif sysn == "zic3_kpna1":
            # Explicitly gate zic3_kpna1 binding under check_wt_clash (+19.41 / 72.34)
            df.at[idx, "binding_qc_status"] = "excluded_wt_clash"
            clear_partner_cols(idx, row_pl, clear_fold=False, clear_bind=True, clear_geom=False)
            # Also zero out interface bonus on clashing interface
            df.at[idx, f"multi_{row_pl}_is_interface"] = False
            df.at[idx, f"multi_{row_pl}_inter_contacts"] = 0
            site_pl = df.at[idx, f"multi_{row_pl}_plddt"]
            pass_pl = _finite(site_pl) and float(site_pl) >= 50.0
            df.at[idx, f"ddg_{row_pl}_fold_confident"] = pass_pl and _finite(df.at[idx, f"ddg_fold_{row_pl}"])
            df.at[idx, f"ddg_{row_pl}_binding_confident"] = False

        elif sysn in ("zic3_kpna6", "zic3_mdfi", "zic3_tcf7l1"):
            # Replace binding with matched-WT AnalyseComplex (IE(mut_i) - IE(WT_i)) for all evaluable rows
            mwt = zic3_mwt_map.get((sysn, gene, var))
            site_pl = df.at[idx, f"multi_{row_pl}_plddt"]
            pass_pl = _finite(site_pl) and float(site_pl) >= 50.0
            if mwt is not None:
                df.at[idx, f"ddg_binding_{row_pl}"] = float(mwt["ddg_bind_matched"])
                df.at[idx, f"ddg_binding_{row_pl}_sd"] = float(mwt["ddg_bind_sd_matched"])
            elif not pass_pl:
                clear_partner_cols(idx, row_pl, clear_fold=True, clear_bind=True, clear_geom=False)
            df.at[idx, f"ddg_{row_pl}_fold_confident"] = pass_pl and _finite(df.at[idx, f"ddg_fold_{row_pl}"])
            df.at[idx, f"ddg_{row_pl}_binding_confident"] = pass_pl and _finite(df.at[idx, f"ddg_binding_{row_pl}"])

        elif sysn == "zic3_gli3":
            df.at[idx, "complex_structure_used"] = "adr0022_fold_zic3_gli3_apo"
            if gene == "zic3" and var in arm1_map:
                a = arm1_map[var]
                df.at[idx, f"ddg_fold_{row_pl}"] = round(float(a["gli3_fold_af3_apo"]), 4)
                # ADR 0022 arm1 reports mean fold; use monomer apo SD proxy if complex SD not stored separately (safe conservative)
                df.at[idx, f"ddg_fold_{row_pl}_sd"] = round(float(a["ddg_af3_apo_sd"]), 4)
                df.at[idx, f"ddg_binding_{row_pl}"] = round(float(a["ddg_bind_af3_apo"]), 4)
                df.at[idx, f"ddg_binding_{row_pl}_sd"] = round(float(a["ddg_bind_af3_apo_sd"]), 4)
                # Separate non-ISDS holo columns
                df.at[idx, "ddg_fold_gli3_holo_zn"] = round(float(a["gli3_fold_holo"]), 4)
                df.at[idx, "ddg_binding_gli3_holo_zn"] = round(float(a["ddg_bind_holo"]), 4)
                df.at[idx, "ddg_binding_gli3_holo_zn_sd"] = round(float(a["ddg_bind_holo_sd"]), 4)
                site_pl = float(a["plddt_apo_cif"])
                df.at[idx, f"multi_{row_pl}_plddt"] = site_pl
                pass_pl = site_pl >= 50.0
                df.at[idx, f"ddg_{row_pl}_fold_confident"] = pass_pl
                df.at[idx, f"ddg_{row_pl}_binding_confident"] = pass_pl
            else:
                # Non-ordered ZIC3 or GLI3 variants (all pLDDT < 50)
                df.at[idx, "complex_qc_status"] = "excluded_low_plddt"
                clear_partner_cols(idx, row_pl, clear_fold=True, clear_bind=True, clear_geom=True)

        # Aggregate partner confidence flag for ISDS-v1 compatibility
        # NOTE: For zic3_kpna1, ddg_binding_kpna1 was already cleared to NaN, so setting
        # ddg_{pl}_confident = fold_confident or binding_confident safely admits ONLY non-NaN QC-passing axes!
        for pl in PARTNER_LABELS:
            df.at[idx, f"ddg_{pl}_confident"] = bool(
                df.at[idx, f"ddg_{pl}_fold_confident"] or df.at[idx, f"ddg_{pl}_binding_confident"]
            )

        # Recompute multimer_plddt_max, multimer_plddt_min, best_plddt strictly from valid clean structures
        valid_multi_pl = [
            float(df.at[idx, f"multi_{pl}_plddt"])
            for pl in PARTNER_LABELS
            if _finite(df.at[idx, f"multi_{pl}_plddt"])
        ]
        df.at[idx, "multimer_plddt_max"] = max(valid_multi_pl) if valid_multi_pl else np.nan
        df.at[idx, "multimer_plddt_min"] = min(valid_multi_pl) if valid_multi_pl else np.nan
        all_pl = ([mono_pl] if _finite(r["monomer_plddt"]) else []) + valid_multi_pl
        df.at[idx, "best_plddt"] = max(all_pl) if all_pl else np.nan

    # 3. Recompute clean Pipeline 1 structural disruption score & comavi_tier
    score_df = df.apply(lambda row: compute_disruption_score(row, PARTNER_LABELS), axis=1)
    for c in score_df.columns:
        df[c] = score_df[c]
    df["comavi_tier"] = df["comavi_score"].apply(assign_tier)
    df["structure_evaluable"] = df["best_plddt"].apply(lambda x: _finite(x) and float(x) >= 50.0)
    df["multimer_evaluable"] = df["multimer_plddt_max"].apply(lambda x: _finite(x) and float(x) >= 50.0)
    df["ddg_evaluable"] = df.apply(
        lambda row: bool(row["ddg_monomer_confident"]) or any(bool(row[f"ddg_{pl}_confident"]) for pl in PARTNER_LABELS),
        axis=1,
    )
    df["am_evaluable"] = df["AlphaMissense"].notna()
    df["franklin_evaluable"] = df["franklin"].notna()

    # 4. Recompute ISDS-v1 strictly on clean QC-passing pLDDT>=50 apo axes
    isds_df = df.apply(lambda row: calculate_isds_v1(row, PARTNER_LABELS), axis=1)
    for c in isds_df.columns:
        df[c] = isds_df[c]

    # 5. Recompute clean mechanisms & strict 4-way concordance at BOTH 2.0 and 2.5 kcal/mol
    for tag, cutoff in [("t20", 2.0), ("t25", 2.5)]:
        mechs, partners, ddg_votes = [], [], []
        fws, fwd, fw_str = [], [], []
        sv_list, amv_list, frv_list = [], [], []
        for _, row in df.iterrows():
            m, bp, dv = _classify_clean_mechanism(row, PARTNER_LABELS, cutoff)
            mechs.append(m)
            partners.append(bp)
            ddg_votes.append(dv)

            sv = 1 if str(row["comavi_tier"]) in ("Tier 1", "Tier 2") else 0
            amv = 1 if str(row["AlphaMissense"]).strip().lower() == "likely_pathogenic" else 0
            frv = 1 if str(row["franklin_std"]).strip().lower() in ("pathogenic", "likely pathogenic", "vus (high)") else 0
            sv_list.append(sv)
            amv_list.append(amv)
            frv_list.append(frv)

            s, d = 0, 0
            if bool(row["structure_evaluable"]):
                s += sv; d += 1
            if bool(row["ddg_evaluable"]):
                s += dv; d += 1
            if bool(row["am_evaluable"]):
                s += amv; d += 1
            if bool(row["franklin_evaluable"]):
                s += frv; d += 1
            fws.append(s)
            fwd.append(max(d, 1))
            fw_str.append(f"{s}/{max(d, 1)}")

        df[f"comavi_mechanism_{tag}"] = mechs
        df[f"comavi_mechanism_partner_{tag}"] = partners
        df[f"ddg_vote_strict_{tag}"] = ddg_votes
        df[f"structure_vote_strict"] = sv_list
        df[f"am_vote_strict"] = amv_list
        df[f"franklin_vote_strict"] = frv_list
        df[f"four_way_strict_{tag}"] = fws
        df[f"four_way_strict_denom_{tag}"] = fwd
        df[f"concordance_strict_{tag}"] = fw_str

    # Also compute clean max_abs_ddg_gated & max_sig_ddg_gated across valid apo axes
    def _max_ddg(row, require_sig: bool = False) -> float:
        vals = []
        if bool(row["ddg_monomer_confident"]) and _finite(row["ddg_monomer"]):
            v, s = float(row["ddg_monomer"]), float(row["ddg_monomer_sd"]) if _finite(row["ddg_monomer_sd"]) else 0.0
            if (not require_sig) or abs(v) >= 1.96 * s:
                vals.append(abs(v))
        for pl in PARTNER_LABELS:
            if bool(row[f"ddg_{pl}_fold_confident"]) and _finite(row[f"ddg_fold_{pl}"]):
                v, s = float(row[f"ddg_fold_{pl}"]), float(row[f"ddg_fold_{pl}_sd"]) if _finite(row[f"ddg_fold_{pl}_sd"]) else 0.0
                if (not require_sig) or abs(v) >= 1.96 * s:
                    vals.append(abs(v))
            if bool(row[f"ddg_{pl}_binding_confident"]) and _finite(row[f"ddg_binding_{pl}"]):
                v, s = float(row[f"ddg_binding_{pl}"]), float(row[f"ddg_binding_{pl}_sd"]) if _finite(row[f"ddg_binding_{pl}_sd"]) else 0.0
                if (not require_sig) or abs(v) >= 1.96 * s:
                    vals.append(abs(v))
        return round(max(vals), 4) if vals else 0.0

    df["max_abs_ddg_gated"] = df.apply(lambda r: _max_ddg(r, False), axis=1)
    df["max_sig_abs_ddg_gated"] = df.apply(lambda r: _max_ddg(r, True), axis=1)

    clean_out = REPO / "reference_outputs/chd_concordance_v12_clean.csv"
    df.to_csv(clean_out, index=False)

    # 6. Collapse to 144 unique variants (preserving cohort & control_citation from old_coll)
    meta_coll = old_coll.set_index("variant")
    tier_rank = {"Tier 1": 1, "Tier 2": 2, "Tier 3": 3, "Tier 4": 4}
    coll_rows = []

    for (gene, var), grp in df.groupby(["gene", "variant"], sort=False):
        label = f"{gene.upper()} {var}"
        m = meta_coll.loc[label] if label in meta_coll.index else None
        ev = bool(grp["structure_evaluable"].any())
        ddg_ev = bool(grp["ddg_evaluable"].any())
        best_pl = float(grp["best_plddt"].max()) if grp["best_plddt"].notna().any() else np.nan

        # Best (lowest number) tier across evaluable rows (or all rows if unevaluable)
        t_sub = grp[grp["structure_evaluable"]] if ev else grp
        min_tier = min(t_sub["comavi_tier"].tolist(), key=lambda t: tier_rank.get(str(t), 9))
        max_comavi_score = float(t_sub["comavi_score"].max())
        s_hit = 1 if (ev and min_tier in ("Tier 1", "Tier 2")) else 0

        # Best ISDS-v1 across rows where available
        isds_avail = grp[grp["isds_available"] == True]
        if len(isds_avail) > 0:
            best_isds_row = isds_avail.loc[isds_avail["isds_v1"].astype(float).idxmax()]
            best_isds = round(float(best_isds_row["isds_v1"]), 4)
            best_isds_sys = str(best_isds_row["complex_structure_used"])
            best_isds_axis = str(best_isds_row["isds_dominant_axis"])
            best_isds_ddg = round(float(best_isds_row["isds_dominant_signed_ddg"]), 4)
        else:
            best_isds, best_isds_sys, best_isds_axis, best_isds_ddg = np.nan, "", "", np.nan

        # Energy hits at 2.0 and 2.5 (any QC-passing pLDDT>=50 row with |DDG|>=cutoff and >=1.96*SD)
        d20 = int(grp["ddg_vote_strict_t20"].max()) if ddg_ev else 0
        d25 = int(grp["ddg_vote_strict_t25"].max()) if ddg_ev else 0
        am_hit = int(grp["am_vote_strict"].iloc[0])
        fr_hit = int(grp["franklin_vote_strict"].iloc[0])

        denom = (1 if ev else 0) + (1 if ddg_ev else 0) + 2  # AM + Franklin always present
        c20_n = (s_hit if ev else 0) + (d20 if ddg_ev else 0) + am_hit + fr_hit
        c25_n = (s_hit if ev else 0) + (d25 if ddg_ev else 0) + am_hit + fr_hit

        # Pick best mechanism description at 2.0 and 2.5
        def _best_mech(col_m, col_v):
            firing = grp[grp[col_v] == 1]
            if len(firing):
                return str(firing.loc[firing["max_sig_abs_ddg_gated"].idxmax(), col_m])
            return str(t_sub.iloc[0][col_m])

        r0 = grp.iloc[0]
        # Best clean monomer, complex fold, and matched-WT binding across rows
        mono_val = float(r0["ddg_monomer"]) if bool(r0["ddg_monomer_confident"]) else np.nan
        mono_sd = float(r0["ddg_monomer_sd"]) if bool(r0["ddg_monomer_confident"]) else np.nan

        cx_folds, cx_binds = [], []
        for _, gr in grp.iterrows():
            for pl in PARTNER_LABELS:
                if bool(gr[f"ddg_{pl}_fold_confident"]) and _finite(gr[f"ddg_fold_{pl}"]):
                    cx_folds.append((abs(float(gr[f"ddg_fold_{pl}"])), float(gr[f"ddg_fold_{pl}"]), float(gr[f"ddg_fold_{pl}_sd"]), str(gr["complex_structure_used"])))
                if bool(gr[f"ddg_{pl}_binding_confident"]) and _finite(gr[f"ddg_binding_{pl}"]):
                    cx_binds.append((abs(float(gr[f"ddg_binding_{pl}"])), float(gr[f"ddg_binding_{pl}"]), float(gr[f"ddg_binding_{pl}_sd"]), str(gr["complex_structure_used"])))

        best_fold = max(cx_folds, key=lambda x: x[0]) if cx_folds else None
        best_bind = max(cx_binds, key=lambda x: x[0]) if cx_binds else None

        # Non-ISDS Zn-holo summary (ZIC3 only)
        holo_m = grp["ddg_monomer_holo_zn"].dropna()
        holo_f = grp["ddg_fold_gli3_holo_zn"].dropna()
        holo_b = grp["ddg_binding_gli3_holo_zn"].dropna()

        coll_rows.append({
            "variant": label,
            "gene": gene.upper(),
            "ref_aa": r0["ref_aa"],
            "position": int(r0["position"]),
            "alt_aa": r0["alt_aa"],
            "cohort": str(m["cohort"]) if m is not None else "patient_population",
            "control_citation": str(m["control_citation"]) if (m is not None and pd.notna(m["control_citation"])) else "",
            "evaluable": ev,
            "ddg_evaluable": ddg_ev,
            "best_plddt": round(best_pl, 2) if _finite(best_pl) else np.nan,
            "min_tier": min_tier,
            "comavi_score": round(max_comavi_score, 2),
            "isds_v1": best_isds,
            "isds_v1_system": best_isds_sys,
            "isds_v1_dominant_axis": best_isds_axis,
            "isds_v1_dominant_ddg": best_isds_ddg,
            "ddg_monomer": round(mono_val, 4) if _finite(mono_val) else np.nan,
            "ddg_monomer_sd": round(mono_sd, 4) if _finite(mono_sd) else np.nan,
            "best_complex_fold_ddg": round(best_fold[1], 4) if best_fold else np.nan,
            "best_complex_fold_sd": round(best_fold[2], 4) if best_fold else np.nan,
            "best_complex_fold_system": best_fold[3] if best_fold else "",
            "best_complex_bind_ddg": round(best_bind[1], 4) if best_bind else np.nan,
            "best_complex_bind_sd": round(best_bind[2], 4) if best_bind else np.nan,
            "best_complex_bind_system": best_bind[3] if best_bind else "",
            "max_abs_ddg_gated": round(float(grp["max_abs_ddg_gated"].max()), 4),
            "max_sig_abs_ddg_gated": round(float(grp["max_sig_abs_ddg_gated"].max()), 4),
            "structure_hit": s_hit,
            "ddg_hit_t20": d20,
            "ddg_hit_t25": d25,
            "am_hit": am_hit,
            "franklin_hit": fr_hit,
            "conc_t20_n": c20_n,
            "conc_t20_denom": denom,
            "concordance_t20": f"{c20_n}/{denom}",
            "conc_t25_n": c25_n,
            "conc_t25_denom": denom,
            "concordance_t25": f"{c25_n}/{denom}",
            "mechanism_t20": _best_mech("comavi_mechanism_t20", "ddg_vote_strict_t20"),
            "mechanism_t25": _best_mech("comavi_mechanism_t25", "ddg_vote_strict_t25"),
            "AlphaMissense_score": float(r0["AlphaMissense_pathogenicity"]),
            "AlphaMissense_class": str(r0["AlphaMissense"]),
            "franklin": str(r0["franklin_std"]),
            "ddg_monomer_holo_zn": round(float(holo_m.iloc[0]), 4) if len(holo_m) else np.nan,
            "ddg_fold_gli3_holo_zn": round(float(holo_f.iloc[0]), 4) if len(holo_f) else np.nan,
            "ddg_binding_gli3_holo_zn": round(float(holo_b.iloc[0]), 4) if len(holo_b) else np.nan,
        })

    coll_df = pd.DataFrame(coll_rows)
    coll_df = coll_df.sort_values(
        by=["cohort", "evaluable", "conc_t20_n", "isds_v1", "AlphaMissense_score"],
        ascending=[True, False, False, False, False],
    ).reset_index(drop=True)

    coll_out = REPO / "reference_outputs/chd_concordance_v12_collapsed.csv"
    coll_df.to_csv(coll_out, index=False)

    print(f"Wrote {clean_out} ({len(df)} rows)")
    print(f"Wrote {coll_out} ({len(coll_df)} unique variants)")

    # Print full diagnostic summary
    print("\n=== 144-VARIANT COLLAPSED BREAKDOWN ===")
    print("By cohort & evaluable:")
    print(coll_df.groupby(["cohort", "evaluable"]).size())
    ev_all = coll_df[coll_df["evaluable"]]
    ev_pat = ev_all[ev_all["cohort"] == "patient_population"]
    ev_ctrl = ev_all[ev_all["cohort"] == "known_pathogenic_control"]
    print(f"\nEvaluable total: {len(ev_all)} (patient={len(ev_pat)}, ZIC3 controls={len(ev_ctrl)})")
    print("Tier counts (all evaluable):", ev_all["min_tier"].value_counts().sort_index().to_dict())
    print("Tier counts (patient evaluable):", ev_pat["min_tier"].value_counts().sort_index().to_dict())
    print("Tier counts (ZIC3 controls evaluable):", ev_ctrl["min_tier"].value_counts().sort_index().to_dict())

    for label, sub in [("ALL EVALUABLE", ev_all), ("PATIENT EVALUABLE", ev_pat), ("ZIC3 CONTROLS EVALUABLE", ev_ctrl)]:
        print(f"\n--- {label} (n={len(sub)}) ---")
        print("  Strict 4-way @ 2.0 kcal/mol:", sub["concordance_t20"].value_counts().sort_index(ascending=False).to_dict())
        print("  Strict 4-way @ 2.5 kcal/mol:", sub["concordance_t25"].value_counts().sort_index(ascending=False).to_dict())

    print("\n=== TABLE 2 PREVIEW: ALL EVALUABLE PATIENT VARIANTS WITH CONC >= 2/4 OR MAX |DDG| >= 2.0 ===")
    p_show = ev_pat[(ev_pat["conc_t20_n"] >= 2) | (ev_pat["max_sig_abs_ddg_gated"] >= 2.0)].sort_values(
        by=["conc_t20_n", "isds_v1"], ascending=[False, False]
    )
    cols = ["variant", "min_tier", "isds_v1", "isds_v1_dominant_axis", "ddg_monomer", "best_complex_fold_ddg", "best_complex_bind_ddg", "concordance_t20", "concordance_t25", "AlphaMissense_score", "franklin", "mechanism_t20"]
    print(p_show[cols].to_string(index=False))

    print("\n=== TABLE 2 PREVIEW: 9 EVALUABLE ZIC3 PATHOGENIC CONTROLS (APO PRIMARY + HOLO NON-ISDS) ===")
    c_cols = ["variant", "min_tier", "isds_v1", "ddg_monomer", "best_complex_fold_ddg", "best_complex_bind_ddg", "concordance_t20", "concordance_t25", "ddg_monomer_holo_zn", "ddg_fold_gli3_holo_zn", "franklin"]
    print(ev_ctrl.sort_values(by="isds_v1", ascending=False)[c_cols].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
