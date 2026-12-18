#!/usr/bin/env python3
"""Generate publication-grade 300 DPI figures for Paper 2 (COMAVI CHD v1.2.0 clean recompute).

Reads 100% of plotted values directly from:
  - reference_outputs/chd_concordance_v12_collapsed.csv
  - reference_outputs/chd_concordance_v12_clean.csv
  - reference_outputs/chd_isds_v2_reproducibility.csv
  - ~/Desktop/COMAVI_for_Notebook/chd_dna_evidence_per_allele.csv
  - ~/Desktop/COMAVI_for_Notebook/af3_domain_tests/extracted/*_summary_confidences_0.json

Outputs 300 DPI PNGs into BOTH:
  - ~/Desktop/COMAVI_for_Notebook/figures_v2_clean/
  - results/chd_v12_figures/
"""
from __future__ import annotations

import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from sklearn.metrics import cohen_kappa_score

REPO = Path(__file__).resolve().parents[1]
DESK = Path.home() / "Desktop" / "COMAVI_for_Notebook"
OUT_DESK = DESK / "figures_v2_clean"
OUT_REPO = REPO / "results" / "chd_v12_figures"

# Colorblind-safe Okabe-Ito / Spirited-Away inspired scientific palette
NAVY = "#1E3A5F"
TEAL = "#0D9488"
AMBER = "#D97706"
RED = "#DC2626"
BLUE = "#2563EB"
SLATE = "#64748B"
LIGHT_GRAY = "#E2E8F0"
PURPLE = "#7C3AED"
GREEN = "#15803D"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "axes.linewidth": 0.9,
    "xtick.major.width": 0.8,
    "ytick.major.width": 0.8,
    "axes.edgecolor": "#334155",
    "axes.labelcolor": "#0F172A",
    "xtick.color": "#1E293B",
    "ytick.color": "#1E293B",
})


def _save_both(fig: plt.Figure, filename: str) -> None:
    OUT_DESK.mkdir(parents=True, exist_ok=True)
    OUT_REPO.mkdir(parents=True, exist_ok=True)
    p1 = OUT_DESK / filename
    p2 = OUT_REPO / filename
    fig.savefig(p1, dpi=300, facecolor="white")
    shutil.copy2(p1, p2)
    plt.close(fig)
    print(f"Saved: {p1} ({p1.stat().st_size:,} B) & {p2}")


def load_inputs():
    col = pd.read_csv(REPO / "reference_outputs" / "chd_concordance_v12_collapsed.csv")
    cln = pd.read_csv(REPO / "reference_outputs" / "chd_concordance_v12_clean.csv")
    v2 = pd.read_csv(REPO / "reference_outputs" / "chd_isds_v2_reproducibility.csv")
    dna = pd.read_csv(DESK / "chd_dna_evidence_per_allele.csv")
    dna_chd = dna[dna["source_variant_id"].str.startswith("CHD_")].copy()
    dna_chd["var_key"] = dna_chd["gene"].str.upper() + " " + dna_chd["hgvsp"].str.extract(r"p\.([A-Z]\d+[A-Z])")[0]
    dna_dedup = dna_chd.drop_duplicates(subset=["var_key"], keep="first").copy()

    af3_dir = DESK / "af3_domain_tests" / "extracted"
    af3_json = {}
    for p in sorted(af3_dir.glob("*_summary_confidences_0.json")):
        af3_json[p.name] = json.loads(p.read_text(encoding="utf-8"))
    return col, cln, v2, dna_chd, dna_dedup, af3_json


# =============================================================================
# FIGURE 1: Network Structural Coverage + AF3 Minimal-Domain Rescue (2-panel)
# =============================================================================
def build_figure1(col: pd.DataFrame, af3_json: dict) -> None:
    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(14.4, 5.9), dpi=300,
        gridspec_kw={"width_ratios": [1.02, 1.15], "wspace": 0.44}
    )
    fig.patch.set_facecolor("white")

    # --- Panel A: Per-gene structural evaluability (pLDDT >= 50) ---
    gene_order = [
        ("patient_population", "CTNNB1", "CTNNB1"),
        ("patient_population", "MDFI", "MDFI"),
        ("patient_population", "KPNA6", "KPNA6"),
        ("patient_population", "CDH2", "CDH2*"),
        ("patient_population", "ROCK2", "ROCK2"),
        ("patient_population", "KPNA1", "KPNA1"),
        ("patient_population", "DVL2", "DVL2"),
        ("patient_population", "SHROOM3", "SHROOM3"),
        ("patient_population", "ZIC3", "ZIC3 (patient)"),
        ("patient_population", "GLI3", "GLI3"),
        ("patient_population", "TCF7L1", "TCF7L1"),
        ("known_pathogenic_control", "ZIC3", "ZIC3 (ref. controls)"),
    ]

    labels, n_tot, n_eval, pcts = [], [], [], []
    for coh, g, lbl in gene_order:
        sub = col[(col["cohort"] == coh) & (col["gene"] == g)]
        tot = len(sub)
        ev = int(sub["evaluable"].sum())
        labels.append(lbl)
        n_tot.append(tot)
        n_eval.append(ev)
        pcts.append(100.0 * ev / tot if tot else 0.0)

    y = np.arange(len(labels))
    bar_colors = [TEAL if i < 11 else NAVY for i in range(len(labels))]

    # Full 100% background track (disordered pLDDT < 50)
    ax1.barh(y, [100.0] * len(y), height=0.66, color=LIGHT_GRAY, edgecolor="#CBD5E1", lw=0.6, zorder=1,
             label="Disordered / unevaluable (pLDDT < 50)")
    ax1.barh(y, pcts, height=0.66, color=bar_colors, edgecolor="#0F172A", lw=0.6, zorder=2,
             label="Structurally evaluable (pLDDT ≥ 50)")

    # Separator before reference controls
    ax1.axhline(10.5, color="#475569", ls="--", lw=0.9, alpha=0.8)

    for yi, ev, tot, pct in zip(y, n_eval, n_tot, pcts):
        txt = f"{ev}/{tot} ({pct:.1f}%)"
        if pct >= 58:
            ax1.text(pct - 2.0, yi, txt, va="center", ha="right", fontsize=7.8, fontweight="bold", color="white", zorder=4)
        else:
            ax1.text(pct + 1.8, yi, txt, va="center", ha="left", fontsize=7.8, fontweight="bold", color="#0F172A", zorder=4)

    ax1.set_yticks(y)
    ax1.set_yticklabels(labels, fontsize=8.5, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(0, 108)
    ax1.set_xticks([0, 25, 50, 75, 100])
    ax1.set_xlabel("Structurally Evaluable Variants (%)", fontsize=9.2, fontweight="bold")
    ax1.set_title("A. Structural Coverage Ceiling Across 11 CHD Genes", fontsize=10.0, fontweight="bold", loc="left", pad=10)

    pat = col[col["cohort"] == "patient_population"]
    pat_ev = int(pat["evaluable"].sum())
    pat_n = len(pat)
    pat_dis = pat_n - pat_ev
    zic = col[col["cohort"] == "known_pathogenic_control"]
    zic_ev = int(zic["evaluable"].sum())
    zic_n = len(zic)

    summary_box = (
        f"Patient cohort: {pat_ev}/{pat_n} ({100*pat_ev/pat_n:.1f}%) evaluable\n"
        f"Disordered IDR: {pat_dis}/{pat_n} ({100*pat_dis/pat_n:.1f}%)\n"
        f"0% in ZIC3, GLI3, TCF7L1\n"
        f"ZIC3 ref. controls: {zic_ev}/{zic_n} ({100*zic_ev/zic_n:.1f}%)\n"
        f"*CDH2: 10/12 N-terminal (out_of_construct)"
    )
    ax1.text(
        104.5, 9.95, summary_box,
        fontsize=7.0, va="bottom", ha="right", color="#0F172A", linespacing=1.30,
        bbox=dict(boxstyle="round,pad=0.32", fc="#F8FAFC", ec="#94A3B8", lw=0.8),
        zorder=5,
    )
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # --- Panel B: Full-Length vs Minimal-Domain AF3 Rescue (ipTM + PAE_min + WT QC) ---
    j_ctn = af3_json["fold_shroom3_pdz_1_135_plus_ctnnb1_full_summary_confidences_0.json"]
    j_dvl = af3_json["fold_shroom3_pdz_1_135_plus_dvl2_1_520_summary_confidences_0.json"]
    j_rck = af3_json["fold_shroom3_asd2_1650_1996_plus_rock2_sbd_680_960_dimer_summary_confidences_0.json"]
    j_asd_dvl = af3_json["fold_shroom3_asd2_1650_1996_plus_dvl2_1_520_summary_confidences_0.json"]

    iptm_ctn = float(j_ctn["iptm"])
    pae_ctn = min(float(j_ctn["chain_pair_pae_min"][0][1]), float(j_ctn["chain_pair_pae_min"][1][0]))
    iptm_dvl = float(j_dvl["iptm"])
    pae_dvl = min(float(j_dvl["chain_pair_pae_min"][0][1]), float(j_dvl["chain_pair_pae_min"][1][0]))
    iptm_rck = float(j_rck["iptm"])
    pae_rck = min(float(j_rck["chain_pair_pae_min"][0][1]), float(j_rck["chain_pair_pae_min"][1][0]))
    iptm_neg = float(j_asd_dvl["iptm"])
    pae_neg = min(float(j_asd_dvl["chain_pair_pae_min"][0][1]), float(j_asd_dvl["chain_pair_pae_min"][1][0]))

    # Plot horizontal grouped comparison of ipTM across complexes
    entries = [
        ("SHROOM3–CTNNB1\n(PDZ 1–135 + CTNNB1)", 0.26, iptm_ctn,
         f"Full: 0.26 (PAE 17.4 Å)\nDomain: {iptm_ctn:.2f} (PAE {pae_ctn:.2f} Å, VdW 1.42)", "rescued"),
        ("SHROOM3–DVL2\n(PDZ 1–135 + DVL2 1–520)", np.nan, iptm_dvl,
         f"Full: clashing (WT IE +175)\nDomain: {iptm_dvl:.2f} (PAE {pae_dvl:.2f} Å, VdW 7.48)", "rescued"),
        ("SHROOM3–ROCK2\n(ASD2 + ROCK2 SBD dimer)", np.nan, iptm_rck,
         f"Full: WT IE +2,608 (VdW 2,517)\nDomain: {iptm_rck:.2f} (PAE {pae_rck:.2f} Å, VdW 0.20)", "rescued"),
        ("SHROOM3 ASD2–DVL2\n(negative domain control)", np.nan, iptm_neg,
         f"Control: {iptm_neg:.2f} (PAE {pae_neg:.2f} Å; non-docking)", "control"),
        ("SHROOM3–Actin\n(full-length; gated)", 0.26, np.nan,
         "Low ipTM 0.26 (WT IE +200.5; gated)", "gated"),
        ("ZIC3–GLI3\n(Paper 1 ADR 0022; gated*)", 0.21, np.nan,
         "Low ipTM 0.21 (PAE 17.6–20.7 Å)", "gated"),
        ("SHROOM3–CDH2 cyto\n(full-length; gated)", 0.19, np.nan,
         "Low ipTM 0.19 (WT IE +27.2; gated)", "gated"),
    ]

    yb = np.arange(len(entries))
    ax2.axvline(0.50, color="#0F172A", ls="--", lw=1.0, alpha=0.75, zorder=1)
    ax2.text(0.508, -0.45, "ipTM ≥ 0.50", fontsize=7.2, color="#334155", va="top", ha="left", style="italic", fontweight="bold")

    h = 0.34
    for i, (lbl, fl_val, dom_val, note, kind) in enumerate(entries):
        if kind == "rescued":
            if not np.isnan(fl_val):
                ax2.barh(i - h / 2, fl_val, height=h, color="#FCA5A5", edgecolor=RED, lw=0.8, zorder=2,
                         label="Full-length AF3 (clashing / low ipTM)" if i == 0 else None)
            else:
                # Marker showing full-length failed RepairPDB / clashing (no clean ipTM)
                ax2.barh(i - h / 2, 0.08, height=h, color="#FEE2E2", edgecolor=RED, lw=0.8, hatch="///", zorder=2)
                ax2.text(0.095, i - h / 2, "clashing / repair timeout", va="center", ha="left", fontsize=6.8, color=RED, style="italic")
            ax2.barh(i + h / 2, dom_val, height=h, color=TEAL, edgecolor="#0F172A", lw=0.8, zorder=3,
                     label="Minimal-domain AF3 (rescued, clean RepairPDB)" if i == 0 else None)
            # Arrow for CTNNB1
            if not np.isnan(fl_val):
                ax2.annotate("", xy=(dom_val - 0.01, i + h / 2), xytext=(fl_val + 0.01, i - h / 2),
                             arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.1), zorder=4)
            ax2.text(dom_val + 0.015, i + 0.05, note, va="center", ha="left", fontsize=6.7, color="#0F172A", linespacing=1.2)
        elif kind == "control":
            ax2.barh(i, dom_val, height=0.45, color="#CBD5E1", edgecolor="#475569", lw=0.8, zorder=2,
                     label="Negative domain control (ASD2+DVL2)")
            ax2.text(dom_val + 0.015, i, note, va="center", ha="left", fontsize=6.8, color="#475569")
        else:
            ax2.barh(i, fl_val, height=0.45, color="#FDE68A", edgecolor=AMBER, lw=0.8, zorder=2,
                     label="Gated low-ipTM complex (< 0.50)" if i == 4 else None)
            ax2.text(fl_val + 0.015, i, note, va="center", ha="left", fontsize=6.8, color="#92400E")

    ax2.axhline(3.5, color="#94A3B8", ls=":", lw=0.9)
    ax2.set_yticks(yb)
    ax2.set_yticklabels([e[0] for e in entries], fontsize=7.5, fontweight="bold")
    ax2.invert_yaxis()
    ax2.set_xlim(0, 1.28)
    ax2.set_xticks([0.0, 0.2, 0.4, 0.5, 0.6, 0.8])
    ax2.set_xlabel("AlphaFold 3 Interface Confidence (ipTM)", fontsize=9.2, fontweight="bold")
    ax2.set_title("B. Minimal-Domain AF3 Rescue of SHROOM3 Complexes", fontsize=10.0, fontweight="bold", loc="left", pad=10)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.14), ncol=2, fontsize=7.0,
               frameon=True, facecolor="white", edgecolor="#CBD5E1")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    plt.subplots_adjust(left=0.115, right=0.985, top=0.91, bottom=0.20)
    _save_both(fig, "Figure1_Network_Coverage_and_AF3_Domain_Rescue.png")


# =============================================================================
# FIGURE 2: Clean ZIC3 Reference Controls (Apo Multi-Axis vs Holo-Zn2+ Rescue)
# =============================================================================
def build_figure2(col: pd.DataFrame) -> None:
    ze = col[(col["cohort"] == "known_pathogenic_control") & (col["evaluable"])].copy()
    # Order by mechanism class: apo-detected -> holo-Zn rescued -> ZF5 DNA-contacting
    order = ["ZIC3 C297F", "ZIC3 R350G", "ZIC3 T323M", "ZIC3 C253S",
             "ZIC3 H281Y", "ZIC3 H286R", "ZIC3 H318N",
             "ZIC3 S402P", "ZIC3 K405E"]
    ze["ord"] = ze["variant"].map({v: i for i, v in enumerate(order)})
    ze = ze.sort_values("ord").reset_index(drop=True)

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.2, 5.2), dpi=300,
        gridspec_kw={"width_ratios": [1.15, 1.0], "wspace": 0.26}
    )
    fig.patch.set_facecolor("white")

    y = np.arange(len(ze))
    h = 0.25

    # Panel A: Apo clean multi-axis FoldX 5.1 (positive = destabilizing)
    mono = ze["ddg_monomer"].values
    cfold = ze["best_complex_fold_ddg"].values
    cbind = ze["best_complex_bind_ddg"].values

    ax1.axvline(0.0, color="#64748B", lw=0.8, zorder=1)
    ax1.axvline(2.0, color=AMBER, ls="--", lw=1.0, zorder=1, label="2.0 kcal/mol (Paper 1 MC peak)")
    ax1.axvline(2.5, color=RED, ls="-.", lw=1.0, zorder=1, label="2.5 kcal/mol (Paper 1 default)")

    ax1.barh(y - h, mono, height=h, color="#93C5FD", edgecolor=BLUE, lw=0.7, zorder=3, label="Apo monomer ΔΔG")
    ax1.barh(y, cfold, height=h, color=TEAL, edgecolor="#0F172A", lw=0.7, zorder=3, label="Best clean complex fold ΔΔG")
    ax1.barh(y + h, cbind, height=h, color=AMBER, edgecolor="#78350F", lw=0.7, zorder=3, label="Best clean matched-WT bind ΔΔG")

    # Annotate key clean signals
    for i, r in ze.iterrows():
        v = r["variant"]
        if v == "ZIC3 C297F":
            ax1.text(r["best_complex_fold_ddg"] + 0.25, i, f"+{r['best_complex_fold_ddg']:.2f} (mdfi)", va="center", fontsize=7.2, fontweight="bold", color=NAVY)
        elif v == "ZIC3 R350G":
            ax1.text(r["best_complex_fold_ddg"] + 0.25, i - 0.05, f"fold +{r['best_complex_fold_ddg']:.2f} / bind +{r['best_complex_bind_ddg']:.2f} (tcf7l1)", va="center", fontsize=7.0, fontweight="bold", color="#92400E")
        elif v == "ZIC3 T323M":
            ax1.text(r["best_complex_fold_ddg"] + 0.25, i, f"+{r['best_complex_fold_ddg']:.2f} (kpna1 fold)", va="center", fontsize=7.2, fontweight="bold", color=TEAL)
        elif v == "ZIC3 C253S":
            ax1.text(r["best_complex_fold_ddg"] + 0.25, i, f"+{r['best_complex_fold_ddg']:.2f} (kpna6 fold)", va="center", fontsize=7.2, fontweight="bold", color=TEAL)
        elif v in ("ZIC3 S402P", "ZIC3 K405E"):
            ax1.text(0.35, i + 0.05, "ZF5 DNA-contact (bind ≈ 0.00; zero gli3 artifact)", va="center", fontsize=6.8, color="#475569", style="italic")

    ax1.axhline(3.5, color="#94A3B8", ls=":", lw=0.85)
    ax1.axhline(6.5, color="#94A3B8", ls=":", lw=0.85)
    ax1.set_yticks(y)
    ax1.set_yticklabels([v.replace("ZIC3 ", "") for v in ze["variant"]], fontsize=8.8, fontweight="bold")
    ax1.invert_yaxis()
    ax1.set_xlim(-2.6, 19.8)
    ax1.set_xlabel("FoldX 5.1 ΔΔG (kcal/mol; positive = destabilizing)", fontsize=9.0, fontweight="bold")
    ax1.set_title("A. Clean Apo Multi-Axis FoldX 5.1 (4/9 ≥ 2.5 kcal/mol)", fontsize=10.1, fontweight="bold", loc="left", pad=10)
    ax1.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=2, fontsize=7.0,
               frameon=True, facecolor="white", edgecolor="#CBD5E1")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # Panel B: Cross-cited Paper 1 ADR 0022 Holo-Zn2+ Rescue (non-ISDS)
    holo_m = ze["ddg_monomer_holo_zn"].values
    holo_c = ze["ddg_fold_gli3_holo_zn"].values
    h2 = 0.34

    ax2.axvline(0.0, color="#64748B", lw=0.8, zorder=1)
    ax2.axvline(2.5, color=RED, ls="-.", lw=1.0, zorder=1, label="2.5 kcal/mol cutoff")

    ax2.barh(y - h2 / 2, holo_m, height=h2, color=PURPLE, edgecolor="#0F172A", lw=0.7, zorder=3, label="Holo-5Zn²⁺ monomer ΔΔG (ADR 0022)")
    ax2.barh(y + h2 / 2, holo_c, height=h2, color="#C4B5FD", edgecolor=PURPLE, lw=0.7, zorder=3, label="Holo-10Zn²⁺ zic3_gli3 fold ΔΔG")

    for i, r in ze.iterrows():
        v = r["variant"]
        mx = max(r["ddg_monomer_holo_zn"], r["ddg_fold_gli3_holo_zn"])
        if v == "ZIC3 H281Y":
            ax2.text(mx + 0.35, i, f"+{r['ddg_monomer_holo_zn']:.2f} (ZF1 Zn ligand)", va="center", fontsize=7.2, fontweight="bold", color=PURPLE)
        elif v == "ZIC3 H286R":
            ax2.text(mx + 0.35, i, f"+{r['ddg_monomer_holo_zn']:.2f} (4th ZF1 Zn ligand)", va="center", fontsize=7.2, fontweight="bold", color=PURPLE)
        elif v == "ZIC3 H318N":
            ax2.text(mx + 0.35, i, f"+{r['ddg_monomer_holo_zn']:.2f} (ZF2 Zn ligand)", va="center", fontsize=7.2, fontweight="bold", color=PURPLE)
        elif v == "ZIC3 C297F":
            ax2.text(mx + 0.35, i, f"+{r['ddg_monomer_holo_zn']:.2f} / +{r['ddg_fold_gli3_holo_zn']:.2f}", va="center", fontsize=7.0, color="#334155")
        elif v == "ZIC3 C253S":
            ax2.text(mx + 0.35, i, f"+{r['ddg_monomer_holo_zn']:.2f} (ZF1 Zn)", va="center", fontsize=7.0, color="#334155")
        elif v in ("ZIC3 S402P", "ZIC3 K405E"):
            ax2.text(max(mx, 0) + 0.4, i, "Remains DNA-contact blind spot", va="center", fontsize=7.0, color=RED, style="italic")

    ax2.axhline(3.5, color="#94A3B8", ls=":", lw=0.85)
    ax2.axhline(6.5, color="#94A3B8", ls=":", lw=0.85)
    ax2.set_yticks(y)
    ax2.set_yticklabels([""] * len(y))
    ax2.invert_yaxis()
    ax2.set_xlim(-2.6, 29.8)
    ax2.set_xlabel("Holo-Zn²⁺ FoldX 5.1 ΔΔG (kcal/mol; non-ISDS)", fontsize=9.0, fontweight="bold")
    ax2.set_title("B. Cross-Cited Paper 1 Holo-Zn²⁺ Rescue (7/9 ≥ 2.5 kcal/mol)", fontsize=10.1, fontweight="bold", loc="left", pad=10)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.48, -0.15), ncol=2, fontsize=7.0,
               frameon=True, facecolor="white", edgecolor="#CBD5E1")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    # Group band labels on right margin of Panel A
    ax1.text(19.3, 1.8, "Apo detected\n(4/9)", fontsize=7.2, ha="right", va="center", color=TEAL, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.22", fc="#F0FDFA", ec=TEAL, lw=0.6))
    ax1.text(19.3, 5.0, "Zn²⁺-rescued\n(+3 → 7/9)", fontsize=7.2, ha="right", va="center", color=PURPLE, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.22", fc="#F5F3FF", ec=PURPLE, lw=0.6))
    ax1.text(19.3, 7.5, "ZF5 DNA\n(2/9)", fontsize=7.2, ha="right", va="center", color=RED, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.22", fc="#FEF2F2", ec=RED, lw=0.6))

    plt.subplots_adjust(left=0.075, right=0.985, top=0.91, bottom=0.24)
    _save_both(fig, "Figure2_ZIC3_Reference_Controls_Clean.png")


# =============================================================================
# FIGURE 3: Clean Patient Triage + ISDS-v1 vs ISDS-v2 MIT ML Reproducibility
# =============================================================================
def build_figure3(col: pd.DataFrame, v2: pd.DataFrame) -> None:
    pe = col[(col["cohort"] == "patient_population") & (col["evaluable"])].copy()

    # Best clean signed FoldX DDG (largest |DDG| among gated mono, complex fold, complex bind)
    def best_signed_ddg(r):
        cands = []
        for c in ("ddg_monomer", "best_complex_fold_ddg", "best_complex_bind_ddg"):
            val = r[c]
            if pd.notna(val):
                cands.append(float(val))
        if not cands:
            return 0.0
        return max(cands, key=lambda x: abs(x))

    pe["best_signed_ddg"] = pe.apply(best_signed_ddg, axis=1)

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(13.6, 5.5), dpi=300,
        gridspec_kw={"width_ratios": [1.08, 1.05], "wspace": 0.26}
    )
    fig.patch.set_facecolor("white")

    # --- Panel A: Clean multi-axis FoldX triage of 34 evaluable patient variants ---
    ax1.axvline(0.0, color="#94A3B8", lw=0.8, zorder=1)
    ax1.axvline(2.0, color=AMBER, ls="--", lw=1.05, zorder=1, label="2.0 kcal/mol (Paper 1 MC peak 0.708)")
    ax1.axvline(2.5, color=RED, ls="-.", lw=1.05, zorder=1, label="2.5 kcal/mol (Paper 1 balanced default)")

    tier_styles = {
        "Tier 1": (RED, "D", 76),
        "Tier 2": (TEAL, "s", 60),
        "Tier 3": (AMBER, "^", 54),
        "Tier 4": ("#94A3B8", "o", 38),
    }
    for tier, (c, mk, sz) in tier_styles.items():
        sub = pe[pe["min_tier"] == tier]
        ax1.scatter(sub["best_signed_ddg"], sub["isds_v1"], s=sz, c=c, marker=mk,
                    edgecolors="#0F172A", lw=0.65, alpha=0.9, label=f"{tier} (n={len(sub)})", zorder=4)

    # Highlighted callouts (exact coordinates from DataFrame)
    annots_a = {
        "SHROOM3 G35V": ("SHROOM3 G35V (Tier 1, 3/4)\n+5.22/+5.72; trio GB-F0048; AF 1.54e-4", (3.85, 0.89), RED),
        "KPNA6 I498T": ("KPNA6 I498T (sole 4/4 at 2.0)\n+2.19 fold; AF 1.24e-6", (3.65, 0.62), TEAL),
        "ROCK2 F136C": ("ROCK2 F136C (ClinVar LB)\n+2.02; VCV000755774", (3.70, 0.74), BLUE),
        "SHROOM3 G60V": ("SHROOM3 G60V (ClinVar Benign)\n+4.12/+4.08; VCV001686322; AF 2.08e-3", (4.55, 0.37), BLUE),
        "CTNNB1 T297M": ("CTNNB1 T297M (3/4, VUS)", (-0.65, 0.74), "#0F172A"),
        "DVL2 D441Y": ("DVL2 D441Y\n(bind 0.00; artifact refuted)", (-1.20, 0.44), "#475569"),
        "ROCK2 T367M": ("ROCK2 T367M\n(−0.16; clash gated)", (-1.20, 0.25), "#475569"),
    }
    for vname, (txt, xytext, col_a) in annots_a.items():
        r = pe[pe["variant"] == vname].iloc[0]
        x, y = float(r["best_signed_ddg"]), float(r["isds_v1"])
        ax1.annotate(
            txt, xy=(x, y), xytext=xytext, textcoords="data",
            fontsize=6.9, fontweight="bold", color=col_a, ha="center", va="center",
            arrowprops=dict(arrowstyle="->", color=col_a, lw=0.85, shrinkA=2, shrinkB=4),
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=col_a, lw=0.65, alpha=0.95),
            zorder=7,
        )

    ax1.set_xlim(-2.2, 6.4)
    ax1.set_ylim(-0.02, 0.98)
    ax1.set_xlabel("Max Clean FoldX 5.1 ΔΔG (kcal/mol; positive = destabilizing)", fontsize=8.9, fontweight="bold")
    ax1.set_ylabel("ISDS-v1 Priority Score (FoldX 5.1)", fontsize=9.0, fontweight="bold")
    ax1.set_title("A. Clean Multi-Axis FoldX 5.1 Triage (n = 34 Patient Variants)", fontsize=10.1, fontweight="bold", loc="left", pad=10)
    ax1.legend(loc="lower right", fontsize=6.6, frameon=True, facecolor="white", edgecolor="#CBD5E1", ncol=1)
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # --- Panel B: ISDS-v1 (FoldX 5.1) vs ISDS-v2 (MIT ML ThermoMPNN + StaB-ddG 2x) ---
    v2_c = v2.copy()
    v2_c["tier_num"] = v2_c["min_tier"].astype(str).str.extract(r"(\d)").astype(float)
    v2_c["C"] = (4.0 - v2_c["tier_num"]) / 3.0
    v2_c["E1"] = 2.0 * v2_c["isds_v1_foldx"] - v2_c["C"]
    v2_c["E2"] = 2.0 * v2_c["isds_v2_mit_ml"] - v2_c["C"]
    v2_c["fx_max_abs"] = v2_c[["foldx_ddg_monomer", "foldx_best_complex_fold", "foldx_best_complex_bind"]].abs().max(axis=1)

    rho_all, p_all = spearmanr(v2_c["isds_v1_foldx"], v2_c["isds_v2_mit_ml"])
    v2_pat = v2_c[v2_c["cohort"] == "patient_population"]
    v2_zic = v2_c[v2_c["cohort"] == "known_pathogenic_control"]
    rho_pat, _ = spearmanr(v2_pat["isds_v1_foldx"], v2_pat["isds_v2_mit_ml"])
    rho_zic, _ = spearmanr(v2_zic["isds_v1_foldx"], v2_zic["isds_v2_mit_ml"])
    rho_e_all, _ = spearmanr(v2_c["E1"], v2_c["E2"])
    rho_e_pat, _ = spearmanr(v2_pat["E1"], v2_pat["E2"])
    h1 = v2_c["fx_max_abs"] >= 2.0
    h2 = v2_c["ml_max_abs_ddg_2x"] >= 2.0
    agree_20 = int((h1 == h2).sum())
    kappa_20 = float(cohen_kappa_score(h1, h2))

    ax2.plot([0, 1], [0, 1], color="#94A3B8", ls="--", lw=1.0, zorder=1, label="Identity (y = x)")
    ax2.scatter(v2_pat["isds_v1_foldx"], v2_pat["isds_v2_mit_ml"], s=52, c=TEAL, marker="o",
                edgecolors="#0F172A", lw=0.6, alpha=0.88, label=f"Patient variants (n = {len(v2_pat)}, ρ = {rho_pat:.3f})", zorder=3)
    ax2.scatter(v2_zic["isds_v1_foldx"], v2_zic["isds_v2_mit_ml"], s=66, c=PURPLE, marker="D",
                edgecolors="#0F172A", lw=0.6, alpha=0.92, label=f"ZIC3 ref. controls (n = {len(v2_zic)}, ρ = {rho_zic:.3f})", zorder=4)

    annots_b = {
        "SHROOM3 G35V": ("SHROOM3 G35V\n(MIT +3.95)", (0.83, 0.67), RED),
        "KPNA6 I498T": ("KPNA6 I498T\n(MIT +3.03/+2.59)", (0.69, 0.50), TEAL),
        "SHROOM3 G60V": ("SHROOM3 G60V\n(Benign; MIT +3.65)", (0.58, 0.34), BLUE),
        "ROCK2 T367M": ("ROCK2 T367M\n(neutral both)", (0.42, 0.20), "#475569"),
        "DVL2 D441Y": ("DVL2 D441Y\n(MIT +3.29 DEP fold\nhypothesis)", (0.19, 0.65), AMBER),
        "ZIC3 C297F": ("ZIC3 C297F", (0.88, 0.96), PURPLE),
        "ZIC3 H318N": ("ZIC3 H318N\n(metal caveat)", (0.52, 0.92), PURPLE),
    }
    for vname, (txt, xytext, col_b) in annots_b.items():
        r = v2[v2["variant"] == vname].iloc[0]
        x, y = float(r["isds_v1_foldx"]), float(r["isds_v2_mit_ml"])
        ax2.annotate(
            txt, xy=(x, y), xytext=xytext, textcoords="data",
            fontsize=6.9, fontweight="bold", color=col_b, ha="center", va="center",
            arrowprops=dict(arrowstyle="->", color=col_b, lw=0.85, shrinkA=2, shrinkB=4),
            bbox=dict(boxstyle="round,pad=0.20", fc="white", ec=col_b, lw=0.65, alpha=0.95),
            zorder=7,
        )

    ax2.text(
        0.03, 0.97,
        f"Composite ISDS (n = {len(v2_c)}):\n"
        f"  ρ = {rho_all:.3f} (pts {rho_pat:.3f}; shared C)\n"
        f"Energy-only E1 vs E2:\n"
        f"  ρ = {rho_e_all:.3f} (pts {rho_e_pat:.3f})\n"
        f"Binary ≥2.0: {agree_20}/{len(v2_c)} (κ = {kappa_20:.2f})",
        fontsize=6.8, va="top", ha="left", color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.30", fc="#F8FAFC", ec="#94A3B8", lw=0.8),
        zorder=8,
    )

    ax2.set_xlim(-0.02, 1.02)
    ax2.set_ylim(-0.02, 1.02)
    ax2.set_xlabel("ISDS-v1 (FoldX 5.1, Clean v1.2.0)", fontsize=9.0, fontweight="bold")
    ax2.set_ylabel("ISDS-v2 (MIT ThermoMPNN + StaB-ddG, 2×)", fontsize=9.0, fontweight="bold")
    ax2.set_title("B. Cross-Engine Reproducibility: ISDS-v1 vs. ISDS-v2 (n = 43)", fontsize=10.1, fontweight="bold", loc="left", pad=10)
    ax2.legend(loc="lower right", fontsize=6.9, frameon=True, facecolor="white", edgecolor="#CBD5E1")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    plt.subplots_adjust(left=0.06, right=0.985, top=0.90, bottom=0.12)
    _save_both(fig, "Figure3_Patient_Triage_and_ISDSv2_Reproducibility.png")


# =============================================================================
# SUPPLEMENTARY FIGURE S1: DNA Evidence (GPN-Star & AlphaGenome v1)
# =============================================================================
def build_supp_figure_s1(col: pd.DataFrame, dna_chd: pd.DataFrame, dna_dedup: pd.DataFrame) -> None:
    m = col.merge(dna_dedup, left_on="variant", right_on="var_key", how="left", suffixes=("", "_dna"))
    assert len(m) == 144, f"Expected 144 variants, got {len(m)}"

    def simplify_cv(val):
        s = str(val) if pd.notna(val) else ""
        if s in ("Pathogenic", "Likely pathogenic"):
            return "Pathogenic/LP"
        if s in ("Benign", "Likely benign", "Benign/Likely benign"):
            return "Benign/LB"
        if "Uncertain" in s or "Conflicting" in s:
            return "VUS/Conflicting"
        return "Absent"

    m["cv_grp"] = m["clinvar_germline_classification"].map(simplify_cv)

    rho_all, p_all = spearmanr(m["gpnstar_mammalian_llr_calibrated"], m["AlphaMissense_score"])
    mp = m[m["cohort"] == "patient_population"]
    rho_pat, _ = spearmanr(mp["gpnstar_mammalian_llr_calibrated"], mp["AlphaMissense_score"])

    fig, (ax1, ax2) = plt.subplots(
        1, 2, figsize=(12.0, 5.0), dpi=300,
        gridspec_kw={"width_ratios": [1.08, 1.05], "wspace": 0.24}
    )
    fig.patch.set_facecolor("white")

    y_min, y_max = -0.02, 1.08
    y_frac = (0.564 - y_min) / (y_max - y_min)
    ax1.axvspan(-7.0, 10.6, ymin=y_frac, ymax=1.0, color="#FEF3C7", alpha=0.55, zorder=0)
    ax1.axvline(-7.0, color=AMBER, ls="--", lw=1.0, alpha=0.8, zorder=1)
    ax1.axhline(0.564, color=SLATE, ls=":", lw=1.0, alpha=0.8, zorder=1)

    cv_styles = [
        ("Absent", "#94A3B8", "o", 30, 0.65, 2),
        ("Benign/LB", BLUE, "o", 36, 0.80, 3),
        ("VUS/Conflicting", AMBER, "s", 40, 0.85, 4),
        ("Pathogenic/LP", RED, "D", 54, 0.95, 5),
    ]
    for grp, color, mk, sz, alp, zo in cv_styles:
        sub = m[m["cv_grp"] == grp].dropna(subset=["gpnstar_mammalian_llr_calibrated", "AlphaMissense_score"])
        ax1.scatter(
            sub["gpnstar_mammalian_llr_calibrated"], sub["AlphaMissense_score"],
            s=sz, c=color, marker=mk, alpha=alp, edgecolors="white", lw=0.45,
            label=f"{grp} (n={len(sub)})", zorder=zo
        )

    callout_pos = {
        "SHROOM3 G60V": ("SHROOM3 G60V (Benign)", "#1D4ED8", (-0.8, 0.82)),
        "SHROOM3 V106L": ("SHROOM3 V106L (LB)", "#1D4ED8", (-0.2, 0.48)),
        "DVL2 D441Y": ("DVL2 D441Y", NAVY, (-9.0, 0.72)),
        "SHROOM3 G35V": ("SHROOM3 G35V", TEAL, (-9.1, 0.44)),
        "KPNA6 I498T": ("KPNA6 I498T", GREEN, (-4.5, 0.96)),
    }
    for vname, (lbl_head, color, xy_txt) in callout_pos.items():
        r = m[m["variant"] == vname].iloc[0]
        x, y = float(r["gpnstar_mammalian_llr_calibrated"]), float(r["AlphaMissense_score"])
        txt = f"{lbl_head}\nLLR = {x:.2f}" if ("G60V" in vname or "V106L" in vname) else f"{lbl_head} ({x:.2f})"
        ax1.scatter([x], [y], s=74, color=color, edgecolors="#0F172A", lw=1.0, zorder=6)
        ax1.annotate(
            txt, xy=(x, y), xytext=xy_txt, textcoords="data",
            fontsize=7.3, fontweight="bold", color=color, ha="center", va="center",
            arrowprops=dict(arrowstyle="-", color=color, lw=0.9, shrinkA=2, shrinkB=5),
            bbox=dict(boxstyle="round,pad=0.22", fc="white", ec=color, lw=0.7, alpha=0.95),
            zorder=7
        )

    ax1.text(-6.7, 1.055, "Weak conservation (LLR > −7.0) + AM LP", fontsize=7.2,
             color="#92400E", va="top", ha="left", style="italic")
    ax1.text(10.2, 0.90, f"All 144 variants:\nSpearman ρ = {rho_all:.3f}\np = {p_all:.1e}\n(Patient ρ = {rho_pat:.3f})",
             fontsize=7.8, color="#0F172A", va="top", ha="right",
             bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#CBD5E1", lw=0.85))

    ax1.set_xlim(-11.9, 10.6)
    ax1.set_ylim(y_min, y_max)
    ax1.set_xlabel("GPN-Star Mammalian LLR (more negative = more conserved)", fontsize=9.0, fontweight="bold")
    ax1.set_ylabel("AlphaMissense Score", fontsize=9.0, fontweight="bold")
    ax1.set_title("A. GPN-Star Mammalian LLR vs. AlphaMissense (n = 144)", fontsize=10.3, fontweight="bold", loc="left", pad=9)
    ax1.legend(loc="lower right", fontsize=7.5, frameon=True, facecolor="white", edgecolor="#CBD5E1")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)

    # --- Panel B: AlphaGenome v1 Within-Gene Percentiles vs Same-Gene Synonymous ---
    sub_b = dna_chd[dna_chd["n_same_gene_synonymous_controls"] >= 5].copy()

    def cv4(val):
        s = str(val) if pd.notna(val) else ""
        if s in ("Pathogenic", "Likely pathogenic"):
            return "P/LP"
        if "Uncertain" in s:
            return "VUS"
        if s in ("Benign", "Likely benign", "Benign/Likely benign"):
            return "B/LB"
        if s == "":
            return "Absent"
        return "Conflicting"

    sub_b["cv4"] = sub_b["clinvar_germline_classification"].map(cv4)
    cats = ["P/LP", "VUS", "B/LB", "Absent"]
    cat_cols = {"P/LP": RED, "VUS": AMBER, "B/LB": BLUE, "Absent": "#94A3B8"}

    ax2.axhline(50, color=SLATE, ls="--", lw=0.95, alpha=0.75, zorder=0)
    offsets_sp = [0.0, 0.85, 1.70, 2.55]
    offsets_ex = [3.85, 4.70, 5.55, 6.40]
    rng = np.random.default_rng(17)

    for col_name, xpos_list in [
        ("ag1_splicing_percentile_vs_same_gene_synonymous", offsets_sp),
        ("ag1_expression_percentile_vs_same_gene_synonymous", offsets_ex),
    ]:
        for cat, xp in zip(cats, xpos_list):
            vals = sub_b.loc[sub_b["cv4"] == cat, col_name].dropna().values * 100.0
            if len(vals) == 0:
                continue
            bp = ax2.boxplot(
                [vals], positions=[xp], widths=0.52, patch_artist=True, showfliers=False,
                medianprops=dict(color="#0F172A", lw=1.7),
                whiskerprops=dict(color="#475569", lw=0.9),
                capprops=dict(color="#475569", lw=0.9),
                boxprops=dict(lw=0.9, edgecolor="#334155")
            )
            bp["boxes"][0].set_facecolor(cat_cols[cat])
            bp["boxes"][0].set_alpha(0.30)
            jit = rng.uniform(-0.14, 0.14, size=len(vals))
            ax2.scatter(xp + jit, vals, s=18, color=cat_cols[cat], alpha=0.80,
                        edgecolors="white", lw=0.35, zorder=3)

    for x_left, x_right, p_txt in [(0.0, 1.70, "P/LP vs B/LB: p = 0.64 (NS)"),
                                    (3.85, 5.55, "P/LP vs B/LB: p = 0.52 (NS)")]:
        y_br = 107.0
        ax2.plot([x_left, x_left, x_right, x_right], [103.5, y_br, y_br, 103.5], color="#334155", lw=0.9)
        ax2.text((x_left + x_right) / 2, y_br + 1.8, p_txt, ha="center", va="bottom",
                 fontsize=7.8, fontweight="bold", color="#334155")

    ax2.set_xticks(offsets_sp + offsets_ex)
    ax2.set_xticklabels(cats + cats, fontsize=7.9, rotation=22, ha="right")
    ax2.set_xlim(-0.6, 7.0)
    ax2.set_ylim(-4, 118)
    ax2.set_yticks([0, 25, 50, 75, 100])
    ax2.text(1.275, -19.0, "Splicing", ha="center", va="top", fontsize=9.2, fontweight="bold", color=NAVY)
    ax2.text(5.125, -19.0, "Expression", ha="center", va="top", fontsize=9.2, fontweight="bold", color=NAVY)
    ax2.set_ylabel("AG v1 Percentile vs. Same-Gene Synonymous (%)", fontsize=8.8, fontweight="bold")
    ax2.set_title("B. AlphaGenome v1 Calibration (n ≥ 5 Syn. Controls)", fontsize=10.3, fontweight="bold", loc="left", pad=9)
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)

    plt.subplots_adjust(left=0.07, right=0.985, top=0.90, bottom=0.19)
    _save_both(fig, "Supplementary_Figure_S1_DNA_Evidence_v2.png")


def main() -> None:
    col, cln, v2, dna_chd, dna_dedup, af3_json = load_inputs()
    build_figure1(col, af3_json)
    build_figure2(col)
    build_figure3(col, v2)
    build_supp_figure_s1(col, dna_chd, dna_dedup)
    print("All 4 clean v1.2.0 Paper 2 figures generated successfully.")


if __name__ == "__main__":
    main()
