#!/usr/bin/env python3
"""Fig 8: open-source ML predictor parity, ISDS-v2 vs ISDS-v1, and FoldX 5.1 protein-DNA / zinc-binding evaluations.

Drawn to the same PLOS specification as make_submission_figures.py, whose style,
specification check (Arial only, 8-12 pt, no in-image titles, no colliding labels),
renderer and deterministic TIFF/PNG encoders are imported unchanged. That module
and its Fig1-Fig7 / S1-S4 outputs are not modified.

Every plotted value is read from a committed record:
    validation/open_backend_benchmark/results/ADR0023_uniform2x_summary.json   Panel A (MC, SA, specificity, AM39, benign FP)
    validation/isds_v2/results/ADR0024_evaluation_summary.json                 Panel A (P46), Panel B stats
    validation/open_backend_benchmark/results/benchmark_61_open_vs_foldx.csv   Panel B ISDS-v2 per variant
    reference_outputs/isds_v1/ISDS_v1_per_variant.csv                          Panel B ISDS-v1 and P46 labels
    validation/dna_axis_beta1/results/dna_axis_validation_metrics.json         Panel C protein-DNA rows
    validation/zn_pilot/results/ADR0022_adjudication_summary.json              Panel C holo-Zn rows
Per-variant ISDS-v2 is recomputed with the V2-Primary scorer of
validation/isds_v2/evaluate_isds_v2.py and must reproduce the committed AUROC,
Spearman rho and benign maximum before the figure is drawn.

Typed here: the palette (style), and the panel-C row layout.

Outputs:
    figures/submission/Fig8.tif            600 dpi, RGB, LZW
    figures/submission/Fig8.png            300 dpi embed copy

Usage (repo root):
    python figures/submission/make_fig8_generalizability_boundaries.py
    python figures/submission/make_fig8_generalizability_boundaries.py --check
"""
import argparse
import json
from decimal import ROUND_HALF_UP, Decimal
import pathlib
import re
import sys

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))
sys.path.insert(0, str(REPO / "validation" / "isds_v2"))

import make_submission_figures as msf  # noqa: E402  (style, spec check, renderer, encoders)
import matplotlib.pyplot as plt  # noqa: E402
import matplotlib.transforms as mtrans  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402
from sklearn.metrics import roc_auc_score  # noqa: E402

import evaluate_isds_v2 as ev2  # noqa: E402

OUT = HERE
U2X_JSON = REPO / "validation/open_backend_benchmark/results/ADR0023_uniform2x_summary.json"
ADR24_JSON = REPO / "validation/isds_v2/results/ADR0024_evaluation_summary.json"
BENCH_CSV = REPO / "validation/open_backend_benchmark/results/benchmark_61_open_vs_foldx.csv"
P46_CSV = REPO / "reference_outputs/isds_v1/ISDS_v1_per_variant.csv"
DNA_JSON = REPO / "validation/dna_axis_beta1/results/dna_axis_validation_metrics.json"
ZN_JSON = REPO / "validation/zn_pilot/results/ADR0022_adjudication_summary.json"

# Colorblind-safe palette shared with the other submission figures
INDIGO, VERMILION, TEAL = "#223354", "#C84B31", "#1F6F78"
GOLD, PLUM, CHARCOAL, SLATE = "#D99B26", "#6B4E71", "#2B2D2F", "#A8B0B5"

W_IN, H_IN = 7.4, 6.2
# Rendered text must not carry internal record names or a second metric name (the paper uses "ROC AUC").
FORBIDDEN_TEXT = ("ADR", "AUROC", "AM39")
WHITE = dict(boxstyle="square,pad=0.08", facecolor="white", edgecolor="none")


def J(p):
    return json.loads(pathlib.Path(p).read_text(encoding="utf-8"))


def d3(x):
    """Signed 3-decimal string, rounding half up from the committed 4-decimal values (0.3565 -> +0.357)."""
    q = Decimal(str(round(x, 4))).quantize(Decimal("0.001"), rounding=ROUND_HALF_UP)
    return ("+" if q >= 0 else "") + str(q)


def fmt_p(p):
    return "p = 1.00" if p >= 0.995 else "p = %.3f" % p


def panel_letter(fig, ax, s):
    """Letter at the left edge of the panel's full extent (tick labels included), above the axes top."""
    ren = fig.canvas.get_renderer()
    x0 = ax.get_tightbbox(ren).x0
    inv = fig.transFigure.inverted()
    fx = inv.transform((x0, 0))[0]
    fy = ax.get_position().y1 + 0.06 / H_IN
    fig.text(fx, fy, s, fontsize=11, fontweight="bold", va="bottom", ha="left")


# ------------------------------------------------------------------ data

def panel_a_data():
    u = J(U2X_JSON)
    a24 = J(ADR24_JSON)["methods"]
    mc, sa, sp, am = (u["MC_n56"], u["SA_foldx_matched_n79"], u["nondisruptive_specificity_n27"],
                      u["AM39_max_abs_ddg_auroc"])
    rows = [
        ("Mechanism\nscore\n(n = %d)" % mc["n"], mc["foldx51"]["value"], mc["foldx51"]["ci95_cluster"],
         mc["mit_uniform2x"]["value"], mc["mit_uniform2x"]["ci95_cluster"], mc["paired_permutation_p"]),
        ("Direction\nagree.\n(n = %d)" % sa["n_axes"], sa["foldx51"]["value"], sa["foldx51"]["ci95_exact"],
         sa["mit_uniform2x"]["value"], sa["mit_uniform2x"]["ci95_exact"], sa["paired_permutation_p"]),
        ("Specificity\n(n = %d)" % sp["n"], sp["foldx51"]["value"], sp["foldx51"]["ci95_exact"],
         sp["mit_uniform2x"]["value"], sp["mit_uniform2x"]["ci95_exact"], sp["paired_permutation_p"]),
        ("Pathogenicity\nmax |ΔΔG|\n(n = %d)" % am["n"], am["foldx51"]["value"], am["foldx51"]["ci95_cluster"],
         am["mit_uniform2x"]["value"], am["mit_uniform2x"]["ci95_cluster"], am["paired_permutation_p"]),
        ("Complex\npriority\n(n = %d)" % a24["FoldX_ISDS_v1"]["p46"]["n"], a24["FoldX_ISDS_v1"]["p46"]["auroc"], a24["FoldX_ISDS_v1"]["p46"]["ci95"],
         a24["V2-Primary"]["p46"]["auroc"], a24["V2-Primary"]["p46"]["ci95"], a24["V2-Primary"]["p46"]["perm_p_vs_foldx"]),
    ]
    ben = u["benign_specificity"]["n14_ledger"]
    benign = (ben["foldx51"]["false_positives"], ben["mit_uniform2x"]["false_positives"], ben["n"])
    return rows, benign


def panel_b_data():
    a24 = J(ADR24_JSON)["methods"]
    df = pd.read_csv(BENCH_CSV)
    plabs = ev2.infer_partner_labels(df.columns)
    oparts = sorted({m.group(1) for c in df.columns
                     for m in [re.fullmatch(r"open_ddg_binding_([a-z0-9]+(?:_\d)?)", c)] if m})
    spec = [s for s in ev2.SPECS if s.name == "V2-Primary"][0]
    df["isds_v2"] = [ev2.compute_open_composite_row(r, plabs, oparts, spec)["score"] for _, r in df.iterrows()]
    p46 = pd.read_csv(P46_CSV)[["system", "variant", "structural_ground_truth", "isds_v1"]]
    m = p46.merge(df[["system", "variant", "isds_v2"]], on=["system", "variant"], how="left")
    y = m.structural_ground_truth.astype(int).to_numpy()
    ref = a24["V2-Primary"]
    assert len(m) == ref["p46"]["n"] and y.sum() == ref["p46"]["n_pos"] and m.isds_v2.notna().all()
    assert round(roc_auc_score(y, m.isds_v2), 4) == ref["p46"]["auroc"], "ISDS-v2 P44 AUROC does not reproduce"
    assert round(roc_auc_score(y, m.isds_v1), 4) == a24["FoldX_ISDS_v1"]["p46"]["auroc"]
    assert round(spearmanr(m.isds_v2, m.isds_v1)[0], 4) == ref["p46"]["spearman_rho_vs_foldx"]
    top_b = ref["benign"]["top3_benign"][0]
    k = df[(df.system == top_b["system"]) & (df.variant == top_b["variant"])].iloc[0]
    assert round(float(k.isds_v2), 4) == ref["benign"]["max_score"]
    kin = m[(m.system == top_b["system"]) & (m.variant == top_b["variant"])]
    top_ben = (float(kin.isds_v1.iloc[0]) if len(kin) else float(k.isds_v1),
               float(k.isds_v2), len(kin) == 1, "%s %s" % (top_b["gene"].upper(), top_b["variant"]))
    stats = dict(rho=ref["p46"]["spearman_rho_vs_foldx"], auc_v2=ref["p46"]["auroc"],
                 auc_v1=a24["FoldX_ISDS_v1"]["p46"]["auroc"], p=ref["p46"]["perm_p_vs_foldx"],
                 n_ben=ref["benign"]["n_tier_bearing"], ben_ge=ref["benign"]["count_ge_0p65"])
    return m, y, top_ben, stats


def panel_c_data():
    d = J(DNA_JSON)
    prim = d["primary"]["point"]
    strata = {s["population"]: s for s in d["strata"]}
    ala, non = strata["alanine substitutions"], strata["non-alanine substitutions"]
    z = J(ZN_JSON)
    z3 = z["gates"]["Z3"]["metrics"]
    sub = z3["subcohorts"]
    pi = z["post_hoc_diagnostic"]["post_hoc_paired_variant_inference"]
    return dict(
        n_dna=d["primary"]["n_variants"],
        contact=prim["auroc_contact_count"], foldx_dna=prim["auroc"], dauc=prim["dauroc_vs_contact_count"],
        dauc_ci=d["primary"]["G6"]["dauroc_ci95"],
        non=(non["n_variants"], non["auroc"], non["rho"]), ala=(ala["n_variants"], ala["auroc"], ala["rho"]),
        zn_rows=[
            ("Domainome C2H2 (n = %d)" % sub["arm2a_domainome_c2h2"]["n"],
             sub["arm2a_domainome_c2h2"]["auroc_stripped_apo"], sub["arm2a_domainome_c2h2"]["auroc_holo"],
             pi["arm2a_c2h2_n30"]["delta_auroc_perm_p_two_sided"]),
            ("Crystal 2OCJ p53 (n = %d)" % sub["arm2b_crystal_2ocj"]["n"],
             sub["arm2b_crystal_2ocj"]["auroc_stripped_apo"], sub["arm2b_crystal_2ocj"]["auroc_holo"], None),
            ("Pooled experimental (n = %d)" % z3["n_total"],
             z3["auroc_stripped_apo"], z3["auroc_holo"], pi["pooled_all_n58"]["delta_auroc_perm_p_two_sided"]),
        ],
        n_zn=z3["n_total"],
    )


# ------------------------------------------------------------------ drawing

def draw_a(ax, rows, benign):
    x = np.arange(len(rows))
    w = 0.36
    for i, (lab, v1, c1, v2, c2, p) in enumerate(rows):
        for dx, v, c, col in ((-w / 2, v1, c1, INDIGO), (w / 2, v2, c2, TEAL)):
            ax.bar(i + dx, v, width=w, color=col, edgecolor="none", zorder=2)
            ax.errorbar(i + dx, v, yerr=[[v - c[0]], [c[1] - v]], fmt="none", ecolor=CHARCOAL,
                        elinewidth=0.8, capsize=2, capthick=0.8, zorder=3)
            ax.text(i + dx, 0.04, "%.3f" % v, rotation=90, ha="center", va="bottom", color="white",
                    fontsize=8, zorder=4)
        top = max(c1[1], c2[1])
        ax.text(i, top + 0.035, fmt_p(p), ha="center", va="bottom", fontsize=8, color=CHARCOAL)
    ax.set_xticks(x, [r[0] for r in rows])
    ax.set_xlim(-0.6, len(rows) - 0.4)
    ax.set_ylim(0, 1.34)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.set_ylabel("Value (95% CI)")
    ax.tick_params(axis="x", length=0)
    handles = [Patch(color=INDIGO, label="FoldX 5.1"), Patch(color=TEAL, label="MIT ML predictors (2×)")]
    ax.legend(handles=handles, loc="upper left", ncol=1, handlelength=1.2, borderaxespad=0.2)
    fx, op, n = benign
    lab = "Benign FP: %d/%d (both)" % (fx, n) if fx == op else "Benign FP: %d/%d vs %d/%d" % (fx, n, op, n)
    ax.text(0.985, 0.975, lab, transform=ax.transAxes, ha="right", va="top", fontsize=8, color=CHARCOAL,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#F2F3F4", edgecolor=SLATE, linewidth=0.6))


def draw_b(ax, m, y, top_ben, st):
    ax.plot([0, 1], [0, 1], ls=(0, (4, 2)), color=CHARCOAL, lw=0.8, zorder=1)
    ax.axhline(0.65, ls=(0, (1, 1.5)), color=SLATE, lw=0.9, zorder=1)
    neg, pos = m[y == 0], m[y == 1]
    ax.scatter(neg.isds_v1, neg.isds_v2, s=16, facecolors="white", edgecolors=INDIGO, linewidths=0.9, zorder=3)
    ax.scatter(pos.isds_v1, pos.isds_v2, s=16, color=VERMILION, edgecolors="none", zorder=4)
    kx, ky, in_p44, blab = top_ben
    if not in_p44:
        ax.scatter([kx], [ky], s=16, facecolors="white", edgecolors=INDIGO, linewidths=0.9, zorder=3)
    ax.scatter([kx], [ky], s=48, facecolors="none", edgecolors=CHARCOAL, linewidths=0.8, zorder=5)
    ax.annotate("%s (%.3f)" % (blab, ky), xy=(kx, ky), xytext=(0.985, 0.415), fontsize=8,
                color=CHARCOAL, ha="right", va="center",
                arrowprops=dict(arrowstyle="-", color=CHARCOAL, lw=0.6, shrinkA=1, shrinkB=3))
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xticks(np.arange(0, 1.01, 0.2))
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.set_xlabel("ISDS-v1 (FoldX 5.1)")
    ax.set_ylabel("ISDS-v2 (MIT ML predictors)")
    handles = [Line2D([], [], ls="none", marker="o", ms=4.5, color=VERMILION, label="Disruptive (n = %d)" % int(y.sum())),
               Line2D([], [], ls="none", marker="o", ms=4.5, mfc="white", mec=INDIGO, mew=0.9,
                      label="Non-disruptive (n = %d)" % int((y == 0).sum())),
               Line2D([], [], ls=(0, (4, 2)), color=CHARCOAL, lw=0.8, label="1:1"),
               Line2D([], [], ls=(0, (1, 1.5)), color=SLATE, lw=0.9,
                      label="Benign ref. (0.65; %d/%d ≥)" % (st["ben_ge"], st["n_ben"]))]
    # compact frame anchored just past the (absent) right spine so no data point is hidden
    ax.legend(handles=handles, loc="lower right", bbox_to_anchor=(1.045, 0.0), frameon=True, edgecolor=SLATE,
              handlelength=1.0, handletextpad=0.35, labelspacing=0.2, borderpad=0.25,
              borderaxespad=0.0).get_frame().set_linewidth(0.6)
    ax.text(0.03, 0.97, "ρ = %.3f\nROC AUC %.3f vs %.3f\np = %.3f" % (st["rho"], st["auc_v2"], st["auc_v1"], st["p"]),
            transform=ax.transAxes, ha="left", va="top", fontsize=8, color=CHARCOAL, linespacing=1.25,
            bbox=dict(boxstyle="square,pad=0.35", facecolor="white", edgecolor=SLATE, linewidth=0.6))


def draw_c(ax, c):
    # row layout (data y): headers, rows, divider
    Y = dict(h1=6.7, r1=5.9, r2=4.75, div=3.85, h2=3.35, r3=2.55, r4=1.55, r5=0.55)
    ax.axvline(0.5, ls=(0, (4, 2)), color=SLATE, lw=0.9, zorder=0)
    ax.axhline(Y["div"], color=SLATE, lw=0.6, zorder=0)
    ms = 6.0

    def dumbbell(y, x0, x1, c1, m1, arrow=True):
        if arrow:
            ax.annotate("", xy=(x1, y), xytext=(x0, y),
                        arrowprops=dict(arrowstyle="-|>", color=CHARCOAL, lw=0.9, mutation_scale=7,
                                        shrinkA=3.5, shrinkB=3.5), zorder=2)
        ax.plot([x0], [y], ls="none", marker="o", ms=ms, color=SLATE, zorder=3)
        ax.plot([x1], [y], ls="none", marker=m1, ms=ms, color=c1, mec=CHARCOAL if c1 == GOLD else c1, mew=0.7, zorder=4)

    ax.text(0.405, Y["h1"], "FoldX 5.1: protein–DNA binding (n = %d; contact geometry default)" % c["n_dna"],
            ha="left", va="center", fontsize=8.5, fontweight="bold", color=CHARCOAL, bbox=WHITE)
    dumbbell(Y["r1"], c["contact"], c["foldx_dna"], PLUM, "o", arrow=False)
    lo, hi = c["dauc_ci"]
    ns = "NS" if lo <= 0 <= hi else ""
    ax.text(max(c["contact"], c["foldx_dna"]) + 0.014, Y["r1"], "Δ = %s, %s" % (d3(c["dauc"]), ns),
            ha="left", va="center", fontsize=8, color=CHARCOAL)
    (nn, an, rn), (na, aa, ra) = c["non"], c["ala"]
    ax.plot([an, aa], [Y["r2"]] * 2, color=SLATE, lw=0.9, zorder=2)
    ax.plot([an], [Y["r2"]], ls="none", marker="o", ms=ms, mfc="white", mec=PLUM, mew=1.2, zorder=3)
    ax.plot([aa], [Y["r2"]], ls="none", marker="o", ms=ms, color=PLUM, zorder=4)
    ax.text(an - 0.012, Y["r2"] - 0.5, "Non-Ala missense (n = %d, ρ = %.3f)" % (nn, rn), ha="left", va="center",
            fontsize=8, color=CHARCOAL, bbox=WHITE)
    ax.text(aa + 0.014, Y["r2"], "Ala scans (n = %d, ρ = %.3f)" % (na, ra), ha="left", va="center",
            fontsize=8, color=CHARCOAL)

    ax.text(0.405, Y["h2"], "FoldX 5.1: zinc-binding proteins, Zn(II) (n = %d; opt-in directional)" % c["n_zn"],
            ha="left", va="center", fontsize=8.5, fontweight="bold", color=CHARCOAL, bbox=WHITE)
    for key, (lab, apo, holo, p) in zip(("r3", "r4", "r5"), c["zn_rows"]):
        dumbbell(Y[key], apo, holo, GOLD, "o")
        txt = d3(holo - apo) + (", p = %.3f*" % p if p is not None else "")
        ax.text(holo + 0.014, Y[key], txt, ha="left", va="center", fontsize=8, color=CHARCOAL)

    ax.set_yticks([Y["r1"], Y["r2"], Y["r3"], Y["r4"], Y["r5"]],
                  ["All variants (n = %d)" % c["n_dna"], "FoldX by class",
                   c["zn_rows"][0][0], c["zn_rows"][1][0], c["zn_rows"][2][0]])
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.1, 7.2)
    ax.set_xlim(0.40, 1.00)
    ax.set_xticks(np.arange(0.4, 1.001, 0.1))
    ax.set_xlabel("ROC AUC")
    ax.spines["left"].set_visible(False)
    handles = [Line2D([], [], ls="none", marker="o", ms=5, color=SLATE, label="Baseline (DNA contacts; Zn removed)"),
               Line2D([], [], ls="none", marker="o", ms=5, mfc="white", mec=PLUM, mew=1.2, label="FoldX DNA (non-Ala)"),
               Line2D([], [], ls="none", marker="o", ms=5, color=PLUM, label="FoldX DNA (all / Ala)"),
               Line2D([], [], ls="none", marker="o", ms=5, color=GOLD, mec=CHARCOAL, mew=0.7, label="FoldX + Zn(II)"),
               Line2D([], [], ls=(0, (4, 2)), color=SLATE, lw=0.9, label="Chance (0.50)")]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(-0.36, -0.2), ncol=3, handlelength=1.4,
              columnspacing=1.1, borderaxespad=0.0)
    ax.text(1.0, -0.37, "* post hoc variant-level paired permutation p", transform=ax.transAxes,
            ha="right", va="top", fontsize=8, color=CHARCOAL)


def make():
    msf.style()
    plt.rcParams.update({"axes.edgecolor": CHARCOAL, "axes.labelcolor": CHARCOAL, "xtick.color": CHARCOAL,
                         "ytick.color": CHARCOAL, "text.color": CHARCOAL})
    fig = plt.figure(figsize=(W_IN, H_IN))
    ax_a = fig.add_axes([0.62 / W_IN, 3.72 / H_IN, 3.45 / W_IN, 2.3 / H_IN])
    ax_b = fig.add_axes([4.88 / W_IN, 3.72 / H_IN, 2.3 / W_IN, 2.3 / H_IN])
    ax_c = fig.add_axes([2.1 / W_IN, 0.95 / H_IN, 5.08 / W_IN, 2.15 / H_IN])
    rows, benign = panel_a_data()
    draw_a(ax_a, rows, benign)
    draw_b(ax_b, *panel_b_data())
    draw_c(ax_c, panel_c_data())
    fig.canvas.draw()
    for ax, s in ((ax_a, "A"), (ax_b, "B"), (ax_c, "C")):
        panel_letter(fig, ax, s)
    return fig


def build():
    fig = make()
    bad = msf.spec_violations(fig)
    bad += ["internal label or non-standard metric name in rendered text: %r" % t.get_text()
            for t in msf.texts_of(fig) if any(term in t.get_text() for term in FORBIDDEN_TEXT)]
    if bad:
        plt.close(fig)
        raise SystemExit("Fig8 violates the figure specification:\n  " + "\n  ".join(bad))
    im = msf.render(fig, msf.TIFF_DPI)
    plt.close(fig)
    from PIL import Image
    w, h = im.size
    if w % 2 or h % 2:
        even = Image.new("RGB", (w + w % 2, h + h % 2), "white")
        even.paste(im, (0, 0))
        im = even
    w_in, h_in = im.size[0] / msf.TIFF_DPI, im.size[1] / msf.TIFF_DPI
    if not (msf.W_MIN <= w_in <= msf.W_MAX and h_in <= msf.H_MAX):
        raise SystemExit("Fig8 is %.2f x %.2f in; outside the PLOS limits" % (w_in, h_in))
    half = im.resize((im.size[0] * msf.PNG_DPI // msf.TIFF_DPI, im.size[1] * msf.PNG_DPI // msf.TIFF_DPI),
                     Image.LANCZOS)
    png = msf.encode(half, "png", msf.PNG_DPI)
    return {"Fig8.tif": msf.encode(im, "tif", msf.TIFF_DPI), "Fig8.png": png}


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--check", action="store_true", help="rebuild in memory and compare bytes; write nothing")
    args = ap.parse_args()
    files = build()
    if args.check:
        bad = [fn for fn, data in files.items() if not (OUT / fn).exists() or (OUT / fn).read_bytes() != data]
        if bad and not msf.ARIAL_AVAILABLE:
            print("SKIP: byte comparison needs Arial; spec checks passed.")
            return 0
        print("FAIL: differ from a fresh build: %s" % ", ".join(bad) if bad else "PASS: Fig8 reproduces byte for byte")
        return 1 if bad else 0
    for fn, data in files.items():
        (OUT / fn).write_bytes(data)
        print("wrote %s (%.2f MB)" % ((OUT / fn).relative_to(REPO), len(data) / 1e6))
    return 0


if __name__ == "__main__":
    sys.exit(main())
