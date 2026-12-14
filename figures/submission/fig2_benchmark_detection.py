#!/usr/bin/env python3
"""Fig 2: the benchmark populations, and what scoring the assembled complex adds.

WHY THIS EXISTS
---------------
v11 rebuilt Fig 2 around two reviewer comments. The populations comment asked
for one cohort that every claim nests inside: the benchmark is now the 56
graded variants (the five candidates no gradeable expectation could be defined
for are named once, in Methods), and with clinical labels classified by the v11 rule (ClinVar expert panel where one exists, otherwise Franklin)
the pathogenicity comparison is the labelled part of the prioritization
population, so the populations nest (56 > 46 > 39). Panel A draws that.

The detection comment asked for a figure in place of a paragraph of counts.
Panels B-D carry them:
  B  True positives (TP) and false positives (FP) by curated class at
     2.5 kcal/mol, split by the first disruption type that fires (isolated-
     subunit stability, assembled-complex stability, partner binding) in the
     colorblind-safe submission palette;
  C  two clean line plots of TP (of 29) and FP (of 27) across all five cutoffs,
     comparing isolated-subunit stability alone against all 3 disruption types
     combined;
  D  TP, attribution to the expected disruption type, and FP when disruption
     types are removed from the analysis (COMAVI's own energies, recounted; a
     comparison of designs, not of the published tools).

Every count is read from the committed records and the panels are asserted to
agree with each other and with the threshold sweep, so the figure cannot drift
from the text that cites it.
"""
import json
import pathlib
import sys

import matplotlib.pyplot as plt
import matplotlib.transforms as mtrans
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch, Patch

REPO = pathlib.Path(__file__).resolve().parents[2]
RO = REPO / "reference_outputs"
sys.path.insert(0, str(REPO / "scripts"))
import benchmark_population as bp  # noqa: E402

SILENT = "structurally_silent"
SINGLE_CHAIN = "brca1_brct"
CLASSES = [("Fold", ("fold_mechanism",)),
           ("Interface", ("ppi_destab_mechanism", "ppi_stab_mechanism")),
           ("Mixed", ("mixed_structural",))]
AXES = ("isolated_subunit", "assembled_stability", "binding_only")
TAGS = ["t10", "t15", "t20", "t25", "tSAP"]


def J(name):
    return json.loads((RO / name).read_text())


def numbers():
    """Every count in the figure, from the committed records, cross-checked."""
    can = pd.read_csv(RO / "scored_61var_canonical.csv", low_memory=False)
    b = bp.benchmark(can)
    silent = b.expected_mech_class == SILENT
    single = b.system == SINGLE_CHAIN
    cx, br = b[~single], b[single]
    pv = pd.read_csv(RO / "isds_v1" / "ISDS_v1_per_variant.csv")
    am = pd.read_csv(RO / "isds_v1" / "ISDS_v1_alphamissense_common_set.csv")
    dva = J("COMAVI_detection_vs_attribution.json")
    sweep = {r["threshold_tag"]: r for r in J("COMAVI_threshold_sweep.json")["rows"]}

    N = dict(n=len(b), systems=int(b.system.nunique()),
             mech=int((~silent).sum()), nondis=int(silent.sum()),
             cx=len(cx), cx_systems=int(cx.system.nunique()),
             cx_mech=int((cx.expected_mech_class != SILENT).sum()),
             cx_nondis=int((cx.expected_mech_class == SILENT).sum()),
             br=len(br), br_mech=int((br.expected_mech_class != SILENT).sum()),
             br_nondis=int((br.expected_mech_class == SILENT).sum()),
             am=len(am), am_path=int((am.clinical_y == 1).sum()),
             am_benign=int((am.clinical_y == 0).sum()))
    cx_keys = set(zip(cx.system, cx.variant))
    am_keys = set(zip(am.system, am.variant))
    not_compared = cx[[k not in am_keys for k in zip(cx.system, cx.variant)]]
    N["not_compared"] = len(not_compared)
    N["not_compared_labels"] = not_compared.phenotype.value_counts().to_dict()

    # The nesting the panel draws, and the records the text reads.
    assert N["n"] == bp.N_BENCHMARK == sweep["t25"]["whole_variant_n"]
    assert N["cx"] + N["br"] == N["n"] and N["cx_mech"] + N["br_mech"] == N["mech"]
    assert N["cx"] == len(pv) and N["cx_mech"] == int(pv.structural_ground_truth.astype(bool).sum())
    assert am_keys <= cx_keys, "the pathogenicity comparison must nest in the prioritization population"
    assert N["am"] + N["not_compared"] == N["cx"]
    assert set(N["not_compared_labels"]) <= {"vus", "unclassified"}, N["not_compared_labels"]
    assert N["mech"] == dva["detection"]["n"] and N["nondis"] == dva["correct_rejection"]["n"]

    pc = dva["per_class"]
    cls = []
    for label, members in CLASSES:
        n = sum(pc[m]["n"] for m in members if m in pc)
        split = {a: sum(pc[m]["first_firing_axis"][a] for m in members if m in pc) for a in AXES}
        assert sum(split.values()) == sum(pc[m]["detection"] for m in members if m in pc)
        cls.append((label, n, split))
    nd_split = pc[SILENT]["first_firing_axis"]
    assert sum(n for _, n, _ in cls) == N["mech"]
    assert sum(sum(s.values()) for _, _, s in cls) == dva["detection"]["k"]
    assert sum(nd_split.values()) == N["nondis"] - dva["correct_rejection"]["k"]
    assert sweep["t25"]["detection_first_axis"] == {a: sum(s[a] for _, _, s in cls) for a in AXES}
    N["classes"], N["nd_split"] = cls, nd_split
    N["sweep"] = [(sweep[t]["detection_first_axis"], sweep[t]["false_calls_first_axis"]) for t in TAGS]
    N["sweep_lines"] = {
        "tp_all": [sweep[t]["detection_k"] for t in TAGS],
        "tp_iso": [sweep[t]["detection_isolated_k"] for t in TAGS],
        "fp_all": [sweep[t]["correct_rejection_n"] - sweep[t]["correct_rejection_k"] for t in TAGS],
        "fp_iso": [sweep[t]["correct_rejection_n"] - sweep[t]["correct_rejection_isolated_k"] for t in TAGS],
    }
    for i, t in enumerate(TAGS):
        assert N["sweep_lines"]["tp_all"][i] == sum(sweep[t]["detection_first_axis"].values())
        assert N["sweep_lines"]["tp_iso"][i] == sweep[t]["detection_first_axis"]["isolated_subunit"]
        assert N["sweep_lines"]["fp_all"][i] == sum(sweep[t]["false_calls_first_axis"].values())
        assert N["sweep_lines"]["fp_iso"][i] == sweep[t]["false_calls_first_axis"]["isolated_subunit"]
    N["designs"] = dva["axis_designs"]
    assert N["designs"]["all_three"]["detection"] == dva["detection"]["k"]
    return N


def _box(ax, cx, cy, w, lines, ink, step_in, lw=0.85, fc="white"):
    """A rounded box sized to its lines; `step_in` is the line pitch in inches."""
    h_ax = ax.get_position().height * ax.figure.get_figheight()
    step = step_in / h_ax
    h = step * (len(lines) + 0.55)
    ax.add_patch(FancyBboxPatch((cx - w / 2, cy - h / 2), w, h,
                                boxstyle="round,pad=0,rounding_size=0.015",
                                fc=fc, ec=ink, lw=lw, zorder=2))
    y0 = cy + (len(lines) - 1) * step / 2
    for i, (txt, size, weight, colour) in enumerate(lines):
        ax.text(cx, y0 - i * step, txt, ha="center", va="center", fontsize=size,
                fontweight=weight, color=colour, zorder=3)
    return h


def _arrow(ax, a, b, colour, lw=0.85, ls="solid"):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=7, lw=lw,
                                 color=colour, linestyle=ls, shrinkA=0, shrinkB=0, zorder=1))


def panel_a(ax, N, C):
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    step = 0.148
    X0, X1, X2 = 0.125, 0.465, 0.825
    W0, W1, W2 = 0.215, 0.245, 0.22
    TOP, BOT, MID = 0.74, 0.25, 0.495
    h0 = _box(ax, X0, MID, W0, [("%d variants" % N["n"], 9.5, "bold", C["INK"]),
                                 ("%d protein targets" % N["systems"], 8, "normal", C["INK"]),
                                 ("%d mechanisms" % N["mech"], 8, "normal", C["STRUCT"]),
                                 ("%d non-disruptive" % N["nondis"], 8, "normal", C["INDIGO"])],
              C["INK"], step, lw=0.95)
    h1 = _box(ax, X1, TOP, W1, [("%d variants" % N["cx"], 9.5, "bold", C["INK"]),
                                 ("%d multi-chain complexes" % N["cx_systems"], 8, "normal", C["INK"]),
                                 ("%d mechanisms" % N["cx_mech"], 8, "normal", C["STRUCT"]),
                                 ("%d non-disruptive" % N["cx_nondis"], 8, "normal", C["INDIGO"])],
              C["INK"], step)
    h2 = _box(ax, X1, BOT, W1, [("%d variants" % N["br"], 9.5, "bold", C["INK"]),
                                 ("BRCA1 BRCT, single chain", 8, "normal", C["INK"]),
                                 ("%d mechanisms" % N["br_mech"], 8, "normal", C["STRUCT"]),
                                 ("%d non-disruptive" % N["br_nondis"], 8, "normal", C["INDIGO"])],
              C["INK"], step)
    h3 = _box(ax, X2, TOP, W2, [("%d variants" % N["am"], 9.5, "bold", C["INK"]),
                                 ("Clinically classified", 8, "normal", C["INK"]),
                                 ("%d pathogenic" % N["am_path"], 8, "normal", C["STRUCT"]),
                                 ("%d benign" % N["am_benign"], 8, "normal", C["INDIGO"])],
              C["INK"], step)
    for x, y, h, txt in [(X0, MID, h0, "Benchmark: all graded"),
                         (X1, TOP, h1, "Prioritization population"),
                         (X1, BOT, h2, "Graded; no partner, no tier"),
                         (X2, TOP, h3, "Pathogenicity comparison")]:
        ax.text(x, y - h / 2 - 0.06, txt, ha="center", va="center", fontsize=8,
                style="italic", color=C["INK"])
    _arrow(ax, (X0 + W0 / 2, MID), (X1 - W1 / 2, TOP), C["INK"])
    _arrow(ax, (X0 + W0 / 2, MID), (X1 - W1 / 2, BOT), C["INK"])
    _arrow(ax, (X1 + W1 / 2, TOP), (X2 - W2 / 2, TOP), C["INK"])
    lab = N["not_compared_labels"]
    ax.text(X2 - W2 / 2, BOT + 0.02,
            "%d variants in complexes without a\npathogenic or benign classification\n"
            "(%d uncertain significance, %d unclassified)\nare not compared"
            % (N["not_compared"], lab.get("vus", 0), lab.get("unclassified", 0)),
            ha="left", va="center", fontsize=8, color=C["INK"], linespacing=1.35)


def panel_b(ax, N, C):
    rows = [(lab, n, split, False) for lab, n, split in N["classes"]]
    rows.append(("Non-disruptive", N["nondis"], N["nd_split"], True))
    ys = [3.5, 2.5, 1.5, 0.1]
    colours = [C["MONO"], C["FOLD"], C["BIND"]]
    for (lab, n, split, nd), y in zip(rows, ys):
        left = 0
        for a, col in zip(AXES, colours):
            if split[a]:
                ax.barh(y, split[a], left=left, height=0.60, color=col, lw=0)
            left += split[a]
        ax.barh(y, n - left, left=left, height=0.60,
                color=C["SLATE"], alpha=0.45 if not nd else 0.75, lw=0,
                hatch="////" if nd else None, edgecolor="white" if nd else None)
        label_txt = ("%d FP" % left) if nd else ("%d/%d TP" % (left, n))
        ax.text(n + 0.7, y, label_txt, va="center", ha="left", fontsize=8, color=C["INK"])
    ax.set_yticks(ys, ["%s (%d)" % (lab, n) for lab, n, _, _ in rows])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 38)
    ax.set_ylim(-0.55, 4.1)
    ax.set_xticks([0, 10, 20, 30])
    ax.set_xlabel("Variants at 2.5 kcal/mol")
    ax.spines["left"].set_visible(False)


def panel_c(ax_tp, ax_fp, N, C, xlab):
    x = np.arange(5)
    lines = N["sweep_lines"]
    # Reference line at 2.5 kcal/mol (index 3)
    for ax in (ax_tp, ax_fp):
        ax.axvline(3, color=C["SLATE"], lw=0.8, ls=(0, (3, 2)), zorder=0)

    # Top subplot: True positives (TP) out of 29
    ax_tp.plot(x, lines["tp_all"], color=C["FOLD"], ls="-", marker="o", ms=4.0,
               mfc=C["FOLD"], mec=C["FOLD"], lw=1.35, label="All 3 disruption types", zorder=3)
    ax_tp.plot(x, lines["tp_iso"], color=C["MONO"], ls=(0, (3.5, 2)), marker="s", ms=3.8,
               mfc="white", mec=C["MONO"], mew=1.0, lw=1.3, label="Isolated-subunit only", zorder=3)
    for xi, ya, yi in zip(x, lines["tp_all"], lines["tp_iso"]):
        ax_tp.text(xi, ya + 1.4, "%d" % ya, ha="center", va="bottom", fontsize=8, color=C["FOLD"])
        ax_tp.text(xi, yi - 1.6, "%d" % yi, ha="center", va="top", fontsize=8, color=C["MONO"])
    ax_tp.set_ylim(0, N["mech"] + 4)
    ax_tp.set_yticks([0, 10, 20, N["mech"]])
    ax_tp.set_xlim(-0.35, 4.35)
    ax_tp.set_xticks(x, [])
    ax_tp.tick_params(axis="x", length=2.5)
    ax_tp.set_ylabel("True positives\n(TP, of %d)" % N["mech"])

    # Bottom subplot: False positives (FP) out of 27
    ax_fp.plot(x, lines["fp_all"], color=C["FOLD"], ls="-", marker="o", ms=4.0,
               mfc=C["FOLD"], mec=C["FOLD"], lw=1.35, zorder=3)
    ax_fp.plot(x, lines["fp_iso"], color=C["MONO"], ls=(0, (3.5, 2)), marker="s", ms=3.8,
               mfc="white", mec=C["MONO"], mew=1.0, lw=1.3, zorder=3)
    for xi, ya, yi in zip(x, lines["fp_all"], lines["fp_iso"]):
        ax_fp.text(xi, ya + 1.3, "%d" % ya, ha="center", va="bottom", fontsize=8, color=C["FOLD"])
        dy = -1.6 if (ya - yi) >= 2 else -2.2
        ax_fp.text(xi, yi + dy, "%d" % yi, ha="center", va="top", fontsize=8, color=C["MONO"])
    ax_fp.set_ylim(-4, 22)
    ax_fp.set_yticks([0, 5, 10, 15, 20])
    ax_fp.set_xlim(-0.35, 4.35)
    ax_fp.set_xticks(x, list(xlab[:-1]) + [xlab[-1].replace("/3.5", "/\n3.5")])
    ax_fp.set_xlabel("Energy threshold (kcal/mol)")
    ax_fp.set_ylabel("False positives\n(FP, of %d)" % N["nondis"])

    return [
        Line2D([], [], color=C["FOLD"], ls="-", lw=1.35, marker="o", ms=4.0,
               mfc=C["FOLD"], mec=C["FOLD"], label="All 3 disruption types"),
        Line2D([], [], color=C["MONO"], ls=(0, (3.5, 2)), lw=1.3, marker="s", ms=3.8,
               mfc="white", mec=C["MONO"], mew=1.0, label="Isolated-subunit stability alone"),
    ]


def panel_d(ax, N, C):
    order = [("isolated_subunit", "Isolated-subunit\nstability"),
             ("isolated_subunit_and_binding", "Isolated +\npartner binding"),
             ("isolated_subunit_and_assembled_stability", "Isolated + assembled-\ncomplex stability"),
             ("all_three", "All 3 disruption types\n(COMAVI)")]
    bars = [("detection", C["FOLD"], None, "True positives (TP, of %d)" % N["mech"]),
            ("attribution", C["MONO"], None, "Expected disruption type (of %d)" % N["mech"]),
            ("false_calls", C["SLATE"], None, "False positives (FP, of %d)" % N["nondis"])]
    for j, (key, _lab) in enumerate(order):
        d = N["designs"][key]
        for k, (field, col, hatch, _) in enumerate(bars):
            y = (3 - j) * 1.15 + (1 - k) * 0.28
            ax.barh(y, d[field], height=0.25, color=col, hatch=hatch,
                    edgecolor=C["INK"] if hatch else col, lw=0.5 if hatch else 0)
            ax.text(d[field] + 0.45, y, "%d" % d[field], va="center", ha="left", fontsize=8, color=C["INK"])
    ax.set_yticks([3 * 1.15, 2 * 1.15, 1 * 1.15, 0.0], [lab for _, lab in order])
    ax.tick_params(axis="y", length=0)
    ax.set_xlim(0, 25)
    ax.set_ylim(-0.6, 4.05)
    ax.set_xticks([0, 5, 10, 15, 20, 25])
    ax.set_xlabel("Variants at 2.5 kcal/mol")
    ax.spines["left"].set_visible(False)
    return [Patch(fc=col, ec=col, lw=0, label=lab) for _, col, _, lab in bars]


def fig2(style, letter, FULL, C, xlab):
    N = numbers()
    style()
    fig = plt.figure(figsize=(FULL, 7.85))

    # Top row: Panel A (nested cohort schematic), cleanly separated from Panels B-D
    ax_a = fig.add_axes([0.0, 0.745, 1.0, 0.25])
    # Subtle full-width divider line separating schematic (Panel A) from empirical results (Panels B-D)
    div = Line2D([0.01, 0.99], [0.722, 0.722], transform=fig.transFigure,
                 color=C["SLATE"], lw=0.9, ls="-")
    fig.add_artist(div)

    # Middle row: Panel B (left) and Panel C (right: stacked TP & FP line plots)
    ax_b = fig.add_axes([0.165, 0.400, 0.305, 0.275])
    ax_c_tp = fig.add_axes([0.625, 0.552, 0.355, 0.123])
    ax_c_fp = fig.add_axes([0.625, 0.400, 0.355, 0.123])

    # Bottom row: Panel D (disruption-type design comparison) with right-side legend
    ax_d = fig.add_axes([0.235, 0.045, 0.455, 0.210])

    panel_a(ax_a, N, C)
    panel_b(ax_b, N, C)
    c_handles = panel_c(ax_c_tp, ax_c_fp, N, C, xlab)
    d_handles = panel_d(ax_d, N, C)

    letter(ax_a, "A", dx=0.0, dy=-0.18)
    letter(ax_b, "B", dx=-1.04, dy=0.09)
    letter(ax_c_tp, "C", dx=-0.82, dy=0.09)
    letter(ax_d, "D", dx=-1.48, dy=0.04)

    # Legend for Panel B placed neatly underneath Panel B
    b_handles = [
        Patch(fc=C["MONO"], label="Isolated-subunit stability"),
        Patch(fc=C["FOLD"], label="Assembled-complex stability"),
        Patch(fc=C["BIND"], label="Partner binding"),
        Patch(fc=C["SLATE"], alpha=0.45, label="Missed TP"),
        Patch(fc=C["SLATE"], alpha=0.75, hatch="////", ec="white", label="Correctly rejected"),
    ]
    fig.legend(handles=b_handles, loc="upper left", bbox_to_anchor=(0.01, 0.352),
               ncol=3, frameon=False, handlelength=1.2, columnspacing=0.9,
               handletextpad=0.35, fontsize=8)

    # Legend for Panel C placed neatly above Panel C (inside whitespace below divider)
    fig.legend(handles=c_handles, loc="lower left", bbox_to_anchor=(0.545, 0.683),
               ncol=2, frameon=False, handlelength=2.4, columnspacing=0.8,
               handletextpad=0.35, fontsize=8)

    # Legend for Panel D placed neatly to the right of Panel D
    fig.legend(handles=d_handles, loc="center left", bbox_to_anchor=(0.705, 0.152),
               ncol=1, frameon=True, facecolor="white", edgecolor=C["INK"],
               framealpha=1.0, handlelength=1.2, borderpad=0.4,
               handletextpad=0.4, fontsize=8)
    return fig, N
