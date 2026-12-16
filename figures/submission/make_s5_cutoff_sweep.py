#!/usr/bin/env python3
"""S5 Fig: energy-cutoff sweep, FoldX 5.1 vs the 2x-scaled open-source machine-learning predictors (1.0-3.5 kcal/mol).

Drawn to the same PLOS specification as make_submission_figures.py, whose style, colorblind-safe
palette, specification check (Arial only, 8-12 pt, no in-image titles, no colliding labels), renderer
and deterministic TIFF/PNG encoders are imported unchanged.

Every plotted value is read from the committed record
    validation/open_backend_benchmark/results/ADR0023_uniform2x_summary.json   (threshold_sweep)
Nothing is typed here except layout.

    (A) mechanism-pattern score (n = 56; solid, filled circles) and held-out measured-destabilization
        recovery (non-1BRS, n = 23; dashed, open squares) at each uniform cutoff, plus FoldX's published
        per-term 95% prediction-interval limits (2.9 / 2.9 / 3.5 kcal/mol; "PI") at the right edge.
    (B) disruptive variants detected (of 29; solid) and non-disruptive false positives (of 27; dashed)
        with reference lines at 1.0 (exploratory), 2.5 (balanced default) and 3.0 kcal/mol (empirical
        machine-learning high-confidence bound).

Outputs:
    figures/submission/S5_Fig.tif          600 dpi, RGB, LZW
    figures/submission/S5_Fig.png          300 dpi embed copy
    figures/submission/SHA256SUMS.txt      refreshed (same rule as make_submission_figures.py)

Usage (repo root):
    python figures/submission/make_s5_cutoff_sweep.py
    python figures/submission/make_s5_cutoff_sweep.py --check
"""
import argparse
import hashlib
import json
import pathlib
import sys

HERE = pathlib.Path(__file__).resolve().parent
REPO = HERE.parents[1]
sys.path.insert(0, str(HERE))

import make_submission_figures as msf  # noqa: E402  (style, palette, spec check, renderer, encoders)
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from PIL import Image  # noqa: E402

OUT = HERE
U2X_JSON = REPO / "validation/open_backend_benchmark/results/ADR0023_uniform2x_summary.json"
NAME = "S5_Fig"
INDIGO, TEAL, CHARCOAL, SLATE = msf.INDIGO, msf.TEAL, msf.CHARCOAL, msf.SLATE
ENGINES = (("foldx51", "FoldX 5.1", INDIGO), ("mit_uniform2x", "MIT ML predictors (2×)", TEAL))
PI_KEY = "foldx_pi_2.9_2.9_3.5"
REFS = ((1.0, "Exploratory", "left"), (2.5, "Balanced\ndefault", "right"), (3.0, "ML high\nconfidence", "left"))
FORBIDDEN_TEXT = ("ADR", "AUROC", "AM39")
W_IN, H_IN = 7.2, 3.55


def frac(s):
    k, n = s.split("/")
    return int(k), int(n)


def sweep():
    u = json.loads(U2X_JSON.read_text(encoding="utf-8"))
    ts = u["threshold_sweep"]
    pts = ts["points"]
    cut = [k for k in pts if k != PI_KEY]
    xs = [float(k) for k in cut]
    assert xs == sorted(xs) and xs[0] == 1.0 and xs[-1] == 3.5, xs
    for k in cut:
        assert set(pts[k]["cutoffs_kcal_mol"].values()) == {float(k)}, k
    n23 = ts["measured_destab_set"]["non1BRS_n"]
    n_mc = u["MC_n56"]["n"]
    n_nd = u["nondisruptive_specificity_n27"]["n"]
    n_ben = u["benign_specificity"]["n14_ledger"]["n"]
    n_pos = n_mc - n_nd
    d = {"x": xs, "n_rec": n23, "n_mc": n_mc, "n_pos": n_pos, "n_nd": n_nd, "n_ben": n_ben, "pi": {}}
    for key, _, _ in ENGINES:
        rows = [pts[k][key] for k in cut]
        tp = [frac(r["sensitivity_TP_n29"]) for r in rows]
        assert {n for _, n in tp} == {n_pos}
        rec = [frac(r["measured_destab_recovery_non1BRS"]) for r in rows]
        assert {n for _, n in rec} == {n23}
        d[key] = {
            "mc": [r["MC_n56"] for r in rows],
            "rec": [r["measured_destab_recovery_non1BRS_value"] for r in rows],
            "tp": [k for k, _ in tp],
            "fp": [n_nd - r["nondisruptive_TN_n27"] for r in rows],
            "benign": [r["benign14_false_positives"] for r in rows],
        }
        pr = pts[PI_KEY][key]
        d["pi"][key] = (pr["MC_n56"], pr["measured_destab_recovery_non1BRS_value"])
    # the panel-B annotation is a claim; derive it, do not type it
    first0 = min(x for i, x in enumerate(xs)
                 if all(d[k]["benign"][j] == 0 for k, _, _ in ENGINES for j in range(i, len(xs))))
    d["benign_zero_from"] = first0
    return d


def panel_letter(fig, ax, s):
    ren = fig.canvas.get_renderer()
    fx = fig.transFigure.inverted().transform((ax.get_tightbbox(ren).x0, 0))[0]
    fig.text(fx, ax.get_position().y1 + 0.06 / H_IN, s, fontsize=11, fontweight="bold", va="bottom", ha="left")


def draw_a(ax, d):
    x_pi = 4.05
    for key, _, col in ENGINES:
        e = d[key]
        ax.plot(d["x"], e["mc"], "-", color=col, lw=1.3, marker="o", ms=4.2, zorder=3)
        ax.plot(d["x"], e["rec"], ls=(0, (4, 2)), color=col, lw=1.1, marker="s", ms=4.0, mfc="white",
                mec=col, mew=1.0, zorder=3)
    for (key, _, col), dx in zip(ENGINES, (-0.07, 0.07)):
        mc, rec = d["pi"][key]
        ax.plot([x_pi + dx], [mc], ls="none", marker="o", ms=4.2, color=col, zorder=3)
        ax.plot([x_pi + dx], [rec], ls="none", marker="s", ms=4.0, mfc="white", mec=col, mew=1.0, zorder=3)
    ax.axvline(3.775, color=SLATE, lw=0.6, zorder=0)
    ax.set_xlim(0.8, 4.3)
    ax.set_xticks(d["x"] + [x_pi], ["%.1f" % v for v in d["x"]] + ["PI"])
    ax.set_ylim(0, 1.0)
    ax.set_yticks(np.arange(0, 1.01, 0.2))
    ax.set_xlabel("Energy cutoff (kcal/mol)")
    ax.set_ylabel("Score or fraction recovered")
    eng = [Line2D([], [], color=c, lw=1.3, label=lab) for _, lab, c in ENGINES]
    leg1 = ax.legend(handles=eng, loc="upper right", bbox_to_anchor=(1.0, 1.0), handlelength=1.4)
    ax.add_artist(leg1)
    met = [Line2D([], [], color=CHARCOAL, lw=1.3, marker="o", ms=4.2, label="Mechanism score (n = %d)" % d["n_mc"]),
           Line2D([], [], color=CHARCOAL, lw=1.1, ls=(0, (4, 2)), marker="s", ms=4.0, mfc="white",
                  label="Held-out recovery (n = %d)" % d["n_rec"])]
    ax.legend(handles=met, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, handlelength=2.2,
              columnspacing=1.2, borderaxespad=0.0)


def draw_b(ax, d):
    for x, lab, ha in REFS:
        ax.axvline(x, color=SLATE, lw=0.8, ls=(0, (1, 1.5)), zorder=0)
        ax.text(x + (0.04 if ha == "left" else -0.04), d["n_pos"] + 1.8, lab, ha=ha, va="top", fontsize=8, color=CHARCOAL,
                linespacing=1.1)
    for key, _, col in ENGINES:
        e = d[key]
        ax.plot(d["x"], e["tp"], "-", color=col, lw=1.3, marker="o", ms=4.2, zorder=3)
        ax.plot(d["x"], e["fp"], ls=(0, (4, 2)), color=col, lw=1.0, marker="o", ms=3.6, mfc="white",
                mec=col, mew=0.9, alpha=0.75, zorder=3)
    # direct count labels at the balanced default (2.5 kcal/mol)
    i = d["x"].index(2.5)
    for (key, _, col), dx, dy, ha, va in zip(ENGINES, (-0.07, 0.08), (0.9, -0.9), ("right", "left"), ("bottom", "top")):
        ax.text(2.5 + dx, d[key]["tp"][i] + dy, "%d" % d[key]["tp"][i], ha=ha, va=va, fontsize=8,
                color=col, fontweight="bold")
    ax.set_xlim(0.8, 3.7)
    ax.set_xticks(d["x"], ["%.1f" % v for v in d["x"]])
    ax.set_ylim(0, d["n_pos"] + 2)
    ax.set_yticks([0, 5, 10, 15, 20, 25, d["n_pos"]])
    ax.set_xlabel("Energy cutoff (kcal/mol)")
    ax.set_ylabel("Variants (count)")
    h = [Line2D([], [], color=CHARCOAL, lw=1.3, marker="o", ms=4.2, label="Disruptive detected (of %d)" % d["n_pos"]),
         Line2D([], [], color=CHARCOAL, lw=1.0, ls=(0, (4, 2)), marker="o", ms=3.6, mfc="white", alpha=0.75,
                label="Non-disruptive FP (of %d)" % d["n_nd"])]
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2, handlelength=2.2,
              columnspacing=1.2, borderaxespad=0.0)
    ax.text(3.66, 26.8, "Benign FP 0/%d (both)\nat ≥ %.1f kcal/mol" % (d["n_ben"], d["benign_zero_from"]), ha="right",
            va="top", fontsize=8, color=CHARCOAL,
            bbox=dict(boxstyle="round,pad=0.3", facecolor="#F2F3F4", edgecolor=SLATE, linewidth=0.6))


def make():
    msf.style()
    plt.rcParams.update({"axes.edgecolor": CHARCOAL, "axes.labelcolor": CHARCOAL, "xtick.color": CHARCOAL,
                         "ytick.color": CHARCOAL, "text.color": CHARCOAL})
    d = sweep()
    fig = plt.figure(figsize=(W_IN, H_IN))
    ax_a = fig.add_axes([0.55 / W_IN, 0.95 / H_IN, 2.95 / W_IN, 2.35 / H_IN])
    ax_b = fig.add_axes([4.15 / W_IN, 0.95 / H_IN, 2.95 / W_IN, 2.35 / H_IN])
    draw_a(ax_a, d)
    draw_b(ax_b, d)
    fig.canvas.draw()
    for ax, s in ((ax_a, "A"), (ax_b, "B")):
        panel_letter(fig, ax, s)
    return fig


def build():
    fig = make()
    bad = msf.spec_violations(fig)
    bad += ["internal label or non-standard metric name in rendered text: %r" % t.get_text()
            for t in msf.texts_of(fig) if any(term in t.get_text() for term in FORBIDDEN_TEXT)]
    if bad:
        plt.close(fig)
        raise SystemExit("%s violates the figure specification:\n  " % NAME + "\n  ".join(bad))
    im = msf.render(fig, msf.TIFF_DPI)
    plt.close(fig)
    w, h = im.size
    if w % 2 or h % 2:
        even = Image.new("RGB", (w + w % 2, h + h % 2), "white")
        even.paste(im, (0, 0))
        im = even
    w_in, h_in = im.size[0] / msf.TIFF_DPI, im.size[1] / msf.TIFF_DPI
    if not (msf.W_MIN <= w_in <= msf.W_MAX and h_in <= msf.H_MAX):
        raise SystemExit("%s is %.2f x %.2f in; outside the PLOS limits" % (NAME, w_in, h_in))
    half = im.resize((im.size[0] * msf.PNG_DPI // msf.TIFF_DPI, im.size[1] * msf.PNG_DPI // msf.TIFF_DPI),
                     Image.LANCZOS)
    return {NAME + ".tif": msf.encode(im, "tif", msf.TIFF_DPI), NAME + ".png": msf.encode(half, "png", msf.PNG_DPI)}


def refresh_sha256sums():
    """Same rule as make_submission_figures.main(): every .tif/.png/.json in the folder, sorted by name."""
    lines = ["%s  %s" % (hashlib.sha256(p.read_bytes()).hexdigest(), p.name)
             for p in sorted(OUT.glob("*")) if p.suffix in (".tif", ".png", ".json")]
    (OUT / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n")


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
        print("FAIL: differ from a fresh build: %s" % ", ".join(bad) if bad else
              "PASS: %s reproduces byte for byte" % NAME)
        return 1 if bad else 0
    for fn, data in files.items():
        (OUT / fn).write_bytes(data)
        print("wrote %s (%.2f MB)" % ((OUT / fn).relative_to(REPO), len(data) / 1e6))
    refresh_sha256sums()
    return 0


if __name__ == "__main__":
    sys.exit(main())
