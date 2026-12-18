# -*- coding: utf-8 -*-
"""Build S4 Text (S4_Text.docx, stdlib only) from committed records in this repository.

Tracked source for the v13.3 submission's S4 Text. The output is cloned from the
v12.3 S1 Text template committed at docs/manuscript/si/templates/S1_Text_v12.3_template.docx.

Usage (repo root):
    python docs/manuscript/si/S4_Text_builder.py                       # -> build/si/S4_Text.docx
    python docs/manuscript/si/S4_Text_builder.py --out PATH
    python docs/manuscript/si/S4_Text_builder.py --compare PATH/TO/S4_Text.docx   # byte-for-byte check
    python docs/manuscript/si/S4_Text_builder.py --approved-text PATH/TO/v13_text.py   # optional cross-check

Every package part except word/document.xml is copied byte for byte from S1_Text.docx, and every paragraph,
heading, caption, table and reference reuses the exact pPr/rPr/tblPr XML of S1_Text.docx.

Every number is read from a committed record in the comavi repository (main, release v1.2.0):
  validation/open_backend_benchmark/results/ADR0023_uniform2x_summary.json     Section 1, 2 (Tables A, B, C, D;
                                                                               ablation and disagreements)
  validation/open_backend_benchmark/results/calibration_63_open_vs_foldx.csv   Section 1 (prediction-interval bound)
  src/comavi/backends/stab_ddg.py                                              Section 2 (Table D, pinned checkpoints)
  src/comavi/multimer/pipeline.py                                              Section 1 (cutoff presets)
  CITATION.cff, README.md                                                      Section 2 (Table D, Zenodo DOIs)
  validation/isds_v2/results/ADR0024_evaluation_summary.json                   Section 3 (Table E)
  validation/isds_v2/results/2ocj_monomer_isds_v2.csv                          Sections 1, 3 (PI bound, sign folding)
  validation/dna_axis_beta1/results/dna_axis_validation_metrics.json           Section 4
  validation/dna_axis_beta1/results/DNA_AXIS_BETA1_ADJUDICATION.json           Section 4 (flag scope)
  validation/zn_pilot/results/ADR0022_adjudication_summary.json                Section 5 (Table F, technical checks)
  validation/zn_pilot/results/arm2_calibration_apo_vs_holo.csv                 Section 5 (per-system rows, Table F)
  validation/zn_pilot/results/arm1_zic3_apo_vs_holo.csv                        Section 5 (ZIC3 rescue)
Values that exist only in the signed governance records (docs/v9/ADR_0022-0024, docs/v8/adr/0021) are typed in
DOC_VALUES below with their source line, and each is asserted to appear verbatim in that record.
"""
import argparse
import ast
import csv
import json
from decimal import Decimal, ROUND_HALF_UP
import math
import re
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "docx_tools"))
from docxlib import split_body, ptext  # noqa: E402
from ooxml import like, table, write_docx  # noqa: E402

REPO = str(HERE.parents[2])
SRC = str(HERE / "templates" / "S1_Text_v12.3_template.docx")
DEFAULT_DST = Path(REPO) / "build" / "si" / "S4_Text.docx"

TITLE = ("S4 Text. Open-source machine-learning predictor diagnostics, cutoff sweep, training-overlap audit, "
         "protein–DNA and zinc-binding evaluations, and antisymmetry audit")


def J(rel):
    return json.load(open(REPO + "/" + rel, encoding="utf-8"))


def C(rel):
    return list(csv.DictReader(open(REPO + "/" + rel, encoding="utf-8")))


U = J("validation/open_backend_benchmark/results/ADR0023_uniform2x_summary.json")
A24 = J("validation/isds_v2/results/ADR0024_evaluation_summary.json")
DNA = J("validation/dna_axis_beta1/results/dna_axis_validation_metrics.json")
ADJ = J("validation/dna_axis_beta1/results/DNA_AXIS_BETA1_ADJUDICATION.json")
ZN = J("validation/zn_pilot/results/ADR0022_adjudication_summary.json")
OCJ = C("validation/isds_v2/results/2ocj_monomer_isds_v2.csv")
ARM2 = C("validation/zn_pilot/results/arm2_calibration_apo_vs_holo.csv")
ARM1 = C("validation/zn_pilot/results/arm1_zic3_apo_vs_holo.csv")
CAL = C("validation/open_backend_benchmark/results/calibration_63_open_vs_foldx.csv")
ANTISYM = C("validation/antisymmetry/out/antisymmetry_two_stratum_summary.csv")
ISDS_V1_PV = C("reference_outputs/isds_v1/ISDS_v1_per_variant.csv")
OPEN_BENCH = C("validation/open_backend_benchmark/results/benchmark_61_open_vs_foldx.csv")
CANON = C("reference_outputs/scored_61var_canonical.csv")


def _is_num(val):
    if val is None:
        return False
    s = str(val).strip()
    if not s or s.lower() in ("nan", "none", "na", "n/a"):
        return False
    try:
        return math.isfinite(float(s))
    except ValueError:
        return False


def _is_true(val):
    if val is None:
        return False
    return str(val).strip().lower() not in ("", "0", "0.0", "false", "none", "nan", "no")


def _ranks(xs):
    order = sorted(range(len(xs)), key=lambda i: xs[i])
    out = [0.0] * len(xs)
    i = 0
    while i < len(order):
        j = i
        while j + 1 < len(order) and xs[order[j + 1]] == xs[order[i]]:
            j += 1
        avg = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            out[order[k]] = avg
        i = j + 1
    return out


def _spearman_and_p(xs, ys):
    n = len(xs)
    rx, ry = _ranks(xs), _ranks(ys)
    mx, my = sum(rx) / n, sum(ry) / n
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    rho = num / (dx * dy)
    # Exact two-sided Student's t-test p-value (matching scipy.stats.spearmanr)
    df = n - 2
    t = abs(rho) * math.sqrt(df / max(1e-300, 1.0 - rho * rho))
    theta = math.atan(t / math.sqrt(df))
    c = math.cos(theta)
    s = math.sin(theta)
    if df % 2 == 1:
        term = 1.0
        acc = 1.0 if df >= 3 else 0.0
        for k in range(2, df - 1, 2):
            term *= (k / (k + 1.0)) * c * c
            acc += term
        cdf = 0.5 + (theta + s * c * acc) / math.pi if df > 1 else 0.5 + theta / math.pi
    else:
        term = 1.0
        acc = 1.0
        for k in range(1, df - 1, 2):
            term *= (k / (k + 1.0)) * c * c
            acc += term
        cdf = 0.5 + 0.5 * s * acc
    pval = max(0.0, 2.0 * (1.0 - cdf))
    return rho, pval


def _cohen_kappa(a, b):
    n = len(a)
    n11 = sum(1 for x, y in zip(a, b) if x and y)
    n10 = sum(1 for x, y in zip(a, b) if x and not y)
    n01 = sum(1 for x, y in zip(a, b) if not x and y)
    n00 = sum(1 for x, y in zip(a, b) if not x and not y)
    po = (n11 + n00) / n
    pe = ((n11 + n10) * (n11 + n01) + (n01 + n00) * (n10 + n00)) / (n * n)
    return (po - pe) / (1.0 - pe) if pe < 1.0 else 1.0


def _sci_p(p):
    exp = int(math.floor(math.log10(p)))
    mant = p / (10.0 ** exp)
    sup = str(exp).translate(str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹"))
    return "%s × 10%s" % (r(mant, 1), sup)


def _compute_isds_energy_concordance():
    """Exact ADR 0024 confidence-gated energy-only concordance & binary hit kappa."""
    ob_by = {(row["system"], row["variant"]): row for row in OPEN_BENCH}
    can_by = {(row["system"], row["variant"]): row for row in CANON}
    sample_ob = OPEN_BENCH[0]
    partner_labels = sorted(
        {m.group(1) for c in sample_ob for m in [re.fullmatch(r"ddg_fold_([a-z0-9]+(?:_\d)?)", c)] if m}
    )
    open_partners = sorted(
        {m.group(1) for c in sample_ob for m in [re.fullmatch(r"open_ddg_binding_([a-z0-9]+(?:_\d)?)", c)] if m}
    )

    def open_max_abs(ob_row):
        vals = []
        if _is_num(ob_row.get("open_ddg_monomer_thermompnn")) and _is_true(ob_row.get("ddg_monomer_confident", "True")):
            vals.append(abs(float(ob_row["open_ddg_monomer_thermompnn"]) / 0.50))
        if _is_num(ob_row.get("open_ddg_fold_complex_stabddg")):
            if any(_is_true(ob_row.get("ddg_%s_confident" % p, "True")) and _is_num(ob_row.get("ddg_fold_%s" % p))
                   for p in partner_labels):
                vals.append(abs(float(ob_row["open_ddg_fold_complex_stabddg"]) / 0.50))
        for p in open_partners:
            if _is_true(ob_row.get("ddg_%s_confident" % p, "True")) and _is_num(ob_row.get("open_ddg_binding_%s" % p)):
                vals.append(abs(float(ob_row["open_ddg_binding_%s" % p]) / 0.50))
        return max(vals)

    def fx_max_abs(can_row):
        vals = []
        if _is_num(can_row.get("ddg_monomer")) and _is_true(can_row.get("ddg_monomer_confident", "True")):
            vals.append(abs(float(can_row["ddg_monomer"])))
        for p in partner_labels:
            if _is_true(can_row.get("ddg_%s_confident" % p, "True")):
                if _is_num(can_row.get("ddg_fold_%s" % p)):
                    vals.append(abs(float(can_row["ddg_fold_%s" % p])))
                if _is_num(can_row.get("ddg_binding_%s" % p)):
                    vals.append(abs(float(can_row["ddg_binding_%s" % p])))
        return max(vals)

    v1_s, v2_s, e1, e2, c_v, m_fx, m_ml = [], [], [], [], [], [], []
    for row in ISDS_V1_PV:
        ob_row = ob_by[(row["system"], row["variant"])]
        m2 = open_max_abs(ob_row)
        r2 = m2 / 2.5
        ev2 = r2 / (1.0 + r2)
        cv = float(row["isds_context_component"])
        v1_s.append(float(row["isds_v1"]))
        v2_s.append(0.5 * ev2 + 0.5 * cv)
        e1.append(float(row["isds_energy_component"]))
        e2.append(ev2)
        c_v.append(cv)
        m_fx.append(float(row["max_abs_energy_recomputed"]))
        m_ml.append(m2)

    rho_v12, _ = _spearman_and_p(v1_s, v2_s)
    rho_e, p_e = _spearman_and_p(e1, e2)
    rho_max, p_max = _spearman_and_p(m_fx, m_ml)
    rho_c1, _ = _spearman_and_p(c_v, v1_s)
    rho_c2, _ = _spearman_and_p(c_v, v2_s)
    h1_p43 = [x >= 2.5 for x in m_fx]
    h2_p43 = [x >= 2.5 for x in m_ml]
    agree_p43 = sum(x == y for x, y in zip(h1_p43, h2_p43))
    kappa_p43 = _cohen_kappa(h1_p43, h2_p43)

    # All n = 53 graded benchmark variants (matching benchmark_population.GRADES)
    h1_53, h2_53 = [], []
    for row in CANON:
        if row.get("mech_consistency_t25", "").strip() not in ("consistent", "partial", "inconsistent"):
            continue
        ob_row = ob_by[(row["system"], row["variant"])]
        h1_53.append(fx_max_abs(row) >= 2.5)
        h2_53.append(open_max_abs(ob_row) >= 2.5)
    assert len(h1_53) == 53, len(h1_53)
    agree_53 = sum(x == y for x, y in zip(h1_53, h2_53))
    kappa_53 = _cohen_kappa(h1_53, h2_53)
    return {
        "rho_v12": rho_v12, "rho_e": rho_e, "p_e": p_e, "rho_max": rho_max, "p_max": p_max,
        "rho_c1": rho_c1, "rho_c2": rho_c2,
        "n_p43": len(h1_p43), "fx_hits_p43": sum(h1_p43), "ml_hits_p43": sum(h2_p43),
        "agree_p43": agree_p43, "kappa_p43": kappa_p43,
        "n_53": len(h1_53), "agree_53": agree_53, "kappa_53": kappa_53,
    }


def py_consts(rel):
    """Module-level constants of a committed Python source, read with ast (never imported, so no torch needed)."""
    env = {}

    def val(n):
        if isinstance(n, ast.Constant):
            return n.value
        if isinstance(n, ast.Name):
            return env[n.id]
        if isinstance(n, ast.Dict):
            return {val(k): val(v) for k, v in zip(n.keys, n.values)}
        raise ValueError(ast.dump(n))
    for node in ast.parse(open(REPO + "/" + rel, encoding="utf-8").read()).body:
        tgt = node.targets if isinstance(node, ast.Assign) else [node.target] if isinstance(node, ast.AnnAssign) else []
        for t_ in tgt:
            if isinstance(t_, ast.Name) and node.value is not None:
                try:
                    env[t_.id] = val(node.value)
                except (ValueError, KeyError):
                    pass
    return env


SDG = py_consts("src/comavi/backends/stab_ddg.py")
PIPE = py_consts("src/comavi/multimer/pipeline.py")
SOFTWARE_DOI = re.search(r'^doi:\s*"([^"]+)"', open(REPO + "/CITATION.cff", encoding="utf-8").read(), re.M).group(1)
DATASET_DOI = re.search(r"\*\*Benchmark structures:\*\*.*?DOI \[(10\.5281/zenodo\.\d+)\]\(https://doi\.org/\1\)",
                        open(REPO + "/README.md", encoding="utf-8").read(), re.S).group(1)
RELEASE_TAG = "v1.2.0"  # git tag archived under SOFTWARE_DOI (label only; not a computed value)

# Values recorded only in the signed governance documents (asserted verbatim against the source below).
DOC_VALUES = [
    ("docs/v9/ADR_0023_open_neural_backend.md", "`ThermoMPNN ρ = 0.4545` (`n = 10`, vs. FoldX `0.7212`"),
    ("docs/v9/ADR_0023_open_neural_backend.md", "`L1664P`: `measured = +1.18 kcal/mol`, `ThermoMPNN = +2.62`"),
    ("docs/v9/ADR_0023_open_neural_backend.md", "`ddg_pred = 0.2284·ddg_exp + 0.9914`"),
    ("docs/v9/ADR_0023_open_neural_backend.md", "`MC = 0.4286` (`24.0/56`)"),
    ("docs/v9/ADR_0023_open_neural_backend.md", "`Benign FP = 8/14`"),
    ("docs/v9/ADR_0023_open_neural_backend.md", "`−3.3` to `−4.6 kcal/mol`"),
    ("docs/v9/ADR_0023_open_neural_backend.md", "`train_pdb.pkl` (`120` complexes)"),
    ("docs/v9/ADR_0023_open_neural_backend.md", "Ras–Raf complexes (`1C1Y`, `1GUA`, `3KUD`, `4G0N`; `113` rows) are in `test_pdb.pkl` ONLY"),
    ("docs/v9/ADR_0023_open_neural_backend.md", "`3SZK`, an unrelated Hb–bacterial IsdH complex"),
    ("docs/v9/ADR_0023_open_neural_backend.md", "`mc_samples = 20`, deterministic `seed = 42`), executed on Apple Silicon MPS with automatic CPU fallback"),
    ("docs/v9/ADR_0022_zn_cofactor_axis.md", "`C253S`: monomer `+1.64 ± 0.34 kcal/mol`; `H281Y`: monomer `−0.59 ± 0.48 kcal/mol`"),
    ("docs/v9/ADR_0022_zn_cofactor_axis.md", "**`HIS286:NE2`** directly coordinates `ZN1` as the 4th canonical `ZF1` ligand"),
    ("docs/v9/ADR_0022_zn_cofactor_axis.md", "`IntraclashesGroup1` (`75.79 kcal/mol` across 467 ZIC3 residues)"),
    ("docs/v8/adr/0021-dna-axis-beta1-adjudication-D2b.md", "Replicate energies, means, SDs and companion fold values are withheld"),
]
# Protein-level overlaps recorded with the approved v13.0 manuscript text (sequence/protein-name screening of the
# splits). That text module is not part of this repository; pass it with --approved-text to cross-check.
HOMOLOGY_NOTE_STRINGS = ["PI3K p85α (PIK3R1, ~40% identity)",
                         "a p53–53BP2 complex, 1YCS, appears in StaB-ddG's SKEMPI binding split"]
N_DNA_STRUCTURES = 116  # docs/v9 and v13.0 Methods: 542 single mutants across 86 systems (116 structures)
N_DNA_STRUCTURES_STRING = "542 single mutants across 86 systems (116 structures)"


def r(x, d):
    """Round half up from the committed decimal value (0.8765 -> 0.877), as the main text and Fig 8 do."""
    return str(Decimal(repr(float(x))).quantize(Decimal(1).scaleb(-d), rounding=ROUND_HALF_UP))


def f3(x):
    return r(x, 3).replace("-", "−")


def f2(x):
    return r(x, 2).replace("-", "−")


def sg(x, d=2):
    s = r(x, d)
    return ("+" + s if not s.startswith("-") else s).replace("-", "−")


def neg(s):
    return s.replace("-", "−")


def ci(c, d=3):
    return "[%s, %s]" % (r(c[0], d).replace("-", "−"), r(c[1], d).replace("-", "−"))


def pfmt(p):
    return "1.00" if p >= 0.995 else f3(p)


def frac(s):
    a, b = s.split("/")
    return int(a), int(b)


# ------------------------------------------------------------------ content
def section1():
    mc, sa, sa97 = U["MC_n56"], U["SA_foldx_matched_n79"], U["SA_all_raw_sign_n97"]
    sp, am = U["nondisruptive_specificity_n27"], U["AM39_max_abs_ddg_auroc"]
    bs = U["benign_specificity"]
    cb = bs["closest_benign_all13"]
    cbt = bs["closest_benign_tier11"]
    n_mc, n_sa, n_sa_raw = mc["n"], sa["n_axes"], sa97["n_axes"]
    assert U["seed"] == 20260821 and U["threshold_kcal_mol"] == 2.5
    assert bs["set_differences"]["in_13_not_11"] == ["brca1_brct:M1663K", "brca1_brct:P1806A"]
    assert bs["set_differences"]["in_11_not_10"] == ["brca1_bard1:E100Q"]
    assert all(bs[s][m]["false_positives"] == 0 for s in ("n14_ledger", "n12_tier_bearing", "n11_strict_v11_am39")
               for m in ("foldx51", "mit_uniform2x"))
    fx, ml = sa["foldx51"]["by_axis"], sa["mit_uniform2x"]["by_axis"]
    fx97, ml97 = sa97["foldx51"]["by_axis"], sa97["mit_uniform2x"]["by_axis"]
    p = [
        "COMAVI's open-source energy option replaces FoldX 5.1 [1,2] with two MIT-licensed deep-learning predictors of "
        "mutational ΔΔG: ThermoMPNN [3] for isolated-subunit stability and StaB-ddG [4] for assembled-complex "
        "stability and partner binding (20 Monte Carlo dropout samples, seed 42). Raw outputs of both predictors are "
        "multiplied by 2 on all 3 energy terms (proportional 2× scaling through zero, k = 0.50, so 0 maps to 0 and a "
        "raw shift of 1.25 maps to the 2.5 kcal/mol cutoff); both raw and scaled values are kept in every output. Except "
        "for the cutoff sweep (Table B), all comparisons below use the %.1f kcal/mol cutoff, two-sided paired sign-flip permutation tests (%s draws) and "
        "target-level cluster bootstrap intervals (%s draws), seed %d." % (
            U["threshold_kcal_mol"], "{:,}".format(U["paired_permutations"]),
            "{:,}".format(U["cluster_bootstrap_draws"]), U["seed"]),
        "Directional agreement by disruption type. Of the %d committed expectations on the %d-variant benchmark, %d fall on energy terms that "
        "FoldX 5.1 evaluates for the variant (the population used in the main text). On these %d, FoldX 5.1 agreed "
        "with %d (%s) and the machine-learning predictors with %d (%s; p = %s), with the per-term split shown in "
        "Table A. Scoring all %d expectations by the raw sign of the predicted energy, without restricting to "
        "FoldX-evaluable terms, gave an exact tie (%d/%d for both). The only term on which the two methods differ "
        "by more than 1 expectation is joint complex abundance (%s vs. %s), which rests on 6 expectations from "
        "co-immunoprecipitation or pull-down assays." % (
            n_sa_raw, n_mc, n_sa, n_sa,
            sa["foldx51"]["k"], f3(sa["foldx51"]["value"]), sa["mit_uniform2x"]["k"], f3(sa["mit_uniform2x"]["value"]),
            pfmt(sa["paired_permutation_p"]), n_sa_raw, sa97["foldx51"]["k"], n_sa_raw, fx["joint"], ml["joint"]),
    ]
    assert sa97["foldx51"]["k"] == sa97["mit_uniform2x"]["k"]
    rowsA = [("sub", "FoldX-matched expectations (%d; main-text population)" % sa["n_axes"])]
    names = [("mono", "Isolated-subunit stability"), ("cx", "Assembled-complex stability"),
             ("bind", "Partner binding"), ("joint", "Joint complex abundance")]
    for key, nm in names:
        a, n = frac(fx[key])
        b, _ = frac(ml[key])
        rowsA.append([nm, str(n), fx[key], ml[key], neg("%+d" % (b - a)) if b != a else "0"])
    rowsA.append(["All terms", str(sa["n_axes"]), "%d/%d (%s)" % (sa["foldx51"]["k"], sa["n_axes"], f3(sa["foldx51"]["value"])),
                  "%d/%d (%s)" % (sa["mit_uniform2x"]["k"], sa["n_axes"], f3(sa["mit_uniform2x"]["value"])),
                  "p = %s" % pfmt(sa["paired_permutation_p"])])
    rowsA.append(("sub", "All committed expectations, raw sign (%d; unfiltered)" % sa97["n_axes"]))
    for key, nm in names:
        a, n = frac(fx97[key])
        b, _ = frac(ml97[key])
        rowsA.append([nm, str(n), fx97[key], ml97[key], neg("%+d" % (b - a)) if b != a else "0"])
    rowsA.append(["All terms", str(sa97["n_axes"]), "%d/%d (%s)" % (sa97["foldx51"]["k"], sa97["n_axes"], f3(sa97["foldx51"]["value"])),
                  "%d/%d (%s)" % (sa97["mit_uniform2x"]["k"], sa97["n_axes"], f3(sa97["mit_uniform2x"]["value"])),
                  "p = %s" % pfmt(sa97["paired_permutation_p"])])
    rowsA.append(("sub", "Benign control subsets (false positives at 2.5 kcal/mol)"))
    for key, nm in (("n14_ledger", "All benign controls"), ("n12_tier_bearing", "Benign controls in multi-chain complexes"),
                    ("n11_strict_v11_am39", "Benign controls among the %d classified variants" % am["n"])):
        b = bs[key]
        rowsA.append([nm, str(b["n"]), "%d/%d" % (b["foldx51"]["false_positives"], b["n"]),
                      "%d/%d" % (b["mit_uniform2x"]["false_positives"], b["n"]), "Specificity 100%% (95%% CI %s–100%%)" % (
                          "%.1f%%" % (100 * b["foldx51"]["ci95_exact"][0]))])
    tA = ("Table A. Directional agreement by disruption type and benign-control false positives for FoldX 5.1 and the "
          "machine-learning predictors (2× scaled) at 2.5 kcal/mol.",
          ["Population / disruption type", "Expectations (n)", "FoldX 5.1", "MIT ML (2×)", "Difference / test"],
          [2900, 1300, 1600, 1600, 1960], rowsA)
    p2 = [
        "Benign control subsets. The main text refers to 3 nested benign control sets, all of which yield 0 false "
        "positives with either energy method. The full set of %d benign controls comprises %d variants in multi-chain "
        "complexes plus the 2 single-chain BRCA1 BRCT controls (M1663K and P1806A), which lack a complex and therefore "
        "carry no structural-context tier or priority score. Of the %d complex controls, BRCA1 E100Q is classified as "
        "a variant of uncertain significance in the current clinical classifications and is therefore excluded from the "
        "AlphaMissense comparison, leaving %d strict benign variants among the %d clinically classified complex variants "
        "(%d pathogenic, %d benign)." % (
            bs["n14_ledger"]["n"], bs["n12_tier_bearing"]["n"], bs["n12_tier_bearing"]["n"], bs["n11_strict_v11_am39"]["n"],
            am["n"], am["n_pathogenic"], am["n_benign"]),
        "Safety margin on the closest benign control (%s %s). Following the pre-submission curation audit (which withdrew "
        "MLH1 K618E from the graded cohort because MLH1 K618E lacks a direct human MLH1–PMS2 binding assay—earlier "
        "citations characterized K618T and K618A rather than K618E), the benign control closest to the 2.5 kcal/mol "
        "cutoff across all %d graded benign controls is "
        "BRCA1 %s (isolated-subunit stability): FoldX 5.1 predicts %s kcal/mol (margin %s kcal/mol below the cutoff), "
        "and the machine-learning predictors give ThermoMPNN raw %s, 2×-scaled %s kcal/mol (margin %s kcal/mol). "
        "Among the %d multi-chain benign controls, the closest machine-learning prediction is TNNI3 %s (ThermoMPNN raw "
        "%s, scaled %s kcal/mol, margin %s kcal/mol; FoldX 5.1 %s kcal/mol, margin %s kcal/mol)." % (
            "BRCA1", cb["variant"], bs["n14_ledger"]["n"], cb["variant"],
            f2(cb["foldx51"]["max_abs_ddg"]), f2(cb["foldx51"]["margin_to_threshold"]),
            sg(cb["mit_uniform2x"]["thermompnn_raw"]), f2(cb["mit_uniform2x"]["max_abs_ddg"]),
            f2(cb["mit_uniform2x"]["margin_to_threshold"]), bs["n12_tier_bearing"]["n"], cbt["variant"],
            sg(cbt["mit_uniform2x"]["thermompnn_raw"]), f2(cbt["mit_uniform2x"]["max_abs_ddg"]),
            f2(cbt["mit_uniform2x"]["margin_to_threshold"]), f2(cbt["foldx51"]["max_abs_ddg"]),
            f2(cbt["foldx51"]["margin_to_threshold"])),
        "Why the scale passes through zero. An initial prespecified calibration check fitted an unconstrained "
        "free-intercept regression of ThermoMPNN predictions on the 10 measured BRCA1 BRCT (1JNX) unfolding energies. "
        "ThermoMPNN ranked these 10 variants less well than FoldX 5.1 (ρ = 0.455 vs. 0.721), largely because of the "
        "helix-breaking proline L1664P (measured +1.18, ThermoMPNN raw +2.62 kcal/mol). Because 8 of the 10 points are "
        "destabilizing and L1664P lies far above the trend, the fitted line (prediction = 0.228 × measured + 0.991) "
        "carried a spurious +0.99 kcal/mol intercept. Inverting it moved neutral predictions (raw ≈ 0) to −3.3 to −4.6 "
        "kcal/mol, so in the initial calibration audit 8 of 14 benign controls were falsely called stabilizing "
        "and the mechanism-pattern score fell to 0.429 (24.0 of 56). This small-sample intercept artifact motivated "
        "proportional 2× scaling through zero: every external calibration set free of training overlap and metal ligands "
        "gives a slope through zero near 0.50, and the independent p53 2OCJ set gives %s (27 non-metal variants; "
        "Section 3)." % f3(
            U["out_of_sample_2ocj_thermompnn"]["non_zn_n27"]["zero_intercept_k0"]),
    ]
    assert abs(mc["foldx51"]["value"] - mc["foldx51"]["points"] / mc["n"]) < 1e-5
    p3, tB, p4 = section1_sweep(mc, sa, sa97, sp, bs)
    p5, tC, p6 = section1_ablation()
    return p, tA, p2, p3, tB, p4, p5, tC, p6


def pi95_heldout():
    """Empirical 95% prediction-interval bound of the 2x-scaled predictors on held-out measurements.

    Recomputes the residuals behind ADR0023_uniform2x_summary.json (threshold_sweep.mit_uniform2x_empirical_pi95_heldout)
    from the committed tables, asserts that the committed 95th percentile and mean are reproduced to 6 decimals, and
    returns the 95th percentile together with mean + 1.96 SD of the absolute residuals (sample SD).
    """
    from statistics import mean, stdev
    slopes = set(SDG["OPEN_MIT_ZERO_INT_SLOPES"].values())
    assert len(slopes) == 1  # uniform zero-intercept slope on all 3 energy terms
    k = 1 / slopes.pop()     # 1 / 0.50 = 2x
    tem = [r for r in CAL if r["system"] == "TEM1–BLIP" and r["axis"] == "Binding"]
    res = ([k * float(r["thermompnn_raw_ddg"]) - float(r["exp_destabilization"]) for r in OCJ] +
           [k * float(r["open_ddg"]) - float(r["measured_kcal"]) for r in tem])
    a = sorted(abs(x) for x in res)

    def q(v, pct):  # numpy.percentile default (linear interpolation)
        h = (len(v) - 1) * pct / 100
        i = int(h)
        return v[i] + (h - i) * (v[min(i + 1, len(v) - 1)] - v[i])
    nz = sorted(abs(x) for x, r in zip(res, OCJ + tem) if r.get("is_zn_ligand") != "True")
    rec = U["threshold_sweep"]["mit_uniform2x_empirical_pi95_heldout"]
    assert (len(OCJ), len(tem), len(res)) == (rec["2ocj_n28"]["n"], rec["1jtg_n24"]["n"], rec["pooled_n52"]["n"])
    assert round(q(a, 95), 6) == rec["pooled_n52"]["abs_residual_q95_kcal_mol"]
    assert round(mean(res), 6) == rec["pooled_n52"]["mean_signed_residual_kcal_mol"]
    assert round(q(nz, 95), 6) == rec["pooled_non_zn_n51"]["abs_residual_q95_kcal_mol"] and len(nz) == rec["pooled_non_zn_n51"]["n"]
    return dict(n=len(res), n_ocj=len(OCJ), n_tem=len(tem), q95=q(a, 95), q95_nz=q(nz, 95),
                mean_sd=mean(a) + 1.96 * stdev(a))


def section1_sweep(mc, sa, sa97, sp, bs):
    sw = U["threshold_sweep"]
    pts, md = sw["points"], sw["measured_destab_set"]
    presets = PIPE["ENERGY_CUTOFF_PRESETS"]
    default = PIPE["DEFAULT_ENERGY_CUTOFF_KCAL"]
    assert default == U["threshold_kcal_mol"] and presets["balanced"] == default
    n42, n23 = md["n"], md["non1BRS_n"]
    assert (n42, n23) == (42, 23)
    n_mc, n_nd, n_ben = mc["n"], sp["n"], bs["n14_ledger"]["n"]
    n_pos = n_mc - n_nd
    # the 2.5 kcal/mol sweep point must reproduce the headline metrics of Table A and the main text
    for m in ("foldx51", "mit_uniform2x"):
        q = pts["%.1f" % default][m]
        assert q["MC_n56"] == mc[m]["value"] and q["SA_foldx_matched"] == "%d/%d" % (sa[m]["k"], sa["n_axes"])
        assert q["SA_all_raw_sign"] == "%d/%d" % (sa97[m]["k"], sa97["n_axes"])
        assert q["nondisruptive_TN_n27"] == sp[m]["correct_rejections"] and q["benign14_false_positives"] == bs["n14_ledger"][m]["false_positives"]
    assert all(pts[k_][m]["sensitivity_TP_n29"].endswith("/%d" % n_pos) and pts[k_][m]["attribution_n29"].endswith("/%d" % n_pos)
               for k_ in pts for m in ("foldx51", "mit_uniform2x"))
    name = {v: k.replace("_", "-") for k, v in presets.items()}
    labels = []
    for key, blk in pts.items():
        c = blk["cutoffs_kcal_mol"]
        if len(set(c.values())) == 1:
            t_ = c["monomer"]
            tag = (" (%s preset; default and main-text reference)" % name[t_] if t_ == default else
                   " (%s preset)" % name[t_] if t_ in name else "")
            labels.append((key, "%.1f kcal/mol on all 3 energy terms%s" % (t_, tag)))
        else:
            labels.append((key, "FoldX 5.1 per-term 95%% prediction-interval limits (%s / %s / %s kcal/mol)" % (
                c["monomer"], c["fold_complex"], c["binding"])))
    rows = []
    for key, lab in labels:
        rows.append(("sub", lab))
        for m, mn in (("foldx51", "FoldX 5.1"), ("mit_uniform2x", "MIT ML (2×)")):
            q = pts[key][m]
            rows.append([mn, "%s (%.1f)" % (f3(q["MC_n56"]), q["MC_points"]),
                         "%s; %s" % (q["sensitivity_TP_n29"], q["attribution_n29"]),
                         "%s; %s" % (q["SA_foldx_matched"], q["SA_all_raw_sign"]),
                         "%s%% (%d/%d)" % (r(100 * q["nondisruptive_TN_n27"] / n_nd, 1), q["nondisruptive_TN_n27"], n_nd),
                         "%d/%d" % (q["benign14_false_positives"], n_ben),
                         "%s; %d/%d" % (q["measured_destab_recovery_non1BRS"], q["measured_destab_recovery_n42"], n42)])
    tB = ("Table B. Operating-point energy cutoff sweep for FoldX 5.1 versus the MIT machine-learning predictors "
          "(2× scaled).",
          ["Method", "Mechanism-pattern score (n = %d; points)" % n_mc,
           "Disruptive variants detected; localized (n = %d)" % n_pos,
           "Directional agreement (%d matched; %d all)" % (sa["n_axes"], sa97["n_axes"]),
           "Non-disruptive specificity (n = %d)" % n_nd,
           "Benign false positives (n = %d)" % n_ben,
           "Measured-destabilization recovery (%d non-1BRS; all %d)" % (n23, n42)],
          [1260, 1320, 1360, 1400, 1380, 1120, 1520], rows)
    lo, hc, ref = "%.1f" % min(presets.values()), "%.1f" % presets["high_confidence"], "%.1f" % default
    hi_pts = [k_ for k_, b in pts.items() if min(b["cutoffs_kcal_mol"].values()) >= default]
    assert all(pts[k_][m]["benign14_false_positives"] == 0 for k_ in hi_pts for m in ("foldx51", "mit_uniform2x"))
    p3 = [
        "Operating-point cutoff sweep. Mechanism calls depend on the energy cutoff, whereas the 2 priority scores "
        "do not, because they use energy magnitudes directly. Table B repeats every cutoff-dependent benchmark metric "
        "at uniform cutoffs from %s to %s kcal/mol applied to all 3 energy terms and at the FoldX 5.1 per-term 95%% "
        "prediction-interval limits, for FoldX 5.1 and for the 2×-scaled machine-learning predictors (plotted in S5 Fig). "
        "Measured-destabilization recovery counts the calibration measurements with a measured ΔΔG of at least 1.0 "
        "kcal/mol (n = %d) whose prediction reaches the cutoff for that energy term; the %d measurements outside "
        "barnase–barstar (1BRS), which is in the StaB-ddG training split, form the held-out subset. Both methods "
        "trace the same sensitivity-versus-specificity trade-off. At %s kcal/mol, the machine-learning predictors "
        "detected %s structurally disruptive variants vs. %s for FoldX 5.1 and gave a mechanism-pattern score of "
        "%s vs. %s, with %d vs. %d benign false positives. At the %.1f kcal/mol reference they detected fewer "
        "disruptive variants (%s vs. %s) with mechanism-pattern score %s vs. %s and rejected %d vs. %d "
        "of %d non-disruptive controls. At %.1f kcal/mol and above, neither method produced a benign false positive, "
        "and at %s kcal/mol the machine-learning predictors recovered %s held-out measured destabilizations vs. %s "
        "for FoldX 5.1." % (
            lo, "%.1f" % max(b["cutoffs_kcal_mol"]["monomer"] for b in pts.values()), n42, n23, lo,
            pts[lo]["mit_uniform2x"]["sensitivity_TP_n29"].replace("/", " of "),
            pts[lo]["foldx51"]["sensitivity_TP_n29"].split("/")[0],
            f3(pts[lo]["mit_uniform2x"]["MC_n56"]), f3(pts[lo]["foldx51"]["MC_n56"]),
            pts[lo]["mit_uniform2x"]["benign14_false_positives"], pts[lo]["foldx51"]["benign14_false_positives"],
            default, pts[ref]["mit_uniform2x"]["sensitivity_TP_n29"].split("/")[0],
            pts[ref]["foldx51"]["sensitivity_TP_n29"].replace("/", " of "),
            f3(pts[ref]["mit_uniform2x"]["MC_n56"]), f3(pts[ref]["foldx51"]["MC_n56"]),
            pts[ref]["mit_uniform2x"]["nondisruptive_TN_n27"], pts[ref]["foldx51"]["nondisruptive_TN_n27"], n_nd,
            default, hc, pts[hc]["mit_uniform2x"]["measured_destab_recovery_non1BRS"].replace("/", " of "),
            pts[hc]["foldx51"]["measured_destab_recovery_non1BRS"].replace("/", " of ")),
    ]
    pi = pi95_heldout()
    # the high-confidence preset is the half-kcal/mol step at or just below the empirical bound
    assert float(hc) <= pi["mean_sd"] < float(hc) + 0.5 and float(hc) <= pi["q95"] < float(hc) + 0.5
    p4 = [
        "Empirical 95%% prediction-interval bound (post hoc). No published prediction-error bounds exist for the "
        "2×-scaled machine-learning predictors, analogous to the FoldX 5.1 limits. On the held-out measurements "
        "available for them (p53 2OCJ ThermoMPNN folding, n = %d, and 1JTG StaB-ddG binding, n = %d; n = %d pooled, 1BRS "
        "excluded for training overlap), the absolute prediction error had a mean plus 1.96 SD of %s kcal/mol and a "
        "95th percentile of %s kcal/mol (%s kcal/mol without the zinc ligand C242S). This bound motivates the %s "
        "kcal/mol high-confidence cutoff preset for the machine-learning predictors. Unlike the 5 prespecified FoldX 5.1 "
        "operating points (S1 Text, Section 3), it is an empirically derived post hoc bound, computed after the benchmark "
        "results were known and evaluated alongside the prespecified FoldX sweep. At this cutoff both methods produced "
        "0 benign false positives while the machine-learning predictors still recovered %s held-out measured "
        "destabilizations (Table B; S5 Fig)." % (
            pi["n_ocj"], pi["n_tem"], pi["n"], f2(pi["mean_sd"]), f2(pi["q95"]), f2(pi["q95_nz"]), hc,
            pts[hc]["mit_uniform2x"]["measured_destab_recovery_non1BRS"].replace("/", " of ")),
    ]
    assert pts[hc]["foldx51"]["benign14_false_positives"] == pts[hc]["mit_uniform2x"]["benign14_false_positives"] == 0
    return p3, tB, p4


TERM_NAME = {"monomer": "isolated-subunit stability", "fold_complex": "assembled-complex stability",
             "binding": "partner binding"}
ENG = ("foldx51", "mit_uniform2x")


def section1_ablation():
    """Isolated-subunit vs assembled-complex ablation and the detection disagreements at 2.5 kcal/mol."""
    ab, dd = U["complex_ablation_2_5"], U["detection_disagreements_2_5"]
    sw = U["threshold_sweep"]["points"]["2.5"]
    n_nd = U["nondisruptive_specificity_n27"]["n"]
    n_pos = U["MC_n56"]["n"] - n_nd
    n_cx_pos = int(ab["foldx51"]["all_3_terms"]["complex_detected_n21"].split("/")[1])
    for m in ENG:  # the all-3-term row must be the 2.5 kcal/mol sweep point (Table B)
        assert ab[m]["all_3_terms"]["detected_n29"] == sw[m]["sensitivity_TP_n29"]
        assert ab[m]["all_3_terms"]["localized_n29"] == sw[m]["attribution_n29"]
        assert ab[m]["all_3_terms"]["nondisruptive_false_positives_n27"] == "%d/%d" % (n_nd - sw[m]["nondisruptive_TN_n27"], n_nd)

    def n(m, t, k):
        return ab[m][t][k].split("/")[0]
    fx, ml = "foldx51", "mit_uniform2x"
    iso, al = "isolated_subunit_only", "all_3_terms"
    added = int(n(ml, al, "nondisruptive_false_positives_n27")) - int(n(ml, iso, "nondisruptive_false_positives_n27"))
    p5 = [
        "Isolated-subunit versus assembled-complex ablation. To test whether the machine-learning predictors, like "
        "FoldX 5.1, depend on scoring the assembled complex, detection of the %d structurally disruptive variants (%d "
        "in multi-chain complexes) at 2.5 kcal/mol was recomputed with isolated-subunit stability alone. ThermoMPNN "
        "alone detected %s of %d and localized %s (%s and %s of the %d in multi-chain complexes), with %s of %d "
        "non-disruptive false positives. Adding assembled-complex stability and partner binding from StaB-ddG raised "
        "detection to %s of %d and localization to %s (%s and %s of %d) while adding %d false positive%s (%s of %d). "
        "FoldX 5.1 showed the same pattern: isolated-subunit stability alone detected %s and localized %s (%s and %s "
        "of %d), and all 3 terms detected %s and localized %s (%s and %s of %d), with %s and %s of %d false positives." % (
            n_pos, n_cx_pos,
            n(ml, iso, "detected_n29"), n_pos, n(ml, iso, "localized_n29"), n(ml, iso, "complex_detected_n21"),
            n(ml, iso, "complex_localized_n21"), n_cx_pos, n(ml, iso, "nondisruptive_false_positives_n27"), n_nd,
            n(ml, al, "detected_n29"), n_pos, n(ml, al, "localized_n29"), n(ml, al, "complex_detected_n21"),
            n(ml, al, "complex_localized_n21"), n_cx_pos, added, "" if added == 1 else "s",
            n(ml, al, "nondisruptive_false_positives_n27"), n_nd,
            n(fx, iso, "detected_n29"), n(fx, iso, "localized_n29"), n(fx, iso, "complex_detected_n21"),
            n(fx, iso, "complex_localized_n21"), n_cx_pos, n(fx, al, "detected_n29"), n(fx, al, "localized_n29"),
            n(fx, al, "complex_detected_n21"), n(fx, al, "complex_localized_n21"), n_cx_pos,
            n(fx, iso, "nondisruptive_false_positives_n27"), n(fx, al, "nondisruptive_false_positives_n27"), n_nd),
    ]

    def lab(d):
        return "%s %s" % (d["gene"].upper(), d["variant"])

    def big(vs):
        return max(vs, key=abs) if vs else None

    def trio(e):
        return " / ".join("—" if big(e[a]) is None else neg("%+.2f" % big(e[a])) for a in ("monomer", "fold_complex", "binding"))

    def curated(d):
        t = [TERM_NAME[a] for a in ("monomer", "fold_complex", "binding") if a in d["curated_terms"]]
        s_ = " + ".join(t)
        return s_[0].upper() + s_[1:] + (" (or assembled-complex stability)" if d["curated_either_assembled_or_binding"]
                                         and "fold_complex" not in d["curated_terms"] else "")

    def calls(c):
        return ", ".join("%s %s" % (TERM_NAME[a], "destabilizing" if v == "destab" else "stabilizing") for a, v in c.items())

    rows = []
    ml_missed, fx_missed = [d for d in dd if d["detected_by"] == fx], [d for d in dd if d["detected_by"] == ml]
    for d in ml_missed + fx_missed:
        who = d["detected_by"]
        other = ml if who == fx else fx
        det = "%s only (%s)" % ("FoldX 5.1" if who == fx else "MIT ML", "localized" if d["localized_2_5"][who] else "not localized")
        if d["missed_engine_first_recovery_cutoff"] is None:
            rec = "%s: not detected at ≥ 1.0 (largest %s)" % ("MIT ML" if other == ml else "FoldX 5.1",
                                                               f2(d["missed_engine_max_abs_ddg"]))
        else:
            rec = "%s at %.1f: %s" % ("MIT ML" if other == ml else "FoldX 5.1", d["missed_engine_first_recovery_cutoff"],
                                       calls(d["missed_engine_calls_at_recovery"]))
        rows.append([lab(d), curated(d), trio(d["ddg_kcal_mol"][fx]), trio(d["ddg_kcal_mol"][ml]), det, rec])
    assert (len(ml_missed), len(fx_missed)) == (6, 3) and len(rows) == 9
    tC = ("Table C. Structurally disruptive variants on which FoldX 5.1 and the MIT machine-learning predictors (2× "
          "scaled) disagree at 2.5 kcal/mol, with the cutoff at which the missing method first detects each variant.",
          ["Variant", "Curated disrupted term(s)", "FoldX 5.1 ΔΔG (isolated / assembled / binding)",
           "MIT ML (2×) ΔΔG (isolated / assembled / binding)", "Detected at 2.5 kcal/mol",
           "Missing method: first cutoff (2.0, 1.5, 1.0) and call"],
          [1250, 1700, 1600, 1600, 1460, 1750], rows)
    rec_ml = [d for d in ml_missed if d["missed_engine_first_recovery_cutoff"] is not None]
    unrec_ml = [d for d in ml_missed if d["missed_engine_first_recovery_cutoff"] is None]
    mx = [d["missed_engine_max_abs_ddg"] for d in rec_ml]
    rc = sorted({d["missed_engine_first_recovery_cutoff"] for d in rec_ml})
    assert len(rec_ml) == 6 and len(unrec_ml) == 0 and max(mx) < 2.5
    r755 = next(d for d in ml_missed if d["gene"] == "mlh1" and d["variant"] == "R755W")
    w37 = next(d for d in ml_missed if d["gene"] == "hbb" and d["variant"] == "W37Y")
    assert r755["calls_2_5"][fx] == {"fold_complex": "stab", "binding": "stab"}
    assert w37["missed_engine_calls_at_recovery"] == {"binding": "stab"}
    assert r755["missed_engine_calls_at_recovery"] == {"binding": "destab"}
    fx_labs = [lab(d) for d in fx_missed]
    fx_list = (", ".join(fx_labs[:-1]) + " and " + fx_labs[-1]) if len(fx_labs) > 1 else fx_labs[0]
    p6 = [
        "Variant-level disagreements. At 2.5 kcal/mol the two methods disagree on detection for %d of the %d "
        "disruptive variants (Table C). The machine-learning predictors uniquely detect %s. All %d variants detected "
        "only by FoldX 5.1 have largest scaled machine-learning energies just below the cutoff (|ΔΔG| %s to %s "
        "kcal/mol) and are detected at %s to %s kcal/mol. Two of the %d lower-cutoff recoveries do not match the "
        "curated mechanism: for HBB W37Y the call at %.1f kcal/mol is a predicted stabilization of partner binding, and "
        "for MLH1 R755W the call at %.1f kcal/mol is on partner binding, which the curation does not implicate. "
        "FoldX 5.1 also detects MLH1 R755W in the opposite direction (%s kcal/mol assembled-complex stability and "
        "%s kcal/mol binding), so under magnitude-only attribution FoldX 5.1 localizes %s of its %s detections "
        "(18 of %s requiring matching sign) and the machine-learning predictors localize %s of %s." % (
            len(dd), n_pos, fx_list, len(ml_missed), f2(min(mx)), f2(max(mx)),
            "%.1f" % min(rc), "%.1f" % max(rc), len(rec_ml),
            w37["missed_engine_first_recovery_cutoff"],
            r755["missed_engine_first_recovery_cutoff"],
            neg("%+.2f" % big(r755["ddg_kcal_mol"][fx]["fold_complex"])),
            neg("%+.2f" % big(r755["ddg_kcal_mol"][fx]["binding"])),
            n(fx, al, "localized_n29"), n(fx, al, "detected_n29"), n(fx, al, "detected_n29"),
            n(ml, al, "localized_n29"), n(ml, al, "detected_n29")),
    ]
    return p5, tC, p6


def section2():
    h = U["homology_sensitivity"]
    hb = U["heldout_binding_1JTG_2HHB_n29"]
    jt = h["binding_1JTG_test_only"]
    p = [
        "Both predictors were checked against the exact training splits they were built from. StaB-ddG's binding "
        "model was fine-tuned on the SKEMPI 2.0 [5] training split (train_pdb.pkl, 120 complexes; held-out complexes "
        "are listed in test_pdb.pkl), and ThermoMPNN and the StaB-ddG folding model were trained on MegaScale folding "
        "stability data [6] (mega_splits.pkl). Each split was screened against every structure used here by PDB "
        "identifier and, separately, by sequence and protein name.",
        "PDB identifiers. None of the benchmark structures appears in the SKEMPI 2.0 training split or in MegaScale. "
        "Ras–Raf complexes appear only in the SKEMPI test split. In the 63-comparison experimental calibration set, "
        "barnase–barstar (1BRS, n = 24) is in the StaB-ddG training split, so its binding measurements were excluded "
        "from every machine-learning binding comparison. TEM1–BLIP (1JTG, n = 24) is in the SKEMPI test split only and "
        "is therefore genuinely held out: StaB-ddG ρ = %s (r = %s) vs. FoldX 5.1 ρ = %s (r = %s). Human hemoglobin "
        "(2HHB, n = 5) is not in SKEMPI 2.0 as the α1β2 tetramer; the only hemoglobin entry in the training split is "
        "3SZK, hemoglobin bound to the bacterial receptor IsdH, which involves an unrelated interface. Pooling the %d "
        "binding measurements that remain after excluding 1BRS, StaB-ddG matched FoldX 5.1 in rank correlation "
        "(ρ = %s, 95%% CI %s, vs. %s, %s), while FoldX 5.1 retained the higher linear correlation (r = %s vs. %s)." % (
            f3(jt["stabddg_binding"]["spearman_rho"]), f3(jt["stabddg_binding"]["pearson_r"]),
            f3(jt["foldx51"]["spearman_rho"]), f3(jt["foldx51"]["pearson_r"]), hb["n"],
            f3(hb["stabddg_binding"]["spearman_rho"]), ci(hb["stabddg_binding"]["spearman_ci95_bootstrap"]),
            f3(hb["foldx51"]["spearman_rho"]), ci(hb["foldx51"]["spearman_ci95_bootstrap"]),
            f3(hb["foldx51"]["pearson_r"]), f3(hb["stabddg_binding"]["pearson_r"])),
        "Sequence homology. Screening by sequence identified overlap at the protein level that PDB identifiers miss. "
        "MegaScale contains a calmodulin domain 97%% identical to benchmark target CALM1 (2RRT), and an EF-hand domain "
        "of troponin C (TNNC1, 2AMI) 57%% identical to the partner chain of benchmark target TNNI3. A more distant "
        "homolog of the PI3K regulatory subunit (PIK3R1, ~40%% identity) was also found. For p53, a p53–53BP2 complex "
        "(1YCS) appears in the SKEMPI binding data but p53 has no homolog in MegaScale, so the 2OCJ folding comparison "
        "(Section 3) is out of sample for ThermoMPNN. To test whether the calmodulin and troponin overlaps inflate "
        "machine-learning performance, every benchmark metric was recomputed with CALM1 removed and with both CALM1 "
        "and TNNI3 removed (Table D). Performance remained comparable between methods in both cases (all p ≥ %s)." % (
            pfmt(min(h[s][m]["paired_permutation_p"] for s in ("excl_CALM1", "excl_CALM1_TNNI3")
                     for m in ("MC", "SA_foldx_matched", "SA_all_raw_sign", "nondisruptive_specificity",
                               "AM39_max_abs_ddg_auroc", "P46_priority_auroc")))),
    ]
    rows = []
    for key, lab in (("excl_CALM1", "Calmodulin (CALM1) excluded"), ("excl_CALM1_TNNI3", "CALM1 and troponin I (TNNI3) excluded")):
        s = h[key]
        rows.append(("sub", lab))
        rows += [
            ["Mechanism-pattern score", "%d variants" % s["MC"]["n"], f3(s["MC"]["foldx51"]), f3(s["MC"]["mit_uniform2x"]),
             pfmt(s["MC"]["paired_permutation_p"])],
            ["Directional agreement (FoldX-matched)", "%d expectations" % s["SA_foldx_matched"]["n_axes"],
             "%s (%s)" % (s["SA_foldx_matched"]["foldx51"], f3(s["SA_foldx_matched"]["foldx51_value"])),
             "%s (%s)" % (s["SA_foldx_matched"]["mit_uniform2x"], f3(s["SA_foldx_matched"]["mit_uniform2x_value"])),
             pfmt(s["SA_foldx_matched"]["paired_permutation_p"])],
            ["Directional agreement (raw sign, unfiltered)", "%d expectations" % s["SA_all_raw_sign"]["n_axes"],
             "%s (%s)" % (s["SA_all_raw_sign"]["foldx51"], f3(s["SA_all_raw_sign"]["foldx51_value"])),
             "%s (%s)" % (s["SA_all_raw_sign"]["mit_uniform2x"], f3(s["SA_all_raw_sign"]["mit_uniform2x_value"])),
             pfmt(s["SA_all_raw_sign"]["paired_permutation_p"])],
            ["Non-disruptive specificity", "%d controls" % s["nondisruptive_specificity"]["n"],
             "%s (%s)" % (s["nondisruptive_specificity"]["foldx51"], f3(s["nondisruptive_specificity"]["foldx51_value"])),
             "%s (%s)" % (s["nondisruptive_specificity"]["mit_uniform2x"], f3(s["nondisruptive_specificity"]["mit_uniform2x_value"])),
             pfmt(s["nondisruptive_specificity"]["paired_permutation_p"])],
            ["Pathogenicity ranking (max |ΔΔG| ROC AUC)", "%d variants (%d P, %d B)" % (
                s["AM39_max_abs_ddg_auroc"]["n"], s["AM39_max_abs_ddg_auroc"]["n_pathogenic"], s["AM39_max_abs_ddg_auroc"]["n_benign"]),
             f3(s["AM39_max_abs_ddg_auroc"]["foldx51"]), f3(s["AM39_max_abs_ddg_auroc"]["mit_uniform2x"]),
             pfmt(s["AM39_max_abs_ddg_auroc"]["paired_permutation_p"])],
            ["Complex priority ROC AUC (ISDS-v1 vs. ISDS-v2)", "%d complex variants (%d D)" % (
                s["P46_priority_auroc"]["n"], s["P46_priority_auroc"]["n_disruptive"]),
             f3(s["P46_priority_auroc"]["isds_v1_foldx"]), f3(s["P46_priority_auroc"]["isds_v2_mit"]),
             "%s; ρ = %s" % (pfmt(s["P46_priority_auroc"]["paired_permutation_p"]), f3(s["P46_priority_auroc"]["spearman_rho_v2_vs_v1"]))],
        ]
    assert (h["excl_CALM1"]["MC"]["n"], h["excl_CALM1"]["P46_priority_auroc"]["n"], h["excl_CALM1"]["AM39_max_abs_ddg_auroc"]["n"]) == (50, 40, 33)
    assert (h["excl_CALM1_TNNI3"]["MC"]["n"], h["excl_CALM1_TNNI3"]["P46_priority_auroc"]["n"],
            h["excl_CALM1_TNNI3"]["AM39_max_abs_ddg_auroc"]["n"]) == (49, 39, 32)
    tC = ("Table D. Benchmark metrics recomputed without benchmark targets that have close homologs in the "
          "machine-learning training data.",
          ["Metric", "Population", "FoldX 5.1", "MIT ML (2×)", "Paired p"], [2900, 1800, 1500, 1500, 1660], rows)
    p2 = ["Reproducibility. StaB-ddG estimates each energy from Monte Carlo dropout samples, so repeated runs of the "
          "same input can differ slightly between hardware backends (Apple Silicon GPU, CPU, or CUDA) even with a "
          "fixed seed. To keep every reported value exactly reproducible, all benchmark metrics were computed from the "
          "committed prediction tables rather than from fresh runs, and the independent p53 2OCJ validation (Section 3) "
          "used ThermoMPNN alone, which is deterministic; the StaB-ddG folding model was not used for 2OCJ."]
    p3, tD = section2_pins()
    return p, tC, p2, p3, tD


def section2_pins():
    pins = SDG["PINNED_UPSTREAM_COMMITS"]
    ck = SDG["PINNED_CHECKPOINT_SHA256"]
    assert set(pins) == {"ThermoMPNN", "StaB-ddG"} and len(ck) == 3
    assert all(re.fullmatch(r"[0-9a-f]{40}", c) for c in pins.values())
    assert all(re.fullmatch(r"[0-9a-f]{64}", h) for h in ck.values())
    assert DATASET_DOI != SOFTWARE_DOI and all(re.fullmatch(r"10\.5281/zenodo\.\d+", d) for d in (DATASET_DOI, SOFTWARE_DOI))
    repo = {"ThermoMPNN": SDG["THERMOMPNN_REPO_URL"], "StaB-ddG": SDG["STABDDG_REPO_URL"]}
    role = {SDG["THERMOMPNN_DEFAULT_CKPT"]: "ThermoMPNN checkpoint (isolated-subunit stability)",
            SDG["STABDDG_STABILITY_CKPT"]: "StaB-ddG stability checkpoint (assembled-complex stability)",
            SDG["STABDDG_BINDING_CKPT"]: "StaB-ddG binding checkpoint (partner binding)"}
    assert set(role) == set(ck)
    rows = [("sub", "Upstream source code (MIT license) and checkpoint files")]
    for name in ("ThermoMPNN", "StaB-ddG"):
        rows.append(["%s source" % name, repo[name].replace("https://", "").removesuffix(".git"), "commit " + pins[name]])
        rows += [[role[rel], rel, "SHA-256 " + h] for rel, h in ck.items() if rel.startswith(name + "/")]
    rows += [("sub", "Archived data and software (Zenodo)"),
             ["Benchmark structures", "AlphaFold 3 benchmark and zinc-binding models; list of experimental RCSB PDB "
              "accessions with checksums", "DOI " + DATASET_DOI],
             ["COMAVI software", "Release %s (https://github.com/la424/comavi)" % RELEASE_TAG, "DOI " + SOFTWARE_DOI]]
    assert sum(1 for x in rows if isinstance(x, list)) == 7
    tD = ("Table E. Pinned upstream commits and checkpoint checksums of the machine-learning predictors, and archived "
          "data and software.",
          ["Item", "Source or file", "Pinned commit, SHA-256 checksum or DOI"], [2500, 2700, 4160], rows)
    p3 = ["Pinned model checkpoints. Every ThermoMPNN and StaB-ddG value in this supplement and in the main text was "
          "produced with the upstream commits and checkpoint files listed in Table E. The public web workbench checks "
          "each checkpoint against its SHA-256 checksum before scoring and refuses mismatched files, and the same "
          "check is available to command-line users (verify_pinned_checkpoints in src/comavi/backends/stab_ddg.py). "
          "The benchmark structures and the released software are archived at Zenodo (Table E)."]
    return p3, tD


def section3():
    v1, v2 = A24["methods"]["FoldX_ISDS_v1"], A24["methods"]["V2-Primary"]
    b1, b2 = A24["score_band_enrichment_p46"]["FoldX_ISDS_v1"], A24["score_band_enrichment_p46"]["V2-Primary"]

    def hi(bands):
        sel = [b for b in bands if b["band"] in ("[0.6, 0.8)", "[0.8, 1.0]")]
        return sum(b["n_pos"] for b in sel), sum(b["n"] for b in sel)
    h1, h2 = hi(b1), hi(b2)
    o = A24["out_of_sample_2ocj_monomer"]
    a28, n27, c242 = o["all_28"], o["non_zn_27"], o["c242s_readout"]
    n_p = v1["p46"]["n"]
    n_pos = v1["p46"]["n_pos"]
    n_neg = n_p - n_pos
    n_ben_cx = v1["benign"]["n_tier_bearing"]
    ec = _compute_isds_energy_concordance()
    assert abs(ec["rho_v12"] - v2["p46"]["spearman_rho_vs_foldx"]) < 1e-4, (ec["rho_v12"], v2["p46"]["spearman_rho_vs_foldx"])
    rows = [
        ("sub", "%d complex variants (%d structurally disruptive, %d non-disruptive)" % (n_p, n_pos, n_neg)),
        ["ROC AUC (95% CI, target-level bootstrap)", "%s %s" % (f3(v1["p46"]["auroc"]), ci(v1["p46"]["ci95"])),
         "%s %s" % (f3(v2["p46"]["auroc"]), ci(v2["p46"]["ci95"])),
         "ΔAUC %s %s; p = %s" % (sg(v2["p46"]["delta_auroc_vs_foldx"], 3), ci(v2["p46"]["delta_auroc_vs_foldx_cluster_ci95"]),
                                  f3(v2["p46"]["perm_p_vs_foldx"]))],
        ["Average precision", f3(v1["p46"]["ap"]), f3(v2["p46"]["ap"]), ""],
        ["Energy component alone (ROC AUC)", "%s (context adds %s)" % (f3(v1["p46"]["auroc_E_only"]), sg(v1["p46"]["delta_auroc_isds_minus_E"], 3)),
         "%s (context adds %s)" % (f3(v2["p46"]["auroc_E_only"]), sg(v2["p46"]["delta_auroc_isds_minus_E"], 3)), ""],
        ["Leave-one-target-out ROC AUC range", "%s–%s" % (f3(v1["p46"]["loso_min"]), f3(v1["p46"]["loso_max"])),
         "%s–%s" % (f3(v2["p46"]["loso_min"]), f3(v2["p46"]["loso_max"])), "13 targets"],
        ["Disruptive variants in top 10", "%d/%d" % (v1["p46"]["top10"]["hits"], n_pos), "%d/%d" % (v2["p46"]["top10"]["hits"], n_pos), ""],
        ["Disruptive variants in top 20", "%d/%d" % (v1["p46"]["top20"]["hits"], n_pos), "%d/%d" % (v2["p46"]["top20"]["hits"], n_pos), ""],
        ["High-score band (≥ 0.60): disruptive / all", "%d/%d" % h1, "%d/%d" % h2, ""],
        ["Rank correlation with ISDS-v1", "—", "ρ = %s" % f3(v2["p46"]["spearman_rho_vs_foldx"]), "Shared context C: ρ = %s (v1), %s (v2)" % (f3(ec["rho_c1"]), f3(ec["rho_c2"]))],
        ["Energy-only rank correlation (E_v1 vs. E_v2)", "—", "ρ = %s (p = %s)" % (f3(ec["rho_e"]), _sci_p(ec["p_e"])),
         "max |ΔΔG| ρ = %s (p = %s)" % (f3(ec["rho_max"]), _sci_p(ec["p_max"]))],
        ["Binary energetic call agreement at 2.5 kcal/mol", "%d/%d hits" % (ec["fx_hits_p43"], ec["n_p43"]),
         "%d/%d hits" % (ec["ml_hits_p43"], ec["n_p43"]),
         "%d/%d agree (%.1f%%), κ = %s (n = %d graded: %d/%d, κ = %s)" % (
             ec["agree_p43"], ec["n_p43"], 100.0 * ec["agree_p43"] / ec["n_p43"], f3(ec["kappa_p43"]),
             ec["n_53"], ec["agree_53"], ec["n_53"], f3(ec["kappa_53"]))],
        ("sub", "Pathogenicity and benign controls"),
        ["Pathogenicity ROC AUC (%d classified variants: %d P, %d B)" % (v1["am39"]["n"], v1["am39"]["n_pos"], v1["am39"]["n_neg"]),
         f3(v1["am39"]["auroc"]), f3(v2["am39"]["auroc"]), "p = %s" % f3(v2["am39"]["perm_p_vs_foldx"])],
        ["Benign complex controls ≥ 0.65 / ≥ 0.70", "%d/%d / %d/%d" % (v1["benign"]["count_ge_0p65"], n_ben_cx, v1["benign"]["count_ge_0p70"], n_ben_cx),
         "%d/%d / %d/%d" % (v2["benign"]["count_ge_0p65"], n_ben_cx, v2["benign"]["count_ge_0p70"], n_ben_cx), ""],
        ["Highest benign control", "%s (%s %s)" % (f3(v1["benign"]["max_score"]), v1["benign"]["top3_benign"][0]["gene"].upper(),
                                                   v1["benign"]["top3_benign"][0]["variant"]),
         "%s (%s %s)" % (f3(v2["benign"]["max_score"]), v2["benign"]["top3_benign"][0]["gene"].upper(), v2["benign"]["top3_benign"][0]["variant"]), ""],
        ("sub", "Independent p53 2OCJ set, single chain (≥ 2.0 kcal/mol destabilizing)"),
        ["ISDS-v2 ROC AUC: all 28 / 27 non-metal", "—", "%s / %s" % (f3(a28["isds_v2_auroc_ge2"]), f3(n27["isds_v2_auroc_ge2"])), ""],
        ["ISDS-v2 Spearman ρ: all 28 / 27 non-metal", "—", "%s / %s" % (f3(a28["isds_v2_spearman_rho"]), f3(n27["isds_v2_spearman_rho"])), ""],
        ["ThermoMPNN signed ΔΔG ρ: all 28 / 27 non-metal", "—", "%s / %s" % (f3(a28["thermompnn_signed_spearman_rho"]), f3(n27["thermompnn_signed_spearman_rho"])), ""],
        ["ThermoMPNN unsigned |ΔΔG| ρ: all 28 / 27 non-metal", "—", "%s / %s" % (f3(a28["thermompnn_abs_spearman_rho"]), f3(n27["thermompnn_abs_spearman_rho"])), ""],
    ]
    assert (v2["p46"]["top10"]["hits"], v2["p46"]["top20"]["hits"], h1, h2) == (8, 16, (13, 15), (15, 18))
    tE = ("Table F. Priority-score diagnostics for ISDS-v1 (FoldX 5.1) and ISDS-v2 (machine-learning predictors, 2× scaled).",
          ["Metric", "ISDS-v1 (FoldX 5.1)", "ISDS-v2 (MIT ML)", "Comparison / note"], [3300, 1900, 1900, 2260], rows)
    by = {r["mutation"]: r for r in OCJ}
    fold = []
    for m in ("N239Y", "M133L", "Q104P"):
        r = by[m]
        assert float(r["exp_destabilization"]) < 0 and float(r["thermompnn_cal_2x_ddg"]) < 0
        fold.append("%s (measured %s, predicted %s kcal/mol, ISDS-v2 %s)" % (
            m, sg(float(r["exp_destabilization"])), sg(float(r["thermompnn_cal_2x_ddg"])), f3(float(r["isds_v2"]))))
    d10 = v1["p46"]["top10"]["hits"] - v2["p46"]["top10"]["hits"]
    d20 = v1["p46"]["top20"]["hits"] - v2["p46"]["top20"]["hits"]
    p = [
        "ISDS-v2 applies the ISDS-v1 formula to the 2×-scaled machine-learning energies with a single reference "
        "constant of 2.5 kcal/mol for all 3 energy terms (main text Methods). Table F compares the two scores on the "
        "%d complex variants and on the independent p53 2OCJ set. Within the composite ranking, the 2 scores agree closely "
        "(ρ = %s), reflecting both the shared structural-context term C (ρ = %s with ISDS-v1 and %s with ISDS-v2) "
        "alongside energy-only rank correlation (E_v1 vs. E_v2 ρ = %s, p = %s; max |ΔΔG| ρ = %s) and moderate binary "
        "2.5 kcal/mol call agreement (%d/%d, κ = %s), so ρ = %s indexes agreement of the combined ranking rather than "
        "of the two energy engines alone. ISDS-v2 places %d fewer disruptive variant%s in the top 10 and %d fewer in the top 20, and its "
        "high-score band (≥ 0.60) is slightly larger and similarly enriched (%d of %d disruptive vs. %d of %d)." % (
            n_p, f3(v2["p46"]["spearman_rho_vs_foldx"]), f3(ec["rho_c1"]), f3(ec["rho_c2"]),
            f3(ec["rho_e"]), _sci_p(ec["p_e"]), f3(ec["rho_max"]), ec["agree_p43"], ec["n_p43"], f3(ec["kappa_p43"]),
            f3(v2["p46"]["spearman_rho_vs_foldx"]),
            d10, "" if d10 == 1 else "s", d20, h2[0], h2[1], h1[0], h1[1]),
        "Unsigned energies on 2OCJ. The energy component of both priority scores uses the magnitude |ΔΔG| because "
        "strongly stabilizing predictions at interfaces can also indicate disruption. On a folding-only dataset this "
        "folds predicted stabilization onto the destabilizing side: %s. These 3 variants are experimentally neutral "
        "or stabilizing yet receive moderate scores, which is why the single-chain ISDS-v2 ROC AUC (%s; %s excluding "
        "C242S) is lower than that of the signed ThermoMPNN energy itself (%s; %s). Spearman correlation of ISDS-v2 "
        "with measured destabilization is correspondingly moderate (ρ = %s and %s), whereas signed ThermoMPNN energies "
        "correlate strongly (ρ = %s and %s). The single zinc ligand, C242S (measured %s kcal/mol), is predicted as "
        "slightly stabilizing (%s kcal/mol after scaling; ISDS-v2 %s) because the predictor ignores the zinc ion; "
        "COMAVI flags it automatically as a direct metal-binding site (metal_coordinating = %s; Cys242 Sγ 2.40 Å "
        "from Zn)." % (
            "; ".join(fold), f3(a28["isds_v2_auroc_ge2"]), f3(n27["isds_v2_auroc_ge2"]),
            f3(a28["thermompnn_signed_auroc_ge2"]), f3(n27["thermompnn_signed_auroc_ge2"]),
            f3(a28["isds_v2_spearman_rho"]), f3(n27["isds_v2_spearman_rho"]),
            f3(a28["thermompnn_signed_spearman_rho"]), f3(n27["thermompnn_signed_spearman_rho"]),
            sg(c242["exp_destabilization"]), sg(c242["thermompnn_cal_2x_ddg"]), f3(c242["isds_v2"]),
            str(c242["metal_coordinating"])),
        "Keeping the two scores separate. ISDS-v1 is defined only for FoldX 5.1 energies computed without bound metal "
        "ions, and ISDS-v2 only for 2×-scaled ThermoMPNN and StaB-ddG energies. Their energy constants differ (2.9 and "
        "3.5 kcal/mol for ISDS-v1; 2.5 kcal/mol for ISDS-v2), so COMAVI never averages, mixes or compares one "
        "variant's ISDS-v1 with another variant's ISDS-v2. Each output records which score was computed, whether "
        "scoring used a monomer or a multi-chain complex, the signed dominant energy, and any metal-binding flag. "
        "Energies that meet neither definition—for example, unscaled machine-learning outputs or FoldX energies "
        "computed with zinc retained (Section 5)—produce no priority score.",
    ]
    assert c242["metal_coordinating"] is True and "2.40 Å" in c242["metal_advisory"]
    return p, tE


def section4():
    pr = DNA["primary"]
    pt, c = pr["point"], pr["ci95"]
    st = {s["population"]: s for s in DNA["strata"]}
    ala, non, hom = st["alanine substitutions"], st["non-alanine substitutions"], st["all variants, systems merged at >= 30 % identity"]
    i45 = DNA["interface_4p5"]
    fs = ADJ["flag_scope"]
    assert ADJ["decision"] == "D2b" and fs["eligible_mutant_residues"] == ["A"] and fs["interface_cutoff_angstrom"] == 4.5
    return [
        "Dataset and comparators. The validation set comprised %d experimentally measured single-point mutations in "
        "%d protein–DNA complexes (%d structures), each scored with FoldX 5.1 AnalyseComplex on repaired complexes "
        "(5 replicates). Variants with a measured binding loss of at least 1.0 kcal/mol were treated as disruptive "
        "(%d disruptive, %d non-disruptive). FoldX DNA binding energies were compared against structure-only "
        "comparators that need no energy calculation: the number of heavy-atom contacts between the residue and DNA, "
        "the minimum residue–DNA distance, interface geometry, substitution severity (Grantham score) and loss of "
        "charge. Intervals are 95%% bootstrap intervals (%s draws)." % (
            pr["n_variants"], pr["n_systems"], N_DNA_STRUCTURES, pr["n_disruptive_1p0"], pr["n_nondisruptive"],
            "{:,}".format(pr["draws"])),
        "Overall performance. FoldX DNA binding energy showed a weak rank association with measured affinity change "
        "(Spearman ρ = %s, 95%% CI %s; ROC AUC %s, %s). DNA contact count alone reached ROC AUC %s %s, so FoldX added "
        "%s (95%% CI %s). Conditioning on contact count left a partial correlation of only ρ = %s (95%% CI %s). The "
        "other comparators gave ROC AUC %s (minimum DNA distance), %s (interface geometry), %s (Grantham score) and "
        "%s (charge loss). The FoldX result was stable across disruption thresholds (ROC AUC %s at 1.5 and %s at 2.0 "
        "kcal/mol) and when each complex was left out in turn (lowest ρ = %s, lowest ROC AUC = %s across %d folds). "
        "Restricting to residues within 4.5 Å of DNA (n = %d, %d complexes) did not help (ρ = %s, ROC AUC %s; partial "
        "correlation given contacts %s)." % (
            f3(pt["rho"]), ci(c["rho"]), f3(pt["auroc"]), ci(c["auroc"]), f3(pt["auroc_contact_count"]),
            ci(c["auroc_contact_count"]), sg(pt["dauroc_vs_contact_count"], 3), ci(c["dauroc_vs_contact_count"]),
            f3(pt["partial_rho_given_contacts"]), ci(c["partial_rho_given_contacts"]), f3(pt["auroc_min_dist_dna"]),
            f3(pt["auroc_interface_geom"]), f3(pt["auroc_grantham"]), f3(pt["auroc_charge_loss"]),
            f3(pr["threshold_sensitivity"]["1.5"]["auroc"]), f3(pr["threshold_sensitivity"]["2.0"]["auroc"]),
            f3(pr["R1"]["min_rho"]), f3(pr["R1"]["min_auroc"]), pr["R1"]["n_folds"], i45["n_variants"], i45["n_systems"],
            f3(i45["point"]["rho"]), f3(i45["point"]["auroc"]), f3(i45["point"]["partial_rho_given_contacts"])),
        "Alanine versus non-alanine substitutions. The weak signal came entirely from alanine scans (n = %d; ρ = %s, "
        "95%% CI %s; ROC AUC %s, %s). Non-alanine substitutions, which make up nearly all clinical missense variants, "
        "showed no association (n = %d; ρ = %s, 95%% CI %s; ROC AUC %s, %s)." % (
            ala["n_variants"], f3(ala["rho"]), ci(ala["rho_ci95"]), f3(ala["auroc"]), ci(ala["auroc_ci95"]),
            non["n_variants"], f3(non["rho"]), ci(non["rho_ci95"]), f3(non["auroc"]), ci(non["auroc_ci95"])),
        "Homology. Several complexes share closely related proteins. Merging all complexes whose proteins share at "
        "least 30%% sequence identity into %d clusters and resampling whole clusters left the estimates unchanged "
        "(ρ = %s, 95%% CI %s; ROC AUC %s, %s)." % (
            DNA["n_homology_clusters"], f3(hom["rho"]), ci(hom["rho_ci95"]), f3(hom["auroc"]), ci(hom["auroc_ci95"])),
        "Scope adopted in COMAVI. DNA contact geometry is reported by default for residues near DNA. FoldX DNA "
        "scoring is available only on request and returns a single qualitative call, predicted weaker DNA binding "
        "(FoldX DNA binding ΔΔG ≥ %.1f kcal/mol), and only for alanine substitutions at residues with a heavy atom "
        "within %.1f Å of DNA. Replicate energies and magnitudes are withheld. All other variants are reported as not "
        "interpretable by this calculation, and the call is never an input to either priority score. The "
        "alanine-only restriction was adopted after the prespecified analysis and is conservative: it removes output "
        "only where no signal was found." % (fs["flag_threshold_kcal_mol"], fs["interface_cutoff_angstrom"]),
    ]


def section5():
    import itertools
    from statistics import mean  # noqa: F401
    z3 = ZN["gates"]["Z3"]["metrics"]
    sub = z3["subcohorts"]
    ph = ZN["post_hoc_diagnostic"]
    pi = ph["post_hoc_paired_variant_inference"]

    def rank(v):
        s = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[s[j + 1]] == v[s[i]]:
                j += 1
            for k in range(i, j + 1):
                r[s[k]] = (i + j) / 2 + 1
            i = j + 1
        return r

    def spearman(a, b):
        ra, rb = rank(a), rank(b)
        ma, mb = sum(ra) / len(ra), sum(rb) / len(rb)
        num = sum((x - ma) * (y - mb) for x, y in zip(ra, rb))
        den = (sum((x - ma) ** 2 for x in ra) * sum((y - mb) ** 2 for y in rb)) ** 0.5
        return num / den

    def auroc(y, s):
        pos = [v for v, t in zip(s, y) if t]
        negs = [v for v, t in zip(s, y) if not t]
        return sum((p > q) + 0.5 * (p == q) for p, q in itertools.product(pos, negs)) / (len(pos) * len(negs))

    def metrics(rows):
        e = [float(r["exp_destabilization"]) for r in rows]
        y = [r["is_destabilizing_exp"] == "True" for r in rows]
        ap = [float(r["ddg_stripped_apo"]) for r in rows]
        ho = [float(r["ddg_holo"]) for r in rows]
        # rounded to the 4 decimals of the committed adjudication record before display (as Fig 8 does)
        return dict(n=len(rows), npos=sum(y), nlig=sum(r["is_zn_ligand"] == "True" for r in rows),
                    rho_apo=round(spearman(ap, e), 4), rho_holo=round(spearman(ho, e), 4),
                    auc_apo=round(auroc(y, ap), 4), auc_holo=round(auroc(y, ho), 4))

    groups = [("ZNF292 (Domainome C2H2)", [r for r in ARM2 if r["gene"] == "ZNF292"], None),
              ("ZNF711 (Domainome C2H2)", [r for r in ARM2 if r["gene"] == "ZNF711"], None),
              ("FEZF1 (Domainome C2H2)", [r for r in ARM2 if r["gene"] == "FEZF1"], None),
              ("Domainome C2H2, pooled", [r for r in ARM2 if r["arm_subcohort"] == "arm2a_domainome_c2h2"],
               pi["arm2a_c2h2_n30"]["delta_auroc_perm_p_two_sided"]),
              ("Crystal 2OCJ p53", [r for r in ARM2 if r["arm_subcohort"] == "arm2b_crystal_2ocj"], None),
              ("All 4 cohorts, pooled", ARM2, pi["pooled_all_n58"]["delta_auroc_perm_p_two_sided"])]
    M = {g: metrics(rows) for g, rows, _ in groups}
    # the recomputed subcohort metrics must reproduce the committed adjudication record
    for g, key in (("Domainome C2H2, pooled", "arm2a_domainome_c2h2"), ("Crystal 2OCJ p53", "arm2b_crystal_2ocj")):
        s = sub[key]
        assert (M[g]["n"], round(M[g]["auc_apo"], 4), round(M[g]["auc_holo"], 4), round(M[g]["rho_apo"], 4),
                round(M[g]["rho_holo"], 4)) == (s["n"], s["auroc_stripped_apo"], s["auroc_holo"], s["rho_stripped_apo"], s["rho_holo"]), g
    P = M["All 4 cohorts, pooled"]
    assert (P["n"], round(P["auc_apo"], 4), round(P["auc_holo"], 4), round(P["rho_apo"], 4), round(P["rho_holo"], 4)) == \
        (z3["n_total"], z3["auroc_stripped_apo"], z3["auroc_holo"], z3["rho_stripped_apo"], z3["rho_holo"])
    assert all(M[g]["auc_holo"] > M[g]["auc_apo"] for g, _, _ in groups)
    rows = []
    for g, _, p in groups:
        m = M[g]
        rows.append([g, "%d (%d / %d)" % (m["n"], m["npos"], m["nlig"]), "%s → %s" % (neg(f3(m["rho_apo"])), neg(f3(m["rho_holo"]))),
                     "%s → %s" % (f3(m["auc_apo"]), f3(m["auc_holo"])), "%s%s" % (pfmt(p), "*") if p is not None else "—"])
    rows.append(["Pooled Δρ (4-target cluster bootstrap 95% CI)", "%d (%d / %d)" % (P["n"], P["npos"], P["nlig"]), "%s %s" % (sg(z3["delta_rho"], 3), ci(z3["delta_rho_ci95"])),
                 sg(pi["pooled_all_n58"]["delta_auroc"], 3), "%s*" % pfmt(pi["pooled_all_n58"]["delta_rho_perm_p_two_sided"])])
    tF = ("Table G. FoldX 5.1 with zinc removed versus zinc retained (Zn²⁺) across 4 experimental zinc-binding cohorts.",
          ["Cohort", "n (destabilizing / Zn ligands)", "Spearman ρ (Zn removed → retained)",
           "ROC AUC (Zn removed → retained)", "Paired p (Δ)*"], [2700, 1600, 1900, 1700, 1460], rows)
    tD_note = ("Destabilizing: measured abundance or unfolding effect classified as destabilizing in the source "
               "dataset. *Two-sided variant-level paired permutation p for ΔROC AUC (Δρ in the last row), computed post hoc and "
               "reported separately from the prespecified analysis; — , not computed for single targets.")

    a1 = {r["mutation"]: r for r in ARM1}
    negc = [float(r["ddg_holo"]) for r in ARM1 if r["role"] == "negative_control"]
    rz = ph["unmasked_zic3_gli3_binding"]["key_pathogenic_variants"]
    ols = ph["arm2b_2ocj_ols_calibration"]
    rmsd = ph["per_finger_ca_rmsd_angstrom"]
    cores = [rmsd[k] for k in ("ZF2_295_324", "ZF3_328_354", "ZF4_358_384", "ZF5_388_415")]
    rescue = ZN["gates"]["Z2"]["metrics"]["rescue"]
    assert len(negc) == 8 and max(negc) < 2.0
    assert ph["post_repair_zn_coordination"]["zic3_monomer_holo"]["pockets"]["ZF1"]["HIS286:NE2"] == 2.066
    p = [
        "Design. FoldX 5.1 energies were computed twice on otherwise identical structures: once with structural Zn²⁺ "
        "ions retained and once with them removed. Four experimental cohorts were used: 3 C2H2 zinc-finger domains "
        "from Human Domainome 1.0 abundance data [7] (ZNF292, ZNF711 and FEZF1, 10 variants each, on AlphaFold 3 "
        "models with zinc) and urea denaturation of the p53 DNA-binding domain [8] on the crystal structure 2OCJ [9]. "
        "Table G gives per-cohort results. Retaining zinc improved ROC AUC in every cohort. The prespecified pooled "
        "test on rank correlation, which resampled the 4 targets, gave Δρ = %s with a wide interval (95%% CI %s) "
        "because only 4 clusters were available; variant-level paired permutation tests, computed post hoc, supported "
        "the improvement in discrimination (pooled ΔROC AUC %s, p = %s; Domainome C2H2 %s, p = %s)." % (
            sg(z3["delta_rho"], 3), ci(z3["delta_rho_ci95"]), sg(pi["pooled_all_n58"]["delta_auroc"], 3),
            f3(pi["pooled_all_n58"]["delta_auroc_perm_p_two_sided"]), sg(pi["arm2a_c2h2_n30"]["delta_auroc"], 3),
            f3(pi["arm2a_c2h2_n30"]["delta_auroc_perm_p_two_sided"])),
        "ZIC3 rescue. In the ZIC3 zinc fingers 1–5 (17 variants: 9 pathogenic and 8 negative controls), FoldX without "
        "zinc gave only +1.64 kcal/mol for the zinc ligand C253S on the original metal-free benchmark model and %s on "
        "an AlphaFold 3 model predicted without zinc, and gave negative values for the ligand H281Y (−0.59 and %s). With "
        "zinc retained, both were strongly destabilizing (%s and %s kcal/mol). H286, annotated clinically as a "
        "trafficking residue, is the fourth zinc ligand of finger 1 (His286 Nε2–Zn %s Å after repair), which explains "
        "the large value for H286R with zinc retained (%s kcal/mol). All 8 negative controls stayed below 2.0 kcal/mol "
        "with zinc retained (%s to %s kcal/mol)." % (
            sg(rescue["C253S"]["ddg_apo"]), sg(rescue["H281Y"]["ddg_apo"]), sg(float(a1["C253S"]["ddg_holo"])),
            sg(float(a1["H281Y"]["ddg_holo"])), f2(ph["post_repair_zn_coordination"]["zic3_monomer_holo"]["pockets"]["ZF1"]["HIS286:NE2"]),
            sg(float(a1["H286R"]["ddg_holo"])), sg(min(negc)), sg(max(negc))),
        "Magnitude on 2OCJ. For the 27 variants of 2OCJ that do not coordinate zinc, FoldX energies with zinc retained "
        "tracked measured unfolding nearly 1:1 (least-squares slope %s, r = %s). The single zinc ligand, C242S, was "
        "overpredicted %s-fold (%s vs. %s kcal/mol measured), because removing a coordinating cysteine adds a large "
        "partial-covalent coordination term. COMAVI therefore uses zinc-retained FoldX energies for ranking only, "
        "marks raw energies whenever the partial-covalent term is non-zero, and excludes them from ISDS-v1." % (
            f2(ols["non_ligands_n27_holo"]["slope"]), f3(ols["non_ligands_n27_holo"]["r"]), f2(ols["c242s_holo_to_exp_ratio"]),
            sg(ols["c242s_holo_kcal_mol"]), sg(ols["c242s_exp_kcal_mol"])),
        "Structure checks. AlphaFold 3 places the 5 ZIC3 fingers in different relative orientations with and without "
        "zinc, so superimposing the whole array gives a large Cα RMSD (%s Å). The individual fingers are preserved: "
        "fingers 2–5 differ by only %s–%s Å, and finger 1 by %s Å, reflecting local relaxation of its unusually long "
        "loop. After structure repair, every zinc ion was retained and all 20 coordinating atoms in the ZIC3 monomer "
        "lay 1.9–2.6 Å from zinc." % (
            f2(rmsd["full_zf1_zf5_251_415"]), f2(min(cores)), f2(max(cores)), f2(rmsd["ZF1_251_288"])),
        "Clash parsing. Binding energies for the ZIC3–GLI3 complex were first unavailable because the FoldX summary "
        "output used by the parser omits inter-chain clashes, so the parser fell back to the clash energy of the whole "
        "monomer (75.79 kcal/mol) and rejected the wild type. Reading inter-chain clashes from the FoldX interaction "
        "output (Interaction_*_AC.fxout) instead showed a clean interface (%s kcal/mol inter-chain clash) and recovered "
        "the expected binding loss for K405E (%s ± %s kcal/mol with zinc retained vs. %s without). COMAVI now reads "
        "clashes only from the interaction output and refuses the summary file." % (
            f2(rz["K405E"]["gli3_wt_vdw_clash_holo"]), sg(rz["K405E"]["ddg_bind_holo"]), f2(rz["K405E"]["ddg_bind_holo_sd"]),
            sg(rz["K405E"]["ddg_bind_af3_apo"], 3)),
        "Records. The prespecified analysis plans, decisions and full results are in the COMAVI repository "
        "(https://github.com/la424/comavi, main branch, release %s): Architecture Decision Record (ADR) 0021 "
        "(protein–DNA binding; validation/dna_axis_beta1/), ADR 0022 (zinc-binding proteins; validation/zn_pilot/), "
        "ADR 0023 (machine-learning predictors and 2× scale; validation/open_backend_benchmark/) and ADR 0024 "
        "(ISDS-v2; validation/isds_v2/). The governance records are docs/v8/adr/0021-dna-axis-beta1-adjudication-D2b.md "
        "and docs/v9/ADR_0022–0024." % RELEASE_TAG,
    ]
    return p, tF, tD_note


def section6_antisymmetry():
    """Two-stratum thermodynamic antisymmetry audit across FoldX 5.1, ThermoMPNN and StaB-ddG."""
    assert len(ANTISYM) == 20
    by = {(r["stratum"], r["engine"], r["scale"]): r for r in ANTISYM}
    fx_m = by[("Monomer fold (1JNX)", "FoldX 5.1", "raw (kcal/mol)")]
    tm_r = by[("Monomer fold (1JNX)", "ThermoMPNN", "raw")]
    tm_2 = by[("Monomer fold (1JNX)", "ThermoMPNN", "2x-scaled (ADR 0023)")]
    sf_2 = by[("Monomer fold (1JNX)", "StaB-ddG (fold)", "2x-scaled (ADR 0023)")]
    fx_b = by[("Binding, all (1BRS+2HHB+1JTG)", "FoldX 5.1", "raw (kcal/mol)")]
    sb_2 = by[("Binding, all (1BRS+2HHB+1JTG)", "StaB-ddG (bind)", "2x-scaled (ADR 0023)")]
    fx_h = by[("Binding, non-1BRS held out (2HHB+1JTG)", "FoldX 5.1", "raw (kcal/mol)")]
    sb_h = by[("Binding, non-1BRS held out (2HHB+1JTG)", "StaB-ddG (bind)", "2x-scaled (ADR 0023)")]

    def _p(val):
        return "—" if not val else pfmt(float(val))

    def _bias_ci(r_):
        lo, hi = float(r_["ci95_low"]), float(r_["ci95_high"])
        return "%s [%s, %s]" % (sg(float(r_["bias_mean"]), 3), f3(lo), f3(hi))

    rows = []
    strata_order = [
        ("Monomer fold (1JNX)", "Monomer fold stratum: BRCA1 BRCT (1JNX, n = 10)"),
        ("Binding, all (1BRS+2HHB+1JTG)", "Binding stratum: all 3 complexes (1BRS + 2HHB + 1JTG, n = 53)"),
        ("Binding, non-1BRS held out (2HHB+1JTG)", "Binding stratum: held-out non-1BRS complexes (2HHB + 1JTG, n = 29)"),
        ("Binding: Barnase-barstar (1BRS, SKEMPI train)", "Per-complex: Barnase–barstar (1BRS, n = 24; SKEMPI train)"),
        ("Binding: Hb tetramer (2HHB)", "Per-complex: Hemoglobin tetramer (2HHB, n = 5)"),
        ("Binding: TEM1-BLIP (1JTG, SKEMPI test)", "Per-complex: TEM1–BLIP (1JTG, n = 24; SKEMPI test)"),
    ]
    for st_key, sub_lab in strata_order:
        rows.append(("sub", sub_lab))
        scale_disp = {"raw (kcal/mol)": "raw, kcal/mol", "2x-scaled (ADR 0023)": "2× scaled"}
        for r_ in [x for x in ANTISYM if x["stratum"] == st_key]:
            rows.append([
                "%s (%s)" % (r_["engine"], scale_disp.get(r_["scale"], r_["scale"])),
                r_["n"],
                neg("%s / %s" % (f3(float(r_["r_pearson"])), f3(float(r_["r_spearman"])))),
                _bias_ci(r_),
                "%s / %s" % (_p(r_["t_p"]), _p(r_["wilcoxon_p"])),
                f3(float(r_["max_abs_sum"])),
            ])
    tH = ("Table H. Thermodynamic antisymmetry audit (forward + reverse ΔΔG) for FoldX 5.1, ThermoMPNN and StaB-ddG "
          "across the monomer-fold (n = 10) and protein–protein binding (n = 53) calibration strata.",
          ["Engine (scale)", "n", "r / ρ (fwd vs. rev)", "Mean bias (95% CI)", "p (t / Wilcoxon)", "Max |fwd + rev|"],
          [2600, 560, 1500, 2100, 1400, 1200], rows)
    p = [
        "Design. Thermodynamic state-function consistency requires ΔΔG(WT → mut) + ΔΔG(mut → WT) = 0, with forward "
        "and reverse predictions perfectly anti-correlated (r = −1) and zero mean sum (bias = 0). Forward and reverse "
        "pairs were evaluated on all 63 calibration mutations across two strata using identical FoldX-repaired mutant "
        "structures for reverse calls: monomer fold on BRCA1 BRCT (1JNX, n = 10) and partner binding on 3 complexes "
        "(1BRS, n = 24; 2HHB, n = 5; 1JTG, n = 24; n = 53 total, n = 29 excluding SKEMPI-train 1BRS). Machine-learning "
        "reverse passes ran deterministically on CPU (seed 42; 20 Monte Carlo dropout samples for StaB-ddG; 146 calls "
        "committed in validation/antisymmetry/out/ml_antisymmetry_146.jsonl alongside foldx_antisymmetry_63.csv).",
        "Two-stratum findings (Table H). On monomer folding (1JNX, n = 10), FoldX 5.1 showed strong anti-correlation "
        "(r = %s) and small non-significant mean bias (%s kcal/mol, t-test p = %s), and StaB-ddG fold was identically "
        "antisymmetric (r = −1.000, mean bias %s kcal/mol) because its backbone representation is fixed between paired "
        "calls. By contrast, ThermoMPNN exhibited a significant destabilizing bias (r = %s; raw mean sum %s kcal/mol, "
        "t-test p = %s, Wilcoxon p = %s; %s kcal/mol after 2× scaling), consistent with the known tendency of "
        "forward-trained stability predictors to over-predict destabilization on reverse mutations. On protein–protein "
        "binding (n = 53), both FoldX 5.1 (r = %s, mean sum %s kcal/mol, p = %s; non-1BRS held out r = %s, mean sum "
        "%s kcal/mol, p = %s) and StaB-ddG binding (r = %s, 2×-scaled mean sum %s kcal/mol, p = %s; non-1BRS r = %s, "
        "2× mean sum %s kcal/mol, p = %s) closely respected antisymmetry. Specifically, StaB-ddG binding yields exact "
        "0.000 sums on 1BRS and 2HHB because each complex fits in a single forward pass, whereas 1JTG (length L = 427 "
        "residues, N = 24 mutations; chunk limit M = 10,000 // 427 = 23 < 24) splits into 2 chunks per Monte Carlo "
        "dropout draw, producing unbiased zero-mean Monte Carlo scatter (p = 0.58)." % (
            neg(f3(float(fx_m["r_pearson"]))), sg(float(fx_m["bias_mean"]), 3), pfmt(float(fx_m["t_p"])),
            f3(float(sf_2["bias_mean"])),
            neg(f3(float(tm_r["r_pearson"]))), sg(float(tm_r["bias_mean"]), 3), pfmt(float(tm_r["t_p"])),
            pfmt(float(tm_r["wilcoxon_p"])), sg(float(tm_2["bias_mean"]), 3),
            neg(f3(float(fx_b["r_pearson"]))), sg(float(fx_b["bias_mean"]), 3), pfmt(float(fx_b["t_p"])),
            neg(f3(float(fx_h["r_pearson"]))), sg(float(fx_h["bias_mean"]), 3), pfmt(float(fx_h["t_p"])),
            neg(f3(float(sb_2["r_pearson"]))), sg(float(sb_2["bias_mean"]), 3), pfmt(float(sb_2["t_p"])),
            neg(f3(float(sb_h["r_pearson"]))), sg(float(sb_h["bias_mean"]), 3), pfmt(float(sb_h["t_p"]))),
    ]
    note = ("Bias is the mean of ΔΔG_fwd + ΔΔG_rev (kcal/mol); 0 indicates exact thermodynamic antisymmetry. "
            "StaB-ddG rows with zero variance across pairs have exact r = −1.000 and bias = 0.000; t and Wilcoxon "
            "p-values are omitted (—). Source: validation/antisymmetry/out/antisymmetry_two_stratum_summary.csv.")
    return p, tH, note


REFS = [
    "Schymkowitz J, Borg J, Stricher F, Nys R, Rousseau F, Serrano L. The FoldX web server: an online force field. Nucleic Acids Res. 2005;33(Web Server issue):W382–W388. doi:10.1093/nar/gki387",
    "Delgado J, Radusky LG, Cianferoni D, Serrano L. FoldX 5.0: working with RNA, small molecules and a new graphical interface. Bioinformatics. 2019;35(20):4168–4169. doi:10.1093/bioinformatics/btz184",
    "Dieckhaus H, Brocidiacono M, Randolph NZ, Kuhlman B. Transfer learning to leverage larger datasets for improved prediction of protein stability changes. Proc Natl Acad Sci U S A. 2024;121(6):e2314853121. doi:10.1073/pnas.2314853121",
    "Deng A, Householder K, Wu F, Thrun S, Garcia KC, Trippe B. Predicting mutational effects on protein binding from folding energy. In: Proceedings of the 42nd International Conference on Machine Learning (ICML), PMLR 267:13129–13151; 2025. arXiv:2507.05502.",
    "Jankauskaitė J, Jiménez-García B, Dapkūnas J, Fernández-Recio J, Moal IH. SKEMPI 2.0: an updated benchmark of changes in protein–protein binding energy, kinetics and thermodynamics upon mutation. Bioinformatics. 2019;35(3):462–469. doi:10.1093/bioinformatics/bty635",
    "Tsuboyama K, Dauparas J, Chen J, Laine E, Mohseni Behbahani Y, Weinstein JJ, et al. Mega-scale experimental analysis of protein folding stability in biology and design. Nature. 2023;620(7973):434–444. doi:10.1038/s41586-023-06328-6",
    "Beltran A, Jiang X, Shen Y, Lehner B. Site-saturation mutagenesis of 500 human protein domains. Nature. 2025;637(8047):885–894. doi:10.1038/s41586-024-08370-4",
    "Bullock AN, Henckel J, DeDecker BS, Johnson CM, Nikolova PV, Proctor MR, et al. Thermodynamic stability of wild-type and mutant p53 core domain. Proc Natl Acad Sci U S A. 1997;94(26):14338–14342. doi:10.1073/pnas.94.26.14338",
    "Wang Y, Rosengarth A, Luecke H. Structure of the human p53 core domain in the absence of DNA. Acta Crystallogr D Biol Crystallogr. 2007;63(Pt 3):276–281. doi:10.1107/S0907444906048499",
]

SECTIONS = [
    "Open-source machine-learning predictor diagnostics, assembled-complex ablation and energy cutoff sweep",
    "Training-set overlap audit, homology-excluded sensitivity analyses and pinned checkpoints",
    "Open priority score (ISDS-v2) diagnostics and score separation",
    "Protein–DNA binding evaluation",
    "Zinc-binding protein (holo-Zn²⁺) evaluation",
    "Thermodynamic antisymmetry audit (FoldX 5.1, ThermoMPNN and StaB-ddG)",
]


def main(argv=None):
    ap = argparse.ArgumentParser(description="Build S4 Text from committed records.")
    ap.add_argument("--out", type=Path, default=DEFAULT_DST, help="output .docx (default: build/si/S4_Text.docx)")
    ap.add_argument("--compare", type=Path, help="fail unless the output is byte-identical to this .docx")
    ap.add_argument("--approved-text", type=Path,
                    help="approved v13 manuscript text module (v13_text.py) for the homology/DNA-count cross-check")
    args = ap.parse_args(argv)
    DST = str(args.out)
    Path(DST).parent.mkdir(parents=True, exist_ok=True)

    for rel, s in DOC_VALUES:
        assert s in open(REPO + "/" + rel, encoding="utf-8").read(), (rel, s)
    if args.approved_text:
        src_txt = args.approved_text.read_text(encoding="utf-8")
        assert all(s in src_txt for s in HOMOLOGY_NOTE_STRINGS) and N_DNA_STRUCTURES_STRING in src_txt
        print("approved-text cross-check: PASS")
    else:
        print("approved-text cross-check: skipped (pass --approved-text to run it)")

    zin = zipfile.ZipFile(SRC)
    xml = zin.read("word/document.xml").decode("utf-8")
    pre, items, post = split_body(xml)
    X = [x for _, x in items]
    tx = [ptext(x) for x in X]
    assert tx[0].startswith("S1 Text.") and items[1][0] == "w:tbl" and tx[3] == "Terminology bridge"
    assert tx[13].startswith("Table A.") and items[14][0] == "w:tbl" and tx[36] == "References" and tx[37].startswith("1. ")
    title_t, contents_tbl, spacer, head_t, body_t, cap_t, data_tbl, refs_head, ref_t = \
        X[0], X[1], X[2], X[5], X[6], X[13], X[14], X[36], X[37]
    assert spacer == X[15] == X[20]  # the empty spacer paragraph S1 places after every table

    out = [like(title_t, TITLE)]
    out.append(table(contents_tbl, [1728, 7632], ["Section", "Title"],
                     [["Section %d" % (i + 1), s] for i, s in enumerate(SECTIONS)], sz=18))
    out.append(spacer)

    def sec(i):
        out.append(like(head_t, "Section %d. %s" % (i, SECTIONS[i - 1])))

    def tbl(spec, note=None):
        cap, header, widths, rows = spec
        out.append(like(cap_t, cap))
        out.append(table(data_tbl, widths, header, rows))
        if note:
            out.append(like(body_t, note))
        out.append(spacer)

    p, tA, p2, p3, tB, p4, p5, tC1, p6 = section1()
    sec(1); out += [like(body_t, s) for s in p]; tbl(tA); out += [like(body_t, s) for s in p2]
    out += [like(body_t, s) for s in p3]; tbl(tB); out += [like(body_t, s) for s in p4]
    out += [like(body_t, s) for s in p5]; tbl(tC1); out += [like(body_t, s) for s in p6]
    p, tC, p2, p3, tD = section2()
    sec(2); out += [like(body_t, s) for s in p]; tbl(tC); out += [like(body_t, s) for s in p2]
    out += [like(body_t, s) for s in p3]; tbl(tD)
    p, tE = section3()
    sec(3); out += [like(body_t, s) for s in p[:1]]; tbl(tE); out += [like(body_t, s) for s in p[1:]]
    sec(4); out += [like(body_t, s) for s in section4()]
    p, tF, note = section5()
    sec(5); out += [like(body_t, s) for s in p[:1]]; tbl(tF, note); out += [like(body_t, s) for s in p[1:]]
    p, tH, noteH = section6_antisymmetry()
    sec(6); out += [like(body_t, s) for s in p]; tbl(tH, noteH)
    # tables are lettered A-H in order of appearance, each captioned exactly once
    caps = [ptext(x)[:8] for x in out if ptext(x).startswith("Table ")]
    assert caps == ["Table %s." % c for c in "ABCDEFGH"], caps
    out.append(refs_head)
    out += [like(ref_t, "%d. %s" % (i + 1, r)) for i, r in enumerate(REFS)]

    # citations [1]-[9] must appear in first-citation order
    body = "\n".join(ptext(x) for x in out[:-len(REFS) - 1])
    order = []
    for g in re.findall(r"\[(\d+(?:,\d+)*)\]", body):
        for n in map(int, g.split(",")):
            if n not in order:
                order.append(n)
    assert order == list(range(1, len(REFS) + 1)), order
    write_docx(SRC, DST, pre + "".join(out) + post)
    print("wrote", DST, "-", len(out), "body items")
    if args.compare:
        same = Path(DST).read_bytes() == args.compare.read_bytes()
        print(("PASS" if same else "FAIL") + f": S4_Text.docx {'matches' if same else 'differs from'} {args.compare}")
        return 0 if same else 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
