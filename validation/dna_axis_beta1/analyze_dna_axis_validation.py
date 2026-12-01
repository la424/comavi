"""Pre-registered analysis of the dna-axis-beta1 validation run.

Implements analysis_plans/DNA_axis_beta1_analysis_plan.yaml (locked 2026-11-18)
plus amendment A1 (decision-rule clarification, see AMENDMENT_A1 below). Written
and tested on synthetic data before any FoldX result on the validation set
existed; its SHA-256 is recorded in PAYLOAD_SHA256SUMS.txt.

Usage:
  python analyze_dna_axis_validation.py --results <unzipped results dir> --out <report dir>

Operational definitions fixed here (not stated numerically in the plan):
  contact_count   = number of (mutated-residue heavy atom, DNA heavy atom) pairs
                    within 4.5 A, summed over every mutated copy, on the repaired view
  min_dist_dna    = minimum heavy-atom distance to DNA over mutated copies (repaired view)
  interface strata use the frozen-set flags (computed on the analysis view before
                    the run); agreement with the repaired-view recomputation is reported
  charge_loss     = wild type R or K and mutant neither R nor K
  AUROC           = Mann-Whitney statistic, ties counted 1/2
  homology merge  = single linkage over systems; two systems merge if any pair of
                    their mutated protein chains reaches >= 30 % identity
                    (local alignment, BLOSUM62, gap open -11 / extend -1;
                    identities / length of the shorter chain)
"""
from __future__ import annotations

import argparse, hashlib, json, sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import rankdata, pearsonr

HERE = Path(__file__).resolve().parent
SEED, DRAWS = 20261117, 10000
TIERS = [("strong", 0.45, 0.75), ("moderate", 0.30, 0.65), ("weak", 0.15, 0.58)]
TIER_RANK = {"none": 0, "weak": 1, "moderate": 2, "strong": 3}
AMENDMENT_A1 = (
    "D2b applies when the primary population or the 4.5 A interface stratum reaches at least the weak "
    "tier with R1-R3 but the conditions for D1/D2 are not met (for example a moderate tier that fails G6). "
    "D2 applies whenever D1 is not met and the interface stratum meets its own D1-type conditions.")
DNA_RES = {"DA", "DT", "DG", "DC", "DI", "DU", "A", "T", "G", "C"}


# ---------------------------------------------------------------- inputs
def load_results(d: Path) -> pd.DataFrame:
    rows = []
    for f in sorted((d / "results").glob("*.json")):
        r = json.loads(f.read_text())
        rows.append({"variant_id": r["variant_id"], "x": r["dna_binding_ddg_kcal_mol"],
                     "sd": r["dna_binding_ddg_sd_kcal_mol"], "fold": r.get("complex_folding_with_dna_ddg_kcal_mol"),
                     "view_sha256": r.get("view_sha256"), "state": r.get("coordinate_state")})
    return pd.DataFrame(rows)


def read_pdb(path: Path) -> pd.DataFrame:
    rec = []
    for ln in path.read_text().splitlines():
        if ln.startswith(("ATOM", "HETATM")):
            el = ln[76:78].strip() or ln[12:16].strip()[0]
            if el.upper() == "H":
                continue
            rec.append((ln[21], ln[22:27].strip(), ln[17:20].strip(),
                        float(ln[30:38]), float(ln[38:46]), float(ln[46:54])))
    return pd.DataFrame(rec, columns=["chain", "resseq", "resname", "x", "y", "z"])


def geometry(specs: pd.DataFrame, view_of) -> pd.DataFrame:
    out, cache = [], {}
    for _, s in specs.iterrows():
        p = view_of(s)
        if p not in cache:
            cache[p] = read_pdb(p) if p.exists() else None
        a = cache[p]
        if a is None:
            out.append({"variant_id": s.variant_id, "contact_count": np.nan, "min_dist_dna": np.nan}); continue
        dna = a[a.chain.isin(list(s.dna_chains)) & a.resname.isin(DNA_RES)][["x", "y", "z"]].to_numpy()
        n, dmin = 0, np.inf
        for ch in s.mutated_chains:
            res = a[(a.chain == ch) & (a.resseq == str(s.residue_number))][["x", "y", "z"]].to_numpy()
            if len(res) == 0 or len(dna) == 0:
                continue
            d = np.sqrt(((res[:, None, :] - dna[None, :, :]) ** 2).sum(-1))
            n += int((d <= 4.5).sum()); dmin = min(dmin, float(d.min()))
        out.append({"variant_id": s.variant_id, "contact_count": n, "min_dist_dna": dmin if np.isfinite(dmin) else np.nan})
    return pd.DataFrame(out)


def chain_sequences(path: Path, chains: str) -> list[str]:
    three = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H",
             "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P", "SER": "S", "THR": "T", "TRP": "W",
             "TYR": "Y", "VAL": "V", "MSE": "M"}
    a = read_pdb(path).drop_duplicates(["chain", "resseq"])
    return ["".join(three.get(r, "X") for r in a[a.chain == c].resname) for c in chains]


def homology_clusters(frozen: pd.DataFrame, specs: pd.DataFrame, views: Path) -> dict:
    from Bio import Align
    from Bio.Align import substitution_matrices
    al = Align.PairwiseAligner(mode="local", substitution_matrix=substitution_matrices.load("BLOSUM62"),
                               open_gap_score=-11, extend_gap_score=-1)
    sp = specs.merge(frozen[["variant_id", "system_id"]], on="variant_id")
    seqs = {}
    for sysid, g in sp.groupby("system_id"):
        ss = set()
        for (view, chains), _ in g.groupby(["view", "mutated_chains"]):
            ss.update(q for q in chain_sequences(views / view, chains) if len(q) >= 20)
        seqs[sysid] = sorted(ss)

    def ident(a, b):
        c = al.align(a, b)[0].counts()
        return c.identities / min(len(a), len(b))

    ids = sorted(seqs); parent = {i: i for i in ids}
    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i
    pairs = []
    for i, a in enumerate(ids):
        for b in ids[i + 1:]:
            best = max((ident(p, q) for p in seqs[a] for q in seqs[b]), default=0.0)
            if best >= 0.30:
                parent[find(a)] = find(b); pairs.append((a, b, round(best, 3)))
    return {"cluster": {i: find(i) for i in ids}, "merged_pairs": pairs}


# ---------------------------------------------------------------- metrics
def spearman(x, y):
    return float(np.corrcoef(rankdata(x), rankdata(y))[0, 1]) if len(x) > 2 else np.nan


def auroc(score, label):
    label = np.asarray(label, bool); n1, n0 = label.sum(), (~label).sum()
    if n1 == 0 or n0 == 0:
        return np.nan
    r = rankdata(score)
    return float((r[label].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def partial_spearman(x, y, z):
    rx, ry, rz = rankdata(x), rankdata(y), rankdata(z)
    Z = np.column_stack([np.ones_like(rz), rz])
    res = lambda v: v - Z @ np.linalg.lstsq(Z, v, rcond=None)[0]
    return float(np.corrcoef(res(rx), res(ry))[0, 1])


def avg_precision(score, label):
    o = np.argsort(-np.asarray(score), kind="mergesort"); l = np.asarray(label, bool)[o]
    if l.sum() == 0:
        return np.nan
    prec = np.cumsum(l) / np.arange(1, len(l) + 1)
    return float(prec[l].mean())


COMPARATORS = {"contact_count": 1, "min_dist_dna": -1, "interface_geom": 1, "grantham": 1, "charge_loss": 1}


def point_stats(d: pd.DataFrame, thr=1.0) -> dict:
    lab = d.y.to_numpy() >= thr
    s = {"rho": spearman(d.x, d.y), "auroc": auroc(d.x, lab)}
    for c, sign in COMPARATORS.items():
        if d[c].notna().all():
            s[f"auroc_{c}"] = auroc(sign * d[c].to_numpy(dtype=float), lab)
            s[f"dauroc_vs_{c}"] = s["auroc"] - s[f"auroc_{c}"]
    s["partial_rho_given_contacts"] = partial_spearman(d.x, d.y, d.contact_count) if d.contact_count.notna().all() else np.nan
    return s


def cluster_bootstrap(d: pd.DataFrame, unit: str, thr=1.0, draws=DRAWS, seed=SEED) -> dict:
    rng = np.random.default_rng(seed)
    groups = [g.index.to_numpy() for _, g in d.groupby(unit)]
    keys = list(point_stats(d, thr)); acc = {k: [] for k in keys}; valid = 0
    for _ in range(draws):
        idx = np.concatenate([groups[i] for i in rng.integers(0, len(groups), len(groups))])
        b = d.loc[idx].reset_index(drop=True)
        lab = b.y >= thr
        if lab.all() or (~lab).all():
            continue
        valid += 1
        for k, v in point_stats(b, thr).items():
            acc.setdefault(k, []).append(v)
    ci = {k: [float(np.nanpercentile(v, 2.5)), float(np.nanpercentile(v, 97.5))] for k, v in acc.items() if len(v)}
    return {"ci95": ci, "valid_draws": valid, "draws": draws}


def assign_tier(p: dict, ci: dict) -> str:
    if not (ci["rho"][0] > 0 and ci["auroc"][0] > 0.5):
        return "none"
    for name, rmin, amin in TIERS:
        if p["rho"] >= rmin and p["auroc"] >= amin:
            return name
    return "none"


def loso(d: pd.DataFrame, unit="system_id", thr=1.0) -> dict:
    folds = []
    for s in sorted(d[unit].unique()):
        r = d[d[unit] != s]
        folds.append({"left_out": s, "rho": spearman(r.x, r.y), "auroc": auroc(r.x, r.y >= thr)})
    f = pd.DataFrame(folds)
    return {"pass": bool((f.rho > 0).all() and (f.auroc > 0.5).all()), "min_rho": float(f.rho.min()),
            "min_auroc": float(f.auroc.min()), "n_folds": len(f)}


def evaluate(d: pd.DataFrame, name: str, prepared: pd.DataFrame | None, draws=DRAWS) -> dict:
    d = d.reset_index(drop=True)
    p = point_stats(d); bs = cluster_bootstrap(d, "system_id", draws=draws)
    out = {"population": name, "n_variants": len(d), "n_systems": int(d.system_id.nunique()),
           "n_disruptive_1p0": int((d.y >= 1.0).sum()), "n_nondisruptive": int((d.y < 1.0).sum()),
           "point": p, **bs}
    out["pearson_r"] = float(pearsonr(d.x, d.y)[0]); out["rmse"] = float(np.sqrt(((d.x - d.y) ** 2).mean()))
    out["average_precision"] = avg_precision(d.x, d.y >= 1.0)
    big = d[d.y.abs() >= 1.0]; out["sign_agreement_abs_ge_1"] = float((np.sign(big.x) == np.sign(big.y)).mean()) if len(big) else np.nan
    out["tier_before_gates"] = assign_tier(p, bs["ci95"])
    # robustness gates
    out["R1"] = loso(d)
    if prepared is not None:
        m = d.merge(prepared[["variant_id", "x"]].rename(columns={"x": "x_prep"}), on="variant_id")
        out["R2"] = {"rho_prepared_vs_repaired": spearman(m.x_prep, m.x), "n": len(m),
                     "pass": bool(len(m) == len(d) and spearman(m.x_prep, m.x) >= 0.60)}
    else:
        out["R2"] = {"pass": False, "note": "prepared-state results missing"}
    out["R3"] = {"median_replicate_sd": float(d.sd.median()), "pass": bool(d.sd.median() <= 0.5)}
    gates = out["R1"]["pass"] and out["R2"]["pass"] and out["R3"]["pass"]
    out["tier"] = out["tier_before_gates"] if gates else "none"
    # G6
    if out["n_systems"] >= 30:
        lb = bs["ci95"]["partial_rho_given_contacts"][0]
        out["G6"] = {"rule": "partial rho lower bound > 0 (>= 30 systems)", "lower_bound": lb, "pass": bool(lb > 0),
                     "dauroc_vs_contact_count": p.get("dauroc_vs_contact_count"),
                     "dauroc_ci95": bs["ci95"].get("dauroc_vs_contact_count")}
    else:
        dv = p.get("dauroc_vs_contact_count", np.nan)
        out["G6"] = {"rule": "paired AUROC difference >= 0 (< 30 systems; underpowered)", "point": dv,
                     "ci95": bs["ci95"].get("dauroc_vs_contact_count"), "pass": bool(dv >= 0)}
    # threshold sensitivity
    ts = {}
    for t in (1.5, 2.0):
        lab = d.y >= t
        if lab.sum() and (~lab).sum():
            b = cluster_bootstrap(d, "system_id", thr=t, draws=draws)
            ts[str(t)] = {"auroc": auroc(d.x, lab), "ci95": b["ci95"]["auroc"], "n_pos": int(lab.sum())}
    out["threshold_sensitivity"] = ts
    amin = dict((n, a) for n, _, a in TIERS).get(out["tier"])
    out["threshold_stable"] = bool(amin is not None and all(v["auroc"] >= amin and v["ci95"][0] > 0.5 for v in ts.values()))
    return out


def descriptive(d: pd.DataFrame, name: str, unit="system_id", draws=2000) -> dict:
    d = d.reset_index(drop=True)
    if len(d) < 5 or d[unit].nunique() < 3:
        return {"population": name, "n_variants": len(d), "note": "too small"}
    p = point_stats(d); bs = cluster_bootstrap(d, unit, draws=draws)
    return {"population": name, "n_variants": len(d), "n_units": int(d[unit].nunique()), "unit": unit,
            "rho": p["rho"], "rho_ci95": bs["ci95"].get("rho"), "auroc": p["auroc"], "auroc_ci95": bs["ci95"].get("auroc"),
            "tier_if_decisive": assign_tier(p, bs["ci95"]), "valid_draws": bs["valid_draws"]}


def decide(P: dict, I: dict) -> dict:
    q = lambda e: TIER_RANK[e["tier"]] >= 2 and e["G6"]["pass"]
    if q(P):
        return {"outcome": "D1_enable_quantitative", "tier": P["tier"]}
    if q(I):
        literal = TIER_RANK[P["tier"]] <= 1
        return {"outcome": "D2_enable_interface_only", "tier": I["tier"], "literal_plan_reading_agrees": literal}
    if TIER_RANK[P["tier"]] >= 1 or TIER_RANK[I["tier"]] >= 1:
        literal = P["tier"] == "weak" or I["tier"] == "weak"
        return {"outcome": "D2b_directional_flag_only", "literal_plan_reading_agrees": literal}
    return {"outcome": "D3_keep_disabled"}


# ---------------------------------------------------------------- main
def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--draws", type=int, default=DRAWS)
    a = ap.parse_args(); R, O = Path(a.results), Path(a.out); O.mkdir(parents=True, exist_ok=True)
    frozen = pd.read_csv(HERE / "dna_validation_set_v2.csv"); specs = pd.read_csv(HERE / "dna_axis_variant_specs.csv")
    G = {k: v for k, v in json.loads((HERE / "grantham_mavis_v7.json").read_text()).items()}
    gr = lambda w, m: 0 if w == m else G.get(w + m, G.get(m + w, np.nan))
    rep, prep = load_results(R / "repaired"), load_results(R / "prepared")
    single = load_results(R / "repaired_single_copy") if (R / "repaired_single_copy").exists() else pd.DataFrame()
    geo = geometry(specs, lambda s: R / "repaired_views" / (Path(s["view"]).stem + "_Repair.pdb"))
    df = (frozen.merge(specs[["variant_id", "wild_type_residue", "mutant_residue", "mutated_chains"]], on="variant_id")
          .merge(rep, on="variant_id", how="left").merge(geo, on="variant_id", how="left"))
    df["y"] = df.ddG
    df["grantham"] = [gr(w, m) for w, m in zip(df.wild_type_residue, df.mutant_residue)]
    df["charge_loss"] = (df.wild_type_residue.isin(["R", "K"]) & ~df.mutant_residue.isin(["R", "K"])).astype(int)
    df["interface_geom"] = (df.min_dist_dna <= 4.5).astype(float)
    missing = df[df.x.isna()].variant_id.tolist()
    report = {"plan": "DNA_axis_beta1_analysis_plan.yaml (locked 2026-11-18)", "amendment_A1": AMENDMENT_A1,
              "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
              "frozen_set_sha256": hashlib.sha256((HERE / "dna_validation_set_v2.csv").read_bytes()).hexdigest(),
              "n_frozen": len(frozen), "n_with_repaired_result": int(df.x.notna().sum()), "missing_results": missing,
              "n_prepared": len(prep), "n_single_copy": len(single)}
    d = df.dropna(subset=["x"]).copy()
    if missing:
        report["underpowered_or_incomplete"] = f"{len(missing)} frozen variants lack a repaired result; analysed as available"
    report["interface_flag_agreement_repaired_vs_frozen"] = float(((d.min_dist_dna <= 4.5) == d.interface_4p5).mean())
    P = evaluate(d, "primary (all frozen variants)", prep, a.draws)
    I = evaluate(d[d.interface_4p5], "interface 4.5 A", prep, a.draws)
    # primary-provenance sensitivity: reported tier is the lower one
    for e, sub in ((P, d), (I, d[d.interface_4p5])):
        pp = evaluate(sub[sub.provenance == "primary"], e["population"] + " | primary provenance", prep, a.draws)
        e["primary_provenance_sensitivity"] = {k: pp[k] for k in ("n_variants", "n_systems", "point", "ci95", "tier", "tier_before_gates")}
        if TIER_RANK[pp["tier"]] < TIER_RANK[e["tier"]]:
            e["tier_full_population"] = e["tier"]; e["tier"] = pp["tier"]
            e["tier_note"] = "lowered to the primary-provenance tier (plan provenance policy)"
    report["primary"], report["interface_4p5"] = P, I
    report["decision"] = decide(P, I)
    # descriptive strata (never decision-making)
    strata = [descriptive(d[d.interface_3p5], "interface 3.5 A"), descriptive(d[~d.interface_4p5], "distal (> 4.5 A)"),
              descriptive(d[d.ala.astype(bool)], "alanine substitutions"), descriptive(d[~d.ala.astype(bool)], "non-alanine substitutions")]
    hc = homology_clusters(frozen, specs, HERE)
    d["homology_cluster"] = d.system_id.map(hc["cluster"])
    strata.append(descriptive(d, "all variants, systems merged at >= 30 % identity", unit="homology_cluster", draws=a.draws))
    report["homology_merged_pairs"] = hc["merged_pairs"]; report["n_homology_clusters"] = int(d.homology_cluster.nunique())
    if len(single):
        m = d.merge(single[["variant_id", "x"]].rename(columns={"x": "x_single"}), on="variant_id")
        report["single_copy_sensitivity"] = {"n": len(m), "rho_all_copies": spearman(m.x, m.y), "rho_single_copy": spearman(m.x_single, m.y),
                                             "rho_single_vs_all": spearman(m.x_single, m.x),
                                             "auroc_all_copies": auroc(m.x, m.y >= 1), "auroc_single_copy": auroc(m.x_single, m.y >= 1)}
    d["x_plus_fold"] = d.x + d.fold.fillna(0)
    report["exploratory_add_fold_axis"] = {"rho_bind": spearman(d.x, d.y), "rho_bind_plus_fold": spearman(d.x_plus_fold, d.y)}
    report["per_system_rho"] = {s: spearman(g.x, g.y) for s, g in d.groupby("system_id") if len(g) >= 3}
    report["strata"] = strata
    report["alphamissense_context"] = "not computed: context-only comparator, unavailable for the non-human proteins that dominate the set"
    (O / "dna_axis_validation_metrics.json").write_text(json.dumps(report, indent=1, default=float) + "\n")
    d.to_csv(O / "dna_axis_validation_per_variant.csv", index=False)
    write_markdown(report, O / "DNA_AXIS_BETA1_ADJUDICATION_draft.md")
    plots(d, O)
    print(json.dumps({"decision": report["decision"], "primary_tier": P["tier"], "interface_tier": I["tier"]}, indent=1))
    return 0


def fmt(v, ci=None):
    s = "n/a" if v is None or (isinstance(v, float) and np.isnan(v)) else f"{v:.3f}"
    return s + (f" [{ci[0]:.3f}, {ci[1]:.3f}]" if ci else "")


def write_markdown(r: dict, path: Path) -> None:
    L = ["# dna-axis-beta1 validation: adjudication draft", "",
         f"Plan: {r['plan']}. Amendment A1: {r['amendment_A1']}", "",
         f"Frozen set SHA-256 `{r['frozen_set_sha256']}`; analysis script SHA-256 `{r['script_sha256']}`.",
         f"Variants with a repaired result: {r['n_with_repaired_result']}/{r['n_frozen']}; prepared {r['n_prepared']}; single-copy {r['n_single_copy']}.", "",
         f"## Decision: **{r['decision']['outcome']}**", "", "```", json.dumps(r["decision"], indent=1), "```", "",
         "| Population | n (systems) | Spearman rho [95% CI] | AUROC at 1.0 [95% CI] | Tier | R1 | R2 | R3 | G6 | Threshold-stable |",
         "|---|---|---|---|---|---|---|---|---|---|"]
    for k in ("primary", "interface_4p5"):
        e = r[k]; c = e["ci95"]
        L.append(f"| {e['population']} | {e['n_variants']} ({e['n_systems']}) | {fmt(e['point']['rho'], c['rho'])} | "
                 f"{fmt(e['point']['auroc'], c['auroc'])} | {e['tier']} | {e['R1']['pass']} | {e['R2']['pass']} | {e['R3']['pass']} | "
                 f"{e['G6']['pass']} | {e['threshold_stable']} |")
    L += ["", "## Descriptive strata (not decision-making)", "", "| Stratum | n (units) | rho [95% CI] | AUROC [95% CI] |", "|---|---|---|---|"]
    for s in r["strata"]:
        if "rho" in s:
            L.append(f"| {s['population']} | {s['n_variants']} ({s['n_units']}) | {fmt(s['rho'], s['rho_ci95'])} | {fmt(s['auroc'], s['auroc_ci95'])} |")
    L += ["", "Comparator AUROCs, paired differences, R1-R3 details, threshold sensitivity, single-copy and "
          "homology sensitivities: see dna_axis_validation_metrics.json.", "",
          "PI adjudication: ______________________  date: __________"]
    path.write_text("\n".join(L) + "\n")


def plots(d: pd.DataFrame, O: Path) -> None:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 3.2))
    for flag, c, lab in ((True, "#4C78A8", "interface (<= 4.5 A)"), (False, "#BAB0AC", "distal")):
        s = d[d.interface_4p5 == flag]; ax[0].scatter(s.y, s.x, s=8, c=c, label=f"{lab}, n={len(s)}", lw=0)
    ax[0].axvline(1.0, c="k", lw=0.6, ls=":"); ax[0].set_xlabel("measured ddG binding (kcal/mol)")
    ax[0].set_ylabel("FoldX ddG binding, repaired (kcal/mol)"); ax[0].legend(frameon=False, fontsize=7)
    lab = (d.y >= 1.0).to_numpy()
    for col, sign, c, name in (("x", 1, "#E45756", "FoldX"), ("contact_count", 1, "#4C78A8", "contact count"), ("grantham", 1, "#9D9D9D", "Grantham")):
        sc = sign * d[col].to_numpy(dtype=float); o = np.argsort(-sc); l = lab[o]
        tpr = np.r_[0, np.cumsum(l) / l.sum()]; fpr = np.r_[0, np.cumsum(~l) / (~l).sum()]
        ax[1].plot(fpr, tpr, c=c, label=f"{name} (AUROC {auroc(sc, lab):.2f})")
    ax[1].plot([0, 1], [0, 1], c="k", lw=0.5, ls=":"); ax[1].set_xlabel("false positive rate"); ax[1].set_ylabel("true positive rate")
    ax[1].legend(frameon=False, fontsize=7); fig.tight_layout(); fig.savefig(O / "dna_axis_validation.png", dpi=300)


if __name__ == "__main__":
    sys.exit(main())
