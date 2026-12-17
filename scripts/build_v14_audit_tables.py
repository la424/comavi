#!/usr/bin/env python3
"""Build v14.0 P1 ground-truth drift, P2 either-axis sensitivity (n=54), and MAVISp sync tables.

Strictly holds all FoldX 5.1 energies fixed and evaluates every historical ground-truth
snapshot (`pre_v76`, `pre_v79`, `pre_v80`, `pre_v14 (v13.3)`, `v14.0`) under the
exact frozen v11/v14 grading formula (`apply_concordance_v5`).
"""
from __future__ import annotations

import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
RO = REPO / "reference_outputs"
sys.path.insert(0, str(REPO / "scripts"))

import apply_concordance_v5 as ac  # noqa: E402
import benchmark_population as bp  # noqa: E402

MC_MAP = {"consistent": 1.0, "partial": 0.5, "inconsistent": 0.0}
AX_COL = {
    "monomer": "expected_ddg_monomer",
    "fold_complex": "expected_ddg_fold_complex",
    "binding": "expected_ddg_binding",
}
SNAPSHOTS = [
    ("pre_v76_20260910", RO / "COMAVI_evidence_ledger.pre_v76_20260910T005142.csv"),
    ("pre_v79_20260918", RO / "COMAVI_evidence_ledger.pre_v79_20260918T150329.csv"),
    ("pre_v80_20261005", RO / "COMAVI_evidence_ledger.pre_v80_20261005T141014.csv"),
    ("pre_v14_v13_3", RO / "COMAVI_evidence_ledger_pre_v14_20261216.csv"),
    ("v1_1_1_pre_v112", RO / "COMAVI_evidence_ledger_pre_v112_20261216.csv"),
    ("v1_1_2_current", RO / "COMAVI_evidence_ledger.csv"),
]


def _clean_partners(df: pd.DataFrame) -> list[str]:
    return [p for p in ac.discover_partners(df) if "_ci95_" not in p and "_distinguishable_" not in p]


def evaluate_with_ledger(base_canon: pd.DataFrame, ledger_df: pd.DataFrame, partners: list[str], *, either_on: bool = True) -> dict:
    """Apply a ledger's committed tokens onto the frozen FoldX energies and score at all 5 thresholds."""
    df = base_canon.copy()
    # Map (system, variant, axis) -> expected_token from ledger_df
    tok_map = {
        (r.system, r.variant, r.axis): str(r.expected_token).strip().lower()
        for r in ledger_df.itertuples()
    }
    for idx, r in df.iterrows():
        for ax, col in AX_COL.items():
            cur = str(r[col]).strip().lower()
            if cur == "not_applicable":
                continue
            key = (r["system"], r["variant"], ax)
            df.at[idx, col] = tok_map.get(key, "unknown")

    # Apply either_axis scope only where valid (binding directional + fold_complex unknown + assay)
    if not either_on:
        df["assembled_expectation_scope"] = ""
    else:
        for idx, r in df.iterrows():
            if str(r.get("assembled_expectation_scope") or "").strip() == ac.EITHER_ASSEMBLED_AXIS:
                b_tok = str(r["expected_ddg_binding"]).strip().lower()
                fc_tok = str(r["expected_ddg_fold_complex"]).strip().lower()
                if b_tok not in ("destab", "stab") or fc_tok != "unknown":
                    df.at[idx, "assembled_expectation_scope"] = ""

    df["expected_mech_class"] = df.apply(ac.derive_expected_mech_class, axis=1)
    unobs = ac.unobservable_variants()
    axes_by_idx = {i: ac.classify_axis_status(r) for i, r in df.iterrows()}

    # Exclude recorded unobservable variants (R1699L, R1699Q) from MC grading
    exc_mask = df["variant"].isin(unobs)

    out = {}
    for tag, spec in ac.THRESHOLD_SPECS:
        mt, ft, bt = (spec["monomer"], spec["fold"], spec["binding"]) if isinstance(spec, dict) else (float(spec),) * 3
        grades = []
        sa_all_n = sa_all_d = 0
        sa_gr_n = sa_gr_d = 0
        for idx, r in df.iterrows():
            sn, sd = ac.compute_structural_agreement(r, partners, mt, ft, bt)
            sa_all_n += sn
            sa_all_d += sd
            if exc_mask.loc[idx]:
                continue
            g, _, _ = ac.grade_mechanism_consistency(r, r.get(f"mech_{tag}"), r.get("expected_mech_class"), axes_by_idx[idx])
            if g in MC_MAP:
                grades.append(MC_MAP[g])
                sa_gr_n += sn
                sa_gr_d += sd
        out[tag] = {
            "mc": round(float(np.mean(grades)), 4),
            "mc_points": round(float(np.sum(grades)), 1),
            "mc_n": int(len(grades)),
            "sa_all_n": int(sa_all_n),
            "sa_all_d": int(sa_all_d),
            "sa_all": f"{sa_all_n}/{sa_all_d}",
            "sa_all_frac": round(sa_all_n / sa_all_d, 4),
            "sa_graded_n": int(sa_gr_n),
            "sa_graded_d": int(sa_gr_d),
            "sa_graded": f"{sa_gr_n}/{sa_gr_d}",
            "sa_graded_frac": round(sa_gr_n / sa_gr_d, 4),
        }
    return out


def build_p1_drift(canon: pd.DataFrame, partners: list[str]) -> None:
    cur_led = pd.read_csv(RO / "COMAVI_evidence_ledger.csv")
    cur_map = {(r.system, r.variant, r.axis): str(r.expected_token).strip().lower() for r in cur_led.itertuples()}

    rows = []
    for label, path in SNAPSHOTS:
        led = pd.read_csv(path)
        lmap = {(r.system, r.variant, r.axis): str(r.expected_token).strip().lower() for r in led.itertuples()}
        all_keys = set(lmap) | set(cur_map)
        n_diff = sum(1 for k in all_keys if lmap.get(k, "unknown") != cur_map.get(k, "unknown"))
        ev = evaluate_with_ledger(canon, led, partners, either_on=True)["t25"]
        rows.append({
            "ground_truth": label,
            "n_committed_axes": int(len(led)),
            "n_token_diffs_vs_v14": int(n_diff),
            "mc_t25": ev["mc"],
            "mc_points": ev["mc_points"],
            "mc_n": ev["mc_n"],
            "SA_graded": ev["sa_graded"],
            "SA_graded_frac": ev["sa_graded_frac"],
            "SA_allrow": ev["sa_all"],
            "SA_allrow_frac": ev["sa_all_frac"],
        })
    drift_df = pd.DataFrame(rows)
    out_p1 = RO / "ground_truth_drift_v14.csv"
    drift_df.to_csv(out_p1, index=False)
    print(f"wrote {out_p1.relative_to(REPO)}")
    print(drift_df.to_string(index=False))

    # Per-change leave-one-reversion deltas from pre_v76 -> v14.0 AND pre_v14 -> v14.0
    base_v14 = evaluate_with_ledger(canon, cur_led, partners, either_on=True)["t25"]
    pre76_led = pd.read_csv(SNAPSHOTS[0][1])
    pre76_map = {(r.system, r.variant, r.axis): str(r.expected_token).strip().lower() for r in pre76_led.itertuples()}
    pre14_led = pd.read_csv(SNAPSHOTS[3][1])
    pre14_map = {(r.system, r.variant, r.axis): str(r.expected_token).strip().lower() for r in pre14_led.itertuples()}

    per_rows = []
    for era, ref_map in (("pre_v76_to_v14", pre76_map), ("pre_v14_to_v14", pre14_map)):
        changed = sorted(k for k in (set(ref_map) | set(cur_map)) if ref_map.get(k, "unknown") != cur_map.get(k, "unknown"))
        for k in changed:
            sys_, var_, ax_ = k
            then_tok = ref_map.get(k, "unknown")
            now_tok = cur_map.get(k, "unknown")
            # Revert ONLY this single token in v14 ledger
            mod = cur_led[~((cur_led.system == sys_) & (cur_led.variant == var_) & (cur_led.axis == ax_))].copy()
            if then_tok != "unknown":
                mod = pd.concat(
                    [mod, pd.DataFrame([{"system": sys_, "variant": var_, "axis": ax_, "expected_token": then_tok}])],
                    ignore_index=True,
                )
            ev_rev = evaluate_with_ledger(canon, mod, partners, either_on=True)["t25"]
            per_rows.append({
                "era": era,
                "system": sys_,
                "variant": var_,
                "axis": ax_,
                "then": then_tok,
                "now": now_tok,
                "mc_if_reverted": ev_rev["mc"],
                "delta_mc_from_change": round(base_v14["mc"] - ev_rev["mc"], 4),
                "SA_allrow_if_reverted": ev_rev["sa_all"],
                "delta_SA_allrow_from_change": round(base_v14["sa_all_frac"] - ev_rev["sa_all_frac"], 4),
                "mc_n_if_reverted": ev_rev["mc_n"],
            })
    per_df = pd.DataFrame(per_rows)
    out_per = RO / "ground_truth_drift_per_change_v14.csv"
    per_df.to_csv(out_per, index=False)
    print(f"\nwrote {out_per.relative_to(REPO)} ({len(per_df)} rows)")


def build_p2_either_axis(canon: pd.DataFrame, partners: list[str]) -> None:
    cur_led = pd.read_csv(RO / "COMAVI_evidence_ledger.csv")
    on = evaluate_with_ledger(canon, cur_led, partners, either_on=True)
    off = evaluate_with_ledger(canon, cur_led, partners, either_on=False)

    rows = []
    for tag, _ in ac.THRESHOLD_SPECS:
        rows.append({
            "threshold": tag,
            "n_graded": on[tag]["mc_n"],
            "mc_either_on": on[tag]["mc"],
            "mc_either_off": off[tag]["mc"],
            "delta_mc": round(on[tag]["mc"] - off[tag]["mc"], 4),
            "sa_graded_on": on[tag]["sa_graded"],
            "sa_graded_off": off[tag]["sa_graded"],
            "delta_sa_graded": round(on[tag]["sa_graded_frac"] - off[tag]["sa_graded_frac"], 4),
            "sa_allrow_on": on[tag]["sa_all"],
            "sa_allrow_off": off[tag]["sa_all"],
            "delta_sa_allrow": round(on[tag]["sa_all_frac"] - off[tag]["sa_all_frac"], 4),
        })
    p2_df = pd.DataFrame(rows)
    out_p2 = RO / "either_axis_sensitivity_n53.csv"
    p2_df.to_csv(out_p2, index=False)
    print(f"\nwrote {out_p2.relative_to(REPO)}")
    print(p2_df.to_string(index=False))


def sync_mavisp(canon: pd.DataFrame) -> None:
    dl = Path.home() / "Downloads"
    dst = REPO / "validation" / "mavisp"
    dst.mkdir(parents=True, exist_ok=True)
    for fname in (
        "mavisp_axis_availability.csv",
        "mavisp_comavi_join.csv",
        "mavisp_comavi_monomer_graded.csv",
        "mavisp_coverage_by_variant.csv",
        "mavisp_comparator_memo.md",
    ):
        src = dl / fname
        if src.is_file():
            shutil.copy2(src, dst / fname)

    # Sync mavisp_comavi_join.csv & mavisp_comavi_monomer_graded.csv with v14.0 canonical ground truth
    can_idx = canon.set_index(["system", "variant"])
    bm_keys = set(zip(bp.benchmark(canon).system, bp.benchmark(canon).variant))

    mono_p = dst / "mavisp_comavi_monomer_graded.csv"
    if mono_p.is_file():
        m = pd.read_csv(mono_p)
        m["in_v14_graded_n54"] = [(s, v) in bm_keys for s, v in zip(m.system, m.variant)]
        # Verify expected_monomer matches v14 canonical on every row
        for idx, r in m.iterrows():
            c_mon = str(can_idx.loc[(r.system, r.variant), "expected_ddg_monomer"])
            assert c_mon == str(r.expected_monomer), f"MAVISp monomer mismatch on {r.system} {r.variant}: {c_mon} != {r.expected_monomer}"
            m.at[idx, "expected_binding"] = str(can_idx.loc[(r.system, r.variant), "expected_ddg_binding"])
        m.to_csv(mono_p, index=False)
        n20 = len(m)
        c20 = int(m["comavi_ok"].sum())
        mv20 = int(m["mavisp_ok"].sum())
        m54 = m[m["in_v14_graded_n54"]]
        print(f"\nMAVISp monomer graded sync: all committed {c20}/{n20} COMAVI vs {mv20}/{n20} MAVISp; "
              f"in v14 n=54 benchmark: {int(m54['comavi_ok'].sum())}/{len(m54)} COMAVI vs {int(m54['mavisp_ok'].sum())}/{len(m54)} MAVISp")

    join_p = dst / "mavisp_comavi_join.csv"
    if join_p.is_file():
        j = pd.read_csv(join_p)
        j["in_v14_graded_n54"] = [(s, v) in bm_keys for s, v in zip(j.system, j.variant)]
        for idx, r in j.iterrows():
            if (r.system, r.variant) in can_idx.index:
                j.at[idx, "expected_monomer"] = str(can_idx.loc[(r.system, r.variant), "expected_ddg_monomer"])
                j.at[idx, "expected_binding"] = str(can_idx.loc[(r.system, r.variant), "expected_ddg_binding"])
        j.to_csv(join_p, index=False)
        print(f"Synced {join_p.relative_to(REPO)} ({len(j)} rows)")


def main() -> int:
    canon = pd.read_csv(RO / "scored_61var_canonical.csv", low_memory=False)
    partners = _clean_partners(canon)
    build_p1_drift(canon, partners)
    build_p2_either_axis(canon, partners)
    sync_mavisp(canon)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
