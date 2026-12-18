#!/usr/bin/env python3
"""Run open-source MIT ML (ThermoMPNN + StaB-ddG, 2x scaling, ISDS-v2) reproducibility scoring on clean CHD structures.

Executes with pinned SHA-256 checkpoints (verified before inference), seed=42, mc_samples=20,
device='cpu' for determinism, per-complex JSON checkpointing, and strict ISDS-v1 / ISDS-v2 firewall.

Outputs:
  reference_outputs/chd_isds_v2_reproducibility.csv
"""
from __future__ import annotations

import json
import math
import os
import sys
import tempfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np
import pandas as pd
from Bio.PDB import MMCIFParser, PDBIO, PDBParser
from scipy import stats

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from comavi.backends._open_ddg_worker import execute_worker_payload  # noqa: E402
from comavi.backends.stab_ddg import resolve_models_dir, verify_pinned_checkpoints  # noqa: E402
from comavi.scoring.isds_v2 import compute_isds_v2  # noqa: E402

OUT_ROOT = Path("/Users/lukearnce/Documents/comavi-isds-release/foldx_chd_v12_recompute")
CACHE_JSON = OUT_ROOT / "chd_isds_v2_raw_cache.json"
STRUCT_DIR = Path("/Users/lukearnce/mavis_v8/structures")

MONOMER_PDBS = {
    "SHROOM3": STRUCT_DIR / "fold_shroom3_model_0.pdb",
    "ROCK2": STRUCT_DIR / "rock2.pdb",
    "CTNNB1": STRUCT_DIR / "fold_ctnnb1_model_0.pdb",
    "DVL2": STRUCT_DIR / "fold_dvl2_model_0.pdb",
    "CDH2": STRUCT_DIR / "fold_cdh2_model_0.pdb",
    "KPNA1": STRUCT_DIR / "kpna1.pdb",
    "KPNA6": STRUCT_DIR / "kpna6.pdb",
    "MDFI": STRUCT_DIR / "mdfi.pdb",
    "ZIC3": STRUCT_DIR / "fold_zic3_model_0.pdb",
}


def first_resseq_by_chain(pdb_path: Path) -> Dict[str, int]:
    s = PDBParser(QUIET=True).get_structure("s", str(pdb_path))[0]
    out = {}
    for ch in s:
        res_ids = [r.id[1] for r in ch if r.id[0] == " "]
        if res_ids:
            out[ch.id] = int(min(res_ids))
    return out


def _score_one_complex(job: dict) -> Tuple[str, dict]:
    """Worker entrypoint for one complex (deterministic CPU, seed=42, mc_samples=20)."""
    import torch
    torch.set_num_threads(2)

    models_dir = Path(job["models_dir"])
    pdb_path = Path(job["pdb"])
    first_res = first_resseq_by_chain(pdb_path)
    muts = []
    for g, ch, v in job["variants"]:
        pos = int(v[1:-1])
        muts.append({
            "id": f"{g}:{v}",
            "chain_id": ch,
            "ref_aa": v[0],
            "alt_aa": v[-1],
            "pdb_position": pos,
            "seq_index_1based": pos - first_res[ch] + 1,
        })
    rf = execute_worker_payload(
        {
            "mode": "stabddg_fold",
            "pdb_path": str(pdb_path),
            "chains": job["chains"],
            "mutations": muts,
            "mc_samples": 20,
            "seed": 42,
            "device": "cpu",
        },
        default_models_dir=models_dir,
    )
    fold_by_id = {x["id"]: float(x["ddg"]) for x in rf["results"]}

    bind_by_id: Dict[str, float] = {}
    b_el = 0.0
    if job["run_bind"]:
        rb = execute_worker_payload(
            {
                "mode": "stabddg_bind",
                "pdb_path": str(pdb_path),
                "group1_chains": job["group1"],
                "group2_chains": job["group2"],
                "mutations": muts,
                "mc_samples": 20,
                "seed": 42,
                "device": "cpu",
            },
            default_models_dir=models_dir,
        )
        bind_by_id = {x["id"]: float(x["ddg"]) for x in rb["results"]}
        b_el = rb["elapsed_s"]

    entries = []
    for g, ch, v in job["variants"]:
        mid = f"{g}:{v}"
        f_raw = fold_by_id[mid]
        b_raw = bind_by_id.get(mid, None)
        entries.append({
            "gene": g,
            "variant": v,
            "complex": job["name"],
            "ddg_fold_raw": round(f_raw, 4),
            "ddg_fold_2x": round(2.0 * f_raw, 4),
            "ddg_bind_raw": round(b_raw, 4) if b_raw is not None else None,
            "ddg_bind_2x": round(2.0 * b_raw, 4) if b_raw is not None else None,
        })
    return job["name"], {
        "n": len(muts),
        "fold_s": round(rf["elapsed_s"], 1),
        "bind_s": round(b_el, 1),
        "run_bind": job["run_bind"],
        "entries": entries,
    }


def main() -> int:
    # 0. Startup smoke check of compute_isds_v2 signature
    _chk = compute_isds_v2(
        comavi_tier="Tier 1",
        axes=[("monomer", "", 2.5)],
        energy_backend="stab_ddg",
        calibration_mode="uniform_2x_adr0023",
        evaluation_scope="monomer_only",
        metal_coordinating=False,
    )
    assert _chk.isds_v2_available and abs(_chk.isds_v2 - 0.75) < 1e-6

    # 1. Verify pinned checkpoints strictly before scoring
    models_dir = resolve_models_dir()
    pins = verify_pinned_checkpoints(models_dir)
    for k, status in pins.items():
        if status != "ok":
            raise RuntimeError(f"Pinned checkpoint verification failed for {k}: {status}")
    print(f"Verified 3/3 pinned MIT ML checkpoints in {models_dir}: OK", flush=True)

    coll_df = pd.read_csv(REPO / "reference_outputs/chd_concordance_v12_collapsed.csv")
    ev_coll = coll_df[coll_df["evaluable"] == True].copy()
    print(
        f"Scoring {len(ev_coll)} evaluable CHD variants "
        f"(patient={(ev_coll['cohort']=='patient_population').sum()}, "
        f"ZIC3={(ev_coll['cohort']=='known_pathogenic_control').sum()})",
        flush=True,
    )

    cache = json.loads(CACHE_JSON.read_text()) if CACHE_JSON.exists() else {"monomers": {}, "complexes": {}}

    # 2. Score Monomer folding (ThermoMPNN, 2x calibrated) batched per gene
    for gene, grp in ev_coll.groupby("gene"):
        if gene in cache["monomers"]:
            continue
        pdb = MONOMER_PDBS[gene]
        first_res = first_resseq_by_chain(pdb)
        ch = "A" if "A" in first_res else sorted(first_res)[0]
        f0 = first_res[ch]
        muts = []
        for _, r in grp.iterrows():
            v = r["variant"].split()[1]
            pos = int(r["position"])
            muts.append({
                "id": f"{gene}:{v}",
                "ref_aa": str(r["ref_aa"]).upper(),
                "alt_aa": str(r["alt_aa"]).upper(),
                "pdb_position": pos,
                "seq_index_0based": pos - f0,
            })
        resp = execute_worker_payload(
            {
                "mode": "thermompnn_fold",
                "pdb_path": str(pdb),
                "chain_id": ch,
                "mutations": muts,
                "device": "cpu",
            },
            default_models_dir=models_dir,
        )
        cache["monomers"][gene] = {
            res["id"].split(":")[1]: [round(float(res["ddg"]), 4), round(2.0 * float(res["ddg"]), 4)]
            for res in resp["results"]
        }
        CACHE_JSON.write_text(json.dumps(cache, indent=2))
        print(f"  [ThermoMPNN] {gene:<8} n={len(muts):2d} ({resp['elapsed_s']:.1f}s)", flush=True)

    mono_scores: Dict[Tuple[str, str], Tuple[float, float]] = {
        (g, v): (vals[0], vals[1])
        for g, vmap in cache["monomers"].items()
        for v, vals in vmap.items()
    }

    # 3. Prepare zic3_gli3_apo PDB from Paper 1 ADR 0022 cif and score 8 complexes in parallel (4 CPU workers)
    gli3_pdb = OUT_ROOT / "stage_c_zic3_matched_wt_check/fold_zic3_gli3_apo.pdb"
    if not gli3_pdb.exists():
        gli3_cif = REPO / "validation/zn_pilot/af3_outputs/fold_zic3_gli3_apo/fold_zic3_gli3_apo_model_0.cif"
        s = MMCIFParser(QUIET=True).get_structure("zg", str(gli3_cif))
        io = PDBIO()
        io.set_structure(s)
        gli3_pdb.parent.mkdir(parents=True, exist_ok=True)
        io.save(str(gli3_pdb))

    z9 = ["C253S", "H281Y", "H286R", "C297F", "H318N", "T323M", "R350G", "S402P", "K405E"]
    complex_jobs = [
        {
            "name": "adr0022_fold_zic3_gli3_apo",
            "pdb": str(gli3_pdb),
            "chains": ["A", "B"], "group1": ["A"], "group2": ["B"], "run_bind": True,
            "models_dir": str(models_dir),
            "variants": [("ZIC3", "A", v) for v in z9],
        },
        {
            "name": "zic3_kpna6",
            "pdb": str(STRUCT_DIR / "fold_zic3_kpna6_model_0.pdb"),
            "chains": ["A", "B"], "group1": ["A"], "group2": ["B"], "run_bind": True,
            "models_dir": str(models_dir),
            "variants": [("ZIC3", "A", v) for v in z9] + [("KPNA6", "B", "R128Q"), ("KPNA6", "B", "K424N"), ("KPNA6", "B", "I498T")],
        },
        {
            "name": "zic3_tcf7l1",
            "pdb": str(STRUCT_DIR / "fold_zic3_tcf7l1_model_0.pdb"),
            "chains": ["A", "B"], "group1": ["A"], "group2": ["B"], "run_bind": True,
            "models_dir": str(models_dir),
            "variants": [("ZIC3", "A", v) for v in z9],
        },
        {
            "name": "shroom3_pdz_ctnnb1",
            "pdb": str(OUT_ROOT / "stage_b_domain_complexes/shroom3_pdz_ctnnb1/input_pdb/shroom3_pdz_ctnnb1.pdb"),
            "chains": ["A", "B"], "group1": ["A"], "group2": ["B"], "run_bind": True,
            "models_dir": str(models_dir),
            "variants": [
                ("SHROOM3", "A", "G35V"), ("SHROOM3", "A", "G60V"), ("SHROOM3", "A", "V106L"),
                ("CTNNB1", "B", "R151C"), ("CTNNB1", "B", "N287S"), ("CTNNB1", "B", "T297M"),
            ],
        },
        {
            "name": "zic3_mdfi",
            "pdb": str(STRUCT_DIR / "fold_zic3_mdfi_model_0.pdb"),
            "chains": ["A", "B"], "group1": ["A"], "group2": ["B"], "run_bind": True,
            "models_dir": str(models_dir),
            "variants": [("ZIC3", "A", v) for v in z9],
        },
        {
            "name": "shroom3_pdz_dvl2",
            "pdb": str(OUT_ROOT / "stage_b_domain_complexes/shroom3_pdz_dvl2/input_pdb/shroom3_pdz_dvl2.pdb"),
            "chains": ["A", "B"], "group1": ["A"], "group2": ["B"], "run_bind": True,
            "models_dir": str(models_dir),
            "variants": [
                ("SHROOM3", "A", "G35V"), ("SHROOM3", "A", "G60V"), ("SHROOM3", "A", "V106L"),
                ("DVL2", "B", "E13K"), ("DVL2", "B", "R415Q"), ("DVL2", "B", "D441Y"),
            ],
        },
        {
            "name": "zic3_kpna1",
            "pdb": str(STRUCT_DIR / "fold_zic3_kpna1_model_0.pdb"),
            "chains": ["A", "B"], "group1": ["A"], "group2": ["B"], "run_bind": False,
            "models_dir": str(models_dir),
            "variants": [("ZIC3", "A", v) for v in z9] + [("KPNA1", "B", "I381L")],
        },
        {
            "name": "shroom3_asd2_rock2_sbd",
            "pdb": str(OUT_ROOT / "stage_b_domain_complexes/shroom3_asd2_rock2_sbd/input_pdb/shroom3_asd2_rock2_sbd.pdb"),
            "chains": ["A", "B", "C"], "group1": ["A"], "group2": ["B", "C"], "run_bind": True,
            "models_dir": str(models_dir),
            "variants": [("SHROOM3", "A", "G1864D")],
        },
    ]

    pending = [j for j in complex_jobs if j["name"] not in cache["complexes"]]
    if pending:
        with ProcessPoolExecutor(max_workers=4) as ex:
            futs = {ex.submit(_score_one_complex, j): j["name"] for j in pending}
            for fut in as_completed(futs):
                cname, payload = fut.result()
                cache["complexes"][cname] = payload
                CACHE_JSON.write_text(json.dumps(cache, indent=2))
                print(
                    f"  [StaB-ddG] {cname:<28} n={payload['n']:2d} "
                    f"fold={payload['fold_s']:.1f}s bind={payload['bind_s']:.1f}s (run_bind={payload['run_bind']})",
                    flush=True,
                )

    cx_scores: Dict[Tuple[str, str], List[dict]] = {}
    for cname, payload in cache["complexes"].items():
        for e in payload["entries"]:
            cx_scores.setdefault((e["gene"], e["variant"]), []).append(e)

    # 4. Assemble per-variant ISDS-v2 reproducibility table (43 evaluable variants)
    out_rows = []
    for _, r in ev_coll.iterrows():
        gene = str(r["gene"]).upper()
        var = str(r["variant"]).split()[1]
        tier = str(r["min_tier"])
        m_raw, m_2x = mono_scores[(gene, var)]
        c_list = cx_scores.get((gene, var), [])

        best_f = max(c_list, key=lambda x: abs(x["ddg_fold_2x"])) if c_list else None
        valid_b = [x for x in c_list if x["ddg_bind_2x"] is not None]
        best_b = max(valid_b, key=lambda x: abs(x["ddg_bind_2x"])) if valid_b else None

        isds_v2_candidates = []
        if not c_list:
            res = compute_isds_v2(
                comavi_tier=tier,
                axes=[("monomer", "", m_2x)],
                energy_backend="stab_ddg",
                calibration_mode="uniform_2x_adr0023",
                evaluation_scope="monomer_only",
                metal_coordinating=(gene == "ZIC3"),
            )
            isds_v2_candidates.append((res.isds_v2, f"{gene.lower()}_monomer", res))
        else:
            for c in c_list:
                axes = [("monomer", "", m_2x), ("complex_context", c["complex"], c["ddg_fold_2x"])]
                if c["ddg_bind_2x"] is not None:
                    axes.append(("binding", c["complex"], c["ddg_bind_2x"]))
                res = compute_isds_v2(
                    comavi_tier=tier,
                    axes=axes,
                    energy_backend="stab_ddg",
                    calibration_mode="uniform_2x_adr0023",
                    evaluation_scope="multimer_complex",
                    metal_coordinating=(gene == "ZIC3"),
                )
                isds_v2_candidates.append((res.isds_v2, c["complex"], res))

        best_v2_val, best_v2_sys, best_v2_obj = max(isds_v2_candidates, key=lambda x: float(x[0]))

        all_2x = [abs(m_2x)]
        if best_f:
            all_2x.append(abs(best_f["ddg_fold_2x"]))
        if best_b:
            all_2x.append(abs(best_b["ddg_bind_2x"]))
        max_ml_2x = round(max(all_2x), 4)

        out_rows.append({
            "variant": r["variant"],
            "gene": gene,
            "cohort": r["cohort"],
            "min_tier": tier,
            "isds_v1_foldx": round(float(r["isds_v1"]), 4),
            "isds_v2_mit_ml": round(float(best_v2_val), 4),
            "isds_v2_system": best_v2_sys,
            "isds_v2_dominant_axis": best_v2_obj.isds_v2_dominant_axis,
            "isds_v2_dominant_ddg_2x": round(float(best_v2_obj.isds_v2_dominant_signed_ddg), 4),
            "isds_v2_metal_caveat": bool(best_v2_obj.isds_v2_metal_caveat),
            "foldx_ddg_monomer": r["ddg_monomer"],
            "foldx_best_complex_fold": r["best_complex_fold_ddg"],
            "foldx_best_complex_bind": r["best_complex_bind_ddg"],
            "ml_ddg_mono_raw": m_raw,
            "ml_ddg_mono_2x": m_2x,
            "ml_best_complex_fold_raw": best_f["ddg_fold_raw"] if best_f else np.nan,
            "ml_best_complex_fold_2x": best_f["ddg_fold_2x"] if best_f else np.nan,
            "ml_best_complex_fold_system": best_f["complex"] if best_f else "",
            "ml_best_complex_bind_raw": best_b["ddg_bind_raw"] if best_b else np.nan,
            "ml_best_complex_bind_2x": best_b["ddg_bind_2x"] if best_b else np.nan,
            "ml_best_complex_bind_system": best_b["complex"] if best_b else "",
            "ml_max_abs_ddg_2x": max_ml_2x,
            "ml_hit_t20": int(max_ml_2x >= 2.0),
            "ml_hit_t25": int(max_ml_2x >= 2.5),
            "foldx_concordance_t20": r["concordance_t20"],
            "foldx_concordance_t25": r["concordance_t25"],
            "AlphaMissense_score": r["AlphaMissense_score"],
            "franklin": r["franklin"],
            "energy_backend": "stab_ddg",
            "calibration_mode": "uniform_2x_adr0023",
            "seed": 42,
        })

    out_df = pd.DataFrame(out_rows).sort_values(by=["cohort", "isds_v2_mit_ml"], ascending=[True, False]).reset_index(drop=True)
    out_csv = REPO / "reference_outputs/chd_isds_v2_reproducibility.csv"
    out_df.to_csv(out_csv, index=False)
    print(f"\nWrote {out_csv} ({len(out_df)} rows)", flush=True)

    for label, sub in [
        ("ALL EVALUABLE (n=43)", out_df),
        ("PATIENT EVALUABLE (n=34)", out_df[out_df["cohort"] == "patient_population"]),
        ("ZIC3 CONTROLS (n=9)", out_df[out_df["cohort"] == "known_pathogenic_control"]),
    ]:
        rho, pval = stats.spearmanr(sub["isds_v1_foldx"], sub["isds_v2_mit_ml"])
        m_sub = sub.dropna(subset=["foldx_ddg_monomer", "ml_ddg_mono_2x"])
        m_rho, m_p = stats.spearmanr(m_sub["foldx_ddg_monomer"], m_sub["ml_ddg_mono_2x"])
        print(f"  {label:<26}: ISDS-v1 vs ISDS-v2 Spearman rho={rho:.4f} (p={pval:.2e}) | monomer DDG rho={m_rho:.4f} (p={m_p:.2e})")

    print("\n=== TABLE 2 PANEL A & B PATIENT VARIANTS: ISDS-v1 vs ISDS-v2 (MIT ML 2x) ===")
    key_pats = [
        "SHROOM3 G35V", "ROCK2 F136C", "CTNNB1 T297M", "KPNA6 I498T", "CTNNB1 R151C",
        "SHROOM3 V106L", "KPNA6 K424N", "SHROOM3 G60V", "DVL2 D441Y", "ROCK2 T367M",
        "MDFI T178K", "CDH2 N500S",
    ]
    pview = out_df[out_df["variant"].isin(key_pats)].sort_values(by="isds_v1_foldx", ascending=False)
    cols = ["variant", "min_tier", "isds_v1_foldx", "isds_v2_mit_ml", "ml_ddg_mono_2x", "ml_best_complex_fold_2x", "ml_best_complex_bind_2x", "foldx_ddg_monomer", "foldx_best_complex_fold", "foldx_best_complex_bind"]
    print(pview[cols].to_string(index=False))

    print("\n=== 9 ZIC3 CONTROLS: ISDS-v1 (apo) vs ISDS-v2 (apo, metal_caveat=True) ===")
    zview = out_df[out_df["cohort"] == "known_pathogenic_control"].sort_values(by="isds_v1_foldx", ascending=False)
    print(zview[cols].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
