"""First-class multimer / PPI complex 3-axis evaluation pipeline (COMAVI v9.1)."""

from __future__ import annotations

import json
import math
import re
import shutil
import subprocess
import tempfile
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import pandas as pd
from Bio.PDB import NeighborSearch, ShrakeRupley

from ..backends.foldx51 import _PCOV_OVERSCALE_ADVISORY
from ..backends.stab_ddg import (
    OPEN_MIT_CALIBRATION_SOURCE,
    OPEN_MIT_METAL_LIMITATION_ADVISORY,
    OPEN_MIT_ZERO_INT_SLOPES,
    StaBddGBackend,
    calibrate_open_mit_ddg,
    map_pdb_resseq_to_seq_index,
)
from ..features import annotate_variant_features
from ..monomer.pipeline import grantham_distance, substitution_severity
from ..qc import (
    QCThresholds,
    audit_holo_zn_pdb,
    check_bfactor_plddt,
    check_construct_and_wt,
    check_replicate_ci,
    check_wt_clash,
    normalize_gene_key,
    parse_analyse_complex_interaction,
)
from ..scoring import ISDS_V2_VERSION, compute_isds_v2, is_isds_v2_eligible
from .inspect import (
    ComplexInspectionResult,
    _load_biopython_structure,
    extract_chain_subset_pdb,
    inspect_complex_structure,
)

# Canonical Tien et al. (2013) Max SASA (Å^2) matching frozen COMAVI v7 constants.py
_MAX_SASA: dict[str, float] = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "Q": 225.0, "E": 223.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}
_AA3_TO_1: dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "HID": "H", "HIE": "H", "HIP": "H", "CYX": "C",
}
_PLAIN_VARIANT_RE = re.compile(
    r"^(?:p\.)?[ACDEFGHIKLMNPQRSTVWY]-?\d+[ACDEFGHIKLMNPQRSTVWY]$",
    re.IGNORECASE,
)
_VARIANT_RE = re.compile(
    r"^(?:(?P<gene>[A-Za-z0-9_.-]+)[:\s]+)?"
    r"(?:p\.)?(?P<ref>[ACDEFGHIKLMNPQRSTVWY])"
    r"(?P<pos>-?\d+)"
    r"(?P<alt>[ACDEFGHIKLMNPQRSTVWY])$",
    re.IGNORECASE,
)

INTERFACE_CONTACT_CUTOFF_A = 5.0  # Canonical COMAVI v7 heavy-atom contact cutoff
# Energy cutoff for mechanism calls: one uniform |ddG| cutoff for isolated-subunit
# stability, assembled-complex stability and partner binding, as in the Paper 1
# benchmark (2.5 kcal/mol reference). Priority scores (ISDS-v1/v2) are cutoff-free.
DEFAULT_ENERGY_CUTOFF_KCAL = 2.5
ENERGY_CUTOFF_PRESETS: dict[str, float] = {
    "exploratory": 1.0,
    "balanced": DEFAULT_ENERGY_CUTOFF_KCAL,
    "high_confidence": 3.0,
}
# Kept for backward-compatible imports; both now equal the uniform default.
FOLD_CALL_THRESHOLD_KCAL = DEFAULT_ENERGY_CUTOFF_KCAL
BIND_CALL_THRESHOLD_KCAL = DEFAULT_ENERGY_CUTOFF_KCAL


def validate_energy_cutoff(value: float) -> float:
    """Return ``value`` as a float, rejecting non-finite or non-positive cutoffs."""
    try:
        cut = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"energy cutoff must be a number in kcal/mol, got {value!r}") from exc
    if not math.isfinite(cut) or cut <= 0:
        raise ValueError(f"energy cutoff must be a positive number of kcal/mol, got {value!r}")
    return cut


@dataclass(frozen=True)
class MultimerRunConfig:
    """Configuration for a first-class COMAVI multimer / PPI complex evaluation."""

    structure_path: str | Path
    target_chain: str
    partner_chains: Sequence[str]
    variants: str | Sequence[str | dict[str, Any]]
    gene: str = "UNKNOWN"
    system_name: str | None = None
    uniprot_id: str | None = None
    backend_name: str = "geometry_only"
    open_ddg_python: str | Path | None = None
    models_dir: str | Path | None = None
    foldx_binary: str | Path | None = None
    cofactor_mode: str = "apo"
    replicates: int = 3
    mc_samples: int = 20
    seed: int = 42
    is_alphafold: bool = True
    offline: bool = False
    feature_json: dict[str, Any] | Path | str | None = None
    thresholds: QCThresholds | None = None
    # Uniform |ddG| cutoff (kcal/mol) for mechanism calls on all three energy terms.
    energy_cutoff_kcal: float = DEFAULT_ENERGY_CUTOFF_KCAL
    # Optional injected runners for deterministic offline unit tests
    stab_ddg_runner: Callable[..., dict[str, dict[str, Any]]] | None = None
    foldx_runner: Callable[..., dict[str, dict[str, Any]]] | None = None


@dataclass(frozen=True)
class MultimerVariantRecord:
    """Single-variant 3-axis multimer output row (100% `comavi summarize` compatible)."""

    gene: str
    variant: str
    variant_id: str
    ref_aa: str
    position: int
    alt_aa: str
    system: str
    evaluation_scope: str
    ppi_interfaces_evaluated: bool
    target_chain: str
    partner_chains: str
    energy_backend: str
    calibration_mode: str
    cofactor_mode: str
    isds_v1_eligible: bool
    status: str
    qc_construct_status: str
    qc_bfactor_status: str
    qc_wt_clash_pass: bool | None
    wt_clash_status: str
    wt_interaction_energy: float | None
    wt_vdw_clash: float | None
    qc_flags: str
    plddt: float | None
    best_plddt: float | None
    evaluable: bool
    intra_contacts: int | None
    is_interface: bool
    inter_contacts: int
    min_partner_dist_A: float | None
    interface_partner_chains: str
    sasa_A2: float | None
    rsasa: float | None
    burial: str | None
    grantham_distance: float
    contact_disruption: float | None
    comavi_score: float | None
    comavi_tier: str
    ddg_monomer: float | None
    ddg_monomer_sd: float | None
    ddg_complex_folding: float | None
    ddg_complex_folding_sd: float | None
    ddg_binding: float | None
    ddg_binding_sd: float | None
    raw_ddg_monomer: float | None
    raw_ddg_complex_folding: float | None
    raw_ddg_binding: float | None
    calibrated_ddg_monomer: float | None
    calibrated_ddg_complex_folding: float | None
    calibrated_ddg_binding: float | None
    metal_coordinating: bool
    metal_flag_source: str
    metal_advisory: str | None
    idr_functional_motifs: str
    idr_advisory: str | None
    mechanism_call: str
    scope_interpretation: str
    advisories: tuple[str, ...] = field(default_factory=tuple)
    isds_v2: float | None = None
    isds_v2_energy_component: float | None = None
    isds_v2_context_component: float | None = None
    isds_v2_energy_ratio_uncapped: float | None = None
    isds_v2_dominant_axis: str = ""
    isds_v2_dominant_partner: str = ""
    isds_v2_dominant_signed_ddg: float | None = None
    isds_v2_available: bool = False
    isds_v2_eligible: bool = False
    isds_v2_scope: str = "multimer_complex"
    isds_v2_metal_caveat: bool = False
    isds_v2_version: str = ISDS_V2_VERSION

    def to_dict(self) -> dict[str, Any]:
        return {
            "gene": self.gene,
            "variant": self.variant,
            "variant_id": self.variant_id,
            "ref_aa": self.ref_aa,
            "position": self.position,
            "alt_aa": self.alt_aa,
            "system": self.system,
            "evaluation_scope": self.evaluation_scope,
            "ppi_interfaces_evaluated": self.ppi_interfaces_evaluated,
            "target_chain": self.target_chain,
            "partner_chains": self.partner_chains,
            "energy_backend": self.energy_backend,
            "calibration_mode": self.calibration_mode,
            "cofactor_mode": self.cofactor_mode,
            "isds_v1_eligible": self.isds_v1_eligible,
            "isds_v2_eligible": self.isds_v2_eligible,
            "status": self.status,
            "qc_construct_status": self.qc_construct_status,
            "qc_bfactor_status": self.qc_bfactor_status,
            "qc_wt_clash_pass": self.qc_wt_clash_pass,
            "wt_clash_status": self.wt_clash_status,
            "wt_interaction_energy": self.wt_interaction_energy,
            "wt_vdw_clash": self.wt_vdw_clash,
            "qc_flags": self.qc_flags,
            "plddt": self.plddt,
            "best_plddt": self.best_plddt,
            "evaluable": self.evaluable,
            "intra_contacts": self.intra_contacts,
            "is_interface": self.is_interface,
            "inter_contacts": self.inter_contacts,
            "min_partner_dist_A": self.min_partner_dist_A,
            "interface_partner_chains": self.interface_partner_chains,
            "sasa_A2": self.sasa_A2,
            "rsasa": self.rsasa,
            "burial": self.burial,
            "grantham_distance": self.grantham_distance,
            "contact_disruption": self.contact_disruption,
            "comavi_score": self.comavi_score,
            "comavi_tier": self.comavi_tier,
            "ddg_monomer": self.ddg_monomer,
            "ddg_monomer_sd": self.ddg_monomer_sd,
            "ddg_complex_folding": self.ddg_complex_folding,
            "ddg_complex_folding_sd": self.ddg_complex_folding_sd,
            "ddg_binding": self.ddg_binding,
            "ddg_binding_sd": self.ddg_binding_sd,
            "raw_ddg_monomer": self.raw_ddg_monomer,
            "raw_ddg_complex_folding": self.raw_ddg_complex_folding,
            "raw_ddg_binding": self.raw_ddg_binding,
            "calibrated_ddg_monomer": self.calibrated_ddg_monomer,
            "calibrated_ddg_complex_folding": self.calibrated_ddg_complex_folding,
            "calibrated_ddg_binding": self.calibrated_ddg_binding,
            "isds_v2": self.isds_v2,
            "isds_v2_energy_component": self.isds_v2_energy_component,
            "isds_v2_context_component": self.isds_v2_context_component,
            "isds_v2_energy_ratio_uncapped": self.isds_v2_energy_ratio_uncapped,
            "isds_v2_dominant_axis": self.isds_v2_dominant_axis,
            "isds_v2_dominant_partner": self.isds_v2_dominant_partner,
            "isds_v2_dominant_signed_ddg": self.isds_v2_dominant_signed_ddg,
            "isds_v2_available": self.isds_v2_available,
            "isds_v2_eligible": self.isds_v2_eligible,
            "isds_v2_scope": self.isds_v2_scope,
            "isds_v2_metal_caveat": self.isds_v2_metal_caveat,
            "isds_v2_version": self.isds_v2_version,
            "metal_coordinating": self.metal_coordinating,
            "metal_flag_source": self.metal_flag_source,
            "metal_advisory": self.metal_advisory,
            "idr_functional_motifs": self.idr_functional_motifs,
            "idr_advisory": self.idr_advisory,
            "mechanism_call": self.mechanism_call,
            "scope_interpretation": self.scope_interpretation,
            "advisories": list(self.advisories),
        }


@dataclass(frozen=True)
class MultimerRunResult:
    """Complete result bundle returned by `run_multimer_pipeline`."""

    evaluation_scope: str
    ppi_interfaces_evaluated: bool
    structure_path: str
    structure_format: str
    system: str
    target_chain: str
    partner_chains: tuple[str, ...]
    energy_backend: str
    calibration_mode: str
    cofactor_mode: str
    isds_v1_eligible: bool
    inspection: ComplexInspectionResult
    interface_residues_by_chain: dict[str, list[int]]
    records: tuple[MultimerVariantRecord, ...]
    advisories: tuple[str, ...] = field(default_factory=tuple)
    isds_v2_eligible: bool = False
    energy_cutoff_kcal: float = DEFAULT_ENERGY_CUTOFF_KCAL

    def to_dataframe(self) -> pd.DataFrame:
        rows = []
        for rec in self.records:
            d = rec.to_dict()
            d["advisories"] = "; ".join(str(a) for a in d["advisories"] if a)
            d["energy_cutoff_kcal"] = self.energy_cutoff_kcal
            rows.append(d)
        return pd.DataFrame(rows)

    def write_csv(self, out_csv: str | Path) -> Path:
        out_p = Path(out_csv)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        self.to_dataframe().to_csv(out_p, index=False)
        return out_p

    def to_dict(self) -> dict[str, Any]:
        return {
            "evaluation_scope": self.evaluation_scope,
            "ppi_interfaces_evaluated": self.ppi_interfaces_evaluated,
            "structure_path": self.structure_path,
            "structure_format": self.structure_format,
            "system": self.system,
            "target_chain": self.target_chain,
            "partner_chains": list(self.partner_chains),
            "energy_backend": self.energy_backend,
            "calibration_mode": self.calibration_mode,
            "cofactor_mode": self.cofactor_mode,
            "isds_v1_eligible": self.isds_v1_eligible,
            "isds_v2_eligible": self.isds_v2_eligible,
            "energy_cutoff_kcal": self.energy_cutoff_kcal,
            "inspection": self.inspection.to_dict(),
            "interface_residues_by_chain": self.interface_residues_by_chain,
            "records": [r.to_dict() for r in self.records],
            "advisories": list(self.advisories),
        }


def _parse_multimer_variants(
    variants: str | Sequence[str | dict[str, Any]],
    default_gene: str,
) -> list[dict[str, Any]]:
    raw_items: list[Any]
    if isinstance(variants, str):
        raw_items = []
        for chunk in re.split(r"[,;\n]+", variants):
            chunk = chunk.strip()
            if not chunk:
                continue
            parts = re.split(r"\s+", chunk)
            if len(parts) == 2 and not _PLAIN_VARIANT_RE.match(parts[0]) and _PLAIN_VARIANT_RE.match(parts[1]):
                raw_items.append(chunk)
            else:
                raw_items.extend(parts)
    else:
        raw_items = list(variants)

    if not raw_items:
        raise ValueError("No variants supplied for multimer evaluation.")

    parsed: list[dict[str, Any]] = []
    for item in raw_items:
        if isinstance(item, dict):
            gene = normalize_gene_key(str(item.get("gene") or default_gene or "unknown"))
            ref = str(item["ref_aa"]).strip().upper()
            pos = int(item["position"])
            alt = str(item["alt_aa"]).strip().upper()
            var_label = f"{ref}{pos}{alt}"
            vid = str(item.get("variant_id") or f"{gene}_{var_label}")
            parsed.append(
                {
                    "gene": gene,
                    "ref_aa": ref,
                    "position": pos,
                    "alt_aa": alt,
                    "variant": var_label,
                    "variant_id": vid,
                }
            )
            continue

        tok = str(item).strip()
        m = _VARIANT_RE.match(tok)
        if not m:
            raise ValueError(
                f"Invalid missense variant token {tok!r}; expected e.g. 'K405E', 'p.K405E', or 'ZIC3:K405E'."
            )
        gene = normalize_gene_key(m.group("gene") or default_gene or "unknown")
        ref = m.group("ref").upper()
        pos = int(m.group("pos"))
        alt = m.group("alt").upper()
        if ref == alt:
            raise ValueError(f"Synonymous token {tok!r} is not a missense substitution.")
        var_label = f"{ref}{pos}{alt}"
        parsed.append(
            {
                "gene": gene,
                "ref_aa": ref,
                "position": pos,
                "alt_aa": alt,
                "variant": var_label,
                "variant_id": f"{gene}_{var_label}",
            }
        )
    return parsed


def _heavy_atoms(residue: Any) -> list[Any]:
    return [
        a
        for a in residue.get_atoms()
        if (a.element or a.get_name()[0]).strip().upper() not in ("H", "D")
    ]


def _compute_complex_interface_geometry(
    model: Any,
    target_chain: str,
    partner_chains: Sequence[str],
    cutoff: float = INTERFACE_CONTACT_CUTOFF_A,
) -> tuple[dict[str, list[int]], dict[int, dict[str, Any]]]:
    """Compute complex-wide PPI interface residues and per-target-residue contact stats."""

    t_chain = model[target_chain]
    target_residues = [r for r in t_chain.get_residues() if r.id[0] == " "]

    interface_by_chain: dict[str, set[int]] = {target_chain: set()}
    per_pos: dict[int, dict[str, Any]] = {}

    partner_ns: dict[str, tuple[NeighborSearch, list[Any]]] = {}
    for pc in partner_chains:
        interface_by_chain[pc] = set()
        if pc not in model:
            continue
        p_atoms = [
            a
            for r in model[pc].get_residues()
            if r.id[0] == " "
            for a in _heavy_atoms(r)
        ]
        if p_atoms:
            partner_ns[pc] = (NeighborSearch(p_atoms), p_atoms)

    for res in target_residues:
        pos = int(res.id[1])
        t_atoms = _heavy_atoms(res)
        if not t_atoms:
            continue

        contacting_partner_res: set[tuple[str, int]] = set()
        contacting_chains: list[str] = []
        min_dist = float("inf")

        for pc, (ns, _p_atoms) in partner_ns.items():
            pc_hits: set[int] = set()
            for ta in t_atoms:
                t_coord = ta.get_coord()
                for pa in ns.search(t_coord, cutoff, "A"):
                    p_res = pa.get_parent()
                    if p_res is None or p_res.id[0] != " ":
                        continue
                    p_pos = int(p_res.id[1])
                    d = float(((t_coord - pa.get_coord()) ** 2).sum() ** 0.5)
                    if d < min_dist:
                        min_dist = d
                    pc_hits.add(p_pos)
                    contacting_partner_res.add((pc, p_pos))
                    interface_by_chain[pc].add(p_pos)
            if pc_hits:
                contacting_chains.append(pc)
                interface_by_chain[target_chain].add(pos)

        per_pos[pos] = {
            "is_interface": len(contacting_partner_res) > 0,
            "inter_contacts": len(contacting_partner_res),
            "min_partner_dist_A": round(min_dist, 2) if math.isfinite(min_dist) else None,
            "interface_partner_chains": contacting_chains,
        }

    sorted_iface = {ch: sorted(vals) for ch, vals in interface_by_chain.items() if vals}
    return sorted_iface, per_pos


def _compute_intra_contacts(
    model: Any,
    chain_id: str,
    positions: Sequence[int],
    cutoff: float = INTERFACE_CONTACT_CUTOFF_A,
) -> dict[int, int]:
    """Count unique intra-chain heavy-atom residue neighbors (sequence separation >= 3)."""

    chain = model[chain_id]
    residues = [r for r in chain.get_residues() if r.id[0] == " "]
    res_by_pos = {int(r.id[1]): r for r in residues}
    idx_by_pos = {int(r.id[1]): i for i, r in enumerate(residues)}
    all_atoms = [a for r in residues for a in _heavy_atoms(r)]
    if not all_atoms:
        return {}
    ns = NeighborSearch(all_atoms)
    out: dict[int, int] = {}
    for pos in positions:
        res = res_by_pos.get(int(pos))
        if res is None:
            continue
        my_idx = idx_by_pos[int(pos)]
        nb_set: set[int] = set()
        for atom in _heavy_atoms(res):
            for nb in ns.search(atom.get_coord(), cutoff, "R"):
                if nb.id[0] != " ":
                    continue
                opos = int(nb.id[1])
                oidx = idx_by_pos.get(opos)
                if oidx is None or abs(my_idx - oidx) < 3:
                    continue
                nb_set.add(opos)
        out[int(pos)] = len(nb_set)
    return out


def _compute_sasa_and_burial(
    structure: Any,
    chain_id: str,
    positions: Sequence[int],
    intra_contacts: dict[int, int],
) -> tuple[dict[int, float], dict[int, float], dict[int, str]]:
    """Compute complex-context per-residue SASA/rSASA and burial matching COMAVI v7."""

    sasa_map: dict[int, float] = {}
    rsasa_map: dict[int, float] = {}
    burial_map: dict[int, str] = {}

    try:
        sr = ShrakeRupley()
        sr.compute(structure, level="R")
        model = next(structure.get_models())
        chain = model[chain_id]
        pos_set = set(int(p) for p in positions)
        for res in chain.get_residues():
            if res.id[0] != " ":
                continue
            pos = int(res.id[1])
            if pos not in pos_set:
                continue
            if hasattr(res, "sasa"):
                s_val = round(float(res.sasa), 2)
                sasa_map[pos] = s_val
                aa1 = _AA3_TO_1.get(res.get_resname().strip().upper(), "")
                if aa1 in _MAX_SASA:
                    rsa = round(s_val / _MAX_SASA[aa1], 4)
                    rsasa_map[pos] = rsa
                    if rsa < 0.10:
                        burial_map[pos] = "buried_core"
                    elif rsa < 0.25:
                        burial_map[pos] = "partially_buried"
                    else:
                        burial_map[pos] = "surface_exposed"
    except Exception:
        pass

    # Fallback to neighbor-count burial if ShrakeRupley could not classify a residue
    for pos in positions:
        p = int(pos)
        if p not in burial_map:
            c = intra_contacts.get(p, 0)
            if c >= 14:
                burial_map[p] = "buried_core"
            elif c >= 8:
                burial_map[p] = "partially_buried"
            else:
                burial_map[p] = "surface_exposed"
    return sasa_map, rsasa_map, burial_map


def _score_multimer_comavi(
    intra_contacts: int,
    inter_contacts: int,
    n_interface_partners: int,
    burial: str,
    gd: float,
    plddt: float | None,
) -> tuple[float, str, float, bool]:
    """Compute canonical COMAVI v7 Tier 1-4 score with pLDDT-gated +1.5 / +2.0 interface bonus."""

    sev = substitution_severity(gd)
    plddt_ok = plddt is None or plddt >= 50.0
    eff_inter = inter_contacts if plddt_ok else 0
    total_contacts = intra_contacts + eff_inter
    disruption = round(sev * total_contacts, 2)

    if disruption >= 20.0:
        d_pts = 4.0
    elif disruption >= 10.0:
        d_pts = 3.0
    elif disruption >= 4.0:
        d_pts = 2.0
    elif disruption >= 1.0:
        d_pts = 1.0
    else:
        d_pts = 0.0

    # Canonical COMAVI v7 interface bonus (pLDDT >= 50 gated)
    if plddt_ok and n_interface_partners >= 2:
        iface_pts = 2.0
    elif plddt_ok and n_interface_partners == 1:
        iface_pts = 1.5
    else:
        iface_pts = 0.0

    burial_pts = 2.0 if burial == "buried_core" else (1.0 if burial == "partially_buried" else 0.0)
    raw_score = d_pts + iface_pts + burial_pts

    if plddt is not None:
        if plddt < 50.0:
            mult = 0.4
        elif plddt < 70.0:
            mult = 0.7
        else:
            mult = 1.0
    else:
        mult = 1.0

    score = round(raw_score * mult, 2)
    if not plddt_ok:
        tier = "Tier 4"
    elif score >= 5.0:
        tier = "Tier 1"
    elif score >= 3.0:
        tier = "Tier 2"
    elif score >= 1.5:
        tier = "Tier 3"
    else:
        tier = "Tier 4"
    return score, tier, disruption, plddt_ok


def _classify_multimer_mechanism(
    *,
    backend_name: str,
    evaluable: bool,
    is_interface: bool,
    ddg_monomer: float | None,
    ddg_complex_folding: float | None,
    ddg_binding: float | None,
    metal_coordinating: bool,
    energy_cutoff_kcal: float = DEFAULT_ENERGY_CUTOFF_KCAL,
) -> tuple[str, str]:
    """Return directional mechanism_call and actionable experimental scope_interpretation.

    ``energy_cutoff_kcal`` is applied uniformly to |ddG| on all three energy terms.
    """

    if backend_name == "geometry_only":
        if not evaluable:
            return (
                "geometry_triage_low_confidence",
                "Geometry triage only (pLDDT < 50 / disordered): energetic ΔΔG withheld; "
                "inspect UniProt motifs, splicing, or non-structural mechanisms.",
            )
        if is_interface:
            return (
                "geometry_triage_only",
                "Geometry triage only (PPI interface site): run MIT ThermoMPNN/StaB-ddG or FoldX 5.1 "
                "to separate folding destabilization (VAMP-seq/abundance) from PPI disruption (co-IP/BLI).",
            )
        return (
            "geometry_triage_only",
            "Geometry triage only (non-interface site): run MIT ThermoMPNN/StaB-ddG or FoldX 5.1 "
            "to quantify folding stability (VAMP-seq/abundance) and check untested partners.",
        )

    if not evaluable:
        return (
            "structure_low_confidence_or_blocked",
            "Structure low-confidence (pLDDT < 50) or failed construct pre-flight: energetics gated; "
            "evaluate non-structural mechanisms (SLiMs, PTMs, splicing) or experimental rescue.",
        )

    fold_vals = [v for v in (ddg_monomer, ddg_complex_folding) if v is not None]
    cut = energy_cutoff_kcal
    fold_destab = any(v >= cut for v in fold_vals)
    fold_stab = (not fold_destab) and any(v <= -cut for v in fold_vals)
    bind_destab = ddg_binding is not None and ddg_binding >= cut
    bind_stab = ddg_binding is not None and ddg_binding <= -cut

    if fold_destab and bind_destab:
        call = "fold_and_ppi_destabilization"
        interp = (
            "Predicted fold destabilization AND PPI binding disruption: prioritize cellular protein "
            "abundance / VAMP-seq assay alongside co-IP or BLI/SPR binding confirmation."
        )
    elif (not fold_destab) and bind_destab:
        call = "monomer_silent_ppi_disruption"
        interp = (
            "Predicted monomer-silent PPI binding disruption: folding appears intact, so prioritize "
            "direct interaction assays (co-IP, BLI/SPR, Y2H) rather than abundance-only screens."
        )
    elif fold_destab:
        call = "folding_destabilization"
        interp = (
            "Predicted folding destabilization (monomer/complex): prioritize protein stability or "
            "cellular abundance assay (VAMP-seq, Western blot, thermal shift)."
        )
    elif bind_stab:
        call = "ppi_stabilization"
        interp = (
            "Predicted PPI interface stabilization (potential gain-of-function / altered affinity): "
            "validate binding kinetics and stoichiometry by BLI/SPR or co-IP."
        )
    elif fold_stab:
        call = "folding_stabilization"
        interp = (
            "Predicted fold stabilization: assess conformational rigidity or altered regulation in functional assays."
        )
    elif is_interface:
        call = "interface_variant_ddg_neutral"
        interp = (
            "Located at the modeled PPI interface with neutral predicted ΔΔG: does not exclude "
            "untested interaction partners, subtle electrostatic/allosteric shifts, or non-structural effects."
        )
    else:
        call = "no_structural_effect_detected"
        interp = (
            "No destabilizing folding or modeled-PPI effect detected: does not exclude untested "
            "binding partners, DNA/cofactor contacts, splicing, or PTM/regulatory mechanisms."
        )

    if metal_coordinating and call in ("no_structural_effect_detected", "interface_variant_ddg_neutral"):
        interp += " Caution: residue is flagged as metal-coordinating (ADR 0022)."
    return call, interp


def _run_stabddg_multimer_batch(
    *,
    structure_path: Path,
    target_chain: str,
    partner_chains: tuple[str, ...],
    valid_variants: list[dict[str, Any]],
    python_bin: str | Path | None,
    models_dir: str | Path | None,
    mc_samples: int,
    seed: int,
) -> dict[str, dict[str, Any]]:
    """Execute batched 3-axis MIT ThermoMPNN + StaB-ddG inference via isolated sidecar worker."""

    backend = StaBddGBackend(
        python_bin=python_bin,
        models_dir=models_dir,
        mc_samples=mc_samples,
        seed=seed,
        calibration_mode="uniform_2x_adr0023",
    )
    backend.check_dependencies(require_script=True, monomer_mode=True)
    backend.check_dependencies(require_script=True, monomer_mode=False)

    if not valid_variants:
        return {}

    keep_complex = [target_chain] + [c for c in partner_chains if c != target_chain]
    with tempfile.TemporaryDirectory(prefix="comavi_mm_stab_") as tmp:
        tdir = Path(tmp)
        mono_pdb = extract_chain_subset_pdb(structure_path, [target_chain], tdir / "monomer.pdb", keep_metals=False)
        comp_pdb = extract_chain_subset_pdb(structure_path, keep_complex, tdir / "complex.pdb", keep_metals=False)

        mut_payloads: list[dict[str, Any]] = []
        for v in valid_variants:
            idx0 = map_pdb_resseq_to_seq_index(
                mono_pdb, target_chain, int(v["position"]), v["ref_aa"], one_based=False
            )
            mut_payloads.append(
                {
                    "id": v["variant_id"],
                    "chain_id": target_chain,
                    "pdb_position": int(v["position"]),
                    "seq_index_0based": idx0,
                    "seq_index_1based": idx0 + 1,
                    "ref_aa": v["ref_aa"],
                    "alt_aa": v["alt_aa"],
                }
            )

        r_mono = backend._invoke_worker(
            {
                "mode": "thermompnn_fold",
                "pdb_path": str(mono_pdb.resolve()),
                "chain_id": target_chain,
                "device": backend.device,
                "mutations": mut_payloads,
            }
        )
        r_cx = backend._invoke_worker(
            {
                "mode": "stabddg_fold",
                "pdb_path": str(comp_pdb.resolve()),
                "chains": keep_complex,
                "device": backend.device,
                "mc_samples": mc_samples,
                "seed": seed,
                "mutations": mut_payloads,
            }
        )
        r_bind = backend._invoke_worker(
            {
                "mode": "stabddg_bind",
                "pdb_path": str(comp_pdb.resolve()),
                "group1_chains": [target_chain],
                "group2_chains": list(partner_chains),
                "device": backend.device,
                "mc_samples": mc_samples,
                "seed": seed,
                "mutations": mut_payloads,
            }
        )

    mono_by_id = {r["id"]: r for r in r_mono["results"]}
    cx_by_id = {r["id"]: r for r in r_cx["results"]}
    bind_by_id = {r["id"]: r for r in r_bind["results"]}

    out: dict[str, dict[str, Any]] = {}
    for v in valid_variants:
        vid = v["variant_id"]
        out[vid] = {
            "raw_ddg_monomer": float(mono_by_id[vid]["ddg"]),
            "raw_ddg_complex_folding": float(cx_by_id[vid]["ddg"]),
            "raw_ddg_complex_folding_sd": float(cx_by_id[vid].get("mc_sd", 0.0)),
            "raw_ddg_binding": float(bind_by_id[vid]["ddg"]),
            "raw_ddg_binding_sd": float(bind_by_id[vid].get("mc_sd", 0.0)),
        }
    return out


def _parse_foldx_buildmodel_dif(dif_path: Path) -> tuple[float, float, float | None]:
    """Parse mean total energy ΔΔG, SD across runs, and Partial Covalent Bonds from Dif_*.fxout."""

    lines = dif_path.read_text(encoding="utf-8", errors="replace").splitlines()
    hdr_idx = None
    for i, ln in enumerate(lines):
        if ln.startswith("Pdb\t") and "total energy" in ln.lower():
            hdr_idx = i
            break
    if hdr_idx is None:
        raise ValueError(f"Unable to locate Dif_*.fxout header in {dif_path}")
    headers = [h.strip() for h in lines[hdr_idx].split("\t")]
    tot_i = next(i for i, h in enumerate(headers) if h.lower() == "total energy")
    pcov_i = next((i for i, h in enumerate(headers) if h.lower() == "partial covalent bonds"), None)

    vals: list[float] = []
    pcovs: list[float] = []
    for ln in lines[hdr_idx + 1 :]:
        if not ln.strip():
            continue
        parts = ln.split("\t")
        if len(parts) <= tot_i:
            continue
        try:
            vals.append(float(parts[tot_i]))
            if pcov_i is not None and len(parts) > pcov_i:
                pcovs.append(float(parts[pcov_i]))
        except ValueError:
            continue
    if not vals:
        raise ValueError(f"No replicate energy rows parsed from {dif_path}")
    mean_v = sum(vals) / len(vals)
    sd_v = (
        math.sqrt(sum((x - mean_v) ** 2 for x in vals) / (len(vals) - 1))
        if len(vals) >= 2
        else 0.0
    )
    mean_pcov = (sum(pcovs) / len(pcovs)) if pcovs else None
    return mean_v, sd_v, mean_pcov


def _run_foldx_multimer_live(
    *,
    structure_path: Path,
    target_chain: str,
    partner_chains: tuple[str, ...],
    valid_variants: list[dict[str, Any]],
    foldx_binary: Path,
    cofactor_mode: str,
    replicates: int,
) -> dict[str, dict[str, Any]]:
    """Run live FoldX 5.1 monomer + complex BuildModel + AnalyseComplex with strict Interaction_*_AC parsing."""

    if not foldx_binary.is_file():
        raise FileNotFoundError(f"FoldX 5.1 binary not found: {foldx_binary}")
    if not valid_variants:
        return {}

    keep_metals = cofactor_mode == "holo_zn"
    keep_complex = [target_chain] + [c for c in partner_chains if c != target_chain]
    ac_chains = f"{target_chain},{''.join(partner_chains)}"
    out: dict[str, dict[str, Any]] = {}

    with tempfile.TemporaryDirectory(prefix="comavi_mm_fx_") as tmp:
        tdir = Path(tmp)
        mono_dir = tdir / "monomer"
        comp_dir = tdir / "complex"
        mono_dir.mkdir()
        comp_dir.mkdir()

        mono_pdb = extract_chain_subset_pdb(structure_path, [target_chain], mono_dir / "monomer.pdb", keep_metals=keep_metals)
        comp_pdb = extract_chain_subset_pdb(structure_path, keep_complex, comp_dir / "complex.pdb", keep_metals=keep_metals)

        # RepairPDB on monomer & complex
        subprocess.run(
            [str(foldx_binary), "--command=RepairPDB", f"--pdb={mono_pdb.name}", "--water=-IGNORE"],
            cwd=mono_dir, capture_output=True, text=True, check=True,
        )
        subprocess.run(
            [str(foldx_binary), "--command=RepairPDB", f"--pdb={comp_pdb.name}", "--water=-IGNORE"],
            cwd=comp_dir, capture_output=True, text=True, check=True,
        )
        mono_rep = mono_dir / "monomer_Repair.pdb"
        comp_rep = comp_dir / "complex_Repair.pdb"

        zn_audit = (
            audit_holo_zn_pdb(comp_pdb, repaired_path=comp_rep, min_dist=1.9, max_dist=2.7)
            if keep_metals
            else None
        )

        # WT AnalyseComplex on repaired complex (strict Interaction_*_AC.fxout parsing)
        wt_ac_dir = comp_dir / "wt_ac"
        wt_ac_dir.mkdir()
        shutil.copy2(comp_rep, wt_ac_dir / comp_rep.name)
        subprocess.run(
            [
                str(foldx_binary), "--command=AnalyseComplex",
                f"--pdb={comp_rep.name}", f"--analyseComplexChains={ac_chains}", "--water=-IGNORE",
            ],
            cwd=wt_ac_dir, capture_output=True, text=True, check=True,
        )
        wt_inter_files = sorted(wt_ac_dir.glob("Interaction_*_AC.fxout"))
        if not wt_inter_files:
            raise RuntimeError("FoldX AnalyseComplex did not emit Interaction_*_AC.fxout for WT complex.")
        wt_ac = parse_analyse_complex_interaction(wt_inter_files[0])

        for v in valid_variants:
            vid = v["variant_id"]
            mut_code = f"{v['ref_aa']}{target_chain}{v['position']}{v['alt_aa']};"

            # Monomer BuildModel
            vm_dir = mono_dir / f"bm_{vid}"
            vm_dir.mkdir()
            shutil.copy2(mono_rep, vm_dir / mono_rep.name)
            (vm_dir / "individual_list.txt").write_text(mut_code + "\n", encoding="utf-8")
            subprocess.run(
                [
                    str(foldx_binary), "--command=BuildModel", f"--pdb={mono_rep.name}",
                    "--mutant-file=individual_list.txt", f"--numberOfRuns={int(replicates)}", "--water=-IGNORE",
                ],
                cwd=vm_dir, capture_output=True, text=True, check=True,
            )
            m_dif = sorted(vm_dir.glob("Dif_*.fxout"))[0]
            m_ddg, m_sd, m_pcov = _parse_foldx_buildmodel_dif(m_dif)

            # Complex BuildModel
            vc_dir = comp_dir / f"bm_{vid}"
            vc_dir.mkdir()
            shutil.copy2(comp_rep, vc_dir / comp_rep.name)
            (vc_dir / "individual_list.txt").write_text(mut_code + "\n", encoding="utf-8")
            subprocess.run(
                [
                    str(foldx_binary), "--command=BuildModel", f"--pdb={comp_rep.name}",
                    "--mutant-file=individual_list.txt", f"--numberOfRuns={int(replicates)}", "--water=-IGNORE",
                ],
                cwd=vc_dir, capture_output=True, text=True, check=True,
            )
            c_dif = sorted(vc_dir.glob("Dif_*.fxout"))[0]
            c_ddg, c_sd, c_pcov = _parse_foldx_buildmodel_dif(c_dif)

            # Paired AnalyseComplex per replicate (WT_i vs Mut_i)
            bind_deltas: list[float] = []
            for rep_i in range(int(replicates)):
                mut_pdb_i = vc_dir / f"complex_Repair_1_{rep_i}.pdb"
                wt_pdb_i = vc_dir / f"WT_complex_Repair_1_{rep_i}.pdb"
                if not mut_pdb_i.is_file() or not wt_pdb_i.is_file():
                    continue
                ac_r = vc_dir / f"ac_{rep_i}"
                ac_r.mkdir()
                shutil.copy2(wt_pdb_i, ac_r / wt_pdb_i.name)
                shutil.copy2(mut_pdb_i, ac_r / mut_pdb_i.name)
                subprocess.run(
                    [
                        str(foldx_binary), "--command=AnalyseComplex",
                        f"--pdb={wt_pdb_i.name}", f"--analyseComplexChains={ac_chains}", "--water=-IGNORE",
                    ],
                    cwd=ac_r, capture_output=True, text=True, check=True,
                )
                subprocess.run(
                    [
                        str(foldx_binary), "--command=AnalyseComplex",
                        f"--pdb={mut_pdb_i.name}", f"--analyseComplexChains={ac_chains}", "--water=-IGNORE",
                    ],
                    cwd=ac_r, capture_output=True, text=True, check=True,
                )
                w_fx = parse_analyse_complex_interaction(sorted(ac_r.glob(f"Interaction_{wt_pdb_i.stem}_AC.fxout"))[0])
                m_fx = parse_analyse_complex_interaction(sorted(ac_r.glob(f"Interaction_{mut_pdb_i.stem}_AC.fxout"))[0])
                bind_deltas.append(m_fx["interaction_energy"] - w_fx["interaction_energy"])

            b_ddg = (sum(bind_deltas) / len(bind_deltas)) if bind_deltas else None
            b_sd = (
                math.sqrt(sum((x - b_ddg) ** 2 for x in bind_deltas) / (len(bind_deltas) - 1))
                if (b_ddg is not None and len(bind_deltas) >= 2)
                else (0.0 if b_ddg is not None else None)
            )
            pcov_peak = max([abs(x) for x in (m_pcov, c_pcov) if x is not None], default=0.0)
            out[vid] = {
                "monomer_ddg": m_ddg,
                "monomer_sd": m_sd,
                "complex_fold_ddg": c_ddg,
                "complex_fold_sd": c_sd,
                "binding_ddg": b_ddg,
                "binding_sd": b_sd,
                "wt_interaction_energy": wt_ac["interaction_energy"],
                "wt_vdw_clash": wt_ac["vdw_clash"],
                "partial_covalent_bonds": pcov_peak,
                "holo_zn_passed": zn_audit.passed if zn_audit is not None else True,
                "holo_zn_advisory": zn_audit.advisory if zn_audit is not None else None,
            }
    return out


def run_multimer_pipeline(config: MultimerRunConfig) -> MultimerRunResult:
    """Execute first-class COMAVI multimer / PPI complex geometry + 3-axis energetic pipeline."""

    struct_path = Path(config.structure_path)
    if not struct_path.is_file():
        raise FileNotFoundError(f"Complex structure not found: {struct_path}")

    inspection = inspect_complex_structure(struct_path)
    target_chain = str(config.target_chain).strip()
    partner_chains = tuple(
        dict.fromkeys(str(c).strip() for c in config.partner_chains if str(c).strip() and str(c).strip() != target_chain)
    )
    if not target_chain or target_chain not in inspection.protein_chains:
        raise ValueError(
            f"target_chain {target_chain!r} is not a detected protein chain "
            f"(available protein chains: {list(inspection.protein_chains)})."
        )
    if not partner_chains:
        raise ValueError(
            f"partner_chains must include at least one protein chain distinct from {target_chain!r} "
            f"(available protein chains: {list(inspection.protein_chains)})."
        )
    invalid_partners = [c for c in partner_chains if c not in inspection.protein_chains]
    if invalid_partners:
        raise ValueError(
            f"partner_chains {invalid_partners} are not valid protein chains "
            f"(available protein chains: {list(inspection.protein_chains)}; "
            f"nucleic acid chains excluded per ADR 0021: {list(inspection.nucleic_acid_chains)})."
        )

    bname = str(config.backend_name).strip().lower().replace("-", "_")
    if bname not in ("geometry_only", "stab_ddg", "foldx51"):
        raise ValueError(f"Unsupported multimer backend {config.backend_name!r}; expected geometry_only, stab_ddg, or foldx51.")

    cofactor_mode = str(config.cofactor_mode or "apo").strip().lower()
    if cofactor_mode not in ("apo", "holo_zn"):
        raise ValueError(f"Unsupported cofactor_mode {config.cofactor_mode!r}; expected 'apo' or 'holo_zn'.")
    if cofactor_mode == "holo_zn" and bname != "foldx51":
        cofactor_mode = "apo"

    calibration_mode = "uniform_2x_adr0023" if bname == "stab_ddg" else ""
    isds_v1_eligible = bname == "foldx51" and cofactor_mode == "apo"
    system_name = config.system_name or f"{struct_path.stem}_{target_chain}_vs_{''.join(partner_chains)}"
    th = config.thresholds or QCThresholds()
    energy_cutoff = validate_energy_cutoff(config.energy_cutoff_kcal)

    parsed_variants = _parse_multimer_variants(config.variants, default_gene=config.gene)
    structure, fmt = _load_biopython_structure(struct_path)
    model = next(structure.get_models())

    # PR-1 B-factor / pLDDT gate
    plddt_qc = check_bfactor_plddt(struct_path, target_chain, is_alphafold=config.is_alphafold)
    plddt_by_pos: dict[int, float] = plddt_qc.details.get("plddt_by_position", {})

    # Complex-wide PPI interface geometry + per-variant contacts & SASA/burial
    interface_by_chain, iface_per_pos = _compute_complex_interface_geometry(
        model, target_chain, partner_chains, cutoff=INTERFACE_CONTACT_CUTOFF_A
    )

    construct_checks: dict[str, Any] = {}
    valid_variants: list[dict[str, Any]] = []
    valid_positions: list[int] = []
    for v in parsed_variants:
        pos = int(v["position"])
        if pos <= 0:
            # Explicit PR-1 position <= 0 skip
            construct_checks[v["variant_id"]] = check_construct_and_wt(structure, target_chain, pos, v["ref_aa"])
            continue
        ck = check_construct_and_wt(structure, target_chain, pos, v["ref_aa"])
        construct_checks[v["variant_id"]] = ck
        if ck.passed:
            valid_variants.append(v)
            valid_positions.append(pos)

    intra_map = _compute_intra_contacts(model, target_chain, valid_positions, cutoff=INTERFACE_CONTACT_CUTOFF_A)
    sasa_map, rsasa_map, burial_map = _compute_sasa_and_burial(structure, target_chain, valid_positions, intra_map)

    # Backend 3-axis execution
    run_advisories: list[str] = list(inspection.warnings)
    if bname == "stab_ddg":
        run_advisories.append(OPEN_MIT_METAL_LIMITATION_ADVISORY)
    elif bname == "foldx51" and cofactor_mode == "holo_zn":
        run_advisories.append(
            "ADR 0022 (Z2-Scoped holo-Zn mode): directional/ranking use only; excluded from frozen ISDS-v1."
        )

    stab_scores: dict[str, dict[str, Any]] = {}
    fx_scores: dict[str, dict[str, Any]] = {}
    if bname == "stab_ddg" and valid_variants:
        if config.stab_ddg_runner is not None:
            stab_scores = config.stab_ddg_runner(
                structure_path=struct_path,
                target_chain=target_chain,
                partner_chains=partner_chains,
                variants=valid_variants,
            )
        else:
            stab_scores = _run_stabddg_multimer_batch(
                structure_path=struct_path,
                target_chain=target_chain,
                partner_chains=partner_chains,
                valid_variants=valid_variants,
                python_bin=config.open_ddg_python,
                models_dir=config.models_dir,
                mc_samples=config.mc_samples,
                seed=config.seed,
            )
    elif bname == "foldx51" and valid_variants:
        if config.foldx_runner is not None:
            fx_scores = config.foldx_runner(
                structure_path=struct_path,
                target_chain=target_chain,
                partner_chains=partner_chains,
                variants=valid_variants,
                cofactor_mode=cofactor_mode,
                replicates=config.replicates,
            )
        else:
            if config.foldx_binary is None:
                raise FileNotFoundError("foldx51 backend requires a valid local foldx_binary path.")
            fx_scores = _run_foldx_multimer_live(
                structure_path=struct_path,
                target_chain=target_chain,
                partner_chains=partner_chains,
                valid_variants=valid_variants,
                foldx_binary=Path(config.foldx_binary),
                cofactor_mode=cofactor_mode,
                replicates=config.replicates,
            )

    records: list[MultimerVariantRecord] = []
    partner_str = ",".join(partner_chains)

    for v in parsed_variants:
        vid = v["variant_id"]
        pos = int(v["position"])
        ck = construct_checks[vid]
        gd = grantham_distance(v["ref_aa"], v["alt_aa"])
        plddt_val = plddt_by_pos.get(pos) if ck.passed else None
        row_flags: list[str] = []
        row_advisories: list[str] = []

        if plddt_qc.status in ("warn", "fail"):
            row_flags.append(f"bfactor:{plddt_qc.status}({system_name})")
        if not ck.passed:
            row_flags.append(f"construct:{ck.status}({system_name})")
            row_advisories.append(ck.message)

        feat = annotate_variant_features(
            position=pos,
            structure=structure if ck.passed else None,
            chain_id=target_chain,
            uniprot_id=(config.uniprot_id or "").strip().upper() or None,
            plddt=plddt_val,
            offline=config.offline,
            feature_json=config.feature_json,
        )
        motifs_str = "; ".join(
            (m.get("description") or m.get("type") or str(m)) if isinstance(m, dict) else str(m)
            for m in feat.idr_functional_motifs
        )
        if feat.metal_advisory:
            row_advisories.append(feat.metal_advisory)
        if feat.idr_advisory:
            row_advisories.append(feat.idr_advisory)

        if not ck.passed:
            records.append(
                MultimerVariantRecord(
                    gene=v["gene"],
                    variant=v["variant"],
                    variant_id=vid,
                    ref_aa=v["ref_aa"],
                    position=pos,
                    alt_aa=v["alt_aa"],
                    system=system_name,
                    evaluation_scope="multimer_complex",
                    ppi_interfaces_evaluated=True,
                    target_chain=target_chain,
                    partner_chains=partner_str,
                    energy_backend=bname,
                    calibration_mode=calibration_mode,
                    cofactor_mode=cofactor_mode,
                    isds_v1_eligible=isds_v1_eligible,
                    status="skipped_preflight",
                    qc_construct_status=ck.status,
                    qc_bfactor_status=plddt_qc.status,
                    qc_wt_clash_pass=None,
                    wt_clash_status="not_run",
                    wt_interaction_energy=None,
                    wt_vdw_clash=None,
                    qc_flags=";".join(row_flags),
                    plddt=plddt_val,
                    best_plddt=plddt_val,
                    evaluable=False,
                    intra_contacts=None,
                    is_interface=False,
                    inter_contacts=0,
                    min_partner_dist_A=None,
                    interface_partner_chains="",
                    sasa_A2=None,
                    rsasa=None,
                    burial=None,
                    grantham_distance=gd,
                    contact_disruption=None,
                    comavi_score=None,
                    comavi_tier="Not Evaluable",
                    ddg_monomer=None,
                    ddg_monomer_sd=None,
                    ddg_complex_folding=None,
                    ddg_complex_folding_sd=None,
                    ddg_binding=None,
                    ddg_binding_sd=None,
                    raw_ddg_monomer=None,
                    raw_ddg_complex_folding=None,
                    raw_ddg_binding=None,
                    calibrated_ddg_monomer=None,
                    calibrated_ddg_complex_folding=None,
                    calibrated_ddg_binding=None,
                    metal_coordinating=feat.metal_coordinating,
                    metal_flag_source=feat.metal_flag_source,
                    metal_advisory=feat.metal_advisory,
                    idr_functional_motifs=motifs_str,
                    idr_advisory=feat.idr_advisory,
                    mechanism_call="structure_low_confidence_or_blocked",
                    scope_interpretation=f"Skipped pre-flight ({ck.status}): {ck.message}",
                    advisories=tuple(row_advisories),
                    **compute_isds_v2(
                        "Not Evaluable",
                        (),
                        energy_backend=bname,
                        calibration_mode=calibration_mode,
                        evaluation_scope="multimer_complex",
                        metal_coordinating=feat.metal_coordinating,
                        evaluable=False,
                        qc_pass=False,
                    ).to_dict(),
                )
            )
            continue

        iface_info = iface_per_pos.get(
            pos,
            {"is_interface": False, "inter_contacts": 0, "min_partner_dist_A": None, "interface_partner_chains": []},
        )
        intra_c = intra_map.get(pos, 0)
        inter_c = int(iface_info["inter_contacts"])
        iface_partners = list(iface_info["interface_partner_chains"])
        burial = burial_map.get(pos, "surface_exposed")

        score, tier, disruption, evaluable = _score_multimer_comavi(
            intra_contacts=intra_c,
            inter_contacts=inter_c,
            n_interface_partners=len(iface_partners),
            burial=burial,
            gd=gd,
            plddt=plddt_val,
        )
        if not plddt_qc.passed and config.is_alphafold:
            evaluable = False
            tier = "Not Evaluable"

        # 3-axis energetics extraction & QC gating
        ddg_m = ddg_m_sd = ddg_c = ddg_c_sd = ddg_b = ddg_b_sd = None
        raw_m = raw_c = raw_b = cal_m = cal_c = cal_b = None
        wt_ie = wt_vdw = None
        wt_clash_status = "not_applicable"
        qc_wt_clash_pass: bool | None = None
        row_status = "ok"

        if bname == "stab_ddg" and vid in stab_scores:
            sc = stab_scores[vid]
            raw_m = round(float(sc["raw_ddg_monomer"]), 4)
            raw_c = round(float(sc["raw_ddg_complex_folding"]), 4)
            raw_b = round(float(sc["raw_ddg_binding"]), 4)
            cal_m = round(calibrate_open_mit_ddg(raw_m, "monomer_folding", calibration_mode="uniform_2x_adr0023"), 4)
            cal_c = round(calibrate_open_mit_ddg(raw_c, "complex_folding", calibration_mode="uniform_2x_adr0023"), 4)
            cal_b = round(calibrate_open_mit_ddg(raw_b, "protein_protein_binding", calibration_mode="uniform_2x_adr0023"), 4)
            ddg_m = cal_m
            ddg_c = cal_c
            ddg_b = cal_b
            if sc.get("raw_ddg_complex_folding_sd") is not None:
                ddg_c_sd = round(float(sc["raw_ddg_complex_folding_sd"]) / OPEN_MIT_ZERO_INT_SLOPES["complex_folding"], 4)
            if sc.get("raw_ddg_binding_sd") is not None:
                ddg_b_sd = round(float(sc["raw_ddg_binding_sd"]) / OPEN_MIT_ZERO_INT_SLOPES["protein_protein_binding"], 4)
            row_advisories.append(
                f"{OPEN_MIT_CALIBRATION_SOURCE} (uniform 2x scale k=0.50); {OPEN_MIT_METAL_LIMITATION_ADVISORY}"
            )

        elif bname == "foldx51" and vid in fx_scores:
            fx = fx_scores[vid]
            # Parse Interaction_*_AC.fxout if raw paths were provided by runner
            wt_ie = fx.get("wt_interaction_energy")
            wt_vdw = fx.get("wt_vdw_clash")
            raw_bind_fx = fx.get("binding_ddg")
            if fx.get("interaction_fxout_wt") is not None:
                parsed_wt = parse_analyse_complex_interaction(fx["interaction_fxout_wt"])
                wt_ie = parsed_wt["interaction_energy"]
                wt_vdw = parsed_wt["vdw_clash"]
                if fx.get("interaction_fxout_mut") is not None and raw_bind_fx is None:
                    parsed_mut = parse_analyse_complex_interaction(fx["interaction_fxout_mut"])
                    raw_bind_fx = parsed_mut["interaction_energy"] - wt_ie

            # Holo-Zn audit (ADR 0022)
            if cofactor_mode == "holo_zn":
                if fx.get("holo_zn_passed") is False:
                    row_status = "blocked_holo_zn"
                    row_flags.append(f"holo_zn_dropped({system_name})")
                if fx.get("holo_zn_advisory"):
                    row_advisories.append(str(fx["holo_zn_advisory"]))
                pcov_v = fx.get("partial_covalent_bonds")
                if pcov_v is not None and abs(float(pcov_v)) > 1e-6:
                    row_advisories.append(_PCOV_OVERSCALE_ADVISORY)

            # WT clash gate (strictly excludes binding ONLY on fail)
            binding_excluded = False
            if wt_ie is not None or wt_vdw is not None:
                clash_res = check_wt_clash(
                    wt_ie,
                    wt_vdw,
                    fail_ie=th.wt_clash_fail_ie,
                    warn_ie=th.wt_clash_warn_ie,
                    fail_clash=th.wt_clash_fail_vdw,
                    warn_clash=th.wt_clash_warn_vdw,
                )
                wt_clash_status = clash_res.status
                qc_wt_clash_pass = clash_res.status != "fail"
                if clash_res.advisory:
                    row_advisories.append(clash_res.advisory)
                if clash_res.status == "fail":
                    binding_excluded = True
                    row_flags.append(f"wt_clash_fail({system_name})")
                elif clash_res.status == "warn":
                    row_flags.append(f"wt_clash_warn({system_name})")
            else:
                wt_clash_status = "pass"
                qc_wt_clash_pass = True

            def _apply_ci(axis_name: str, val: Any, sd_val: Any) -> tuple[float | None, float | None]:
                if val is None:
                    return None, None
                fv = float(val)
                fsd = float(sd_val) if sd_val is not None else 0.0
                ci = check_replicate_ci(fv, fsd, z=th.replicate_ci_z)
                if not ci.passed:
                    if abs(fv) >= 1.0:
                        row_flags.append(f"ci_fail:{axis_name}({system_name})")
                    return None, round(fsd, 4)
                return round(fv, 4), round(fsd, 4)

            if row_status != "blocked_holo_zn":
                ddg_m, ddg_m_sd = _apply_ci("monomer_folding", fx.get("monomer_ddg"), fx.get("monomer_sd"))
                ddg_c, ddg_c_sd = _apply_ci("complex_folding", fx.get("complex_fold_ddg"), fx.get("complex_fold_sd"))
                if not binding_excluded:
                    ddg_b, ddg_b_sd = _apply_ci("protein_protein_binding", raw_bind_fx, fx.get("binding_sd"))

        mech_call, scope_interp = _classify_multimer_mechanism(
            backend_name=bname,
            evaluable=evaluable and row_status == "ok",
            is_interface=bool(iface_info["is_interface"]),
            ddg_monomer=ddg_m,
            ddg_complex_folding=ddg_c,
            ddg_binding=ddg_b,
            metal_coordinating=feat.metal_coordinating,
            energy_cutoff_kcal=energy_cutoff,
        )

        isds_v2_res = compute_isds_v2(
            tier,
            [
                ("monomer", "", ddg_m),
                ("complex_context", partner_str, ddg_c),
                ("binding", partner_str, ddg_b),
            ],
            energy_backend=bname,
            calibration_mode=calibration_mode,
            evaluation_scope="multimer_complex",
            metal_coordinating=feat.metal_coordinating,
            evaluable=evaluable,
            qc_pass=(row_status == "ok"),
        )

        # Deduplicate flags & advisories
        uniq_flags = list(dict.fromkeys(row_flags))
        uniq_adv = tuple(dict.fromkeys(a for a in row_advisories if a))
        for adv in uniq_adv:
            if adv not in run_advisories:
                run_advisories.append(adv)

        records.append(
            MultimerVariantRecord(
                gene=v["gene"],
                variant=v["variant"],
                variant_id=vid,
                ref_aa=v["ref_aa"],
                position=pos,
                alt_aa=v["alt_aa"],
                system=system_name,
                evaluation_scope="multimer_complex",
                ppi_interfaces_evaluated=True,
                target_chain=target_chain,
                partner_chains=partner_str,
                energy_backend=bname,
                calibration_mode=calibration_mode,
                cofactor_mode=cofactor_mode,
                isds_v1_eligible=isds_v1_eligible,
                status=row_status,
                qc_construct_status=ck.status,
                qc_bfactor_status=plddt_qc.status,
                qc_wt_clash_pass=qc_wt_clash_pass,
                wt_clash_status=wt_clash_status,
                wt_interaction_energy=round(float(wt_ie), 3) if wt_ie is not None else None,
                wt_vdw_clash=round(float(wt_vdw), 3) if wt_vdw is not None else None,
                qc_flags=";".join(uniq_flags),
                plddt=plddt_val,
                best_plddt=plddt_val,
                evaluable=evaluable,
                intra_contacts=intra_c,
                is_interface=bool(iface_info["is_interface"]),
                inter_contacts=inter_c,
                min_partner_dist_A=iface_info["min_partner_dist_A"],
                interface_partner_chains=",".join(iface_partners),
                sasa_A2=sasa_map.get(pos),
                rsasa=rsasa_map.get(pos),
                burial=burial,
                grantham_distance=gd,
                contact_disruption=disruption,
                comavi_score=score,
                comavi_tier=tier,
                ddg_monomer=ddg_m,
                ddg_monomer_sd=ddg_m_sd,
                ddg_complex_folding=ddg_c,
                ddg_complex_folding_sd=ddg_c_sd,
                ddg_binding=ddg_b,
                ddg_binding_sd=ddg_b_sd,
                raw_ddg_monomer=raw_m,
                raw_ddg_complex_folding=raw_c,
                raw_ddg_binding=raw_b,
                calibrated_ddg_monomer=cal_m,
                calibrated_ddg_complex_folding=cal_c,
                calibrated_ddg_binding=cal_b,
                metal_coordinating=feat.metal_coordinating,
                metal_flag_source=feat.metal_flag_source,
                metal_advisory=feat.metal_advisory,
                idr_functional_motifs=motifs_str,
                idr_advisory=feat.idr_advisory,
                mechanism_call=mech_call,
                scope_interpretation=scope_interp,
                advisories=uniq_adv,
                **isds_v2_res.to_dict(),
            )
        )

    return MultimerRunResult(
        evaluation_scope="multimer_complex",
        ppi_interfaces_evaluated=True,
        structure_path=str(struct_path),
        structure_format=fmt,
        system=system_name,
        target_chain=target_chain,
        partner_chains=partner_chains,
        energy_backend=bname,
        calibration_mode=calibration_mode,
        cofactor_mode=cofactor_mode,
        isds_v1_eligible=isds_v1_eligible,
        inspection=inspection,
        interface_residues_by_chain=interface_by_chain,
        records=tuple(records),
        advisories=tuple(dict.fromkeys(a for a in run_advisories if a)),
        isds_v2_eligible=is_isds_v2_eligible(bname, calibration_mode),
        energy_cutoff_kcal=energy_cutoff,
    )
