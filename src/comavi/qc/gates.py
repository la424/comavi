"""Automated biophysical quality-control gates (COMAVI v9 PR-1).

Provides composable, explicit QC gates that prevent unphysical FoldX artefacts,
noisy replicate intervals, out-of-construct/WT-mismatch mappings, and zeroed
PDB B-factor fields from silently corrupting structural prioritization.
"""

from __future__ import annotations

import math
import statistics
from collections.abc import Iterable, Mapping
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from Bio.Data.IUPACData import protein_letters_3to1
from Bio.PDB import MMCIFParser, PDBParser

_THREE_TO_ONE: dict[str, str] = {
    k.upper(): v.upper() for k, v in protein_letters_3to1.items()
}
_THREE_TO_ONE.update({"MSE": "M", "HID": "H", "HIE": "H", "HIP": "H", "CYX": "C"})


@dataclass(frozen=True)
class QCThresholds:
    """Locked default biophysical QC thresholds."""

    wt_clash_fail_ie: float = 100.0
    wt_clash_warn_ie: float = 20.0
    wt_clash_fail_vdw: float = 50.0
    wt_clash_warn_vdw: float = 25.0
    replicate_ci_z: float = 1.96
    plddt_gate: float = 50.0
    bfactor_constant_eps: float = 1e-6


@dataclass(frozen=True)
class QCResult:
    """Structured outcome emitted by every COMAVI v9 QC gate."""

    gate: str
    status: str
    passed: bool
    message: str
    excluded_axes: tuple[str, ...] = ()
    retained_axes: tuple[str, ...] = ()
    advisory: str | None = None
    details: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "gate": self.gate,
            "status": self.status,
            "passed": self.passed,
            "message": self.message,
            "excluded_axes": list(self.excluded_axes),
            "retained_axes": list(self.retained_axes),
            "advisory": self.advisory,
            "details": dict(self.details),
        }


def normalize_gene_key(gene: str) -> str:
    """Normalize gene keys to lowercase for case-insensitive v9 config/input lookup."""

    return str(gene).strip().lower()


def normalize_gene_mapping(mapping: Mapping[str, Any]) -> dict[str, Any]:
    """Return a copy of a gene-keyed mapping with lowercase stripped keys."""

    normalized: dict[str, Any] = {}
    for key, value in mapping.items():
        norm_key = normalize_gene_key(key)
        normalized[norm_key] = value
    return normalized


def _is_finite(value: float | None) -> bool:
    return value is not None and not (math.isnan(value) or math.isinf(value))


def check_wt_clash(
    wt_interaction_energy: float | None,
    wt_vdw_clash: float | None = None,
    *,
    fail_ie: float = 100.0,
    warn_ie: float = 20.0,
    fail_clash: float = 50.0,
    warn_clash: float = 25.0,
) -> QCResult:
    """Gate inter-chain binding on unphysical wild-type interface steric clashes.

    On ``"fail"``, ONLY inter-chain ``protein_protein_binding`` is gated out while
    ``monomer_folding`` and ``complex_folding`` axes are retained.
    On ``"warn"``, all axes are retained with a clash-relief advisory attached.
    """

    ie_val = float(wt_interaction_energy) if _is_finite(wt_interaction_energy) else None
    vdw_val = float(wt_vdw_clash) if _is_finite(wt_vdw_clash) else None

    if ie_val is None and vdw_val is None:
        return QCResult(
            gate="wt_clash",
            status="pass",
            passed=True,
            message="No wild-type interaction or clash energy supplied; gate skipped.",
            retained_axes=("monomer_folding", "complex_folding", "protein_protein_binding"),
            details={"wt_interaction_energy": None, "wt_vdw_clash": None},
        )

    fail_ie_hit = ie_val is not None and ie_val >= fail_ie
    fail_vdw_hit = vdw_val is not None and vdw_val >= fail_clash
    if fail_ie_hit or fail_vdw_hit:
        reasons = []
        if fail_ie_hit:
            reasons.append(f"WT interaction energy {ie_val:+.2f} >= {fail_ie:.1f} kcal/mol")
        if fail_vdw_hit:
            reasons.append(f"WT van der Waals clash {vdw_val:+.2f} >= {fail_clash:.1f} kcal/mol")
        return QCResult(
            gate="wt_clash",
            status="fail",
            passed=False,
            message=(
                "Severe wild-type interface steric clash detected ("
                + "; ".join(reasons)
                + "); inter-chain binding axis excluded while folding axes are retained."
            ),
            excluded_axes=("protein_protein_binding",),
            retained_axes=("monomer_folding", "complex_folding"),
            advisory=(
                "Inter-chain binding ΔΔG is excluded due to wild-type interface clash; "
                "interpret monomer and complex folding axes only."
            ),
            details={
                "wt_interaction_energy": ie_val,
                "wt_vdw_clash": vdw_val,
                "fail_ie": fail_ie,
                "fail_clash": fail_clash,
            },
        )

    warn_ie_hit = ie_val is not None and ie_val >= warn_ie
    warn_vdw_hit = vdw_val is not None and vdw_val >= warn_clash
    if warn_ie_hit or warn_vdw_hit:
        reasons = []
        if warn_ie_hit:
            reasons.append(f"WT interaction energy {ie_val:+.2f} >= {warn_ie:.1f} kcal/mol")
        if warn_vdw_hit:
            reasons.append(f"WT van der Waals clash {vdw_val:+.2f} >= {warn_clash:.1f} kcal/mol")
        return QCResult(
            gate="wt_clash",
            status="warn",
            passed=True,
            message=(
                "Moderate wild-type interface strain detected ("
                + "; ".join(reasons)
                + "); binding retained with clash-relief advisory."
            ),
            retained_axes=("monomer_folding", "complex_folding", "protein_protein_binding"),
            advisory=(
                "Moderate WT interface clash/strain present; inspect negative binding ΔΔG "
                "for possible clash-relief artefacts."
            ),
            details={
                "wt_interaction_energy": ie_val,
                "wt_vdw_clash": vdw_val,
                "warn_ie": warn_ie,
                "warn_clash": warn_clash,
            },
        )

    return QCResult(
        gate="wt_clash",
        status="pass",
        passed=True,
        message="Wild-type interface interaction and clash energies are within clean bounds.",
        retained_axes=("monomer_folding", "complex_folding", "protein_protein_binding"),
        details={"wt_interaction_energy": ie_val, "wt_vdw_clash": vdw_val},
    )


def check_replicate_ci(
    values_or_mean: float | Iterable[float] | None,
    sd: float | None = None,
    *,
    z: float = 1.96,
) -> QCResult:
    """Enforce replicate precision: ``abs(mean) >= z * sd`` (NaN-safe).

    Accepts either an iterable of replicate floats or ``(mean, sd)``.
    """

    mean_val: float | None = None
    sd_val: float | None = None
    n_reps: int | None = None

    if values_or_mean is None:
        return QCResult(
            gate="replicate_ci",
            status="fail",
            passed=False,
            message="Missing replicate values or mean energy (None).",
            details={"mean": None, "sd": None, "z": z},
        )

    if isinstance(values_or_mean, (int, float)):
        mean_val = float(values_or_mean)
        sd_val = float(sd) if sd is not None else 0.0
    else:
        raw = [float(v) for v in values_or_mean]
        finite = [v for v in raw if _is_finite(v)]
        if not finite or len(finite) != len(raw):
            return QCResult(
                gate="replicate_ci",
                status="fail",
                passed=False,
                message="Replicate list is empty or contains non-finite (NaN/Inf) values.",
                details={"n_raw": len(raw), "n_finite": len(finite), "z": z},
            )
        n_reps = len(finite)
        mean_val = statistics.fmean(finite)
        sd_val = statistics.stdev(finite) if n_reps >= 2 else 0.0

    if not _is_finite(mean_val) or not _is_finite(sd_val) or sd_val < 0.0:
        return QCResult(
            gate="replicate_ci",
            status="fail",
            passed=False,
            message="Non-finite mean/SD or negative SD cannot pass replicate CI gate.",
            details={"mean": mean_val, "sd": sd_val, "z": z},
        )

    ci_half = z * sd_val
    passed = abs(mean_val) >= ci_half
    status = "pass" if passed else "fail"
    msg = (
        f"Replicate CI passed: |{mean_val:+.2f}| >= {z:.2f} * {sd_val:.2f} ({ci_half:.2f})."
        if passed
        else (
            f"Replicate CI spans zero: |{mean_val:+.2f}| < {z:.2f} * {sd_val:.2f} "
            f"({ci_half:.2f}); energetic call excluded."
        )
    )
    return QCResult(
        gate="replicate_ci",
        status=status,
        passed=passed,
        message=msg,
        advisory=None if passed else "95% replicate CI spans zero; do not count as energetic hit.",
        details={
            "mean": mean_val,
            "sd": sd_val,
            "z": z,
            "ci_half_width": ci_half,
            "n_replicates": n_reps,
        },
    )


def _load_structure_object(structure_or_path: Any) -> Any:
    if isinstance(structure_or_path, (str, Path)):
        path = Path(structure_or_path)
        suffix = path.suffix.lower()
        parser = MMCIFParser(QUIET=True) if suffix in (".cif", ".mmcif") else PDBParser(QUIET=True)
        return parser.get_structure(path.stem, str(path))
    return structure_or_path


def check_construct_and_wt(
    structure: Any,
    chain_id: str,
    mapped_position: int,
    expected_wt_aa: str,
) -> QCResult:
    """Verify construct bounds and WT amino-acid identity before FoldX execution.

    Returns status in ``{"ok", "out_of_construct", "missing_residue", "wt_residue_mismatch"}``.
    """

    expected = str(expected_wt_aa).strip().upper()
    if mapped_position <= 0:
        return QCResult(
            gate="construct_and_wt",
            status="out_of_construct",
            passed=False,
            message=f"Mapped position {mapped_position} <= 0 lies outside construct boundaries.",
            details={
                "chain_id": chain_id,
                "mapped_position": mapped_position,
                "expected_wt_aa": expected,
            },
        )

    struct = _load_structure_object(structure)
    model = next(struct.get_models())
    if chain_id not in model:
        return QCResult(
            gate="construct_and_wt",
            status="out_of_construct",
            passed=False,
            message=f"Chain '{chain_id}' not present in structure.",
            details={
                "chain_id": chain_id,
                "mapped_position": mapped_position,
                "expected_wt_aa": expected,
            },
        )

    chain = model[chain_id]
    polymer_resnums = sorted(int(r.id[1]) for r in chain if r.id[0] == " ")
    if not polymer_resnums:
        return QCResult(
            gate="construct_and_wt",
            status="out_of_construct",
            passed=False,
            message=f"Chain '{chain_id}' contains no standard polymer residues.",
            details={"chain_id": chain_id, "mapped_position": mapped_position},
        )

    min_pos, max_pos = polymer_resnums[0], polymer_resnums[-1]
    if mapped_position < min_pos or mapped_position > max_pos:
        return QCResult(
            gate="construct_and_wt",
            status="out_of_construct",
            passed=False,
            message=(
                f"Mapped position {mapped_position} lies outside chain {chain_id} "
                f"construct range [{min_pos}, {max_pos}]."
            ),
            details={
                "chain_id": chain_id,
                "mapped_position": mapped_position,
                "construct_min": min_pos,
                "construct_max": max_pos,
                "expected_wt_aa": expected,
            },
        )

    res_key = (" ", int(mapped_position), " ")
    if res_key not in chain:
        return QCResult(
            gate="construct_and_wt",
            status="missing_residue",
            passed=False,
            message=(
                f"Residue {mapped_position} is missing (unresolved gap) within chain "
                f"{chain_id} range [{min_pos}, {max_pos}]."
            ),
            details={
                "chain_id": chain_id,
                "mapped_position": mapped_position,
                "construct_min": min_pos,
                "construct_max": max_pos,
                "expected_wt_aa": expected,
            },
        )

    res = chain[res_key]
    resname = res.get_resname().strip().upper()
    observed = _THREE_TO_ONE.get(resname, "X")
    if observed != expected:
        return QCResult(
            gate="construct_and_wt",
            status="wt_residue_mismatch",
            passed=False,
            message=(
                f"WT residue mismatch on chain {chain_id} pos {mapped_position}: "
                f"expected '{expected}', observed '{observed}' ({resname})."
            ),
            details={
                "chain_id": chain_id,
                "mapped_position": mapped_position,
                "expected_wt_aa": expected,
                "observed_wt_aa": observed,
                "observed_resname": resname,
            },
        )

    return QCResult(
        gate="construct_and_wt",
        status="ok",
        passed=True,
        message=f"Chain {chain_id} pos {mapped_position} matches expected WT '{expected}'.",
        details={
            "chain_id": chain_id,
            "mapped_position": mapped_position,
            "expected_wt_aa": expected,
            "observed_wt_aa": observed,
            "construct_min": min_pos,
            "construct_max": max_pos,
        },
    )


def _extract_ca_bfactors(path: Path, chain_id: str) -> dict[int, float]:
    struct = _load_structure_object(path)
    model = next(struct.get_models())
    if chain_id not in model:
        return {}
    out: dict[int, float] = {}
    for res in model[chain_id]:
        if res.id[0] != " ":
            continue
        if "CA" in res:
            out[int(res.id[1])] = float(res["CA"].get_bfactor())
    return out


def _is_zero_or_constant(values: list[float], eps: float = 1e-6) -> tuple[bool, str]:
    if not values:
        return True, "empty"
    vmin, vmax = min(values), max(values)
    if abs(vmax) <= eps and abs(vmin) <= eps:
        return True, "zeroed"
    if (vmax - vmin) <= eps:
        return True, "constant"
    return False, "varying"


def check_bfactor_plddt(
    structure_path: str | Path,
    chain_id: str,
    *,
    is_alphafold: bool = True,
) -> QCResult:
    """Guard against zeroed/constant CA B-factors on PDBs and locate sibling .cif fallbacks."""

    path = Path(structure_path)
    suffix = path.suffix.lower()
    bfactors = _extract_ca_bfactors(path, chain_id)
    vals = list(bfactors.values())

    if not is_alphafold:
        return QCResult(
            gate="bfactor_plddt",
            status="pass",
            passed=True,
            message="Experimental structure (is_alphafold=False); B-factor pLDDT guard not applicable.",
            details={
                "structure_path": str(path),
                "chain_id": chain_id,
                "plddt_source": "not_applicable_experimental",
                "n_ca": len(vals),
            },
        )

    degenerate, kind = _is_zero_or_constant(vals)
    if not degenerate:
        src = "cif_bfactor" if suffix in (".cif", ".mmcif") else "pdb_bfactor"
        return QCResult(
            gate="bfactor_plddt",
            status="pass",
            passed=True,
            message=f"Valid varying CA pLDDT values extracted from {src} (n={len(vals)}).",
            details={
                "structure_path": str(path),
                "chain_id": chain_id,
                "plddt_source": src,
                "n_ca": len(vals),
                "min_plddt": round(min(vals), 2),
                "max_plddt": round(max(vals), 2),
                "plddt_by_position": bfactors,
            },
        )

    # Check sibling .cif fallback when PDB B-factors are zeroed/constant
    sibling_candidates = [
        path.with_suffix(".cif"),
        path.with_suffix(".mmcif"),
    ]
    if path.stem.endswith("_Repair"):
        base_stem = path.stem[: -len("_Repair")]
        sibling_candidates.append(path.with_name(base_stem + ".cif"))

    for sib in sibling_candidates:
        if sib.is_file() and sib != path:
            sib_bf = _extract_ca_bfactors(sib, chain_id)
            sib_vals = list(sib_bf.values())
            sib_deg, _ = _is_zero_or_constant(sib_vals)
            if not sib_deg:
                return QCResult(
                    gate="bfactor_plddt",
                    status="warn",
                    passed=True,
                    message=(
                        f"PDB CA B-factors are {kind} on {path.name}; recovered valid pLDDT "
                        f"values from sibling mmCIF {sib.name}."
                    ),
                    advisory=(
                        f"B-factor pLDDT column was {kind} in {path.name}; using sibling "
                        f"mmCIF {sib.name} as pLDDT source."
                    ),
                    details={
                        "structure_path": str(path),
                        "fallback_cif_path": str(sib),
                        "chain_id": chain_id,
                        "plddt_source": "sibling_cif_fallback",
                        "pdb_bfactor_state": kind,
                        "n_ca": len(sib_vals),
                        "min_plddt": round(min(sib_vals), 2),
                        "max_plddt": round(max(sib_vals), 2),
                        "plddt_by_position": sib_bf,
                    },
                )

    return QCResult(
        gate="bfactor_plddt",
        status="fail",
        passed=False,
        message=(
            f"AlphaFold CA B-factors are {kind} in {path.name} and no valid sibling .cif "
            "fallback was found."
        ),
        advisory=(
            "Supply the original AlphaFold .cif alongside the PDB (or convert preserving "
            "B-factors) before applying the pLDDT >= 50 confidence gate."
        ),
        details={
            "structure_path": str(path),
            "chain_id": chain_id,
            "plddt_source": "unavailable_zeroed_or_constant",
            "pdb_bfactor_state": kind,
            "n_ca": len(vals),
        },
    )
