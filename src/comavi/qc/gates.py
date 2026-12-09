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

    ``wt_vdw_clash`` MUST be the inter-chain ``Van der Waals clashes`` column from
    FoldX ``Interaction_*_AC.fxout`` — NEVER ``IntraclashesGroup1`` from
    ``Summary_*_AC.fxout`` (which sums intra-chain clashes across an entire monomer).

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


_ZN_COORD_ATOMS: dict[str, tuple[str, ...]] = {
    "CYS": ("SG",),
    "HIS": ("NE2", "ND1"),
    "ASP": ("OD1", "OD2"),
    "GLU": ("OE1", "OE2"),
}


def parse_analyse_complex_interaction(interaction_path: str | Path) -> dict[str, Any]:
    """Parse inter-chain interaction and clash metrics strictly from ``Interaction_*_AC.fxout``.

    Refuses ``Summary_*_AC.fxout`` files (or any table missing the inter-chain
    ``Van der Waals clashes`` column) so ``IntraclashesGroup1`` can never be mistaken
    for an inter-chain steric clash.
    """

    path = Path(interaction_path)
    lines = path.read_text(encoding="utf-8", errors="replace").splitlines()
    header: list[str] | None = None
    for line in lines:
        if not line.strip():
            continue
        if "Interaction Energy" in line and "\t" in line:
            header = [h.strip() for h in line.split("\t")]
            continue
        if header is not None:
            parts = line.split("\t")
            if len(parts) < len(header):
                continue
            row = {h.lower(): p.strip() for h, p in zip(header, parts)}
            if "interaction energy" not in row:
                raise ValueError(f"Missing 'Interaction Energy' column in {path}")
            if "van der waals clashes" not in row:
                raise ValueError(
                    f"Missing inter-chain 'Van der Waals clashes' column in {path}. "
                    "Parse Interaction_*_AC.fxout strictly; never fall back to "
                    "IntraclashesGroup1 from Summary_*_AC.fxout."
                )
            clash_res: int | None = None
            if "interface residues clashing" in row:
                try:
                    clash_res = int(float(row["interface residues clashing"]))
                except ValueError:
                    clash_res = None
            return {
                "interaction_energy": float(row["interaction energy"]),
                "vdw_clash": float(row["van der waals clashes"]),
                "interface_residues_clashing": clash_res,
                "source_file": path.name,
            }
    raise ValueError(f"Could not parse AnalyseComplex interaction row from {path}")


def _extract_zn_and_ligands(
    structure_path: Path,
    *,
    min_dist: float = 1.9,
    max_dist: float = 2.7,
    search_cutoff: float = 3.2,
) -> tuple[int, list[dict[str, Any]]]:
    """Count ZN HETATM ions and audit nearest coordinating protein donor distances (Å)."""

    suffix = structure_path.suffix.lower()
    parser = MMCIFParser(QUIET=True) if suffix in (".cif", ".mmcif") else PDBParser(QUIET=True)
    structure = parser.get_structure("zn_audit", str(structure_path))
    model = next(structure.get_models())

    zn_coords: list[tuple[str, int, tuple[float, float, float]]] = []
    donor_atoms: list[tuple[str, int, str, str, tuple[float, float, float]]] = []

    for chain in model:
        for res in chain:
            hetflag, resseq, _ = res.id
            rname = res.get_resname().strip().upper()
            if hetflag != " " and rname == "ZN":
                for atom in res:
                    elem = (atom.element or "ZN").strip().upper()
                    if elem == "ZN" or atom.get_name().strip().upper() == "ZN":
                        c = atom.get_coord()
                        zn_coords.append((chain.id, int(resseq), (float(c[0]), float(c[1]), float(c[2]))))
            elif hetflag == " " and rname in _ZN_COORD_ATOMS:
                for aname in _ZN_COORD_ATOMS[rname]:
                    if aname in res:
                        c = res[aname].get_coord()
                        donor_atoms.append(
                            (chain.id, int(resseq), rname, aname, (float(c[0]), float(c[1]), float(c[2])))
                        )

    pockets: list[dict[str, Any]] = []
    for z_chain, z_resseq, zc in zn_coords:
        # Keep closest donor atom per residue within search_cutoff
        per_res: dict[tuple[str, int, str], tuple[str, float]] = {}
        for d_ch, d_pos, d_res, d_an, dc in donor_atoms:
            dist = math.sqrt((zc[0] - dc[0]) ** 2 + (zc[1] - dc[1]) ** 2 + (zc[2] - dc[2]) ** 2)
            if dist <= search_cutoff:
                rkey = (d_ch, d_pos, d_res)
                if rkey not in per_res or dist < per_res[rkey][1]:
                    per_res[rkey] = (d_an, dist)
        ligs = [
            {
                "chain": k[0],
                "position": k[1],
                "residue": k[2],
                "atom": v[0],
                "distance_angstrom": round(v[1], 3),
                "within_bounds": bool(min_dist <= v[1] <= max_dist),
            }
            for k, v in sorted(per_res.items(), key=lambda kv: kv[1][1])
        ]
        pockets.append(
            {
                "zn_chain": z_chain,
                "zn_resseq": z_resseq,
                "n_coordinating_ligands": len(ligs),
                "all_within_bounds": bool(ligs) and all(item["within_bounds"] for item in ligs),
                "ligands": ligs,
            }
        )
    return len(zn_coords), pockets


def audit_holo_zn_pdb(
    structure_path: str | Path,
    *,
    repaired_path: str | Path | None = None,
    min_dist: float = 1.9,
    max_dist: float = 2.7,
) -> QCResult:
    """Audit ZN HETATM retention and post-RepairPDB coordination geometry (ADR 0022 Z2-Scoped)."""

    in_path = Path(structure_path)
    n_in, in_pockets = _extract_zn_and_ligands(in_path, min_dist=min_dist, max_dist=max_dist)

    if n_in == 0:
        return QCResult(
            gate="holo_zn_audit",
            status="fail",
            passed=False,
            message=f"cofactor_mode='holo_zn' requested, but {in_path.name} contains 0 ZN HETATM records.",
            advisory="Supply a holo-Zn structure containing explicit ZN HETATM records or use cofactor_mode='apo'.",
            details={
                "n_zn_input": 0,
                "n_zn_repaired": 0,
                "zn_retained": False,
                "coordination_within_1p9_2p7A": False,
                "pockets": [],
            },
        )

    rep_path = Path(repaired_path) if repaired_path is not None else None
    if rep_path is not None:
        n_rep, audited_pockets = _extract_zn_and_ligands(rep_path, min_dist=min_dist, max_dist=max_dist)
    else:
        n_rep, audited_pockets = n_in, in_pockets

    zn_retained = n_rep >= n_in
    all_geom_ok = bool(audited_pockets) and all(p["all_within_bounds"] for p in audited_pockets)
    details = {
        "n_zn_input": n_in,
        "n_zn_repaired": n_rep,
        "zn_retained": zn_retained,
        "coordination_within_1p9_2p7A": all_geom_ok,
        "bounds_angstrom": [min_dist, max_dist],
        "pockets": audited_pockets,
    }

    if not zn_retained:
        return QCResult(
            gate="holo_zn_audit",
            status="fail",
            passed=False,
            message=(
                f"ZN ions were dropped during RepairPDB ({n_rep}/{n_in} retained); "
                "blocking holo_zn energetic interpretation."
            ),
            advisory="Check ZN HETATM formatting (element='ZN', disjoint ion chain) before re-running RepairPDB.",
            details=details,
        )

    if not all_geom_ok:
        return QCResult(
            gate="holo_zn_audit",
            status="warn",
            passed=True,
            message=(
                f"All {n_rep}/{n_in} ZN ions retained, but one or more coordinating ligands "
                f"sit outside {min_dist:.1f}-{max_dist:.1f} Å."
            ),
            advisory=(
                f"Inspect post-RepairPDB Zn coordination distances outside {min_dist:.1f}-{max_dist:.1f} Å; "
                "interpret holo_zn energies directionally only (ADR 0022 Z2-Scoped)."
            ),
            details=details,
        )

    return QCResult(
        gate="holo_zn_audit",
        status="pass",
        passed=True,
        message=(
            f"All {n_rep}/{n_in} ZN ions retained with canonical coordination geometry "
            f"within {min_dist:.1f}-{max_dist:.1f} Å."
        ),
        details=details,
    )
