"""Metal and cofactor coordination detection for holo and apo structures (COMAVI v9)."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from Bio.PDB import MMCIFParser, PDBParser

METAL_IONS: frozenset[str] = frozenset({"ZN", "MG", "CA", "FE", "CU", "MN", "CO", "NI"})
_CYS_HIS_ATOMS: dict[str, tuple[str, ...]] = {
    "CYS": ("SG",),
    "HIS": ("ND1", "NE2"),
}


@dataclass(frozen=True)
class MetalCoordinationResult:
    """Result of structural holo-metal or apo Cys/His cluster detection."""

    chain_id: str
    resseq: int
    resname: str
    metal_coordinating: bool
    flag_source: str
    nearest_metal: str | None = None
    nearest_metal_distance: float | None = None
    coordination_shell: str = "none"
    apo_cluster_partners: tuple[dict[str, Any], ...] = ()
    advisory: str | None = None
    details: dict[str, Any] = field(default_factory=dict)

    def to_dict(self) -> dict[str, Any]:
        return {
            "chain_id": self.chain_id,
            "resseq": self.resseq,
            "resname": self.resname,
            "metal_coordinating": self.metal_coordinating,
            "flag_source": self.flag_source,
            "nearest_metal": self.nearest_metal,
            "nearest_metal_distance": self.nearest_metal_distance,
            "coordination_shell": self.coordination_shell,
            "apo_cluster_partners": list(self.apo_cluster_partners),
            "advisory": self.advisory,
            "details": dict(self.details),
        }


def _load_structure(structure_or_path: Any) -> Any:
    if isinstance(structure_or_path, (str, Path)):
        path = Path(structure_or_path)
        parser = MMCIFParser(QUIET=True) if path.suffix.lower() in (".cif", ".mmcif") else PDBParser(QUIET=True)
        return parser.get_structure(path.stem, str(path))
    return structure_or_path


def _dist(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def detect_metal_coordination(
    structure: Any,
    chain_id: str,
    resseq: int,
    *,
    direct_cutoff: float = 3.0,
    shell_cutoff: float = 5.0,
    apo_cluster_cutoff: float = 6.0,
    apo_min_partners: int = 2,
) -> MetalCoordinationResult:
    """Detect direct/second-shell HETATM metal coordination or apo tetrahedral Cys/His pockets."""

    struct = _load_structure(structure)
    model = next(struct.get_models())
    if chain_id not in model or (" ", int(resseq), " ") not in model[chain_id]:
        return MetalCoordinationResult(
            chain_id=chain_id,
            resseq=int(resseq),
            resname="UNK",
            metal_coordinating=False,
            flag_source="residue_not_found",
            advisory=None,
        )

    chain = model[chain_id]
    target_res = chain[(" ", int(resseq), " ")]
    resname = target_res.get_resname().strip().upper()
    target_heavy = [
        (atom.get_name().strip().upper(), tuple(float(v) for v in atom.get_coord()))
        for atom in target_res
        if (atom.element or atom.get_name()[0]).strip().upper() not in ("H", "D")
    ]

    # 1. Scan all chains for HETATM metal ions
    hetatm_metals: list[tuple[str, str, int, tuple[float, float, float]]] = []
    for ch in model:
        for res in ch:
            if res.id[0] == " ":
                continue
            rname = res.get_resname().strip().upper()
            for atom in res:
                elem = (atom.element or "").strip().upper()
                aname = atom.get_name().strip().upper()
                ion_id = rname if rname in METAL_IONS else (elem if elem in METAL_IONS else (aname if aname in METAL_IONS else None))
                if ion_id is not None:
                    hetatm_metals.append(
                        (ion_id, ch.id, int(res.id[1]), tuple(float(v) for v in atom.get_coord()))
                    )

    if hetatm_metals and target_heavy:
        best_dist = float("inf")
        best_ion: tuple[str, str, int, str] | None = None
        for ion_id, mchain, mresseq, mcoord in hetatm_metals:
            for aname, acoord in target_heavy:
                d = _dist(acoord, mcoord)
                if d < best_dist:
                    best_dist = d
                    best_ion = (ion_id, mchain, mresseq, aname)

        if best_ion is not None and best_dist <= direct_cutoff:
            ion_id, mchain, mresseq, aname = best_ion
            return MetalCoordinationResult(
                chain_id=chain_id,
                resseq=int(resseq),
                resname=resname,
                metal_coordinating=True,
                flag_source="hetatm_direct",
                nearest_metal=ion_id,
                nearest_metal_distance=round(best_dist, 3),
                coordination_shell="direct",
                advisory=(
                    f"Direct {ion_id} coordination detected ({resname}{resseq}.{aname} "
                    f"is {best_dist:.2f} Å from {ion_id} chain {mchain}:{mresseq}); "
                    "verify metal retention in FoldX (holo_zn); note neural backends strip HETATM ions."
                ),
                details={
                    "metal_chain": mchain,
                    "metal_resseq": mresseq,
                    "target_atom": aname,
                    "hetatm_metal_count": len(hetatm_metals),
                },
            )

        if best_ion is not None and best_dist <= shell_cutoff:
            ion_id, mchain, mresseq, aname = best_ion
            return MetalCoordinationResult(
                chain_id=chain_id,
                resseq=int(resseq),
                resname=resname,
                metal_coordinating=False,
                flag_source="hetatm_second_shell",
                nearest_metal=ion_id,
                nearest_metal_distance=round(best_dist, 3),
                coordination_shell="second_shell",
                advisory=(
                    f"Second-shell proximity to {ion_id} ({best_dist:.2f} Å from "
                    f"{ion_id} chain {mchain}:{mresseq}); substitutions may perturb "
                    "metal-binding geometry."
                ),
                details={
                    "metal_chain": mchain,
                    "metal_resseq": mresseq,
                    "target_atom": aname,
                    "hetatm_metal_count": len(hetatm_metals),
                },
            )

        return MetalCoordinationResult(
            chain_id=chain_id,
            resseq=int(resseq),
            resname=resname,
            metal_coordinating=False,
            flag_source="none",
            nearest_metal=best_ion[0] if best_ion else None,
            nearest_metal_distance=round(best_dist, 3) if math.isfinite(best_dist) else None,
            coordination_shell="distal",
            details={"hetatm_metal_count": len(hetatm_metals)},
        )

    # 2. Apo fallback: no HETATM metals present -> check tetrahedral CYS/HIS cluster
    if resname in _CYS_HIS_ATOMS:
        target_lig_atoms = [
            (aname, tuple(float(v) for v in target_res[aname].get_coord()))
            for aname in _CYS_HIS_ATOMS[resname]
            if aname in target_res
        ]
        partners: list[dict[str, Any]] = []
        for other in chain:
            if other.id[0] != " " or int(other.id[1]) == int(resseq):
                continue
            oname = other.get_resname().strip().upper()
            if oname not in _CYS_HIS_ATOMS:
                continue
            best_pair_d = float("inf")
            best_atoms = ("", "")
            for tan, tcoord in target_lig_atoms:
                for oan in _CYS_HIS_ATOMS[oname]:
                    if oan not in other:
                        continue
                    ocoord = tuple(float(v) for v in other[oan].get_coord())
                    d = _dist(tcoord, ocoord)
                    if d < best_pair_d:
                        best_pair_d = d
                        best_atoms = (tan, oan)
            if best_pair_d <= apo_cluster_cutoff:
                partners.append(
                    {
                        "resseq": int(other.id[1]),
                        "resname": oname,
                        "target_atom": best_atoms[0],
                        "partner_atom": best_atoms[1],
                        "distance_angstrom": round(best_pair_d, 3),
                    }
                )
        partners.sort(key=lambda item: item["distance_angstrom"])
        if len(partners) >= apo_min_partners:
            partner_list = ", ".join(f"{p['resname']}{p['resseq']} ({p['distance_angstrom']:.2f}Å)" for p in partners[:4])
            return MetalCoordinationResult(
                chain_id=chain_id,
                resseq=int(resseq),
                resname=resname,
                metal_coordinating=True,
                flag_source="apo_cys_his_cluster",
                nearest_metal="ZN_inferred_apo",
                coordination_shell="apo_cluster",
                apo_cluster_partners=tuple(partners),
                advisory=(
                    f"Unmodeled Zn²⁺/metal pocket suspected in apo structure: {resname}{resseq} "
                    f"clusters within {apo_cluster_cutoff:.1f} Å of {len(partners)} CYS/HIS "
                    f"ligands ({partner_list}); apo FoldX and neural ΔΔG models may underestimate destabilization."
                ),
                details={"hetatm_metal_count": 0, "apo_partner_count": len(partners)},
            )

    return MetalCoordinationResult(
        chain_id=chain_id,
        resseq=int(resseq),
        resname=resname,
        metal_coordinating=False,
        flag_source="none",
        details={"hetatm_metal_count": 0},
    )
