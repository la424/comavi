"""First-class monomer-only structural evaluation pipeline (COMAVI v9 PR-1)."""

from __future__ import annotations

import csv
import json
import math
import os
import shutil
import subprocess
import tempfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from Bio.PDB import MMCIFParser, PDBParser

from ..features import annotate_variant_features
from ..qc import (
    QCThresholds,
    check_bfactor_plddt,
    check_construct_and_wt,
    check_replicate_ci,
    normalize_gene_key,
)
from ..scoring import ISDS_V2_VERSION, compute_isds_v2
from .afdb_fetch import fetch_alphafold_monomer

MONOMER_SCOPE_INTERPRETATION = (
    "Monomer-only evaluation: scores monomer folding geometry and "
    "(when FoldX 5.1 or MIT ThermoMPNN/StaB-ddG is enabled) "
    "monomer folding ΔΔG only. Protein-protein interaction (PPI) interfaces were NOT "
    "evaluated; a neutral or Tier 3-4 monomer call does not exclude monomer-silent PPI "
    "disruption (e.g., DVL2 D441Y, ZIC3 K405E/S402P)."
)

# Canonical Grantham (1974) distance matrix matching frozen COMAVI v7 (constants.py)
_GRANTHAM_TABLE: dict[tuple[str, str], int] = {
    ("A", "R"): 112, ("A", "N"): 111, ("A", "D"): 126, ("A", "C"): 195, ("A", "Q"): 91,
    ("A", "E"): 107, ("A", "G"): 60, ("A", "H"): 86, ("A", "I"): 94, ("A", "L"): 96,
    ("A", "K"): 106, ("A", "M"): 84, ("A", "F"): 113, ("A", "P"): 27, ("A", "S"): 99,
    ("A", "T"): 58, ("A", "W"): 148, ("A", "Y"): 112, ("A", "V"): 64,
    ("R", "N"): 86, ("R", "D"): 96, ("R", "C"): 180, ("R", "Q"): 43, ("R", "E"): 54,
    ("R", "G"): 125, ("R", "H"): 29, ("R", "I"): 97, ("R", "L"): 102, ("R", "K"): 26,
    ("R", "M"): 91, ("R", "F"): 97, ("R", "P"): 103, ("R", "S"): 110, ("R", "T"): 71,
    ("R", "W"): 101, ("R", "Y"): 77, ("R", "V"): 96,
    ("N", "D"): 23, ("N", "C"): 139, ("N", "Q"): 46, ("N", "E"): 42, ("N", "G"): 80,
    ("N", "H"): 68, ("N", "I"): 149, ("N", "L"): 153, ("N", "K"): 94, ("N", "M"): 142,
    ("N", "F"): 158, ("N", "P"): 91, ("N", "S"): 46, ("N", "T"): 65, ("N", "W"): 174,
    ("N", "Y"): 143, ("N", "V"): 133,
    ("D", "C"): 154, ("D", "Q"): 61, ("D", "E"): 45, ("D", "G"): 94, ("D", "H"): 81,
    ("D", "I"): 168, ("D", "L"): 172, ("D", "K"): 101, ("D", "M"): 160, ("D", "F"): 177,
    ("D", "P"): 108, ("D", "S"): 65, ("D", "T"): 85, ("D", "W"): 181, ("D", "Y"): 160,
    ("D", "V"): 152,
    ("C", "Q"): 154, ("C", "E"): 170, ("C", "G"): 159, ("C", "H"): 174, ("C", "I"): 198,
    ("C", "L"): 198, ("C", "K"): 202, ("C", "M"): 196, ("C", "F"): 205, ("C", "P"): 169,
    ("C", "S"): 112, ("C", "T"): 149, ("C", "W"): 215, ("C", "Y"): 194, ("C", "V"): 192,
    ("Q", "E"): 29, ("Q", "G"): 87, ("Q", "H"): 24, ("Q", "I"): 109, ("Q", "L"): 113,
    ("Q", "K"): 53, ("Q", "M"): 101, ("Q", "F"): 116, ("Q", "P"): 76, ("Q", "S"): 68,
    ("Q", "T"): 42, ("Q", "W"): 130, ("Q", "Y"): 99, ("Q", "V"): 96,
    ("E", "G"): 98, ("E", "H"): 40, ("E", "I"): 134, ("E", "L"): 138, ("E", "K"): 56,
    ("E", "M"): 126, ("E", "F"): 140, ("E", "P"): 93, ("E", "S"): 80, ("E", "T"): 65,
    ("E", "W"): 152, ("E", "Y"): 122, ("E", "V"): 121,
    ("G", "H"): 98, ("G", "I"): 135, ("G", "L"): 138, ("G", "K"): 127, ("G", "M"): 127,
    ("G", "F"): 153, ("G", "P"): 42, ("G", "S"): 56, ("G", "T"): 59, ("G", "W"): 184,
    ("G", "Y"): 147, ("G", "V"): 109,
    ("H", "I"): 94, ("H", "L"): 99, ("H", "K"): 32, ("H", "M"): 87, ("H", "F"): 100,
    ("H", "P"): 77, ("H", "S"): 89, ("H", "T"): 47, ("H", "W"): 115, ("H", "Y"): 83,
    ("H", "V"): 84,
    ("I", "L"): 5, ("I", "K"): 102, ("I", "M"): 10, ("I", "F"): 21, ("I", "P"): 95,
    ("I", "S"): 142, ("I", "T"): 89, ("I", "W"): 61, ("I", "Y"): 33, ("I", "V"): 29,
    ("L", "K"): 107, ("L", "M"): 15, ("L", "F"): 22, ("L", "P"): 98, ("L", "S"): 145,
    ("L", "T"): 92, ("L", "W"): 61, ("L", "Y"): 36, ("L", "V"): 32,
    ("K", "M"): 95, ("K", "F"): 102, ("K", "P"): 103, ("K", "S"): 121, ("K", "T"): 78,
    ("K", "W"): 110, ("K", "Y"): 85, ("K", "V"): 97,
    ("M", "F"): 28, ("M", "P"): 87, ("M", "S"): 135, ("M", "T"): 81, ("M", "W"): 67,
    ("M", "Y"): 36, ("M", "V"): 21,
    ("F", "P"): 114, ("F", "S"): 155, ("F", "T"): 103, ("F", "W"): 40, ("F", "Y"): 22,
    ("F", "V"): 50,
    ("P", "S"): 74, ("P", "T"): 38, ("P", "W"): 147, ("P", "Y"): 110, ("P", "V"): 68,
    ("S", "T"): 58, ("S", "W"): 177, ("S", "Y"): 144, ("S", "V"): 124,
    ("T", "W"): 128, ("T", "Y"): 92, ("T", "V"): 69,
    ("W", "Y"): 37, ("W", "V"): 88,
    ("Y", "V"): 55,
}
GRANTHAM_SEVERITY_DIVISOR = 53.75  # Canonical COMAVI v7 divisor (215.0 / 4.0)


def grantham_distance(ref_aa: str, alt_aa: str) -> float:
    """Look up canonical Grantham (1974) distance matching frozen COMAVI v7."""

    r, a = ref_aa.upper(), alt_aa.upper()
    if r == a:
        return 0.0
    val = _GRANTHAM_TABLE.get((r, a), _GRANTHAM_TABLE.get((a, r)))
    return float(val) if val is not None else 0.0


def substitution_severity(gd: float) -> float:
    """Canonical COMAVI v7 Grantham severity score in [0.0, 4.0]: min(4.0, gd / 53.75)."""

    if gd is None or gd < 0:
        return 0.0
    return min(4.0, float(gd) / GRANTHAM_SEVERITY_DIVISOR)


def _compute_monomer_contacts(chain: Any, resseq: int, cutoff: float = 4.5) -> tuple[int, str]:
    target = chain[(" ", int(resseq), " ")]
    t_coords = [
        tuple(float(v) for v in a.get_coord())
        for a in target
        if (a.element or a.get_name()[0]).strip().upper() not in ("H", "D")
    ]
    c2 = cutoff * cutoff
    n_contacts = 0
    for other in chain:
        if other.id[0] != " ":
            continue
        opos = int(other.id[1])
        if abs(opos - int(resseq)) <= 1:
            continue
        hit = False
        for oa in other:
            if (oa.element or oa.get_name()[0]).strip().upper() in ("H", "D"):
                continue
            ox, oy, oz = (float(v) for v in oa.get_coord())
            for tx, ty, tz in t_coords:
                if (tx - ox) ** 2 + (ty - oy) ** 2 + (tz - oz) ** 2 <= c2:
                    hit = True
                    break
            if hit:
                break
        if hit:
            n_contacts += 1

    # Burial classification from monomer heavy-atom neighbor count
    if n_contacts >= 14:
        burial = "buried_core"
    elif n_contacts >= 8:
        burial = "partially_buried"
    else:
        burial = "surface_exposed"
    return n_contacts, burial


def _score_monomer_comavi(
    monomer_contacts: int,
    burial: str,
    gd: float,
    plddt: float | None,
) -> tuple[float, str, float, bool]:
    """Apply exact frozen COMAVI v7 Tier 1-4 cutoffs with ZERO artificial PPI partner boost."""

    sev = substitution_severity(gd)
    disruption = round(sev * monomer_contacts, 2)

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

    # Zero PPI interface points in monomer-only mode (no artificial boost)
    interface_pts = 0.0
    burial_pts = 2.0 if burial == "buried_core" else (1.0 if burial == "partially_buried" else 0.0)
    raw_score = d_pts + interface_pts + burial_pts

    evaluable = plddt is None or plddt >= 50.0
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
    if not evaluable:
        tier = "Tier 4"
    elif score >= 5.0:
        tier = "Tier 1"
    elif score >= 3.0:
        tier = "Tier 2"
    elif score >= 1.5:
        tier = "Tier 3"
    else:
        tier = "Tier 4"
    return score, tier, disruption, evaluable


@dataclass(frozen=True)
class MonomerVariantRecord:
    """Single-variant output row from monomer-only COMAVI evaluation."""

    variant_id: str
    gene: str
    ref_aa: str
    position: int
    alt_aa: str
    chain_id: str
    evaluation_scope: str
    ppi_interfaces_evaluated: bool
    scope_interpretation: str
    qc_construct_status: str
    plddt: float | None
    plddt_source: str
    evaluable: bool
    monomer_contacts: int | None
    burial: str | None
    grantham_distance: float
    contact_disruption: float | None
    comavi_score: float | None
    comavi_tier: str
    foldx_monomer_ddg: float | None = None
    foldx_monomer_sd: float | None = None
    foldx_ci_pass: bool | None = None
    metal_coordinating: bool = False
    metal_flag_source: str = "none"
    metal_advisory: str | None = None
    idr_functional_motifs: tuple[dict[str, Any], ...] = ()
    idr_advisory: str | None = None
    qc_flags: tuple[dict[str, Any], ...] = ()
    # Unified v9.1 / ADR 0024 schema fields (additive, backward-compatible defaults)
    variant: str = ""
    system: str = "monomer"
    energy_backend: str = "geometry_only"
    calibration_mode: str = ""
    cofactor_mode: str = "apo"
    isds_v1_eligible: bool = False
    ddg_monomer: float | None = None
    ddg_monomer_sd: float | None = None
    isds_v2: float | None = None
    isds_v2_energy_component: float | None = None
    isds_v2_context_component: float | None = None
    isds_v2_energy_ratio_uncapped: float | None = None
    isds_v2_dominant_axis: str = ""
    isds_v2_dominant_partner: str = ""
    isds_v2_dominant_signed_ddg: float | None = None
    isds_v2_available: bool = False
    isds_v2_eligible: bool = False
    isds_v2_scope: str = "monomer_only"
    isds_v2_metal_caveat: bool = False
    isds_v2_version: str = ISDS_V2_VERSION

    def to_dict(self) -> dict[str, Any]:
        var_tok = self.variant or f"{self.ref_aa}{self.position}{self.alt_aa}"
        return {
            "variant_id": self.variant_id,
            "variant": var_tok,
            "gene": self.gene,
            "ref_aa": self.ref_aa,
            "position": self.position,
            "alt_aa": self.alt_aa,
            "chain_id": self.chain_id,
            "system": self.system,
            "evaluation_scope": self.evaluation_scope,
            "ppi_interfaces_evaluated": self.ppi_interfaces_evaluated,
            "scope_interpretation": self.scope_interpretation,
            "energy_backend": self.energy_backend,
            "calibration_mode": self.calibration_mode,
            "cofactor_mode": self.cofactor_mode,
            "isds_v1_eligible": self.isds_v1_eligible,
            "qc_construct_status": self.qc_construct_status,
            "plddt": self.plddt,
            "plddt_source": self.plddt_source,
            "evaluable": self.evaluable,
            "monomer_contacts": self.monomer_contacts,
            "burial": self.burial,
            "grantham_distance": self.grantham_distance,
            "contact_disruption": self.contact_disruption,
            "comavi_score": self.comavi_score,
            "comavi_tier": self.comavi_tier,
            "ddg_monomer": self.ddg_monomer if self.ddg_monomer is not None else self.foldx_monomer_ddg,
            "ddg_monomer_sd": self.ddg_monomer_sd if self.ddg_monomer_sd is not None else self.foldx_monomer_sd,
            "foldx_monomer_ddg": self.foldx_monomer_ddg,
            "foldx_monomer_sd": self.foldx_monomer_sd,
            "foldx_ci_pass": self.foldx_ci_pass,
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
            "idr_functional_motifs": list(self.idr_functional_motifs),
            "idr_advisory": self.idr_advisory,
            "qc_flags": list(self.qc_flags),
        }


@dataclass(frozen=True)
class MonomerEvaluationResult:
    """Complete monomer-only run output with mandatory scope metadata."""

    evaluation_scope: str
    ppi_interfaces_evaluated: bool
    scope_interpretation: str
    structure_path: str
    uniprot_id: str | None
    chain_id: str
    geometry_only: bool
    plddt_qc: dict[str, Any]
    records: tuple[MonomerVariantRecord, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        return {
            "evaluation_scope": self.evaluation_scope,
            "ppi_interfaces_evaluated": self.ppi_interfaces_evaluated,
            "scope_interpretation": self.scope_interpretation,
            "structure_path": self.structure_path,
            "uniprot_id": self.uniprot_id,
            "chain_id": self.chain_id,
            "geometry_only": self.geometry_only,
            "plddt_qc": dict(self.plddt_qc),
            "variant_count": len(self.records),
            "evaluable_count": sum(1 for r in self.records if r.evaluable),
            "records": [r.to_dict() for r in self.records],
        }


def _parse_variant_rows(variants: str | Path | list[dict[str, Any]]) -> list[dict[str, Any]]:
    if isinstance(variants, (str, Path)):
        with Path(variants).open("r", encoding="utf-8-sig", newline="") as fh:
            raw_rows = list(csv.DictReader(fh))
    else:
        raw_rows = list(variants)

    parsed: list[dict[str, Any]] = []
    for idx, row in enumerate(raw_rows, start=1):
        norm = {str(k).strip().lower(): str(v).strip() for k, v in row.items() if k is not None}
        gene = normalize_gene_key(norm.get("gene", "unknown"))
        ref_aa = (norm.get("ref_aa") or norm.get("reference_amino_acid") or norm.get("wt") or "").upper()
        alt_aa = (norm.get("alt_aa") or norm.get("alternate_amino_acid") or norm.get("mut") or "").upper()
        pos_raw = norm.get("position") or norm.get("protein_position") or norm.get("pos") or ""
        if (not ref_aa or not alt_aa or not pos_raw) and norm.get("variant"):
            tok = norm["variant"].split()[-1].replace("p.", "")
            if len(tok) >= 3 and tok[0].isalpha() and tok[-1].isalpha():
                ref_aa = tok[0].upper()
                alt_aa = tok[-1].upper()
                pos_raw = tok[1:-1]
        pos = int(pos_raw)
        vid = norm.get("variant_id") or f"{gene}_{ref_aa}{pos}{alt_aa}"
        parsed.append(
            {
                "variant_id": vid,
                "gene": gene,
                "ref_aa": ref_aa,
                "position": pos,
                "alt_aa": alt_aa,
            }
        )
    return parsed


def _parse_buildmodel_average_fxout(path: Path) -> tuple[float, float] | None:
    """Parse (total_energy, sd) from a FoldX BuildModel ``Average_*.fxout`` file.

    FoldX 5.1 writes the ``Pdb`` column without a ``.pdb`` extension
    (e.g. ``znf292_stripped_apo_Repair_1``), whereas older fixtures used
    ``<stem>.pdb``. Identify the data row by its numeric ``SD`` and
    ``total energy`` columns rather than a filename suffix.
    """
    for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3 or parts[0].strip().lower() == "pdb":
            continue
        try:
            sd, total = float(parts[1]), float(parts[2])
        except ValueError:
            continue
        return total, sd
    return None


def _run_foldx_monomer_buildmodel(
    structure_path: Path,
    chain_id: str,
    evaluable_variants: list[dict[str, Any]],
    foldx_binary: Path,
    number_of_runs: int = 3,
) -> dict[str, tuple[float, float]]:
    """Run FoldX 5.1 RepairPDB + BuildModel for evaluable monomer variants in a temp dir."""

    if not evaluable_variants:
        return {}

    # Convert mmCIF to PDB if needed before FoldX
    from Bio.PDB import PDBIO

    out_energies: dict[str, tuple[float, float]] = {}
    with tempfile.TemporaryDirectory(prefix="comavi_v9_monomer_fx_") as tmp:
        work = Path(tmp)
        pdb_file = work / "monomer.pdb"
        if structure_path.suffix.lower() in (".cif", ".mmcif"):
            st = MMCIFParser(QUIET=True).get_structure("m", str(structure_path))
            io = PDBIO()
            io.set_structure(st)
            io.save(str(pdb_file))
        else:
            shutil.copy2(structure_path, pdb_file)

        rb = foldx_binary.parent / "rotabase.txt"
        if rb.is_file():
            os.symlink(rb, work / "rotabase.txt")

        subprocess.run(
            [
                str(foldx_binary),
                "--command=RepairPDB",
                f"--pdb={pdb_file.name}",
                "--output-dir=.",
                "--ionStrength=0.05",
                "--pH=7.0",
                "--temperature=298.0",
            ],
            cwd=work,
            capture_output=True,
            text=True,
            check=True,
        )
        repaired = work / "monomer_Repair.pdb"
        for var in evaluable_variants:
            vdir = work / var["variant_id"]
            vdir.mkdir(exist_ok=True)
            shutil.copy2(repaired, vdir / repaired.name)
            if rb.is_file():
                os.symlink(rb, vdir / "rotabase.txt")
            mut = f"{var['ref_aa']}{chain_id}{var['position']}{var['alt_aa']};"
            (vdir / "individual_list.txt").write_text(mut + "\n", encoding="utf-8")
            subprocess.run(
                [
                    str(foldx_binary),
                    "--command=BuildModel",
                    f"--pdb={repaired.name}",
                    "--mutant-file=individual_list.txt",
                    f"--numberOfRuns={number_of_runs}",
                    "--moveNeighbours=1",
                    "--output-dir=.",
                    "--ionStrength=0.05",
                    "--pH=7.0",
                    "--temperature=298.0",
                ],
                cwd=vdir,
                capture_output=True,
                text=True,
                check=True,
            )
            avg_files = sorted(vdir.glob("Average_*.fxout"))
            if avg_files:
                parsed = _parse_buildmodel_average_fxout(avg_files[0])
                if parsed is not None:
                    out_energies[var["variant_id"]] = parsed
    return out_energies


def run_monomer_evaluation(
    variants: str | Path | list[dict[str, Any]],
    *,
    structure_path: str | Path | None = None,
    uniprot_id: str | None = None,
    chain_id: str = "A",
    foldx_binary: str | Path | None = None,
    geometry_only: bool = True,
    number_of_runs: int = 3,
    is_alphafold: bool = True,
    afdb_cache_dir: str | Path = Path("~/.comavi/cache/afdb"),
    uniprot_cache_dir: str | Path = Path("~/.comavi/cache/uniprot"),
    offline: bool = False,
    feature_json: dict[str, Any] | Path | str | None = None,
    out_dir: str | Path | None = None,
    thresholds: QCThresholds | None = None,
) -> MonomerEvaluationResult:
    """Run first-class monomer-only COMAVI evaluation with all v9 QC gates & feature flags."""

    th = thresholds or QCThresholds()
    if structure_path is None:
        if not uniprot_id:
            raise ValueError("Provide either structure_path or uniprot_id for monomer evaluation.")
        fetched = fetch_alphafold_monomer(
            uniprot_id, cache_dir=afdb_cache_dir, offline=offline
        )
        resolved_path = fetched.cif_path
    else:
        resolved_path = Path(structure_path)

    # Gate 1: B-factor / pLDDT check (with sibling .cif fallback)
    plddt_qc = check_bfactor_plddt(resolved_path, chain_id, is_alphafold=is_alphafold)
    plddt_by_pos: dict[int, float] = plddt_qc.details.get("plddt_by_position", {})
    plddt_source = str(plddt_qc.details.get("plddt_source", "unknown"))

    parser = MMCIFParser(QUIET=True) if resolved_path.suffix.lower() in (".cif", ".mmcif") else PDBParser(QUIET=True)
    structure = parser.get_structure(resolved_path.stem, str(resolved_path))
    model = next(structure.get_models())
    chain = model[chain_id] if chain_id in model else None

    parsed_variants = _parse_variant_rows(variants)

    # Pre-check construct & WT identity before any FoldX invocation
    construct_checks: dict[str, Any] = {}
    foldx_candidates: list[dict[str, Any]] = []
    for var in parsed_variants:
        ck = check_construct_and_wt(structure, chain_id, var["position"], var["ref_aa"])
        construct_checks[var["variant_id"]] = ck
        plddt_val = plddt_by_pos.get(var["position"])
        if ck.passed and (plddt_val is None or plddt_val >= th.plddt_gate):
            foldx_candidates.append(var)

    foldx_scores: dict[str, tuple[float, float]] = {}
    is_geom_only = geometry_only or (foldx_binary is None)
    active_backend = "geometry_only" if is_geom_only else "foldx51"
    active_cal_mode = ""
    active_cofactor_mode = "apo"
    active_isds_v1_eligible = active_backend == "foldx51" and active_cofactor_mode == "apo"
    if not is_geom_only and foldx_binary is not None:
        foldx_scores = _run_foldx_monomer_buildmodel(
            resolved_path, chain_id, foldx_candidates, Path(foldx_binary), number_of_runs=number_of_runs
        )

    records: list[MonomerVariantRecord] = []
    for var in parsed_variants:
        vid = var["variant_id"]
        pos = var["position"]
        var_tok = f"{var['ref_aa']}{pos}{var['alt_aa']}"
        ck = construct_checks[vid]
        gd = grantham_distance(var["ref_aa"], var["alt_aa"])
        plddt_val = plddt_by_pos.get(pos)
        qc_flags = [plddt_qc.to_dict(), ck.to_dict()]

        feat = annotate_variant_features(
            position=pos,
            structure=structure if ck.passed else None,
            chain_id=chain_id,
            uniprot_id=uniprot_id,
            plddt=plddt_val,
            cache_dir=uniprot_cache_dir,
            offline=offline,
            feature_json=feature_json,
        )

        if not ck.passed or chain is None:
            v2_skip = compute_isds_v2(
                "Not Evaluable",
                {},
                energy_backend=active_backend,
                calibration_mode=active_cal_mode,
                evaluation_scope="monomer_only",
                metal_coordinating=feat.metal_coordinating,
                evaluable=False,
                qc_pass=False,
            )
            records.append(
                MonomerVariantRecord(
                    variant_id=vid,
                    gene=var["gene"],
                    ref_aa=var["ref_aa"],
                    position=pos,
                    alt_aa=var["alt_aa"],
                    chain_id=chain_id,
                    evaluation_scope="monomer_only",
                    ppi_interfaces_evaluated=False,
                    scope_interpretation=MONOMER_SCOPE_INTERPRETATION,
                    qc_construct_status=ck.status,
                    plddt=plddt_val,
                    plddt_source=plddt_source,
                    evaluable=False,
                    monomer_contacts=None,
                    burial=None,
                    grantham_distance=gd,
                    contact_disruption=None,
                    comavi_score=None,
                    comavi_tier="Not Evaluable",
                    metal_coordinating=feat.metal_coordinating,
                    metal_flag_source=feat.metal_flag_source,
                    metal_advisory=feat.metal_advisory,
                    idr_functional_motifs=feat.idr_functional_motifs,
                    idr_advisory=feat.idr_advisory,
                    qc_flags=tuple(qc_flags),
                    variant=var_tok,
                    system="monomer",
                    energy_backend=active_backend,
                    calibration_mode=active_cal_mode,
                    cofactor_mode=active_cofactor_mode,
                    isds_v1_eligible=active_isds_v1_eligible,
                    ddg_monomer=None,
                    ddg_monomer_sd=None,
                    **v2_skip.to_dict(),
                )
            )
            continue

        contacts, burial = _compute_monomer_contacts(chain, pos)
        score, tier, disruption, evaluable = _score_monomer_comavi(contacts, burial, gd, plddt_val)
        if not plddt_qc.passed and is_alphafold:
            evaluable = False
            tier = "Not Evaluable"

        fx_ddg: float | None = None
        fx_sd: float | None = None
        fx_ci_pass: bool | None = None
        if vid in foldx_scores:
            fx_ddg, fx_sd = foldx_scores[vid]
            ci_res = check_replicate_ci(fx_ddg, fx_sd, z=th.replicate_ci_z)
            fx_ci_pass = ci_res.passed
            qc_flags.append(ci_res.to_dict())

        v2_res = compute_isds_v2(
            tier,
            {"monomer": fx_ddg},
            energy_backend=active_backend,
            calibration_mode=active_cal_mode,
            evaluation_scope="monomer_only",
            metal_coordinating=feat.metal_coordinating,
            evaluable=evaluable,
            qc_pass=(fx_ci_pass is not False),
        )

        records.append(
            MonomerVariantRecord(
                variant_id=vid,
                gene=var["gene"],
                ref_aa=var["ref_aa"],
                position=pos,
                alt_aa=var["alt_aa"],
                chain_id=chain_id,
                evaluation_scope="monomer_only",
                ppi_interfaces_evaluated=False,
                scope_interpretation=MONOMER_SCOPE_INTERPRETATION,
                qc_construct_status=ck.status,
                plddt=plddt_val,
                plddt_source=plddt_source,
                evaluable=evaluable,
                monomer_contacts=contacts,
                burial=burial,
                grantham_distance=gd,
                contact_disruption=disruption,
                comavi_score=score,
                comavi_tier=tier,
                foldx_monomer_ddg=fx_ddg,
                foldx_monomer_sd=fx_sd,
                foldx_ci_pass=fx_ci_pass,
                metal_coordinating=feat.metal_coordinating,
                metal_flag_source=feat.metal_flag_source,
                metal_advisory=feat.metal_advisory,
                idr_functional_motifs=feat.idr_functional_motifs,
                idr_advisory=feat.idr_advisory,
                qc_flags=tuple(qc_flags),
                variant=var_tok,
                system="monomer",
                energy_backend=active_backend,
                calibration_mode=active_cal_mode,
                cofactor_mode=active_cofactor_mode,
                isds_v1_eligible=active_isds_v1_eligible,
                ddg_monomer=fx_ddg,
                ddg_monomer_sd=fx_sd,
                **v2_res.to_dict(),
            )
        )

    result = MonomerEvaluationResult(
        evaluation_scope="monomer_only",
        ppi_interfaces_evaluated=False,
        scope_interpretation=MONOMER_SCOPE_INTERPRETATION,
        structure_path=str(resolved_path),
        uniprot_id=uniprot_id,
        chain_id=chain_id,
        geometry_only=is_geom_only,
        plddt_qc=plddt_qc.to_dict(),
        records=tuple(records),
    )

    if out_dir is not None:
        od = Path(out_dir)
        od.mkdir(parents=True, exist_ok=True)
        (od / "monomer_results.json").write_text(
            json.dumps(result.to_dict(), indent=2) + "\n", encoding="utf-8"
        )
        csv_fields = [
            "variant_id", "variant", "gene", "ref_aa", "position", "alt_aa", "chain_id",
            "system", "evaluation_scope", "ppi_interfaces_evaluated",
            "energy_backend", "calibration_mode", "cofactor_mode", "isds_v1_eligible",
            "qc_construct_status", "plddt", "plddt_source", "evaluable",
            "monomer_contacts", "burial", "grantham_distance", "contact_disruption",
            "comavi_score", "comavi_tier",
            "ddg_monomer", "ddg_monomer_sd", "foldx_monomer_ddg", "foldx_monomer_sd", "foldx_ci_pass",
            "isds_v2", "isds_v2_energy_component", "isds_v2_context_component",
            "isds_v2_energy_ratio_uncapped", "isds_v2_dominant_axis",
            "isds_v2_dominant_partner", "isds_v2_dominant_signed_ddg",
            "isds_v2_available", "isds_v2_eligible", "isds_v2_scope",
            "isds_v2_metal_caveat", "isds_v2_version",
            "metal_coordinating", "metal_flag_source", "metal_advisory",
            "idr_functional_motifs", "idr_advisory", "qc_flags",
        ]
        with (od / "monomer_results.csv").open("w", encoding="utf-8", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=csv_fields)
            w.writeheader()
            for rec in records:
                d = rec.to_dict()
                motifs_csv = "; ".join(
                    str(m.get("description") or m.get("type") or "")
                    for m in rec.idr_functional_motifs
                    if isinstance(m, dict) and (m.get("description") or m.get("type"))
                )
                qc_csv = ";".join(
                    f"{q.get('gate', 'qc')}:{q.get('status', '')}"
                    for q in rec.qc_flags
                    if isinstance(q, dict) and str(q.get("status", "")).lower() not in ("ok", "pass", "")
                )
                d["idr_functional_motifs"] = motifs_csv
                d["qc_flags"] = qc_csv
                w.writerow({k: d.get(k) for k in csv_fields})

    return result
