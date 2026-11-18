"""Feature-gated mutant protein-DNA binding axis (``dna-axis-beta1``, ADR 0020).

The axis is the mean over BuildModel replicates of the FoldX AnalyseComplex
interaction energy of each mutant model minus that of its *matched* wild-type
model (``WT_<stem>_1_<i>.pdb``) from the same run. It uses explicit
protein-versus-DNA chain groups, and positive values mean weaker binding.

Scientific contract (locked pre-registration,
``analysis_plans/DNA_axis_beta1_analysis_plan.yaml``):

* the substitution is applied to every listed copy of the mutated protein;
* FoldX parameters match the COMAVI protein axes (298 K, pH 7.0, 0.05 M);
* results are a separate evidence field and are never ISDS-v1 inputs;
* nothing is computed unless the axis is explicitly enabled, and outside a
  validation run magnitudes require a recorded adjudication decision.
"""

from __future__ import annotations

import enum
import json
import math
import re
import shutil
import statistics
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Callable, Mapping, Sequence

from ..foldx.command_runner import run_foldx_command
from ..foldx.errors import FoldXExecutionError
from ..foldx.parsers import parse_buildmodel_contract, parse_interaction_record

DNA_AXIS_SPECIFICATION = "FoldX-AnalyseComplex-protein-DNA-mutant-v1"
DNA_AXIS_NAME = "dna_binding"
COMPANION_AXIS_NAME = "complex_folding_with_dna"
FEATURE_FLAG = "--enable-dna-axis-beta1"
ENABLING_DECISIONS = frozenset({"D1", "D2", "D2b"})
ISDS_V1_ELIGIBLE = False

_RESIDUE_RE = re.compile(r"^(-?\d+)([A-Z]?)$")
_AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")


class DnaAxisError(RuntimeError):
    """Raised when the DNA axis cannot be computed under its contract."""


class DnaAxisDisabledError(DnaAxisError):
    """Raised when the axis is requested without the required enablement."""


class DnaAxisMode(str, enum.Enum):
    """Why the axis is being computed."""

    VALIDATION = "validation"  # pre-registered validation run; not interpretable
    PRODUCTION = "production"  # requires an enabling adjudication decision


class CoordinateState(str, enum.Enum):
    REPAIRED = "repaired"  # primary (RepairPDB is run first)
    PREPARED = "prepared"  # mandatory sensitivity (no RepairPDB)


@dataclass(frozen=True)
class DnaBindingSpecification:
    """One variant in one protein-DNA analysis view."""

    variant_id: str
    protein_chains: str
    dna_chains: str
    wild_type_residue: str
    residue_number: str
    mutant_residue: str
    mutated_chains: str
    coordinate_state: CoordinateState = CoordinateState.REPAIRED
    number_of_runs: int = 5
    temperature_kelvin: float = 298.0
    ph: float = 7.0
    ionic_strength: float = 0.05
    move_neighbours: bool = True

    def __post_init__(self) -> None:
        for name in ("protein_chains", "dna_chains", "mutated_chains"):
            value = getattr(self, name)
            if not value or not value.isalnum() or len(set(value)) != len(value):
                raise DnaAxisError(f"{name} must be distinct chain identifiers: {value!r}")
        if set(self.protein_chains) & set(self.dna_chains):
            raise DnaAxisError("protein and DNA chain groups overlap")
        if not set(self.mutated_chains) <= set(self.protein_chains):
            raise DnaAxisError("every mutated chain must belong to the protein group")
        for name in ("wild_type_residue", "mutant_residue"):
            if getattr(self, name) not in _AMINO_ACIDS:
                raise DnaAxisError(f"{name} must be one standard amino acid")
        if self.wild_type_residue == self.mutant_residue:
            raise DnaAxisError("wild-type and mutant residues are identical")
        if not _RESIDUE_RE.match(self.residue_number):
            raise DnaAxisError(f"invalid residue number: {self.residue_number!r}")
        if self.number_of_runs < 2:
            raise DnaAxisError("at least two BuildModel runs are required for an SD")
        if not isinstance(self.coordinate_state, CoordinateState):
            object.__setattr__(
                self, "coordinate_state", CoordinateState(self.coordinate_state)
            )

    @property
    def mutation_code(self) -> str:
        """FoldX individual-list entry mutating every listed copy, e.g. ``EA117D,EB117D``."""

        return ",".join(
            f"{self.wild_type_residue}{chain}{self.residue_number}{self.mutant_residue}"
            for chain in self.mutated_chains
        )

    @property
    def analyse_complex_chains(self) -> str:
        return f"{self.protein_chains},{self.dna_chains}"


@dataclass(frozen=True)
class ReplicateResult:
    replicate_index: int
    mutant_model: str
    wild_type_model: str
    mutant_interaction_energy: float
    wild_type_interaction_energy: float

    @property
    def delta(self) -> float:
        return self.mutant_interaction_energy - self.wild_type_interaction_energy


@dataclass(frozen=True)
class DnaBindingResult:
    """A separate evidence record; never an ISDS-v1 input."""

    variant_id: str
    mode: str
    interpretation: str
    coordinate_state: str
    mutation_code: str
    analyse_complex_chains: str
    replicates: tuple[ReplicateResult, ...]
    companion_fold_ddg_replicates: tuple[float, ...]
    specification: str = DNA_AXIS_SPECIFICATION
    axis: str = DNA_AXIS_NAME
    isds_v1_eligible: bool = ISDS_V1_ELIGIBLE
    adjudication_decision: str | None = None
    repair_reused: bool = False
    foldx_parameters: Mapping[str, object] = field(default_factory=dict)

    @property
    def dna_binding_ddg(self) -> float:
        return statistics.fmean(r.delta for r in self.replicates)

    @property
    def dna_binding_ddg_sd(self) -> float:
        return statistics.stdev(r.delta for r in self.replicates)

    @property
    def complex_folding_with_dna_ddg(self) -> float:
        return statistics.fmean(self.companion_fold_ddg_replicates)

    def to_json(self) -> dict[str, object]:
        record = asdict(self)
        record["replicates"] = [
            {**asdict(r), "delta": r.delta} for r in self.replicates
        ]
        record["dna_binding_ddg_kcal_mol"] = self.dna_binding_ddg
        record["dna_binding_ddg_sd_kcal_mol"] = self.dna_binding_ddg_sd
        record["complex_folding_with_dna_ddg_kcal_mol"] = (
            self.complex_folding_with_dna_ddg
        )
        record["sign_convention"] = "positive = weaker DNA binding"
        return record


def require_enabled(
    *,
    enabled: bool,
    mode: DnaAxisMode,
    adjudication_path: str | Path | None = None,
) -> tuple[str, str | None]:
    """Return ``(interpretation, decision)`` or refuse to compute the axis."""

    if not enabled:
        raise DnaAxisDisabledError(
            f"dna-axis-beta1 is disabled; pass {FEATURE_FLAG} explicitly (ADR 0020)"
        )
    if mode is DnaAxisMode.VALIDATION:
        return "unvalidated_validation_run_not_interpretable", None
    if adjudication_path is None:
        raise DnaAxisDisabledError(
            "production use requires the recorded validation adjudication "
            "(decision D1, D2 or D2b); none was supplied"
        )
    try:
        record = json.loads(Path(adjudication_path).read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise DnaAxisDisabledError(f"unreadable adjudication record: {exc}") from exc
    decision = record.get("decision") if isinstance(record, dict) else None
    if record.get("specification") != DNA_AXIS_SPECIFICATION:
        raise DnaAxisDisabledError("adjudication record is for a different specification")
    if decision not in ENABLING_DECISIONS:
        raise DnaAxisDisabledError(
            f"adjudication decision {decision!r} does not enable the axis"
        )
    interpretation = {
        "D1": "quantitative",
        "D2": "quantitative_interface_residues_only",
        "D2b": "directional_flag_only_interface_residues",
    }[decision]
    return interpretation, decision


Runner = Callable[..., object]


def compute_dna_binding_axis(
    specification: DnaBindingSpecification,
    *,
    view_pdb: str | Path,
    binary: str | Path,
    enabled: bool,
    mode: DnaAxisMode,
    adjudication_path: str | Path | None = None,
    rotabase: str | Path | None = None,
    timeout_seconds: float = 3600.0,
    keep_directory: str | Path | None = None,
    repaired_view_supplied: bool = False,
    runner: Runner = run_foldx_command,
) -> DnaBindingResult:
    """Run RepairPDB (repaired state), BuildModel and paired AnalyseComplex.

    With ``repaired_view_supplied`` the input is the output of
    :func:`repair_analysis_view` for the same view and is used directly.
    """

    if repaired_view_supplied and specification.coordinate_state is not CoordinateState.REPAIRED:
        raise DnaAxisError("a repaired view can only be supplied for the repaired state")

    interpretation, decision = require_enabled(
        enabled=enabled, mode=mode, adjudication_path=adjudication_path
    )
    source = Path(view_pdb)
    if not source.is_file():
        raise DnaAxisError(f"analysis-view PDB not found: {source}")
    spec = specification
    with tempfile.TemporaryDirectory(prefix="comavi-dna-axis-") as tmp:
        root = Path(tmp)
        stem = "view"
        current = root / "repair" / f"{stem}.pdb"
        current.parent.mkdir()
        shutil.copyfile(source, current)
        _install_rotabase(rotabase, current.parent)
        if spec.coordinate_state is CoordinateState.REPAIRED and repaired_view_supplied:
            # RepairPDB depends only on the view, not the variant; a view repaired
            # once with repair_analysis_view() is reused for every variant.
            pass
        elif spec.coordinate_state is CoordinateState.REPAIRED:
            _run(runner, binary, current.parent, "repair", "RepairPDB",
                 ("--command=RepairPDB", f"--pdb={current.name}", "--output-dir=.",
                  *_common(spec, rotabase)), timeout_seconds)
            repaired = current.parent / f"{stem}_Repair.pdb"
            if not repaired.is_file():
                raise DnaAxisError("RepairPDB did not produce view_Repair.pdb")
            current = repaired
        build = root / "build_model"
        build.mkdir()
        model = build / current.name
        shutil.copyfile(current, model)
        _install_rotabase(rotabase, build)
        (build / "individual_list.txt").write_text(spec.mutation_code + ";\n", "ascii")
        _run(runner, binary, build, "build_model", "BuildModel",
             ("--command=BuildModel", f"--pdb={model.name}",
              "--mutant-file=individual_list.txt",
              f"--numberOfRuns={spec.number_of_runs}",
              f"--moveNeighbours={int(spec.move_neighbours)}", "--out-pdb=1",
              "--output-dir=.", *_common(spec, rotabase)), timeout_seconds)
        contract = parse_buildmodel_contract(
            _unique(build, "Dif_*.fxout"),
            _unique(build, "Raw_*.fxout"),
            _unique(build, "PdbList_*.fxout"),
            expected_runs=spec.number_of_runs,
        )
        pairs = _matched_pairs(build, contract.mutant_labels)
        replicates = []
        for index, (mutant, wild_type) in enumerate(pairs, start=1):
            mutant_energy = _analyse(runner, binary, build / mutant, root, spec,
                                     rotabase, f"mutant_{index:03d}", timeout_seconds)
            wild_energy = _analyse(runner, binary, build / wild_type, root, spec,
                                   rotabase, f"wildtype_{index:03d}", timeout_seconds)
            replicates.append(ReplicateResult(index, mutant, wild_type,
                                              mutant_energy, wild_energy))
        if keep_directory is not None:
            shutil.copytree(root, Path(keep_directory), dirs_exist_ok=False)
    result = DnaBindingResult(
        variant_id=spec.variant_id,
        mode=mode.value,
        interpretation=interpretation,
        coordinate_state=spec.coordinate_state.value,
        mutation_code=spec.mutation_code,
        analyse_complex_chains=spec.analyse_complex_chains,
        replicates=tuple(replicates),
        companion_fold_ddg_replicates=tuple(contract.differences),
        adjudication_decision=decision,
        repair_reused=repaired_view_supplied,
        foldx_parameters={
            "temperature_kelvin": spec.temperature_kelvin,
            "ph": spec.ph,
            "ionic_strength": spec.ionic_strength,
            "move_neighbours": spec.move_neighbours,
            "number_of_runs": spec.number_of_runs,
        },
    )
    if not all(math.isfinite(r.delta) for r in result.replicates):
        raise DnaAxisError("non-finite interaction energy difference")
    return result


def repair_analysis_view(
    view_pdb: str | Path,
    *,
    binary: str | Path,
    output_pdb: str | Path,
    rotabase: str | Path | None = None,
    timeout_seconds: float = 7200.0,
    runner: Runner = run_foldx_command,
) -> Path:
    """Run RepairPDB once on a view, with the axis's fixed FoldX parameters."""

    target = Path(output_pdb)
    if target.exists():
        raise DnaAxisError(f"repaired view already exists: {target}")
    parameters = DnaBindingSpecification(
        variant_id="repair", protein_chains="A", dna_chains="B",
        wild_type_residue="A", residue_number="1", mutant_residue="G",
        mutated_chains="A",
    )
    with tempfile.TemporaryDirectory(prefix="comavi-dna-repair-") as tmp:
        work = Path(tmp)
        shutil.copyfile(Path(view_pdb), work / "view.pdb")
        _install_rotabase(rotabase, work)
        _run(runner, binary, work, "repair", "RepairPDB",
             ("--command=RepairPDB", "--pdb=view.pdb", "--output-dir=.",
              *_common(parameters, rotabase)), timeout_seconds)
        repaired = work / "view_Repair.pdb"
        if not repaired.is_file():
            raise DnaAxisError("RepairPDB did not produce view_Repair.pdb")
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(repaired, target)
    return target


def _matched_pairs(build: Path, mutant_labels: Sequence[str]) -> list[tuple[str, str]]:
    pairs = []
    for label in mutant_labels:
        name = Path(label).name
        name = name if name.endswith(".pdb") else f"{name}.pdb"
        wild_type = f"WT_{name}"
        for candidate in (name, wild_type):
            path = build / candidate
            if not path.is_file() or path.is_symlink():
                raise DnaAxisError(f"BuildModel model missing: {candidate}")
        pairs.append((name, wild_type))
    if len({p[0] for p in pairs}) != len(pairs):
        raise DnaAxisError("duplicate BuildModel mutant models")
    return pairs


def _analyse(runner, binary, pdb: Path, root: Path, spec: DnaBindingSpecification,
             rotabase, label: str, timeout_seconds: float) -> float:
    work = root / f"analyse_{label}"
    work.mkdir()
    local = work / pdb.name
    shutil.copyfile(pdb, local)
    _install_rotabase(rotabase, work)
    _run(runner, binary, work, f"analyse_{label}", "AnalyseComplex",
         ("--command=AnalyseComplex", f"--pdb={local.name}",
          f"--analyseComplexChains={spec.analyse_complex_chains}",
          "--output-dir=.", *_common(spec, rotabase)), timeout_seconds)
    record = parse_interaction_record(
        _unique(work, "Interaction_*_AC.fxout"),
        expected_groups=(spec.protein_chains, spec.dna_chains),
    )
    if record.legacy_fallback_used:
        raise DnaAxisError("AnalyseComplex output lacked a named Interaction Energy column")
    return record.interaction_energy


def _run(runner, binary, directory: Path, step_id: str, command: str,
         arguments: tuple[str, ...], timeout_seconds: float) -> None:
    capture = runner(binary, arguments, working_directory=directory, step_id=step_id,
                     command_name=command, timeout_seconds=timeout_seconds)
    status = getattr(getattr(capture, "record", None), "status", None)
    if getattr(status, "value", status) not in ("success", None):
        raise DnaAxisError(f"FoldX {command} failed at step {step_id}")


def _common(spec: DnaBindingSpecification, rotabase) -> tuple[str, ...]:
    arguments = [
        f"--temperature={spec.temperature_kelvin:g}",
        f"--pH={spec.ph:g}",
        f"--ionStrength={spec.ionic_strength:g}",
        "--water=-IGNORE",
        "--screen=0",
        "--overwriteBatch=1",
    ]
    if rotabase is not None:
        arguments.append("--rotabaseLocation=rotabase.txt")
    return tuple(arguments)


def _install_rotabase(source, directory: Path) -> None:
    if source is not None:
        shutil.copyfile(Path(source), directory / "rotabase.txt")


def _unique(directory: Path, pattern: str) -> Path:
    matches = sorted(p for p in directory.glob(pattern) if p.is_file())
    if len(matches) != 1:
        raise DnaAxisError(
            f"expected exactly one {pattern} in {directory.name}, found {len(matches)}"
        )
    return matches[0]


__all__ = [
    "COMPANION_AXIS_NAME",
    "CoordinateState",
    "DNA_AXIS_NAME",
    "DNA_AXIS_SPECIFICATION",
    "DnaAxisDisabledError",
    "DnaAxisError",
    "DnaAxisMode",
    "DnaBindingResult",
    "DnaBindingSpecification",
    "FEATURE_FLAG",
    "ISDS_V1_ELIGIBLE",
    "ReplicateResult",
    "compute_dna_binding_axis",
    "repair_analysis_view",
    "require_enabled",
]
