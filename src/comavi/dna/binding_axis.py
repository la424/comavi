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
FLAG_ONLY_INTERPRETATION = "directional_flag_only_interface_residues"
FLAG_STATUSES = frozenset({
    "flag",
    "not_interpretable_distal",
    "not_interpretable_substitution_class",
})
_DNA_RESIDUE_NAMES = frozenset({"DA", "DC", "DG", "DT", "DI", "DU"})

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
class FlagScope:
    """Reporting scope of a D2b (directional flag only) adjudication."""

    interface_cutoff_angstrom: float
    flag_threshold_kcal_mol: float
    eligible_mutant_residues: frozenset[str]
    label: str


@dataclass(frozen=True)
class DirectionalFlag:
    """The only D2b output: a qualitative call, never a magnitude."""

    status: str
    predicted_weaker_dna_binding: bool | None
    interface_min_distance_angstrom: float | None
    interface_cutoff_angstrom: float
    flag_threshold_kcal_mol: float
    eligible_mutant_residues: tuple[str, ...]
    label: str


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
    flag: DirectionalFlag | None = None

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
        if self.flag is not None:
            # D2b: magnitudes (replicate energies, means, SDs, companion fold
            # values) are withheld; only the qualitative call is reported.
            record = {
                key: value for key, value in asdict(self).items()
                if key not in {"replicates", "companion_fold_ddg_replicates", "flag"}
            }
            record["flag"] = asdict(self.flag)
            record["magnitudes_withheld"] = True
            record["sign_convention"] = "predicted_weaker_dna_binding = FoldX dna_binding >= threshold"
            return record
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


def load_adjudication(adjudication_path: str | Path) -> dict:
    """Read a recorded adjudication (already validated by :func:`require_enabled`)."""

    record = json.loads(Path(adjudication_path).read_text(encoding="utf-8"))
    if not isinstance(record, dict):
        raise DnaAxisDisabledError("adjudication record must be a JSON object")
    return record


def flag_scope(record: Mapping[str, object]) -> FlagScope:
    """Validate the D2b reporting scope recorded with the adjudication."""

    scope = record.get("flag_scope")
    if not isinstance(scope, Mapping):
        raise DnaAxisDisabledError("a D2b adjudication must record its flag_scope")
    try:
        cutoff = float(scope["interface_cutoff_angstrom"])
        threshold = float(scope["flag_threshold_kcal_mol"])
        residues = frozenset(str(r) for r in scope["eligible_mutant_residues"])
        label = str(scope["label"])
    except (KeyError, TypeError, ValueError) as exc:
        raise DnaAxisDisabledError(f"incomplete D2b flag_scope: {exc}") from exc
    if not (math.isfinite(cutoff) and cutoff > 0 and math.isfinite(threshold)):
        raise DnaAxisDisabledError("D2b flag_scope cutoff/threshold must be finite")
    if not residues or not residues <= _AMINO_ACIDS or not label.strip():
        raise DnaAxisDisabledError("D2b flag_scope needs amino-acid residues and a label")
    return FlagScope(cutoff, threshold, residues, label)


def min_heavy_atom_distance_to_dna(
    view_pdb: str | Path,
    *,
    residue_number: str,
    mutated_chains: str,
    dna_chains: str,
) -> float | None:
    """Minimum heavy-atom distance (A) from the mutated residue, over every
    mutated copy, to any DNA heavy atom; ``None`` if the residue is absent."""

    residue_atoms: list[tuple[float, float, float]] = []
    dna_atoms: list[tuple[float, float, float]] = []
    for line in Path(view_pdb).read_text(encoding="utf-8", errors="replace").splitlines():
        if not line.startswith(("ATOM", "HETATM")) or len(line) < 54:
            continue
        element = line[76:78].strip() if len(line) >= 78 else ""
        if not element:
            element = re.sub(r"[^A-Za-z]", "", line[12:16])[:1]
        if element.upper() in {"H", "D"}:
            continue
        chain, resname = line[21], line[17:20].strip()
        try:
            xyz = (float(line[30:38]), float(line[38:46]), float(line[46:54]))
        except ValueError:
            continue
        number = f"{line[22:26].strip()}{line[26].strip()}"
        if chain in mutated_chains and number == residue_number:
            residue_atoms.append(xyz)
        elif chain in dna_chains and (line.startswith("ATOM") or resname in _DNA_RESIDUE_NAMES):
            dna_atoms.append(xyz)
    if not residue_atoms or not dna_atoms:
        return None
    return math.sqrt(min(
        (a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2
        for a in residue_atoms for b in dna_atoms
    ))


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
    scope = None
    pending_flag = None
    if decision == "D2b":
        scope = flag_scope(load_adjudication(adjudication_path))
        distance = min_heavy_atom_distance_to_dna(
            source, residue_number=spec.residue_number,
            mutated_chains=spec.mutated_chains, dna_chains=spec.dna_chains)
        if spec.mutant_residue not in scope.eligible_mutant_residues:
            status = "not_interpretable_substitution_class"
        elif distance is None or distance > scope.interface_cutoff_angstrom:
            status = "not_interpretable_distal"
        else:
            status = "flag"
        pending_flag = DirectionalFlag(
            status=status, predicted_weaker_dna_binding=None,
            interface_min_distance_angstrom=distance,
            interface_cutoff_angstrom=scope.interface_cutoff_angstrom,
            flag_threshold_kcal_mol=scope.flag_threshold_kcal_mol,
            eligible_mutant_residues=tuple(sorted(scope.eligible_mutant_residues)),
            label=scope.label)
        if status != "flag":
            # Outside the validated scope: FoldX is not run and nothing is emitted.
            return DnaBindingResult(
                variant_id=spec.variant_id, mode=mode.value, interpretation=interpretation,
                coordinate_state=spec.coordinate_state.value, mutation_code=spec.mutation_code,
                analyse_complex_chains=spec.analyse_complex_chains, replicates=(),
                companion_fold_ddg_replicates=(), adjudication_decision=decision,
                repair_reused=repaired_view_supplied, flag=pending_flag)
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
    if pending_flag is not None:
        from dataclasses import replace
        result = replace(result, flag=replace(
            pending_flag,
            predicted_weaker_dna_binding=result.dna_binding_ddg >= scope.flag_threshold_kcal_mol))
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
