"""Bounded protein-only FoldX execution for verified COMAVI analysis views."""

from __future__ import annotations

import hashlib
import json
import shutil
import statistics
import tempfile
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

from ..domain import (
    AnalysisAxis,
    EvaluationStatus,
    QualityStatus,
    StructuralAxisResult,
)
from ..domain.common import stable_identifier
from ..domain.provenance import BinaryProvenance, FileProvenance
from ..structures import analysis_view_manifest_sha256
from ..version import ENGINE_VERSION
from .command_runner import FoldXCommandCapture, run_foldx_command
from .errors import (
    FoldXExecutionError,
    FoldXExecutionOutputExistsError,
)
from .execution_models import (
    FoldXCommandRecord,
    FoldXCommandStatus,
    FoldXEnergyObservation,
    FoldXExecutionIssue,
    FoldXExecutionSeverity,
    FoldXProteinExecution,
    FoldXRunStatus,
)
from .execution_output import (
    load_foldx_execution_manifest,
    write_foldx_protein_execution,
)
from .execution_spec import (
    ResolvedProteinExecutionInputs,
    resolve_protein_execution_inputs,
)
from .models import FoldXDataFileProvenance, FoldXRotabaseStrategy
from .parsers import (
    parse_buildmodel_contract,
    parse_buildmodel_dif,
    parse_buildmodel_pdb_list,
    parse_interaction_record,
    parse_stability_energy,
)
from .runtime_bundle_io import (
    foldx_runtime_manifest_sha256,
    load_foldx_inspection,
)


@dataclass(frozen=True, slots=True)
class FoldXProteinRunOutcome:
    """Output location and summary for a new or resumed run."""

    output_directory: Path
    summary: dict[str, object]
    resumed: bool


@dataclass
class _RunState:
    commands: list[FoldXCommandRecord]
    observations: list[FoldXEnergyObservation]
    results: list[StructuralAxisResult]
    issues: list[FoldXExecutionIssue]
    file_artifacts: dict[str, Path]
    text_artifacts: dict[str, str]
    artifact_roles: dict[str, str]


def run_foldx_protein(
    *,
    prepared_view_directory: str | Path,
    runtime_directory: str | Path,
    binary: str | Path,
    specification_path: str | Path,
    output_directory: str | Path,
    rotabase: str | Path | None = None,
    timeout_seconds: float = 1800.0,
    output_limit_bytes: int = 5_000_000,
    overwrite: bool = False,
    resume: bool = False,
) -> FoldXProteinRunOutcome:
    """Run strict RepairPDB, BuildModel, Stability, and AnalyseComplex steps."""

    if overwrite and resume:
        raise FoldXExecutionError("--force and --resume are mutually exclusive")
    resolved = resolve_protein_execution_inputs(
        prepared_view_directory,
        specification_path,
    )
    runtime = load_foldx_inspection(runtime_directory)
    if not runtime.runtime_prerequisites_ready:
        raise FoldXExecutionError(
            "FoldX runtime metadata prerequisites are not satisfied"
        )
    executable = _verify_binary(binary, runtime.binary)
    runtime_manifest_sha = foldx_runtime_manifest_sha256(runtime_directory)
    view_manifest_sha = analysis_view_manifest_sha256(prepared_view_directory)
    rotabase_path, expected_rotabase = _resolve_rotabase_input(
        rotabase,
        runtime.rotabase_strategy,
        runtime.rotabase,
    )
    runtime_assets_ready = True
    fingerprint = _run_fingerprint(
        resolved,
        runtime_manifest_sha=runtime_manifest_sha,
        view_manifest_sha=view_manifest_sha,
        binary_sha256=runtime.binary.sha256,
        rotabase_strategy=runtime.rotabase_strategy.value,
        rotabase_sha256=(
            expected_rotabase.sha256 if expected_rotabase is not None else None
        ),
    )
    target = Path(output_directory)
    if target.exists() and resume:
        manifest = load_foldx_execution_manifest(target)
        if manifest.get("run_fingerprint") != fingerprint:
            raise FoldXExecutionOutputExistsError(
                "existing FoldX run has a different fingerprint; use --force "
                "only after reviewing the prior bundle"
            )
        summary = manifest.get("summary")
        if not isinstance(summary, dict) or summary.get("status") != "success":
            raise FoldXExecutionOutputExistsError(
                "--resume only reuses a verified successful bundle; use --force "
                "to retry a failed or partial run"
            )
        return FoldXProteinRunOutcome(
            output_directory=target,
            summary=summary,
            resumed=True,
        )
    if target.exists() and not overwrite:
        raise FoldXExecutionOutputExistsError(
            f"output directory already exists: {target}; use --resume or --force"
        )

    with tempfile.TemporaryDirectory(prefix="comavi-foldx-protein-") as tmp:
        work_root = Path(tmp)
        state = _RunState([], [], [], [], {}, {}, {})
        rotabase_provenance: FoldXDataFileProvenance | None = expected_rotabase
        repaired_path: Path | None = None
        mutant_paths: tuple[Path, ...] = ()
        wildtype_paths: tuple[Path, ...] = ()
        build_values: tuple[float, ...] = ()

        repair_dir = work_root / "repair"
        repair_dir.mkdir()
        input_pdb = repair_dir / "input_view.pdb"
        input_pdb.write_text(resolved.view.pdb_text or "", encoding="ascii")
        _install_rotabase(rotabase_path, repair_dir)
        repair_capture = _execute(
            state,
            executable,
            _repair_arguments(resolved, input_pdb.name, rotabase_path is not None),
            repair_dir,
            step_id="001_repair",
            command_name="RepairPDB",
            expected_outputs=("input_view_Repair.pdb",),
            timeout_seconds=timeout_seconds,
            output_limit_bytes=output_limit_bytes,
        )
        if repair_capture.record.status is FoldXCommandStatus.SUCCESS:
            candidate = repair_dir / "input_view_Repair.pdb"
            if candidate.is_file() and not candidate.is_symlink():
                repaired_path = candidate
                _add_file_artifact(
                    state,
                    "repaired_wildtype.pdb",
                    candidate,
                    "foldx_repaired_wildtype",
                )
            else:
                _invalidate_command(
                    state,
                    repair_capture.record.step_id,
                    "RepairPDB returned success but input_view_Repair.pdb was absent",
                )
        if repaired_path is None:
            _add_engine_issue(
                state,
                "repair_failed",
                "RepairPDB did not produce the required repaired structure; the "
                "original coordinates were not used as a fallback",
                step_id="001_repair",
            )
        if runtime.rotabase_strategy is FoldXRotabaseStrategy.FOLDX5_AUTO_GENERATED:
            generated = repair_dir / "rotabase.txt"
            if generated.is_file() and not generated.is_symlink():
                rotabase_path = generated
                rotabase_provenance = _data_file_provenance(
                    generated,
                    "foldx5_auto_generated_during_repair",
                )
            else:
                # FoldX 5 documents automatic rotabase generation, but builds may
                # use an embedded or ephemeral representation without leaving a
                # regular file in the working directory.  The exact executable
                # remains cryptographically bound to the run.  We continue with a
                # visible provenance limitation rather than silently claiming that
                # a separately hashable force-field file was observed.
                state.issues.append(
                    FoldXExecutionIssue(
                        severity=FoldXExecutionSeverity.INFO,
                        code="auto_rotabase_not_materialized",
                        message=(
                            "FoldX 5 completed RepairPDB without leaving a regular "
                            "rotabase.txt file in the isolated working directory. "
                            "Later commands will use FoldX 5 automatic rotabase "
                            "handling; provenance is bound to the executable hash "
                            "but no separate rotabase hash is available."
                        ),
                        step_id="001_repair",
                    )
                )

        if repaired_path is not None and runtime_assets_ready:
            build_values, mutant_paths, wildtype_paths = _run_build_model(
                state,
                resolved,
                executable,
                repaired_path,
                rotabase_path,
                work_root,
                timeout_seconds,
                output_limit_bytes,
            )
        if build_values and resolved.specification.folding_axis is not None:
            _append_success_result(
                state,
                resolved,
                axis=resolved.specification.folding_axis,
                metric_name="foldx_buildmodel_ddg",
                values=build_values,
            )
        elif resolved.specification.folding_axis is not None:
            _append_failure_result(
                state,
                resolved,
                axis=resolved.specification.folding_axis,
                metric_name="foldx_buildmodel_ddg",
                reason="BuildModel did not yield the required replicate energies",
            )

        if resolved.specification.run_stability_crosscheck:
            if repaired_path is not None and mutant_paths and wildtype_paths:
                stability_values = _run_stability_crosscheck(
                    state,
                    resolved,
                    executable,
                    wildtype_paths,
                    mutant_paths,
                    rotabase_path,
                    work_root,
                    timeout_seconds,
                    output_limit_bytes,
                )
            else:
                stability_values = ()
            if stability_values:
                _append_success_result(
                    state,
                    resolved,
                    axis=resolved.specification.folding_axis,
                    metric_name="foldx_stability_delta",
                    values=stability_values,
                )
            else:
                _append_failure_result(
                    state,
                    resolved,
                    axis=resolved.specification.folding_axis,
                    metric_name="foldx_stability_delta",
                    reason="Stability cross-check did not yield all replicate deltas",
                )

        for pair in resolved.partner_pairs:
            if repaired_path is not None and mutant_paths and wildtype_paths:
                binding_values = _run_binding_pair(
                    state,
                    resolved,
                    pair,
                    executable,
                    wildtype_paths,
                    mutant_paths,
                    rotabase_path,
                    work_root,
                    timeout_seconds,
                    output_limit_bytes,
                )
            else:
                binding_values = ()
            if binding_values:
                _append_success_result(
                    state,
                    resolved,
                    axis=AnalysisAxis.PROTEIN_PROTEIN_BINDING,
                    metric_name="foldx_analysecomplex_ddg",
                    values=binding_values,
                    partner_group_id=pair.partner_group_id,
                )
            else:
                _append_failure_result(
                    state,
                    resolved,
                    axis=AnalysisAxis.PROTEIN_PROTEIN_BINDING,
                    metric_name="foldx_analysecomplex_ddg",
                    reason=(
                        "AnalyseComplex did not yield all mutant-minus-wild-type "
                        "replicate deltas"
                    ),
                    partner_group_id=pair.partner_group_id,
                )

        expected_results = (
            int(resolved.specification.folding_axis is not None)
            + int(resolved.specification.run_stability_crosscheck)
            + len(resolved.partner_pairs)
        )
        if len(state.results) != expected_results:
            raise FoldXExecutionError(
                "internal result accounting error in protein-only FoldX execution"
            )
        status = _overall_status(state)
        artifacts = _build_artifact_provenance(state)
        execution = FoldXProteinExecution(
            run_id=stable_identifier("fxrun", fingerprint),
            run_fingerprint=fingerprint,
            status=status,
            specification=resolved.specification,
            resolved_mutation=resolved.mutation,
            view_id=resolved.view.prepared_view.analysis_view.view_id,
            view_manifest_sha256=view_manifest_sha,
            runtime_manifest_sha256=runtime_manifest_sha,
            binary=runtime.binary,
            rotabase=rotabase_provenance,
            rotabase_strategy=runtime.rotabase_strategy,
            commands=tuple(state.commands),
            observations=tuple(state.observations),
            results=tuple(state.results),
            artifacts=artifacts,
            issues=tuple(state.issues),
            runtime_scoring_smoke_tested_before_run=(
                runtime.scoring_smoke_tested
            ),
            runtime_execution_ready_before_run=runtime.execution_ready,
            scientifically_validated=False,
        )
        output = write_foldx_protein_execution(
            execution,
            target,
            file_artifacts=state.file_artifacts,
            text_artifacts=state.text_artifacts,
            overwrite=overwrite,
        )
        return FoldXProteinRunOutcome(
            output_directory=output,
            summary=execution.summary(),
            resumed=False,
        )


def _run_build_model(
    state: _RunState,
    resolved: ResolvedProteinExecutionInputs,
    executable: Path,
    repaired_path: Path,
    rotabase_path: Path | None,
    work_root: Path,
    timeout_seconds: float,
    output_limit_bytes: int,
) -> tuple[tuple[float, ...], tuple[Path, ...], tuple[Path, ...]]:
    build_dir = work_root / "build_model"
    build_dir.mkdir()
    local_pdb = build_dir / repaired_path.name
    shutil.copyfile(repaired_path, local_pdb)
    _install_rotabase(rotabase_path, build_dir)
    (build_dir / "individual_list.txt").write_text(
        resolved.mutation.mutation_code + ";\n",
        encoding="ascii",
    )
    capture = _execute(
        state,
        executable,
        _build_model_arguments(
            resolved,
            local_pdb.name,
            rotabase_path is not None,
        ),
        build_dir,
        step_id="002_build_model",
        command_name="BuildModel",
        expected_outputs=(f"Dif_{local_pdb.stem}.fxout",),
        timeout_seconds=timeout_seconds,
        output_limit_bytes=output_limit_bytes,
    )
    if capture.record.status is not FoldXCommandStatus.SUCCESS:
        _add_engine_issue(
            state,
            "buildmodel_failed",
            "BuildModel command failed or timed out",
            step_id=capture.record.step_id,
        )
        return (), (), ()
    dif = _find_unique(build_dir, "Dif_*.fxout", "BuildModel difference file")
    if dif is None:
        _invalidate_command(
            state,
            capture.record.step_id,
            "BuildModel returned success but no unique Dif_*.fxout was present",
        )
        return (), (), ()
    raw = _find_unique(build_dir, "Raw_*.fxout", "BuildModel raw file")
    pdb_list = _find_unique(
        build_dir,
        "PdbList_*.fxout",
        "BuildModel PDB list",
    )
    if raw is None or pdb_list is None:
        _invalidate_command(
            state,
            capture.record.step_id,
            "BuildModel returned success but its Raw and PdbList outputs were "
            "not both uniquely present",
        )
        return (), (), ()
    try:
        contract = parse_buildmodel_contract(
            dif,
            raw,
            pdb_list,
            expected_runs=resolved.specification.number_of_runs,
        )
        table = parse_buildmodel_dif(
            dif,
            expected_runs=resolved.specification.number_of_runs,
        )
    except FoldXExecutionError as exc:
        _invalidate_command(state, capture.record.step_id, str(exc))
        return (), (), ()
    mutants = _discover_mutant_pdbs(
        state,
        build_dir,
        local_pdb.stem,
        resolved.specification.number_of_runs,
    )
    if not mutants:
        _invalidate_command(
            state,
            capture.record.step_id,
            "BuildModel did not yield the exact expected number of mutant PDBs",
        )
        return (), (), ()
    wildtypes = _discover_matched_wt_pdbs(mutants)
    if not wildtypes:
        _invalidate_command(
            state,
            capture.record.step_id,
            "BuildModel did not yield matched WT_* replicate PDBs for every mutant replicate",
        )
        return (), (), ()
    _add_file_artifact(state, "buildmodel_dif.fxout", dif, "foldx_buildmodel_dif")
    _add_file_artifact(state, "buildmodel_raw.fxout", raw, "foldx_buildmodel_raw")
    _add_file_artifact(
        state,
        "buildmodel_pdb_list.fxout",
        pdb_list,
        "foldx_buildmodel_pdb_list",
    )
    _add_file_artifact(
        state,
        "individual_list.txt",
        build_dir / "individual_list.txt",
        "foldx_mutation_input",
    )
    average = _find_unique(
        build_dir,
        "Average_*.fxout",
        "BuildModel average file",
        required=False,
    )
    if average is not None:
        _add_file_artifact(
            state,
            "buildmodel_average.fxout",
            average,
            "foldx_buildmodel_average",
        )
    state.observations.append(
        FoldXEnergyObservation(
            metric_name="buildmodel_raw_contract_max_error",
            structure_role="output_validation",
            value=contract.maximum_raw_difference_error,
            units="kcal/mol",
            source_artifact="buildmodel_raw.fxout",
            replicate_index=None,
        )
    )
    for index, path in enumerate(mutants, start=1):
        _add_file_artifact(
            state,
            f"mutant_{index:03d}.pdb",
            path,
            "foldx_mutant_structure",
        )
    for index, path in enumerate(wildtypes, start=1):
        _add_file_artifact(
            state,
            f"wildtype_{index:03d}.pdb",
            path,
            "foldx_wildtype_replicate_structure",
        )
    for index, value in enumerate(table.values, start=1):
        state.observations.append(
            FoldXEnergyObservation(
                metric_name="buildmodel_ddg",
                structure_role="mutant_minus_wildtype",
                value=value,
                units="kcal/mol",
                source_artifact="buildmodel_dif.fxout",
                replicate_index=index,
            )
        )
    return table.values, mutants, wildtypes


def _run_stability_crosscheck(
    state: _RunState,
    resolved: ResolvedProteinExecutionInputs,
    executable: Path,
    wildtype_paths: tuple[Path, ...],
    mutant_paths: tuple[Path, ...],
    rotabase_path: Path | None,
    work_root: Path,
    timeout_seconds: float,
    output_limit_bytes: int,
) -> tuple[float, ...]:
    if len(wildtype_paths) != len(mutant_paths):
        return ()
    deltas: list[float] = []
    for index, (wt_pdb, mutant) in enumerate(
        zip(wildtype_paths, mutant_paths), start=1
    ):
        wt_step = 2 + (2 * index) - 1
        mut_step = 2 + (2 * index)
        wt_energy = _run_stability_one(
            state,
            resolved,
            executable,
            wt_pdb,
            rotabase_path,
            work_root / f"stability_wildtype_{index:03d}",
            step_id=f"{wt_step:03d}_stability_wildtype_{index:03d}",
            artifact_prefix=f"stability_wildtype_{index:03d}",
            structure_role="wildtype",
            replicate_index=index,
            timeout_seconds=timeout_seconds,
            output_limit_bytes=output_limit_bytes,
        )
        if wt_energy is None:
            return ()
        energy = _run_stability_one(
            state,
            resolved,
            executable,
            mutant,
            rotabase_path,
            work_root / f"stability_mutant_{index:03d}",
            step_id=f"{mut_step:03d}_stability_mutant_{index:03d}",
            artifact_prefix=f"stability_mutant_{index:03d}",
            structure_role="mutant",
            replicate_index=index,
            timeout_seconds=timeout_seconds,
            output_limit_bytes=output_limit_bytes,
        )
        if energy is None:
            return ()
        delta = energy - wt_energy
        deltas.append(delta)
        state.observations.append(
            FoldXEnergyObservation(
                metric_name="stability_delta",
                structure_role="mutant_minus_wildtype",
                value=delta,
                units="kcal/mol",
                source_artifact=f"stability_mutant_{index:03d}.fxout",
                replicate_index=index,
            )
        )
    return tuple(deltas)


def _run_stability_one(
    state: _RunState,
    resolved: ResolvedProteinExecutionInputs,
    executable: Path,
    source_pdb: Path,
    rotabase_path: Path | None,
    work_dir: Path,
    *,
    step_id: str,
    artifact_prefix: str,
    structure_role: str,
    replicate_index: int | None,
    timeout_seconds: float,
    output_limit_bytes: int,
) -> float | None:
    work_dir.mkdir()
    local = work_dir / source_pdb.name
    shutil.copyfile(source_pdb, local)
    _install_rotabase(rotabase_path, work_dir)
    capture = _execute(
        state,
        executable,
        _stability_arguments(
            resolved,
            local.name,
            rotabase_path is not None,
        ),
        work_dir,
        step_id=step_id,
        command_name="Stability",
        expected_outputs=(),
        timeout_seconds=timeout_seconds,
        output_limit_bytes=output_limit_bytes,
    )
    if capture.record.status is not FoldXCommandStatus.SUCCESS:
        _add_engine_issue(
            state,
            "stability_command_failed",
            f"Stability failed for {structure_role} structure",
            step_id=step_id,
        )
        return None
    output = _find_unique(work_dir, "*_ST.fxout", "Stability output")
    if output is None:
        _invalidate_command(
            state,
            step_id,
            "Stability returned success but no unique *_ST.fxout was present",
        )
        return None
    try:
        table = parse_stability_energy(output)
    except FoldXExecutionError as exc:
        _invalidate_command(state, step_id, str(exc))
        return None
    if table.legacy_fallback_used:
        state.issues.append(
            FoldXExecutionIssue(
                severity=FoldXExecutionSeverity.WARNING,
                code="stability_headerless_fallback",
                message=(
                    "Stability output lacked a recognized named energy column; "
                    "the documented legacy second-column convention was used"
                ),
                step_id=step_id,
                artifact_name=f"{artifact_prefix}.fxout",
            )
        )
    final_name = f"{artifact_prefix}.fxout"
    _add_file_artifact(state, final_name, output, "foldx_stability_output")
    value = table.values[0]
    state.observations.append(
        FoldXEnergyObservation(
            metric_name="stability_total_energy",
            structure_role=structure_role,
            value=value,
            units="kcal/mol",
            source_artifact=final_name,
            replicate_index=replicate_index,
        )
    )
    return value


def _run_binding_pair(
    state: _RunState,
    resolved: ResolvedProteinExecutionInputs,
    pair,
    executable: Path,
    wildtype_paths: tuple[Path, ...],
    mutant_paths: tuple[Path, ...],
    rotabase_path: Path | None,
    work_root: Path,
    timeout_seconds: float,
    output_limit_bytes: int,
) -> tuple[float, ...]:
    if len(wildtype_paths) != len(mutant_paths):
        return ()
    short = pair.partner_group_id[:16]
    deltas: list[float] = []
    for index, (wt_pdb, mutant) in enumerate(
        zip(wildtype_paths, mutant_paths), start=1
    ):
        wt_energy = _run_analyse_complex_one(
            state,
            resolved,
            executable,
            wt_pdb,
            pair.analyse_complex_chains,
            rotabase_path,
            work_root / f"binding_{short}_wildtype_{index:03d}",
            step_id=f"binding_{short}_wildtype_{index:03d}",
            artifact_prefix=f"binding_{short}_wildtype_{index:03d}",
            structure_role="wildtype",
            partner_group_id=pair.partner_group_id,
            replicate_index=index,
            timeout_seconds=timeout_seconds,
            output_limit_bytes=output_limit_bytes,
        )
        if wt_energy is None:
            return ()
        energy = _run_analyse_complex_one(
            state,
            resolved,
            executable,
            mutant,
            pair.analyse_complex_chains,
            rotabase_path,
            work_root / f"binding_{short}_mutant_{index:03d}",
            step_id=f"binding_{short}_mutant_{index:03d}",
            artifact_prefix=f"binding_{short}_mutant_{index:03d}",
            structure_role="mutant",
            partner_group_id=pair.partner_group_id,
            replicate_index=index,
            timeout_seconds=timeout_seconds,
            output_limit_bytes=output_limit_bytes,
        )
        if energy is None:
            return ()
        delta = energy - wt_energy
        deltas.append(delta)
        state.observations.append(
            FoldXEnergyObservation(
                metric_name="binding_ddg",
                structure_role="mutant_minus_wildtype",
                value=delta,
                units="kcal/mol",
                source_artifact=f"binding_{short}_mutant_{index:03d}.fxout",
                replicate_index=index,
                partner_group_id=pair.partner_group_id,
            )
        )
    return tuple(deltas)


def _run_analyse_complex_one(
    state: _RunState,
    resolved: ResolvedProteinExecutionInputs,
    executable: Path,
    source_pdb: Path,
    chain_pair: str,
    rotabase_path: Path | None,
    work_dir: Path,
    *,
    step_id: str,
    artifact_prefix: str,
    structure_role: str,
    partner_group_id: str,
    replicate_index: int | None,
    timeout_seconds: float,
    output_limit_bytes: int,
) -> float | None:
    work_dir.mkdir()
    local = work_dir / source_pdb.name
    shutil.copyfile(source_pdb, local)
    _install_rotabase(rotabase_path, work_dir)
    capture = _execute(
        state,
        executable,
        _analyse_complex_arguments(
            resolved,
            local.name,
            chain_pair,
            rotabase_path is not None,
        ),
        work_dir,
        step_id=step_id,
        command_name="AnalyseComplex",
        expected_outputs=(),
        timeout_seconds=timeout_seconds,
        output_limit_bytes=output_limit_bytes,
    )
    if capture.record.status is not FoldXCommandStatus.SUCCESS:
        _add_engine_issue(
            state,
            "analysecomplex_command_failed",
            f"AnalyseComplex failed for partner group {partner_group_id}",
            step_id=step_id,
        )
        return None
    output = _find_unique(
        work_dir,
        "Interaction_*_AC.fxout",
        "AnalyseComplex interaction output",
    )
    if output is None:
        _invalidate_command(
            state,
            step_id,
            "AnalyseComplex returned success but no unique Interaction_*_AC.fxout "
            "was present",
        )
        return None
    requested_groups = tuple(item.strip() for item in chain_pair.split(","))
    if len(requested_groups) != 2 or not all(requested_groups):
        _invalidate_command(
            state,
            step_id,
            f"invalid pairwise AnalyseComplex chain declaration: {chain_pair!r}",
        )
        return None
    try:
        record = parse_interaction_record(
            output,
            expected_groups=(requested_groups[0], requested_groups[1]),
        )
    except FoldXExecutionError as exc:
        _invalidate_command(state, step_id, str(exc))
        return None
    if record.legacy_fallback_used:
        state.issues.append(
            FoldXExecutionIssue(
                severity=FoldXExecutionSeverity.WARNING,
                code="analysecomplex_headerless_fallback",
                message=(
                    "AnalyseComplex output lacked a recognized Interaction Energy "
                    "column; the legacy second-column convention was used"
                ),
                step_id=step_id,
                artifact_name=f"{artifact_prefix}.fxout",
            )
        )
    final_name = f"{artifact_prefix}.fxout"
    _add_file_artifact(state, final_name, output, "foldx_analysecomplex_output")
    value = record.interaction_energy
    state.observations.append(
        FoldXEnergyObservation(
            metric_name="interaction_energy",
            structure_role=structure_role,
            value=value,
            units="kcal/mol",
            source_artifact=final_name,
            replicate_index=replicate_index,
            partner_group_id=partner_group_id,
        )
    )
    return value


def _execute(
    state: _RunState,
    executable: Path,
    arguments: tuple[str, ...],
    work_dir: Path,
    *,
    step_id: str,
    command_name: str,
    expected_outputs: tuple[str, ...],
    timeout_seconds: float,
    output_limit_bytes: int,
) -> FoldXCommandCapture:
    capture = run_foldx_command(
        executable,
        arguments,
        working_directory=work_dir,
        step_id=step_id,
        command_name=command_name,
        expected_outputs=expected_outputs,
        timeout_seconds=timeout_seconds,
        output_limit_bytes=output_limit_bytes,
    )
    state.commands.append(capture.record)
    stdout_name = f"log_{step_id}.stdout.txt"
    stderr_name = f"log_{step_id}.stderr.txt"
    state.text_artifacts[stdout_name] = capture.stdout_text
    state.text_artifacts[stderr_name] = capture.stderr_text
    state.artifact_roles[stdout_name] = "foldx_command_stdout"
    state.artifact_roles[stderr_name] = "foldx_command_stderr"
    return capture


def _repair_arguments(
    resolved: ResolvedProteinExecutionInputs,
    pdb_name: str,
    has_rotabase: bool,
) -> tuple[str, ...]:
    return (
        "--command=RepairPDB",
        f"--pdb={pdb_name}",
        "--output-dir=.",
        "--repair_Interface=ALL",
        *_common_arguments(resolved, has_rotabase),
    )


def _build_model_arguments(
    resolved: ResolvedProteinExecutionInputs,
    pdb_name: str,
    has_rotabase: bool,
) -> tuple[str, ...]:
    return (
        "--command=BuildModel",
        f"--pdb={pdb_name}",
        "--mutant-file=individual_list.txt",
        f"--numberOfRuns={resolved.specification.number_of_runs}",
        f"--moveNeighbours={int(resolved.specification.move_neighbours)}",
        "--out-pdb=1",
        "--output-dir=.",
        *_common_arguments(resolved, has_rotabase),
    )


def _stability_arguments(
    resolved: ResolvedProteinExecutionInputs,
    pdb_name: str,
    has_rotabase: bool,
) -> tuple[str, ...]:
    return (
        "--command=Stability",
        f"--pdb={pdb_name}",
        "--output-dir=.",
        *_common_arguments(resolved, has_rotabase),
    )


def _analyse_complex_arguments(
    resolved: ResolvedProteinExecutionInputs,
    pdb_name: str,
    chain_pair: str,
    has_rotabase: bool,
) -> tuple[str, ...]:
    return (
        "--command=AnalyseComplex",
        f"--pdb={pdb_name}",
        f"--analyseComplexChains={chain_pair}",
        "--output-dir=.",
        *_common_arguments(resolved, has_rotabase),
    )


def _common_arguments(
    resolved: ResolvedProteinExecutionInputs,
    has_rotabase: bool,
) -> tuple[str, ...]:
    spec = resolved.specification
    arguments = [
        f"--temperature={spec.temperature_kelvin:g}",
        f"--pH={spec.ph:g}",
        f"--ionStrength={spec.ionic_strength:g}",
        "--water=-IGNORE",
        "--screen=0",
        "--overwriteBatch=1",
    ]
    if has_rotabase:
        arguments.append("--rotabaseLocation=rotabase.txt")
    return tuple(arguments)


def _discover_mutant_pdbs(
    state: _RunState,
    build_dir: Path,
    structure_stem: str,
    expected_runs: int,
) -> tuple[Path, ...]:
    pdb_lists = sorted(build_dir.glob("PdbList_*.fxout"))
    names: tuple[str, ...] = ()
    if len(pdb_lists) == 1:
        try:
            names = parse_buildmodel_pdb_list(
                pdb_lists[0],
                expected_runs=expected_runs,
            )
        except FoldXExecutionError as exc:
            state.issues.append(
                FoldXExecutionIssue(
                    severity=FoldXExecutionSeverity.WARNING,
                    code="buildmodel_pdblist_unusable",
                    message=str(exc),
                    artifact_name=pdb_lists[0].name,
                )
            )
    elif len(pdb_lists) > 1:
        state.issues.append(
            FoldXExecutionIssue(
                severity=FoldXExecutionSeverity.WARNING,
                code="multiple_buildmodel_pdblists",
                message="multiple PdbList outputs were present; naming fallback used",
            )
        )
    if names:
        paths = tuple(build_dir / name for name in names)
    else:
        paths = tuple(
            sorted(
                path
                for path in build_dir.glob(f"{structure_stem}_1*.pdb")
                if not path.name.upper().startswith("WT_")
            )
        )
        state.issues.append(
            FoldXExecutionIssue(
                severity=FoldXExecutionSeverity.INFO,
                code="buildmodel_mutants_resolved_by_naming",
                message=(
                    "mutant PDBs were resolved using the FoldX 5.1 "
                    "<structure>_1[_replicate].pdb naming convention"
                ),
            )
        )
    valid = tuple(
        path for path in paths if path.is_file() and not path.is_symlink()
    )
    if len(valid) != expected_runs or len({path.name for path in valid}) != expected_runs:
        return ()
    return valid


def _discover_matched_wt_pdbs(mutants: tuple[Path, ...]) -> tuple[Path, ...]:
    """Resolve the BuildModel-matched WT_<mutant> PDB for every mutant replicate."""
    matched: list[Path] = []
    for mutant in mutants:
        wt_path = mutant.parent / f"WT_{mutant.name}"
        if not wt_path.is_file() or wt_path.is_symlink():
            return ()
        matched.append(wt_path)
    return tuple(matched)


def _append_success_result(
    state: _RunState,
    resolved: ResolvedProteinExecutionInputs,
    *,
    axis,
    metric_name: str,
    values: tuple[float, ...],
    partner_group_id: str | None = None,
) -> None:
    mean_value = statistics.mean(values)
    dispersion = statistics.stdev(values) if len(values) > 1 else 0.0
    state.results.append(
        StructuralAxisResult(
            variant_id=resolved.specification.variant_id,
            system_id=resolved.specification.system_id,
            view_id=resolved.view.prepared_view.analysis_view.view_id,
            component_id=resolved.mutation.assembly_component_id,
            axis=axis,
            metric_name=metric_name,
            status=EvaluationStatus.SUCCESS,
            quality_status=QualityStatus.PASS,
            value=mean_value,
            units="kcal/mol",
            partner_group_id=partner_group_id,
            replicate_count=len(values),
            dispersion=dispersion,
        )
    )


def _append_failure_result(
    state: _RunState,
    resolved: ResolvedProteinExecutionInputs,
    *,
    axis,
    metric_name: str,
    reason: str,
    partner_group_id: str | None = None,
) -> None:
    state.results.append(
        StructuralAxisResult(
            variant_id=resolved.specification.variant_id,
            system_id=resolved.specification.system_id,
            view_id=resolved.view.prepared_view.analysis_view.view_id,
            component_id=resolved.mutation.assembly_component_id,
            axis=axis,
            metric_name=metric_name,
            status=EvaluationStatus.ENGINE_ERROR,
            quality_status=QualityStatus.PASS,
            failure_reason=reason,
            partner_group_id=partner_group_id,
        )
    )
    _add_engine_issue(
        state,
        f"{metric_name}_failed",
        reason,
    )


def _invalidate_command(state: _RunState, step_id: str, message: str) -> None:
    for index, command in enumerate(state.commands):
        if command.step_id == step_id:
            state.commands[index] = replace(
                command,
                status=FoldXCommandStatus.OUTPUT_INVALID,
            )
            break
    _add_engine_issue(
        state,
        "foldx_output_invalid",
        message,
        step_id=step_id,
    )


def _add_engine_issue(
    state: _RunState,
    code: str,
    message: str,
    *,
    step_id: str | None = None,
) -> None:
    state.issues.append(
        FoldXExecutionIssue(
            severity=FoldXExecutionSeverity.ERROR,
            code=code,
            message=message,
            step_id=step_id,
        )
    )


def _overall_status(state: _RunState) -> FoldXRunStatus:
    successes = sum(item.status is EvaluationStatus.SUCCESS for item in state.results)
    errors = any(
        item.severity is FoldXExecutionSeverity.ERROR for item in state.issues
    )
    if successes == len(state.results) and state.results and not errors:
        return FoldXRunStatus.SUCCESS
    if successes:
        return FoldXRunStatus.PARTIAL_SUCCESS
    return FoldXRunStatus.ENGINE_ERROR


def _add_file_artifact(
    state: _RunState,
    final_name: str,
    source: Path,
    role: str,
) -> None:
    if final_name in state.file_artifacts or final_name in state.text_artifacts:
        raise FoldXExecutionError(f"duplicate execution artifact name: {final_name}")
    state.file_artifacts[final_name] = source
    state.artifact_roles[final_name] = role


def _build_artifact_provenance(state: _RunState) -> tuple[FileProvenance, ...]:
    records: list[FileProvenance] = []
    for name, path in sorted(state.file_artifacts.items()):
        records.append(
            FileProvenance(
                role=state.artifact_roles[name],
                relative_path=name,
                sha256=_sha256_file(path),
                size_bytes=path.stat().st_size,
            )
        )
    for name, text in sorted(state.text_artifacts.items()):
        data = text.encode("utf-8")
        records.append(
            FileProvenance(
                role=state.artifact_roles[name],
                relative_path=name,
                sha256=hashlib.sha256(data).hexdigest(),
                size_bytes=len(data),
            )
        )
    return tuple(records)


def _find_unique(
    directory: Path,
    pattern: str,
    label: str,
    *,
    required: bool = True,
) -> Path | None:
    candidates = sorted(
        path
        for path in directory.glob(pattern)
        if path.is_file() and not path.is_symlink()
    )
    if len(candidates) == 1:
        return candidates[0]
    if not candidates and not required:
        return None
    return None


def _install_rotabase(source: Path | None, directory: Path) -> None:
    if source is None:
        return
    target = directory / "rotabase.txt"
    if source.resolve() == target.resolve():
        return
    shutil.copyfile(source, target)


def _verify_binary(
    binary: str | Path,
    expected: BinaryProvenance,
) -> Path:
    path = Path(binary).expanduser().resolve()
    if not path.is_file() or path.is_symlink():
        raise FoldXExecutionError(f"FoldX executable is missing or unsafe: {path}")
    observed_sha = _sha256_file(path)
    if observed_sha != expected.sha256 or path.stat().st_size != expected.size_bytes:
        raise FoldXExecutionError(
            "FoldX executable does not match the verified runtime inspection"
        )
    return path


def _resolve_rotabase_input(
    rotabase: str | Path | None,
    strategy: FoldXRotabaseStrategy,
    expected: FoldXDataFileProvenance | None,
) -> tuple[Path | None, FoldXDataFileProvenance | None]:
    if strategy is FoldXRotabaseStrategy.EXTERNAL_VERIFIED:
        if rotabase is None or expected is None:
            raise FoldXExecutionError(
                "verified external rotabase strategy requires --rotabase"
            )
        path = Path(rotabase).expanduser().resolve()
        if not path.is_file() or path.is_symlink():
            raise FoldXExecutionError(f"rotabase is missing or unsafe: {path}")
        observed = _data_file_provenance(path, expected.discovery_method)
        if observed.sha256 != expected.sha256 or observed.size_bytes != expected.size_bytes:
            raise FoldXExecutionError(
                "rotabase does not match the verified runtime inspection"
            )
        return path, expected
    if strategy is FoldXRotabaseStrategy.FOLDX5_AUTO_GENERATED:
        if rotabase is not None:
            raise FoldXExecutionError(
                "runtime inspection selected FoldX 5 auto-generation; do not "
                "supply a different rotabase without reinspecting the runtime"
            )
        return None, None
    raise FoldXExecutionError("FoldX rotabase strategy is unresolved")


def _data_file_provenance(
    path: Path,
    discovery_method: str,
) -> FoldXDataFileProvenance:
    return FoldXDataFileProvenance(
        file_name=path.name,
        sha256=_sha256_file(path),
        size_bytes=path.stat().st_size,
        discovery_method=discovery_method,
    )


def _run_fingerprint(
    resolved: ResolvedProteinExecutionInputs,
    *,
    runtime_manifest_sha: str,
    view_manifest_sha: str,
    binary_sha256: str,
    rotabase_strategy: str,
    rotabase_sha256: str | None,
) -> str:
    payload = {
        "engine_version": ENGINE_VERSION,
        "view_manifest_sha256": view_manifest_sha,
        "runtime_manifest_sha256": runtime_manifest_sha,
        "binary_sha256": binary_sha256,
        "rotabase_strategy": rotabase_strategy,
        "rotabase_sha256": rotabase_sha256,
        "specification": resolved.specification.to_record(),
        "mutation": resolved.mutation.to_record(),
        "partner_pairs": [item.to_record() for item in resolved.partner_pairs],
    }
    encoded = json.dumps(
        payload,
        sort_keys=True,
        separators=(",", ":"),
    ).encode("utf-8")
    return hashlib.sha256(encoded).hexdigest()


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()
