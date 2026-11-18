"""Map reviewed structure components to explicit protein reference sequences.

The mapping stage is intentionally independent of FoldX.  It consumes a
verified PR-03 inspection bundle, a user-supplied protein FASTA, and an explicit
component-to-reference assignment table.  It never infers an isoform from a
gene symbol and never assumes that a uniform residue-number offset is valid.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import re
from collections.abc import Iterator
from dataclasses import dataclass
from pathlib import Path
from typing import TextIO

import Bio
from Bio import Align, SeqIO

from ..domain import (
    MappingMethod,
    MappingStatus,
    PolymerType,
    ResidueAddress,
    SequenceAccession,
)
from ..domain.enums import SequenceMappingStatus
from .bundle_io import inspection_manifest_sha256, load_structure_inspection
from .errors import ReferenceMappingError
from .mapping_models import (
    ComponentReferenceAssignment,
    ComponentSequenceMapping,
    MappingIssue,
    ReferenceMappingBundle,
    ReferenceSequence,
    ResidueSequenceMapping,
)
from .models import (
    InspectedComponent,
    ObservedResidue,
    StructureInspectionBundle,
    StructureIssueSeverity,
)

_SCORING_SCHEME = (
    "pairwise_global_v1:match=2,mismatch=-3,open_gap=-10,"
    "extend_gap=-0.5,free_reference_terminal_flanks=true"
)
_MIN_PASS_IDENTITY = 0.98
_MIN_PASS_STRUCTURE_COVERAGE = 0.95
_MIN_REVIEW_IDENTITY = 0.90
_MIN_REVIEW_STRUCTURE_COVERAGE = 0.80
_CANONICAL_AA = frozenset("ACDEFGHIKLMNPQRSTVWY")
_REQUIRED_ASSIGNMENT_COLUMNS = frozenset(
    {"component_id", "reference_id", "accession"}
)


@dataclass(frozen=True, slots=True)
class _FastaRecord:
    record_id: str
    sequence: str
    description: str
    source_name: str
    source_sha256: str
    header_accession: SequenceAccession | None



def map_structure_references(
    inspection_directory: str | Path,
    *,
    reference_fasta: str | Path,
    assignments_csv: str | Path,
) -> ReferenceMappingBundle:
    """Map explicitly assigned protein components to reference sequences."""

    inspection_root = Path(inspection_directory)
    inspection = load_structure_inspection(inspection_root)
    fasta_path = Path(reference_fasta)
    assignment_path = Path(assignments_csv)
    references_by_record, fasta_issues = _load_reference_fasta(fasta_path)
    assignments = _load_assignments(assignment_path)

    issues: list[MappingIssue] = list(fasta_issues)
    components_by_id = {
        item.component.component_id: item for item in inspection.components
    }
    observed_by_component: dict[str, list[ObservedResidue]] = {}
    for residue in inspection.residues:
        observed_by_component.setdefault(residue.component_id, []).append(residue)

    selected_references: dict[str, ReferenceSequence] = {}
    component_mappings: list[ComponentSequenceMapping] = []
    residue_mappings: list[ResidueSequenceMapping] = []

    for assignment in assignments:
        component = components_by_id.get(assignment.component_id)
        fasta_record = references_by_record.get(assignment.reference_record_id)
        if component is None:
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="unknown_component_assignment",
                    message=(
                        f"component {assignment.component_id} is absent from the "
                        "verified structure inspection"
                    ),
                    component_id=assignment.component_id,
                    reference_record_id=assignment.reference_record_id,
                )
            )
            continue
        if fasta_record is None:
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="unknown_reference_record",
                    message=(
                        f"reference FASTA has no record named "
                        f"{assignment.reference_record_id!r}"
                    ),
                    component_id=assignment.component_id,
                    reference_record_id=assignment.reference_record_id,
                )
            )
            continue
        reference = ReferenceSequence(
            record_id=fasta_record.record_id,
            accession=assignment.accession,
            sequence=fasta_record.sequence,
            source_name=fasta_record.source_name,
            source_sha256=fasta_record.source_sha256,
            coordinate_start=assignment.reference_start,
            gene=assignment.gene,
            description=fasta_record.description,
        )
        existing_reference = selected_references.get(reference.record_id)
        if (
            existing_reference is not None
            and existing_reference.reference_sequence_id
            != reference.reference_sequence_id
        ):
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="conflicting_reference_record_assignments",
                    message=(
                        f"FASTA record {reference.record_id!r} is assigned to more "
                        "than one accession or gene identity"
                    ),
                    component_id=assignment.component_id,
                    reference_record_id=assignment.reference_record_id,
                )
            )
            continue
        selected_references[reference.record_id] = reference
        if component.component.polymer_type is not PolymerType.PROTEIN:
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="nonprotein_component_assignment",
                    message=(
                        f"component {assignment.component_id} is "
                        f"{component.component.polymer_type.value}, not protein"
                    ),
                    component_id=assignment.component_id,
                    reference_record_id=assignment.reference_record_id,
                )
            )
            continue
        if component.in_selected_assembly is False:
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="component_outside_selected_assembly",
                    message=(
                        "the assigned component is not part of the selected "
                        "biological assembly"
                    ),
                    component_id=assignment.component_id,
                    reference_record_id=assignment.reference_record_id,
                )
            )
        _compare_declared_identity(
            component, assignment, reference, fasta_record, issues
        )
        if component.polymer_sequence is None:
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="component_sequence_unavailable",
                    message=(
                        "the mmCIF source provides no canonical polymer sequence "
                        "for this protein component"
                    ),
                    component_id=assignment.component_id,
                    reference_record_id=assignment.reference_record_id,
                )
            )
            continue

        component_mapping, index_map, mapping_issues = _align_component(
            inspection,
            component,
            reference,
        )
        component_mappings.append(component_mapping)
        issues.extend(mapping_issues)
        mapped_residues, residue_issues = _map_observed_residues(
            inspection=inspection,
            component=component,
            reference=reference,
            assignment=assignment,
            component_mapping=component_mapping,
            structure_to_reference=index_map,
            observed_residues=observed_by_component.get(
                assignment.component_id, []
            ),
        )
        residue_mappings.extend(mapped_residues)
        issues.extend(residue_issues)

    extra_reference_ids = sorted(
        set(references_by_record) - {item.reference_record_id for item in assignments}
    )
    if extra_reference_ids:
        issues.append(
            MappingIssue(
                severity=StructureIssueSeverity.INFO,
                code="unused_reference_records",
                message=(
                    "reference FASTA contains records not selected by the assignment "
                    "table: "
                    + ", ".join(extra_reference_ids)
                ),
            )
        )

    return ReferenceMappingBundle(
        structure_id=inspection.structure_source.structure_id,
        source_inspection_manifest_sha256=inspection_manifest_sha256(
            inspection_root
        ),
        source_inspection_name=inspection_root.name,
        reference_fasta_name=fasta_path.name,
        reference_fasta_sha256=_sha256_file(fasta_path),
        assignment_name=assignment_path.name,
        assignment_sha256=_sha256_file(assignment_path),
        references=tuple(
            selected_references[key] for key in sorted(selected_references)
        ),
        assignments=assignments,
        component_mappings=tuple(component_mappings),
        residue_mappings=tuple(residue_mappings),
        issues=tuple(issues),
        aligner_name="Bio.Align.PairwiseAligner",
        aligner_version=Bio.__version__,
        scoring_scheme=_SCORING_SCHEME,
    )


def _load_reference_fasta(
    path: Path,
) -> tuple[dict[str, _FastaRecord], list[MappingIssue]]:
    if not path.is_file() or path.is_symlink():
        raise ReferenceMappingError(f"reference FASTA is missing or unsafe: {path}")
    sha256 = _sha256_file(path)
    issues: list[MappingIssue] = []
    records: dict[str, _FastaRecord] = {}
    try:
        with _open_text(path) as handle:
            parsed = list(SeqIO.parse(handle, "fasta"))
    except (OSError, ValueError) as exc:
        raise ReferenceMappingError(f"could not parse FASTA {path.name}: {exc}") from exc
    if not parsed:
        raise ReferenceMappingError(f"reference FASTA contains no records: {path}")
    for record in parsed:
        record_id = record.id.strip()
        if not record_id:
            raise ReferenceMappingError("reference FASTA contains a blank record ID")
        if record_id in records:
            raise ReferenceMappingError(
                f"reference FASTA record ID is duplicated: {record_id}"
            )
        sequence = "".join(str(record.seq).split()).upper()
        invalid = sorted(set(sequence) - frozenset("ACDEFGHIKLMNPQRSTVWYUBZOJX"))
        if not sequence:
            raise ReferenceMappingError(
                f"reference FASTA record {record_id!r} has an empty sequence"
            )
        if invalid:
            raise ReferenceMappingError(
                f"reference FASTA record {record_id!r} contains unsupported "
                "amino-acid codes: " + ", ".join(invalid)
            )
        header_accession = _header_accession(record_id)
        records[record_id] = _FastaRecord(
            record_id=record_id,
            sequence=sequence,
            description=record.description,
            source_name=path.name,
            source_sha256=sha256,
            header_accession=header_accession,
        )
        if any(residue not in _CANONICAL_AA for residue in sequence):
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.WARNING,
                    code="ambiguous_reference_residues",
                    message=(
                        f"reference record {record_id!r} contains noncanonical "
                        "amino-acid codes; those positions cannot confirm wild-type "
                        "residue identity"
                    ),
                    reference_record_id=record_id,
                )
            )
    return records, issues


def _load_assignments(path: Path) -> tuple[ComponentReferenceAssignment, ...]:
    if not path.is_file() or path.is_symlink():
        raise ReferenceMappingError(
            f"component reference assignment file is missing or unsafe: {path}"
        )
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle)
            if reader.fieldnames is None:
                raise ReferenceMappingError("assignment CSV has no header")
            normalized = {name.strip().lower() for name in reader.fieldnames}
            missing = sorted(_REQUIRED_ASSIGNMENT_COLUMNS - normalized)
            if missing:
                raise ReferenceMappingError(
                    "assignment CSV is missing required columns: "
                    + ", ".join(missing)
                )
            rows = list(reader)
    except OSError as exc:
        raise ReferenceMappingError(
            f"could not read assignment CSV: {path}"
        ) from exc
    if not rows:
        raise ReferenceMappingError("assignment CSV contains no data rows")

    assignments: list[ComponentReferenceAssignment] = []
    seen_components: set[str] = set()
    for row_number, raw in enumerate(rows, start=2):
        row = {
            (key or "").strip().lower(): (value or "").strip()
            for key, value in raw.items()
        }
        component_id = row.get("component_id", "")
        reference_id = row.get("reference_id", "")
        accession = row.get("accession", "")
        reference_start_text = row.get("reference_start", "")
        if not component_id or not reference_id or not accession:
            raise ReferenceMappingError(
                f"assignment row {row_number} has a blank required field"
            )
        if component_id in seen_components:
            raise ReferenceMappingError(
                f"assignment row {row_number} duplicates component {component_id}"
            )
        seen_components.add(component_id)
        try:
            reference_start = (
                int(reference_start_text) if reference_start_text else 1
            )
        except ValueError as exc:
            raise ReferenceMappingError(
                f"assignment row {row_number} has a non-integer reference_start"
            ) from exc
        if reference_start <= 0:
            raise ReferenceMappingError(
                f"assignment row {row_number} has a non-positive reference_start"
            )
        assignments.append(
            ComponentReferenceAssignment(
                component_id=component_id,
                reference_record_id=reference_id,
                accession=SequenceAccession(accession),
                reference_start=reference_start,
                gene=row.get("gene") or None,
                notes=row.get("notes") or None,
            )
        )
    return tuple(assignments)


def _compare_declared_identity(
    component: InspectedComponent,
    assignment: ComponentReferenceAssignment,
    reference: ReferenceSequence,
    fasta_record: _FastaRecord,
    issues: list[MappingIssue],
) -> None:
    if (
        fasta_record.header_accession is not None
        and fasta_record.header_accession.accession
        != assignment.accession.accession
    ):
        issues.append(
            MappingIssue(
                severity=StructureIssueSeverity.ERROR,
                code="fasta_assignment_accession_mismatch",
                message=(
                    f"FASTA header for {reference.record_id!r} declares accession "
                    f"{fasta_record.header_accession.display}, but the assignment "
                    f"declares {assignment.accession.display}"
                ),
                component_id=assignment.component_id,
                reference_record_id=assignment.reference_record_id,
            )
        )
    component_accession = component.component.sequence_accession
    if component_accession is not None:
        if component_accession.accession != assignment.accession.accession:
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="component_accession_mismatch",
                    message=(
                        f"mmCIF component accession {component_accession.display} "
                        f"does not match assigned accession "
                        f"{assignment.accession.display}"
                    ),
                    component_id=assignment.component_id,
                    reference_record_id=assignment.reference_record_id,
                )
            )
        elif (
            component_accession.version is not None
            and assignment.accession.version is not None
            and component_accession.version != assignment.accession.version
        ):
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.WARNING,
                    code="component_accession_version_mismatch",
                    message=(
                        f"mmCIF component accession {component_accession.display} and "
                        f"assigned accession {assignment.accession.display} have "
                        "different versions"
                    ),
                    component_id=assignment.component_id,
                    reference_record_id=assignment.reference_record_id,
                )
            )
    component_gene = component.component.gene
    if (
        assignment.gene is not None
        and component_gene is not None
        and assignment.gene != component_gene
    ):
        issues.append(
            MappingIssue(
                severity=StructureIssueSeverity.WARNING,
                code="component_gene_mismatch",
                message=(
                    f"mmCIF component gene {component_gene} differs from assigned "
                    f"gene {assignment.gene}"
                ),
                component_id=assignment.component_id,
                reference_record_id=assignment.reference_record_id,
            )
        )


def _align_component(
    inspection: StructureInspectionBundle,
    component: InspectedComponent,
    reference: ReferenceSequence,
) -> tuple[ComponentSequenceMapping, dict[int, int], list[MappingIssue]]:
    structure_sequence = component.polymer_sequence or ""
    reference_sequence = reference.sequence
    issues: list[MappingIssue] = []

    exact_offsets = _all_occurrences(reference_sequence, structure_sequence)
    if len(exact_offsets) == 1:
        start = exact_offsets[0]
        index_map = {
            structure_index: start + structure_index
            for structure_index in range(len(structure_sequence))
        }
        canonical = all(
            residue in _CANONICAL_AA for residue in structure_sequence
        )
        status = (
            SequenceMappingStatus.EXACT
            if canonical
            else SequenceMappingStatus.REVIEW_REQUIRED
        )
        if not canonical:
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.WARNING,
                    code="ambiguous_component_sequence_residues",
                    message=(
                        "the component sequence is uniquely placed but contains "
                        "noncanonical amino-acid codes that cannot confirm "
                        "wild-type residue identity"
                    ),
                    component_id=component.component.component_id,
                    reference_record_id=reference.record_id,
                )
            )
        mapping = _component_mapping_record(
            inspection=inspection,
            component=component,
            reference=reference,
            method=MappingMethod.EXACT_SEQUENCE,
            status=status,
            alignment_score=float(2 * len(structure_sequence)),
            index_map=index_map,
            alignment_ambiguous=False,
            notes=(
                f"structure sequence is a unique exact substring beginning at "
                f"canonical reference position "
                f"{reference.coordinate_start + start}",
            ),
        )
        return mapping, index_map, issues
    if len(exact_offsets) > 1:
        mapping = _component_mapping_record(
            inspection=inspection,
            component=component,
            reference=reference,
            method=MappingMethod.EXACT_SEQUENCE,
            status=SequenceMappingStatus.AMBIGUOUS,
            alignment_score=float(2 * len(structure_sequence)),
            index_map={},
            alignment_ambiguous=True,
            notes=(
                "the complete structure sequence occurs at multiple reference "
                "locations",
            ),
        )
        issues.append(
            MappingIssue(
                severity=StructureIssueSeverity.ERROR,
                code="ambiguous_exact_sequence_placement",
                message=(
                    "the component sequence occurs more than once in the assigned "
                    f"reference at canonical starts "
                    + ", ".join(
                        str(reference.coordinate_start + value)
                        for value in exact_offsets
                    )
                ),
                component_id=component.component.component_id,
                reference_record_id=reference.record_id,
            )
        )
        return mapping, {}, issues

    aligner = _build_aligner()
    alignments = aligner.align(reference_sequence, structure_sequence)
    iterator: Iterator = iter(alignments)
    try:
        first = next(iterator)
    except StopIteration as exc:  # pragma: no cover - defensive Bio invariant
        raise ReferenceMappingError("sequence aligner returned no alignment") from exc
    first_map = _alignment_index_map(first)
    ambiguous, optimal_alignment_count, tie_scan_capped = (
        _scan_optimal_alignment_ties(iterator, first, first_map)
    )

    if ambiguous:
        status = SequenceMappingStatus.AMBIGUOUS
        index_map: dict[int, int] = {}
        issues.append(
            MappingIssue(
                severity=StructureIssueSeverity.ERROR,
                code="ambiguous_sequence_alignment",
                message=(
                    "multiple equally scoring alignments do not establish one "
                    "unique residue map; no placement was selected "
                    f"(examined {optimal_alignment_count} optimal alignments"
                    + (", scan cap reached)" if tie_scan_capped else ")")
                ),
                component_id=component.component.component_id,
                reference_record_id=reference.record_id,
            )
        )
    else:
        index_map = first_map
        identity, structure_coverage, _ = _mapping_metrics(
            structure_sequence,
            reference_sequence,
            index_map,
        )
        if (
            identity >= _MIN_PASS_IDENTITY
            and structure_coverage >= _MIN_PASS_STRUCTURE_COVERAGE
        ):
            status = SequenceMappingStatus.ALIGNED
        elif (
            identity >= _MIN_REVIEW_IDENTITY
            and structure_coverage >= _MIN_REVIEW_STRUCTURE_COVERAGE
        ):
            status = SequenceMappingStatus.REVIEW_REQUIRED
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.WARNING,
                    code="sequence_mapping_requires_review",
                    message=(
                        f"component/reference alignment identity={identity:.3f}, "
                        f"structure coverage={structure_coverage:.3f}; review "
                        "mismatches and terminal extensions before modeling"
                    ),
                    component_id=component.component.component_id,
                    reference_record_id=reference.record_id,
                )
            )
        else:
            status = SequenceMappingStatus.FAILED
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="sequence_mapping_below_threshold",
                    message=(
                        f"component/reference alignment identity={identity:.3f}, "
                        f"structure coverage={structure_coverage:.3f}; mapping is "
                        "not reliable enough for residue-level modeling"
                    ),
                    component_id=component.component.component_id,
                    reference_record_id=reference.record_id,
                )
            )

    mapping = _component_mapping_record(
        inspection=inspection,
        component=component,
        reference=reference,
        method=MappingMethod.SEQUENCE_ALIGNMENT,
        status=status,
        alignment_score=float(first.score),
        index_map=index_map,
        alignment_ambiguous=ambiguous,
        notes=(),
    )
    if mapping.mismatch_positions:
        issues.append(
            MappingIssue(
                severity=StructureIssueSeverity.WARNING,
                code="component_reference_sequence_mismatches",
                message=(
                    f"alignment contains {mapping.mismatch_positions} nonidentical "
                    "mapped position(s)"
                ),
                component_id=component.component.component_id,
                reference_record_id=reference.record_id,
            )
        )
    return mapping, index_map, issues


def _component_mapping_record(
    *,
    inspection: StructureInspectionBundle,
    component: InspectedComponent,
    reference: ReferenceSequence,
    method: MappingMethod,
    status: SequenceMappingStatus,
    alignment_score: float,
    index_map: dict[int, int],
    alignment_ambiguous: bool,
    notes: tuple[str, ...],
) -> ComponentSequenceMapping:
    structure_sequence = component.polymer_sequence or ""
    identity, structure_coverage, reference_coverage = _mapping_metrics(
        structure_sequence,
        reference.sequence,
        index_map,
    )
    mapped = len(index_map)
    identical = sum(
        structure_sequence[s_index] == reference.sequence[r_index]
        and structure_sequence[s_index] in _CANONICAL_AA
        for s_index, r_index in index_map.items()
    )
    mismatches = mapped - identical
    return ComponentSequenceMapping(
        structure_id=inspection.structure_source.structure_id,
        component_id=component.component.component_id,
        reference_sequence_id=reference.reference_sequence_id,
        method=method,
        status=status,
        alignment_score=alignment_score,
        structure_sequence_length=len(structure_sequence),
        reference_sequence_length=len(reference.sequence),
        mapped_structure_positions=mapped,
        identical_positions=identical,
        mismatch_positions=mismatches,
        unaligned_structure_positions=len(structure_sequence) - mapped,
        structure_coverage=structure_coverage,
        reference_coverage=reference_coverage,
        sequence_identity=identity,
        alignment_ambiguous=alignment_ambiguous,
        scoring_scheme=_SCORING_SCHEME,
        notes=notes,
    )


def _map_observed_residues(
    *,
    inspection: StructureInspectionBundle,
    component: InspectedComponent,
    reference: ReferenceSequence,
    assignment: ComponentReferenceAssignment,
    component_mapping: ComponentSequenceMapping,
    structure_to_reference: dict[int, int],
    observed_residues: list[ObservedResidue],
) -> tuple[list[ResidueSequenceMapping], list[MappingIssue]]:
    structure_sequence = component.polymer_sequence or ""
    mappings: list[ResidueSequenceMapping] = []
    issues: list[MappingIssue] = []
    for observed in sorted(
        observed_residues,
        key=lambda item: (
            item.label_seq_id is None,
            item.label_seq_id or 0,
            item.author_seq_id or 0,
            item.insertion_code or "",
        ),
    ):
        structure_index = (
            observed.label_seq_id - 1 if observed.label_seq_id is not None else None
        )
        reference_index = (
            structure_to_reference.get(structure_index)
            if structure_index is not None
            else None
        )
        polymer_aa = (
            structure_sequence[structure_index]
            if structure_index is not None
            and 0 <= structure_index < len(structure_sequence)
            else None
        )
        reference_aa = (
            reference.sequence[reference_index]
            if reference_index is not None
            else None
        )
        observed_aa = observed.one_letter_code
        notes: list[str] = []

        if observed.label_seq_id is None:
            status = MappingStatus.MISSING
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="protein_residue_missing_label_seq_id",
                    message=(
                        "an observed protein residue lacks label_seq_id and cannot "
                        "be mapped through the polymer sequence"
                    ),
                    component_id=component.component.component_id,
                    reference_record_id=reference.record_id,
                    observed_residue_id=observed.residue_id,
                )
            )
        elif structure_index is None or not 0 <= structure_index < len(
            structure_sequence
        ):
            status = MappingStatus.MISSING
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="protein_residue_outside_polymer_sequence",
                    message=(
                        f"observed label_seq_id {observed.label_seq_id} is outside "
                        f"the component sequence length {len(structure_sequence)}"
                    ),
                    component_id=component.component.component_id,
                    reference_record_id=reference.record_id,
                    observed_residue_id=observed.residue_id,
                )
            )
        elif component_mapping.alignment_ambiguous:
            status = MappingStatus.AMBIGUOUS
            notes.append("component alignment is ambiguous")
        elif reference_index is None:
            status = MappingStatus.MISSING
            notes.append("structure sequence position is unaligned")
        elif (
            observed_aa is None
            or polymer_aa not in _CANONICAL_AA
            or reference_aa not in _CANONICAL_AA
        ):
            status = MappingStatus.AMBIGUOUS
            notes.append("amino-acid identity contains an unsupported or ambiguous code")
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.WARNING,
                    code="residue_identity_ambiguous",
                    message=(
                        "polymer, observed, or reference amino-acid identity is "
                        "not a canonical one-letter code"
                    ),
                    component_id=component.component.component_id,
                    reference_record_id=reference.record_id,
                    observed_residue_id=observed.residue_id,
                )
            )
        elif observed_aa == polymer_aa == reference_aa:
            status = MappingStatus.EXACT
        else:
            status = MappingStatus.REFERENCE_MISMATCH
            if observed_aa != polymer_aa:
                notes.append(
                    f"observed residue {observed_aa} differs from mmCIF polymer "
                    f"sequence residue {polymer_aa}"
                )
            if polymer_aa != reference_aa:
                notes.append(
                    f"mmCIF polymer residue {polymer_aa} differs from reference "
                    f"residue {reference_aa}"
                )
            issues.append(
                MappingIssue(
                    severity=StructureIssueSeverity.WARNING,
                    code="reference_residue_mismatch",
                    message="; ".join(notes),
                    component_id=component.component.component_id,
                    reference_record_id=reference.record_id,
                    observed_residue_id=observed.residue_id,
                )
            )

        confirmed = status is MappingStatus.EXACT
        mappings.append(
            ResidueSequenceMapping(
                structure_id=inspection.structure_source.structure_id,
                component_id=component.component.component_id,
                component_mapping_id=component_mapping.component_mapping_id,
                reference_sequence_id=reference.reference_sequence_id,
                protein_accession=assignment.accession,
                observed_residue_id=observed.residue_id,
                residue=ResidueAddress(
                    source_asym_id=observed.source_asym_id,
                    label_seq_id=observed.label_seq_id,
                    author_seq_id=observed.author_seq_id,
                    insertion_code=observed.insertion_code,
                ),
                structure_sequence_position=(
                    structure_index + 1 if structure_index is not None else None
                ),
                reference_position=(
                    reference.coordinate_start + reference_index
                    if reference_index is not None
                    else None
                ),
                polymer_amino_acid=polymer_aa,
                observed_amino_acid=observed_aa,
                reference_amino_acid=reference_aa,
                method=component_mapping.method,
                status=status,
                reference_identity_confirmed=confirmed,
                notes=tuple(notes),
            )
        )
    return mappings, issues


def _build_aligner() -> Align.PairwiseAligner:
    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2.0
    aligner.mismatch_score = -3.0
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -0.5
    # The structure construct may be a fragment of the reference protein, so
    # unaligned reference flanks are free.  Unaligned structure residues remain
    # penalized; this prevents a terminal mismatch from disappearing as a free
    # structure overhang.
    aligner.open_left_deletion_score = 0.0
    aligner.extend_left_deletion_score = 0.0
    aligner.open_right_deletion_score = 0.0
    aligner.extend_right_deletion_score = 0.0
    return aligner


def _scan_optimal_alignment_ties(
    iterator: Iterator,
    first: object,
    first_map: dict[int, int],
    *,
    maximum_alignments: int = 256,
) -> tuple[bool, int, bool]:
    """Determine whether the optimal alignment set yields a unique map.

    PairwiseAligner can emit a very large number of optimal alignments for
    repetitive or low-complexity sequences.  We stop after a bounded scan and
    fail closed if the optimal set is not exhausted.
    """

    first_score = float(first.score)
    count = 1
    for candidate in iterator:
        if abs(float(candidate.score) - first_score) >= 1e-9:
            return False, count, False
        count += 1
        if _alignment_index_map(candidate) != first_map:
            return True, count, False
        if count >= maximum_alignments:
            extra = next(iterator, None)
            if extra is not None and abs(float(extra.score) - first_score) < 1e-9:
                return True, count + 1, True
            return False, count, False
    return False, count, False


def _alignment_index_map(alignment: object) -> dict[int, int]:
    try:
        indices = alignment.indices
    except AttributeError as exc:  # pragma: no cover - defensive Bio API gate
        raise ReferenceMappingError(
            "Biopython alignment does not expose residue indices"
        ) from exc
    result: dict[int, int] = {}
    for reference_index, structure_index in zip(
        indices[0], indices[1], strict=True
    ):
        r_index = int(reference_index)
        s_index = int(structure_index)
        if r_index >= 0 and s_index >= 0:
            result[s_index] = r_index
    return result


def _mapping_metrics(
    structure_sequence: str,
    reference_sequence: str,
    index_map: dict[int, int],
) -> tuple[float, float, float]:
    mapped = len(index_map)
    if mapped == 0:
        return 0.0, 0.0, 0.0
    identical = sum(
        structure_sequence[s_index] == reference_sequence[r_index]
        and structure_sequence[s_index] in _CANONICAL_AA
        for s_index, r_index in index_map.items()
    )
    identity = identical / mapped
    structure_coverage = mapped / len(structure_sequence)
    reference_coverage = len(set(index_map.values())) / len(reference_sequence)
    return identity, structure_coverage, reference_coverage


def _all_occurrences(reference: str, query: str) -> list[int]:
    if not query:
        return []
    starts: list[int] = []
    index = reference.find(query)
    while index >= 0:
        starts.append(index)
        index = reference.find(query, index + 1)
    return starts


def _header_accession(record_id: str) -> SequenceAccession | None:
    fields = record_id.split("|")
    if len(fields) >= 3 and fields[0].lower() in {"sp", "tr"} and fields[1]:
        return SequenceAccession(fields[1])
    if re.fullmatch(r"[A-Za-z0-9_]+(?:\.[0-9]+)?", record_id):
        # A bare FASTA ID may be a real accession or a local label.  Only common
        # protein-accession patterns are treated as authoritative metadata.
        if re.fullmatch(
            (
                r"(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|"
                r"[A-NR-Z][0-9](?:[A-Z0-9]{3}[0-9]){1,2}|"
                r"NP_[0-9]+)(?:\.[0-9]+)?"
            ),
            record_id,
        ):
            return SequenceAccession(record_id)
    return None


def _open_text(path: Path) -> TextIO:
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def _sha256_file(path: Path) -> str:
    if not path.is_file() or path.is_symlink():
        raise ReferenceMappingError(f"mapping input is missing or unsafe: {path}")
    digest = hashlib.sha256()
    try:
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1024 * 1024), b""):
                digest.update(chunk)
    except OSError as exc:
        raise ReferenceMappingError(f"could not hash mapping input: {path}") from exc
    return digest.hexdigest()
