"""Extract accession-mapped protein reference segments from mmCIF metadata.

This stage is a convenience and provenance layer, not an external sequence
resolver.  It uses only `_struct_ref` and `_struct_ref_seq` records present in
the pinned coordinate source and preserves the declared canonical coordinate
start.  Full current reference sequences remain preferable when available.
"""

from __future__ import annotations

import gzip
import hashlib
from collections import defaultdict
from pathlib import Path
from typing import Any, TextIO

import Bio
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from ..domain import PolymerType, SequenceAccession
from .bundle_io import inspection_manifest_sha256, load_structure_inspection
from .errors import ReferenceMappingError
from .mapping_models import ComponentReferenceAssignment
from .models import InspectedComponent, StructureIssueSeverity
from .reference_extraction_models import (
    ExtractedReferenceSegment,
    ReferenceExtractionBundle,
    ReferenceExtractionIssue,
)

_UNKNOWN = {"", ".", "?"}
_UNIPROT_NAMES = {"UNP", "UNIPROT", "SWISS-PROT", "TREMBL"}


def extract_mmcif_reference_segments(
    path: str | Path,
    *,
    inspection_directory: str | Path,
    component_ids: tuple[str, ...] | list[str] | None = None,
) -> ReferenceExtractionBundle:
    """Extract one unambiguous UniProt-mapped segment per selected component."""

    source_path = Path(path)
    if not source_path.is_file() or source_path.is_symlink():
        raise ReferenceMappingError(
            f"mmCIF source is missing or unsafe: {source_path}"
        )
    inspection_root = Path(inspection_directory)
    inspection = load_structure_inspection(inspection_root)
    source_sha = _sha256_file(source_path)
    if source_sha != inspection.source_sha256:
        raise ReferenceMappingError(
            "mmCIF source SHA-256 does not match the verified structure inspection"
        )
    try:
        with _open_text(source_path) as handle:
            raw: dict[str, Any] = dict(MMCIF2Dict(handle))
    except (OSError, ValueError, IndexError) as exc:
        raise ReferenceMappingError(
            f"could not parse mmCIF source {source_path.name}: {exc}"
        ) from exc

    components_by_id = {
        item.component.component_id: item for item in inspection.components
    }
    issues: list[ReferenceExtractionIssue] = []
    if component_ids is None:
        selected = tuple(
            item.component.component_id
            for item in inspection.components
            if item.component.polymer_type is PolymerType.PROTEIN
            and item.in_selected_assembly is not False
        )
    else:
        selected = tuple(dict.fromkeys(str(item).strip() for item in component_ids))
        if any(not item for item in selected):
            raise ReferenceMappingError("selected component IDs must be nonblank")
        unknown = sorted(set(selected) - set(components_by_id))
        if unknown:
            raise ReferenceMappingError(
                "reference extraction requested unknown components: "
                + ", ".join(unknown)
            )
    if not selected:
        raise ReferenceMappingError("no protein components were selected")

    references = _reference_records(raw)
    alignments = _reference_alignments(raw)
    segments: list[ExtractedReferenceSegment] = []
    assignments: list[ComponentReferenceAssignment] = []

    for component_id in selected:
        component = components_by_id[component_id]
        if component.component.polymer_type is not PolymerType.PROTEIN:
            issues.append(
                ReferenceExtractionIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="selected_component_not_protein",
                    message=(
                        "mmCIF reference extraction supports protein components "
                        "only"
                    ),
                    component_id=component_id,
                )
            )
            continue
        candidates = _component_candidates(component, references, alignments)
        if not candidates:
            issues.append(
                ReferenceExtractionIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="uniprot_reference_segment_unavailable",
                    message=(
                        "the mmCIF source has no unambiguous UniProt reference "
                        "segment for this component"
                    ),
                    component_id=component_id,
                )
            )
            continue
        if len(candidates) > 1:
            refs = ", ".join(item["ref_id"] for item in candidates)
            issues.append(
                ReferenceExtractionIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="multiple_reference_segments_require_review",
                    message=(
                        "the component maps to multiple mmCIF reference segments "
                        f"({refs}); provide a reviewed full sequence or select a "
                        "single segment manually"
                    ),
                    component_id=component_id,
                )
            )
            continue
        candidate = candidates[0]
        try:
            segment = _build_segment(component, candidate)
        except ReferenceMappingError as exc:
            issues.append(
                ReferenceExtractionIssue(
                    severity=StructureIssueSeverity.ERROR,
                    code="invalid_reference_segment_metadata",
                    message=str(exc),
                    component_id=component_id,
                    struct_ref_id=candidate["ref_id"],
                )
            )
            continue
        segments.append(segment)
        assignments.append(
            ComponentReferenceAssignment(
                component_id=component_id,
                reference_record_id=segment.record_id,
                accession=segment.accession,
                reference_start=segment.coordinate_start,
                gene=segment.gene,
                notes=(
                    "mmCIF-declared reference segment; verify against the intended "
                    "current protein isoform before final manuscript analysis"
                ),
            )
        )
        if segment.coordinate_start != 1:
            issues.append(
                ReferenceExtractionIssue(
                    severity=StructureIssueSeverity.INFO,
                    code="partial_reference_segment",
                    message=(
                        f"component uses an mmCIF-declared reference interval "
                        f"{segment.coordinate_start}-{segment.coordinate_end}; "
                        "canonical coordinates are preserved explicitly"
                    ),
                    component_id=component_id,
                    struct_ref_id=segment.struct_ref_id,
                )
            )

    return ReferenceExtractionBundle(
        structure_id=inspection.structure_source.structure_id,
        source_name=source_path.name,
        source_sha256=source_sha,
        source_inspection_name=inspection_root.name,
        source_inspection_manifest_sha256=inspection_manifest_sha256(
            inspection_root
        ),
        selected_component_ids=selected,
        segments=tuple(segments),
        assignments=tuple(assignments),
        issues=tuple(issues),
        parser_name="Bio.PDB.MMCIF2Dict",
        parser_version=Bio.__version__,
    )


def _reference_records(raw: dict[str, Any]) -> dict[str, dict[str, str]]:
    ids = _column(raw, "_struct_ref.id")
    if not ids:
        return {}
    fields = {
        "db_name": _column(raw, "_struct_ref.db_name", len(ids)),
        "db_code": _column(raw, "_struct_ref.db_code", len(ids)),
        "accession": _column(raw, "_struct_ref.pdbx_db_accession", len(ids)),
        "entity_id": _column(raw, "_struct_ref.entity_id", len(ids)),
        "sequence": _column(
            raw, "_struct_ref.pdbx_seq_one_letter_code", len(ids)
        ),
        "align_begin": _column(raw, "_struct_ref.pdbx_align_begin", len(ids)),
    }
    return {
        str(ref_id): {name: values[index] for name, values in fields.items()}
        for index, ref_id in enumerate(ids)
    }


def _reference_alignments(raw: dict[str, Any]) -> tuple[dict[str, str], ...]:
    ref_ids = _column(raw, "_struct_ref_seq.ref_id")
    if not ref_ids:
        return ()
    fields = {
        "chain": _column(raw, "_struct_ref_seq.pdbx_strand_id", len(ref_ids)),
        "accession": _column(
            raw, "_struct_ref_seq.pdbx_db_accession", len(ref_ids)
        ),
        "db_start": _column(raw, "_struct_ref_seq.db_align_beg", len(ref_ids)),
        "db_end": _column(raw, "_struct_ref_seq.db_align_end", len(ref_ids)),
    }
    return tuple(
        {
            "ref_id": str(ref_id),
            **{name: values[index] for name, values in fields.items()},
        }
        for index, ref_id in enumerate(ref_ids)
    )


def _component_candidates(
    component: InspectedComponent,
    references: dict[str, dict[str, str]],
    alignments: tuple[dict[str, str], ...],
) -> list[dict[str, str]]:
    chain_ids = set(component.author_chain_ids) | {
        component.component.source_asym_id
    }
    results: list[dict[str, str]] = []
    seen: set[tuple[str, str, str, str]] = set()
    for alignment in alignments:
        row_chains = {
            item.strip()
            for item in alignment.get("chain", "").replace(";", ",").split(",")
            if item.strip()
        }
        if not row_chains.intersection(chain_ids):
            continue
        reference = references.get(alignment["ref_id"])
        if reference is None:
            continue
        if reference.get("entity_id") not in {
            None,
            "",
            ".",
            "?",
            component.component.entity_id,
        }:
            continue
        db_name = reference.get("db_name", "").upper()
        if db_name not in _UNIPROT_NAMES:
            continue
        merged = {**reference, **alignment}
        key = (
            merged["ref_id"],
            merged.get("accession", ""),
            merged.get("db_start", ""),
            merged.get("db_end", ""),
        )
        if key not in seen:
            seen.add(key)
            results.append(merged)
    return sorted(
        results,
        key=lambda item: (
            item.get("accession", ""),
            _int_or_large(item.get("db_start")),
            item.get("ref_id", ""),
        ),
    )


def _build_segment(
    component: InspectedComponent,
    candidate: dict[str, str],
) -> ExtractedReferenceSegment:
    accession_text = _clean(candidate.get("accession"))
    if accession_text is None:
        raise ReferenceMappingError("reference segment has no database accession")
    sequence_text = _clean(candidate.get("sequence"))
    if sequence_text is None:
        raise ReferenceMappingError("reference segment has no sequence")
    sequence = "".join(sequence_text.split()).upper()
    start_text = _clean(candidate.get("db_start")) or _clean(
        candidate.get("align_begin")
    )
    end_text = _clean(candidate.get("db_end"))
    try:
        start = int(start_text or "")
    except ValueError as exc:
        raise ReferenceMappingError(
            "reference segment has no positive database start coordinate"
        ) from exc
    if start <= 0:
        raise ReferenceMappingError(
            "reference segment has no positive database start coordinate"
        )
    expected_end = start + len(sequence) - 1
    if end_text is not None:
        try:
            declared_end = int(end_text)
        except ValueError as exc:
            raise ReferenceMappingError(
                "reference segment database end coordinate is not an integer"
            ) from exc
        if declared_end != expected_end:
            raise ReferenceMappingError(
                "reference segment sequence length disagrees with its declared "
                f"database interval {start}-{declared_end}"
            )
    else:
        declared_end = expected_end
    accession = SequenceAccession(accession_text)
    safe_chain = re_safe(component.component.source_asym_id)
    record_id = (
        f"sp|{accession.accession}|"
        f"{accession.accession}_{safe_chain}_{start}_{declared_end}"
    )
    return ExtractedReferenceSegment(
        component_id=component.component.component_id,
        source_asym_id=component.component.source_asym_id,
        author_chain_ids=component.author_chain_ids,
        struct_ref_id=candidate["ref_id"],
        db_name=candidate.get("db_name", "UNP"),
        accession=accession,
        record_id=record_id,
        sequence=sequence,
        coordinate_start=start,
        coordinate_end=declared_end,
        description=component.entity_description,
        gene=component.component.gene,
    )


def re_safe(value: str) -> str:
    return "".join(character if character.isalnum() else "_" for character in value)


def _column(
    raw: dict[str, Any], key: str, expected_length: int | None = None
) -> list[str]:
    value = raw.get(key)
    if value is None:
        values: list[str] = []
    elif isinstance(value, list):
        values = [str(item) for item in value]
    else:
        values = [str(value)]
    if expected_length is not None:
        if not values:
            values = [""] * expected_length
        elif len(values) == 1 and expected_length > 1:
            values = values * expected_length
        elif len(values) != expected_length:
            raise ReferenceMappingError(
                f"mmCIF column {key} has {len(values)} values; expected "
                f"{expected_length}"
            )
    return values


def _clean(value: str | None) -> str | None:
    if value is None:
        return None
    cleaned = value.strip()
    return None if cleaned in _UNKNOWN else cleaned


def _int_or_large(value: str | None) -> int:
    try:
        return int(value or "")
    except ValueError:
        return 10**12


def _open_text(path: Path) -> TextIO:
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return path.open("r", encoding="utf-8")


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()
