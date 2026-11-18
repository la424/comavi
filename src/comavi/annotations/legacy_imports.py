"""Exact, auditable imports for AlphaMissense and Franklin annotations.

These adapters intentionally do not scrape external services or reinterpret provider
labels.  They attach user-supplied provider exports to hash-verified COMAVI protein
substitutions by exact protein identity and preserve the source file checksum.
"""

from __future__ import annotations

import csv
import hashlib
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Mapping, Sequence

from ..domain import (
    AnnotationResult,
    AnnotationStatus,
    ProteinSubstitution,
    SequenceAccession,
)
from ..domain.common import DomainValidationError
from .errors import AnnotationError
from .models import AnnotationBundle, AnnotationIssue, AnnotationIssueSeverity

ALPHAMISSENSE_IMPORT_PROVIDER = "AlphaMissense import"
ALPHAMISSENSE_IMPORT_VERSION = "AlphaMissense-import-v1"
FRANKLIN_IMPORT_PROVIDER = "Franklin import"
FRANKLIN_IMPORT_VERSION = "Franklin-import-v1"

_IDENTITY_ALIASES: Mapping[str, tuple[str, ...]] = {
    "gene": ("gene", "gene_symbol", "symbol"),
    "reference": (
        "ref_aa",
        "reference_amino_acid",
        "reference_aa",
        "ref",
    ),
    "position": ("position", "protein_position", "aa_position", "pos"),
    "alternate": (
        "alt_aa",
        "alternate_amino_acid",
        "alternate_aa",
        "alt",
    ),
    "accession": (
        "protein_accession",
        "uniprot_accession",
        "uniprot",
        "protein_id",
    ),
}

_ALPHAMISSENSE_SCORE_ALIASES = (
    "alphamissense",
    "alphamissense_score",
    "am_score",
    "pathogenicity_score",
)
_ALPHAMISSENSE_CLASS_ALIASES = (
    "alphamissense_pathogenicity",
    "alphamissense_classification",
    "am_classification",
    "classification",
)
_FRANKLIN_CLASS_ALIASES = (
    "franklin",
    "franklin_classification",
    "classification",
    "clinical_classification",
)


@dataclass(frozen=True, slots=True)
class _ImportRow:
    line_number: int
    gene: str
    reference: str
    position: int
    alternate: str
    accession: str | None
    values: Mapping[str, str]

    @property
    def protein_key(self) -> tuple[str, str, int, str]:
        return (self.gene, self.reference, self.position, self.alternate)


@dataclass(frozen=True, slots=True)
class _ImportTable:
    path: Path
    sha256: str
    rows: tuple[_ImportRow, ...]
    score_column: str | None
    classification_column: str | None


def annotate_alphamissense_import(
    substitutions: Sequence[ProteinSubstitution],
    source_file: str | Path,
    *,
    input_manifest_sha256: str,
) -> AnnotationBundle:
    """Attach exact AlphaMissense score/classification rows from a local export."""

    table = _read_import_table(
        source_file,
        score_aliases=_ALPHAMISSENSE_SCORE_ALIASES,
        classification_aliases=_ALPHAMISSENSE_CLASS_ALIASES,
        require_any_value=True,
    )
    mapping, issues = _match_rows(substitutions, table.rows)
    revision = f"sha256:{table.sha256}"
    results: list[AnnotationResult] = []

    for substitution in substitutions:
        row = mapping.get(substitution.variant_id)
        score_text = (
            row.values.get(table.score_column, "").strip()
            if row is not None and table.score_column is not None
            else ""
        )
        classification = (
            row.values.get(table.classification_column, "").strip()
            if row is not None and table.classification_column is not None
            else ""
        )
        if score_text:
            try:
                score = float(score_text)
            except ValueError as exc:
                raise AnnotationError(
                    f"AlphaMissense score is not numeric at "
                    f"{table.path.name}:{row.line_number}: {score_text!r}"
                ) from exc
            if not 0.0 <= score <= 1.0:
                raise AnnotationError(
                    f"AlphaMissense score must be within [0, 1] at "
                    f"{table.path.name}:{row.line_number}: {score}"
                )
            results.append(
                AnnotationResult(
                    variant_id=substitution.variant_id,
                    provider=ALPHAMISSENSE_IMPORT_PROVIDER,
                    model="AlphaMissense",
                    score_name="pathogenicity_score",
                    status=AnnotationStatus.SUCCESS,
                    dataset_revision=revision,
                    numeric_value=score,
                )
            )
        else:
            results.append(
                _unavailable_result(
                    substitution,
                    provider=ALPHAMISSENSE_IMPORT_PROVIDER,
                    model="AlphaMissense",
                    score_name="pathogenicity_score",
                    revision=revision,
                    reason=(
                        "exact AlphaMissense row was absent"
                        if row is None
                        else "AlphaMissense score was blank or not supplied"
                    ),
                )
            )
        if classification:
            results.append(
                AnnotationResult(
                    variant_id=substitution.variant_id,
                    provider=ALPHAMISSENSE_IMPORT_PROVIDER,
                    model="AlphaMissense",
                    score_name="classification",
                    status=AnnotationStatus.SUCCESS,
                    dataset_revision=revision,
                    text_value=classification,
                )
            )
        else:
            results.append(
                _unavailable_result(
                    substitution,
                    provider=ALPHAMISSENSE_IMPORT_PROVIDER,
                    model="AlphaMissense",
                    score_name="classification",
                    revision=revision,
                    reason=(
                        "exact AlphaMissense row was absent"
                        if row is None
                        else "AlphaMissense classification was blank or not supplied"
                    ),
                )
            )

    return AnnotationBundle(
        provider=ALPHAMISSENSE_IMPORT_PROVIDER,
        provider_version=ALPHAMISSENSE_IMPORT_VERSION,
        dataset_revision=revision,
        input_manifest_sha256=input_manifest_sha256,
        results=tuple(results),
        issues=issues,
        metadata=_metadata(table),
    )


def annotate_franklin_import(
    substitutions: Sequence[ProteinSubstitution],
    source_file: str | Path,
    *,
    input_manifest_sha256: str,
) -> AnnotationBundle:
    """Attach exact Franklin classifications from a user-supplied export."""

    table = _read_import_table(
        source_file,
        score_aliases=(),
        classification_aliases=_FRANKLIN_CLASS_ALIASES,
        require_any_value=True,
    )
    mapping, issues = _match_rows(substitutions, table.rows)
    revision = f"sha256:{table.sha256}"
    results: list[AnnotationResult] = []

    for substitution in substitutions:
        row = mapping.get(substitution.variant_id)
        classification = (
            row.values.get(table.classification_column, "").strip()
            if row is not None and table.classification_column is not None
            else ""
        )
        if classification:
            results.append(
                AnnotationResult(
                    variant_id=substitution.variant_id,
                    provider=FRANKLIN_IMPORT_PROVIDER,
                    model="Franklin curated classification",
                    score_name="classification",
                    status=AnnotationStatus.SUCCESS,
                    dataset_revision=revision,
                    text_value=classification,
                )
            )
        else:
            results.append(
                _unavailable_result(
                    substitution,
                    provider=FRANKLIN_IMPORT_PROVIDER,
                    model="Franklin curated classification",
                    score_name="classification",
                    revision=revision,
                    reason=(
                        "exact Franklin row was absent"
                        if row is None
                        else "Franklin classification was blank"
                    ),
                )
            )

    return AnnotationBundle(
        provider=FRANKLIN_IMPORT_PROVIDER,
        provider_version=FRANKLIN_IMPORT_VERSION,
        dataset_revision=revision,
        input_manifest_sha256=input_manifest_sha256,
        results=tuple(results),
        issues=issues,
        metadata=_metadata(table),
    )


def _read_import_table(
    source_file: str | Path,
    *,
    score_aliases: Sequence[str],
    classification_aliases: Sequence[str],
    require_any_value: bool,
) -> _ImportTable:
    path = Path(source_file)
    if not path.is_file() or path.is_symlink():
        raise AnnotationError(f"annotation import is missing or unsafe: {path}")
    if path.suffix.lower() not in {".csv", ".tsv", ".txt"}:
        raise AnnotationError(
            "annotation import must be CSV or TSV; export spreadsheet files "
            "to a text table before import"
        )
    delimiter = "\t" if path.suffix.lower() in {".tsv", ".txt"} else ","
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.DictReader(handle, delimiter=delimiter)
            raw_headers = tuple(reader.fieldnames or ())
            if not raw_headers:
                raise AnnotationError(f"annotation import has no header: {path}")
            header_map = _normalized_headers(raw_headers)
            identity_columns = {
                name: _select_column(header_map, aliases, required=True)
                for name, aliases in _IDENTITY_ALIASES.items()
                if name != "accession"
            }
            accession_column = _select_column(
                header_map,
                _IDENTITY_ALIASES["accession"],
                required=False,
            )
            score_column = _select_column(
                header_map,
                score_aliases,
                required=False,
            )
            classification_column = _select_column(
                header_map,
                classification_aliases,
                required=False,
            )
            if (
                require_any_value
                and score_column is None
                and classification_column is None
            ):
                accepted = sorted(set(score_aliases) | set(classification_aliases))
                raise AnnotationError(
                    "annotation import contains no supported value column; "
                    "expected one "
                    f"of: {', '.join(accepted)}"
                )
            rows: list[_ImportRow] = []
            for line_number, raw in enumerate(reader, start=2):
                if raw is None or not any(
                    str(value or "").strip() for value in raw.values()
                ):
                    continue
                gene_text = str(raw.get(identity_columns["gene"], "")).strip()
                reference_text = str(
                    raw.get(identity_columns["reference"], "")
                ).strip()
                alternate_text = str(
                    raw.get(identity_columns["alternate"], "")
                ).strip()
                position_text = str(raw.get(identity_columns["position"], "")).strip()
                accession_text = (
                    str(raw.get(accession_column, "")).strip() or None
                    if accession_column is not None
                    else None
                )
                try:
                    accession_object = (
                        SequenceAccession(accession_text)
                        if accession_text is not None
                        else None
                    )
                    identity = ProteinSubstitution(
                        gene=gene_text,
                        reference_amino_acid=reference_text,
                        protein_position=int(position_text),
                        alternate_amino_acid=alternate_text,
                        protein_accession=accession_object,
                    )
                except (DomainValidationError, ValueError) as exc:
                    raise AnnotationError(
                        f"invalid protein identity at {path.name}:{line_number}: {exc}"
                    ) from exc
                rows.append(
                    _ImportRow(
                        line_number=line_number,
                        gene=identity.gene,
                        reference=identity.reference_amino_acid,
                        position=identity.protein_position,
                        alternate=identity.alternate_amino_acid,
                        accession=(
                            identity.protein_accession.display
                            if identity.protein_accession is not None
                            else None
                        ),
                        values={
                            str(key): str(value or "")
                            for key, value in raw.items()
                            if key is not None
                        },
                    )
                )
    except csv.Error as exc:
        raise AnnotationError(f"invalid delimited annotation table: {path}") from exc
    except UnicodeDecodeError as exc:
        raise AnnotationError(
            f"annotation import must be UTF-8 encoded: {path}"
        ) from exc
    return _ImportTable(
        path=path,
        sha256=_sha256_file(path),
        rows=tuple(rows),
        score_column=score_column,
        classification_column=classification_column,
    )


def _normalized_headers(headers: Sequence[str]) -> dict[str, list[str]]:
    normalized: dict[str, list[str]] = defaultdict(list)
    for header in headers:
        key = header.strip().lower().replace(" ", "_").replace("-", "_")
        normalized[key].append(header)
    duplicates = sorted(key for key, values in normalized.items() if len(values) > 1)
    if duplicates:
        raise AnnotationError(
            "annotation import has headers that collide after normalization: "
            + ", ".join(duplicates)
        )
    return dict(normalized)


def _select_column(
    normalized_headers: Mapping[str, Sequence[str]],
    aliases: Sequence[str],
    *,
    required: bool,
) -> str | None:
    matches = [
        normalized_headers[alias][0]
        for alias in aliases
        if alias in normalized_headers
    ]
    if len(matches) > 1:
        raise AnnotationError(
            "annotation import contains multiple aliases for one field: "
            + ", ".join(matches)
        )
    if matches:
        return matches[0]
    if required:
        raise AnnotationError(
            "annotation import is missing a required identity column; "
            "accepted aliases: "
            + ", ".join(aliases)
        )
    return None


def _match_rows(
    substitutions: Sequence[ProteinSubstitution],
    rows: Sequence[_ImportRow],
) -> tuple[dict[str, _ImportRow], tuple[AnnotationIssue, ...]]:
    by_key: dict[
        tuple[str, str, int, str], list[ProteinSubstitution]
    ] = defaultdict(list)
    for substitution in substitutions:
        by_key[_substitution_key(substitution)].append(substitution)

    matched: dict[str, _ImportRow] = {}
    issues: list[AnnotationIssue] = []
    for row in rows:
        candidates = by_key.get(row.protein_key, [])
        if row.accession is not None:
            candidates = [
                candidate
                for candidate in candidates
                if candidate.protein_accession is not None
                and candidate.protein_accession.display == row.accession
            ]
        if not candidates:
            issues.append(
                AnnotationIssue(
                    severity=AnnotationIssueSeverity.INFO,
                    code="unmatched_import_row",
                    message=(
                        f"source row {row.line_number} did not match a normalized "
                        "protein substitution and was not imported"
                    ),
                )
            )
            continue
        if len(candidates) > 1:
            raise AnnotationError(
                f"source row {row.line_number} is ambiguous across normalized "
                "protein substitutions; add an exact protein_accession column"
            )
        variant_id = candidates[0].variant_id
        if variant_id in matched:
            raise AnnotationError(
                f"multiple source rows match normalized variant {variant_id}"
            )
        matched[variant_id] = row
    return matched, tuple(issues)


def _substitution_key(
    substitution: ProteinSubstitution,
) -> tuple[str, str, int, str]:
    return (
        substitution.gene,
        substitution.reference_amino_acid,
        substitution.protein_position,
        substitution.alternate_amino_acid,
    )


def _unavailable_result(
    substitution: ProteinSubstitution,
    *,
    provider: str,
    model: str,
    score_name: str,
    revision: str,
    reason: str,
) -> AnnotationResult:
    return AnnotationResult(
        variant_id=substitution.variant_id,
        provider=provider,
        model=model,
        score_name=score_name,
        status=AnnotationStatus.NOT_AVAILABLE,
        dataset_revision=revision,
        failure_reason=reason,
    )


def _metadata(table: _ImportTable) -> tuple[tuple[str, str], ...]:
    return (
        ("source_filename", table.path.name),
        ("source_sha256", table.sha256),
        ("matching", "exact_gene_ref_position_alt_with_optional_exact_accession"),
        ("source_rows", str(len(table.rows))),
        ("clinical_use", "not_for_clinical_decision_making"),
    )


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()
