"""Reader for the existing public COMAVI protein-substitution CSV format."""

from __future__ import annotations

import csv
from pathlib import Path

from ..domain import ProteinSubstitution, SequenceAccession
from ..domain.common import DomainValidationError
from ._builder import BundleBuilder
from .models import InputFormat, IssueSeverity, VariantSourceLink
from .util import clean_optional, file_sha256, normalize_header, parse_positive_int

_REQUIRED = {"gene", "ref_aa", "position", "alt_aa"}
_RECOGNIZED = _REQUIRED | {
    "protein_accession",
    "submitted_label",
    "source_variant_id",
    "system",
}
_ALIASES = {
    "reference_amino_acid": "ref_aa",
    "alternate_amino_acid": "alt_aa",
    "protein_position": "position",
    "aa_position": "position",
    "protein_accession": "protein_accession",
    "uniprot_accession": "protein_accession",
    "submitted_variant": "submitted_label",
    "variant": "submitted_label",
}


def read_legacy_protein_csv(path: Path) -> BundleBuilder:
    builder = BundleBuilder(
        source_name=path.name,
        source_sha256=file_sha256(path),
        source_format=InputFormat.LEGACY_PROTEIN_CSV,
    )
    with path.open("r", encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        if reader.fieldnames is None:
            builder.issue(
                IssueSeverity.ERROR,
                "missing_header",
                "CSV has no header row",
                line_number=1,
            )
            return builder
        try:
            header_map = _header_map(reader.fieldnames)
        except DomainValidationError as exc:
            builder.issue(
                IssueSeverity.ERROR,
                "invalid_header",
                str(exc),
                line_number=1,
            )
            return builder
        canonical = set(header_map.values())
        missing = sorted(_REQUIRED - canonical)
        if missing:
            builder.issue(
                IssueSeverity.ERROR,
                "missing_required_columns",
                "legacy protein CSV is missing required columns: " + ", ".join(missing),
                line_number=1,
            )
            return builder
        builder.metadata["input_column_count"] = str(len(reader.fieldnames))
        uninterpreted = sorted(canonical - _RECOGNIZED)
        if uninterpreted:
            builder.metadata["uninterpreted_columns"] = ",".join(uninterpreted)
            builder.issue(
                IssueSeverity.INFO,
                "uninterpreted_columns_present",
                "columns retained only in the hashed source and not interpreted: "
                + ", ".join(uninterpreted),
                line_number=1,
            )
        if "system" in canonical:
            builder.metadata["contains_legacy_system_column"] = "true"

        for row in reader:
            line_number = reader.line_num
            if row.get(None):
                builder.issue(
                    IssueSeverity.ERROR,
                    "malformed_csv_row",
                    "row contains more values than the header defines",
                    line_number=line_number,
                )
                continue
            normalized = _normalize_row(row, header_map)
            if not any(value.strip() for value in normalized.values()):
                continue
            record_label = clean_optional(normalized.get("submitted_label"))
            try:
                accession_text = clean_optional(normalized.get("protein_accession"))
                accession = (
                    SequenceAccession(accession_text) if accession_text else None
                )
                substitution = ProteinSubstitution(
                    gene=normalized.get("gene", ""),
                    reference_amino_acid=normalized.get("ref_aa", ""),
                    protein_position=parse_positive_int(
                        normalized.get("position", ""), "position"
                    ),
                    alternate_amino_acid=normalized.get("alt_aa", ""),
                    protein_accession=accession,
                    submitted_label=record_label,
                )
            except (DomainValidationError, ValueError) as exc:
                builder.issue(
                    IssueSeverity.ERROR,
                    "invalid_protein_substitution",
                    str(exc),
                    line_number=line_number,
                    record_label=record_label,
                )
                continue

            is_new = builder.add_protein_substitution(substitution)
            if not is_new:
                builder.add_duplicate_info(
                    "protein substitution",
                    substitution.variant_id,
                    line_number=line_number,
                    record_label=record_label,
                )
            metadata: list[tuple[str, str]] = []
            system = clean_optional(normalized.get("system"))
            if system:
                metadata.append(("legacy_system", system))
            builder.source_links.append(
                VariantSourceLink(
                    source_name=path.name,
                    line_number=line_number,
                    source_record_id=clean_optional(
                        normalized.get("source_variant_id")
                    ),
                    variant_id=substitution.variant_id,
                    metadata=tuple(metadata),
                )
            )
    return builder


def _header_map(fieldnames: list[str]) -> dict[str, str]:
    mapping: dict[str, str] = {}
    for original in fieldnames:
        normalized = normalize_header(original)
        canonical = _ALIASES.get(normalized, normalized)
        if not canonical:
            raise DomainValidationError("CSV header contains an empty column name")
        if canonical in mapping.values():
            raise DomainValidationError(
                f"CSV header maps more than one column to {canonical!r}"
            )
        mapping[original] = canonical
    return mapping


def _normalize_row(
    row: dict[str, str | None],
    header_map: dict[str, str],
) -> dict[str, str]:
    result: dict[str, str] = {}
    for original, canonical in header_map.items():
        value = row.get(original)
        result[canonical] = "" if value is None else value.strip()
    return result
