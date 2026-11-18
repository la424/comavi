"""Reader for exact genomic-allele CSVs with optional linked consequences."""

from __future__ import annotations

import csv
from pathlib import Path

from ..domain import (
    ConsequenceType,
    GenomicAllele,
    GenomeBuild,
    ProteinConsequence,
    SequenceAccession,
    TranscriptConsequence,
)
from ..domain.common import DomainValidationError
from ._builder import BundleBuilder
from .models import InputFormat, IssueSeverity, VariantSourceLink
from .util import (
    clean_optional,
    file_sha256,
    minimally_normalize_vcf_alleles,
    reconcile_accession_and_hgvs,
    normalize_header,
    parse_consequence_type,
    parse_genome_build,
    parse_positive_int,
)

_ALIASES = {
    "build": "genome_build",
    "reference_build": "genome_build",
    "assembly": "genome_build",
    "chrom": "chromosome",
    "#chrom": "chromosome",
    "chr": "chromosome",
    "pos": "position",
    "position_1based": "position",
    "ref": "reference",
    "alt": "alternate",
    "transcript_accession": "transcript",
    "transcript_id": "transcript",
    "protein_accession": "protein",
    "uniprot_accession": "protein",
    "aa_position": "protein_position",
    "source_id": "source_variant_id",
    "id": "source_variant_id",
}
_REQUIRED_ALLELE = {"chromosome", "position", "reference", "alternate"}
_TRANSCRIPT_FIELDS = {"gene", "transcript", "hgvsc", "consequence_type"}
_PROTEIN_FIELDS = {"protein", "hgvsp"}
_MISSENSE_FIELDS = {"ref_aa", "protein_position", "alt_aa"}
_RECOGNIZED = (
    _REQUIRED_ALLELE
    | _TRANSCRIPT_FIELDS
    | _PROTEIN_FIELDS
    | _MISSENSE_FIELDS
    | {"genome_build", "source_variant_id"}
)


def read_genomic_csv(
    path: Path,
    genome_build_override: GenomeBuild | None = None,
) -> BundleBuilder:
    builder = BundleBuilder(
        source_name=path.name,
        source_sha256=file_sha256(path),
        source_format=InputFormat.GENOMIC_CSV,
        genome_build=genome_build_override,
    )
    observed_build: GenomeBuild | None = genome_build_override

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
        missing = sorted(_REQUIRED_ALLELE - canonical)
        if missing:
            builder.issue(
                IssueSeverity.ERROR,
                "missing_required_columns",
                "genomic CSV is missing required columns: " + ", ".join(missing),
                line_number=1,
            )
            return builder
        if "genome_build" not in canonical and genome_build_override is None:
            builder.issue(
                IssueSeverity.ERROR,
                "missing_genome_build",
                "genomic CSV requires a genome_build column or --genome-build",
                line_number=1,
                field_name="genome_build",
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
            record_label = clean_optional(normalized.get("source_variant_id"))
            row_build: GenomeBuild | None = None
            try:
                build_text = clean_optional(normalized.get("genome_build"))
                if build_text:
                    row_build = parse_genome_build(build_text)
                elif genome_build_override is not None:
                    row_build = genome_build_override
                else:  # guarded above, defensive
                    raise DomainValidationError("genome build is required")
                if (
                    genome_build_override is not None
                    and row_build is not genome_build_override
                ):
                    raise DomainValidationError(
                        "row genome_build conflicts with --genome-build"
                    )
                if observed_build is None:
                    observed_build = row_build
                    builder.genome_build = row_build
                elif row_build is not observed_build:
                    raise DomainValidationError(
                        "mixed genome builds are not allowed in one input file"
                    )

                position = parse_positive_int(
                    normalized.get("position", ""), "position"
                )
                position, reference, alternate, initial_actions = (
                    minimally_normalize_vcf_alleles(
                        position,
                        normalized.get("reference", ""),
                        normalized.get("alternate", ""),
                    )
                )
                actions = list(initial_actions)
                allele = GenomicAllele(
                    genome_build=row_build,
                    chromosome=normalized.get("chromosome", ""),
                    position_1based=position,
                    reference=reference,
                    alternate=alternate,
                )
            except (DomainValidationError, ValueError) as exc:
                builder.issue(
                    IssueSeverity.ERROR,
                    "invalid_genomic_allele",
                    str(exc),
                    line_number=line_number,
                    record_label=record_label,
                )
                continue

            is_new = builder.add_genomic_allele(allele)
            if not is_new:
                builder.add_duplicate_info(
                    "genomic allele",
                    allele.allele_id,
                    line_number=line_number,
                    record_label=record_label,
                )

            transcript = _parse_transcript_consequence(
                builder,
                normalized,
                allele,
                line_number=line_number,
                record_label=record_label,
                normalization_actions=actions,
            )
            protein = _parse_protein_consequence(
                builder,
                normalized,
                transcript,
                line_number=line_number,
                record_label=record_label,
                normalization_actions=actions,
            )
            builder.source_links.append(
                VariantSourceLink(
                    source_name=path.name,
                    line_number=line_number,
                    source_record_id=record_label,
                    allele_id=allele.allele_id,
                    transcript_consequence_id=(
                        transcript.consequence_id if transcript else None
                    ),
                    protein_consequence_id=(
                        protein.protein_consequence_id if protein else None
                    ),
                    normalization_actions=tuple(actions),
                )
            )

    if observed_build is not None:
        builder.genome_build = observed_build
    return builder


def _parse_transcript_consequence(
    builder: BundleBuilder,
    row: dict[str, str],
    allele: GenomicAllele,
    *,
    line_number: int,
    record_label: str | None,
    normalization_actions: list[str],
) -> TranscriptConsequence | None:
    present = {name for name in _TRANSCRIPT_FIELDS if clean_optional(row.get(name))}
    if not present:
        return None
    if present != _TRANSCRIPT_FIELDS:
        missing = sorted(_TRANSCRIPT_FIELDS - present)
        builder.issue(
            IssueSeverity.ERROR,
            "incomplete_transcript_consequence",
            "transcript consequence is incomplete; missing: " + ", ".join(missing),
            line_number=line_number,
            record_label=record_label,
        )
        return None
    try:
        transcript_accession, hgvsc, hgvs_actions = (
            reconcile_accession_and_hgvs(
                row["transcript"],
                row["hgvsc"],
                allowed_prefixes=("c.", "n."),
                identity_label="transcript",
            )
        )
        normalization_actions.extend(hgvs_actions)
        consequence = TranscriptConsequence(
            allele_id=allele.allele_id,
            gene=row["gene"],
            transcript=transcript_accession,
            consequence_type=parse_consequence_type(row["consequence_type"]),
            hgvsc=hgvsc,
        )
    except (DomainValidationError, ValueError) as exc:
        builder.issue(
            IssueSeverity.ERROR,
            "invalid_transcript_consequence",
            str(exc),
            line_number=line_number,
            record_label=record_label,
        )
        return None
    builder.add_transcript_consequence(consequence)
    return consequence


def _parse_protein_consequence(
    builder: BundleBuilder,
    row: dict[str, str],
    transcript: TranscriptConsequence | None,
    *,
    line_number: int,
    record_label: str | None,
    normalization_actions: list[str],
) -> ProteinConsequence | None:
    relevant = _PROTEIN_FIELDS | _MISSENSE_FIELDS
    present = {name for name in relevant if clean_optional(row.get(name))}
    if not present:
        return None
    if transcript is None:
        builder.issue(
            IssueSeverity.ERROR,
            "protein_consequence_without_transcript",
            "protein consequence fields require a valid linked transcript consequence",
            line_number=line_number,
            record_label=record_label,
        )
        return None
    missing_base = _PROTEIN_FIELDS - present
    if missing_base:
        builder.issue(
            IssueSeverity.ERROR,
            "incomplete_protein_consequence",
            "protein consequence is incomplete; missing: "
            + ", ".join(sorted(missing_base)),
            line_number=line_number,
            record_label=record_label,
        )
        return None
    consequence_type = transcript.consequence_type
    if consequence_type is ConsequenceType.MISSENSE:
        missing_missense = _MISSENSE_FIELDS - present
        if missing_missense:
            builder.issue(
                IssueSeverity.ERROR,
                "incomplete_missense_fields",
                "missense consequence is missing: "
                + ", ".join(sorted(missing_missense)),
                line_number=line_number,
                record_label=record_label,
            )
            return None
    try:
        protein_accession, hgvsp, hgvs_actions = (
            reconcile_accession_and_hgvs(
                row["protein"],
                row["hgvsp"],
                allowed_prefixes=("p.",),
                identity_label="protein",
                allow_cross_namespace_prefix=True,
            )
        )
        normalization_actions.extend(hgvs_actions)
        position_text = clean_optional(row.get("protein_position"))
        consequence = ProteinConsequence(
            transcript_consequence_id=transcript.consequence_id,
            gene=transcript.gene,
            protein=protein_accession,
            consequence_type=consequence_type,
            hgvsp=hgvsp,
            reference_amino_acid=clean_optional(row.get("ref_aa")),
            protein_position=(
                parse_positive_int(position_text, "protein_position")
                if position_text
                else None
            ),
            alternate_amino_acid=clean_optional(row.get("alt_aa")),
        )
    except (DomainValidationError, ValueError) as exc:
        builder.issue(
            IssueSeverity.ERROR,
            "invalid_protein_consequence",
            str(exc),
            line_number=line_number,
            record_label=record_label,
        )
        return None
    builder.add_protein_consequence(consequence)
    return consequence


def _header_map(fieldnames: list[str]) -> dict[str, str]:
    mapping: dict[str, str] = {}
    used: set[str] = set()
    for original in fieldnames:
        normalized = normalize_header(original)
        canonical = _ALIASES.get(normalized, normalized)
        if not canonical:
            raise DomainValidationError("CSV header contains an empty column name")
        if canonical in used:
            raise DomainValidationError(
                f"CSV header maps more than one column to {canonical!r}"
            )
        mapping[original] = canonical
        used.add(canonical)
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
