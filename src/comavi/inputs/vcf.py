"""Small, strict, streaming VCF reader for exact genomic allele identities.

This reader intentionally does not interpret genotypes, INFO annotations, or
transcript consequences. It decomposes multiallelic records into exact alleles,
retains source-line provenance, and ignores sample values by design.
"""

from __future__ import annotations

import gzip
import re
from pathlib import Path
from typing import TextIO

from ..domain import GenomicAllele, GenomeBuild
from ..domain.common import DomainValidationError
from ._builder import BundleBuilder
from .models import InputFormat, IssueSeverity, VariantSourceLink
from .util import (
    clean_optional,
    file_sha256,
    minimally_normalize_vcf_alleles,
    parse_genome_build,
    parse_positive_int,
)

_BUILD_TOKEN_RE = re.compile(
    r"(?:grch|hg|b)[_-]?(?:37|38)|(?<!\d)(?:37|38)(?!\d)",
    re.I,
)


def read_vcf(
    path: Path,
    genome_build_override: GenomeBuild | None = None,
) -> BundleBuilder:
    builder = BundleBuilder(
        source_name=path.name,
        source_sha256=file_sha256(path),
        source_format=InputFormat.VCF,
        genome_build=genome_build_override,
    )
    metadata_lines: list[str] = []
    header: list[str] | None = None
    genome_build: GenomeBuild | None = None

    with _open_text(path) as handle:
        for line_number, raw_line in enumerate(handle, start=1):
            line = raw_line.rstrip("\r\n")
            if not line:
                continue
            if line.startswith("##") and header is None:
                metadata_lines.append(line)
                continue
            if line.startswith("#CHROM"):
                if header is not None:
                    builder.issue(
                        IssueSeverity.ERROR,
                        "duplicate_vcf_header",
                        "VCF contains more than one #CHROM header line",
                        line_number=line_number,
                    )
                    continue
                header = line.split("\t")
                expected_fixed = [
                    "#CHROM",
                    "POS",
                    "ID",
                    "REF",
                    "ALT",
                    "QUAL",
                    "FILTER",
                    "INFO",
                ]
                if len(header) < 8 or header[:8] != expected_fixed:
                    builder.issue(
                        IssueSeverity.ERROR,
                        "invalid_vcf_header",
                        "VCF header must begin with the eight fixed columns "
                        "#CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO",
                        line_number=line_number,
                    )
                    return builder
                inferred_build = _infer_build(metadata_lines)
                if genome_build_override is not None and inferred_build is not None:
                    if genome_build_override is not inferred_build:
                        builder.issue(
                            IssueSeverity.ERROR,
                            "genome_build_conflict",
                            "--genome-build conflicts with the VCF metadata "
                            "reference build",
                            line_number=line_number,
                        )
                        return builder
                genome_build = genome_build_override or inferred_build
                if genome_build is None:
                    builder.issue(
                        IssueSeverity.ERROR,
                        "missing_genome_build",
                        "VCF requires --genome-build or unambiguous "
                        "GRCh37/GRCh38 metadata",
                        line_number=line_number,
                    )
                    return builder
                builder.genome_build = genome_build
                builder.metadata["vcf_sample_column_count"] = str(
                    max(0, len(header) - 9)
                )
                builder.metadata["sample_values_retained"] = "false"
                builder.metadata["vcf_metadata_line_count"] = str(
                    len(metadata_lines)
                )
                continue
            if line.startswith("#"):
                continue
            if header is None or genome_build is None:
                builder.issue(
                    IssueSeverity.ERROR,
                    "missing_vcf_header",
                    "VCF data record appeared before the required #CHROM header",
                    line_number=line_number,
                )
                return builder
            _process_vcf_record(
                builder,
                path,
                line,
                line_number=line_number,
                genome_build=genome_build,
            )

    if header is None:
        builder.issue(
            IssueSeverity.ERROR,
            "missing_vcf_header",
            "VCF is missing the required #CHROM header line",
        )
    return builder


def _process_vcf_record(
    builder: BundleBuilder,
    path: Path,
    line: str,
    *,
    line_number: int,
    genome_build: GenomeBuild,
) -> None:
    fields = line.split("\t")
    if len(fields) < 8:
        builder.issue(
            IssueSeverity.ERROR,
            "invalid_vcf_record",
            "VCF record has fewer than eight fixed columns",
            line_number=line_number,
        )
        return
    chromosome, pos_text, record_id, reference, alt_field, qual, filter_value, _info = (
        fields[:8]
    )
    record_label = clean_optional(record_id)
    try:
        position = parse_positive_int(pos_text, "POS")
    except DomainValidationError as exc:
        builder.issue(
            IssueSeverity.ERROR,
            "invalid_vcf_position",
            str(exc),
            line_number=line_number,
            field_name="POS",
            record_label=record_label,
        )
        return
    alternates = alt_field.split(",")
    for alt_index, alternate in enumerate(alternates, start=1):
        if _is_unsupported_alt(alternate):
            builder.issue(
                IssueSeverity.ERROR,
                "unsupported_vcf_allele",
                "symbolic, breakend, spanning-deletion, and missing ALT alleles "
                "are not supported",
                line_number=line_number,
                field_name="ALT",
                record_label=record_label,
            )
            continue
        try:
            normalized_pos, normalized_ref, normalized_alt, actions = (
                minimally_normalize_vcf_alleles(
                    position,
                    reference,
                    alternate,
                )
            )
            allele = GenomicAllele(
                genome_build=genome_build,
                chromosome=chromosome,
                position_1based=normalized_pos,
                reference=normalized_ref,
                alternate=normalized_alt,
            )
        except (DomainValidationError, ValueError) as exc:
            builder.issue(
                IssueSeverity.ERROR,
                "invalid_vcf_allele",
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
        metadata: list[tuple[str, str]] = [
            ("vcf_filter", filter_value.strip()),
            ("vcf_qual", qual.strip()),
        ]
        builder.source_links.append(
            VariantSourceLink(
                source_name=path.name,
                line_number=line_number,
                source_record_id=record_label,
                source_subrecord_index=(
                    alt_index if len(alternates) > 1 else None
                ),
                allele_id=allele.allele_id,
                normalization_actions=actions,
                metadata=tuple(metadata),
            )
        )


def _open_text(path: Path) -> TextIO:
    if path.name.lower().endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8-sig", newline="")
    return path.open("r", encoding="utf-8-sig", newline="")


def _infer_build(metadata_lines: list[str]) -> GenomeBuild | None:
    relevant = [
        line
        for line in metadata_lines
        if line.lower().startswith("##reference=")
        or line.lower().startswith("##assembly=")
    ]
    observed: set[GenomeBuild] = set()
    for line in relevant:
        for token in _BUILD_TOKEN_RE.findall(line):
            try:
                observed.add(parse_genome_build(token))
            except DomainValidationError:
                continue
    if len(observed) == 1:
        return next(iter(observed))
    return None


def _is_unsupported_alt(value: str) -> bool:
    alt = value.strip()
    return (
        not alt
        or alt in {".", "*"}
        or alt.startswith("<")
        or "[" in alt
        or "]" in alt
    )
