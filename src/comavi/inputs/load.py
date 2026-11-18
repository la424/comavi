"""Public source detection and variant input loading."""

from __future__ import annotations

import csv
import gzip
from pathlib import Path

from ..domain import GenomeBuild
from ..domain.common import DomainValidationError, coerce_enum
from .errors import VariantInputError
from .genomic_csv import read_genomic_csv
from .legacy_csv import read_legacy_protein_csv
from .models import InputFormat, VariantInputBundle
from .util import normalize_header, parse_genome_build
from .vcf import read_vcf

_LEGACY_REQUIRED = {"gene", "ref_aa", "position", "alt_aa"}
_GENOMIC_CORE = {"chromosome", "position", "reference", "alternate"}
_GENOMIC_HEADER_ALIASES = {
    "chrom": "chromosome",
    "#chrom": "chromosome",
    "chr": "chromosome",
    "pos": "position",
    "position_1based": "position",
    "ref": "reference",
    "alt": "alternate",
}


def load_variant_input(
    path: str | Path,
    *,
    input_format: InputFormat | str = InputFormat.AUTO,
    genome_build: GenomeBuild | str | None = None,
) -> VariantInputBundle:
    """Load and normalize one supported variant source.

    Format detection is conservative. Ambiguous or unsupported sources raise a
    fatal ``VariantInputError`` before any scientific identity is emitted.
    Row-level problems are returned as structured issues in the bundle.
    """

    source_path = Path(path)
    if not source_path.is_file():
        raise VariantInputError(f"variant input file does not exist: {source_path}")
    resolved_format = coerce_enum(input_format, InputFormat, "input_format")
    build = parse_genome_build(genome_build) if genome_build is not None else None
    if resolved_format is InputFormat.AUTO:
        resolved_format = detect_input_format(source_path)

    if resolved_format is InputFormat.LEGACY_PROTEIN_CSV:
        if build is not None:
            raise VariantInputError(
                "--genome-build is not applicable to a protein-only legacy CSV"
            )
        return read_legacy_protein_csv(source_path).build()
    if resolved_format is InputFormat.GENOMIC_CSV:
        return read_genomic_csv(source_path, build).build()
    if resolved_format is InputFormat.VCF:
        return read_vcf(source_path, build).build()
    raise VariantInputError(f"unsupported input format: {resolved_format.value}")


def detect_input_format(path: Path) -> InputFormat:
    lower_name = path.name.lower()
    if lower_name.endswith(".vcf") or lower_name.endswith(".vcf.gz"):
        return InputFormat.VCF
    first_line = _first_nonempty_line(path)
    if first_line.startswith("##fileformat=VCF") or first_line.startswith("#CHROM"):
        return InputFormat.VCF
    try:
        with path.open("r", encoding="utf-8-sig", newline="") as handle:
            reader = csv.reader(handle)
            header = next(reader)
    except (OSError, UnicodeDecodeError, StopIteration, csv.Error) as exc:
        raise VariantInputError(
            f"could not read variant source as CSV or VCF: {path.name}"
        ) from exc
    normalized = {normalize_header(value) for value in header}
    canonical = {_GENOMIC_HEADER_ALIASES.get(value, value) for value in normalized}
    if _GENOMIC_CORE.issubset(canonical):
        return InputFormat.GENOMIC_CSV
    if _LEGACY_REQUIRED.issubset(normalized):
        return InputFormat.LEGACY_PROTEIN_CSV
    raise VariantInputError(
        "could not determine input format; expected legacy protein columns "
        "gene,ref_aa,position,alt_aa, exact genomic columns, or a VCF"
    )


def _first_nonempty_line(path: Path) -> str:
    opener = gzip.open if path.name.lower().endswith(".gz") else open
    try:
        with opener(path, "rt", encoding="utf-8-sig", newline="") as handle:
            for line in handle:
                if line.strip():
                    return line.strip()
    except (OSError, UnicodeDecodeError) as exc:
        raise VariantInputError(f"could not read variant input: {path.name}") from exc
    raise VariantInputError(f"variant input is empty: {path.name}")
