"""Shared input-normalization helpers."""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

from ..domain import ConsequenceType, GenomeBuild, SequenceAccession
from ..domain.common import DomainValidationError, coerce_enum

_HEADER_CLEAN_RE = re.compile(r"[^a-z0-9#]+")


_CONSEQUENCE_ALIASES: dict[str, ConsequenceType] = {
    "missense": ConsequenceType.MISSENSE,
    "missense_variant": ConsequenceType.MISSENSE,
    "stop_gain": ConsequenceType.STOP_GAIN,
    "stop_gained": ConsequenceType.STOP_GAIN,
    "nonsense": ConsequenceType.STOP_GAIN,
    "frameshift": ConsequenceType.FRAMESHIFT,
    "frameshift_variant": ConsequenceType.FRAMESHIFT,
    "inframe_insertion": ConsequenceType.INFRAME_INSERTION,
    "in_frame_insertion": ConsequenceType.INFRAME_INSERTION,
    "inframe_deletion": ConsequenceType.INFRAME_DELETION,
    "in_frame_deletion": ConsequenceType.INFRAME_DELETION,
    "splice": ConsequenceType.SPLICE,
    "splice_acceptor_variant": ConsequenceType.SPLICE,
    "splice_donor_variant": ConsequenceType.SPLICE,
    "splice_region_variant": ConsequenceType.SPLICE,
    "synonymous": ConsequenceType.SYNONYMOUS,
    "synonymous_variant": ConsequenceType.SYNONYMOUS,
    "noncoding": ConsequenceType.NONCODING,
    "non_coding": ConsequenceType.NONCODING,
    "non_coding_transcript_exon_variant": ConsequenceType.NONCODING,
    "intron_variant": ConsequenceType.NONCODING,
    "intergenic_variant": ConsequenceType.NONCODING,
    "upstream_gene_variant": ConsequenceType.NONCODING,
    "downstream_gene_variant": ConsequenceType.NONCODING,
    "5_prime_utr_variant": ConsequenceType.NONCODING,
    "3_prime_utr_variant": ConsequenceType.NONCODING,
    "other": ConsequenceType.OTHER,
}


_BUILD_ALIASES: dict[str, GenomeBuild] = {
    "grch37": GenomeBuild.GRCH37,
    "hg19": GenomeBuild.GRCH37,
    "b37": GenomeBuild.GRCH37,
    "37": GenomeBuild.GRCH37,
    "grch38": GenomeBuild.GRCH38,
    "hg38": GenomeBuild.GRCH38,
    "b38": GenomeBuild.GRCH38,
    "38": GenomeBuild.GRCH38,
}


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def normalize_header(value: str) -> str:
    cleaned = value.strip().lower().lstrip("\ufeff")
    cleaned = _HEADER_CLEAN_RE.sub("_", cleaned).strip("_")
    return cleaned


def clean_optional(value: object | None) -> str | None:
    if value is None:
        return None
    cleaned = str(value).strip()
    if not cleaned or cleaned == ".":
        return None
    return cleaned


def parse_positive_int(value: object, field_name: str) -> int:
    text = str(value).strip()
    if not text:
        raise DomainValidationError(f"{field_name} must not be empty")
    if not re.fullmatch(r"[0-9]+", text):
        raise DomainValidationError(f"{field_name} must be a positive integer")
    parsed = int(text)
    if parsed <= 0:
        raise DomainValidationError(f"{field_name} must be a positive integer")
    return parsed


def parse_genome_build(value: GenomeBuild | str) -> GenomeBuild:
    if isinstance(value, GenomeBuild):
        return value
    cleaned = (
        str(value)
        .strip()
        .lower()
        .replace("_", "")
        .replace("-", "")
        .replace(".", "")
    )
    if cleaned in _BUILD_ALIASES:
        return _BUILD_ALIASES[cleaned]
    if re.fullmatch(r"grch37(?:p[0-9]+)?", cleaned) or cleaned == "hs37d5":
        return GenomeBuild.GRCH37
    if re.fullmatch(r"grch38(?:p[0-9]+)?", cleaned):
        return GenomeBuild.GRCH38
    try:
        return coerce_enum(value, GenomeBuild, "genome_build")
    except DomainValidationError as exc:
        raise DomainValidationError(
            "genome_build must identify GRCh37/hg19 or GRCh38/hg38"
        ) from exc


def parse_consequence_type(value: str) -> ConsequenceType:
    cleaned = normalize_header(value)
    if cleaned in _CONSEQUENCE_ALIASES:
        return _CONSEQUENCE_ALIASES[cleaned]
    try:
        return coerce_enum(cleaned, ConsequenceType, "consequence_type")
    except DomainValidationError as exc:
        raise DomainValidationError(
            f"unsupported consequence_type: {value!r}"
        ) from exc


def reconcile_accession_and_hgvs(
    accession_value: str,
    hgvs_value: str,
    *,
    allowed_prefixes: tuple[str, ...],
    identity_label: str,
    allow_cross_namespace_prefix: bool = False,
) -> tuple[SequenceAccession, str, tuple[str, ...]]:
    """Reconcile a separate accession with an optional HGVS accession prefix."""

    accession = SequenceAccession(accession_value)
    text = hgvs_value.strip()
    if not text:
        raise DomainValidationError("HGVS value must not be empty")
    actions: list[str] = []
    if ":" in text:
        prefix_text, component = text.rsplit(":", 1)
        prefix_accession = SequenceAccession(prefix_text)
        same_accession = prefix_accession.accession == accession.accession
        if not same_accession:
            source_namespace = _accession_namespace(prefix_accession.accession)
            target_namespace = _accession_namespace(accession.accession)
            cross_namespace = (
                allow_cross_namespace_prefix
                and source_namespace is not None
                and target_namespace is not None
                and source_namespace != target_namespace
            )
            if not cross_namespace:
                raise DomainValidationError(
                    f"{identity_label} accession disagrees with the HGVS prefix"
                )
            actions.append(
                f"{identity_label}_hgvs_prefix_uses_different_accession_namespace"
            )
        if same_accession:
            if (
                prefix_accession.version is not None
                and accession.version is not None
                and prefix_accession.version != accession.version
            ):
                raise DomainValidationError(
                    f"{identity_label} accession version disagrees with the HGVS prefix"
                )
            if accession.version is None and prefix_accession.version is not None:
                accession = prefix_accession
                actions.append(
                    f"filled_{identity_label}_version_from_hgvs_prefix"
                )
        actions.append(f"stripped_{identity_label}_hgvs_accession_prefix")
    else:
        component = text
    if not any(component.startswith(prefix) for prefix in allowed_prefixes):
        allowed = " or ".join(allowed_prefixes)
        raise DomainValidationError(
            f"HGVS value must contain a {allowed} component"
        )
    return accession, component, tuple(actions)



def _accession_namespace(accession: str) -> str | None:
    upper = accession.upper()
    if upper.startswith(("NM_", "NR_", "XM_", "XR_")):
        return "refseq_transcript"
    if upper.startswith(("NP_", "XP_", "YP_", "WP_")):
        return "refseq_protein"
    if upper.startswith("ENST"):
        return "ensembl_transcript"
    if upper.startswith("ENSP"):
        return "ensembl_protein"
    if re.fullmatch(r"[A-Z0-9]{6}(?:-[0-9]+)?", upper):
        return "uniprot"
    if re.fullmatch(r"[A-Z0-9]{10}(?:-[0-9]+)?", upper):
        return "uniprot"
    return None

def minimally_normalize_vcf_alleles(
    position_1based: int,
    reference: str,
    alternate: str,
) -> tuple[int, str, str, tuple[str, ...]]:
    """Return a minimal VCF representation without reference-based left alignment.

    Common suffixes and prefixes are trimmed while retaining at least one base
    in both alleles, as required by VCF. Repeat-context left alignment is not
    attempted because it requires an explicit reference genome.
    """

    position = position_1based
    ref = reference.strip().upper()
    alt = alternate.strip().upper()
    actions: list[str] = []

    original = (position, ref, alt)
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref = ref[:-1]
        alt = alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref = ref[1:]
        alt = alt[1:]
        position += 1
    if (position, ref, alt) != original:
        actions.append("trimmed_common_vcf_context")
    if len(ref) != len(alt):
        actions.append("not_reference_left_aligned")
    return position, ref, alt, tuple(actions)
