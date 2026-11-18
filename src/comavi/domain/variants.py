"""Relational genomic, transcript, and protein variant identities."""

from __future__ import annotations

import re
from dataclasses import dataclass, field

from .common import (
    DomainValidationError,
    JsonRecordMixin,
    coerce_enum,
    require_nonempty,
    stable_identifier,
)
from .enums import ConsequenceType, GenomeBuild, GenomicVariantKind

_DNA_ALLELE_RE = re.compile(r"^[ACGT]+$")
_AA_ALPHABET = frozenset("ACDEFGHIKLMNPQRSTVWYOU")


def normalize_chromosome(value: str) -> str:
    chromosome = require_nonempty(value, "chromosome")
    if chromosome.lower().startswith("chr"):
        chromosome = chromosome[3:]
    chromosome = chromosome.upper()
    if chromosome == "M":
        chromosome = "MT"
    allowed = {str(index) for index in range(1, 23)} | {"X", "Y", "MT"}
    if chromosome not in allowed:
        raise DomainValidationError(
            "chromosome must be one of 1-22, X, Y, MT, with optional 'chr' prefix"
        )
    return "chrM" if chromosome == "MT" else f"chr{chromosome}"


def _normalize_dna_allele(value: str, field_name: str) -> str:
    allele = require_nonempty(value, field_name).upper()
    if not _DNA_ALLELE_RE.fullmatch(allele):
        raise DomainValidationError(
            f"{field_name} must be an explicit DNA allele containing only A, C, G, or T"
        )
    return allele


def _normalize_amino_acid(value: str, field_name: str, allow_stop: bool = False) -> str:
    residue = require_nonempty(value, field_name).upper()
    allowed = _AA_ALPHABET | ({"*"} if allow_stop else set())
    if len(residue) != 1 or residue not in allowed:
        suffix = " or '*'" if allow_stop else ""
        raise DomainValidationError(
            f"{field_name} must be a supported one-letter amino-acid code{suffix}"
        )
    return residue


@dataclass(frozen=True, slots=True)
class SequenceAccession(JsonRecordMixin):
    """Version-aware transcript or protein accession."""

    accession: str
    version: int | None = None

    def __post_init__(self) -> None:
        accession = require_nonempty(self.accession, "accession")
        parsed_version = self.version
        if "." in accession:
            root, suffix = accession.rsplit(".", 1)
            if suffix.isdigit():
                if parsed_version is not None and parsed_version != int(suffix):
                    raise DomainValidationError(
                        "accession suffix and explicit version disagree"
                    )
                accession = root
                parsed_version = int(suffix)
        if parsed_version is not None and parsed_version <= 0:
            raise DomainValidationError("accession version must be positive")
        object.__setattr__(self, "accession", accession)
        object.__setattr__(self, "version", parsed_version)

    @property
    def display(self) -> str:
        return (
            f"{self.accession}.{self.version}"
            if self.version is not None
            else self.accession
        )

    def __str__(self) -> str:
        return self.display


@dataclass(frozen=True, slots=True)
class GenomicAllele(JsonRecordMixin):
    """An exact, VCF-compatible genomic allele on a named reference build."""

    genome_build: GenomeBuild
    chromosome: str
    position_1based: int
    reference: str
    alternate: str
    allele_id: str = field(init=False)

    def __post_init__(self) -> None:
        genome_build = coerce_enum(self.genome_build, GenomeBuild, "genome_build")
        chromosome = normalize_chromosome(self.chromosome)
        reference = _normalize_dna_allele(self.reference, "reference")
        alternate = _normalize_dna_allele(self.alternate, "alternate")
        if self.position_1based <= 0:
            raise DomainValidationError("position_1based must be positive")
        if reference == alternate:
            raise DomainValidationError("reference and alternate alleles must differ")
        object.__setattr__(self, "genome_build", genome_build)
        object.__setattr__(self, "chromosome", chromosome)
        object.__setattr__(self, "reference", reference)
        object.__setattr__(self, "alternate", alternate)
        object.__setattr__(
            self,
            "allele_id",
            stable_identifier(
                "ga",
                genome_build.value,
                chromosome,
                self.position_1based,
                reference,
                alternate,
            ),
        )

    @property
    def kind(self) -> GenomicVariantKind:
        ref_len = len(self.reference)
        alt_len = len(self.alternate)
        if ref_len == alt_len == 1:
            return GenomicVariantKind.SNV
        if ref_len == alt_len:
            return GenomicVariantKind.MNV
        if ref_len == 1 and alt_len > 1:
            return GenomicVariantKind.INSERTION
        if ref_len > 1 and alt_len == 1:
            return GenomicVariantKind.DELETION
        return GenomicVariantKind.INDEL

    @property
    def canonical_key(self) -> str:
        return ":".join(
            (
                self.genome_build.value,
                self.chromosome,
                str(self.position_1based),
                self.reference,
                self.alternate,
            )
        )


@dataclass(frozen=True, slots=True)
class TranscriptConsequence(JsonRecordMixin):
    """A transcript-specific consequence of an exact genomic allele."""

    allele_id: str
    gene: str
    transcript: SequenceAccession
    consequence_type: ConsequenceType
    hgvsc: str
    consequence_id: str = field(init=False)

    def __post_init__(self) -> None:
        allele_id = require_nonempty(self.allele_id, "allele_id")
        gene = require_nonempty(self.gene, "gene").upper()
        consequence_type = coerce_enum(
            self.consequence_type, ConsequenceType, "consequence_type"
        )
        hgvsc = require_nonempty(self.hgvsc, "hgvsc")
        if not hgvsc.startswith("c.") and not hgvsc.startswith("n."):
            raise DomainValidationError("hgvsc must begin with 'c.' or 'n.'")
        object.__setattr__(self, "allele_id", allele_id)
        object.__setattr__(self, "gene", gene)
        object.__setattr__(self, "hgvsc", hgvsc)
        object.__setattr__(self, "consequence_type", consequence_type)
        object.__setattr__(
            self,
            "consequence_id",
            stable_identifier(
                "tc",
                allele_id,
                gene,
                self.transcript.display,
                consequence_type.value,
                hgvsc,
            ),
        )


@dataclass(frozen=True, slots=True)
class ProteinSubstitution(JsonRecordMixin):
    """A protein-only missense identity accepted by legacy/public inputs."""

    gene: str
    reference_amino_acid: str
    protein_position: int
    alternate_amino_acid: str
    protein_accession: SequenceAccession | None = None
    submitted_label: str | None = None
    variant_id: str = field(init=False)

    def __post_init__(self) -> None:
        gene = require_nonempty(self.gene, "gene").upper()
        reference = _normalize_amino_acid(
            self.reference_amino_acid, "reference_amino_acid"
        )
        alternate = _normalize_amino_acid(
            self.alternate_amino_acid, "alternate_amino_acid"
        )
        if self.protein_position <= 0:
            raise DomainValidationError("protein_position must be positive")
        if reference == alternate:
            raise DomainValidationError(
                "reference and alternate amino acids must differ"
            )
        accession = self.protein_accession.display if self.protein_accession else ""
        object.__setattr__(self, "gene", gene)
        object.__setattr__(self, "reference_amino_acid", reference)
        object.__setattr__(self, "alternate_amino_acid", alternate)
        if self.submitted_label is not None:
            object.__setattr__(
                self,
                "submitted_label",
                require_nonempty(self.submitted_label, "submitted_label"),
            )
        object.__setattr__(
            self,
            "variant_id",
            stable_identifier(
                "pv",
                gene,
                accession,
                reference,
                self.protein_position,
                alternate,
            ),
        )

    @property
    def hgvsp_short(self) -> str:
        return (
            f"p.{self.reference_amino_acid}"
            f"{self.protein_position}{self.alternate_amino_acid}"
        )


@dataclass(frozen=True, slots=True)
class ProteinConsequence(JsonRecordMixin):
    """A protein consequence linked to one transcript consequence."""

    transcript_consequence_id: str
    gene: str
    protein: SequenceAccession
    consequence_type: ConsequenceType
    hgvsp: str
    reference_amino_acid: str | None = None
    protein_position: int | None = None
    alternate_amino_acid: str | None = None
    protein_consequence_id: str = field(init=False)

    def __post_init__(self) -> None:
        transcript_id = require_nonempty(
            self.transcript_consequence_id, "transcript_consequence_id"
        )
        gene = require_nonempty(self.gene, "gene").upper()
        consequence_type = coerce_enum(
            self.consequence_type, ConsequenceType, "consequence_type"
        )
        hgvsp = require_nonempty(self.hgvsp, "hgvsp")
        if not hgvsp.startswith("p."):
            raise DomainValidationError("hgvsp must begin with 'p.'")

        reference = self.reference_amino_acid
        alternate = self.alternate_amino_acid
        position = self.protein_position
        if consequence_type is ConsequenceType.MISSENSE:
            if reference is None or alternate is None or position is None:
                raise DomainValidationError(
                    "missense consequences require reference, position, and alternate amino acids"
                )
            reference = _normalize_amino_acid(reference, "reference_amino_acid")
            alternate = _normalize_amino_acid(alternate, "alternate_amino_acid")
            if reference == alternate:
                raise DomainValidationError(
                    "reference and alternate amino acids must differ"
                )
        else:
            if reference is not None:
                reference = _normalize_amino_acid(reference, "reference_amino_acid")
            if alternate is not None:
                alternate = _normalize_amino_acid(
                    alternate, "alternate_amino_acid", allow_stop=True
                )
        if position is not None and position <= 0:
            raise DomainValidationError("protein_position must be positive")

        object.__setattr__(self, "transcript_consequence_id", transcript_id)
        object.__setattr__(self, "gene", gene)
        object.__setattr__(self, "hgvsp", hgvsp)
        object.__setattr__(self, "consequence_type", consequence_type)
        object.__setattr__(self, "reference_amino_acid", reference)
        object.__setattr__(self, "alternate_amino_acid", alternate)
        object.__setattr__(
            self,
            "protein_consequence_id",
            stable_identifier(
                "pc",
                transcript_id,
                gene,
                self.protein.display,
                consequence_type.value,
                hgvsp,
            ),
        )

    @property
    def is_structurally_scorable_missense(self) -> bool:
        return (
            self.consequence_type is ConsequenceType.MISSENSE
            and self.reference_amino_acid is not None
            and self.protein_position is not None
            and self.alternate_amino_acid is not None
        )
