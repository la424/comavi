"""Strict parser for FoldX 5.1 DNAContact outputs.

The command writes residue *sets* for each contact class.  The DNA and protein
rows are not pairwise-aligned; their lengths can differ substantially.  This
parser therefore never constructs protein-nucleotide pairs from row position.
"""

from __future__ import annotations

import hashlib
import re
from pathlib import Path

from .errors import FoldXDNAContactError
from .foldx_contact_models import (
    FoldXDNAContactCoordinateState,
    FoldXDNAContactSection,
    FoldXDNAContactSectionResult,
    FoldXDNAResidueAddress,
    FoldXProteinResidueAddress,
    ParsedFoldXDNAContactOutput,
)

_PROTEIN_TOKEN_RE = re.compile(
    r"^([A-Za-z])([A-Za-z0-9])(-?\d+)([A-Za-z0-9]?)$"
)
_DNA_TOKEN_RE = re.compile(
    r"^([ACGTUacgtu])([A-Za-z0-9])(-?\d+)([A-Za-z0-9]?)$"
)

_SECTION_LAYOUT = (
    (
        "All Contacts between DNA  and Protein",
        FoldXDNAContactSection.ALL_CONTACTS,
        "DNA",
        "Protein",
    ),
    (
        "Specific Contacts between DNA Bases and Protein Backbone",
        FoldXDNAContactSection.SPECIFIC_BASE_BACKBONE,
        "DNA",
        "Protein",
    ),
    (
        "Specific Contacts between DNA Bases and Protein SideChains",
        FoldXDNAContactSection.SPECIFIC_BASE_SIDECHAIN,
        "DNA_SC",
        "Protein_SC",
    ),
    (
        "Non Specific Contacts between DNA Strand and Protein Backbone",
        FoldXDNAContactSection.NONSPECIFIC_STRAND_BACKBONE,
        "DNA",
        "Protein",
    ),
    (
        "Non Specific Contacts between DNA Strand and Protein SideChains",
        FoldXDNAContactSection.NONSPECIFIC_STRAND_SIDECHAIN,
        "DNA_SC",
        "Protein_SC",
    ),
)


def parse_foldx_dnacontact_file(
    path: str | Path,
    *,
    coordinate_state: FoldXDNAContactCoordinateState | str,
) -> ParsedFoldXDNAContactOutput:
    """Parse one FoldX DNAContact output from a regular file."""

    source = Path(path)
    if not source.is_file() or source.is_symlink():
        raise FoldXDNAContactError(
            f"DNAContact output must be a regular file: {source}"
        )
    try:
        data = source.read_bytes()
        text = data.decode("utf-8")
    except (OSError, UnicodeDecodeError) as exc:
        raise FoldXDNAContactError(
            f"could not read DNAContact output: {source}"
        ) from exc
    return parse_foldx_dnacontact_text(
        text,
        coordinate_state=coordinate_state,
        source_file_name=source.name,
        source_sha256=hashlib.sha256(data).hexdigest(),
    )


def parse_foldx_dnacontact_text(
    text: str,
    *,
    coordinate_state: FoldXDNAContactCoordinateState | str,
    source_file_name: str,
    source_sha256: str,
) -> ParsedFoldXDNAContactOutput:
    """Parse a DNAContact text payload under the FoldX 5.1 output contract."""

    lines = [line.rstrip("\r") for line in text.splitlines()]
    nonempty = [(index + 1, line) for index, line in enumerate(lines) if line.strip()]
    if not nonempty:
        raise FoldXDNAContactError("DNAContact output is empty")
    structure_reference = nonempty[0][1].strip()
    cursor = 1
    sections: list[FoldXDNAContactSectionResult] = []
    for heading, section, expected_dna_label, expected_protein_label in _SECTION_LAYOUT:
        if cursor >= len(nonempty):
            raise FoldXDNAContactError(
                f"DNAContact output ended before section {section.value}"
            )
        heading_line_number, observed_heading = nonempty[cursor]
        if observed_heading.strip() != heading:
            raise FoldXDNAContactError(
                f"DNAContact line {heading_line_number} expected heading {heading!r}; "
                f"received {observed_heading.strip()!r}"
            )
        cursor += 1
        if cursor + 1 >= len(nonempty):
            raise FoldXDNAContactError(
                f"DNAContact section {section.value} is missing residue rows"
            )
        dna_line_number, dna_line = nonempty[cursor]
        protein_line_number, protein_line = nonempty[cursor + 1]
        cursor += 2
        dna_label, dna_group, dna_tokens = _parse_row(
            dna_line,
            line_number=dna_line_number,
        )
        protein_label, protein_group, protein_tokens = _parse_row(
            protein_line,
            line_number=protein_line_number,
        )
        if dna_label != expected_dna_label:
            raise FoldXDNAContactError(
                f"DNAContact line {dna_line_number} expected row label "
                f"{expected_dna_label!r}; received {dna_label!r}"
            )
        if protein_label != expected_protein_label:
            raise FoldXDNAContactError(
                f"DNAContact line {protein_line_number} expected row label "
                f"{expected_protein_label!r}; received {protein_label!r}"
            )
        dna_residues = tuple(_parse_dna_token(token) for token in dna_tokens)
        protein_residues = tuple(
            _parse_protein_token(token) for token in protein_tokens
        )
        sections.append(
            FoldXDNAContactSectionResult(
                section=section,
                dna_chain_group=dna_group,
                protein_chain_group=protein_group,
                dna_residues=dna_residues,
                protein_residues=protein_residues,
            )
        )
    if cursor != len(nonempty):
        line_number, line = nonempty[cursor]
        raise FoldXDNAContactError(
            f"unexpected content after final DNAContact section at line "
            f"{line_number}: {line!r}"
        )
    try:
        return ParsedFoldXDNAContactOutput(
            coordinate_state=coordinate_state,
            source_file_name=source_file_name,
            source_sha256=source_sha256,
            structure_reference=structure_reference,
            sections=tuple(sections),
        )
    except ValueError as exc:
        raise FoldXDNAContactError(
            f"DNAContact output violates the parsed-result contract: {exc}"
        ) from exc


def _parse_row(line: str, *, line_number: int) -> tuple[str, str, tuple[str, ...]]:
    fields = line.split("\t")
    if len(fields) < 2:
        raise FoldXDNAContactError(
            f"DNAContact line {line_number} must contain a label and chain group"
        )
    label = fields[0].strip()
    chain_group = fields[1].strip()
    if not label or not chain_group:
        raise FoldXDNAContactError(
            f"DNAContact line {line_number} has an empty label or chain group"
        )
    tokens = tuple(item.strip() for item in fields[2:] if item.strip())
    if len(tokens) != len(set(tokens)):
        raise FoldXDNAContactError(
            f"DNAContact line {line_number} contains duplicate residue tokens"
        )
    return label, chain_group, tokens


def _parse_protein_token(token: str) -> FoldXProteinResidueAddress:
    match = _PROTEIN_TOKEN_RE.fullmatch(token)
    if match is None:
        raise FoldXDNAContactError(
            f"unrecognized FoldX protein residue token: {token!r}"
        )
    amino_acid, chain_id, residue_number, insertion = match.groups()
    try:
        return FoldXProteinResidueAddress(
            token=token,
            amino_acid=amino_acid,
            chain_id=chain_id,
            residue_number=int(residue_number),
            insertion_code=insertion or None,
        )
    except ValueError as exc:
        raise FoldXDNAContactError(
            f"invalid FoldX protein residue token {token!r}: {exc}"
        ) from exc


def _parse_dna_token(token: str) -> FoldXDNAResidueAddress:
    match = _DNA_TOKEN_RE.fullmatch(token)
    if match is None:
        raise FoldXDNAContactError(
            f"unrecognized FoldX DNA residue token: {token!r}"
        )
    base, chain_id, residue_number, insertion = match.groups()
    try:
        return FoldXDNAResidueAddress(
            token=token,
            base=base,
            chain_id=chain_id,
            residue_number=int(residue_number),
            insertion_code=insertion or None,
        )
    except ValueError as exc:
        raise FoldXDNAContactError(
            f"invalid FoldX DNA residue token {token!r}: {exc}"
        ) from exc
