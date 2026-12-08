"""Load normalized identities from a verified COMAVI variant bundle."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import TypeVar

from ..domain import (
    GenomicAllele,
    GenomeBuild,
    ProteinSubstitution,
    SequenceAccession,
)
from .errors import AnnotationError

_Identity = TypeVar("_Identity")


class _VerifiedIdentities(tuple):
    """Tuple-like identity collection carrying its manifest identity."""

    manifest_sha256: str

    def __new__(
        cls,
        identities: tuple[_Identity, ...],
        manifest_sha256: str,
    ):
        instance = super().__new__(cls, identities)
        instance.manifest_sha256 = manifest_sha256
        return instance


class VerifiedGenomicAlleles(_VerifiedIdentities):
    """Exact genomic alleles from one hash-verified normalization bundle."""


class VerifiedProteinSubstitutions(_VerifiedIdentities):
    """Protein substitutions from one hash-verified normalization bundle."""


def load_verified_genomic_alleles(
    normalization_directory: str | Path,
) -> VerifiedGenomicAlleles:
    """Verify one normalization bundle and load exact genomic alleles."""

    root, manifest_sha256 = _verify_normalization_bundle(normalization_directory)
    allele_path = root / "genomic_alleles.jsonl"
    alleles: list[GenomicAllele] = []
    seen: set[str] = set()
    for line_number, value in _read_jsonl(allele_path):
        try:
            allele = GenomicAllele(
                genome_build=GenomeBuild(value["genome_build"]),
                chromosome=str(value["chromosome"]),
                position_1based=int(value["position_1based"]),
                reference=str(value["reference"]),
                alternate=str(value["alternate"]),
            )
        except (KeyError, TypeError, ValueError) as exc:
            raise AnnotationError(
                f"invalid genomic allele at {allele_path}:{line_number}: {exc}"
            ) from exc
        if value.get("allele_id") != allele.allele_id:
            raise AnnotationError(
                f"genomic allele identity mismatch at {allele_path}:{line_number}"
            )
        if allele.allele_id in seen:
            raise AnnotationError(
                f"duplicate genomic allele identity: {allele.allele_id}"
            )
        seen.add(allele.allele_id)
        alleles.append(allele)
    return VerifiedGenomicAlleles(tuple(alleles), manifest_sha256)


def load_verified_protein_substitutions(
    normalization_directory: str | Path,
) -> VerifiedProteinSubstitutions:
    """Verify one normalization bundle and load protein-only substitutions."""

    root, manifest_sha256 = _verify_normalization_bundle(normalization_directory)
    substitution_path = root / "protein_substitutions.jsonl"
    substitutions: list[ProteinSubstitution] = []
    seen: set[str] = set()
    for line_number, value in _read_jsonl(substitution_path):
        accession_value = value.get("protein_accession")
        accession = None
        if accession_value is not None:
            if not isinstance(accession_value, dict):
                raise AnnotationError(
                    "protein_accession must be an object at "
                    f"{substitution_path}:{line_number}"
                )
            try:
                accession = SequenceAccession(
                    accession=str(accession_value["accession"]),
                    version=(
                        int(accession_value["version"])
                        if accession_value.get("version") is not None
                        else None
                    ),
                )
            except (KeyError, TypeError, ValueError) as exc:
                raise AnnotationError(
                    "invalid protein accession at "
                    f"{substitution_path}:{line_number}: {exc}"
                ) from exc
        try:
            substitution = ProteinSubstitution(
                gene=str(value["gene"]),
                reference_amino_acid=str(value["reference_amino_acid"]),
                protein_position=int(value["protein_position"]),
                alternate_amino_acid=str(value["alternate_amino_acid"]),
                protein_accession=accession,
                submitted_label=(
                    str(value["submitted_label"])
                    if value.get("submitted_label") is not None
                    else None
                ),
            )
        except (KeyError, TypeError, ValueError) as exc:
            raise AnnotationError(
                "invalid protein substitution at "
                f"{substitution_path}:{line_number}: {exc}"
            ) from exc
        if value.get("variant_id") != substitution.variant_id:
            raise AnnotationError(
                "protein substitution identity mismatch at "
                f"{substitution_path}:{line_number}"
            )
        if substitution.variant_id in seen:
            raise AnnotationError(
                f"duplicate protein substitution identity: {substitution.variant_id}"
            )
        seen.add(substitution.variant_id)
        substitutions.append(substitution)
    return VerifiedProteinSubstitutions(tuple(substitutions), manifest_sha256)


def _verify_normalization_bundle(
    normalization_directory: str | Path,
) -> tuple[Path, str]:
    root = Path(normalization_directory)
    if not root.is_dir() or root.is_symlink():
        raise AnnotationError(
            f"normalization bundle is missing or unsafe: {root}"
        )
    manifest_path = root / "normalization_manifest.json"
    manifest = _read_json(manifest_path)
    if not str(manifest.get("engine_version", "")).startswith(("8.", "9.")):
        raise AnnotationError("annotation requires a COMAVI v8/v9 normalization bundle")
    hashes = manifest.get("output_sha256")
    if not isinstance(hashes, dict) or not hashes:
        raise AnnotationError("normalization manifest has no output hash registry")
    expected_names = set(hashes) | {manifest_path.name}
    entries = list(root.iterdir())
    unsafe = sorted(
        item.name for item in entries if item.is_symlink() or not item.is_file()
    )
    if unsafe:
        raise AnnotationError(
            "normalization bundle contains non-file or symbolic-link entries: "
            + ", ".join(unsafe)
        )
    actual_names = {item.name for item in entries}
    if actual_names != expected_names:
        raise AnnotationError(
            "normalization bundle contents differ from the manifest; "
            f"extra={sorted(actual_names - expected_names)}, "
            f"missing={sorted(expected_names - actual_names)}"
        )
    for name, expected_hash in hashes.items():
        if not isinstance(name, str) or not isinstance(expected_hash, str):
            raise AnnotationError("invalid normalization hash registry entry")
        if _sha256_file(root / name) != expected_hash:
            raise AnnotationError(
                f"normalization file failed SHA-256 verification: {name}"
            )
    return root, _sha256_file(manifest_path)


def _read_json(path: Path) -> dict[str, object]:
    if not path.is_file() or path.is_symlink():
        raise AnnotationError(f"missing or unsafe JSON file: {path}")
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise AnnotationError(f"could not read JSON file: {path}") from exc
    if not isinstance(value, dict):
        raise AnnotationError(f"JSON file must contain an object: {path}")
    return value


def _read_jsonl(path: Path):
    if not path.is_file() or path.is_symlink():
        raise AnnotationError(f"missing or unsafe JSONL file: {path}")
    try:
        lines = path.read_text(encoding="utf-8").splitlines()
    except OSError as exc:
        raise AnnotationError(f"could not read JSONL file: {path}") from exc
    for line_number, line in enumerate(lines, start=1):
        if not line.strip():
            continue
        try:
            value = json.loads(line)
        except json.JSONDecodeError as exc:
            raise AnnotationError(f"invalid JSONL at {path}:{line_number}") from exc
        if not isinstance(value, dict):
            raise AnnotationError(
                f"JSONL record must be an object at {path}:{line_number}"
            )
        yield line_number, value


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()
