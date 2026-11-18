"""Pinned precomputed GPN-Star score provider.

The production backend uses Polars lazy Parquet scans over either local shards
or immutable ``hf://`` dataset paths. A CSV backend is retained for compact,
reviewable test fixtures and air-gapped mirrors.
"""

from __future__ import annotations

import csv
import importlib.metadata
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

from ..domain import (
    AnnotationResult,
    AnnotationStatus,
    GenomeBuild,
    GenomicAllele,
    GenomicVariantKind,
)
from ..version import GPN_STAR_SPECIFICATION
from .errors import AnnotationError
from .models import AnnotationBundle, AnnotationIssue, AnnotationIssueSeverity

GPN_STAR_DATASET = "songlab/gpn-star-scores"
GPN_STAR_DATASET_REVISION = "5c799b2ec6aa089f0caa8294ae72adb4510f81ae"
GPN_STAR_PROVIDER_VERSION = "1"


@dataclass(frozen=True, slots=True)
class GPNStarScoreSet:
    """One immutable human GPN-Star score family."""

    short_name: str
    model_name: str
    score_set: str
    evolutionary_scope: str


GPN_STAR_SCORE_SETS = (
    GPNStarScoreSet(
        short_name="vertebrate",
        model_name="GPN-Star Vertebrate",
        score_set="gpn-star-hg38-v100-200m",
        evolutionary_scope="100-species vertebrate",
    ),
    GPNStarScoreSet(
        short_name="mammalian",
        model_name="GPN-Star Mammalian",
        score_set="gpn-star-hg38-m447-200m",
        evolutionary_scope="447-species mammalian",
    ),
    GPNStarScoreSet(
        short_name="primate",
        model_name="GPN-Star Primate",
        score_set="gpn-star-hg38-p243-200m",
        evolutionary_scope="243-species primate",
    ),
)


@dataclass(frozen=True, slots=True)
class GPNStarScore:
    """One exact precomputed score-table row."""

    chromosome: str
    position_1based: int
    reference: str
    alternate: str
    llr_calibrated: float
    abs_llr_calibrated: float

    @property
    def key(self) -> tuple[str, int, str, str]:
        return (
            self.chromosome,
            self.position_1based,
            self.reference,
            self.alternate,
        )


class GPNStarReader:
    """Backend interface implemented by CSV and Polars readers."""

    backend_name = "abstract"

    def query(
        self,
        score_set: GPNStarScoreSet,
        alleles: Sequence[GenomicAllele],
    ) -> dict[str, GPNStarScore]:
        raise NotImplementedError


class GPNStarCSVReader(GPNStarReader):
    """Read exact score rows from compact chromosome CSV mirrors."""

    backend_name = "csv_shards"

    def __init__(self, root: str | Path) -> None:
        self.root = Path(root)
        if not self.root.is_dir() or self.root.is_symlink():
            raise AnnotationError(f"GPN-Star CSV root is missing or unsafe: {root}")

    def query(
        self,
        score_set: GPNStarScoreSet,
        alleles: Sequence[GenomicAllele],
    ) -> dict[str, GPNStarScore]:
        wanted = {_allele_key(item): item for item in alleles}
        results: dict[str, GPNStarScore] = {}
        by_chromosome: dict[str, list[GenomicAllele]] = {}
        for allele in alleles:
            by_chromosome.setdefault(_chromosome_token(allele.chromosome), []).append(
                allele
            )
        for chromosome, chromosome_alleles in sorted(by_chromosome.items()):
            path = self._resolve_shard(score_set, chromosome)
            if path is None:
                continue
            with path.open("r", encoding="utf-8-sig", newline="") as handle:
                reader = csv.DictReader(handle)
                required = {
                    "chrom",
                    "pos",
                    "ref",
                    "alt",
                    "llr_calibrated",
                    "abs_llr_calibrated",
                }
                if reader.fieldnames is None or not required.issubset(
                    set(reader.fieldnames)
                ):
                    raise AnnotationError(
                        f"GPN-Star CSV shard lacks required columns: {path}"
                    )
                local_wanted = {
                    _allele_key(item): item for item in chromosome_alleles
                }
                for line_number, row in enumerate(reader, start=2):
                    try:
                        score = _score_from_mapping(row)
                    except (KeyError, TypeError, ValueError) as exc:
                        raise AnnotationError(
                            f"invalid GPN-Star row at {path}:{line_number}: {exc}"
                        ) from exc
                    key = score.key
                    if key not in local_wanted:
                        continue
                    allele = local_wanted[key]
                    if allele.allele_id in results:
                        raise AnnotationError(
                            "GPN-Star score table contains duplicate exact allele row: "
                            f"{allele.canonical_key}"
                        )
                    results[allele.allele_id] = score
        return results

    def _resolve_shard(
        self,
        score_set: GPNStarScoreSet,
        chromosome: str,
    ) -> Path | None:
        candidates = (
            self.root
            / "data"
            / score_set.score_set
            / "llr"
            / f"llr_chr{chromosome}.csv",
            self.root / score_set.score_set / "llr" / f"llr_chr{chromosome}.csv",
            self.root / score_set.score_set / f"llr_chr{chromosome}.csv",
            self.root / f"{score_set.score_set}_llr_chr{chromosome}.csv",
        )
        found = [
            item
            for item in candidates
            if item.is_file() and not item.is_symlink()
        ]
        if len(found) > 1:
            raise AnnotationError(
                "multiple GPN-Star CSV shards matched one chromosome: "
                + ", ".join(str(item) for item in found)
            )
        return found[0] if found else None


class GPNStarPolarsReader(GPNStarReader):
    """Query canonical Parquet shards lazily with optional Polars."""

    backend_name = "polars_parquet"

    def __init__(
        self,
        root: str | None = None,
        *,
        dataset_revision: str = GPN_STAR_DATASET_REVISION,
    ) -> None:
        try:
            import polars as pl  # type: ignore
        except ImportError as exc:
            raise AnnotationError(
                "canonical GPN-Star Parquet lookup requires optional dependency "
                "'polars' (install COMAVI with the annotations extra)"
            ) from exc
        self._pl = pl
        self.root = root
        self.dataset_revision = dataset_revision

    def query(
        self,
        score_set: GPNStarScoreSet,
        alleles: Sequence[GenomicAllele],
    ) -> dict[str, GPNStarScore]:
        pl = self._pl
        rows = []
        for allele in alleles:
            rows.append(
                {
                    "allele_id": allele.allele_id,
                    "chrom": _chromosome_token(allele.chromosome),
                    "pos": allele.position_1based,
                    "ref": allele.reference,
                    "alt": allele.alternate,
                }
            )
        if not rows:
            return {}
        variants = pl.DataFrame(rows)
        results: dict[str, GPNStarScore] = {}
        for chromosome in variants.get_column("chrom").unique(maintain_order=True):
            chromosome_variants = variants.filter(pl.col("chrom") == chromosome)
            positions = chromosome_variants.get_column("pos").unique().to_list()
            path = self._parquet_path(score_set, str(chromosome))
            scores = (
                pl.scan_parquet(path)
                .select(
                    "chrom",
                    "pos",
                    "ref",
                    "alt",
                    "llr_calibrated",
                    "abs_llr_calibrated",
                )
                .filter(pl.col("pos").is_in(positions))
            )
            joined = (
                chromosome_variants.lazy()
                .join(scores, on=["chrom", "pos", "ref", "alt"], how="left")
                .collect(engine="streaming")
            )
            for row in joined.to_dicts():
                llr = row.get("llr_calibrated")
                abs_llr = row.get("abs_llr_calibrated")
                if llr is None or abs_llr is None:
                    continue
                allele_id = str(row["allele_id"])
                if allele_id in results:
                    raise AnnotationError(
                        f"duplicate GPN-Star score row for allele {allele_id}"
                    )
                results[allele_id] = GPNStarScore(
                    chromosome=str(row["chrom"]),
                    position_1based=int(row["pos"]),
                    reference=str(row["ref"]).upper(),
                    alternate=str(row["alt"]).upper(),
                    llr_calibrated=float(llr),
                    abs_llr_calibrated=float(abs_llr),
                )
        return results

    def _parquet_path(self, score_set: GPNStarScoreSet, chromosome: str) -> str:
        relative = Path(
            score_set.score_set,
            "llr",
            f"llr_chr{chromosome}.parquet",
        )
        if not self.root:
            root = (
                f"hf://datasets/{GPN_STAR_DATASET}@{self.dataset_revision}/data"
            )
            return f"{root}/{relative.as_posix()}"
        root_path = Path(self.root)
        if root_path.is_dir():
            candidates = (root_path / "data" / relative, root_path / relative)
            found = [
                item for item in candidates if item.is_file() and not item.is_symlink()
            ]
            if len(found) != 1:
                raise AnnotationError(
                    "expected exactly one local GPN-Star Parquet shard for "
                    f"{score_set.short_name} chromosome {chromosome}; found "
                    f"{len(found)}"
                )
            return str(found[0])
        return f"{self.root.rstrip('/')}/{relative.as_posix()}"



def _select_reader(
    source_root: str | Path | None,
    *,
    source_format: str,
    dataset_revision: str,
) -> GPNStarReader:
    requested = source_format.strip().lower()
    if requested not in {"auto", "csv", "parquet"}:
        raise AnnotationError(
            "GPN-Star source_format must be auto, csv, or parquet"
        )
    if requested == "csv":
        if source_root is None:
            raise AnnotationError("CSV GPN-Star lookup requires source_root")
        return GPNStarCSVReader(source_root)
    if requested == "parquet":
        return GPNStarPolarsReader(
            str(source_root) if source_root is not None else None,
            dataset_revision=dataset_revision,
        )
    if source_root is None:
        return GPNStarPolarsReader(dataset_revision=dataset_revision)
    root_text = str(source_root)
    root_path = Path(root_text)
    if root_path.is_dir():
        csv_present = next(root_path.rglob("*.csv"), None) is not None
        parquet_present = next(root_path.rglob("*.parquet"), None) is not None
        if csv_present and parquet_present:
            raise AnnotationError(
                "GPN-Star source root contains CSV and Parquet files; "
                "specify source_format explicitly"
            )
        if csv_present:
            return GPNStarCSVReader(root_path)
        if parquet_present:
            return GPNStarPolarsReader(
                str(root_path),
                dataset_revision=dataset_revision,
            )
        raise AnnotationError(
            "GPN-Star source root contains no CSV or Parquet score shards"
        )
    return GPNStarPolarsReader(
        root_text,
        dataset_revision=dataset_revision,
    )

def annotate_gpn_star(
    alleles: Sequence[GenomicAllele],
    *,
    input_manifest_sha256: str,
    score_sets: Sequence[GPNStarScoreSet] = GPN_STAR_SCORE_SETS,
    reader: GPNStarReader | None = None,
    source_root: str | Path | None = None,
    source_format: str = "auto",
    dataset_revision: str = GPN_STAR_DATASET_REVISION,
) -> AnnotationBundle:
    """Annotate exact GRCh38 SNVs with pinned precomputed GPN-Star scores."""

    selected = tuple(score_sets)
    if not selected:
        raise AnnotationError("at least one GPN-Star score set is required")
    names = [item.short_name for item in selected]
    if len(names) != len(set(names)):
        raise AnnotationError("GPN-Star score sets must not contain duplicates")
    if reader is None:
        reader = _select_reader(
            source_root,
            source_format=source_format,
            dataset_revision=dataset_revision,
        )

    results: list[AnnotationResult] = []
    issues: list[AnnotationIssue] = []
    eligible: list[GenomicAllele] = []
    for allele in alleles:
        if allele.genome_build is not GenomeBuild.GRCH38:
            for score_set in selected:
                results.append(
                    _status_result(
                        allele,
                        score_set,
                        AnnotationStatus.NOT_AVAILABLE,
                        dataset_revision,
                        "GPN-Star human score tables require GRCh38",
                    )
                )
            continue
        if allele.kind is not GenomicVariantKind.SNV:
            for score_set in selected:
                results.append(
                    _status_result(
                        allele,
                        score_set,
                        AnnotationStatus.UNSUPPORTED_VARIANT_TYPE,
                        dataset_revision,
                        "precomputed GPN-Star VEP score tables support biallelic SNVs",
                    )
                )
            continue
        eligible.append(allele)

    for score_set in selected:
        try:
            found = reader.query(score_set, eligible)
        except AnnotationError as exc:
            issues.append(
                AnnotationIssue(
                    severity=AnnotationIssueSeverity.ERROR,
                    code="gpn_star_query_failed",
                    message=str(exc),
                    model=score_set.model_name,
                )
            )
            for allele in eligible:
                results.append(
                    _status_result(
                        allele,
                        score_set,
                        AnnotationStatus.PROVIDER_ERROR,
                        dataset_revision,
                        str(exc),
                    )
                )
            continue
        for allele in eligible:
            score = found.get(allele.allele_id)
            if score is None:
                results.append(
                    _status_result(
                        allele,
                        score_set,
                        AnnotationStatus.NOT_AVAILABLE,
                        dataset_revision,
                        "exact allele was absent from the selected "
                        "GPN-Star score shard",
                    )
                )
                continue
            expected_key = _allele_key(allele)
            if score.key != expected_key:
                message = (
                    "GPN-Star result did not match the exact requested chromosome, "
                    "position, reference, and alternate allele"
                )
                issues.append(
                    AnnotationIssue(
                        severity=AnnotationIssueSeverity.ERROR,
                        code="gpn_star_identity_mismatch",
                        message=message,
                        variant_id=allele.allele_id,
                        model=score_set.model_name,
                    )
                )
                results.append(
                    _status_result(
                        allele,
                        score_set,
                        AnnotationStatus.PROVIDER_ERROR,
                        dataset_revision,
                        message,
                    )
                )
                continue
            for score_name, value in (
                ("llr_calibrated", score.llr_calibrated),
                ("abs_llr_calibrated", score.abs_llr_calibrated),
            ):
                results.append(
                    AnnotationResult(
                        variant_id=allele.allele_id,
                        provider="GPN-Star",
                        model=score_set.model_name,
                        score_name=score_name,
                        status=AnnotationStatus.SUCCESS,
                        dataset_revision=dataset_revision,
                        numeric_value=value,
                    )
                )

    return AnnotationBundle(
        provider="GPN-Star",
        provider_version=GPN_STAR_PROVIDER_VERSION,
        dataset_revision=dataset_revision,
        input_manifest_sha256=input_manifest_sha256,
        results=tuple(results),
        issues=tuple(issues),
        metadata=(
            ("dataset", GPN_STAR_DATASET),
            ("specification", GPN_STAR_SPECIFICATION),
            ("backend", reader.backend_name),
            ("score_sets", ",".join(item.score_set for item in selected)),
            ("coordinate_system", "GRCh38 one-based"),
            ("join_keys", "chrom,pos,ref,alt"),
            (
                "interpretation",
                "more-negative llr_calibrated indicates greater constraint; "
                "abs_llr_calibrated is independently calibrated",
            ),
        ),
    )


def score_sets_from_names(names: Iterable[str] | None) -> tuple[GPNStarScoreSet, ...]:
    """Resolve CLI short names to immutable score-set declarations."""

    if names is None:
        return GPN_STAR_SCORE_SETS
    lookup = {item.short_name: item for item in GPN_STAR_SCORE_SETS}
    selected = []
    for name in names:
        key = name.strip().lower()
        if key not in lookup:
            raise AnnotationError(
                f"unknown GPN-Star score set {name!r}; choose from "
                + ", ".join(sorted(lookup))
            )
        selected.append(lookup[key])
    return tuple(selected)


def _status_result(
    allele: GenomicAllele,
    score_set: GPNStarScoreSet,
    status: AnnotationStatus,
    dataset_revision: str,
    reason: str,
) -> AnnotationResult:
    return AnnotationResult(
        variant_id=allele.allele_id,
        provider="GPN-Star",
        model=score_set.model_name,
        score_name="provider_status",
        status=status,
        dataset_revision=dataset_revision,
        failure_reason=reason,
    )


def _allele_key(allele: GenomicAllele) -> tuple[str, int, str, str]:
    return (
        _chromosome_token(allele.chromosome),
        allele.position_1based,
        allele.reference,
        allele.alternate,
    )


def _chromosome_token(chromosome: str) -> str:
    token = chromosome[3:] if chromosome.lower().startswith("chr") else chromosome
    return "MT" if token.upper() in {"M", "MT"} else token.upper()


def _score_from_mapping(row: dict[str, object]) -> GPNStarScore:
    return GPNStarScore(
        chromosome=_chromosome_token(str(row["chrom"])),
        position_1based=int(row["pos"]),
        reference=str(row["ref"]).upper(),
        alternate=str(row["alt"]).upper(),
        llr_calibrated=float(row["llr_calibrated"]),
        abs_llr_calibrated=float(row["abs_llr_calibrated"]),
    )


def installed_polars_version() -> str | None:
    try:
        return importlib.metadata.version("polars")
    except importlib.metadata.PackageNotFoundError:
        return None
