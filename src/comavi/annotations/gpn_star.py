"""Pinned precomputed GPN-Star score provider.

The production backend uses Polars lazy Parquet scans over either local shards
or immutable ``hf://`` dataset paths. A CSV backend is retained for compact,
reviewable test fixtures and air-gapped mirrors.
"""

from __future__ import annotations

import csv
import importlib.metadata
import math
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
# The release commit identifies the public release metadata and manifest.  The
# Parquet artifact revision identifies the immutable canonical score shards.
# Both are recorded because the dataset card explicitly distinguishes them.
GPN_STAR_RELEASE_REVISION = "cdaa131f2a105fae804ffdba9c67a7f128e69f70"
GPN_STAR_PARQUET_REVISION = "5c799b2ec6aa089f0caa8294ae72adb4510f81ae"
# Backwards-compatible name used by the initial v8 provider API.
GPN_STAR_DATASET_REVISION = GPN_STAR_PARQUET_REVISION
GPN_STAR_PROVIDER_VERSION = "2"
GPN_STAR_VALIDATED_POLARS_MIN = (1, 42, 1)
GPN_STAR_VALIDATED_POLARS_MAX_EXCLUSIVE = (2, 0, 0)
GPN_STAR_SENTINEL = {
    "chrom": "21",
    "pos": 5_010_065,
    "ref": "T",
    "alt": "A",
    "llr_calibrated": -1.774,
    "abs_llr_calibrated": 1.774,
}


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
    """Query canonical Parquet shards with a validated Polars 1.x backend.

    The first public macOS validation installed Polars 2.1.0 and returned an
    empty exact-allele match for a row that is present in the official GPN-Star
    release.  Until Polars 2.x is validated against the immutable sentinel row,
    COMAVI fails closed rather than converting a backend problem into a false
    ``not_available`` result.
    """

    backend_name = "polars_parquet"

    def __init__(
        self,
        root: str | None = None,
        *,
        dataset_revision: str = GPN_STAR_DATASET_REVISION,
        validate_remote_backend: bool = True,
        polars_module: object | None = None,
    ) -> None:
        if polars_module is None:
            try:
                import polars as pl  # type: ignore
            except ImportError as exc:
                raise AnnotationError(
                    "canonical GPN-Star Parquet lookup requires optional "
                    "dependency 'polars' (install COMAVI with the annotations "
                    "extra)"
                ) from exc
        else:
            pl = polars_module
        version = str(getattr(pl, "__version__", "unknown"))
        _validate_polars_version(version)
        self._pl = pl
        self.root = root
        self.dataset_revision = dataset_revision
        self.polars_version = version
        self.validate_remote_backend = bool(validate_remote_backend)
        self._backend_validated = False

    @property
    def is_remote(self) -> bool:
        return self.root is None or str(self.root).startswith("hf://")

    @property
    def backend_validation_status(self) -> str:
        if not self.is_remote:
            return "local_source_not_remote_sentinel_tested"
        return "passed" if self._backend_validated else "pending"

    def query(
        self,
        score_set: GPNStarScoreSet,
        alleles: Sequence[GenomicAllele],
    ) -> dict[str, GPNStarScore]:
        if not alleles:
            return {}
        if self.is_remote and self.validate_remote_backend:
            self._validate_remote_sentinel()

        by_chromosome: dict[str, list[GenomicAllele]] = {}
        for allele in alleles:
            by_chromosome.setdefault(_chromosome_token(allele.chromosome), []).append(
                allele
            )

        results: dict[str, GPNStarScore] = {}
        for chromosome, chromosome_alleles in sorted(by_chromosome.items()):
            positions = sorted({item.position_1based for item in chromosome_alleles})
            rows = self._read_score_rows(score_set, chromosome, positions)
            exact = _index_score_rows(rows)
            for allele in chromosome_alleles:
                score = exact.get(_allele_key(allele))
                if score is None:
                    continue
                if allele.allele_id in results:
                    raise AnnotationError(
                        f"duplicate GPN-Star score row for allele {allele.allele_id}"
                    )
                results[allele.allele_id] = score
        return results

    def _read_score_rows(
        self,
        score_set: GPNStarScoreSet,
        chromosome: str,
        positions: Sequence[int],
    ) -> list[dict[str, object]]:
        pl = self._pl
        path = self._parquet_path(score_set, chromosome)
        try:
            frame = (
                pl.scan_parquet(path)
                .select(
                    "chrom",
                    "pos",
                    "ref",
                    "alt",
                    "llr_calibrated",
                    "abs_llr_calibrated",
                )
                .filter(pl.col("pos").is_in(list(positions)))
                .collect(engine="streaming")
            )
        except Exception as exc:  # optional backend exceptions vary by version
            raise AnnotationError(
                "GPN-Star Parquet query failed for "
                f"{score_set.short_name} chromosome {chromosome}: {exc}"
            ) from exc
        rows = frame.to_dicts()
        if not isinstance(rows, list):
            raise AnnotationError("GPN-Star Polars backend returned a non-list result")
        return rows

    def _validate_remote_sentinel(self) -> None:
        if self._backend_validated:
            return
        score_set = next(
            item for item in GPN_STAR_SCORE_SETS if item.short_name == "mammalian"
        )
        sentinel = GPN_STAR_SENTINEL
        rows = self._read_score_rows(
            score_set,
            str(sentinel["chrom"]),
            [int(sentinel["pos"])],
        )
        exact = _index_score_rows(rows)
        key = (
            str(sentinel["chrom"]),
            int(sentinel["pos"]),
            str(sentinel["ref"]),
            str(sentinel["alt"]),
        )
        score = exact.get(key)
        if score is None:
            raise AnnotationError(
                "GPN-Star remote backend self-test failed: the official "
                "mammalian sentinel 21:5010065 T>A was not returned. This is "
                "a backend/read-path failure, not evidence that a requested "
                "variant is absent."
            )
        if not math.isclose(
            score.llr_calibrated,
            float(sentinel["llr_calibrated"]),
            rel_tol=0.0,
            abs_tol=0.002,
        ) or not math.isclose(
            score.abs_llr_calibrated,
            float(sentinel["abs_llr_calibrated"]),
            rel_tol=0.0,
            abs_tol=0.002,
        ):
            raise AnnotationError(
                "GPN-Star remote backend self-test returned unexpected sentinel "
                "values; refusing annotation until the pinned release is "
                "revalidated"
            )
        self._backend_validated = True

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



def _validate_polars_version(version: str) -> None:
    try:
        numeric = tuple(int(part) for part in version.split(".")[:3])
    except ValueError as exc:
        raise AnnotationError(
            f"could not determine a validated Polars version from {version!r}"
        ) from exc
    numeric = numeric + (0,) * (3 - len(numeric))
    if not (
        GPN_STAR_VALIDATED_POLARS_MIN
        <= numeric
        < GPN_STAR_VALIDATED_POLARS_MAX_EXCLUSIVE
    ):
        raise AnnotationError(
            "GPN-Star remote lookup is validated with "
            "polars>=1.42.1,<2. The installed version is "
            f"{version}. Polars 2.x is blocked because live validation showed "
            "a false missing-allele result for an official sentinel row."
        )


def _index_score_rows(
    rows: Sequence[dict[str, object]],
) -> dict[tuple[str, int, str, str], GPNStarScore]:
    indexed: dict[tuple[str, int, str, str], GPNStarScore] = {}
    for index, row in enumerate(rows, start=1):
        try:
            score = _score_from_mapping(row)
        except (KeyError, TypeError, ValueError) as exc:
            raise AnnotationError(
                f"invalid GPN-Star Parquet row {index}: {exc}"
            ) from exc
        if not math.isfinite(score.llr_calibrated) or not math.isfinite(
            score.abs_llr_calibrated
        ):
            raise AnnotationError(
                f"non-finite GPN-Star score at {score.key}"
            )
        if score.key in indexed:
            raise AnnotationError(
                "GPN-Star score table contains duplicate exact allele row: "
                f"{score.key}"
            )
        indexed[score.key] = score
    return indexed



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
            ("release_revision", GPN_STAR_RELEASE_REVISION),
            ("parquet_revision", dataset_revision),
            ("polars_version", str(getattr(reader, "polars_version", "not_used"))),
            (
                "backend_validation",
                str(getattr(reader, "backend_validation_status", "not_applicable")),
            ),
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


def polars_version_is_validated(version: str | None) -> bool:
    """Return whether a Polars version is within the live-tested range."""

    if version is None:
        return False
    try:
        _validate_polars_version(version)
    except AnnotationError:
        return False
    return True


def installed_polars_version() -> str | None:
    try:
        return importlib.metadata.version("polars")
    except importlib.metadata.PackageNotFoundError:
        return None
