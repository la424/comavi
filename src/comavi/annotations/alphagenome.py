"""Optional AlphaGenome Atlas annotation provider.

The adapter deliberately uses the official client package and never constructs
an undocumented REST payload. Missing packages and credentials become explicit
annotation statuses rather than aborting structural COMAVI work.
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import math
import os
from collections.abc import Mapping, Sequence
from typing import Any

from ..domain import (
    AnnotationResult,
    AnnotationStatus,
    GenomeBuild,
    GenomicAllele,
    GenomicVariantKind,
)
from ..version import ALPHAGENOME_ATLAS_SPECIFICATION
from .models import AnnotationBundle, AnnotationIssue, AnnotationIssueSeverity

ALPHAGENOME_PROVIDER_VERSION = "1"
ALPHAGENOME_API_KEY_ENV = "ALPHA_GENOME_API_KEY"
DEFAULT_ATLAS_SCORERS = (
    "RNA_SEQ",
    "SPLICE_SITES",
    "SPLICE_SITE_USAGE",
    "SPLICE_JUNCTIONS",
    "ATAC",
    "DNASE",
    "CAGE",
)
AVI_SCORERS = frozenset({"AVI_SCORE", "AVI_SCORE_FEATURE_IMPORTANCE"})


def annotate_alphagenome_atlas(
    alleles: Sequence[GenomicAllele],
    *,
    input_manifest_sha256: str,
    requested_scorers: Sequence[str] = DEFAULT_ATLAS_SCORERS,
    ontology_terms: Sequence[str] | None = None,
    api_key: str | None = None,
    timeout_seconds: float = 60.0,
    max_results_per_variant: int = 100_000,
    client: object | None = None,
    genome_module: object | None = None,
    package_version: str | None = None,
) -> AnnotationBundle:
    """Query AlphaGenome Atlas for exact GRCh38 SNVs.

    ``client`` and ``genome_module`` are injectable only to support deterministic
    tests. Production callers normally omit them and use the official package.
    """

    scorers = tuple(_clean_scorer(item) for item in requested_scorers)
    if not scorers:
        raise ValueError("at least one AlphaGenome Atlas scorer is required")
    if len(set(scorers)) != len(scorers):
        raise ValueError("AlphaGenome Atlas scorers must not contain duplicates")
    if max_results_per_variant <= 0:
        raise ValueError("max_results_per_variant must be positive")
    terms = tuple(
        item.strip() for item in (ontology_terms or ()) if item and item.strip()
    )
    key = api_key or os.environ.get(ALPHAGENOME_API_KEY_ENV)
    issues: list[AnnotationIssue] = []
    results: list[AnnotationResult] = []

    package_error: str | None = None
    if client is None:
        if not key:
            package_error = (
                f"AlphaGenome Atlas requires {ALPHAGENOME_API_KEY_ENV}; structural "
                "and other annotation providers remain usable without it"
            )
        else:
            try:
                from alphagenome.atlas import atlas  # type: ignore
                from alphagenome.data import genome  # type: ignore
            except ImportError:
                package_error = (
                    "AlphaGenome Atlas requires the optional official 'alphagenome' "
                    "Python package"
                )
            else:
                client = atlas.create(key, timeout=timeout_seconds)
                genome_module = genome
    elif genome_module is None:
        raise ValueError("an injected AlphaGenome client requires genome_module")

    if package_version is None:
        try:
            package_version = importlib.metadata.version("alphagenome")
        except importlib.metadata.PackageNotFoundError:
            package_version = "not-installed"

    metadata_revision = _atlas_metadata_revision(client, package_version)
    if package_error is not None:
        status = (
            AnnotationStatus.MISSING_CREDENTIALS
            if not key
            else AnnotationStatus.NOT_AVAILABLE
        )
        for allele in alleles:
            for scorer in scorers:
                results.append(
                    _status_result(
                        allele,
                        scorer,
                        status,
                        metadata_revision,
                        package_error,
                    )
                )
        issues.append(
            AnnotationIssue(
                severity=AnnotationIssueSeverity.INFO,
                code="alphagenome_unavailable",
                message=package_error,
            )
        )
        return _bundle(
            input_manifest_sha256,
            metadata_revision,
            package_version,
            scorers,
            terms,
            results,
            issues,
        )

    assert client is not None and genome_module is not None
    for allele in alleles:
        if allele.genome_build is not GenomeBuild.GRCH38:
            for scorer in scorers:
                results.append(
                    _status_result(
                        allele,
                        scorer,
                        AnnotationStatus.NOT_AVAILABLE,
                        metadata_revision,
                        "AlphaGenome human Atlas queries require GRCh38/hg38",
                    )
                )
            continue
        if allele.kind is not GenomicVariantKind.SNV:
            for scorer in scorers:
                results.append(
                    _status_result(
                        allele,
                        scorer,
                        AnnotationStatus.UNSUPPORTED_VARIANT_TYPE,
                        metadata_revision,
                        "AlphaGenome Atlas is used here only for precomputed SNVs; "
                        "exact indels require the optional live-model provider",
                    )
                )
            continue
        try:
            variant = _build_atlas_variant(genome_module, allele)
            observed = client.query_variant(
                variant,
                requested_scorers=list(scorers),
                ontology_terms=list(terms) if terms else None,
            )
        except Exception as exc:  # official client exposes transport-specific errors
            message = f"AlphaGenome Atlas query failed: {type(exc).__name__}: {exc}"
            issues.append(
                AnnotationIssue(
                    severity=AnnotationIssueSeverity.ERROR,
                    code="alphagenome_query_failed",
                    message=message,
                    variant_id=allele.allele_id,
                )
            )
            for scorer in scorers:
                results.append(
                    _status_result(
                        allele,
                        scorer,
                        AnnotationStatus.PROVIDER_ERROR,
                        metadata_revision,
                        message,
                    )
                )
            continue
        if not isinstance(observed, Mapping):
            message = "AlphaGenome Atlas returned a non-mapping response"
            issues.append(
                AnnotationIssue(
                    severity=AnnotationIssueSeverity.ERROR,
                    code="alphagenome_response_invalid",
                    message=message,
                    variant_id=allele.allele_id,
                )
            )
            for scorer in scorers:
                results.append(
                    _status_result(
                        allele,
                        scorer,
                        AnnotationStatus.PROVIDER_ERROR,
                        metadata_revision,
                        message,
                    )
                )
            continue
        for scorer in scorers:
            data = observed.get(scorer)
            if data is None:
                results.append(
                    _status_result(
                        allele,
                        scorer,
                        AnnotationStatus.NOT_AVAILABLE,
                        metadata_revision,
                        "requested scorer returned no Atlas result for this allele",
                    )
                )
                continue
            try:
                tidy = _tidy_atlas_anndata(
                    allele,
                    scorer,
                    data,
                    metadata_revision,
                    max_results=max_results_per_variant,
                )
            except (TypeError, ValueError) as exc:
                message = f"could not normalize AlphaGenome {scorer}: {exc}"
                issues.append(
                    AnnotationIssue(
                        severity=AnnotationIssueSeverity.ERROR,
                        code="alphagenome_normalization_failed",
                        message=message,
                        variant_id=allele.allele_id,
                        model=scorer,
                    )
                )
                results.append(
                    _status_result(
                        allele,
                        scorer,
                        AnnotationStatus.PROVIDER_ERROR,
                        metadata_revision,
                        message,
                    )
                )
            else:
                if tidy:
                    results.extend(tidy)
                else:
                    results.append(
                        _status_result(
                            allele,
                            scorer,
                            AnnotationStatus.NOT_AVAILABLE,
                            metadata_revision,
                            "Atlas scorer returned no finite score values",
                        )
                    )

    return _bundle(
        input_manifest_sha256,
        metadata_revision,
        package_version,
        scorers,
        terms,
        results,
        issues,
    )


def _bundle(
    input_manifest_sha256: str,
    dataset_revision: str,
    package_version: str,
    scorers: tuple[str, ...],
    terms: tuple[str, ...],
    results: list[AnnotationResult],
    issues: list[AnnotationIssue],
) -> AnnotationBundle:
    return AnnotationBundle(
        provider="AlphaGenome Atlas",
        provider_version=ALPHAGENOME_PROVIDER_VERSION,
        dataset_revision=dataset_revision,
        input_manifest_sha256=input_manifest_sha256,
        results=tuple(results),
        issues=tuple(issues),
        metadata=(
            ("official_client_package_version", package_version),
            ("specification", ALPHAGENOME_ATLAS_SPECIFICATION),
            ("requested_scorers", ",".join(scorers)),
            ("ontology_terms", ",".join(terms)),
            ("coordinate_system", "GRCh38 one-based variant position"),
            (
                "avi_independence_warning",
                "AVI_SCORE and AVI_SCORE_FEATURE_IMPORTANCE include composite "
                "information and must not be counted as independent of AlphaMissense",
            ),
            (
                "includes_alphamissense_composite",
                str(bool(set(scorers) & AVI_SCORERS)).lower(),
            ),
        ),
    )


def _status_result(
    allele: GenomicAllele,
    scorer: str,
    status: AnnotationStatus,
    dataset_revision: str,
    reason: str,
) -> AnnotationResult:
    return AnnotationResult(
        variant_id=allele.allele_id,
        provider="AlphaGenome Atlas",
        model=scorer,
        score_name="provider_status",
        status=status,
        dataset_revision=dataset_revision,
        failure_reason=reason,
    )


def _tidy_atlas_anndata(
    allele: GenomicAllele,
    scorer: str,
    adata: object,
    dataset_revision: str,
    *,
    max_results: int,
) -> list[AnnotationResult]:
    matrix = _matrix_to_rows(getattr(adata, "X", None))
    obs = _frame_records(getattr(adata, "obs", None), len(matrix), "obs")
    _validate_atlas_response_identity(allele, obs)
    width = len(matrix[0]) if matrix else 0
    if any(len(row) != width for row in matrix):
        raise ValueError("Atlas score matrix is ragged")
    var = _frame_records(getattr(adata, "var", None), width, "var")
    quantiles = None
    layers = getattr(adata, "layers", {})
    if isinstance(layers, Mapping) and "quantiles" in layers:
        quantiles = _matrix_to_rows(layers["quantiles"])
        if len(quantiles) != len(matrix) or any(
            len(row) != width for row in quantiles
        ):
            raise ValueError("Atlas quantile matrix shape differs from raw scores")
    expected = len(matrix) * width * (2 if quantiles is not None else 1)
    if expected > max_results:
        raise ValueError(
            f"Atlas result would emit {expected} values, exceeding "
            f"max_results_per_variant={max_results}"
        )
    results: list[AnnotationResult] = []
    for row_index, row in enumerate(matrix):
        for column_index, value in enumerate(row):
            if not _is_finite_number(value):
                continue
            obs_record = obs[row_index]
            var_record = var[column_index]
            track = _track_identity(
                scorer,
                row_index,
                column_index,
                obs_record,
                var_record,
                len(matrix),
                width,
            )
            tissue = _first_text(
                var_record,
                "gtex_tissue",
                "biosample_name",
                "biosample_type",
            )
            ontology = _first_text(var_record, "ontology_curie")
            results.append(
                AnnotationResult(
                    variant_id=allele.allele_id,
                    provider="AlphaGenome Atlas",
                    model=scorer,
                    score_name=f"{scorer}.raw_score",
                    status=AnnotationStatus.SUCCESS,
                    dataset_revision=dataset_revision,
                    numeric_value=float(value),
                    tissue=tissue,
                    ontology_term=ontology,
                    track=track,
                )
            )
            if quantiles is not None:
                quantile = quantiles[row_index][column_index]
                if _is_finite_number(quantile):
                    results.append(
                        AnnotationResult(
                            variant_id=allele.allele_id,
                            provider="AlphaGenome Atlas",
                            model=scorer,
                            score_name=f"{scorer}.quantile_score",
                            status=AnnotationStatus.SUCCESS,
                            dataset_revision=dataset_revision,
                            numeric_value=float(quantile),
                            tissue=tissue,
                            ontology_term=ontology,
                            track=track,
                        )
                    )
    return results



def _build_atlas_variant(genome_module: object, allele: GenomicAllele) -> object:
    variant_type = getattr(genome_module, "Variant", None)
    if variant_type is None:
        raise TypeError("AlphaGenome genome module has no Variant type")
    variant_text = (
        f"{_chromosome_token(allele.chromosome)}:"
        f"{allele.position_1based}:{allele.reference}>{allele.alternate}"
    )
    from_str = getattr(variant_type, "from_str", None)
    if callable(from_str):
        return from_str(variant_text)
    return variant_type(
        chromosome=_chromosome_token(allele.chromosome),
        position=allele.position_1based,
        reference_bases=allele.reference,
        alternate_bases=allele.alternate,
    )


def _validate_atlas_response_identity(
    allele: GenomicAllele,
    obs: Sequence[Mapping[str, Any]],
) -> None:
    if not obs:
        return
    expected = (
        _chromosome_token(allele.chromosome),
        allele.position_1based,
        allele.reference,
        allele.alternate,
    )
    for row_index, record in enumerate(obs):
        if "variant" not in record:
            raise ValueError(
                "Atlas response lacks obs['variant']; exact allele identity "
                "cannot be verified"
            )
        observed = _atlas_variant_key(record["variant"])
        if observed != expected:
            raise ValueError(
                "Atlas response variant identity mismatch at observation "
                f"{row_index}: expected {expected}, observed {observed}"
            )


def _atlas_variant_key(value: object) -> tuple[str, int, str, str]:
    fields = (
        getattr(value, "chromosome", None),
        getattr(value, "position", None),
        getattr(value, "reference_bases", None),
        getattr(value, "alternate_bases", None),
    )
    if all(item is not None for item in fields):
        return (
            _chromosome_token(str(fields[0])),
            int(fields[1]),
            str(fields[2]).upper(),
            str(fields[3]).upper(),
        )
    text = str(value).strip()
    if ":" in text and ">" in text:
        try:
            location, change = text.rsplit(":", 1)
            chromosome, position = location.rsplit(":", 1)
            reference, alternate = change.split(">", 1)
            return (
                _chromosome_token(chromosome),
                int(position),
                reference.upper(),
                alternate.upper(),
            )
        except (TypeError, ValueError):
            pass
    raise ValueError(
        "Atlas response variant metadata cannot be normalized for identity checking"
    )


def _chromosome_token(value: str) -> str:
    chromosome = value.strip()
    token = chromosome[3:] if chromosome.lower().startswith("chr") else chromosome
    token = "M" if token.upper() in {"M", "MT"} else token.upper()
    return f"chr{token}"

def _matrix_to_rows(value: object) -> list[list[float]]:
    if value is None:
        raise ValueError("Atlas result has no X matrix")
    if hasattr(value, "toarray"):
        value = value.toarray()
    if hasattr(value, "tolist"):
        value = value.tolist()
    if not isinstance(value, list):
        raise TypeError("Atlas matrix cannot be converted to a list")
    if value and not isinstance(value[0], list):
        value = [value]
    return [list(row) for row in value]


def _frame_records(value: object, expected: int, label: str) -> list[dict[str, Any]]:
    if expected == 0:
        return []
    if value is None:
        return [{} for _ in range(expected)]
    if hasattr(value, "to_dict"):
        try:
            records = value.to_dict(orient="records")
        except TypeError:
            records = value.to_dict("records")
    elif isinstance(value, list):
        records = value
    else:
        raise TypeError(f"Atlas {label} metadata cannot be normalized")
    if not isinstance(records, list) or len(records) != expected:
        observed_length = len(records) if isinstance(records, list) else "unknown"
        raise ValueError(
            f"Atlas {label} metadata length {observed_length} does not match "
            f"matrix dimension {expected}"
        )
    normalized = []
    for item in records:
        normalized.append(dict(item) if isinstance(item, Mapping) else {})
    return normalized


def _track_identity(
    scorer: str,
    row_index: int,
    column_index: int,
    obs: Mapping[str, Any],
    var: Mapping[str, Any],
    row_count: int,
    column_count: int,
) -> str:
    pieces = [f"scorer={scorer}"]
    gene = _first_text(obs, "gene_name", "gene_id")
    if gene:
        pieces.append(f"gene={gene}")
    track = _first_text(var, "name", "track_name", "Assay title")
    if track:
        pieces.append(f"track={track}")
    if row_count > 1:
        pieces.append(f"row={row_index}")
    if column_count > 1:
        pieces.append(f"column={column_index}")
    return "|".join(pieces)


def _first_text(record: Mapping[str, Any], *keys: str) -> str | None:
    for key in keys:
        value = record.get(key)
        if value is None:
            continue
        text = str(value).strip()
        if text and text.lower() not in {"nan", "none", "<na>"}:
            return text
    return None


def _is_finite_number(value: object) -> bool:
    try:
        number = float(value)
    except (TypeError, ValueError):
        return False
    return math.isfinite(number)


def _clean_scorer(value: str) -> str:
    scorer = str(value).strip().upper()
    if not scorer or not all(
        character.isupper() or character.isdigit() or character == "_"
        for character in scorer
    ):
        raise ValueError(
            "AlphaGenome scorer names must contain uppercase letters, digits, "
            "or underscores"
        )
    return scorer


def _atlas_metadata_revision(client: object | None, package_version: str) -> str:
    payload: dict[str, Any] = {"package_version": package_version}
    if client is not None and hasattr(client, "scorer_metadata"):
        try:
            metadata = client.scorer_metadata()
        except Exception as exc:
            payload["metadata_error"] = type(exc).__name__
        else:
            payload["scorer_metadata"] = _json_safe(metadata)
    digest = hashlib.sha256(
        json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    return f"alphagenome-atlas-metadata-{digest[:20]}"


def _json_safe(value: object) -> object:
    if value is None or isinstance(value, (str, int, float, bool)):
        return value
    if isinstance(value, Mapping):
        return {
            str(key): _json_safe(item)
            for key, item in sorted(value.items(), key=lambda pair: str(pair[0]))
        }
    if isinstance(value, (set, frozenset)):
        normalized = [_json_safe(item) for item in value]
        return sorted(
            normalized,
            key=lambda item: json.dumps(
                item,
                sort_keys=True,
                separators=(",", ":"),
            ),
        )
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    if hasattr(value, "to_dict"):
        try:
            return _json_safe(value.to_dict())
        except Exception:
            pass
    if hasattr(value, "__dict__"):
        return _json_safe(vars(value))
    return repr(value)
