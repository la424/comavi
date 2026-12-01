"""Exact-allele ClinVar provider (NCBI E-utilities) for COMAVI v8.

ClinVar classifications are clinical annotations reported alongside COMAVI's
mechanism axes; they are never inputs to ISDS-v1 or to any structural axis.

Matching is exact: a GRCh38 SNV matches a ClinVar record only when the record's
canonical SPDI equals ``<RefSeq chromosome>:<position-1>:<ref>:<alt>``. Records
for other alleles at the same position are counted in an INFO issue but never
reported as the allele's classification. Indels and GRCh37 alleles are returned
as ``not_available`` with an explicit reason rather than matched approximately.
"""

from __future__ import annotations

import datetime as _dt
import json
import time
import urllib.parse
import urllib.request
from typing import Callable, Mapping, Sequence

from ..domain import AnnotationResult, GenomicAllele
from ..domain.enums import AnnotationStatus, GenomeBuild
from .errors import AnnotationError
from .models import AnnotationBundle, AnnotationIssue, AnnotationIssueSeverity

CLINVAR_PROVIDER = "NCBI ClinVar"
CLINVAR_PROVIDER_VERSION = "1"
CLINVAR_MODEL = "ClinVar germline classification"
EUTILS_BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
SCORE_NAMES = (
    "germline_classification",
    "review_status",
    "variation_id",
    "accession",
    "conditions",
    "last_evaluated",
)

GRCH38_REFSEQ = {
    **{f"chr{i}": acc for i, acc in enumerate((
        "NC_000001.11", "NC_000002.12", "NC_000003.12", "NC_000004.12", "NC_000005.10",
        "NC_000006.12", "NC_000007.14", "NC_000008.11", "NC_000009.12", "NC_000010.11",
        "NC_000011.10", "NC_000012.12", "NC_000013.11", "NC_000014.9", "NC_000015.10",
        "NC_000016.10", "NC_000017.11", "NC_000018.10", "NC_000019.10", "NC_000020.11",
        "NC_000021.9", "NC_000022.11"), start=1)},
    "chrX": "NC_000023.11",
    "chrY": "NC_000024.10",
    "chrM": "NC_012920.1",
}

FetchJson = Callable[[str, Mapping[str, str], float], Mapping[str, object]]


def _urllib_fetch(url: str, params: Mapping[str, str], timeout: float) -> Mapping[str, object]:
    query = urllib.parse.urlencode(params)
    with urllib.request.urlopen(f"{url}?{query}", timeout=timeout) as response:  # noqa: S310
        return json.loads(response.read().decode("utf-8"))


def expected_spdi(allele: GenomicAllele) -> str | None:
    """Canonical SPDI for a GRCh38 SNV, or ``None`` when exact matching is not supported."""

    if allele.genome_build is not GenomeBuild.GRCH38:
        return None
    if len(allele.reference) != 1 or len(allele.alternate) != 1:
        return None
    accession = GRCH38_REFSEQ.get(allele.chromosome)
    if accession is None:
        return None
    return f"{accession}:{allele.position_1based - 1}:{allele.reference}:{allele.alternate}"


def annotate_clinvar(
    alleles: Sequence[GenomicAllele],
    *,
    input_manifest_sha256: str,
    timeout_seconds: float = 30.0,
    api_key: str | None = None,
    retrieved_on: str | None = None,
    fetch_json: FetchJson = _urllib_fetch,
    pause_seconds: float | None = None,
) -> AnnotationBundle:
    """Attach exact-allele ClinVar germline classifications."""

    if timeout_seconds <= 0:
        raise AnnotationError("timeout_seconds must be positive")
    day = retrieved_on or _dt.datetime.now(_dt.timezone.utc).date().isoformat()
    revision = f"clinvar-eutils-retrieved-{day}"
    pause = pause_seconds if pause_seconds is not None else (0.11 if api_key else 0.35)
    base: dict[str, str] = {"retmode": "json", "tool": "comavi"}
    if api_key:
        base["api_key"] = api_key
    results: list[AnnotationResult] = []
    issues: list[AnnotationIssue] = []

    def unavailable(allele: GenomicAllele, status: AnnotationStatus, reason: str) -> None:
        for name in SCORE_NAMES:
            results.append(AnnotationResult(
                variant_id=allele.allele_id, provider=CLINVAR_PROVIDER, model=CLINVAR_MODEL,
                score_name=name, status=status, dataset_revision=revision,
                failure_reason=reason))

    for allele in alleles:
        spdi = expected_spdi(allele)
        if spdi is None:
            unavailable(allele, AnnotationStatus.UNSUPPORTED_VARIANT_TYPE,
                        "exact ClinVar matching is implemented for GRCh38 SNVs only")
            continue
        term = f"{allele.chromosome[3:]}[chr] AND {allele.position_1based}[chrpos38]"
        try:
            found = fetch_json(EUTILS_BASE + "esearch.fcgi",
                               {**base, "db": "clinvar", "term": term, "retmax": "100"},
                               timeout_seconds)
            ids = list(found.get("esearchresult", {}).get("idlist", []))  # type: ignore[union-attr]
            time.sleep(pause)
            summary: Mapping[str, object] = {}
            if ids:
                summary = fetch_json(EUTILS_BASE + "esummary.fcgi",
                                     {**base, "db": "clinvar", "id": ",".join(ids)},
                                     timeout_seconds).get("result", {})  # type: ignore[assignment]
                time.sleep(pause)
        except Exception as exc:  # network, HTTP or JSON failure
            issues.append(AnnotationIssue(
                severity=AnnotationIssueSeverity.ERROR, code="clinvar_query_failed",
                message=f"{type(exc).__name__}: {exc}"[:300], variant_id=allele.allele_id,
                model=CLINVAR_MODEL))
            unavailable(allele, AnnotationStatus.PROVIDER_ERROR, "ClinVar query failed")
            continue
        match = None
        others = 0
        for uid in ids:
            record = summary.get(uid) if isinstance(summary, Mapping) else None
            if not isinstance(record, Mapping):
                continue
            spdis = {v.get("canonical_spdi") for v in record.get("variation_set", [])
                     if isinstance(v, Mapping)}
            if spdi in spdis:
                match = record
            else:
                others += 1
        if others:
            issues.append(AnnotationIssue(
                severity=AnnotationIssueSeverity.INFO, code="clinvar_other_alleles_at_position",
                message=f"{others} ClinVar record(s) for other alleles at this position were not used",
                variant_id=allele.allele_id, model=CLINVAR_MODEL))
        if match is None:
            unavailable(allele, AnnotationStatus.NOT_AVAILABLE,
                        "no ClinVar record for this exact allele")
            continue
        germline = match.get("germline_classification")
        germline = germline if isinstance(germline, Mapping) else {}
        traits = germline.get("trait_set", [])
        values = {
            "germline_classification": germline.get("description"),
            "review_status": germline.get("review_status"),
            "variation_id": match.get("uid"),
            "accession": match.get("accession"),
            "conditions": "; ".join(
                t.get("trait_name", "") for t in traits if isinstance(t, Mapping)
            ) if isinstance(traits, list) else None,
            "last_evaluated": germline.get("last_evaluated"),
        }
        for name in SCORE_NAMES:
            text = str(values[name]).strip() if values[name] is not None else ""
            if text:
                results.append(AnnotationResult(
                    variant_id=allele.allele_id, provider=CLINVAR_PROVIDER, model=CLINVAR_MODEL,
                    score_name=name, status=AnnotationStatus.SUCCESS,
                    dataset_revision=revision, text_value=text))
            else:
                results.append(AnnotationResult(
                    variant_id=allele.allele_id, provider=CLINVAR_PROVIDER, model=CLINVAR_MODEL,
                    score_name=name, status=AnnotationStatus.NOT_AVAILABLE,
                    dataset_revision=revision,
                    failure_reason=f"ClinVar record has no {name.replace('_', ' ')}"))

    return AnnotationBundle(
        provider=CLINVAR_PROVIDER,
        provider_version=CLINVAR_PROVIDER_VERSION,
        dataset_revision=revision,
        input_manifest_sha256=input_manifest_sha256,
        results=tuple(results),
        issues=tuple(issues),
        metadata=(("endpoint", EUTILS_BASE), ("matching", "exact canonical SPDI, GRCh38 SNVs"),
                  ("retrieved_on", day), ("role", "clinical annotation; never an ISDS-v1 input")),
    )
