"""ClinVar provider: exact canonical-SPDI matching, explicit statuses, no network in tests."""

from __future__ import annotations

import unittest

from comavi.annotations.clinvar import (
    CLINVAR_PROVIDER,
    annotate_clinvar,
    expected_spdi,
)
from comavi.domain import AnnotationStatus, GenomeBuild, GenomicAllele

SHA = "0" * 64


def _allele(chrom="chrX", pos=137566127, ref="C", alt="G", build=GenomeBuild.GRCH38):
    return GenomicAllele(genome_build=build, chromosome=chrom, position_1based=pos,
                         reference=ref, alternate=alt)


class FakeEutils:
    def __init__(self, records, fail=False):
        self.records, self.fail, self.calls = records, fail, []

    def __call__(self, url, params, timeout):
        self.calls.append((url.rsplit("/", 1)[-1], dict(params)))
        if self.fail:
            raise OSError("network down")
        if url.endswith("esearch.fcgi"):
            return {"esearchresult": {"idlist": list(self.records)}}
        return {"result": {uid: rec for uid, rec in self.records.items()}}


def _record(uid, spdi, cls="Pathogenic"):
    return {"uid": uid, "accession": f"VCV{uid.zfill(9)}",
            "variation_set": [{"canonical_spdi": spdi}],
            "germline_classification": {"description": cls,
                                        "review_status": "criteria provided, single submitter",
                                        "last_evaluated": "2024/01/01 00:00",
                                        "trait_set": [{"trait_name": "Heterotaxy, visceral, 1, X-linked"}]}}


def _values(bundle):
    return {(r.score_name, r.status.value): r.text_value for r in bundle.results}


class ClinVarProviderTests(unittest.TestCase):
    def test_spdi_is_zero_based_on_grch38_refseq(self):
        self.assertEqual(expected_spdi(_allele()), "NC_000023.11:137566126:C:G")
        self.assertIsNone(expected_spdi(_allele(ref="CA", alt="C")))
        self.assertIsNone(expected_spdi(_allele(build=GenomeBuild.GRCH37)))

    def test_exact_allele_match_reports_classification(self):
        fake = FakeEutils({"11437": _record("11437", "NC_000023.11:137566126:C:G")})
        bundle = annotate_clinvar([_allele()], input_manifest_sha256=SHA, retrieved_on="2026-12-01",
                                  fetch_json=fake, pause_seconds=0)
        values = _values(bundle)
        self.assertEqual(values[("germline_classification", "success")], "Pathogenic")
        self.assertEqual(values[("variation_id", "success")], "11437")
        self.assertEqual(bundle.provider, CLINVAR_PROVIDER)
        self.assertEqual(bundle.dataset_revision, "clinvar-eutils-retrieved-2026-12-01")
        self.assertEqual(fake.calls[0][1]["term"], "X[chr] AND 137566127[chrpos38]")

    def test_other_allele_at_same_position_is_never_used(self):
        fake = FakeEutils({"1": _record("1", "NC_000023.11:137566126:C:T")})
        bundle = annotate_clinvar([_allele()], input_manifest_sha256=SHA, fetch_json=fake,
                                  pause_seconds=0)
        self.assertTrue(all(r.status is AnnotationStatus.NOT_AVAILABLE for r in bundle.results))
        self.assertEqual([i.code for i in bundle.issues], ["clinvar_other_alleles_at_position"])

    def test_indel_is_unsupported_without_a_query(self):
        fake = FakeEutils({})
        bundle = annotate_clinvar([_allele(ref="CA", alt="C")], input_manifest_sha256=SHA,
                                  fetch_json=fake, pause_seconds=0)
        self.assertEqual(fake.calls, [])
        self.assertTrue(all(r.status is AnnotationStatus.UNSUPPORTED_VARIANT_TYPE for r in bundle.results))

    def test_network_failure_is_a_provider_error_not_a_crash(self):
        bundle = annotate_clinvar([_allele()], input_manifest_sha256=SHA,
                                  fetch_json=FakeEutils({}, fail=True), pause_seconds=0)
        self.assertTrue(all(r.status is AnnotationStatus.PROVIDER_ERROR for r in bundle.results))
        self.assertEqual(bundle.error_count, 1)


if __name__ == "__main__":
    unittest.main()
