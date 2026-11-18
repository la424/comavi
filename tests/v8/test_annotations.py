from __future__ import annotations

import contextlib
import io
import json
import os
import tempfile
import unittest
from dataclasses import dataclass
from pathlib import Path
from unittest import mock

from comavi.annotations import (
    GPN_STAR_SCORE_SETS,
    AnnotationError,
    GPNStarCSVReader,
    annotate_alphagenome_atlas,
    annotate_alphamissense_import,
    annotate_franklin_import,
    annotate_gpn_star,
    load_annotation_manifest,
    load_verified_genomic_alleles,
    load_verified_protein_substitutions,
    probe_gpn_star_remote,
    write_annotation_bundle,
)
from comavi.cli import main
from comavi.domain import AnnotationStatus
from comavi.inputs import load_variant_input, write_variant_bundle


class _FakeVariant:
    def __init__(
        self,
        chromosome: str,
        position: int,
        reference_bases: str,
        alternate_bases: str,
    ) -> None:
        self.chromosome = chromosome
        self.position = position
        self.reference_bases = reference_bases
        self.alternate_bases = alternate_bases

    @classmethod
    def from_str(cls, value: str) -> "_FakeVariant":
        location, change = value.rsplit(":", 1)
        chromosome, position = location.rsplit(":", 1)
        reference, alternate = change.split(">", 1)
        return cls(chromosome, int(position), reference, alternate)

    def __str__(self) -> str:
        return (
            f"{self.chromosome}:{self.position}:"
            f"{self.reference_bases}>{self.alternate_bases}"
        )


class _FakeGenome:
    Variant = _FakeVariant


@dataclass
class _FakeAnnData:
    X: object
    obs: object
    var: object
    layers: object


class _FakeAtlasClient:
    def __init__(self, *, mismatch: bool = False) -> None:
        self.mismatch = mismatch
        self.queries: list[tuple[object, tuple[str, ...]]] = []

    def scorer_metadata(self) -> dict[str, object]:
        return {"RNA_SEQ": {"is_signed": True, "track_count": 1}}

    def query_variant(
        self,
        variant: _FakeVariant,
        *,
        requested_scorers: list[str],
        ontology_terms: list[str] | None,
    ) -> dict[str, _FakeAnnData]:
        del ontology_terms
        self.queries.append((variant, tuple(requested_scorers)))
        observed = _FakeVariant(
            variant.chromosome,
            variant.position + int(self.mismatch),
            variant.reference_bases,
            variant.alternate_bases,
        )
        return {
            scorer: _FakeAnnData(
                X=[[0.75]],
                obs=[{"variant": observed, "gene_name": "GENE1"}],
                var=[
                    {
                        "name": "heart_track",
                        "biosample_name": "heart",
                        "ontology_curie": "UBERON:0000948",
                    }
                ],
                layers={"quantiles": [[0.91]]},
            )
            for scorer in requested_scorers
        }


def _normalization_bundle(
    root: Path,
    *,
    reference: str = "C",
    alternate: str = "G",
    build: str = "GRCh38",
) -> Path:
    source = root / "variants.csv"
    source.write_text(
        "genome_build,chromosome,position,reference,alternate\n"
        f"{build},1,1425822,{reference},{alternate}\n",
        encoding="utf-8",
    )
    return write_variant_bundle(
        load_variant_input(source),
        root / "normalized",
    )


def _gpn_csv_root(root: Path) -> Path:
    for score_set, llr, absolute in (
        (GPN_STAR_SCORE_SETS[0], -7.5, 0.88),
        (GPN_STAR_SCORE_SETS[1], -4.75, 0.213),
        (GPN_STAR_SCORE_SETS[2], -2.25, 0.55),
    ):
        shard = (
            root
            / "data"
            / score_set.score_set
            / "llr"
            / "llr_chr1.csv"
        )
        shard.parent.mkdir(parents=True, exist_ok=True)
        shard.write_text(
            "chrom,pos,ref,alt,llr_calibrated,abs_llr_calibrated\n"
            f"1,1425822,C,G,{llr},{absolute}\n",
            encoding="utf-8",
        )
    return root


def _protein_normalization_bundle(root: Path) -> Path:
    source = root / "protein_variants.csv"
    source.write_text(
        "gene,ref_aa,position,alt_aa,protein_accession\n"
        "ACTB,E,117,D,P60709\n"
        "SMARCA4,R,451,P,P51532\n",
        encoding="utf-8",
    )
    return write_variant_bundle(
        load_variant_input(source),
        root / "normalized_protein",
    )


class AnnotationProviderTests(unittest.TestCase):
    def test_gpn_star_csv_returns_all_pinned_score_families(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            normalized = _normalization_bundle(root)
            alleles = load_verified_genomic_alleles(normalized)
            score_root = _gpn_csv_root(root / "gpn")
            bundle = annotate_gpn_star(
                alleles,
                input_manifest_sha256=alleles.manifest_sha256,
                reader=GPNStarCSVReader(score_root),
            )
            output = write_annotation_bundle(bundle, root / "scores")
            manifest = load_annotation_manifest(output)
        self.assertEqual(manifest["summary"]["status_counts"], {"success": 6})
        values = {
            (item.model, item.score_name): item.numeric_value
            for item in bundle.results
        }
        self.assertEqual(
            values[("GPN-Star Mammalian", "llr_calibrated")],
            -4.75,
        )
        self.assertEqual(
            values[("GPN-Star Mammalian", "abs_llr_calibrated")],
            0.213,
        )
        self.assertNotEqual(
            abs(values[("GPN-Star Mammalian", "llr_calibrated")]),
            values[("GPN-Star Mammalian", "abs_llr_calibrated")],
        )


    def test_gpn_remote_reader_does_not_touch_network_for_empty_batch(self) -> None:
        reader = _ValidatedFakePolarsReader()
        self.assertEqual(reader.query(GPN_STAR_SCORE_SETS[1], ()), {})
        self.assertEqual(reader.requested, [])
        self.assertEqual(reader.backend_validation_status, "pending")

    def test_gpn_star_indel_is_explicitly_unsupported(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            normalized = _normalization_bundle(
                root,
                reference="CA",
                alternate="C",
            )
            alleles = load_verified_genomic_alleles(normalized)
            bundle = annotate_gpn_star(
                alleles,
                input_manifest_sha256=alleles.manifest_sha256,
                reader=GPNStarCSVReader(_gpn_csv_root(root / "gpn")),
            )
        self.assertEqual(len(bundle.results), 3)
        self.assertTrue(
            all(
                item.status is AnnotationStatus.UNSUPPORTED_VARIANT_TYPE
                for item in bundle.results
            )
        )

    def test_annotation_bundle_rejects_semantic_tampering(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            normalized = _normalization_bundle(root)
            alleles = load_verified_genomic_alleles(normalized)
            bundle = annotate_gpn_star(
                alleles,
                input_manifest_sha256=alleles.manifest_sha256,
                reader=GPNStarCSVReader(_gpn_csv_root(root / "gpn")),
            )
            output = write_annotation_bundle(bundle, root / "scores")
            bundle_path = output / "annotation_bundle.json"
            record = json.loads(bundle_path.read_text(encoding="utf-8"))
            record["results"][0]["numeric_value"] = -999.0
            bundle_path.write_text(
                json.dumps(record, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            manifest_path = output / "annotation_manifest.json"
            manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
            import hashlib

            manifest["output_sha256"]["annotation_bundle.json"] = hashlib.sha256(
                bundle_path.read_bytes()
            ).hexdigest()
            manifest_path.write_text(
                json.dumps(manifest, indent=2, sort_keys=True) + "\n",
                encoding="utf-8",
            )
            with self.assertRaises(AnnotationError):
                load_annotation_manifest(output)

    def test_alphagenome_missing_key_is_nonfatal_explicit_status(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            normalized = _normalization_bundle(root)
            alleles = load_verified_genomic_alleles(normalized)
            with mock.patch.dict(os.environ, {}, clear=True):
                bundle = annotate_alphagenome_atlas(
                    alleles,
                    input_manifest_sha256=alleles.manifest_sha256,
                    requested_scorers=("RNA_SEQ",),
                )
        self.assertEqual(len(bundle.results), 1)
        self.assertIs(bundle.results[0].status, AnnotationStatus.MISSING_CREDENTIALS)
        self.assertNotIn("api", dict(bundle.metadata).keys())

    def test_alphagenome_fake_client_normalizes_raw_and_quantile_scores(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            normalized = _normalization_bundle(root)
            alleles = load_verified_genomic_alleles(normalized)
            client = _FakeAtlasClient()
            bundle = annotate_alphagenome_atlas(
                alleles,
                input_manifest_sha256=alleles.manifest_sha256,
                requested_scorers=("RNA_SEQ",),
                ontology_terms=("UBERON:0000948",),
                client=client,
                genome_module=_FakeGenome,
                package_version="0.10.0-test",
            )
        self.assertEqual(len(client.queries), 1)
        self.assertEqual(len(bundle.results), 2)
        self.assertTrue(
            all(item.status is AnnotationStatus.SUCCESS for item in bundle.results)
        )
        values = {item.score_name: item.numeric_value for item in bundle.results}
        self.assertEqual(values["RNA_SEQ.raw_score"], 0.75)
        self.assertEqual(values["RNA_SEQ.quantile_score"], 0.91)
        self.assertEqual(bundle.results[0].tissue, "heart")
        self.assertEqual(bundle.results[0].ontology_term, "UBERON:0000948")

    def test_alphagenome_rejects_mismatched_response_variant(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            normalized = _normalization_bundle(root)
            alleles = load_verified_genomic_alleles(normalized)
            bundle = annotate_alphagenome_atlas(
                alleles,
                input_manifest_sha256=alleles.manifest_sha256,
                requested_scorers=("RNA_SEQ",),
                client=_FakeAtlasClient(mismatch=True),
                genome_module=_FakeGenome,
                package_version="0.10.0-test",
            )
        self.assertEqual(len(bundle.results), 1)
        self.assertIs(bundle.results[0].status, AnnotationStatus.PROVIDER_ERROR)
        self.assertIn("identity mismatch", bundle.results[0].failure_reason or "")

    def test_alphamissense_import_exact_values_and_missing_status(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            normalized = _protein_normalization_bundle(root)
            substitutions = load_verified_protein_substitutions(normalized)
            source = root / "alphamissense.csv"
            source.write_text(
                "gene,ref_aa,position,alt_aa,protein_accession,"
                "AlphaMissense,AlphaMissense_pathogenicity\n"
                "ACTB,E,117,D,P60709,0.8123,likely_pathogenic\n",
                encoding="utf-8",
            )
            bundle = annotate_alphamissense_import(
                substitutions,
                source,
                input_manifest_sha256=substitutions.manifest_sha256,
            )
            output = write_annotation_bundle(bundle, root / "am")
            manifest = load_annotation_manifest(output)
        self.assertEqual(
            manifest["summary"]["status_counts"],
            {"not_available": 2, "success": 2},
        )
        actb = [
            item
            for item in bundle.results
            if item.variant_id == substitutions[0].variant_id
        ]
        self.assertEqual(
            {item.score_name: item.numeric_value or item.text_value for item in actb},
            {
                "pathogenicity_score": 0.8123,
                "classification": "likely_pathogenic",
            },
        )
        self.assertTrue(
            all(
                item.status is AnnotationStatus.NOT_AVAILABLE
                for item in bundle.results[2:]
            )
        )

    def test_franklin_import_preserves_text_without_reinterpretation(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            normalized = _protein_normalization_bundle(root)
            substitutions = load_verified_protein_substitutions(normalized)
            source = root / "franklin.tsv"
            source.write_text(
                "gene\tref_aa\tposition\talt_aa\tprotein_accession\tfranklin\n"
                "SMARCA4\tR\t451\tP\tP51532\tVUS / conflicting evidence\n",
                encoding="utf-8",
            )
            bundle = annotate_franklin_import(
                substitutions,
                source,
                input_manifest_sha256=substitutions.manifest_sha256,
            )
        result = next(
            item for item in bundle.results if item.status is AnnotationStatus.SUCCESS
        )
        self.assertEqual(result.text_value, "VUS / conflicting evidence")
        self.assertIn("sha256:", bundle.dataset_revision)

    def test_import_rejects_ambiguous_accessionless_match(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source_variants = root / "protein_variants.csv"
            source_variants.write_text(
                "gene,ref_aa,position,alt_aa,protein_accession\n"
                "ACTB,E,117,D,P60709\n"
                "ACTB,E,117,D,P60709.2\n",
                encoding="utf-8",
            )
            normalized = write_variant_bundle(
                load_variant_input(source_variants),
                root / "normalized",
            )
            substitutions = load_verified_protein_substitutions(normalized)
            imported = root / "alphamissense.csv"
            imported.write_text(
                "gene,ref_aa,position,alt_aa,AlphaMissense\n"
                "ACTB,E,117,D,0.4\n",
                encoding="utf-8",
            )
            with self.assertRaises(AnnotationError):
                annotate_alphamissense_import(
                    substitutions,
                    imported,
                    input_manifest_sha256=substitutions.manifest_sha256,
                )

    def test_cli_local_imports(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            normalized = _protein_normalization_bundle(root)
            source = root / "combined.csv"
            source.write_text(
                "gene,ref_aa,position,alt_aa,protein_accession,"
                "AlphaMissense,AlphaMissense_pathogenicity,franklin\n"
                "ACTB,E,117,D,P60709,0.6,ambiguous,VUS\n"
                "SMARCA4,R,451,P,P51532,0.95,likely_pathogenic,pathogenic\n",
                encoding="utf-8",
            )
            am_result = main(
                [
                    "annotate",
                    "alphamissense-import",
                    str(normalized),
                    str(source),
                    "--out",
                    str(root / "am"),
                    "--json",
                ]
            )
            franklin_result = main(
                [
                    "annotate",
                    "franklin-import",
                    str(normalized),
                    str(source),
                    "--out",
                    str(root / "franklin"),
                    "--json",
                ]
            )
            self.assertEqual(am_result, 0)
            self.assertEqual(franklin_result, 0)
            self.assertEqual(
                load_annotation_manifest(root / "am")["summary"]["status_counts"],
                {"success": 4},
            )
            self.assertEqual(
                load_annotation_manifest(root / "franklin")["summary"]["status_counts"],
                {"success": 2},
            )

    def test_cli_gpn_csv_and_doctor(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            normalized = _normalization_bundle(root)
            score_root = _gpn_csv_root(root / "gpn")
            result = main(
                [
                    "annotate",
                    "gpn-star",
                    str(normalized),
                    "--source-root",
                    str(score_root),
                    "--source-format",
                    "csv",
                    "--out",
                    str(root / "scores"),
                    "--json",
                ]
            )
            self.assertEqual(result, 0)
            self.assertTrue((root / "scores" / "annotation_manifest.json").is_file())
            self.assertEqual(main(["doctor", "--json"]), 0)

    def test_cli_doctor_live_gpn_reports_pass(self) -> None:
        payload = {
            "status": "pass",
            "provider": "GPN-Star",
            "score_sets": [
                {"score_set": item.short_name, "status": "pass"}
                for item in GPN_STAR_SCORE_SETS
            ],
        }
        with mock.patch("comavi.cli.probe_gpn_star_remote", return_value=payload):
            with mock.patch("comavi.cli.installed_polars_version", return_value="2.1.0"):
                output = io.StringIO()
                with contextlib.redirect_stdout(output):
                    return_code = main(["doctor", "--live-gpn-star", "--json"])
        self.assertEqual(return_code, 0)
        report = json.loads(output.getvalue())
        gpn = report["capabilities"]["gpn_star_remote"]
        self.assertEqual(gpn["status"], "live_model_specific_sentinels_passed")
        self.assertEqual(gpn["live_probe"]["status"], "pass")

    def test_cli_doctor_live_gpn_fails_closed(self) -> None:
        with mock.patch(
            "comavi.cli.probe_gpn_star_remote",
            side_effect=AnnotationError("remote sentinel unavailable"),
        ):
            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                return_code = main(["doctor", "--live-gpn-star", "--json"])
        self.assertEqual(return_code, 3)
        report = json.loads(output.getvalue())
        gpn = report["capabilities"]["gpn_star_remote"]
        self.assertEqual(gpn["status"], "live_model_specific_sentinel_failed")
        self.assertIn("unavailable", gpn["live_probe"]["failure_reason"])



class _FakePolarsModule:
    def __init__(self, version: str) -> None:
        self.__version__ = version


def _sentinel_rows(score_set_name: str) -> list[dict[str, object]]:
    if score_set_name == "vertebrate":
        return [
            {
                "chrom": "21",
                "pos": 5_010_065,
                "ref": "T",
                "alt": alternate,
                "llr_calibrated": llr,
                "abs_llr_calibrated": absolute,
            }
            for alternate, llr, absolute in (
                ("A", -1.774, 1.774),
                ("C", -1.550, 1.550),
                ("G", -1.670, 1.670),
            )
        ]
    if score_set_name in {"mammalian", "primate"}:
        offset = 0.1 if score_set_name == "mammalian" else 0.2
        return [
            {
                "chrom": "21",
                "pos": 5_010_129,
                "ref": "A",
                "alt": alternate,
                "llr_calibrated": llr + offset,
                "abs_llr_calibrated": absolute + offset,
            }
            for alternate, llr, absolute in (
                ("C", -1.0, 1.0),
                ("G", -2.0, 2.0),
                ("T", -3.0, 3.0),
            )
        ]
    return []


class _SentinelPolarsReader:
    """Mixin-style deterministic row source for remote contract tests."""

    requested: list[tuple[str, str, tuple[int, ...]]]

    def _read_score_rows(self, score_set, chromosome, positions):
        self.requested.append((score_set.short_name, chromosome, tuple(positions)))
        expected_position = (
            5_010_065 if score_set.short_name == "vertebrate" else 5_010_129
        )
        if chromosome == "21" and expected_position in positions:
            return _sentinel_rows(score_set.short_name)
        if chromosome == "1" and 1_425_822 in positions:
            return [
                {
                    "chrom": "1",
                    "pos": 1_425_822,
                    "ref": "C",
                    "alt": "G",
                    "llr_calibrated": -4.75,
                    "abs_llr_calibrated": 0.213,
                }
            ]
        return []


class _ValidatedFakePolarsReader(
    _SentinelPolarsReader,
    __import__("comavi.annotations.gpn_star", fromlist=["GPNStarPolarsReader"])
    .GPNStarPolarsReader,
):
    def __init__(self, version: str = "1.42.1") -> None:
        super().__init__(polars_module=_FakePolarsModule(version))
        self.requested = []


class _MissingSentinelPolarsReader(
    __import__("comavi.annotations.gpn_star", fromlist=["GPNStarPolarsReader"])
    .GPNStarPolarsReader,
):
    def __init__(self) -> None:
        super().__init__(polars_module=_FakePolarsModule("1.42.1"))

    def _read_score_rows(self, score_set, chromosome, positions):
        return []


class _IncompleteSentinelPolarsReader(_ValidatedFakePolarsReader):
    def _read_score_rows(self, score_set, chromosome, positions):
        rows = super()._read_score_rows(score_set, chromosome, positions)
        if chromosome == "21":
            return rows[:2]
        return rows


class GPNStarBackendRegressionTests(unittest.TestCase):
    def test_remote_probe_validates_every_model_specific_sentinel(self) -> None:
        reader = _ValidatedFakePolarsReader(version="2.1.0")
        report = probe_gpn_star_remote(reader=reader)
        self.assertEqual(report["status"], "pass")
        self.assertEqual(
            [item["score_set"] for item in report["score_sets"]],
            ["vertebrate", "mammalian", "primate"],
        )
        self.assertTrue(
            all(item["row_count"] == 3 for item in report["score_sets"])
        )
        self.assertEqual(
            reader.requested,
            [
                ("vertebrate", "21", (5_010_065,)),
                ("mammalian", "21", (5_010_129,)),
                ("primate", "21", (5_010_129,)),
            ],
        )

    def test_remote_probe_reports_one_model_failure_without_masking_others(self) -> None:
        reader = _IncompleteSentinelPolarsReader()
        report = probe_gpn_star_remote(reader=reader)
        self.assertEqual(report["status"], "fail")
        self.assertEqual(
            [item["status"] for item in report["score_sets"]],
            ["fail", "fail", "fail"],
        )
        self.assertTrue(
            all(
                "three alternate-allele rows" in (item["failure_reason"] or "")
                for item in report["score_sets"]
            )
        )

    def test_polars_2_is_allowed_but_still_requires_live_validation(self) -> None:
        from comavi.annotations import GPNStarPolarsReader

        reader = GPNStarPolarsReader(polars_module=_FakePolarsModule("2.1.0"))
        self.assertEqual(reader.backend_validation_status, "pending")

    def test_mammalian_uses_its_own_shard_boundary_sentinel(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            normalized = _normalization_bundle(root)
            alleles = load_verified_genomic_alleles(normalized)
            reader = _ValidatedFakePolarsReader(version="2.1.0")
            bundle = annotate_gpn_star(
                alleles,
                input_manifest_sha256=alleles.manifest_sha256,
                score_sets=(GPN_STAR_SCORE_SETS[1],),
                reader=reader,
            )
        values = {item.score_name: item.numeric_value for item in bundle.results}
        self.assertEqual(values["llr_calibrated"], -4.75)
        self.assertEqual(values["abs_llr_calibrated"], 0.213)
        self.assertEqual(reader.backend_validation_status, "passed:mammalian")
        self.assertEqual(
            reader.requested[0],
            ("mammalian", "21", (5_010_129,)),
        )
        self.assertEqual(reader.requested[1][0:2], ("mammalian", "1"))

    def test_vertebrate_exact_dataset_card_sentinel_is_preserved(self) -> None:
        reader = _ValidatedFakePolarsReader()
        reader.query(GPN_STAR_SCORE_SETS[0], [])
        # Empty user queries intentionally skip remote access.
        self.assertEqual(reader.backend_validation_status, "pending")
        from comavi.domain import GenomeBuild, GenomicAllele

        allele = GenomicAllele(
            genome_build=GenomeBuild.GRCH38,
            chromosome="1",
            position_1based=1_425_822,
            reference="C",
            alternate="G",
        )
        reader.query(GPN_STAR_SCORE_SETS[0], [allele])
        self.assertEqual(reader.backend_validation_status, "passed:vertebrate")
        self.assertEqual(
            reader.requested[0],
            ("vertebrate", "21", (5_010_065,)),
        )

    def test_primate_uses_model_specific_boundary_sentinel(self) -> None:
        reader = _ValidatedFakePolarsReader()
        from comavi.domain import GenomeBuild, GenomicAllele

        allele = GenomicAllele(
            genome_build=GenomeBuild.GRCH38,
            chromosome="1",
            position_1based=1_425_822,
            reference="C",
            alternate="G",
        )
        reader.query(GPN_STAR_SCORE_SETS[2], [allele])
        self.assertEqual(reader.backend_validation_status, "passed:primate")
        self.assertEqual(
            reader.requested[0],
            ("primate", "21", (5_010_129,)),
        )

    def test_missing_model_specific_sentinel_is_provider_error(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            normalized = _normalization_bundle(root)
            alleles = load_verified_genomic_alleles(normalized)
            bundle = annotate_gpn_star(
                alleles,
                input_manifest_sha256=alleles.manifest_sha256,
                score_sets=(GPN_STAR_SCORE_SETS[1],),
                reader=_MissingSentinelPolarsReader(),
            )
        self.assertEqual(bundle.results[0].status.value, "provider_error")
        self.assertIn("mammalian", bundle.results[0].failure_reason)
        self.assertEqual(bundle.issues[0].code, "gpn_star_query_failed")

    def test_incomplete_three_alternate_sentinel_is_provider_error(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            normalized = _normalization_bundle(root)
            alleles = load_verified_genomic_alleles(normalized)
            bundle = annotate_gpn_star(
                alleles,
                input_manifest_sha256=alleles.manifest_sha256,
                score_sets=(GPN_STAR_SCORE_SETS[2],),
                reader=_IncompleteSentinelPolarsReader(),
            )
        self.assertEqual(bundle.results[0].status.value, "provider_error")
        self.assertIn("three alternate-allele rows", bundle.results[0].failure_reason)


if __name__ == "__main__":
    unittest.main()
