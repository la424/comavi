from __future__ import annotations

import unittest
from datetime import datetime, timedelta, timezone

from comavi.version import ENGINE_VERSION

from comavi.domain import (
    AnalysisAxis,
    AnnotationResult,
    AnnotationStatus,
    BinaryProvenance,
    DomainValidationError,
    EvaluationStatus,
    FileProvenance,
    QualityStatus,
    RunProvenance,
    StructuralAxisResult,
)


class ResultModelTests(unittest.TestCase):
    def test_successful_structural_result_requires_value_and_units(self) -> None:
        result = StructuralAxisResult(
            variant_id="pv_example",
            system_id="sys_example",
            view_id="view_example",
            component_id="cmp_example",
            axis=AnalysisAxis.MONOMER_STABILITY,
            metric_name="ddg_median",
            status=EvaluationStatus.SUCCESS,
            quality_status=QualityStatus.PASS,
            value=1.25,
            units="kcal/mol",
            replicate_count=5,
            dispersion=0.1,
        )
        self.assertEqual(result.value, 1.25)
        with self.assertRaises(DomainValidationError):
            StructuralAxisResult(
                variant_id="pv_example",
                system_id="sys_example",
                view_id="view_example",
                component_id="cmp_example",
                axis=AnalysisAxis.MONOMER_STABILITY,
                metric_name="ddg_median",
                status=EvaluationStatus.SUCCESS,
                quality_status=QualityStatus.PASS,
            )

    def test_non_success_result_cannot_hide_a_number(self) -> None:
        with self.assertRaises(DomainValidationError):
            StructuralAxisResult(
                variant_id="pv_example",
                system_id="sys_example",
                view_id="view_example",
                component_id="cmp_example",
                axis=AnalysisAxis.MONOMER_STABILITY,
                metric_name="ddg_median",
                status=EvaluationStatus.NOT_EVALUABLE,
                quality_status=QualityStatus.FAIL,
                value=2.0,
                units="kcal/mol",
                failure_reason="residue unresolved",
            )

    def test_ppi_result_requires_explicit_partner_identity(self) -> None:
        with self.assertRaises(DomainValidationError):
            StructuralAxisResult(
                variant_id="pv_example",
                system_id="sys_example",
                view_id="view_example",
                component_id="cmp_example",
                axis=AnalysisAxis.PROTEIN_PROTEIN_BINDING,
                metric_name="ddg_binding_median",
                status=EvaluationStatus.SUCCESS,
                quality_status=QualityStatus.PASS,
                value=2.0,
                units="kcal/mol",
            )

    def test_annotation_success_has_exactly_one_value_type(self) -> None:
        result = AnnotationResult(
            variant_id="ga_example",
            provider="gpn_star",
            model="vertebrate",
            score_name="llr_calibrated",
            status=AnnotationStatus.SUCCESS,
            dataset_revision="2026-01",
            numeric_value=-4.2,
        )
        self.assertEqual(result.numeric_value, -4.2)
        with self.assertRaises(DomainValidationError):
            AnnotationResult(
                variant_id="ga_example",
                provider="gpn_star",
                model="vertebrate",
                score_name="llr_calibrated",
                status=AnnotationStatus.SUCCESS,
                dataset_revision="2026-01",
                numeric_value=-4.2,
                text_value="duplicate",
            )

    def test_unavailable_annotation_has_a_reason_not_a_blank_cell(self) -> None:
        result = AnnotationResult(
            variant_id="pv_example",
            provider="alphagenome",
            model="atlas",
            score_name="variant_effect",
            status=AnnotationStatus.REQUIRES_GENOMIC_ALLELE,
            dataset_revision="unknown",
            failure_reason="protein-only input has no exact genomic allele",
        )
        self.assertIsNone(result.numeric_value)


class ProvenanceTests(unittest.TestCase):
    def test_run_provenance_serializes_without_absolute_paths(self) -> None:
        source = FileProvenance(
            role="source_structure",
            relative_path="inputs/6ltj.cif",
            sha256="b" * 64,
            size_bytes=100,
        )
        foldx = BinaryProvenance(
            binary_name="foldx",
            sha256="c" * 64,
            size_bytes=200,
            reported_version="FoldX 5.1",
        )
        run = RunProvenance(
            run_id="run_example",
            started_at_utc=datetime(2026, 11, 2, tzinfo=timezone.utc),
            repository_commit="abcdef1",
            input_files=(source,),
            foldx=foldx,
        )
        record = run.to_record()
        self.assertEqual(record["engine_version"], ENGINE_VERSION)
        self.assertEqual(record["structural_score_specification"], "ISDS-v1")
        self.assertEqual(record["protein_dna_specification"], "DNA-axis-beta1")
        self.assertEqual(record["input_files"][0]["relative_path"], "inputs/6ltj.cif")

    def test_provenance_rejects_naive_time(self) -> None:
        with self.assertRaises(DomainValidationError):
            RunProvenance(
                run_id="run_example",
                started_at_utc=datetime(2026, 11, 2),
                repository_commit="abcdef1",
                input_files=(),
            )

    def test_provenance_requires_utc_not_only_an_aware_time(self) -> None:
        with self.assertRaises(DomainValidationError):
            RunProvenance(
                run_id="run_example",
                started_at_utc=datetime(
                    2026, 11, 2, tzinfo=timezone(timedelta(hours=-5))
                ),
                repository_commit="abcdef1",
                input_files=(),
            )

    def test_file_provenance_rejects_parent_and_windows_paths(self) -> None:
        for path in ("../secret.txt", "..\\secret.txt", "C:\\secret.txt"):
            with self.subTest(path=path):
                with self.assertRaises(DomainValidationError):
                    FileProvenance(
                        role="input",
                        relative_path=path,
                        sha256="d" * 64,
                        size_bytes=1,
                    )


if __name__ == "__main__":
    unittest.main()
