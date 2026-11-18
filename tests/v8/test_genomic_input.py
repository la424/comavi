from __future__ import annotations

import tempfile
import unittest
from pathlib import Path

from comavi.domain import ConsequenceType, GenomeBuild
from comavi.inputs import InputFormat, detect_input_format, load_variant_input


class GenomicCsvTests(unittest.TestCase):
    def test_reads_exact_allele_and_linked_missense_consequence(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "genomic.csv"
            path.write_text(
                "genome_build,chrom,pos,ref,alt,gene,transcript,hgvsc,"
                "consequence_type,protein,hgvsp,ref_aa,protein_position,alt_aa,id\n"
                "GRCh38,7,5529173,C,A,ACTB,NM_001101.5,c.351G>T,"
                "missense_variant,NP_001092.1,p.Glu117Asp,E,117,D,clinvar-1\n",
                encoding="utf-8",
            )
            self.assertIs(detect_input_format(path), InputFormat.GENOMIC_CSV)
            bundle = load_variant_input(path)
        self.assertEqual(bundle.genome_build, GenomeBuild.GRCH38)
        self.assertEqual(len(bundle.genomic_alleles), 1)
        self.assertEqual(len(bundle.transcript_consequences), 1)
        self.assertEqual(len(bundle.protein_consequences), 1)
        self.assertEqual(
            bundle.transcript_consequences[0].consequence_type,
            ConsequenceType.MISSENSE,
        )
        self.assertTrue(
            bundle.protein_consequences[0].is_structurally_scorable_missense
        )
        self.assertEqual(bundle.source_links[0].source_record_id, "clinvar-1")

    def test_accession_prefixed_hgvs_is_normalized_with_provenance_action(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "genomic.csv"
            path.write_text(
                "genome_build,chromosome,position,reference,alternate,gene,"
                "transcript,hgvsc,consequence_type,protein,hgvsp,ref_aa,"
                "protein_position,alt_aa\n"
                "GRCh38,7,5529173,C,A,ACTB,NM_001101.5,"
                "NM_001101.5:c.351G>T,missense,NP_001092.1,"
                "NP_001092.1:p.Glu117Asp,E,117,D\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path)
        self.assertEqual(bundle.transcript_consequences[0].hgvsc, "c.351G>T")
        self.assertEqual(bundle.protein_consequences[0].hgvsp, "p.Glu117Asp")
        actions = bundle.source_links[0].normalization_actions
        self.assertIn("stripped_transcript_hgvs_accession_prefix", actions)
        self.assertIn("stripped_protein_hgvs_accession_prefix", actions)

    def test_uniprot_accession_can_coexist_with_refseq_hgvsp_prefix(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "genomic.csv"
            path.write_text(
                "genome_build,chromosome,position,reference,alternate,gene,"
                "transcript,hgvsc,consequence_type,protein,hgvsp,ref_aa,"
                "protein_position,alt_aa\n"
                "GRCh38,7,5529173,C,A,ACTB,NM_001101.5,c.351G>T,"
                "missense,P60709,NP_001092.1:p.Glu117Asp,E,117,D\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path)
        self.assertEqual(bundle.protein_consequences[0].protein.display, "P60709")
        self.assertIn(
            "protein_hgvs_prefix_uses_different_accession_namespace",
            bundle.source_links[0].normalization_actions,
        )

    def test_same_namespace_protein_hgvs_mismatch_is_an_error(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "genomic.csv"
            path.write_text(
                "genome_build,chromosome,position,reference,alternate,gene,"
                "transcript,hgvsc,consequence_type,protein,hgvsp,ref_aa,"
                "protein_position,alt_aa\n"
                "GRCh38,7,5529173,C,A,ACTB,NM_001101.5,c.351G>T,"
                "missense,NP_001092.1,NP_999999.1:p.Glu117Asp,E,117,D\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path)
        self.assertEqual(len(bundle.protein_consequences), 0)
        self.assertEqual(bundle.issues[0].code, "invalid_protein_consequence")

    def test_hgvs_accession_mismatch_is_an_error(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "genomic.csv"
            path.write_text(
                "genome_build,chromosome,position,reference,alternate,gene,"
                "transcript,hgvsc,consequence_type\n"
                "GRCh38,1,100,A,G,GENE1,NM_000001.1,"
                "NM_999999.1:c.10A>G,noncoding\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path)
        self.assertEqual(len(bundle.transcript_consequences), 0)
        self.assertEqual(bundle.issues[0].code, "invalid_transcript_consequence")
        self.assertIn("disagrees", bundle.issues[0].message)

    def test_noncoding_hgvsc_n_dot_is_supported(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "genomic.csv"
            path.write_text(
                "genome_build,chromosome,position,reference,alternate,gene,"
                "transcript,hgvsc,consequence_type\n"
                "GRCh38,1,100,A,G,GENE1,NR_000001.2,n.10A>G,noncoding\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path)
        self.assertEqual(bundle.transcript_consequences[0].hgvsc, "n.10A>G")

    def test_minimal_representation_is_recorded(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "genomic.csv"
            path.write_text(
                "chromosome,position,reference,alternate\n"
                "chr1,100,AC,AT\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path, genome_build="hg38")
        allele = bundle.genomic_alleles[0]
        self.assertEqual(
            (allele.position_1based, allele.reference, allele.alternate),
            (101, "C", "T"),
        )
        self.assertIn(
            "trimmed_common_vcf_context",
            bundle.source_links[0].normalization_actions,
        )

    def test_partial_transcript_fields_do_not_create_consequence(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "genomic.csv"
            path.write_text(
                "genome_build,chromosome,position,reference,alternate,gene,transcript\n"
                "GRCh38,1,100,A,G,GENE1,NM_000001.1\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path)
        self.assertEqual(len(bundle.genomic_alleles), 1)
        self.assertEqual(len(bundle.transcript_consequences), 0)
        self.assertEqual(bundle.issues[0].code, "incomplete_transcript_consequence")


    def test_reference_build_patch_notation_is_supported(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "genomic.csv"
            path.write_text(
                "genome_build,chromosome,position,reference,alternate\n"
                "GRCh38.p13,1,100,A,G\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path)
        self.assertEqual(bundle.genome_build, GenomeBuild.GRCH38)

    def test_build_conflict_is_row_error(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "genomic.csv"
            path.write_text(
                "genome_build,chromosome,position,reference,alternate\n"
                "GRCh37,1,100,A,G\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path, genome_build="GRCh38")
        self.assertTrue(bundle.has_errors)
        self.assertEqual(bundle.issues[0].code, "invalid_genomic_allele")
        self.assertEqual(len(bundle.genomic_alleles), 0)


if __name__ == "__main__":
    unittest.main()
