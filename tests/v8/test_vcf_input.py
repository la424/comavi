from __future__ import annotations

import gzip
import tempfile
import unittest
from pathlib import Path

from comavi.domain import GenomeBuild
from comavi.inputs import InputFormat, detect_input_format, load_variant_input


VCF_HEADER = (
    "##fileformat=VCFv4.2\n"
    "##reference=GRCh38\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n"
)


class VcfInputTests(unittest.TestCase):
    def test_multiallelic_decomposition_and_sample_omission(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "variants.vcf"
            path.write_text(
                VCF_HEADER
                + "1\t100\trs1\tA\tG,T\t50\tPASS\t.\tGT\t0/1\n",
                encoding="utf-8",
            )
            self.assertIs(detect_input_format(path), InputFormat.VCF)
            bundle = load_variant_input(path)
        self.assertEqual(bundle.genome_build, GenomeBuild.GRCH38)
        self.assertEqual(len(bundle.genomic_alleles), 2)
        self.assertEqual(len(bundle.source_links), 2)
        self.assertEqual(bundle.source_links[0].source_subrecord_index, 1)
        self.assertEqual(bundle.source_links[1].source_subrecord_index, 2)
        self.assertEqual(dict(bundle.metadata)["sample_values_retained"], "false")
        serialized = str(bundle.to_record())
        self.assertNotIn("0/1", serialized)

    def test_gzipped_vcf_is_supported(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "variants.vcf.gz"
            with gzip.open(path, "wt", encoding="utf-8") as handle:
                handle.write(VCF_HEADER)
                handle.write("chrX\t20\t.\tC\tT\t.\tPASS\t.\n")
            bundle = load_variant_input(path)
        self.assertEqual(bundle.genomic_alleles[0].chromosome, "chrX")

    def test_symbolic_allele_is_explicit_error(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "variants.vcf"
            path.write_text(
                VCF_HEADER + "1\t100\tdeletion\tA\t<DEL>\t.\tPASS\t.\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path)
        self.assertEqual(len(bundle.genomic_alleles), 0)
        self.assertEqual(bundle.issues[0].code, "unsupported_vcf_allele")

    def test_build_is_required_when_metadata_is_silent(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "variants.vcf"
            path.write_text(
                "##fileformat=VCFv4.2\n"
                "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                "1\t100\t.\tA\tG\t.\tPASS\t.\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path)
        self.assertEqual(bundle.issues[0].code, "missing_genome_build")

    def test_build_override_conflict_fails_closed(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "variants.vcf"
            path.write_text(
                VCF_HEADER + "1\t100\t.\tA\tG\t.\tPASS\t.\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path, genome_build="GRCh37")
        self.assertEqual(bundle.issues[0].code, "genome_build_conflict")

    def test_swapped_fixed_vcf_columns_fail_closed(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            path = Path(temporary) / "variants.vcf"
            path.write_text(
                "##fileformat=VCFv4.2\n"
                "##reference=GRCh38\n"
                "#CHROM\tPOS\tID\tALT\tREF\tQUAL\tFILTER\tINFO\n"
                "1\t100\t.\tG\tA\t.\tPASS\t.\n",
                encoding="utf-8",
            )
            bundle = load_variant_input(path)
        self.assertEqual(bundle.issues[0].code, "invalid_vcf_header")
        self.assertEqual(len(bundle.genomic_alleles), 0)



if __name__ == "__main__":
    unittest.main()
