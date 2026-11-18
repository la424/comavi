from __future__ import annotations

import unittest

from comavi.domain import (
    AnalysisAxis,
    AnalysisView,
    Component,
    DomainValidationError,
    MappingMethod,
    MappingStatus,
    PartnerGroup,
    PolymerType,
    ResidueAddress,
    ResidueMapping,
    ResidueQualityAssessment,
    SequenceAccession,
    StructureFormat,
    StructureMethod,
    StructureProvider,
    StructuralSystem,
    StructureSource,
)

_SHA = "a" * 64


class StructureModelTests(unittest.TestCase):
    def test_cryo_em_is_first_class_and_not_pseudo_plddt(self) -> None:
        structure = StructureSource(
            provider=StructureProvider.PDB,
            method=StructureMethod.CRYO_EM,
            source_format=StructureFormat.MMCIF,
            source_sha256=_SHA,
            accession="6LTJ",
            biological_assembly_id="1",
            global_resolution_angstrom=3.7,
        )
        self.assertTrue(structure.is_experimental)
        self.assertTrue(structure.structure_id.startswith("st_"))
        record = structure.to_record()
        self.assertEqual(record["method"], "cryo_em")
        self.assertNotIn("plddt", record)


    def test_structure_enums_accept_serialized_values(self) -> None:
        structure = StructureSource(
            provider="pdb",
            method="cryo_em",
            source_format="mmcif",
            source_sha256=_SHA,
            accession="6LTJ",
            global_resolution_angstrom=3.7,
        )
        self.assertEqual(structure.method, StructureMethod.CRYO_EM)

    def test_predicted_structure_cannot_misuse_resolution(self) -> None:
        with self.assertRaises(DomainValidationError):
            StructureSource(
                provider=StructureProvider.ALPHAFOLD_DB,
                method=StructureMethod.ALPHAFOLD,
                source_format=StructureFormat.MMCIF,
                source_sha256=_SHA,
                accession="AF-P60709-F1",
                global_resolution_angstrom=2.0,
            )

    def test_repeated_component_instances_remain_distinct(self) -> None:
        first = Component(
            structure_id="st_example",
            polymer_type=PolymerType.PROTEIN,
            source_asym_id="A",
            copy_index=1,
            label="ACTB#1",
            gene="ACTB",
        )
        second = Component(
            structure_id="st_example",
            polymer_type=PolymerType.PROTEIN,
            source_asym_id="B",
            copy_index=2,
            label="ACTB#2",
            gene="ACTB",
        )
        self.assertNotEqual(first.component_id, second.component_id)

    def test_exact_mapping_requires_reference_identity(self) -> None:
        residue = ResidueAddress("A", label_seq_id=117, author_seq_id=117)
        with self.assertRaises(DomainValidationError):
            ResidueMapping(
                structure_id="st_example",
                component_id="cmp_example",
                protein_accession=SequenceAccession("P60709"),
                protein_position=117,
                residue=residue,
                method=MappingMethod.EXACT_SEQUENCE,
                status=MappingStatus.EXACT,
                reference_identity_confirmed=False,
            )

    def test_ppi_axis_never_infers_all_pairs(self) -> None:
        with self.assertRaisesRegex(DomainValidationError, "explicit partner group"):
            AnalysisView(
                structure_id="st_example",
                name="unsafe_all_pairs",
                included_component_ids=("cmp_a", "cmp_b", "cmp_c"),
                supported_axes=frozenset({AnalysisAxis.PROTEIN_PROTEIN_BINDING}),
                target_component_id="cmp_a",
            )

    def test_partner_groups_must_be_inside_view(self) -> None:
        group = PartnerGroup("target-partner", ("cmp_a", "cmp_missing"))
        with self.assertRaises(DomainValidationError):
            AnalysisView(
                structure_id="st_example",
                name="invalid_membership",
                included_component_ids=("cmp_a", "cmp_b"),
                supported_axes=frozenset({AnalysisAxis.PROTEIN_PROTEIN_BINDING}),
                target_component_id="cmp_a",
                partner_groups=(group,),
            )

    def test_dna_axis_requires_explicit_target(self) -> None:
        with self.assertRaisesRegex(DomainValidationError, "explicit target"):
            AnalysisView(
                structure_id="st_example",
                name="dna_without_target",
                included_component_ids=("cmp_protein", "cmp_dna_1", "cmp_dna_2"),
                supported_axes=frozenset({AnalysisAxis.PROTEIN_DNA_BINDING}),
                nucleic_acid_component_ids=("cmp_dna_1", "cmp_dna_2"),
            )

    def test_non_target_protein_components_need_not_have_gene_mapping(self) -> None:
        component = Component(
            structure_id="st_example",
            polymer_type=PolymerType.PROTEIN,
            source_asym_id="Z",
            copy_index=1,
            label="unmapped accessory protein",
        )
        self.assertIsNone(component.gene)

    def test_ppi_partner_group_must_include_target(self) -> None:
        group = PartnerGroup("unrelated pair", ("cmp_b", "cmp_c"))
        with self.assertRaisesRegex(DomainValidationError, "include the target"):
            AnalysisView(
                structure_id="st_example",
                name="invalid_target_group",
                included_component_ids=("cmp_a", "cmp_b", "cmp_c"),
                supported_axes=frozenset({AnalysisAxis.PROTEIN_PROTEIN_BINDING}),
                target_component_id="cmp_a",
                partner_groups=(group,),
            )

    def test_dna_axis_requires_explicit_nucleic_acid_components(self) -> None:
        with self.assertRaisesRegex(DomainValidationError, "explicit nucleic-acid"):
            AnalysisView(
                structure_id="st_example",
                name="dna_without_declared_dna",
                included_component_ids=("cmp_protein", "cmp_dna_1", "cmp_dna_2"),
                supported_axes=frozenset({AnalysisAxis.PROTEIN_DNA_BINDING}),
                target_component_id="cmp_protein",
            )

    def test_experimental_quality_cannot_use_plddt(self) -> None:
        with self.assertRaisesRegex(DomainValidationError, "must not be represented"):
            ResidueQualityAssessment(
                structure_id="st_6ltj",
                component_id="cmp_actb",
                mapping_id="map_actb_117",
                method=StructureMethod.CRYO_EM,
                status="pass",
                residue_modeled=True,
                sidechain_complete=True,
                plddt=100.0,
            )

    def test_cryo_em_quality_retains_resolution_and_caution_reason(self) -> None:
        quality = ResidueQualityAssessment(
            structure_id="st_6ltj",
            component_id="cmp_actb",
            mapping_id="map_actb_117",
            method=StructureMethod.CRYO_EM,
            status="caution",
            residue_modeled=True,
            backbone_complete=True,
            sidechain_complete=False,
            local_resolution_angstrom=4.1,
            occupancy=1.0,
            reasons=("side chain incomplete",),
        )
        self.assertIsNone(quality.plddt)
        self.assertTrue(quality.assessment_id.startswith("qa_"))

    def test_structural_system_declares_primary_view(self) -> None:
        system = StructuralSystem(
            name="human_cBAF_nucleosome",
            biological_context="cBAF bound to a nucleosome",
            structure_ids=("st_6ltj", "st_9rmc"),
            view_ids=("view_primary", "view_sensitivity"),
            primary_view_id="view_primary",
        )
        self.assertTrue(system.system_id.startswith("sys_"))
        with self.assertRaises(DomainValidationError):
            StructuralSystem(
                name="invalid",
                biological_context="test",
                structure_ids=("st_6ltj",),
                view_ids=("view_primary",),
                primary_view_id="view_missing",
            )

    def test_valid_explicit_view(self) -> None:
        group = PartnerGroup("ARP module", ("cmp_smarca4", "cmp_actl6a"))
        view = AnalysisView(
            structure_id="st_6ltj",
            name="cbaf_arp_module",
            included_component_ids=("cmp_smarca4", "cmp_actl6a", "cmp_actb"),
            supported_axes=frozenset(
                {
                    AnalysisAxis.COMPLEX_FOLDING,
                    AnalysisAxis.PROTEIN_PROTEIN_BINDING,
                }
            ),
            target_component_id="cmp_smarca4",
            partner_groups=(group,),
        )
        self.assertTrue(view.view_id.startswith("view_"))


if __name__ == "__main__":
    unittest.main()
