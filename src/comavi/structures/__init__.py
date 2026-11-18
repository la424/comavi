"""Public structure-inspection and reference-mapping interface."""

from .bundle_io import inspection_manifest_sha256, load_structure_inspection
from .errors import ReferenceMappingError, StructureInspectionError
from .mapping_models import (
    ComponentReferenceAssignment,
    ComponentSequenceMapping,
    MappingIssue,
    ReferenceMappingBundle,
    ReferenceSequence,
    ResidueSequenceMapping,
)
from .mapping_output import MappingOutputExistsError, write_reference_mapping
from .mmcif import inspect_mmcif
from .models import (
    AssemblyDefinition,
    AssemblyGenerator,
    InspectedComponent,
    NonpolymerClass,
    ObservedResidue,
    StructureInspectionBundle,
    StructureIssue,
    StructureIssueSeverity,
)
from .output import StructureOutputExistsError, write_structure_inspection
from .reference_mapping import map_structure_references

__all__ = [
    "AssemblyDefinition",
    "AssemblyGenerator",
    "ComponentReferenceAssignment",
    "ComponentSequenceMapping",
    "InspectedComponent",
    "MappingIssue",
    "MappingOutputExistsError",
    "NonpolymerClass",
    "ObservedResidue",
    "ReferenceMappingBundle",
    "ReferenceMappingError",
    "ReferenceSequence",
    "ResidueSequenceMapping",
    "StructureInspectionBundle",
    "StructureInspectionError",
    "StructureIssue",
    "StructureIssueSeverity",
    "StructureOutputExistsError",
    "inspect_mmcif",
    "inspection_manifest_sha256",
    "load_structure_inspection",
    "map_structure_references",
    "write_reference_mapping",
    "write_structure_inspection",
]
