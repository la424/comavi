"""Independent protein-DNA geometry support for COMAVI v8."""

from .bundle_io import load_protein_dna_geometry
from .errors import (
    FoldXDNAContactError,
    FoldXDNAContactOutputExistsError,
    ProteinDNAGeometryError,
    ProteinDNAGeometryOutputExistsError,
)
from .foldx_contact_bundle_io import (
    foldx_dnacontact_manifest_sha256,
    load_foldx_dnacontact_verification,
)
from .foldx_contact_capture import verify_foldx_dnacontact_capture
from .foldx_contact_models import (
    FoldXContactCoordinateSensitivity,
    FoldXContactMappedResidue,
    FoldXDNAContactCaptureBundle,
    FoldXDNAContactCaptureResult,
    FoldXDNAContactCoordinateState,
    FoldXDNAContactIssue,
    FoldXDNAContactScope,
    FoldXDNAContactSection,
    FoldXGeometrySetComparison,
    FoldXRepairCoordinateSummary,
    RequiredResidueContactConclusion,
    RequiredResidueContactEvidence,
)
from .geometry import analyze_protein_dna_contacts, classify_dna_atom_region
from .models import (
    DNAAtomRegion,
    NucleotideContactSummary,
    ProteinDNAContactPair,
    ProteinDNAGeometryBundle,
    ProteinDNAGeometryIssue,
    ProteinDNAGeometryParameters,
    ProteinDNAGeometryResult,
    ResidueContactSummary,
    ResidueDistanceStatus,
    ResidueProximityClass,
)
from .output import write_protein_dna_geometry

__all__ = [
    "FoldXContactCoordinateSensitivity",
    "FoldXContactMappedResidue",
    "FoldXDNAContactCaptureBundle",
    "FoldXDNAContactCaptureResult",
    "FoldXDNAContactCoordinateState",
    "FoldXDNAContactError",
    "FoldXDNAContactIssue",
    "FoldXDNAContactOutputExistsError",
    "FoldXDNAContactScope",
    "FoldXDNAContactSection",
    "FoldXGeometrySetComparison",
    "FoldXRepairCoordinateSummary",
    "RequiredResidueContactConclusion",
    "RequiredResidueContactEvidence",
    "DNAAtomRegion",
    "NucleotideContactSummary",
    "ProteinDNAContactPair",
    "ProteinDNAGeometryBundle",
    "ProteinDNAGeometryError",
    "ProteinDNAGeometryIssue",
    "ProteinDNAGeometryOutputExistsError",
    "ProteinDNAGeometryParameters",
    "ProteinDNAGeometryResult",
    "ResidueContactSummary",
    "ResidueDistanceStatus",
    "ResidueProximityClass",
    "analyze_protein_dna_contacts",
    "classify_dna_atom_region",
    "foldx_dnacontact_manifest_sha256",
    "load_foldx_dnacontact_verification",
    "load_protein_dna_geometry",
    "verify_foldx_dnacontact_capture",
    "write_protein_dna_geometry",
]
