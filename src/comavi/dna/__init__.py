"""Independent protein-DNA geometry support for COMAVI v8."""

from .bundle_io import load_protein_dna_geometry
from .errors import ProteinDNAGeometryError, ProteinDNAGeometryOutputExistsError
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
    "load_protein_dna_geometry",
    "write_protein_dna_geometry",
]
