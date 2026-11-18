"""Controlled vocabularies used by the v8 data model."""

from __future__ import annotations

from enum import Enum


class GenomeBuild(str, Enum):
    GRCH37 = "GRCh37"
    GRCH38 = "GRCh38"


class GenomicVariantKind(str, Enum):
    SNV = "snv"
    MNV = "mnv"
    INSERTION = "insertion"
    DELETION = "deletion"
    INDEL = "indel"


class ConsequenceType(str, Enum):
    MISSENSE = "missense"
    STOP_GAIN = "stop_gain"
    FRAMESHIFT = "frameshift"
    INFRAME_INSERTION = "inframe_insertion"
    INFRAME_DELETION = "inframe_deletion"
    SPLICE = "splice"
    SYNONYMOUS = "synonymous"
    NONCODING = "noncoding"
    OTHER = "other"


class StructureMethod(str, Enum):
    ALPHAFOLD = "alphafold"
    OTHER_PREDICTED = "other_predicted"
    X_RAY = "x_ray"
    CRYO_EM = "cryo_em"
    NMR = "nmr"
    INTEGRATIVE = "integrative"
    OTHER = "other"


class StructureProvider(str, Enum):
    PDB = "pdb"
    ALPHAFOLD_DB = "alphafold_db"
    USER_UPLOAD = "user_upload"
    GENERATED = "generated"
    OTHER = "other"


class StructureFormat(str, Enum):
    MMCIF = "mmcif"
    PDB = "pdb"


class PolymerType(str, Enum):
    PROTEIN = "protein"
    DNA = "dna"
    RNA = "rna"
    DNA_RNA_HYBRID = "dna_rna_hybrid"
    OTHER_POLYMER = "other_polymer"
    NONPOLYMER = "nonpolymer"


class AnalysisAxis(str, Enum):
    MONOMER_STABILITY = "monomer_stability"
    COMPLEX_FOLDING = "complex_folding"
    PROTEIN_PROTEIN_BINDING = "protein_protein_binding"
    PROTEIN_DNA_BINDING = "protein_dna_binding"
    PROTEIN_RNA_BINDING = "protein_rna_binding"
    CONTACT_GEOMETRY = "contact_geometry"


class EvaluationStatus(str, Enum):
    SUCCESS = "success"
    NOT_EVALUABLE = "not_evaluable"
    INPUT_ERROR = "input_error"
    ENGINE_ERROR = "engine_error"
    QUALITY_GATE_FAILED = "quality_gate_failed"
    SKIPPED = "skipped"
    NOT_APPLICABLE = "not_applicable"


class AnnotationStatus(str, Enum):
    SUCCESS = "success"
    NOT_AVAILABLE = "not_available"
    UNSUPPORTED_VARIANT_TYPE = "unsupported_variant_type"
    REQUIRES_GENOMIC_ALLELE = "requires_genomic_allele"
    PROVIDER_ERROR = "provider_error"
    RATE_LIMITED = "rate_limited"
    MISSING_CREDENTIALS = "missing_credentials"
    NOT_REQUESTED = "not_requested"


class QualityStatus(str, Enum):
    PASS = "pass"
    CAUTION = "caution"
    FAIL = "fail"
    NOT_ASSESSED = "not_assessed"


class MappingMethod(str, Enum):
    SIFTS = "sifts"
    EXACT_SEQUENCE = "exact_sequence"
    SEQUENCE_ALIGNMENT = "sequence_alignment"
    USER_CONFIRMED = "user_confirmed"
    LEGACY_OFFSET = "legacy_offset"


class MappingStatus(str, Enum):
    EXACT = "exact"
    AMBIGUOUS = "ambiguous"
    REFERENCE_MISMATCH = "reference_mismatch"
    MISSING = "missing"


class SequenceMappingStatus(str, Enum):
    EXACT = "exact"
    ALIGNED = "aligned"
    REVIEW_REQUIRED = "review_required"
    AMBIGUOUS = "ambiguous"
    FAILED = "failed"
