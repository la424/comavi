"""Modular genomic and protein annotation providers for COMAVI v8."""

from .alphagenome import (
    ALPHAGENOME_API_KEY_ENV,
    ALPHAGENOME_PROVIDER_VERSION,
    AVI_SCORERS,
    DEFAULT_ATLAS_SCORERS,
    annotate_alphagenome_atlas,
)
from .errors import AnnotationError, AnnotationOutputExistsError
from .gpn_star import (
    GPN_STAR_DATASET,
    GPN_STAR_DATASET_REVISION,
    GPN_STAR_PROVIDER_VERSION,
    GPN_STAR_SCORE_SETS,
    GPNStarCSVReader,
    GPNStarPolarsReader,
    GPNStarReader,
    GPNStarScore,
    GPNStarScoreSet,
    annotate_gpn_star,
    installed_polars_version,
    score_sets_from_names,
)
from .legacy_imports import (
    ALPHAMISSENSE_IMPORT_PROVIDER,
    ALPHAMISSENSE_IMPORT_VERSION,
    FRANKLIN_IMPORT_PROVIDER,
    FRANKLIN_IMPORT_VERSION,
    annotate_alphamissense_import,
    annotate_franklin_import,
)
from .models import AnnotationBundle, AnnotationIssue, AnnotationIssueSeverity
from .output import load_annotation_manifest, write_annotation_bundle
from .protocol import AnnotationProvider
from .variant_input import (
    VerifiedGenomicAlleles,
    VerifiedProteinSubstitutions,
    load_verified_genomic_alleles,
    load_verified_protein_substitutions,
)

__all__ = [
    "ALPHAGENOME_API_KEY_ENV",
    "ALPHAGENOME_PROVIDER_VERSION",
    "ALPHAMISSENSE_IMPORT_PROVIDER",
    "ALPHAMISSENSE_IMPORT_VERSION",
    "FRANKLIN_IMPORT_PROVIDER",
    "FRANKLIN_IMPORT_VERSION",
    "AVI_SCORERS",
    "DEFAULT_ATLAS_SCORERS",
    "GPN_STAR_DATASET",
    "GPN_STAR_DATASET_REVISION",
    "GPN_STAR_PROVIDER_VERSION",
    "GPN_STAR_SCORE_SETS",
    "AnnotationBundle",
    "AnnotationError",
    "AnnotationIssue",
    "AnnotationIssueSeverity",
    "AnnotationOutputExistsError",
    "AnnotationProvider",
    "GPNStarCSVReader",
    "GPNStarPolarsReader",
    "GPNStarReader",
    "GPNStarScore",
    "GPNStarScoreSet",
    "VerifiedGenomicAlleles",
    "VerifiedProteinSubstitutions",
    "annotate_alphagenome_atlas",
    "annotate_alphamissense_import",
    "annotate_franklin_import",
    "annotate_gpn_star",
    "installed_polars_version",
    "load_annotation_manifest",
    "load_verified_genomic_alleles",
    "load_verified_protein_substitutions",
    "score_sets_from_names",
    "write_annotation_bundle",
]
