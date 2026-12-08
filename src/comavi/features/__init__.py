"""Phase 1 metal/cofactor and UniProt IDR/functional motif feature annotation."""

from __future__ import annotations

from .metal import METAL_IONS, MetalCoordinationResult, detect_metal_coordination
from .uniprot_features import (
    FEATURE_TYPES,
    VariantFeatureAnnotation,
    annotate_uniprot_features,
    annotate_variant_features,
)

__all__ = [
    "FEATURE_TYPES",
    "METAL_IONS",
    "MetalCoordinationResult",
    "VariantFeatureAnnotation",
    "annotate_uniprot_features",
    "annotate_variant_features",
    "detect_metal_coordination",
]
