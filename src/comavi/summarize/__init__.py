"""Generic multi-system variant collapse and summary export for COMAVI v9."""

from __future__ import annotations

from .collapse import (
    MixedBackendError,
    collapse_variant_results,
    validate_backend_consistency,
    write_collapsed_summary,
)

__all__ = [
    "MixedBackendError",
    "collapse_variant_results",
    "validate_backend_consistency",
    "write_collapsed_summary",
]
