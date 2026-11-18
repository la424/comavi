"""Fatal input-layer exceptions."""

from __future__ import annotations


class VariantInputError(ValueError):
    """Raised when a source cannot be opened or its format cannot be determined."""
