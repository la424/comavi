"""Errors raised by COMAVI protein-DNA geometry analysis."""


class ProteinDNAGeometryError(ValueError):
    """Raised when a protein-DNA geometry request violates the v8 contract."""


class ProteinDNAGeometryOutputExistsError(ValueError):
    """Raised when a geometry bundle cannot be replaced safely."""
