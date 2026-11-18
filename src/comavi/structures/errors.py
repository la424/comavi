"""Exceptions raised by structure-source and sequence-mapping workflows."""


class StructureInspectionError(ValueError):
    """Fatal error that prevents a defensible structure inventory."""


class ReferenceMappingError(ValueError):
    """Fatal error that prevents a defensible reference-sequence mapping."""
