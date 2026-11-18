"""Exceptions raised by structure-source and sequence-mapping workflows."""


class StructureInspectionError(ValueError):
    """Fatal error that prevents a defensible structure inventory."""


class ReferenceMappingError(ValueError):
    """Fatal error that prevents a defensible reference-sequence mapping."""


class AnalysisViewPreparationError(ValueError):
    """Fatal error that prevents a defensible analysis-view preparation."""


class ReferenceExtractionOutputExistsError(FileExistsError):
    """A reference-extraction output directory already exists or is unsafe."""
