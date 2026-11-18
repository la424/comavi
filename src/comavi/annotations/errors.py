"""Annotation-provider exceptions."""


class AnnotationError(ValueError):
    """Base class for annotation-provider errors."""


class AnnotationOutputExistsError(AnnotationError):
    """Raised when a provider output would overwrite an unsafe path."""
