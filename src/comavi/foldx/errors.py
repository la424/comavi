"""Errors raised while identifying or executing a user-supplied FoldX runtime."""


class FoldXInspectionError(ValueError):
    """Raised when a FoldX executable cannot be inspected safely."""


class FoldXOutputExistsError(ValueError):
    """Raised when safe replacement of an inspection bundle is impossible."""


class FoldXExecutionError(ValueError):
    """Raised when a protein-only FoldX run violates an execution invariant."""


class FoldXExecutionOutputExistsError(ValueError):
    """Raised when a protein-run bundle cannot be resumed or replaced safely."""
