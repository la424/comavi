"""Errors raised while identifying a user-supplied FoldX runtime."""


class FoldXInspectionError(ValueError):
    """Raised when a FoldX executable cannot be inspected safely."""


class FoldXOutputExistsError(ValueError):
    """Raised when safe replacement of an inspection bundle is impossible."""
