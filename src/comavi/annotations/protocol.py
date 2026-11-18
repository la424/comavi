"""Common provider protocol for COMAVI v8 annotations."""

from __future__ import annotations

from typing import Protocol, Sequence

from ..domain import GenomicAllele
from .models import AnnotationBundle


class AnnotationProvider(Protocol):
    """Minimal provider contract used by the registry and CLI."""

    @property
    def name(self) -> str:
        """Stable human-readable provider name."""

    @property
    def version(self) -> str:
        """Provider adapter version."""

    def annotate(
        self,
        alleles: Sequence[GenomicAllele],
        *,
        input_manifest_sha256: str,
    ) -> AnnotationBundle:
        """Return tidy results and explicit unavailable/error statuses."""
