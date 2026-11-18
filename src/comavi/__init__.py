"""COMAVI v8 public package.

The historical COMAVI v7 implementation used for the published benchmark
remains under ``scripts/comavi_v7`` and is intentionally not imported here.
"""

from __future__ import annotations

from .version import (
    DNA_CONTACT_GEOMETRY_SPECIFICATION,
    ENGINE_VERSION,
    FOLDX_DNA_CONTACT_SPECIFICATION,
    FROZEN_V7_COMMIT_PREFIX,
    FROZEN_V7_RELEASE,
    PROTEIN_DNA_SPECIFICATION,
    SCHEMA_VERSION,
    STRUCTURAL_SCORE_SPECIFICATION,
)

__all__ = [
    "ENGINE_VERSION",
    "FOLDX_DNA_CONTACT_SPECIFICATION",
    "DNA_CONTACT_GEOMETRY_SPECIFICATION",
    "SCHEMA_VERSION",
    "STRUCTURAL_SCORE_SPECIFICATION",
    "PROTEIN_DNA_SPECIFICATION",
    "FROZEN_V7_RELEASE",
    "FROZEN_V7_COMMIT_PREFIX",
]

__version__ = ENGINE_VERSION
