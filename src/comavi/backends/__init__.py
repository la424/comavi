"""Pluggable energy-scoring backend architecture for COMAVI v9 (PR-2)."""

from __future__ import annotations

from .base import (
    BackendEnergyResult,
    EnergyBackend,
    MissingBackendDependencyError,
    get_backend,
    list_backends,
    register_backend,
)
from .foldx51 import FoldX51Backend
from .geometry_only import GeometryOnlyBackend
from .stab_ddg import StaBddGBackend

# Register built-in backends on import
register_backend(FoldX51Backend)
register_backend(GeometryOnlyBackend)
register_backend(StaBddGBackend)

__all__ = [
    "BackendEnergyResult",
    "EnergyBackend",
    "FoldX51Backend",
    "GeometryOnlyBackend",
    "MissingBackendDependencyError",
    "StaBddGBackend",
    "get_backend",
    "list_backends",
    "register_backend",
]
