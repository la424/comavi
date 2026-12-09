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
from .stab_ddg import (
    OPEN_MIT_CALIBRATION_SOURCE,
    OPEN_MIT_METAL_LIMITATION_ADVISORY,
    OPEN_MIT_ZERO_INT_SLOPES,
    StaBddGBackend,
    calibrate_open_mit_ddg,
    map_pdb_resseq_to_seq_index,
    resolve_models_dir,
)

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
    "OPEN_MIT_CALIBRATION_SOURCE",
    "OPEN_MIT_METAL_LIMITATION_ADVISORY",
    "OPEN_MIT_ZERO_INT_SLOPES",
    "StaBddGBackend",
    "calibrate_open_mit_ddg",
    "get_backend",
    "list_backends",
    "map_pdb_resseq_to_seq_index",
    "register_backend",
    "resolve_models_dir",
]
