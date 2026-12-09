"""COMAVI v9 composite scoring modules (ADR 0024 ISDS-v2)."""

from .isds_v2 import (
    ISDS_V2_ANCHOR_KCAL,
    ISDS_V2_OUTPUT_COLUMNS,
    ISDS_V2_REQUIRED_BACKEND,
    ISDS_V2_REQUIRED_CALIBRATION,
    ISDS_V2_VERSION,
    ISDSV2Result,
    compute_isds_v2,
    is_isds_v2_eligible,
)

__all__ = [
    "ISDS_V2_ANCHOR_KCAL",
    "ISDS_V2_OUTPUT_COLUMNS",
    "ISDS_V2_REQUIRED_BACKEND",
    "ISDS_V2_REQUIRED_CALIBRATION",
    "ISDS_V2_VERSION",
    "ISDSV2Result",
    "compute_isds_v2",
    "is_isds_v2_eligible",
]
