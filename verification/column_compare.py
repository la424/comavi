"""Dtype-safe column comparison helpers for pandas 2 and pandas 3.

Normalizes genuine NA values (``None``, ``np.nan``, ``pd.NA``, nullable
``StringDtype`` missing entries) *before* stringifying so missing values and
literal ``"N/A"`` / ``"nan"`` sentinels compare equal under both pandas 2 and
pandas 3.
"""
from __future__ import annotations

import math
from typing import Any

import pandas as pd

_NA_TOKENS = {"", "nan", "none", "n/a", "na", "<na>", "null"}


def normalize_cell(value: Any) -> str:
    """Render a scalar cell to a canonical comparable string (NA -> ``""``)."""
    if value is None:
        return ""
    try:
        if pd.isna(value):
            return ""
    except (TypeError, ValueError):
        pass
    if isinstance(value, bool):
        return "True" if value else "False"
    if isinstance(value, (int, float)):
        if isinstance(value, float) and math.isnan(value):
            return ""
        return f"{float(value):.9g}"
    text = str(value).strip()
    return "" if text.lower() in _NA_TOKENS else text


def _normalize_series(series: pd.Series) -> pd.Series:
    """Normalize a Series elementwise, converting genuine NA before stringifying."""
    out = []
    for val in series.tolist():
        out.append(normalize_cell(val))
    return pd.Series(out, index=series.index, dtype="object")


def comavi_same_column(
    left: pd.Series,
    right: pd.Series,
    *,
    atol: float = 1e-6,
) -> pd.Series:
    """Return a boolean Series indicating elementwise equality under pandas 2 & 3.

    Genuine NA values (``np.nan``, ``pd.NA``, ``None``) are normalized to ``""``
    before stringifying, so missing values and ``"N/A"``/``"nan"`` strings compare
    equal. Numeric pairs are compared within ``atol``.
    """
    if len(left) != len(right):
        raise ValueError(f"Column lengths differ: {len(left)} vs {len(right)}")

    left_norm = _normalize_series(left)
    right_norm = _normalize_series(right.set_axis(left.index))

    same_flags: list[bool] = []
    for a, b in zip(left_norm.tolist(), right_norm.tolist()):
        if a == b:
            same_flags.append(True)
            continue
        if a == "" or b == "":
            same_flags.append(False)
            continue
        try:
            fa, fb = float(a), float(b)
            same_flags.append(abs(fa - fb) <= atol)
        except ValueError:
            same_flags.append(False)
    return pd.Series(same_flags, index=left.index, dtype=bool)
