"""Open-backend Integrated Structural-Disruption Score (ISDS-v2, ADR 0024 I3-Scoped).

Zero-parameter composite prioritization index specifically for the validated MIT neural
backend (``energy_backend == "stab_ddg"`` AND ``calibration_mode == "uniform_2x_adr0023"``):

    R = max(|ddg_cal_axis| / 2.5)
    E = R / (1 + R)
    C = (4 - tier_number) / 3
    ISDS-v2 = 0.5 * E + 0.5 * C

Strictly separated from frozen apo FoldX 5.1 ``ISDS-v1`` via a hard dual-version
epistemic firewall. Never pooled into ``isds_v1``.
"""

from __future__ import annotations

import math
import re
from collections.abc import Mapping, Sequence
from dataclasses import dataclass
from typing import Any

ISDS_V2_VERSION = "ISDS-v2"
ISDS_V2_ANCHOR_KCAL = 2.5
ISDS_V2_REQUIRED_BACKEND = "stab_ddg"
ISDS_V2_REQUIRED_CALIBRATION = "uniform_2x_adr0023"

ISDS_V2_OUTPUT_COLUMNS: tuple[str, ...] = (
    "isds_v2",
    "isds_v2_energy_component",
    "isds_v2_context_component",
    "isds_v2_energy_ratio_uncapped",
    "isds_v2_dominant_axis",
    "isds_v2_dominant_partner",
    "isds_v2_dominant_signed_ddg",
    "isds_v2_available",
    "isds_v2_eligible",
    "isds_v2_scope",
    "isds_v2_metal_caveat",
    "isds_v2_version",
)

_AXIS_CANONICAL: dict[str, str] = {
    "monomer": "monomer",
    "monomer_folding": "monomer",
    "complex_context": "complex_context",
    "complex_folding": "complex_context",
    "fold_complex": "complex_context",
    "binding": "binding",
    "protein_protein_binding": "binding",
}


def _norm_token(val: Any, *, normalize_hyphens: bool = False) -> str:
    if val is None:
        return ""
    s = str(val).strip().lower()
    if s in ("nan", "none"):
        return ""
    if normalize_hyphens:
        s = s.replace("-", "_")
    return s


def _is_finite_number(val: Any) -> bool:
    if val is None or isinstance(val, bool):
        return False
    try:
        f = float(val)
    except (TypeError, ValueError):
        return False
    return not (math.isnan(f) or math.isinf(f))


def _parse_tier_number(comavi_tier: Any) -> int | None:
    if comavi_tier is None:
        return None
    if isinstance(comavi_tier, (int, float)) and not isinstance(comavi_tier, bool):
        if math.isnan(float(comavi_tier)):
            return None
        iv = int(comavi_tier)
        return iv if 1 <= iv <= 4 else None
    match = re.search(r"([1-4])", str(comavi_tier))
    return int(match.group(1)) if match else None


def is_isds_v2_eligible(energy_backend: Any, calibration_mode: Any) -> bool:
    """Return True strictly for validated MIT ``stab_ddg`` under ``uniform_2x_adr0023``."""

    b = _norm_token(energy_backend, normalize_hyphens=True)
    cal = _norm_token(calibration_mode, normalize_hyphens=False)
    return b == ISDS_V2_REQUIRED_BACKEND and cal == ISDS_V2_REQUIRED_CALIBRATION


@dataclass(frozen=True)
class ISDSV2Result:
    """Structured ISDS-v2 composite score output with full provenance and firewall flags."""

    isds_v2: float | None
    isds_v2_energy_component: float | None
    isds_v2_context_component: float | None
    isds_v2_energy_ratio_uncapped: float | None
    isds_v2_dominant_axis: str
    isds_v2_dominant_partner: str
    isds_v2_dominant_signed_ddg: float | None
    isds_v2_available: bool
    isds_v2_eligible: bool
    isds_v2_scope: str
    isds_v2_metal_caveat: bool
    isds_v2_version: str = ISDS_V2_VERSION

    def to_dict(self) -> dict[str, Any]:
        return {
            "isds_v2": self.isds_v2,
            "isds_v2_energy_component": self.isds_v2_energy_component,
            "isds_v2_context_component": self.isds_v2_context_component,
            "isds_v2_energy_ratio_uncapped": self.isds_v2_energy_ratio_uncapped,
            "isds_v2_dominant_axis": self.isds_v2_dominant_axis,
            "isds_v2_dominant_partner": self.isds_v2_dominant_partner,
            "isds_v2_dominant_signed_ddg": self.isds_v2_dominant_signed_ddg,
            "isds_v2_available": self.isds_v2_available,
            "isds_v2_eligible": self.isds_v2_eligible,
            "isds_v2_scope": self.isds_v2_scope,
            "isds_v2_metal_caveat": self.isds_v2_metal_caveat,
            "isds_v2_version": self.isds_v2_version,
        }


def _normalize_axes_input(
    axes: Mapping[str, Any] | Sequence[Any] | None,
) -> list[tuple[str, str, float]]:
    """Normalize axis inputs into a list of ``(canonical_axis, partner, signed_ddg)``."""

    out: list[tuple[str, str, float]] = []
    if not axes:
        return out

    if isinstance(axes, Mapping):
        for raw_key, raw_val in axes.items():
            if not _is_finite_number(raw_val):
                continue
            k_str = str(raw_key).strip()
            partner = ""
            axis_key = k_str.lower()
            if ":" in k_str:
                head, tail = k_str.split(":", 1)
                axis_key = head.strip().lower()
                partner = tail.strip()
            canon = _AXIS_CANONICAL.get(axis_key, axis_key)
            out.append((canon, partner, float(raw_val)))
        return out

    for item in axes:
        if isinstance(item, Mapping):
            raw_val = item.get("signed_ddg", item.get("ddg"))
            if not _is_finite_number(raw_val):
                continue
            axis_key = str(item.get("axis", "")).strip().lower()
            canon = _AXIS_CANONICAL.get(axis_key, axis_key)
            partner = str(item.get("partner", "") or "").strip()
            out.append((canon, partner, float(raw_val)))
        elif isinstance(item, (tuple, list)):
            if len(item) == 3:
                axis_raw, partner_raw, raw_val = item
                if not _is_finite_number(raw_val):
                    continue
                axis_key = str(axis_raw).strip().lower()
                canon = _AXIS_CANONICAL.get(axis_key, axis_key)
                out.append((canon, str(partner_raw or "").strip(), float(raw_val)))
            elif len(item) == 2:
                axis_raw, raw_val = item
                if not _is_finite_number(raw_val):
                    continue
                axis_key = str(axis_raw).strip().lower()
                canon = _AXIS_CANONICAL.get(axis_key, axis_key)
                out.append((canon, "", float(raw_val)))
    return out


def compute_isds_v2(
    comavi_tier: Any,
    axes: Mapping[str, Any] | Sequence[Any] | None,
    *,
    energy_backend: str,
    calibration_mode: str,
    evaluation_scope: str,
    metal_coordinating: bool = False,
    evaluable: bool = True,
    qc_pass: bool = True,
) -> ISDSV2Result:
    """Compute zero-parameter ``ISDS-v2`` (ADR 0024 ``I3-Scoped``).

    Matches ``V2-Primary`` in ``validation/isds_v2/evaluate_isds_v2.py`` to ``< 1e-9``
    using symmetric anchor ``tau = 2.5 kcal/mol`` and identical tie-break order
    ``(ratio, abs(signed_ddg), axis, partner)``.
    """

    eligible = is_isds_v2_eligible(energy_backend, calibration_mode)
    scope = str(evaluation_scope or "").strip() or "unknown"
    metal_caveat = bool(metal_coordinating)

    tier_n = _parse_tier_number(comavi_tier)
    parsed_axes = _normalize_axes_input(axes)

    if not eligible or not evaluable or not qc_pass or tier_n is None or not parsed_axes:
        return ISDSV2Result(
            isds_v2=None,
            isds_v2_energy_component=None,
            isds_v2_context_component=None,
            isds_v2_energy_ratio_uncapped=None,
            isds_v2_dominant_axis="",
            isds_v2_dominant_partner="",
            isds_v2_dominant_signed_ddg=None,
            isds_v2_available=False,
            isds_v2_eligible=eligible,
            isds_v2_scope=scope,
            isds_v2_metal_caveat=metal_caveat,
            isds_v2_version=ISDS_V2_VERSION,
        )

    candidates: list[tuple[float, float, str, str, float]] = []
    for axis_name, partner, signed_ddg in parsed_axes:
        abs_val = abs(signed_ddg)
        ratio = abs_val / ISDS_V2_ANCHOR_KCAL
        candidates.append((ratio, abs_val, axis_name, partner, signed_ddg))

    # Exact tie-break parity with scripts/comavi_v7/isds.py and evaluate_isds_v2.py
    dom_ratio, _dom_abs, dom_axis, dom_partner, dom_signed = max(
        candidates, key=lambda t: (t[0], t[1], t[2], t[3])
    )
    energy_component = dom_ratio / (1.0 + dom_ratio)
    context_component = (4.0 - float(tier_n)) / 3.0
    score = 0.5 * energy_component + 0.5 * context_component

    return ISDSV2Result(
        isds_v2=round(score, 8),
        isds_v2_energy_component=round(energy_component, 8),
        isds_v2_context_component=round(context_component, 8),
        isds_v2_energy_ratio_uncapped=round(dom_ratio, 8),
        isds_v2_dominant_axis=dom_axis,
        isds_v2_dominant_partner=dom_partner,
        isds_v2_dominant_signed_ddg=round(dom_signed, 8),
        isds_v2_available=True,
        isds_v2_eligible=True,
        isds_v2_scope=scope,
        isds_v2_metal_caveat=metal_caveat,
        isds_v2_version=ISDS_V2_VERSION,
    )
