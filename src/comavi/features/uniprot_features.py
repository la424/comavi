"""UniProt functional/metal/IDR motif annotation for COMAVI v9 (Phase 1)."""

from __future__ import annotations

import json
import urllib.error
import urllib.request
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .metal import MetalCoordinationResult, detect_metal_coordination

UNIPROT_REST_URL = "https://rest.uniprot.org/uniprotkb/{uniprot_id}.json"

FEATURE_TYPES: frozenset[str] = frozenset(
    {
        "Metal binding",
        "Zinc finger",
        "Binding site",
        "Active site",
        "Motif",
        "Modified residue",
        "Glycosylation",
        "Cross-link",
        "DNA binding",
    }
)

_IDR_MOTIF_TYPES: frozenset[str] = frozenset(
    {
        "Motif",
        "Modified residue",
        "Glycosylation",
        "Cross-link",
        "DNA binding",
        "Binding site",
        "Active site",
    }
)


@dataclass(frozen=True)
class VariantFeatureAnnotation:
    """Combined structural-metal and UniProt functional/IDR motif annotation."""

    position: int
    uniprot_id: str | None
    plddt: float | None
    metal_coordinating: bool
    metal_flag_source: str
    metal_advisory: str | None
    idr_functional_motifs: tuple[dict[str, Any], ...] = ()
    idr_advisory: str | None = None
    uniprot_features_at_position: tuple[dict[str, Any], ...] = ()
    metal_structure_result: MetalCoordinationResult | None = None

    def to_dict(self) -> dict[str, Any]:
        return {
            "position": self.position,
            "uniprot_id": self.uniprot_id,
            "plddt": self.plddt,
            "metal_coordinating": self.metal_coordinating,
            "metal_flag_source": self.metal_flag_source,
            "metal_advisory": self.metal_advisory,
            "idr_functional_motifs": list(self.idr_functional_motifs),
            "idr_advisory": self.idr_advisory,
            "uniprot_features_at_position": list(self.uniprot_features_at_position),
            "metal_structure_result": (
                self.metal_structure_result.to_dict()
                if self.metal_structure_result is not None
                else None
            ),
        }


def _extract_feature_bounds(feat: dict[str, Any]) -> tuple[int | None, int | None]:
    loc = feat.get("location")
    if isinstance(loc, dict):
        start_obj = loc.get("start")
        end_obj = loc.get("end")
        start = start_obj.get("value") if isinstance(start_obj, dict) else start_obj
        end = end_obj.get("value") if isinstance(end_obj, dict) else end_obj
        try:
            return (int(start) if start is not None else None, int(end) if end is not None else None)
        except (TypeError, ValueError):
            return (None, None)
    start = feat.get("start")
    end = feat.get("end", start)
    try:
        return (int(start) if start is not None else None, int(end) if end is not None else None)
    except (TypeError, ValueError):
        return (None, None)


def _load_uniprot_json(
    uniprot_id: str,
    *,
    cache_dir: Path,
    offline: bool = False,
    feature_json: dict[str, Any] | Path | str | None = None,
    timeout_seconds: float = 20.0,
) -> dict[str, Any] | None:
    if isinstance(feature_json, dict):
        return feature_json
    if isinstance(feature_json, (str, Path)):
        return json.loads(Path(feature_json).read_text(encoding="utf-8"))

    acc = uniprot_id.strip().upper()
    cache_path = cache_dir.expanduser() / f"{acc}.json"
    if cache_path.is_file():
        return json.loads(cache_path.read_text(encoding="utf-8"))

    if offline:
        return None

    url = UNIPROT_REST_URL.format(uniprot_id=acc)
    req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "COMAVI/9.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout_seconds) as resp:
            payload = json.loads(resp.read().decode("utf-8"))
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError):
        return None

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    cache_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def annotate_uniprot_features(
    uniprot_id: str,
    position: int,
    *,
    cache_dir: str | Path = Path("~/.comavi/cache/uniprot"),
    offline: bool = False,
    feature_json: dict[str, Any] | Path | str | None = None,
) -> list[dict[str, Any]]:
    """Return UniProt functional features overlapping ``position``."""

    payload = _load_uniprot_json(
        uniprot_id,
        cache_dir=Path(cache_dir),
        offline=offline,
        feature_json=feature_json,
    )
    if not isinstance(payload, dict):
        return []

    raw_features = payload.get("features", [])
    if not isinstance(raw_features, list):
        return []

    pos = int(position)
    hits: list[dict[str, Any]] = []
    for feat in raw_features:
        if not isinstance(feat, dict):
            continue
        ftype = str(feat.get("type", "")).strip()
        if ftype not in FEATURE_TYPES:
            continue
        start, end = _extract_feature_bounds(feat)
        if start is None or end is None:
            continue
        if start <= pos <= end:
            ligand_name = None
            lig = feat.get("ligand")
            if isinstance(lig, dict):
                ligand_name = lig.get("name")
            hits.append(
                {
                    "type": ftype,
                    "start": start,
                    "end": end,
                    "description": str(feat.get("description", "")).strip(),
                    "ligand": ligand_name,
                }
            )
    return hits


def annotate_variant_features(
    *,
    position: int,
    structure: Any | None = None,
    chain_id: str = "A",
    uniprot_id: str | None = None,
    plddt: float | None = None,
    direct_cutoff: float = 3.0,
    shell_cutoff: float = 5.0,
    cache_dir: str | Path = Path("~/.comavi/cache/uniprot"),
    offline: bool = False,
    feature_json: dict[str, Any] | Path | str | None = None,
) -> VariantFeatureAnnotation:
    """Combine structural metal detection and UniProt functional/IDR motif annotations."""

    metal_res: MetalCoordinationResult | None = None
    if structure is not None:
        metal_res = detect_metal_coordination(
            structure,
            chain_id,
            position,
            direct_cutoff=direct_cutoff,
            shell_cutoff=shell_cutoff,
        )

    up_hits: list[dict[str, Any]] = []
    if uniprot_id or feature_json is not None:
        up_hits = annotate_uniprot_features(
            uniprot_id or "CUSTOM",
            position,
            cache_dir=cache_dir,
            offline=offline,
            feature_json=feature_json,
        )

    # Combine metal coordination evidence
    struct_metal = bool(metal_res and metal_res.metal_coordinating)
    up_metal_hits = [
        h for h in up_hits
        if h["type"] == "Metal binding"
        or (h["type"] == "Binding site" and any(k in (h["description"] + " " + str(h["ligand"] or "")).lower() for k in ("zn", "zinc", "metal", "fe", "mg", "ca", "cu")))
    ]
    up_zf_hits = [h for h in up_hits if h["type"] == "Zinc finger"]

    sources: list[str] = []
    advisories: list[str] = []
    if metal_res is not None and metal_res.flag_source not in ("none", "residue_not_found"):
        sources.append(metal_res.flag_source)
        if metal_res.advisory:
            advisories.append(metal_res.advisory)
    if up_metal_hits:
        sources.append("uniprot_metal_binding")
        descs = "; ".join(
            f"{h['type']}: {h['ligand'] or h['description'] or 'metal'}" for h in up_metal_hits
        )
        advisories.append(f"UniProt annotates metal binding at pos {position} ({descs}).")
    elif up_zf_hits and not struct_metal:
        sources.append("uniprot_zinc_finger")

    metal_coordinating = struct_metal or bool(up_metal_hits)
    metal_flag_source = "+".join(sources) if sources else "none"
    metal_advisory = " ".join(advisories) if advisories else None

    # Functional motifs & IDR advisories (surfaced for both folded NLS/NES and pLDDT < 50 IDRs)
    motif_hits = [h for h in up_hits if h["type"] in _IDR_MOTIF_TYPES]
    idr_advisory: str | None = None
    is_disordered = plddt is not None and plddt < 50.0
    if motif_hits:
        summary = "; ".join(
            f"{h['type']}" + (f" ({h['description']})" if h["description"] else "")
            for h in motif_hits
        )
        if is_disordered:
            idr_advisory = (
                f"Disordered region (pLDDT {plddt:.1f} < 50) overlaps annotated functional "
                f"motif(s): {summary}. Structural folding gate cannot evaluate this mechanism."
            )
        else:
            idr_advisory = (
                f"Position overlaps annotated functional motif/site: {summary}. "
                "Consider non-folding mechanisms (e.g., trafficking, PTM, or DNA/ligand binding)."
            )
    elif is_disordered:
        idr_advisory = (
            f"Disordered region (pLDDT {plddt:.1f} < 50) with no annotated UniProt motif "
            "at this residue; excluded from static FoldX folding triage."
        )

    return VariantFeatureAnnotation(
        position=int(position),
        uniprot_id=uniprot_id,
        plddt=plddt,
        metal_coordinating=metal_coordinating,
        metal_flag_source=metal_flag_source,
        metal_advisory=metal_advisory,
        idr_functional_motifs=tuple(motif_hits),
        idr_advisory=idr_advisory,
        uniprot_features_at_position=tuple(up_hits),
        metal_structure_result=metal_res,
    )
