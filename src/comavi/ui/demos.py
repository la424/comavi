"""Bundled zero-upload crystal structure demo presets for COMAVI UI (`comavi ui`)."""

from __future__ import annotations

from dataclasses import dataclass
from importlib import resources
from pathlib import Path
from typing import Any


@dataclass(frozen=True)
class DemoPreset:
    """Metadata descriptor for a zero-upload local crystal demo in COMAVI UI."""

    key: str
    mode: str  # "monomer" or "multimer"
    button_label: str
    title: str
    pdb_filename: str
    gene: str
    target_chain: str
    partner_chains: tuple[str, ...]
    variants_text: str
    is_alphafold: bool
    uniprot_id: str
    system_name: str
    description: str
    caveat_caption: str = ""

    @property
    def structure_path(self) -> Path:
        """Resolve the bundled demo PDB path inside editable checkouts, wheels, and Docker."""

        local_path = Path(__file__).resolve().parent / "demo_data" / self.pdb_filename
        if local_path.is_file():
            return local_path
        traversable = resources.files("comavi.ui").joinpath("demo_data", self.pdb_filename)
        with resources.as_file(traversable) as resolved:
            return Path(resolved)

    def to_dict(self) -> dict[str, Any]:
        return {
            "key": self.key,
            "mode": self.mode,
            "button_label": self.button_label,
            "title": self.title,
            "structure_path": str(self.structure_path),
            "gene": self.gene,
            "target_chain": self.target_chain,
            "partner_chains": list(self.partner_chains),
            "variants_text": self.variants_text,
            "is_alphafold": self.is_alphafold,
            "uniprot_id": self.uniprot_id,
            "system_name": self.system_name,
            "description": self.description,
            "caveat_caption": self.caveat_caption,
        }


_DEMO_PRESETS: tuple[DemoPreset, ...] = (
    DemoPreset(
        key="p53_2ocj_monomer",
        mode="monomer",
        button_label="Load Demo: p53 DBD (2OCJ, holo Zn²⁺)",
        title="Human p53 DNA-Binding Domain (RCSB 2OCJ, Chain A + native Zn²⁺)",
        pdb_filename="2OCJ_p53_dbd_holo_zn.pdb",
        gene="TP53",
        target_chain="A",
        partner_chains=(),
        variants_text="C242S, V157F, R175H, N239Y",
        is_alphafold=False,
        uniprot_id="",
        system_name="tp53_2ocj_monomer",
        description=(
            "Experimental crystal monomer with a coordinated catalytic Zn²⁺ ion (A:501): "
            "C242S (direct Zn ligand — triggers Phase 1 hetatm_direct & ISDS-v2 metal caveat), "
            "V157F & R175H (destabilizing core mutants), and N239Y (stabilizing second-shell control)."
        ),
        caveat_caption=(
            "RCSB 2OCJ crystal structure (`is_alphafold=False`); C242S demonstrates Phase 1 "
            "`hetatm_direct` Zn²⁺ detection and `isds_v2_metal_caveat`."
        ),
    ),
    DemoPreset(
        key="barnase_barstar_1brs_multimer",
        mode="multimer",
        button_label="Load Demo: Barnase–Barstar PPI (1BRS)",
        title="Barnase–Barstar Crystal Heterodimer (RCSB 1BRS, Chain A vs. Chain D)",
        pdb_filename="1BRS_barnase_barstar.pdb",
        gene="BARNASE",
        target_chain="A",
        partner_chains=("D",),
        variants_text="H102L, D54A, K27A",
        is_alphafold=False,
        uniprot_id="",
        system_name="barnase_barstar_1brs",
        description=(
            "Classic high-affinity PPI crystal complex (Chain A Barnase vs. Chain D Barstar): "
            "H102L & K27A (direct PPI interface hot-spots within 3.0 Å of Barstar) vs. "
            "D54A (non-interface fold control)."
        ),
        caveat_caption=(
            "Educational crystal-dimer demo (RCSB 1BRS chains A/D, `is_alphafold=False`). "
            "Note: 1BRS is present in SKEMPI 2.0 `train_pdb.pkl` and was explicitly excluded from "
            "ADR 0023 leakage-free calibration."
        ),
    ),
)

_PRESETS_BY_KEY: dict[str, DemoPreset] = {p.key: p for p in _DEMO_PRESETS}


def list_demo_presets(mode: str | None = None) -> list[DemoPreset]:
    """Return bundled zero-upload demo presets, optionally filtered by 'monomer' or 'multimer'."""

    if mode is None:
        return list(_DEMO_PRESETS)
    m = str(mode).strip().lower()
    return [p for p in _DEMO_PRESETS if p.mode == m]


def load_demo_preset(key: str) -> DemoPreset:
    """Return a verified DemoPreset by key and confirm its bundled PDB exists on disk."""

    k = str(key).strip()
    if k not in _PRESETS_BY_KEY:
        raise KeyError(f"Unknown demo preset {key!r}. Available: {sorted(_PRESETS_BY_KEY)}")
    preset = _PRESETS_BY_KEY[k]
    if not preset.structure_path.is_file():
        raise FileNotFoundError(f"Bundled demo PDB missing: {preset.structure_path}")
    return preset
