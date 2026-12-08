"""Zero-dependency geometry-only structural triage backend (COMAVI v9 PR-2)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

from Bio.PDB import MMCIFParser, PDBParser

from ..features import annotate_variant_features
from ..monomer.pipeline import (
    _compute_monomer_contacts,
    _score_monomer_comavi,
    grantham_distance,
)
from ..qc import check_bfactor_plddt, check_construct_and_wt
from .base import BackendEnergyResult, EnergyBackend


class GeometryOnlyBackend(EnergyBackend):
    """Open, zero-dependency structural triage backend (withholds energetic mechanism calls)."""

    name = "geometry_only"
    supports_monomer = True
    supports_ppi_binding = False
    license_type = "open"
    validation_status = "triage_only"

    def __init__(self, *, is_alphafold: bool = True, offline: bool = True) -> None:
        self.is_alphafold = is_alphafold
        self.offline = offline

    def score_variant(
        self,
        *,
        structure_path: str | Path,
        chain_id: str,
        position: int,
        ref_aa: str,
        alt_aa: str,
        variant_id: str | None = None,
        partner_chains: tuple[str, ...] = (),
        uniprot_id: str | None = None,
        feature_json: dict[str, Any] | Path | str | None = None,
        **kwargs: Any,
    ) -> BackendEnergyResult:
        vid = variant_id or f"{chain_id}_{ref_aa}{position}{alt_aa}"
        path = Path(structure_path)

        bf_qc = check_bfactor_plddt(path, chain_id, is_alphafold=self.is_alphafold)
        plddt_val = bf_qc.details.get("plddt_by_position", {}).get(int(position))

        parser = MMCIFParser(QUIET=True) if path.suffix.lower() in (".cif", ".mmcif") else PDBParser(QUIET=True)
        struct = parser.get_structure(path.stem, str(path))
        ck = check_construct_and_wt(struct, chain_id, int(position), ref_aa)

        qc_records = [bf_qc.to_dict(), ck.to_dict()]
        advisories = [
            "Geometry-only triage: energetic ΔΔG was not computed; energetic mechanism calls are withheld."
        ]

        feat = annotate_variant_features(
            position=int(position),
            structure=struct if ck.passed else None,
            chain_id=chain_id,
            uniprot_id=uniprot_id,
            plddt=plddt_val,
            offline=self.offline,
            feature_json=feature_json,
        )
        if feat.metal_advisory:
            advisories.append(feat.metal_advisory)
        if feat.idr_advisory:
            advisories.append(feat.idr_advisory)

        if not ck.passed:
            return BackendEnergyResult(
                backend_name=self.name,
                variant_id=vid,
                status="skipped_preflight",
                energetics_status="not_run_geometry_triage_only",
                validation_status=self.validation_status,
                license_type=self.license_type,
                mechanism_call=None,
                qc_results=tuple(qc_records),
                advisories=tuple(advisories),
                metadata={
                    "qc_construct_status": ck.status,
                    "metal_coordinating": feat.metal_coordinating,
                    "idr_functional_motifs": list(feat.idr_functional_motifs),
                },
            )

        model = next(struct.get_models())
        contacts, burial = _compute_monomer_contacts(model[chain_id], int(position))
        gd = grantham_distance(ref_aa, alt_aa)
        score, tier, disruption, evaluable = _score_monomer_comavi(contacts, burial, gd, plddt_val)

        return BackendEnergyResult(
            backend_name=self.name,
            variant_id=vid,
            status="ok",
            energetics_status="not_run_geometry_triage_only",
            validation_status=self.validation_status,
            license_type=self.license_type,
            monomer_ddg=None,
            monomer_sd=None,
            complex_fold_ddg=None,
            complex_fold_sd=None,
            binding_ddg=None,
            binding_sd=None,
            mechanism_call=None,
            qc_results=tuple(qc_records),
            advisories=tuple(advisories),
            metadata={
                "plddt": plddt_val,
                "evaluable": evaluable,
                "monomer_contacts": contacts,
                "burial": burial,
                "grantham_distance": gd,
                "contact_disruption": disruption,
                "comavi_score": score,
                "comavi_tier": tier,
                "metal_coordinating": feat.metal_coordinating,
                "metal_flag_source": feat.metal_flag_source,
                "idr_functional_motifs": list(feat.idr_functional_motifs),
            },
        )
