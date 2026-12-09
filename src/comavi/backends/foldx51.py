"""Canonical local FoldX 5.1 EnergyBackend with full PR-1 biophysical QC gating
and opt-in ADR 0022 (Z2-Scoped) holo-Zn cofactor mode.
"""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path
from typing import Any

from ..qc import (
    QCThresholds,
    audit_holo_zn_pdb,
    check_construct_and_wt,
    check_replicate_ci,
    check_wt_clash,
    parse_analyse_complex_interaction,
)
from .base import BackendEnergyResult, EnergyBackend

_VALID_COFACTOR_MODES = ("apo", "holo_zn")
_PCOV_OVERSCALE_ADVISORY = (
    "metal_pcov_overscale_advisory: non-zero FoldX 5.1 Partial Covalent Bonds term detected; "
    "raw holo-Zn ΔΔG magnitudes over-scale experimental Zn-loss (~2.19x on 2OCJ C242S) and are "
    "scoped to directional/ranking use only (ADR 0022 Z2-Scoped; excluded from ISDS-v1)."
)


class FoldX51Backend(EnergyBackend):
    """Canonical validated FoldX 5.1 backend enforcing construct, WT-clash, CI, and holo-Zn gates."""

    name = "foldx51"
    supports_monomer = True
    supports_ppi_binding = True
    license_type = "proprietary_academic"
    validation_status = "validated_canonical"

    def __init__(
        self,
        *,
        binary: str | Path | None = None,
        number_of_runs: int = 5,
        thresholds: QCThresholds | None = None,
        runner: Callable[..., dict[str, Any]] | None = None,
        cofactor_mode: str = "apo",
    ) -> None:
        mode = str(cofactor_mode).strip().lower()
        if mode not in _VALID_COFACTOR_MODES:
            raise ValueError(
                f"Invalid cofactor_mode {cofactor_mode!r}; expected one of {_VALID_COFACTOR_MODES}."
            )
        self.binary = Path(binary) if binary is not None else None
        self.number_of_runs = int(number_of_runs)
        self.thresholds = thresholds or QCThresholds()
        self._runner = runner
        self.cofactor_mode = mode

    @staticmethod
    def parse_analyse_complex_interaction(interaction_path: str | Path) -> dict[str, Any]:
        """Parse inter-chain Interaction Energy & Van der Waals clashes strictly from Interaction_*_AC.fxout."""

        return parse_analyse_complex_interaction(interaction_path)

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
        **kwargs: Any,
    ) -> BackendEnergyResult:
        vid = variant_id or f"{chain_id}_{ref_aa}{position}{alt_aa}"
        path = Path(structure_path)
        qc_records: list[dict[str, Any]] = []
        advisories: list[str] = []

        # 1. Construct & WT pre-flight gate BEFORE invoking FoldX
        ck = check_construct_and_wt(path, chain_id, int(position), ref_aa)
        qc_records.append(ck.to_dict())
        if not ck.passed:
            return BackendEnergyResult(
                backend_name=self.name,
                variant_id=vid,
                status="skipped_preflight",
                energetics_status=f"blocked_{ck.status}",
                validation_status=self.validation_status,
                license_type=self.license_type,
                mechanism_call=None,
                qc_results=tuple(qc_records),
                advisories=(ck.message,),
                metadata={
                    "cofactor_mode": self.cofactor_mode,
                    "isds_v1_eligible": self.cofactor_mode != "holo_zn",
                },
            )

        # 2. Execute FoldX via injected runner (unit tests / custom adapters) or live binary
        if self._runner is not None:
            raw = self._runner(
                structure_path=path,
                chain_id=chain_id,
                position=int(position),
                ref_aa=ref_aa,
                alt_aa=alt_aa,
                partner_chains=partner_chains,
                number_of_runs=self.number_of_runs,
                cofactor_mode=self.cofactor_mode,
                **kwargs,
            )
        else:
            if self.binary is None or not self.binary.is_file():
                raise FileNotFoundError(
                    "FoldX51Backend requires a valid FoldX 5.1 binary path (or mock runner for testing)."
                )
            from ..monomer.pipeline import _run_foldx_monomer_buildmodel

            res = _run_foldx_monomer_buildmodel(
                path,
                chain_id,
                [{"variant_id": vid, "ref_aa": ref_aa, "position": int(position), "alt_aa": alt_aa}],
                self.binary,
                number_of_runs=self.number_of_runs,
            )
            ddg, sd = res.get(vid, (None, None))
            raw = {"monomer_ddg": ddg, "monomer_sd": sd}

        # 2b. Opt-in ADR 0022 (Z2-Scoped) holo-Zn retention & coordination geometry audit
        holo_zn_details: dict[str, Any] | None = None
        pcov_val: float | None = None
        pcov_advisory: str | None = None
        if self.cofactor_mode == "holo_zn":
            zn_qc = audit_holo_zn_pdb(
                path,
                repaired_path=raw.get("repaired_structure_path"),
                min_dist=1.9,
                max_dist=2.7,
            )
            qc_records.append(zn_qc.to_dict())
            holo_zn_details = zn_qc.details
            if not zn_qc.passed:
                advisories.append(zn_qc.message)
                if zn_qc.advisory:
                    advisories.append(zn_qc.advisory)
                return BackendEnergyResult(
                    backend_name=self.name,
                    variant_id=vid,
                    status="blocked_holo_zn",
                    energetics_status="blocked_holo_zn_dropped",
                    validation_status="adr0022_z2_scoped",
                    license_type=self.license_type,
                    mechanism_call=None,
                    qc_results=tuple(qc_records),
                    advisories=tuple(advisories),
                    metadata={
                        "cofactor_mode": self.cofactor_mode,
                        "adr_scope": "ADR-0022-Z2-Scoped",
                        "isds_v1_eligible": False,
                        "holo_zn_audit": holo_zn_details,
                        "metal_pcov_overscale_advisory": None,
                    },
                )
            if zn_qc.advisory:
                advisories.append(zn_qc.advisory)

            raw_pcov = raw.get("partial_covalent_bonds", raw.get("partial_cov_ddg"))
            if raw_pcov is not None:
                pcov_val = round(float(raw_pcov), 4)
                if abs(pcov_val) > 1e-6:
                    pcov_advisory = _PCOV_OVERSCALE_ADVISORY
                    advisories.append(pcov_advisory)

        # 3. Parse Interaction_*_AC.fxout if paths supplied; enforce inter-chain VdW clash gate
        wt_ie = raw.get("wt_interaction_energy")
        wt_vdw = raw.get("wt_vdw_clash")
        raw_binding_ddg = raw.get("binding_ddg")
        if raw.get("interaction_fxout_wt") is not None:
            wt_parsed = parse_analyse_complex_interaction(raw["interaction_fxout_wt"])
            wt_ie = wt_parsed["interaction_energy"]
            wt_vdw = wt_parsed["vdw_clash"]
            if raw.get("interaction_fxout_mut") is not None and raw_binding_ddg is None:
                mut_parsed = parse_analyse_complex_interaction(raw["interaction_fxout_mut"])
                raw_binding_ddg = mut_parsed["interaction_energy"] - wt_ie

        binding_excluded = False
        if partner_chains or wt_ie is not None or wt_vdw is not None:
            clash = check_wt_clash(
                wt_ie,
                wt_vdw,
                fail_ie=self.thresholds.wt_clash_fail_ie,
                warn_ie=self.thresholds.wt_clash_warn_ie,
                fail_clash=self.thresholds.wt_clash_fail_vdw,
                warn_clash=self.thresholds.wt_clash_warn_vdw,
            )
            qc_records.append(clash.to_dict())
            if clash.advisory:
                advisories.append(clash.advisory)
            if clash.status == "fail":
                binding_excluded = True

        # 4. Replicate CI gate on every energetic axis
        def _gate_axis(axis: str, ddg_val: Any, sd_val: Any) -> tuple[float | None, float | None]:
            if ddg_val is None:
                return None, None
            ci = check_replicate_ci(
                float(ddg_val),
                float(sd_val) if sd_val is not None else 0.0,
                z=self.thresholds.replicate_ci_z,
            )
            rec = ci.to_dict()
            rec["axis"] = axis
            qc_records.append(rec)
            if not ci.passed:
                advisories.append(f"{axis}: {ci.message}")
                return None, float(sd_val) if sd_val is not None else None
            return round(float(ddg_val), 4), (round(float(sd_val), 4) if sd_val is not None else None)

        mono_ddg, mono_sd = _gate_axis("monomer_folding", raw.get("monomer_ddg"), raw.get("monomer_sd"))
        comp_ddg, comp_sd = _gate_axis("complex_folding", raw.get("complex_fold_ddg"), raw.get("complex_fold_sd"))
        if binding_excluded:
            bind_ddg, bind_sd = None, None
        else:
            bind_ddg, bind_sd = _gate_axis("protein_protein_binding", raw_binding_ddg, raw.get("binding_sd"))

        # Concise directional mechanism call from passing axes only
        mechanism = "neutral"
        if bind_ddg is not None and abs(bind_ddg) >= 2.0 and (mono_ddg is None or abs(mono_ddg) < 2.0):
            mechanism = "monomer_silent_ppi_disruption"
        elif (mono_ddg is not None and mono_ddg >= 2.0) or (comp_ddg is not None and comp_ddg >= 2.0):
            mechanism = "folding_destabilization"

        meta: dict[str, Any] = {
            "binding_excluded_by_wt_clash": binding_excluded,
            "cofactor_mode": self.cofactor_mode,
            "isds_v1_eligible": self.cofactor_mode != "holo_zn",
        }
        if self.cofactor_mode == "holo_zn":
            meta.update(
                {
                    "adr_scope": "ADR-0022-Z2-Scoped",
                    "partial_covalent_bonds": pcov_val,
                    "metal_pcov_overscale_advisory": pcov_advisory,
                    "holo_zn_audit": holo_zn_details,
                }
            )

        return BackendEnergyResult(
            backend_name=self.name,
            variant_id=vid,
            status="ok",
            energetics_status=(
                "qc_gated_complete_holo_zn_directional"
                if self.cofactor_mode == "holo_zn"
                else "qc_gated_complete"
            ),
            validation_status=(
                "adr0022_z2_scoped" if self.cofactor_mode == "holo_zn" else self.validation_status
            ),
            license_type=self.license_type,
            monomer_ddg=mono_ddg,
            monomer_sd=mono_sd,
            complex_fold_ddg=comp_ddg,
            complex_fold_sd=comp_sd,
            binding_ddg=bind_ddg,
            binding_sd=bind_sd,
            mechanism_call=mechanism,
            qc_results=tuple(qc_records),
            advisories=tuple(advisories),
            metadata=meta,
        )
