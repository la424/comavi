"""Experimental MIT-licensed StaB-ddG / ThermoMPNN EnergyBackend adapter (COMAVI v9 PR-2).

Keeps core COMAVI completely lightweight: PyTorch and external neural repositories
are never imported at module load time and are checked gracefully only when live
execution is invoked.
"""

from __future__ import annotations

import csv
import importlib.util
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

from ..qc import check_construct_and_wt
from .base import BackendEnergyResult, EnergyBackend, MissingBackendDependencyError


class StaBddGBackend(EnergyBackend):
    """Experimental MIT-licensed adapter for LDeng0205/StaB-ddG and optional ThermoMPNN."""

    name = "stab_ddg"
    supports_monomer = True
    supports_ppi_binding = True
    license_type = "MIT"
    validation_status = "experimental_unbenchmarked"

    def __init__(
        self,
        *,
        stabddg_script: str | Path | None = None,
        thermompnn_script: str | Path | None = None,
        python_executable: str | Path | None = None,
        device: str = "cpu",
    ) -> None:
        self.stabddg_script = Path(stabddg_script) if stabddg_script is not None else None
        self.thermompnn_script = Path(thermompnn_script) if thermompnn_script is not None else None
        self.python_executable = str(python_executable) if python_executable is not None else sys.executable
        self.device = device

    @staticmethod
    def is_torch_available() -> bool:
        return importlib.util.find_spec("torch") is not None

    def check_dependencies(self, *, require_script: bool = True, monomer_mode: bool = False) -> None:
        if not self.is_torch_available():
            raise MissingBackendDependencyError(
                "StaBddGBackend requires PyTorch (`torch`), which is not installed in the "
                "current Python environment. Install PyTorch or run inside a dedicated "
                "StaB-ddG/ThermoMPNN conda environment."
            )
        if require_script:
            target = self.thermompnn_script if (monomer_mode and self.thermompnn_script is not None) else self.stabddg_script
            if target is None or not target.is_file():
                raise MissingBackendDependencyError(
                    "StaBddGBackend requires a valid `run_stabddg.py` (or ThermoMPNN) script path."
                )

    @staticmethod
    def format_stabddg_mutation(ref_aa: str, chain_id: str, position: int, alt_aa: str) -> str:
        """Format mutation token matching LDeng0205/StaB-ddG (`<WT><CHAIN><POS><MUT>`)."""

        return f"{ref_aa.strip().upper()}{chain_id.strip()}{int(position)}{alt_aa.strip().upper()}"

    @staticmethod
    def write_stabddg_input_csv(
        csv_path: str | Path,
        *,
        pdb_stem: str,
        mutation: str,
    ) -> Path:
        """Write StaB-ddG input CSV with exact `#Pdb` and `mutation` columns."""

        out = Path(csv_path)
        out.parent.mkdir(parents=True, exist_ok=True)
        with out.open("w", encoding="utf-8", newline="") as fh:
            writer = csv.DictWriter(fh, fieldnames=["#Pdb", "mutation"])
            writer.writeheader()
            writer.writerow({"#Pdb": pdb_stem, "mutation": mutation})
        return out

    def build_stabddg_command(
        self,
        *,
        pdb_dir: str | Path,
        input_csv: str | Path,
        output_csv: str | Path,
        chain_a: str,
        partner_chains: tuple[str, ...],
    ) -> list[str]:
        """Build CLI invocation for `LDeng0205/StaB-ddG` (`run_stabddg.py`)."""

        script = str(self.stabddg_script or "run_stabddg.py")
        chains_arg = f"{chain_a}_{''.join(partner_chains)}" if partner_chains else chain_a
        return [
            self.python_executable,
            script,
            "--pdb_dir",
            str(pdb_dir),
            "--input_csv",
            str(input_csv),
            "--output_csv",
            str(output_csv),
            "--chains",
            chains_arg,
            "--device",
            self.device,
        ]

    def build_thermompnn_command(
        self,
        *,
        pdb_path: str | Path,
        chain_id: str,
        out_dir: str | Path,
    ) -> list[str]:
        """Build optional CLI invocation for ThermoMPNN monomer folding ΔΔG."""

        script = str(self.thermompnn_script or "analysis/custom_inference.py")
        return [
            self.python_executable,
            script,
            "--pdb",
            str(pdb_path),
            "--chain",
            chain_id,
            "--out_dir",
            str(out_dir),
        ]

    @staticmethod
    def parse_stabddg_output(output_csv: str | Path) -> float:
        """Parse `pred_1` ΔΔG prediction from StaB-ddG output CSV."""

        with Path(output_csv).open("r", encoding="utf-8-sig", newline="") as fh:
            rows = list(csv.DictReader(fh))
        if not rows or "pred_1" not in rows[0]:
            raise ValueError(f"StaB-ddG output CSV missing 'pred_1' column: {output_csv}")
        return float(rows[0]["pred_1"])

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
        monomer_only = len(partner_chains) == 0

        # Pre-flight construct/WT gate before checking heavy ML dependencies
        ck = check_construct_and_wt(path, chain_id, int(position), ref_aa)
        if not ck.passed:
            return BackendEnergyResult(
                backend_name=self.name,
                variant_id=vid,
                status="skipped_preflight",
                energetics_status=f"blocked_{ck.status}",
                validation_status=self.validation_status,
                license_type=self.license_type,
                qc_results=(ck.to_dict(),),
                advisories=(ck.message,),
            )

        self.check_dependencies(require_script=True, monomer_mode=monomer_only)

        mut_str = self.format_stabddg_mutation(ref_aa, chain_id, int(position), alt_aa)
        with tempfile.TemporaryDirectory(prefix="comavi_stabddg_") as tmp:
            work = Path(tmp)
            in_csv = self.write_stabddg_input_csv(
                work / "input.csv", pdb_stem=path.stem, mutation=mut_str
            )
            out_csv = work / "output.csv"
            cmd = self.build_stabddg_command(
                pdb_dir=path.parent,
                input_csv=in_csv,
                output_csv=out_csv,
                chain_a=chain_id,
                partner_chains=partner_chains,
            )
            subprocess.run(cmd, cwd=work, capture_output=True, text=True, check=True)
            pred = self.parse_stabddg_output(out_csv)

        return BackendEnergyResult(
            backend_name=self.name,
            variant_id=vid,
            status="ok",
            energetics_status="experimental_neural_complete",
            validation_status=self.validation_status,
            license_type=self.license_type,
            monomer_ddg=round(pred, 4) if monomer_only else None,
            binding_ddg=round(pred, 4) if not monomer_only else None,
            mechanism_call=None,
            qc_results=(ck.to_dict(),),
            advisories=(
                "Experimental unbenchmarked MIT neural backend (StaB-ddG); do not substitute "
                "for validated FoldX 5.1 ISDS-v1 without dedicated calibration.",
            ),
            metadata={"mutation": mut_str, "partner_chains": list(partner_chains)},
        )
