"""Validated MIT-licensed StaB-ddG / ThermoMPNN EnergyBackend adapter (COMAVI v9, ADR 0023).

Keeps core COMAVI completely lightweight: PyTorch and external neural repositories
are never imported at module load time and are invoked cleanly inside a configured
sidecar Python environment (defaulting to ``venv-open-ddg`` if present).
"""

from __future__ import annotations

import csv
import importlib.util
import json
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any

from ..qc import check_construct_and_wt
from .base import BackendEnergyResult, EnergyBackend, MissingBackendDependencyError

_AA3_TO_1: dict[str, str] = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "HID": "H", "HIE": "H", "HIP": "H", "CYX": "C",
}

_WORKER_SCRIPT = Path(__file__).resolve().with_name("_open_ddg_worker.py")
SIDECAR_PYTHON_ENV = "COMAVI_OPEN_DDG_PYTHON"
SIDECAR_VENV_NAME = "venv-open-ddg"


def _sidecar_venv_candidates() -> list[Path]:
    """Conventional sidecar locations: a ``venv-open-ddg`` beside the checkout, or beside/inside the CWD."""

    rel = Path(SIDECAR_VENV_NAME) / ("Scripts/python.exe" if os.name == "nt" else "bin/python")
    roots = [Path(__file__).resolve().parents[3].parent, Path.cwd(), Path.cwd().parent]
    seen: list[Path] = []
    for root in roots:
        cand = root / rel
        if cand not in seen:
            seen.append(cand)
    return seen


def discover_sidecar_python() -> str:
    """Python for the MIT ML sidecar: ``COMAVI_OPEN_DDG_PYTHON`` > conventional ``venv-open-ddg`` > PATH.

    The PATH fallback is the interpreter running COMAVI (``sys.executable``), which is correct when
    PyTorch is installed in the same environment (e.g. the Hugging Face Space).
    """

    env_py = os.environ.get(SIDECAR_PYTHON_ENV, "").strip()
    if env_py and Path(env_py).expanduser().is_file():
        return str(Path(env_py).expanduser())
    for cand in _sidecar_venv_candidates():
        if cand.is_file():
            return str(cand)
    return sys.executable
_DEFAULT_MODELS_DIR = Path.home() / ".comavi" / "models"


def resolve_models_dir(models_dir: str | Path | None = None) -> Path:
    """Resolve MIT neural model root via explicit arg, ``COMAVI_MODELS_DIR``, or ``~/.comavi/models``."""

    if models_dir is not None and str(models_dir).strip():
        return Path(models_dir).expanduser()
    env_dir = os.environ.get("COMAVI_MODELS_DIR", "").strip()
    if env_dir:
        return Path(env_dir).expanduser()
    return _DEFAULT_MODELS_DIR


# ---------------------------------------------------------------------------
# Pinned upstream sources and checkpoints (Paper 1 MIT ML results).
# Every ThermoMPNN / StaB-ddG number in the paper was produced with exactly
# these upstream commits and checkpoint files.
# ---------------------------------------------------------------------------
THERMOMPNN_REPO_URL = "https://github.com/Kuhlman-Lab/ThermoMPNN.git"
THERMOMPNN_COMMIT = "370f76ec62bd929f7425e311d8df04a0d094990f"
THERMOMPNN_DEFAULT_CKPT = "ThermoMPNN/models/thermoMPNN_default.pt"
THERMOMPNN_DEFAULT_CKPT_SHA256 = "af449118ccfb4e34971d802321907ed82a8a035ae80f055bf8fc56009a4a838a"

STABDDG_REPO_URL = "https://github.com/LDeng0205/StaB-ddG.git"
STABDDG_COMMIT = "b19a5d72637a6b581b16f38af39383658e5ae1a5"
STABDDG_STABILITY_CKPT = "StaB-ddG/model_ckpts/stability_finetuned.pt"
STABDDG_STABILITY_CKPT_SHA256 = "dc645acee165a7d6072699e9ff6278f695fa5f88a0f85cfb42c28cd2380a32eb"
STABDDG_BINDING_CKPT = "StaB-ddG/model_ckpts/stabddg.pt"
STABDDG_BINDING_CKPT_SHA256 = "51a0feb6f9e4f296dbd31db2470c2b8d917d10f64f1302ae63650f43095e348f"

PINNED_UPSTREAM_COMMITS: dict[str, str] = {
    "ThermoMPNN": THERMOMPNN_COMMIT,
    "StaB-ddG": STABDDG_COMMIT,
}
PINNED_CHECKPOINT_SHA256: dict[str, str] = {
    THERMOMPNN_DEFAULT_CKPT: THERMOMPNN_DEFAULT_CKPT_SHA256,
    STABDDG_STABILITY_CKPT: STABDDG_STABILITY_CKPT_SHA256,
    STABDDG_BINDING_CKPT: STABDDG_BINDING_CKPT_SHA256,
}


def verify_pinned_checkpoints(models_dir: str | Path | None = None) -> dict[str, str]:
    """Check each checkpoint under ``models_dir`` against its pinned SHA-256.

    Returns ``{relative_path: status}`` where status is ``"ok"``, ``"missing"`` or
    ``"mismatch:<observed sha256>"``. Never raises for absent files, so it can run
    on machines without the optional MIT ML sidecar.
    """
    import hashlib

    root = resolve_models_dir(models_dir)
    report: dict[str, str] = {}
    for rel, expected in PINNED_CHECKPOINT_SHA256.items():
        path = root / rel
        if not path.is_file():
            report[rel] = "missing"
            continue
        digest = hashlib.sha256()
        with path.open("rb") as handle:
            for chunk in iter(lambda: handle.read(1 << 20), b""):
                digest.update(chunk)
        observed = digest.hexdigest()
        report[rel] = "ok" if observed == expected else f"mismatch:{observed}"
    return report


# Locked leakage-free uniform 2.0x zero-intercept calibration slopes (ADR 0023, O3-Scoped):
# ddg_pred_raw = k * ddg_exp_kcal_mol  =>  ddg_calibrated_kcal = ddg_pred_raw / 0.50 = 2.0 * ddg_pred_raw
# Preserves thermodynamic identity 0.0 -> 0.0 kcal/mol with zero inter-axis reweighting and zero leakage.
OPEN_MIT_ZERO_INT_SLOPES: dict[str, float] = {
    "monomer_folding": 0.50,
    "complex_folding": 0.50,
    "protein_protein_binding": 0.50,
}
OPEN_MIT_CALIBRATION_SOURCE = "ADR_0023_uniform_2x_zero_intercept"
OPEN_MIT_METAL_LIMITATION_ADVISORY = (
    "Neural backend omits coordinated metal ions (e.g., Zn2+); "
    "inspect Phase 1 metal_coordinating flag (ADR 0022)"
)
VALID_CALIBRATION_MODES = ("uniform_2x_adr0023", "raw")


def calibrate_open_mit_ddg(
    raw_ddg: float,
    axis: str,
    *,
    calibration_mode: str = "uniform_2x_adr0023",
) -> float:
    """Scale raw MIT neural ΔΔG onto physical kcal/mol using locked ADR 0023 uniform 2x scale."""

    mode = str(calibration_mode).strip().lower()
    if mode not in VALID_CALIBRATION_MODES:
        raise ValueError(
            f"Unsupported calibration_mode={calibration_mode!r}; expected one of {VALID_CALIBRATION_MODES}"
        )
    if axis not in OPEN_MIT_ZERO_INT_SLOPES:
        raise ValueError(
            f"Unsupported axis={axis!r}; expected one of {tuple(OPEN_MIT_ZERO_INT_SLOPES)}"
        )
    val = float(raw_ddg)
    if mode == "raw":
        return val
    return val / OPEN_MIT_ZERO_INT_SLOPES[axis]


def map_pdb_resseq_to_seq_index(
    pdb_path: str | Path,
    chain_id: str,
    pdb_resseq: int,
    expected_wt_aa: str,
    *,
    one_based: bool = False,
    insertion_code: str = "",
) -> int:
    """Map a PDB residue number to the exact gap-aware sequential index used by ProteinMPNN.

    Mirrors ``parse_PDB_biounits`` in ``ThermoMPNN`` (``alt_parse_PDB``) and ``StaB-ddG``
    (``parse_PDB`` / ``SKEMPIDataset``):
      - Converts ``HETATM ... MSE`` to ``ATOM ... MET``,
      - Tracks residues by ``(int(resseq) - 1, insertion_code)`` across ``ATOM`` records,
      - Inserts ``'-'`` gap slots across missing integer residue numbers between
        ``min_resn`` and ``max_resn``,
      - Verifies that the wild-type residue at the mapped index strictly matches
        ``expected_wt_aa`` (raising ``ValueError`` on any mismatch or missing residue).

    Returns a 0-based index (for ``ThermoMPNN`` ``Mutation(position=...)``) when
    ``one_based=False``, or a 1-based index (for ``StaB-ddG`` ``<WT><CHAIN><POS><MUT>``)
    when ``one_based=True``.
    """

    path = Path(pdb_path)
    if not path.is_file():
        raise FileNotFoundError(f"Structure PDB not found: {path}")

    target_chain = str(chain_id).strip()
    target_wt = str(expected_wt_aa).strip().upper()
    target_resn = int(pdb_resseq) - 1
    target_icode = str(insertion_code or "").strip()

    seq_by_resn: dict[int, dict[str, str]] = {}
    min_resn: int | None = None
    max_resn: int | None = None

    for raw in path.read_text(encoding="utf-8", errors="replace").splitlines():
        line = raw.rstrip()
        if line.startswith("ENDMDL"):
            break
        if line[:6] == "HETATM" and line[17:20] == "MSE":
            line = "ATOM  " + line[6:17] + "MET" + line[20:]
        if not line.startswith("ATOM") or len(line) < 27:
            continue
        ch = line[21:22].strip()
        if ch != target_chain:
            continue
        resname = line[17:20].strip().upper()
        resn_str = line[22:27].strip()
        if not resn_str:
            continue
        if resn_str[-1].isalpha():
            resa = resn_str[-1]
            resn_int = int(resn_str[:-1]) - 1
        else:
            resa = ""
            resn_int = int(resn_str) - 1

        if min_resn is None or resn_int < min_resn:
            min_resn = resn_int
        if max_resn is None or resn_int > max_resn:
            max_resn = resn_int
        seq_by_resn.setdefault(resn_int, {})
        if resa not in seq_by_resn[resn_int]:
            seq_by_resn[resn_int][resa] = _AA3_TO_1.get(resname, "X")

    if min_resn is None or max_resn is None:
        raise ValueError(f"Chain {target_chain!r} not found in PDB: {path}")

    idx = 0
    found_idx: int | None = None
    found_aa: str | None = None
    for resn in range(min_resn, max_resn + 1):
        if resn in seq_by_resn:
            for icode in sorted(seq_by_resn[resn]):
                aa = seq_by_resn[resn][icode]
                if resn == target_resn and icode == target_icode:
                    found_idx = idx
                    found_aa = aa
                idx += 1
        else:
            # Missing residue gap placeholder ('-') in ProteinMPNN parse_PDB
            idx += 1

    if found_idx is None or found_aa is None:
        raise ValueError(
            f"Residue {target_chain}:{pdb_resseq}{target_icode} not present in {path.name} "
            f"(chain range {min_resn + 1}..{max_resn + 1})."
        )
    if found_aa != target_wt:
        raise ValueError(
            f"Wild-type residue mismatch at {target_chain}:{pdb_resseq}{target_icode} in {path.name}: "
            f"expected {target_wt}, found {found_aa} at mapped index {found_idx + (1 if one_based else 0)}."
        )
    return found_idx + 1 if one_based else found_idx


class StaBddGBackend(EnergyBackend):
    """MIT-licensed open alternative adapter for ThermoMPNN (PNAS 2024) + StaB-ddG (ICML 2025).

    Adjudicated ``O3-Scoped`` (``validated_open_alternative``) under ADR 0023 with locked
    leakage-free uniform 2x zero-intercept scaling (``calibration_mode='uniform_2x_adr0023'``,
    ``k = 0.50`` across monomer folding, complex folding, and PPI binding).
    Frozen ``ISDS-v1`` remains strictly FoldX 5.1 canonical.
    """

    name = "stab_ddg"
    supports_monomer = True
    supports_ppi_binding = True
    license_type = "MIT"
    validation_status = "validated_open_alternative"

    def __init__(
        self,
        *,
        stabddg_script: str | Path | None = None,
        thermompnn_script: str | Path | None = None,
        python_executable: str | Path | None = None,
        python_bin: str | Path | None = None,
        models_dir: str | Path | None = None,
        device: str = "auto",
        mc_samples: int = 20,
        seed: int = 42,
        use_worker: bool = True,
        in_process: bool | None = None,
        calibration_mode: str = "uniform_2x_adr0023",
    ) -> None:
        cal_mode = str(calibration_mode).strip().lower()
        if cal_mode not in VALID_CALIBRATION_MODES:
            raise ValueError(
                f"Unsupported calibration_mode={calibration_mode!r}; expected one of {VALID_CALIBRATION_MODES}"
            )
        self.calibration_mode = cal_mode
        self.models_dir = resolve_models_dir(models_dir)
        self.stabddg_script = (
            Path(stabddg_script)
            if stabddg_script is not None
            else (self.models_dir / "StaB-ddG" / "run_stabddg.py")
        )
        self.thermompnn_script = (
            Path(thermompnn_script)
            if thermompnn_script is not None
            else (self.models_dir / "ThermoMPNN" / "analysis" / "custom_inference.py")
        )
        chosen_py = python_bin if python_bin is not None else python_executable
        if chosen_py is not None:
            self.python_executable = str(Path(chosen_py).expanduser())
        else:
            self.python_executable = discover_sidecar_python()
        self.device = device
        self.mc_samples = int(mc_samples)
        self.seed = int(seed)
        self.use_worker = bool(use_worker)
        if in_process is None:
            env_inproc = os.environ.get("COMAVI_OPEN_DDG_IN_PROCESS", "").strip().lower()
            self.in_process = env_inproc in ("1", "true", "yes")
        else:
            self.in_process = bool(in_process)

    @staticmethod
    def is_torch_available(python_executable: str | Path | None = None) -> bool:
        if python_executable is None or str(python_executable) == sys.executable:
            return importlib.util.find_spec("torch") is not None
        py = Path(python_executable)
        if not py.is_file():
            return False
        proc = subprocess.run(
            [str(py), "-c", "import torch"],
            capture_output=True,
            text=True,
            check=False,
        )
        return proc.returncode == 0

    def check_dependencies(self, *, require_script: bool = True, monomer_mode: bool = False) -> None:
        py_for_check = sys.executable if self.in_process else self.python_executable
        if not self.is_torch_available(py_for_check):
            raise MissingBackendDependencyError(
                "StaBddGBackend requires PyTorch (`torch`), which is not installed in the "
                f"configured Python environment ({py_for_check}). Install PyTorch "
                "or pass `--python-bin` pointing to a dedicated `venv-open-ddg` environment."
            )
        if require_script:
            target = (
                self.thermompnn_script
                if (monomer_mode and self.thermompnn_script is not None)
                else self.stabddg_script
            )
            if target is None or not target.is_file():
                raise MissingBackendDependencyError(
                    "StaBddGBackend requires a valid `run_stabddg.py` (or ThermoMPNN) script path."
                )

    @staticmethod
    def format_stabddg_mutation(
        ref_aa: str,
        chain_id: str,
        position: int,
        alt_aa: str,
        *,
        pdb_path: str | Path | None = None,
    ) -> str:
        """Format mutation token matching LDeng0205/StaB-ddG (`<WT><CHAIN><SEQ_POS_1BASED><MUT>`).

        When ``pdb_path`` is supplied, maps ``position`` (PDB residue number) to the exact
        gap-aware 1-based sequential index expected by ``StaB-ddG`` and verifies ``ref_aa``.
        """

        wt = ref_aa.strip().upper()
        ch = chain_id.strip()
        alt = alt_aa.strip().upper()
        pos = (
            map_pdb_resseq_to_seq_index(pdb_path, ch, int(position), wt, one_based=True)
            if pdb_path is not None
            else int(position)
        )
        return f"{wt}{ch}{pos}{alt}"

    @staticmethod
    def write_stabddg_input_csv(
        csv_path: str | Path,
        *,
        pdb_stem: str,
        mutation: str,
    ) -> Path:
        """Write StaB-ddG batch input CSV with exact `#Pdb` and `mutation` columns."""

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
        pdb_path: str | Path | None = None,
        mutation: str | None = None,
        pdb_dir: str | Path | None = None,
        csv_path: str | Path | None = None,
        output_dir: str | Path | None = None,
        run_name: str = "output",
        chain_a: str = "A",
        partner_chains: tuple[str, ...] = (),
        checkpoint: str | Path | None = None,
        mc_samples: int | None = None,
    ) -> list[str]:
        """Build exact CLI invocation matching upstream `LDeng0205/StaB-ddG` (`run_stabddg.py`)."""

        script = str(self.stabddg_script or "run_stabddg.py")
        chains_arg = f"{chain_a}_{''.join(partner_chains)}" if partner_chains else chain_a
        samples = int(mc_samples if mc_samples is not None else self.mc_samples)
        cmd = [self.python_executable, script]
        if pdb_path is not None:
            cmd.extend(["--pdb_path", str(pdb_path)])
            if mutation is not None:
                cmd.extend(["--mutation", str(mutation)])
        else:
            if pdb_dir is not None:
                cmd.extend(["--pdb_dir", str(pdb_dir)])
            if csv_path is not None:
                cmd.extend(["--csv_path", str(csv_path)])
            if output_dir is not None:
                cmd.extend(["--output_dir", str(output_dir)])
        cmd.extend([
            "--chains",
            chains_arg,
            "--mc_samples",
            str(samples),
            "--run_name",
            str(run_name),
            "--seed",
            str(self.seed),
            "--device",
            self.device,
        ])
        if checkpoint is not None:
            cmd.extend(["--checkpoint", str(checkpoint)])
        return cmd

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

    def _invoke_worker(self, payload: dict[str, Any]) -> dict[str, Any]:
        if self.in_process:
            from ._open_ddg_worker import execute_worker_payload

            req = dict(payload)
            req.setdefault("models_dir", str(self.models_dir))
            return execute_worker_payload(req, default_models_dir=self.models_dir)

        with tempfile.TemporaryDirectory(prefix="comavi_openddg_") as tmp:
            tdir = Path(tmp)
            req_p = tdir / "request.json"
            resp_p = tdir / "response.json"
            req_p.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
            cmd = [
                self.python_executable,
                str(_WORKER_SCRIPT),
                "--request",
                str(req_p),
                "--response",
                str(resp_p),
                "--models-dir",
                str(self.models_dir),
            ]
            proc = subprocess.run(cmd, capture_output=True, text=True, check=False)
            if proc.returncode != 0:
                raise RuntimeError(
                    f"Open-ddG worker failed (rc={proc.returncode}): {proc.stderr[-800:]}"
                )
            return json.loads(resp_p.read_text(encoding="utf-8"))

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

        # Convert mmCIF (.cif/.mmcif) inputs (e.g. AlphaFold DB monomers) to a temporary PDB
        # so gap-aware ProteinMPNN indexing and sidecar ThermoMPNN/StaB-ddG workers accept them seamlessly.
        with tempfile.TemporaryDirectory(prefix="comavi_stabddg_struct_") as struct_tmp:
            if path.suffix.lower() in (".cif", ".mmcif"):
                from Bio.PDB import MMCIFParser, PDBIO

                struct = MMCIFParser(QUIET=True).get_structure(path.stem, str(path))
                pdb_path = Path(struct_tmp) / f"{path.stem}.pdb"
                io_writer = PDBIO()
                io_writer.set_structure(struct)
                io_writer.save(str(pdb_path))
            else:
                pdb_path = path

            # Map PDB residue number to exact gap-aware ProteinMPNN index with strict WT check
            idx0 = map_pdb_resseq_to_seq_index(pdb_path, chain_id, int(position), ref_aa, one_based=False)
            idx1 = idx0 + 1
            mut_str = f"{ref_aa.strip().upper()}{chain_id.strip()}{idx1}{alt_aa.strip().upper()}"

            if self.use_worker and _WORKER_SCRIPT.is_file():
                if monomer_only:
                    resp = self._invoke_worker(
                        {
                            "mode": "thermompnn_fold",
                            "pdb_path": str(pdb_path.resolve()),
                            "chain_id": chain_id,
                            "device": self.device,
                            "mutations": [
                                {
                                    "id": vid,
                                    "chain_id": chain_id,
                                    "pdb_position": int(position),
                                    "seq_index_0based": idx0,
                                    "seq_index_1based": idx1,
                                    "ref_aa": ref_aa.strip().upper(),
                                    "alt_aa": alt_aa.strip().upper(),
                                }
                            ],
                        }
                    )
                    pred = float(resp["results"][0]["ddg"])
                    pred_sd = None
                else:
                    resp = self._invoke_worker(
                        {
                            "mode": "stabddg_bind",
                            "pdb_path": str(pdb_path.resolve()),
                            "group1_chains": [chain_id],
                            "group2_chains": list(partner_chains),
                            "device": self.device,
                            "mc_samples": self.mc_samples,
                            "seed": self.seed,
                            "mutations": [
                                {
                                    "id": vid,
                                    "chain_id": chain_id,
                                    "pdb_position": int(position),
                                    "seq_index_0based": idx0,
                                    "seq_index_1based": idx1,
                                    "ref_aa": ref_aa.strip().upper(),
                                    "alt_aa": alt_aa.strip().upper(),
                                }
                            ],
                        }
                    )
                    pred = float(resp["results"][0]["ddg"])
                    pred_sd = resp["results"][0].get("mc_sd")
            else:
                with tempfile.TemporaryDirectory(prefix="comavi_stabddg_") as tmp:
                    work = Path(tmp)
                    in_csv = self.write_stabddg_input_csv(
                        work / "input.csv", pdb_stem=pdb_path.stem, mutation=mut_str
                    )
                    cmd = self.build_stabddg_command(
                        pdb_dir=pdb_path.parent,
                        csv_path=in_csv,
                        output_dir=work / "out",
                        run_name="output",
                        chain_a=chain_id,
                        partner_chains=partner_chains,
                    )
                    subprocess.run(cmd, cwd=work, capture_output=True, text=True, check=True)
                    pred = self.parse_stabddg_output(work / "out" / "output.csv")
                    pred_sd = None

        axis_key = "monomer_folding" if monomer_only else "protein_protein_binding"
        raw_pred = float(pred)
        cal_pred = calibrate_open_mit_ddg(raw_pred, axis_key, calibration_mode="uniform_2x_adr0023")
        reported_pred = cal_pred if self.calibration_mode == "uniform_2x_adr0023" else raw_pred
        slope = OPEN_MIT_ZERO_INT_SLOPES[axis_key]
        raw_sd = float(pred_sd) if pred_sd is not None else None
        cal_sd = (raw_sd / slope) if raw_sd is not None else None
        reported_sd = cal_sd if self.calibration_mode == "uniform_2x_adr0023" else raw_sd

        return BackendEnergyResult(
            backend_name=self.name,
            variant_id=vid,
            status="ok",
            energetics_status="open_neural_complete",
            validation_status=self.validation_status,
            license_type=self.license_type,
            monomer_ddg=round(reported_pred, 4) if monomer_only else None,
            monomer_sd=round(reported_sd, 4) if (monomer_only and reported_sd is not None) else None,
            binding_ddg=round(reported_pred, 4) if not monomer_only else None,
            binding_sd=round(reported_sd, 4) if (not monomer_only and reported_sd is not None) else None,
            mechanism_call=None,
            qc_results=(ck.to_dict(),),
            advisories=(
                "ADR 0023 O3-Scoped MIT neural backend (ThermoMPNN PNAS 2024 + StaB-ddG ICML 2025; "
                f"calibration_mode={self.calibration_mode}, positive = destabilizing). "
                "Excluded from frozen FoldX 5.1 ISDS-v1.",
                OPEN_MIT_METAL_LIMITATION_ADVISORY,
            ),
            metadata={
                "mutation": mut_str,
                "mapped_seq_index_0based": idx0,
                "mapped_seq_index_1based": idx1,
                "partner_chains": list(partner_chains),
                "axis": axis_key,
                "sign_convention": "positive_destabilizing",
                "raw_ddg": round(raw_pred, 6),
                "calibrated_ddg": round(cal_pred, 6),
                "raw_sd": round(raw_sd, 6) if raw_sd is not None else None,
                "calibrated_sd": round(cal_sd, 6) if cal_sd is not None else None,
                "calibration_mode": self.calibration_mode,
                "calibration_source": OPEN_MIT_CALIBRATION_SOURCE,
                "calibration_slope": slope,
                "metal_limitation_advisory": OPEN_MIT_METAL_LIMITATION_ADVISORY,
                "adr_scope": "ADR-0023-O3-Scoped",
                "isds_v1_eligible": False,
            },
        )
