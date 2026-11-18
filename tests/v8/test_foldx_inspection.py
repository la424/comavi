from __future__ import annotations

import hashlib
import json
import os
import sys
import tempfile
import unittest
from contextlib import contextmanager
from pathlib import Path

from comavi.cli import main
from comavi.foldx import (
    FoldXCompatibilityStatus,
    FoldXInspectionError,
    FoldXOutputExistsError,
    inspect_foldx_runtime,
    write_foldx_inspection,
)
from comavi.foldx.inspection import _inspect_binary_header


class FoldXInspectionTests(unittest.TestCase):
    def _mock_foldx(
        self,
        root: Path,
        *,
        include_stability: bool = True,
        version: str = "5.1",
        slow_version: bool = False,
    ) -> Path:
        commands = ["RepairPDB", "BuildModel", "AnalyseComplex", "DNAContact"]
        if include_stability:
            commands.insert(2, "Stability")
        command_lines = "\n".join(f"    {item}" for item in commands)
        sleep_block = "time.sleep(0.2)" if slow_version else "pass"
        script = root / "foldx"
        script.write_text(
            f"""#!{sys.executable}
import sys
import time

args = sys.argv[1:]
if args == ["--version"]:
    {sleep_block}
    print("FoldX {version}")
    raise SystemExit(0)
if "--help" in args and not any(item.startswith("--command=") for item in args):
    print("FoldX {version}")
    print("Choose your FoldX Command:")
    print({command_lines!r})
    print("--complexWithDNA")
    print("--complexWithRNA")
    print("--rotabaseLocation")
    print("--analyseComplexChains")
    print("--numberOfRuns")
    print("--dna-scan")
    print("--rna-scan")
    raise SystemExit(0)
if "--help" in args:
    command = next(
        (item.split("=", 1)[1] for item in args if item.startswith("--command=")),
        "unknown",
    )
    print(f"{{command}}:")
    raise SystemExit(0)
print("unexpected invocation", file=sys.stderr)
raise SystemExit(2)
""",
            encoding="utf-8",
        )
        script.chmod(0o755)
        return script

    def _rotabase(self, root: Path) -> Path:
        path = root / "rotabase.txt"
        path.write_text("mock rotabase content\n", encoding="utf-8")
        return path

    def test_binary_header_identifies_mach_o_x86_64(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "foldx"
            path.write_bytes(
                b"\xcf\xfa\xed\xfe"
                + (0x01000007).to_bytes(4, "little")
                + b"\x00" * 56
            )
            binary_format, architectures = _inspect_binary_header(path)
            self.assertEqual(binary_format, "Mach-O 64-bit")
            self.assertEqual(architectures, ("x86_64",))

    def test_supported_runtime_and_rotabase_are_ready(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            binary = self._mock_foldx(root)
            rotabase = self._rotabase(root)
            bundle = inspect_foldx_runtime(binary, rotabase=rotabase)

            runtime = bundle.runtime
            self.assertIs(
                runtime.compatibility_status,
                FoldXCompatibilityStatus.COMPATIBLE,
            )
            self.assertEqual(runtime.detected_version, "5.1")
            self.assertTrue(runtime.base_commands_ready)
            self.assertTrue(runtime.dna_capable)
            self.assertTrue(runtime.execution_ready)
            self.assertTrue(runtime.dna_execution_ready)
            self.assertEqual(
                runtime.binary.sha256,
                hashlib.sha256(binary.read_bytes()).hexdigest(),
            )
            self.assertEqual(runtime.rotabase.file_name, "rotabase.txt")

    def test_missing_rotabase_is_review_required_not_silently_ready(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            binary = self._mock_foldx(root)
            bundle = inspect_foldx_runtime(binary)

            self.assertIs(
                bundle.runtime.compatibility_status,
                FoldXCompatibilityStatus.REVIEW_REQUIRED,
            )
            self.assertTrue(bundle.runtime.dna_capable)
            self.assertFalse(bundle.runtime.execution_ready)
            self.assertTrue(
                any(
                    issue.code == "rotabase_not_resolved"
                    for issue in bundle.runtime.issues
                )
            )

    def test_missing_required_command_is_incompatible(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            binary = self._mock_foldx(root, include_stability=False)
            rotabase = self._rotabase(root)
            bundle = inspect_foldx_runtime(binary, rotabase=rotabase)

            self.assertIs(
                bundle.runtime.compatibility_status,
                FoldXCompatibilityStatus.INCOMPATIBLE,
            )
            self.assertTrue(bundle.runtime.has_errors)
            self.assertFalse(bundle.runtime.base_commands_ready)

    def test_probe_timeout_is_bounded_and_reported(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            binary = self._mock_foldx(root, slow_version=True)
            rotabase = self._rotabase(root)
            bundle = inspect_foldx_runtime(
                binary,
                rotabase=rotabase,
                timeout_seconds=0.05,
            )

            version_probe = next(
                item
                for item in bundle.runtime.probes
                if item.probe_name == "version"
            )
            self.assertTrue(version_probe.timed_out)
            self.assertTrue(
                any(
                    issue.code == "metadata_probe_timed_out"
                    for issue in bundle.runtime.issues
                )
            )

    def test_runtime_bundle_is_hashed_sanitized_and_safe_to_replace(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            binary = self._mock_foldx(root)
            rotabase = self._rotabase(root)
            bundle = inspect_foldx_runtime(binary, rotabase=rotabase)
            output = root / "runtime"
            write_foldx_inspection(bundle, output)

            manifest = json.loads(
                (output / "foldx_runtime_manifest.json").read_text(
                    encoding="utf-8"
                )
            )
            self.assertEqual(
                manifest["inspection_scope"],
                "foldx_runtime_inspection_v1",
            )
            self.assertFalse(manifest["privacy"]["binary_copied"])
            all_text = "\n".join(
                path.read_text(encoding="utf-8")
                for path in output.iterdir()
                if path.is_file()
            )
            self.assertNotIn(str(binary.resolve()), all_text)
            self.assertNotIn(str(rotabase.resolve()), all_text)

            write_foldx_inspection(bundle, output, overwrite=True)
            (output / "manual.txt").write_text("tampered\n", encoding="utf-8")
            with self.assertRaises(FoldXOutputExistsError):
                write_foldx_inspection(bundle, output, overwrite=True)

    def test_cli_inspection_writes_summary(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            binary = self._mock_foldx(root)
            rotabase = self._rotabase(root)
            output = root / "runtime"
            status = main(
                [
                    "foldx",
                    "inspect",
                    "--binary",
                    str(binary),
                    "--rotabase",
                    str(rotabase),
                    "--out",
                    str(output),
                    "--json",
                ]
            )
            self.assertEqual(status, 0)
            self.assertTrue((output / "foldx_runtime_manifest.json").is_file())

    def test_missing_binary_is_rejected_before_execution(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaises(FoldXInspectionError):
                inspect_foldx_runtime(Path(tmp) / "missing-foldx")


if __name__ == "__main__":
    unittest.main()
