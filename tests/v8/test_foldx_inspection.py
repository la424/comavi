from __future__ import annotations

import hashlib
import json
import os
import tempfile
import unittest
from contextlib import contextmanager
from pathlib import Path

from comavi.cli import main
from comavi.foldx import (
    FoldXCompatibilityStatus,
    FoldXInspectionError,
    FoldXOutputExistsError,
    FoldXRotabaseStrategy,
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
        version_exit_code: int = 0,
    ) -> Path:
        commands = ["RepairPDB", "BuildModel", "AnalyseComplex", "DNAContact"]
        if include_stability:
            commands.insert(2, "Stability")
        command_lines = "\n".join(f"printf '%s\\n' '    {item}'" for item in commands)
        sleep_block = "sleep 0.2" if slow_version else ":"
        script = root / "foldx"
        script.write_text(
            f"""#!/bin/sh
command_name=''
has_help=false
for argument in "$@"; do
    case "$argument" in
        --help) has_help=true ;;
        --command=*) command_name=${{argument#--command=}} ;;
    esac
done

if [ "$#" -eq 1 ] && [ "$1" = '--version' ]; then
    {sleep_block}
    printf '%s\n' 'FoldX {version}'
    exit {version_exit_code}
fi

if [ "$has_help" = true ] && [ -z "$command_name" ]; then
    printf '%s\n' 'FoldX {version}' 'Choose your FoldX Command:'
{command_lines}
    printf '%s\n' \
        '--complexWithDNA' \
        '--complexWithRNA' \
        '--rotabaseLocation' \
        '--analyseComplexChains' \
        '--numberOfRuns' \
        '--dna-scan' \
        '--rna-scan'
    exit 0
fi

if [ "$has_help" = true ]; then
    printf '%s:\n' "${{command_name:-unknown}}"
    exit 0
fi

printf '%s\n' 'unexpected invocation' >&2
exit 2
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
            self.assertTrue(runtime.runtime_prerequisites_ready)
            self.assertFalse(runtime.execution_ready)
            self.assertFalse(runtime.dna_execution_ready)
            self.assertIs(
                runtime.rotabase_strategy,
                FoldXRotabaseStrategy.EXTERNAL_VERIFIED,
            )
            self.assertEqual(
                runtime.binary.sha256,
                hashlib.sha256(binary.read_bytes()).hexdigest(),
            )
            self.assertEqual(runtime.rotabase.file_name, "rotabase.txt")

    def test_valid_version_output_with_nonzero_exit_is_informational(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            binary = self._mock_foldx(root, version_exit_code=255)
            bundle = inspect_foldx_runtime(binary)

        runtime = bundle.runtime
        self.assertIs(
            runtime.compatibility_status,
            FoldXCompatibilityStatus.COMPATIBLE,
        )
        self.assertTrue(runtime.runtime_prerequisites_ready)
        self.assertTrue(
            any(
                issue.code == "version_probe_nonzero_exit_with_valid_output"
                and issue.severity.value == "info"
                for issue in runtime.issues
            )
        )
        self.assertFalse(
            any(issue.code == "metadata_probe_nonzero_exit" for issue in runtime.issues)
        )

    def test_foldx5_missing_rotabase_uses_documented_auto_generation(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            binary = self._mock_foldx(root)
            bundle = inspect_foldx_runtime(binary)

            runtime = bundle.runtime
            self.assertIs(
                runtime.compatibility_status,
                FoldXCompatibilityStatus.COMPATIBLE,
            )
            self.assertIs(
                runtime.rotabase_strategy,
                FoldXRotabaseStrategy.FOLDX5_AUTO_GENERATED,
            )
            self.assertTrue(runtime.runtime_prerequisites_ready)
            self.assertFalse(runtime.execution_ready)
            self.assertFalse(runtime.dna_execution_ready)
            self.assertTrue(
                any(
                    issue.code == "foldx5_rotabase_auto_generation_expected"
                    for issue in runtime.issues
                )
            )

    def test_older_missing_rotabase_remains_unresolved(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            binary = self._mock_foldx(root, version="4.0")
            bundle = inspect_foldx_runtime(binary)

            runtime = bundle.runtime
            self.assertIs(
                runtime.compatibility_status,
                FoldXCompatibilityStatus.REVIEW_REQUIRED,
            )
            self.assertIs(
                runtime.rotabase_strategy,
                FoldXRotabaseStrategy.UNRESOLVED,
            )
            self.assertFalse(runtime.runtime_prerequisites_ready)
            self.assertFalse(runtime.execution_ready)
            self.assertTrue(
                any(
                    issue.code == "rotabase_strategy_unresolved"
                    for issue in runtime.issues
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
