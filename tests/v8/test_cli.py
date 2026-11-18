from __future__ import annotations

import contextlib
import io
import json
import os
import subprocess
import sys
import unittest
from pathlib import Path

from comavi.cli import main
from comavi.version import ENGINE_VERSION, SCHEMA_VERSION


class CliTests(unittest.TestCase):
    def test_schema_info_is_machine_readable(self) -> None:
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            return_code = main(["schema-info"])
        self.assertEqual(return_code, 0)
        payload = json.loads(output.getvalue())
        self.assertEqual(payload["engine_version"], ENGINE_VERSION)
        self.assertEqual(payload["schema_version"], SCHEMA_VERSION)
        self.assertEqual(payload["structural_score_specification"], "ISDS-v1")
        self.assertEqual(payload["protein_dna_specification"], "DNA-axis-beta1")
        self.assertEqual(
            payload["foldx_dna_contact_specification"],
            "FoldX-DNAContact-membership-v1",
        )
        self.assertEqual(
            payload["foldx_protein_dna_complex_specification"],
            "FoldX-AnalyseComplex-protein-DNA-wildtype-v1",
        )
        self.assertEqual(
            payload["gpn_star_specification"],
            "GPN-Star-precomputed-GRCh38-SNV-v2",
        )
        self.assertEqual(
            payload["alphagenome_atlas_specification"],
            "AlphaGenome-Atlas-SNV-v1",
        )

    def test_no_command_prints_help_without_error(self) -> None:
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            return_code = main([])
        self.assertEqual(return_code, 0)
        self.assertIn("schema-info", output.getvalue())

    def test_module_entrypoint_executes_cli(self) -> None:
        environment = os.environ.copy()
        source_root = str(Path(__file__).parents[2] / "src")
        environment["PYTHONPATH"] = source_root
        completed = subprocess.run(
            [sys.executable, "-m", "comavi.cli", "schema-info"],
            check=False,
            capture_output=True,
            text=True,
            env=environment,
        )
        self.assertEqual(completed.returncode, 0, completed.stderr)
        payload = json.loads(completed.stdout)
        self.assertEqual(payload["schema_version"], 2)


if __name__ == "__main__":
    unittest.main()
