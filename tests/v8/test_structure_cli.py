from __future__ import annotations

import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path

from comavi.cli import main


FIXTURE = Path(__file__).parent / "fixtures" / "minimal_cryo_em.cif"


class StructureCliTests(unittest.TestCase):
    def test_structure_inspect_writes_review_bundle(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            output = Path(temporary) / "inspection"
            stdout = io.StringIO()
            with contextlib.redirect_stdout(stdout):
                code = main(
                    [
                        "structure",
                        "inspect",
                        str(FIXTURE),
                        "--out",
                        str(output),
                        "--json",
                    ]
                )
            payload = json.loads(stdout.getvalue())
            self.assertTrue(
                (output / "structure_inspection_manifest.json").is_file()
            )
        self.assertEqual(code, 0)
        self.assertEqual(payload["method"], "cryo_em")
        self.assertEqual(payload["component_count"], 5)

    def test_hyphenated_structure_options_are_user_friendly(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            with contextlib.redirect_stdout(io.StringIO()):
                code = main(
                    [
                        "structure",
                        "inspect",
                        str(FIXTURE),
                        "--method",
                        "cryo-em",
                        "--provider",
                        "user-upload",
                        "--out",
                        str(Path(temporary) / "inspection"),
                    ]
                )
        self.assertEqual(code, 0)

    def test_structure_inspect_fatal_error_returns_two(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            stderr = io.StringIO()
            with contextlib.redirect_stderr(stderr):
                code = main(
                    [
                        "structure",
                        "inspect",
                        str(FIXTURE),
                        "--assembly",
                        "missing",
                        "--out",
                        str(Path(temporary) / "inspection"),
                    ]
                )
        self.assertEqual(code, 2)
        self.assertIn("structure input error", stderr.getvalue())


if __name__ == "__main__":
    unittest.main()
