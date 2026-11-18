from __future__ import annotations

import contextlib
import io
import json
import tempfile
import unittest
from pathlib import Path

from comavi.cli import main


class NormalizeCliTests(unittest.TestCase):
    def test_normalize_success_and_json_summary(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "variants.csv"
            source.write_text(
                "gene,ref_aa,position,alt_aa\nACTB,E,117,D\n",
                encoding="utf-8",
            )
            output = io.StringIO()
            with contextlib.redirect_stdout(output):
                code = main(
                    [
                        "normalize",
                        str(source),
                        "--out",
                        str(root / "out"),
                        "--json",
                    ]
                )
            payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        self.assertEqual(payload["protein_substitution_count"], 1)

    def test_hyphenated_format_alias_is_user_friendly(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "variants.csv"
            source.write_text(
                "gene,ref_aa,position,alt_aa\nACTB,E,117,D\n",
                encoding="utf-8",
            )
            with contextlib.redirect_stdout(io.StringIO()):
                code = main(
                    [
                        "normalize",
                        str(source),
                        "--format",
                        "legacy-protein-csv",
                        "--out",
                        str(root / "out"),
                    ]
                )
        self.assertEqual(code, 0)

    def test_row_errors_write_review_output_and_return_nonzero(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "variants.csv"
            source.write_text(
                "gene,ref_aa,position,alt_aa\nACTB,E,wrong,D\n",
                encoding="utf-8",
            )
            stdout = io.StringIO()
            stderr = io.StringIO()
            with contextlib.redirect_stdout(stdout), contextlib.redirect_stderr(stderr):
                code = main(
                    [
                        "normalize",
                        str(source),
                        "--out",
                        str(root / "out"),
                    ]
                )
            self.assertTrue((root / "out" / "input_issues.csv").exists())
        self.assertEqual(code, 3)
        self.assertIn("input errors were detected", stderr.getvalue())

    def test_allow_partial_changes_exit_code_not_evidence(self) -> None:
        with tempfile.TemporaryDirectory() as temporary:
            root = Path(temporary)
            source = root / "variants.csv"
            source.write_text(
                "gene,ref_aa,position,alt_aa\nACTB,E,wrong,D\n",
                encoding="utf-8",
            )
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(
                io.StringIO()
            ):
                code = main(
                    [
                        "normalize",
                        str(source),
                        "--out",
                        str(root / "out"),
                        "--allow-partial",
                    ]
                )
        self.assertEqual(code, 0)


if __name__ == "__main__":
    unittest.main()
