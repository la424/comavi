from __future__ import annotations

import tomllib
import unittest
from pathlib import Path

import comavi
from comavi.version import ENGINE_VERSION


class VersionConsistencyTests(unittest.TestCase):
    def test_package_and_project_versions_match(self) -> None:
        root = Path(__file__).resolve().parents[2]
        project = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))
        self.assertEqual(project["project"]["version"], ENGINE_VERSION)
        self.assertEqual(comavi.__version__, ENGINE_VERSION)


if __name__ == "__main__":
    unittest.main()
