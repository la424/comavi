from __future__ import annotations

import os
import subprocess
import tempfile
import unittest
import zipfile
from pathlib import Path


class SmokeContextCollectorTests(unittest.TestCase):
    def test_collector_excludes_rotabase_and_common_secret_files(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            home = root / "home"
            desktop = home / "Desktop"
            repository = root / "repository"
            smoke = root / "smoke"
            foldx = root / "foldx"
            desktop.mkdir(parents=True)
            (repository / "scripts" / "comavi_v7").mkdir(parents=True)
            smoke.mkdir()
            foldx.write_text(
                "#!/bin/sh\nprintf '%s\\n' 'FoldX 5.1'\n",
                encoding="utf-8",
            )
            foldx.chmod(0o755)
            (repository / "scripts" / "comavi_v7" / "foldx_runner.py").write_text(
                "# fixture\n",
                encoding="utf-8",
            )
            (smoke / "result.fxout").write_text("energy\n", encoding="utf-8")
            (smoke / "model.pdb").write_text("END\n", encoding="ascii")
            (smoke / "rotabase.txt").write_text("licensed data\n", encoding="utf-8")
            (smoke / ".env").write_text("EXAMPLE=value\n", encoding="utf-8")
            (smoke / "private.key").write_text("secret\n", encoding="utf-8")
            script = (
                Path(__file__).parents[2]
                / "scripts"
                / "collect_real_foldx_smoke_context_macos.sh"
            )
            environment = os.environ.copy()
            environment.update(
                {
                    "HOME": str(home),
                    "LIVE_REPO": str(repository),
                    "SMOKE_ROOT": str(smoke),
                    "FOLDX_BINARY": str(foldx),
                }
            )
            result = subprocess.run(
                ["bash", str(script)],
                check=True,
                capture_output=True,
                text=True,
                env=environment,
            )
            archives = list(desktop.glob("comavi_real_foldx_smoke_context_*.zip"))
            self.assertEqual(len(archives), 1, result.stdout)
            with zipfile.ZipFile(archives[0]) as archive:
                names = set(archive.namelist())

        self.assertTrue(any(name.endswith("smoke/result.fxout") for name in names))
        self.assertTrue(any(name.endswith("smoke/model.pdb") for name in names))
        self.assertFalse(any(name.endswith("rotabase.txt") for name in names))
        self.assertFalse(any(name.endswith("/.env") for name in names))
        self.assertFalse(any(name.endswith("private.key") for name in names))
        self.assertIn("Created:", result.stdout)


if __name__ == "__main__":
    unittest.main()
