"""Where benchmark structure files live on disk.

Validation scripts used to read structures from fixed folders in one user's home
directory. They now resolve a single *structures root*, in this order:

1. an explicit ``--structures-dir`` command-line argument;
2. the ``COMAVI_STRUCTURES_DIR`` environment variable;
3. ``<repository>/structures/`` (git-ignored).

The layout under the root matches the Zenodo benchmark-structure bundle::

    <root>/table1_af3_structures/     AlphaFold 3 models for the Table 1 systems
    <root>/zn_pilot_af3_structures/   apo/holo AlphaFold 3 models for the Zn pilot
    <root>/rcsb_derived/              processed PDBs derived from RCSB entries

Experimental RCSB entries that are used unmodified are read from the download
cache (``~/.comavi/cache/rcsb`` by default, or ``COMAVI_RCSB_CACHE``).
"""
from __future__ import annotations

import os
from pathlib import Path

STRUCTURES_ENV = "COMAVI_STRUCTURES_DIR"
RCSB_CACHE_ENV = "COMAVI_RCSB_CACHE"
MODELS_ENV = "COMAVI_MODELS_DIR"

TABLE1_SUBDIR = "table1_af3_structures"
ZN_PILOT_SUBDIR = "zn_pilot_af3_structures"
RCSB_DERIVED_SUBDIR = "rcsb_derived"

REPO_ROOT = Path(__file__).resolve().parents[2]


def structures_root(cli_value: str | os.PathLike[str] | None = None) -> Path:
    """Return the structures root, honouring CLI > environment > repo default."""
    if cli_value:
        return Path(cli_value).expanduser().resolve()
    env = os.environ.get(STRUCTURES_ENV)
    if env:
        return Path(env).expanduser().resolve()
    return REPO_ROOT / "structures"


def rcsb_cache_dir() -> Path:
    env = os.environ.get(RCSB_CACHE_ENV)
    return Path(env).expanduser().resolve() if env else Path.home() / ".comavi" / "cache" / "rcsb"


def models_dir() -> Path:
    env = os.environ.get(MODELS_ENV)
    return Path(env).expanduser().resolve() if env else Path.home() / ".comavi" / "models"


def find_structure(name: str, root: Path, *subdirs: str) -> Path:
    """Return the first existing ``name`` under ``root/<subdir>``, ``root`` or the RCSB cache.

    When nothing exists the first candidate is returned, so the caller's error
    message names the place the file is expected.
    """
    candidates = [root / s / name for s in subdirs] + [root / name, rcsb_cache_dir() / name]
    for candidate in candidates:
        if candidate.is_file():
            return candidate
    return candidates[0]
