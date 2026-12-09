"""AlphaFold DB monomer fetcher with local caching and SHA-256 verification."""

from __future__ import annotations

import hashlib
import json
import re
import urllib.error
import urllib.request
from dataclasses import dataclass
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

AFDB_API_URL = "https://alphafold.ebi.ac.uk/api/prediction/{uniprot_id}"
_UNIPROT_ACC_RE = re.compile(r"^[A-Z][0-9A-Z]{5,9}$")


def validate_uniprot_accession(uniprot_id: str) -> str:
    """Validate and normalize a UniProt accession before calling AlphaFold DB."""

    acc = (uniprot_id or "").strip().upper()
    if not acc:
        raise ValueError("uniprot_id must be non-empty")
    if acc.startswith("0"):
        raise ValueError(
            f"Invalid UniProt accession {uniprot_id!r}: UniProt accessions start with a letter—"
            f"did you mean 'O{acc[1:]}' instead of '{acc}'?"
        )
    if not _UNIPROT_ACC_RE.match(acc):
        raise ValueError(
            f"Invalid UniProt accession {uniprot_id!r}: expected 6-10 alphanumeric characters "
            "starting with a letter (e.g., 'O60481', 'P04637')."
        )
    return acc


@dataclass(frozen=True)
class AFDBFetchResult:
    """Resolved AlphaFold DB monomer structure and provenance checksum."""

    uniprot_id: str
    cif_path: Path
    sha256: str
    from_cache: bool
    source_url: str | None = None
    afdb_version: str | None = None
    entry_id: str | None = None

    @property
    def structure_path(self) -> Path:
        """Read-only compatibility alias for canonical `cif_path`."""
        return self.cif_path

    @property
    def source(self) -> str:
        """Human-readable provenance label ('cache' vs 'alphafold_db_api')."""
        return "cache" if self.from_cache else "alphafold_db_api"

    def to_dict(self) -> dict[str, Any]:
        return {
            "uniprot_id": self.uniprot_id,
            "cif_path": str(self.cif_path),
            "sha256": self.sha256,
            "from_cache": self.from_cache,
            "source_url": self.source_url,
            "afdb_version": self.afdb_version,
            "entry_id": self.entry_id,
        }


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def fetch_alphafold_monomer(
    uniprot_id: str,
    *,
    cache_dir: str | Path = Path("~/.comavi/cache/afdb"),
    offline: bool = False,
    timeout_seconds: float = 30.0,
) -> AFDBFetchResult:
    """Fetch canonical AlphaFold DB `.cif` monomer with local caching and SHA-256 logging."""

    acc = validate_uniprot_accession(uniprot_id)

    root = Path(cache_dir).expanduser()
    cif_path = root / f"AF-{acc}-F1.cif"
    meta_path = root / f"AF-{acc}-F1.meta.json"

    if cif_path.is_file():
        digest = _sha256_file(cif_path)
        meta: dict[str, Any] = {}
        if meta_path.is_file():
            try:
                meta = json.loads(meta_path.read_text(encoding="utf-8"))
            except json.JSONDecodeError:
                meta = {}
        return AFDBFetchResult(
            uniprot_id=acc,
            cif_path=cif_path,
            sha256=digest,
            from_cache=True,
            source_url=meta.get("source_url"),
            afdb_version=meta.get("afdb_version"),
            entry_id=meta.get("entry_id"),
        )

    if offline:
        raise FileNotFoundError(
            f"Offline mode requested and cached AlphaFold monomer not found at {cif_path}"
        )

    api_url = AFDB_API_URL.format(uniprot_id=acc)
    req = urllib.request.Request(api_url, headers={"Accept": "application/json", "User-Agent": "COMAVI/9.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout_seconds) as resp:
            entries = json.loads(resp.read().decode("utf-8"))
    except (urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
        raise RuntimeError(f"Failed to query AlphaFold DB API for {acc}: {exc}") from exc

    if not isinstance(entries, list) or not entries:
        raise RuntimeError(f"AlphaFold DB API returned no prediction entries for {acc}")

    entry = entries[0]
    cif_url = entry.get("cifUrl")
    if not cif_url:
        raise RuntimeError(f"AlphaFold DB entry for {acc} has no cifUrl")

    root.mkdir(parents=True, exist_ok=True)
    tmp_path = root / f".AF-{acc}-F1.cif.tmp"
    dl_req = urllib.request.Request(cif_url, headers={"User-Agent": "COMAVI/9.0"})
    try:
        with urllib.request.urlopen(dl_req, timeout=timeout_seconds) as resp:
            tmp_path.write_bytes(resp.read())
    except (urllib.error.URLError, TimeoutError) as exc:
        if tmp_path.exists():
            tmp_path.unlink(missing_ok=True)
        raise RuntimeError(f"Failed to download AlphaFold CIF from {cif_url}: {exc}") from exc

    tmp_path.replace(cif_path)
    digest = _sha256_file(cif_path)
    meta = {
        "uniprot_id": acc,
        "entry_id": entry.get("entryId"),
        "afdb_version": str(entry.get("latestVersion") or ""),
        "source_url": cif_url,
        "sha256": digest,
        "retrieved_utc": datetime.now(timezone.utc).isoformat(),
    }
    meta_path.write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")

    return AFDBFetchResult(
        uniprot_id=acc,
        cif_path=cif_path,
        sha256=digest,
        from_cache=False,
        source_url=cif_url,
        afdb_version=meta["afdb_version"] or None,
        entry_id=meta["entry_id"],
    )
