"""Test-only accessors for deterministic PR-07 execution fixtures."""

from __future__ import annotations

import json
from pathlib import Path

FIXTURES = Path(__file__).parent / "fixtures"
SCORING_MOCK = FIXTURES / "mock_foldx_scoring.sh"
RUNTIME = FIXTURES / "pr07_runtime"
MONOMER_VIEW = FIXTURES / "pr07_monomer_view"
BINDING_VIEW = FIXTURES / "pr07_binding_view"
SPECS = FIXTURES / "pr07_specs"


def create_execution_inputs(
    root: Path,
    *,
    binding: bool = False,
    number_of_runs: int = 3,
    run_stability_crosscheck: bool = True,
) -> dict[str, object]:
    """Return immutable fixtures plus a per-test editable run specification."""

    source_spec = SPECS / ("binding.json" if binding else "monomer.json")
    record = json.loads(source_spec.read_text(encoding="utf-8"))
    record["number_of_runs"] = number_of_runs
    record["run_stability_crosscheck"] = run_stability_crosscheck
    spec = root / "run_spec.json"
    spec.write_text(
        json.dumps(record, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    return {
        "view": BINDING_VIEW if binding else MONOMER_VIEW,
        "runtime": RUNTIME,
        "binary": SCORING_MOCK,
        "spec": spec,
        "requirement_id": record["requirement_id"],
        "partner_group_ids": tuple(record["partner_group_ids"]),
    }
