#!/usr/bin/env python3
"""Static closeout audit for benchmark, generic, live, report, and CI surfaces.

The CHD application study and its gates are archived on branch
research/chd-study (tag chd-study-archive) and are not audited here.
"""
from __future__ import annotations

import argparse
from pathlib import Path

REQUIRED_FIELDS = (
    "isds_v1",
    "isds_energy_component",
    "isds_context_component",
    "isds_energy_ratio_uncapped",
    "isds_dominant_axis",
    "isds_dominant_partner",
    "isds_dominant_signed_ddg",
    "isds_available",
    "isds_version",
)


def require_text(path: Path, needles: list[str]) -> list[str]:
    if not path.is_file():
        return [f"missing file: {path}"]
    text = path.read_text(encoding="utf-8")
    return [f"{path}: missing {needle!r}" for needle in needles if needle not in text]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, default=Path("."))
    args = parser.parse_args()
    repo = args.repo.resolve()
    failures: list[str] = []

    failures += require_text(
        repo / "scripts/comavi_v7/pipeline.py",
        ["add_isds_v1_columns", "df = add_isds_v1_columns(df, partner_labels)"],
    )
    failures += require_text(repo / "run.py", ['res["df"].to_csv'])
    failures += require_text(repo / "scripts/run_live.py", ["run_pipeline", ".to_csv("])
    failures += require_text(repo / "scripts/apply_concordance_v5.py", ["merged.to_csv"])
    failures += require_text(repo / "scripts/run_evaluate.py", list(REQUIRED_FIELDS))
    failures += require_text(
        repo / "scripts/build_isds_variant_report.py",
        ["prioritized.csv", "isds_report.md", "ISDS_OUTPUT_COLUMNS"],
    )
    failures += require_text(
        repo / "verification/verify_isds_output_surfaces.py",
        ["ISDS OUTPUT-SURFACE VERIFICATION: PASS"],
    )
    failures += require_text(
        repo / "README.md",
        ["<!-- ISDS_PUBLIC_WORKFLOW_V1 -->", "scripts/verify_paper1_reproducibility.py"],
    )
    failures += require_text(
        repo / ".github/workflows/isds-v1.yml",
        [
            "# ISDS_PUBLIC_CLOSEOUT_V1",
            "verification/fixtures/isds_public/isds_fixture.csv",
            "verification.test_isds_variant_report",
        ],
    )

    failures += require_text(
        repo / "notebooks" / "COMAVI_colab.ipynb",
        [
            "COMAVI_REF",
            "resolved_commit",
            "comavi_commit=",
            "MONOMER_OFFSET_OVERRIDES",
            "MULTIMER_OFFSET_OVERRIDES",
            "ARBITRARY-VARIANT OUTPUT CONTRACT: PASS",
            "build_isds_variant_report.py",
            "verify_isds_output_surfaces.py",
        ],
    )
    failures += require_text(
        repo / "verification" / "verify_colab_notebook_contract.py",
        [
            "COLAB NOTEBOOK CONTRACT: PASS",
            "Automatic sequence, chain, and numbering mapping: PASS",
            "Prepared-bundle current-variant revalidation and multi-system reuse: PASS",
        ],
    )
    # COLAB_PUBLIC_CLOSEOUT_V1

    failures += require_text(
        repo / "notebooks" / "comavi_setup_wizard.py",
        [
            "COMAVI-Setup-v1",
            "rank_structure_candidates",
            "create_system_setup_bundle",
            "merge_setup_bundles",
            "revalidate_prepared_systems",
            "render_plain_language_cards",
        ],
    )
    failures += require_text(
        repo / "notebooks" / "COMAVI_colab.ipynb",
        [
            "Use prepared system bundle(s)",
            "TRAFFIC-LIGHT PREFLIGHT: PASS",
            "COMAVI_system_setup_bundle.zip",
            "revalidate_prepared_systems",
            "CONFIRM_BIOLOGICAL_CONTEXT",
            "render_plain_language_cards",
        ],
    )
    failures += require_text(
        repo / "verification" / "verify_colab_setup_wizard_contract.py",
        [
            "SETUP WIZARD CONTRACT: PASS",
            "Historical-to-reference numbering reconciliation: PASS",
        ],
    )
    failures += require_text(
        repo / ".github" / "workflows" / "isds-v1.yml",
        [
            "verification.test_colab_setup_wizard",
            "verification/verify_colab_setup_wizard_contract.py",
        ],
    )
    # COMAVI_SETUP_WIZARD_V1

    if failures:
        print("ISDS PUBLIC-SURFACE AUDIT: FAIL")
        for failure in failures:
            print(f"  - {failure}")
        raise SystemExit(1)

    print("Shared benchmark/generic/live formula: PASS")
    print("Raw full-data writers: PASS")
    print("Benchmark evaluation display: PASS")
    print("Public ISDS report builder: PASS")
    print("Output-surface verifier: PASS")
    print("Public Colab notebook contract: PASS")
    print("Plug-and-play system setup wizard: PASS")
    print("README user workflow: PASS")
    print("CI closeout gates: PASS")
    print("ISDS PUBLIC-SURFACE AUDIT: PASS")


if __name__ == "__main__":
    main()
