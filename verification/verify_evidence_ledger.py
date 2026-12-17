#!/usr/bin/env python3
"""Verify canonical-to-ledger synchronization and metadata completeness.

This is a deliberately narrow synchronization/completeness gate. It proves
that each frozen canonical commitment has exactly one matching evidence-ledger
row, with a matching expected token and complete controlled metadata. It does
not independently adjudicate the literature or the scientific validity of any
label; that remains a separately governed source audit.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from collections import Counter
from pathlib import Path
from typing import Iterable


REPO = Path(__file__).resolve().parent.parent
DEFAULT_CANONICAL = REPO / "reference_outputs" / "scored_61var_canonical.csv"
DEFAULT_LEDGER = REPO / "reference_outputs" / "COMAVI_evidence_ledger.csv"
DEFAULT_SUMMARY = REPO / "reference_outputs" / "COMAVI_evidence_ledger_summary.json"
# Re-pinned at v7.8 (BRCT provenance restoration).
#
# What authorised the move: the 12 brca1_brct rows carried NULL `gene` and NULL
# `structure_source` -- 20% of the benchmark and the entire monomer-fold arm,
# and the only rows in the table missing either column. Both values were
# already in the repository (inputs/raw/benchmark_variants_v6.csv: brca1,
# 1JNX.pdb) and had been dropped between the raw input and the canonical.
# scripts/apply_brct_provenance_v78.py fills ONLY null cells the raw input
# supplies, never overwrites a populated cell, and aborts if any metric column
# moves. No metric reads either column, and the headline numbers are
# bit-identical after the fill: mechanism consistency 0.6930 (39.5/57),
# all-row structural agreement 89/125.
#
# Nothing detected this gap: no gate reads these two columns. It surfaced only
# when building the per-variant table reviewers asked for.
#
# Previous pin (v7.7, axis_signature propagation):
#   85ed9f33d182d5c3c338106968d8076ab79883b21f3b930c935dc183271e8c7c
#
# --- v7.7 rationale, retained ---
#
# What authorised the move: the v7.6 ledger correction updated
# expected_mech_class on six variants but never propagated to axis_signature,
# the derived direction-explicit restatement of the same information that
# figures/src/figure3_axis_competency.py keys its class panel on. That panel
# therefore plotted a partition its own canonical contradicted.
# scripts/apply_axis_signature_v77.py repairs only rows where axis_signature
# CONTRADICTS expected_mech_class (exactly those six; --check passes on all 61),
# leaving the fourteen pre-existing drift rows from v7.2-v7.6 untouched. Headline
# metrics are unchanged by the repair: mechanism consistency 0.6930, all-row
# structural agreement 89/125. The invariant is now enforced by assertion in the
# consuming figure rather than asserted in a comment.
#
#
# v7.9 AUTHORISED RE-PIN. scripts/apply_ledger_corrections_v79.py reversed three
# binding tokens (msh2_msh6 C697F, kras_craf G12D, kras_craf G12V) from destab
# to neutral. Those three were the only rows in the ledger whose expected_token
# contradicted its own recorded evidence_basis, which all three state as intact
# binding; they were introduced by one v7.6 review batch (units D09, D18) that
# changed the tokens without changing the bases. The contradiction is now
# enforced by scripts/verify_ledger_token_basis.py rather than left to audit.
# Headline metrics DO move and the manuscript moves with them: mechanism
# consistency 0.6930 -> 0.7193, primary structural agreement 89/124 -> 92/124.
# This pin is updated deliberately, not to silence a failure -- the mismatch it
# raised was correct and is the only automatic guard on the canonical changing.
#
# Previous pins:
#   v7.8  fb80b9849d8bdee3ae9b511abf2e6da9656071208eacff5be08e23366ce2d614
#   v7.6  e4d657dee2625580bd41da05d9251fb69a224ddefdff6286f82a236511465d28
#   v7.5  88cee917d00ea6705e851b59b7551ef8211052011768a732462ee59ef45031bb
# Re-pinned in v3.0-methods. The only change to the table was the removal of 96
# literal "N/A" strings from the ungraded mech_consistency / nbhd_mech_consistency
# cells of 13 variants. v8.0 wrote them because grade_mechanism_consistency()
# returns "N/A" as its ungraded sentinel, but "N/A" is in pandas' default
# missing-value list and nothing in this repository passes keep_default_na or
# na_rep, so the string was read back as NaN and written out as empty -- it could
# not survive a round-trip, which broke the byte-level idempotency contract that
# verification/test_update_canonical_isds_v1.py asserts and left remote CI red for
# 20 consecutive runs. No value changed: every grading filter selects on
# {consistent, partial, inconsistent}, so each consumer already saw these cells as
# missing. Verified byte-exact before re-pinning:
#   old_bytes.replace(b"N/A", b"") == new_bytes  ->  True   (delta 288 = 96 x 3)
# Previous pin: d3224c4146c2cfa565ea231a42b3b0c49e566258f0e8d18a3c20c88cbd6498ec
# Re-pinned at v11. Three changes, each by its own committed script and each
# verified column by column against the previous table (no other column moved):
#   AlphaMissense  2 columns, 44 cells   scripts/apply_alphamissense_release.py
#                  (every score from the checksummed release; adds VWF R1334Q
#                  and A1381T; corrects MLH1 V384D, which held V384E's value)
#   phenotype      1 column, 8 cells     scripts/apply_clinical_label_rule_v11.py
#                  (clinical labels follow the Franklin classification)
#   grades        14 columns, 98 cells   scripts/apply_rubric_table3_v11.py
#                  (the grader implements Table 3 as published)
#   axis_signature 1 column, 3 cells     scripts/apply_axis_signature_v77.py
#                  (MLH1 H718Y, KRAS G12D and G12V had kept the signature they
#                  carried before their v8.0 reclassification; pre-existing, found
#                  when the v11 work wired this check into CI)
# Previous pin: 77ba5c3b4722117ae98c06a3b1aa9e4e3e81a4a4923256519366e6798c8c27d2
#
# Re-pinned again at v11 for evidence resolution, by
# scripts/apply_evidence_resolution_v11.py: one new column,
# assembled_expectation_scope ("either_axis" for BRCA1 V11G, MLH1 L749P and
# Q542L, SMAD4 D351H, R361C and I500V), and 56 grade-family cells in the
# primary and neighbourhood pipelines, all on V11G, L749P, Q542L and D351H. No
# other cell moved; the 22 grade changes are listed in
# docs/audit/COMAVI_v11_evidence_resolution.csv. No commitment was added or
# removed, so COMMITTED_AXIS_COUNT is unchanged.
# Previous pin: ae31a4915df7d794ea0521bf0d9f964281bcd587c68811cfdcbae39edfac131d
#
# And once more for ClinVar expert-panel precedence in the clinical-label rule
# (scripts/apply_clinical_label_rule_v11.py, records in
# data/analysis_inputs/clinvar/COMAVI_clinvar_records.csv): one cell, PMS2
# G857A phenotype vus -> benign (ClinVar expert panel, VCV000036691), restoring
# its v10.1 label. No other cell moved.
# Previous pin: ccbddd74114e30d28ed36e21d54e72f5fd01ca30437c70c94b6803a4c8352d27
#
# And for joint scoring of the six complex-amount expectations in direction
# agreement (scripts/apply_evidence_resolution_v11.py, step 4): 67 cells in the
# structural_agreement_* and directional_agreement_* families, on BRCA1 V11G,
# MLH1 L749P and Q542L, SMAD4 D351H and I500V, listed in
# docs/audit/COMAVI_v11_evidence_resolution_agreement.csv. No other cell moved.
# Graded four-output agreement at 2.5 kcal/mol 86/123 -> 89/125.
# Previous pin: 319a3cc9f5a73a8a208cc0c4663d76224138f4c4aab0592c6fe774eeb8953508
#
# Column order only: assembled_expectation_scope moved from the end of the
# table to immediately after expected_topology, so the canonical updater (which
# re-appends its ISDS columns at the end) reproduces the table byte for byte
# (verification/test_update_canonical_isds_v1.py). Every value is unchanged.
# Previous pin: 24d21ecedb767be263c944abb7abc3944accf238d5c16ff372bb1c5fb81866a4
# v14.1 (v1.1.2, ADR 0025 Addendum) authorised re-pin: troponin_ic R145G binding
# withdrawn (Lindhout 2003 erratum doi:10.1021/bi0251788) and pi3k N564D reverted
# to neutral on binding and fold_complex (n = 53 graded: 29 D / 24 ND; 96 committed
# axes). All FoldX energies, tiers, and ISDS-v1 scores are strictly unchanged.
# Previous pin (v14.0 / v1.1.0-v1.1.1):
#   1499dc9beef59b8b5285497e6749e9fca3731890e5a40f0cee0945a7f1449295
# v14.2 (v1.2.0, ADR 0026) authorised re-pin: FoldX 5.1 RepairPDB completion on
# the 5 previously timed-out AF3 structures (fold_pik3ca_model_0, pi3k, mlh1_pms2,
# cam_cav12, msh2_msh6) and uniform matched-WT AnalyseComplex binding energies
# across all 13 complexes. Evidence ledger (96 rows, n = 53) and MIT ML energies
# are strictly unchanged.
# Previous pin (v14.1 / v1.1.2-v1.1.3):
#   496a5c6054bfae95b21784bfb2ce43e137b75c9457eb2ac5771760e16beb83a6
CANONICAL_SHA256 = "49e8dd8e6d40faf8952667e816f1cef351d921290669c0bf8fb3bfaa49802f95"

# Committed-axis count: 96 in v14.1 (K618E, R145G, R145Q withdrawn; N564D fold_complex restored).
COMMITTED_AXIS_COUNT = 96

AXES = {
    "monomer": "expected_ddg_monomer",
    "fold_complex": "expected_ddg_fold_complex",
    "binding": "expected_ddg_binding",
}
COMMITTED = {"destab", "neutral", "stab"}
EVIDENCE_TYPES = {
    "E1_quantitative_energetic",
    "E2_quantitative_functional",
    "E3_qualitative_experimental",
    "E4_population_frequency",
    "E5_inferred_no_axis_assay",
}
DIRECTNESS = {"direct", "coupled", "off_axis", "inferred"}
REQUIRED_LEDGER_COLUMNS = {
    "system",
    "variant",
    "axis",
    "expected_token",
    "evidence_type",
    "evidence_directness",
    "evidence_basis",
    "evidence_citation",
    # v11 evidence resolution: the assay, for binding expectations measured as an
    # amount of complex (scripts/apply_evidence_resolution_v11.py).
    "complex_amount_assay",
}
EXPECTED_A636P = {
    ("msh2_msh6", "A636P", "monomer"): {
        "expected_token": "neutral",
        "evidence_type": "E3_qualitative_experimental",
        "evidence_directness": "direct",
        "evidence_basis": (
            "MSH2 expression/stability preserved; ATPase mismatch "
            "binding/release defect"
        ),
        "evidence_citation": (
            "Ollila et al. 2008 Hum Mutat 29:1355 "
            "(doi:10.1002/humu.20893; PMID 18951462); "
            "Ollila et al. 2006 Gastroenterology 131:1408 "
            "(doi:10.1053/j.gastro.2006.08.044; PMID 17101317)"
        ),
    },
    ("msh2_msh6", "A636P", "fold_complex"): {
        "expected_token": "neutral",
        "evidence_type": "E3_qualitative_experimental",
        "evidence_directness": "direct",
        "evidence_basis": (
            "MSH2-MSH6 interaction intact; ATPase mismatch binding/release defect"
        ),
        "evidence_citation": (
            "Ollila et al. 2008 Hum Mutat 29:1355 "
            "(doi:10.1002/humu.20893; PMID 18951462); "
            "Ollila et al. 2006 Gastroenterology 131:1408 "
            "(doi:10.1053/j.gastro.2006.08.044; PMID 17101317)"
        ),
    },
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def read_csv(path: Path) -> tuple[list[str], list[dict[str, str]]]:
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        return list(reader.fieldnames or []), list(reader)


def canonical_commitments(
    rows: Iterable[dict[str, str]],
) -> dict[tuple[str, str, str], str]:
    commitments: dict[tuple[str, str, str], str] = {}
    seen_variants: set[tuple[str, str]] = set()
    for row in rows:
        variant_key = (row["system"].strip(), row["variant"].strip())
        if variant_key in seen_variants:
            raise ValueError(f"duplicate canonical variant key: {variant_key}")
        seen_variants.add(variant_key)
        for axis, column in AXES.items():
            token = row.get(column, "").strip().lower()
            if token in COMMITTED:
                commitments[(variant_key[0], variant_key[1], axis)] = token
    return commitments


def ledger_map(
    rows: Iterable[dict[str, str]],
) -> dict[tuple[str, str, str], dict[str, str]]:
    ledger: dict[tuple[str, str, str], dict[str, str]] = {}
    for source_row in rows:
        row = {key: (value or "").strip() for key, value in source_row.items()}
        key = (row["system"], row["variant"], row["axis"])
        if key in ledger:
            raise ValueError(f"duplicate ledger key: {key}")
        ledger[key] = row
    return ledger


def expected_summary(
    ledger: dict[tuple[str, str, str], dict[str, str]],
) -> dict[str, object]:
    by_type = Counter(row["evidence_type"] for row in ledger.values())
    by_directness = Counter(
        row["evidence_directness"] for row in ledger.values()
    )
    by_axis = Counter(key[2] for key in ledger)
    type_by_axis = {
        axis: dict(
            Counter(
                row["evidence_type"]
                for key, row in ledger.items()
                if key[2] == axis
            )
        )
        for axis in AXES
    }
    count = len(ledger)
    energetic = by_type["E1_quantitative_energetic"]
    quantitative = energetic + by_type["E2_quantitative_functional"]
    return {
        "n_committed_axes": count,
        "n_variants": len({(key[0], key[1]) for key in ledger}),
        "n_systems": len({key[0] for key in ledger}),
        "by_evidence_type": dict(by_type),
        "by_directness": dict(by_directness),
        "by_axis": dict(by_axis),
        "n_energetic_direct": sum(
            1
            for row in ledger.values()
            if row["evidence_type"] == "E1_quantitative_energetic"
            and row["evidence_directness"] == "direct"
        ),
        "frac_energetic": round(energetic / count, 4),
        "frac_quantitative": round(quantitative / count, 4),
        "frac_direct": round(by_directness["direct"] / count, 4),
        "frac_inferred": round(
            by_type["E5_inferred_no_axis_assay"] / count, 4
        ),
        "type_by_axis": type_by_axis,
    }


def verify(canonical: Path, ledger: Path, summary: Path) -> list[str]:
    failures: list[str] = []

    observed_hash = sha256(canonical)
    if observed_hash != CANONICAL_SHA256:
        failures.append(
            f"canonical SHA-256 mismatch: {observed_hash} != {CANONICAL_SHA256}"
        )

    canonical_fields, canonical_rows = read_csv(canonical)
    missing_canonical = {"system", "variant", *AXES.values()} - set(
        canonical_fields
    )
    if missing_canonical:
        failures.append(f"canonical missing columns: {sorted(missing_canonical)}")
        return failures

    ledger_fields, ledger_rows = read_csv(ledger)
    missing_ledger = REQUIRED_LEDGER_COLUMNS - set(ledger_fields)
    if missing_ledger:
        failures.append(f"ledger missing columns: {sorted(missing_ledger)}")
        return failures

    try:
        canonical_map = canonical_commitments(canonical_rows)
    except ValueError as error:
        failures.append(str(error))
        canonical_map = None

    try:
        evidence_map = ledger_map(ledger_rows)
    except ValueError as error:
        failures.append(str(error))
        evidence_map = None

    if canonical_map is not None:
        if len(canonical_map) != COMMITTED_AXIS_COUNT:
            failures.append(
                f"canonical committed-axis count {len(canonical_map)} "
                f"!= {COMMITTED_AXIS_COUNT}"
            )

    if evidence_map is not None:
        if len(evidence_map) != COMMITTED_AXIS_COUNT:
            failures.append(
                f"ledger record count {len(evidence_map)} != {COMMITTED_AXIS_COUNT}"
            )

        for key, row in sorted(evidence_map.items()):
            if row["expected_token"] not in COMMITTED:
                failures.append(
                    f"invalid expected_token for {key}: {row['expected_token']!r}"
                )
            if row["evidence_type"] not in EVIDENCE_TYPES:
                failures.append(
                    f"invalid evidence_type for {key}: {row['evidence_type']!r}"
                )
            if row["evidence_directness"] not in DIRECTNESS:
                failures.append(
                    f"invalid evidence_directness for {key}: "
                    f"{row['evidence_directness']!r}"
                )
            for column in ("evidence_basis", "evidence_citation"):
                if not row[column]:
                    failures.append(f"blank {column} for {key}")

        for key, expected in EXPECTED_A636P.items():
            row = evidence_map.get(key)
            if row is None:
                failures.append(f"missing frozen A636P reconciliation row: {key}")
                continue
            for field, expected_value in expected.items():
                if row.get(field) != expected_value:
                    failures.append(
                        f"A636P {key[2]} {field} mismatch: "
                        f"{row.get(field)!r} != {expected_value!r}"
                    )

        if summary.exists():
            try:
                observed_summary = json.loads(summary.read_text(encoding="utf-8"))
            except (OSError, json.JSONDecodeError) as error:
                failures.append(f"summary is not valid JSON: {error}")
            else:
                if not isinstance(observed_summary, dict):
                    failures.append("summary root must be a JSON object")
                else:
                    for key, expected_value in expected_summary(
                        evidence_map
                    ).items():
                        if observed_summary.get(key) != expected_value:
                            failures.append(
                                f"summary field {key!r} mismatch: "
                                f"observed={observed_summary.get(key)!r}, "
                                f"expected={expected_value!r}"
                            )
        else:
            failures.append(f"summary file missing: {summary}")

    if canonical_map is not None and evidence_map is not None:
        missing = sorted(set(canonical_map) - set(evidence_map))
        extra = sorted(set(evidence_map) - set(canonical_map))
        if missing:
            failures.append(f"ledger missing {len(missing)} key(s): {missing}")
        if extra:
            failures.append(f"ledger has {len(extra)} extra key(s): {extra}")
        for key in sorted(set(canonical_map) & set(evidence_map)):
            observed_token = evidence_map[key]["expected_token"]
            if observed_token != canonical_map[key]:
                failures.append(
                    f"expected-token mismatch for {key}: "
                    f"ledger={observed_token!r}, canonical={canonical_map[key]!r}"
                )

    return failures


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--canonical", type=Path, default=DEFAULT_CANONICAL)
    parser.add_argument("--ledger", type=Path, default=DEFAULT_LEDGER)
    parser.add_argument("--summary", type=Path, default=DEFAULT_SUMMARY)
    args = parser.parse_args()

    failures = verify(args.canonical, args.ledger, args.summary)
    if failures:
        for failure in failures:
            print(f"FAIL: {failure}")
        raise SystemExit(1)

    _, ledger_rows = read_csv(args.ledger)
    counts = Counter(row["axis"] for row in ledger_rows)
    print(
        "PASS evidence ledger synchronization/completeness: "
        f"{len(ledger_rows)}/{COMMITTED_AXIS_COUNT} canonical commitments; "
        f"monomer={counts['monomer']}, "
        f"fold_complex={counts['fold_complex']}, "
        f"binding={counts['binding']}; "
        f"canonical_sha256={CANONICAL_SHA256}; "
        "scientific_adjudication=no"
    )


if __name__ == "__main__":
    main()
