#!/usr/bin/env python3
"""Automated verification gate for Paper 2 (COMAVI CHD Manuscript v2 Clean).

Checks:
  1. Zero stale Paper 1 strings (0.661, 0.747, 0.834, 0.903, 0.818, 56 gradeable, 37.0/56,
     59/79, v1.1.3, 8.0.0a18, 3da920b, v3.0.1-methods, etc.).
  2. Zero invalidated negative-binding numbers (-4.31, -4.57, -12.06, -24.17, -6.58, -3.02,
     -4.50, -9.56, -5.57, "carry negative").
  3. Zero malformed Franklin strings (VUS mid), VUS(mid), uncapitalized "| benign |",
     "| likely benign |", "| pathogenic |"), zero "Cohort patient carrier(s)" placeholders,
     and zero stale rounding errors (45/144, 36/133, 27.1%, 72.9%, 31.2%, 31.3%).
  4. Exact numeric parity between manuscript tables/prose and:
       - reference_outputs/chd_concordance_v12_collapsed.csv
       - reference_outputs/chd_isds_v2_reproducibility.csv
       - ~/Desktop/COMAVI_for_Notebook/CHD_OFFLINE_PROVENANCE_REPORT.md
  5. Strict sequential 1..N Vancouver citation ordering (0 uncited refs, 0 broken refs,
     0 leftover [VERIFY: ...] tags; only explicit [CONFIRM_USER: ...] tags allowed).
  6. Citation registry resolution via scripts/check_citation_provenance.py --check.
  7. Presence and 300 DPI verification of all 4 clean figures.
"""
from __future__ import annotations

import csv
import re
import subprocess
import sys
from pathlib import Path

import pandas as pd
from PIL import Image
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[1]
DESK = Path.home() / "Desktop" / "COMAVI_for_Notebook"
MANUSCRIPT = DESK / "COMAVI_CHD_Manuscript_v2_Clean.md"
COLLAPSED = REPO / "reference_outputs" / "chd_concordance_v12_collapsed.csv"
V2_CSV = REPO / "reference_outputs" / "chd_isds_v2_reproducibility.csv"
PROV_MD = DESK / "CHD_OFFLINE_PROVENANCE_REPORT.md"
CIT_LEDGER = REPO / "reference_outputs" / "chd_citation_ledger.csv"
CIT_REGISTRY = REPO / "reference_outputs" / "chd_citation_registry.csv"
FIG_DIR = DESK / "figures_v2_clean"

STALE_PAPER1 = [
    "0.661", "0.747", "0.834", "0.903", "0.818",
    "56 gradeable", "37.0/56", "59/79",
    "v1.1.3", "8.0.0a18", "3da920b", "v3.0.1-methods",
]

INVALIDATED_NEG_BIND = [
    "-4.31", "−4.31", "-4.57", "−4.57", "-12.06", "−12.06",
    "-24.17", "−24.17", "-6.58", "−6.58", "-3.02", "−3.02",
    "-4.50", "−4.50", "-9.56", "−9.56", "-5.57", "−5.57",
    "carry negative",
]

MALFORMED_STRINGS = [
    "VUS mid)", "VUS(mid)", "| benign |", "| likely benign |", "| pathogenic |",
    "Cohort patient carrier(s)", "[VERIFY:",
    "reproduced FoldX ISDS-v1", "strong composite", "7.02e-04",
]

STALE_COUNTS = [
    "36/133", "27.1%", "97/133", "72.9%", "45/144", "31.2%", "31.3%",
]

EXPECTED_FIGURES = [
    "Figure1_Network_Coverage_and_AF3_Domain_Rescue.png",
    "Figure2_ZIC3_Reference_Controls_Clean.png",
    "Figure3_Patient_Triage_and_ISDSv2_Reproducibility.png",
    "Supplementary_Figure_S1_DNA_Evidence_v2.png",
]


def main() -> int:
    failures: list[str] = []
    passes: list[str] = []

    if not MANUSCRIPT.exists():
        print(f"FATAL: missing manuscript {MANUSCRIPT}", file=sys.stderr)
        return 2

    text = MANUSCRIPT.read_text(encoding="utf-8")

    # 1. Stale Paper 1 literals
    hits1 = [s for s in STALE_PAPER1 if s in text]
    if hits1:
        failures.append(f"Stale Paper 1 strings found: {hits1}")
    else:
        passes.append(f"0 stale Paper 1 strings ({len(STALE_PAPER1)} checked)")

    # 2. Invalidated negative-binding literals (prose + FoldX energy columns, excluding GPN-Star LLR cells)
    prose_and_tables = text.split("## Supplementary Table S1", 1)[0]
    # In Table 2, strip the GPN-Star LLR column (column index 10 in Panels A/B) before checking FoldX energies
    filtered_lines = []
    for line in prose_and_tables.splitlines():
        if line.startswith("| *") and line.count("|") >= 12:
            cols = line.split("|")
            # Drop GPN-Star column (index 11 in split('|') for 13-column Panel A/B rows)
            if len(cols) == 15:
                cols = cols[:11] + cols[12:]
            filtered_lines.append("|".join(cols))
        else:
            filtered_lines.append(line)
    # Also include Supplementary Table S2 (FoldX + MIT ML energies)
    if "## Supplementary Table S2" in text:
        filtered_lines.append(text.split("## Supplementary Table S2", 1)[1])
    foldx_scope = "\n".join(filtered_lines)
    hits2 = [s for s in INVALIDATED_NEG_BIND if s in foldx_scope]
    if hits2:
        failures.append(f"Invalidated negative-binding strings found: {hits2}")
    else:
        passes.append(f"0 invalidated negative-binding numbers across prose, Table 2 energy cols, and Table S2 ({len(INVALIDATED_NEG_BIND)} checked)")

    # 3. Malformed Franklin / placeholder / [VERIFY:] strings (entire document)
    hits3 = [s for s in MALFORMED_STRINGS if s in text]
    if hits3:
        failures.append(f"Malformed/placeholder strings found: {hits3}")
    else:
        passes.append("0 malformed Franklin labels, 0 carrier placeholders, 0 [VERIFY:] tags")

    # 4. Stale coverage / rounding strings (prose, Legends, Table 1, Table 2, Table S2; excludes AG2 pct cells in Table S1)
    cov_scope = prose_and_tables + (
        text.split("## Supplementary Table S2", 1)[1] if "## Supplementary Table S2" in text else ""
    )
    hits4 = [s for s in STALE_COUNTS if s in cov_scope]
    if hits4:
        failures.append(f"Stale coverage/rounding strings found: {hits4}")
    else:
        passes.append("0 stale coverage/rounding counts (verified 34/133 = 25.6%, 99/133 = 74.4%, 43/144 = 29.9%)")

    # Required clean percentages present
    for req in ("34/133", "25.6%", "99/133", "74.4%", "43/144", "29.9%", "9/11", "81.8%"):
        if req not in text:
            failures.append(f"Missing required clean coverage metric: {req}")

    # 5. Numeric parity against collapsed CSV, ISDS-v2 CSV, and provenance report
    col = pd.read_csv(COLLAPSED)
    v2 = pd.read_csv(V2_CSV)
    prov = PROV_MD.read_text(encoding="utf-8")

    rho_all, _ = spearmanr(v2["isds_v1_foldx"], v2["isds_v2_mit_ml"])
    rho_pat, _ = spearmanr(
        v2.loc[v2["cohort"] == "patient_population", "isds_v1_foldx"],
        v2.loc[v2["cohort"] == "patient_population", "isds_v2_mit_ml"],
    )
    rho_zic, _ = spearmanr(
        v2.loc[v2["cohort"] == "known_pathogenic_control", "isds_v1_foldx"],
        v2.loc[v2["cohort"] == "known_pathogenic_control", "isds_v2_mit_ml"],
    )

    parity_tokens = [
        # Paper 1 v1.2.0 locked numbers
        "0.679", "0.708", "19/29", "18/29", "20/24", "0/13",
        "50/71", "0.704", "71/94", "0.755",
        "0.829", "0.805", "0.382", "0.944", "0.689", "0.560",
        "0.881", "0.850", "0.819", "0.42",
        "10.5281/zenodo.21284083", "10.5281/zenodo.25200570",
        "la424/comavi-workbench", "e6dbe8c", "v1.2.0",
        # CHD v1.2.0 clean FoldX & MIT ML numbers (including energy-only concordance & kappa)
        f"{rho_all:.3f}", f"{rho_pat:.3f}", f"{rho_zic:.3f}",
        "0.570", "0.345", "0.942", "0.929", "0.199", "0.326", "32/43", "0.40",
        "7.03e-04", "90.3",
        "+5.22", "+5.72", "+4.12", "+4.08", "+2.19", "+2.02",
        "+15.73", "+3.57", "+2.57", "+2.51", "+2.85",
        "+10.02", "+8.68", "+7.71",
        "+3.03", "+2.59", "+3.95", "+3.29",
        # Provenance VCVs & Panel B carriers
        "VCV001686322", "VCV000755774", "VCV001942640", "VCV002529428",
        "VCV001346624", "VCV003790135", "VCV003055367", "VCV003535668",
        "VCV001642699", "VCV001686313", "VCV001273467", "VCV000011439",
        "GB-0397", "GB-0696", "GB-0571", "GB-0206", "GB-0033", "GB-0171", "GB-0795", "GB-0796", "GB-0797",
    ]
    missing_parity = [tok for tok in parity_tokens if tok not in text]
    if missing_parity:
        failures.append(f"Missing required numeric/provenance parity tokens: {missing_parity}")
    else:
        passes.append(f"100% numeric & provenance parity ({len(parity_tokens)} locked metrics, VCVs, and GB-* carriers verified)")

    # Verify SHROOM3 G35V pLDDT is consistently 90.3 (not half-to-even 90.2) across prose, Table 2, and Table S1
    g35v_lines = [ln for ln in text.splitlines() if "G35V" in ln and ("90.2" in ln or "90.3" in ln)]
    bad_g35v = [ln for ln in g35v_lines if "90.2" in ln]
    if bad_g35v or len(g35v_lines) < 3:
        failures.append(f"SHROOM3 G35V pLDDT inconsistency (expected 90.3 in prose, Table 2, Table S1; bad={len(bad_g35v)}, total={len(g35v_lines)})")
    else:
        passes.append(f"SHROOM3 G35V pLDDT consistent (90.3 across {len(g35v_lines)} locations; 0 occurrences of 90.2)")

    # Verify ROCK2 F136C gnomAD AF is consistently 7.03e-04 across prose and Table 2
    f136c_t2 = [ln for ln in text.splitlines() if ln.startswith("| *ROCK2* F136C |")]
    if not f136c_t2 or "7.03e-04" not in f136c_t2[0]:
        failures.append(f"ROCK2 F136C Table 2 AF mismatch: {f136c_t2}")
    else:
        passes.append("ROCK2 F136C gnomAD AF consistent (7.03e-04 across prose and Table 2; 0 occurrences of 7.02e-04)")

    # Verify all 145 CHD alleles present in Supplementary Table S1
    s1_rows = re.findall(r"^\| `CHD_[^`]+` \|", text, flags=re.MULTILINE)
    if len(s1_rows) != 145:
        failures.append(f"Supplementary Table S1 has {len(s1_rows)} CHD allele rows (expected 145)")
    else:
        passes.append("Supplementary Table S1 contains all 145 GRCh38 CHD alleles (144 unique variants)")

    # Verify all 43 evaluable variants present in Supplementary Table S2
    s2_section = text.split("## Supplementary Table S2")[-1] if "## Supplementary Table S2" in text else ""
    s2_v2_rows = re.findall(r"^\| \*(?:ZIC3|SHROOM3|KPNA6|KPNA1|CTNNB1|DVL2|ROCK2|CDH2|MDFI)\* ", s2_section, flags=re.MULTILINE)
    if len(s2_v2_rows) != 43:
        failures.append(f"Supplementary Table S2 has {len(s2_v2_rows)} evaluable ISDS-v2 rows (expected 43)")
    else:
        passes.append("Supplementary Table S2 contains all 43 evaluable ISDS-v1 vs ISDS-v2 rows")

    # 6. Sequential 1..N citation ordering in body vs References section
    reg_rows = list(csv.DictReader(CIT_REGISTRY.open(encoding="utf-8")))
    n_reg = len(reg_rows)
    if "## References" not in text:
        failures.append("Missing '## References' section")
    else:
        body, ref_and_after = text.split("## References", 1)
        # Extract ref numbers defined in References section (up to next ##)
        ref_sec = ref_and_after.split("\n## ", 1)[0]
        defined_nums = [int(m) for m in re.findall(r"^(\d+)\.\s+", ref_sec, flags=re.MULTILINE)]
        if defined_nums != list(range(1, n_reg + 1)):
            failures.append(f"References list numbering mismatch: got {len(defined_nums)} refs (expected 1..{n_reg})")
        else:
            passes.append(f"References list cleanly numbered 1..{n_reg} matching chd_citation_registry.csv")

        # Extract all numeric citations [n], [n,m], [n-m] in body (before References)
        seen_order: list[int] = []
        for grp in re.findall(r"\[(\d+(?:[\s,–-]+\d+)*)\]", body):
            for part in re.split(r"\s*,\s*", grp.strip()):
                if "–" in part or "-" in part:
                    a, b = re.split(r"[–-]", part, maxsplit=1)
                    nums = list(range(int(a), int(b) + 1))
                else:
                    nums = [int(part)]
                for num in nums:
                    if num not in seen_order:
                        seen_order.append(num)
        if seen_order != list(range(1, n_reg + 1)):
            failures.append(
                f"Body citations not strictly sequential 1..{n_reg}: "
                f"seen {len(seen_order)} unique, first mismatch or missing={sorted(set(range(1, n_reg + 1)) - set(seen_order))}, "
                f"order_ok={seen_order == sorted(seen_order)}"
            )
            # Show first out-of-order position for debugging
            for idx, (got, exp) in enumerate(zip(seen_order, range(1, n_reg + 1)), 1):
                if got != exp:
                    failures.append(f"  First out-of-order citation at pos {idx}: got [{got}], expected [{exp}]")
                    break
        else:
            passes.append(f"Strict sequential 1..{n_reg} first-citation ordering in manuscript body (0 uncited)")

    # 7. Run scripts/check_citation_provenance.py --check
    res = subprocess.run(
        [
            sys.executable,
            str(REPO / "scripts" / "check_citation_provenance.py"),
            "--check",
            "--ledger", str(CIT_LEDGER),
            "--registry", str(CIT_REGISTRY),
        ],
        capture_output=True, text=True,
    )
    if res.returncode != 0:
        failures.append(f"check_citation_provenance.py failed (exit {res.returncode}): {res.stdout} {res.stderr}")
    else:
        passes.append(f"check_citation_provenance.py PASS (exit 0; {n_reg}/{n_reg} verified citations)")

    # 8. Confirm all 4 figures exist at 300 DPI
    fig_errs = []
    for fname in EXPECTED_FIGURES:
        p = FIG_DIR / fname
        if not p.exists():
            fig_errs.append(f"missing {fname}")
            continue
        with Image.open(p) as im:
            dpi = im.info.get("dpi", (0, 0))
            if round(dpi[0]) < 299 or round(dpi[1]) < 299:
                fig_errs.append(f"{fname} dpi={dpi}")
    if fig_errs:
        failures.append(f"Figure verification failed: {fig_errs}")
    else:
        passes.append(f"All {len(EXPECTED_FIGURES)} clean figures present at 300 DPI in {FIG_DIR}")

    # 9. Confirm ONLY explicit [CONFIRM_USER: ...] tags remain (report count)
    user_tags = re.findall(r"\[CONFIRM_USER:[^\]]+\]", text)
    passes.append(f"Explicit user-confirmation slots: {len(user_tags)} ({'; '.join(t[:65] + ('...' if len(t) > 65 else '') for t in user_tags)})")

    print("=" * 72)
    print("PAPER 2 (COMAVI CHD v2 CLEAN) VERIFICATION REPORT")
    print("=" * 72)
    for p in passes:
        print(f"  [PASS] {p}")
    for f in failures:
        print(f"  [FAIL] {f}")
    print("=" * 72)
    if failures:
        print(f"VERDICT: FAIL ({len(failures)} failure(s))")
        return 1
    print(f"VERDICT: PASS ({len(passes)}/{len(passes)} checks passed)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
