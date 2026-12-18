#!/usr/bin/env python3
"""Fail CI when an evidence-ledger row cites a source that cannot be resolved.

The ledger is COMAVI's ground truth. A row whose citation does not resolve to a
real, correct source is a row a reviewer cannot check, so this gate treats
provenance as an invariant rather than a one-time cleanup.

Usage
-----
    python3 check_citation_provenance.py --check
    python3 check_citation_provenance.py --check --allow unresolvable
    python3 check_citation_provenance.py --report

Exit status
-----------
    0  every ledger row joins the registry and carries an accepted verdict
    1  at least one row fails the gate
    2  the registry and the ledger disagree about which citations exist

Design notes
------------
* Nothing is transcribed. The per-row verdicts are produced by joining the
  ledger against the registry on the exact citation string; no row list and no
  count is hard-coded here. Change the ledger and the counts move by themselves.
* The join is asserted to be total in both directions. A citation added to the
  ledger without a registry entry is an error (exit 2), not a silent pass --
  that is the failure mode this gate exists to prevent.
* `database` is accepted by default but reported, because gnomAD/ClinVar/InSiGHT
  rows are reproducible only with an accession, a release version and an access
  date. Tighten with --deny database once those are recorded.
"""

from __future__ import annotations

import argparse
import collections
import csv
import pathlib
import sys

REPO = pathlib.Path(__file__).resolve().parents[1]
LEDGER = REPO / "reference_outputs" / "COMAVI_evidence_ledger.csv"
REGISTRY = REPO / "reference_outputs" / "citation_registry.csv"

# Verdicts that may stand in a released ledger.
ACCEPTED = {"matches", "database"}

# Verdicts that block a release. The note column says what to do about each.
BLOCKING = {
    "wrong_identifier": "identifier resolves to a different paper",
    "unresolvable": "no registry match for the citation as written",
    "claim_not_in_source": "source does not contain the cited variant or measurement",
}

KEY = ("system", "variant", "axis")


def load(ledger: pathlib.Path, registry: pathlib.Path):
    rows = list(csv.DictReader(ledger.open()))
    reg = {r["evidence_citation"].strip(): r for r in csv.DictReader(registry.open())}
    return rows, reg


def check_join(rows, reg) -> list[str]:
    """Both directions must be total; a one-sided join hides exactly what we are looking for."""
    problems = []
    in_ledger = {r["evidence_citation"].strip() for r in rows}
    for c in sorted(in_ledger - set(reg)):
        problems.append(f"ledger citation absent from registry: {c!r}")
    for c in sorted(set(reg) - in_ledger):
        problems.append(f"registry citation absent from ledger: {c!r}")

    seen = collections.Counter(tuple(r[k] for k in KEY) for r in rows)
    for k, n in seen.items():
        if n != 1:
            problems.append(f"ledger key {k} appears {n} times; expected exactly 1")
    return problems


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--check", action="store_true", help="exit non-zero on any blocking verdict")
    p.add_argument("--report", action="store_true", help="print the tally and exit 0")
    p.add_argument("--allow", action="append", default=[], metavar="VERDICT",
                   help="treat VERDICT as acceptable (repeatable)")
    p.add_argument("--deny", action="append", default=[], metavar="VERDICT",
                   help="treat VERDICT as blocking (repeatable)")
    p.add_argument("--ledger", type=pathlib.Path, default=LEDGER)
    p.add_argument("--registry", type=pathlib.Path, default=REGISTRY)
    args = p.parse_args(argv)

    if not args.check and not args.report:
        p.error("give --check or --report")

    for path in (args.ledger, args.registry):
        if not path.exists():
            print(f"FATAL: missing {path}", file=sys.stderr)
            return 2

    rows, reg = load(args.ledger, args.registry)

    problems = check_join(rows, reg)
    if problems:
        print("FATAL: ledger and registry disagree", file=sys.stderr)
        for m in problems:
            print(f"  {m}", file=sys.stderr)
        return 2

    accepted = (ACCEPTED | set(args.allow)) - set(args.deny)

    tally = collections.Counter()
    failures = []
    for r in rows:
        v = reg[r["evidence_citation"].strip()]
        verdict = v["verdict"].strip()
        tally[verdict] += 1
        if verdict not in accepted:
            failures.append((tuple(r[k] for k in KEY), verdict,
                             v["note"].strip(), r["evidence_citation"].strip()))

    width = max((len(k) for k in tally), default=0)
    print(f"ledger rows: {len(rows)}   distinct citations: {len(reg)}")
    for verdict, n in sorted(tally.items(), key=lambda t: -t[1]):
        mark = "ok  " if verdict in accepted else "FAIL"
        pct = 100.0 * n / len(rows)
        print(f"  [{mark}] {verdict:<{width}}  {n:3d} rows ({pct:4.1f}%)"
              f"{'  -- ' + BLOCKING[verdict] if verdict in BLOCKING else ''}")

    if args.report:
        return 0

    if not failures:
        print("\nPASS: every row cites a resolvable source.")
        return 0

    print(f"\nFAIL: {len(failures)} of {len(rows)} rows cite a source that does not resolve.\n")
    by_cite = collections.defaultdict(list)
    for key, verdict, note, cite in failures:
        by_cite[(cite, verdict, note)].append(key)
    for (cite, verdict, note), keys in sorted(by_cite.items(), key=lambda t: -len(t[1])):
        print(f"  {verdict}  ({len(keys)} row{'s' if len(keys) != 1 else ''})")
        print(f"    citation: {cite}")
        if note:
            print(f"    finding : {note}")
        print(f"    rows    : {', '.join('/'.join(k) for k in sorted(keys))}")
        print()
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
