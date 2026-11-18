#!/usr/bin/env python3
"""Metadata-only FoldX mock used by the v8 CI smoke test."""

from __future__ import annotations

import sys

COMMANDS = (
    "RepairPDB",
    "BuildModel",
    "Stability",
    "AnalyseComplex",
    "DNAContact",
)

arguments = sys.argv[1:]
if arguments == ["--version"]:
    print("FoldX 5.1")
    raise SystemExit(0)
if "--help" in arguments and not any(
    item.startswith("--command=") for item in arguments
):
    print("FoldX 5.1")
    print("Choose your FoldX Command:")
    for command in COMMANDS:
        print(f"    {command}")
    for option in (
        "--complexWithDNA",
        "--complexWithRNA",
        "--rotabaseLocation",
        "--analyseComplexChains",
        "--numberOfRuns",
        "--dna-scan",
        "--rna-scan",
    ):
        print(option)
    raise SystemExit(0)
if "--help" in arguments:
    command = next(
        (
            item.split("=", 1)[1]
            for item in arguments
            if item.startswith("--command=")
        ),
        "unknown",
    )
    print(f"{command}:")
    raise SystemExit(0)
print("unexpected invocation", file=sys.stderr)
raise SystemExit(2)
