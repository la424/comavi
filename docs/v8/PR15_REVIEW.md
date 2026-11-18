# PR-15 review: local benchmark clearance and model-specific GPN-Star validation

## External checkpoint findings

The read-only audit of the authoritative local repository compared branch
`v7.7-finalize` at commit `7f60a4e93576591b16734ac8c9c61a7786e27c20`
with frozen release `v3.0.1-methods` at commit
`63c67fe33b6983d9e76b464a3ee12223dd98a9ff`.

It found:

```text
shared calculation engine changed: false
CHD/public execution surface changed: false
benchmark execution surface changed: false
benchmark analysis/results changed: true
working tree dirty: false
```

The benchmark restructuring is therefore cleared as benchmark-analysis,
reporting, figure, evidence, and submission work. It does not directly alter
the v7 FoldX/ISDS path used by CHD or public execution.

## GPN-Star root cause

The previous sentinel paired a vertebrate example allele with the mammalian
score set. The official immutable release manifest gives these chr21 minima:

```text
vertebrate: 5,010,065
mammalian:  5,010,129
primate:    5,010,129
```

PR-15 replaces the global sentinel with model-specific contracts and restores
Polars 2.x eligibility behind the same fail-closed live validation.

The operator-facing check is:

```bash
comavi doctor --live-gpn-star --json
```

It validates vertebrate, mammalian, and primate remote reads independently and
returns a nonzero exit status if any model contract fails.

## Scientific boundary

This correction establishes provider transport and exact score retrieval. It
does not convert GPN-Star into a clinical classifier, alter ISDS-v1, or combine
scores across evolutionary models.
