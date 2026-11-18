# PR-11 review record: real FoldX DNAContact parsing and geometry cross-check

## Scope

PR-11 consumes the externally captured FoldX 5.1 `DNAContact` run on the pinned
6LTJ ATPase-nucleosome view. It adds strict output parsing, reversible residue
mapping, prepared-versus-repaired sensitivity, independent geometry
comparison, and an atomic review bundle.

No DNA binding energy, mutant DNA effect, or ISDS-v1 change is introduced.

## Captured runtime

The capture used the already attested FoldX 5.1 executable with SHA-256:

```text
f8bf39841cba549a76c4ebc0b772c8aa32ea0693a557f9dd29ac26bd65796c50
```

Both raw-coordinate and repaired-coordinate `DNAContact` commands returned zero
and emitted the FoldX success marker. The repaired input is byte-identical to
the captured `RepairPDB` output.

## Real 6LTJ findings

### All-protein and DNA membership

| State | Scope | FoldX residues | Geometry residues | Supported FoldX residues | Geometry coverage |
|---|---|---:|---:|---:|---:|
| prepared | all protein | 99 | 119 | 99 | 0.8319 |
| repaired | all protein | 104 | 117 | 104 | 0.8889 |
| prepared | DNA | 60 | 70 | 60 | 0.8571 |
| repaired | DNA | 63 | 69 | 63 | 0.9130 |

Every FoldX all-contact residue is contained in the independent 4 A heavy-atom
set for this capture.

### Target SMARCA4 membership

| State | FoldX target residues | Geometry target residues | Supported | Geometry coverage |
|---|---:|---:|---:|---:|
| prepared | 2 | 6 | 2 | 0.3333 |
| repaired | 3 | 4 | 3 | 0.7500 |

Prepared FoldX target residues are M1040 and M1105. Repaired FoldX target
residues are K502, R842, and M1105. Their Jaccard similarity is 0.25, so the
result status is `review_required`.

### Required BAF variants

| Residue | Prepared minimum distance | Repaired minimum distance | FoldX contact in either state |
|---|---:|---:|---|
| SMARCA4 A826 | 23.9489 A | 23.9489 A | no |
| SMARCA4 T859 | 11.2121 A | 11.2121 A | no |
| SMARCA4 T894 | 13.0889 A | 13.1299 A | no |

The capture therefore supports the prior conclusion that these three variants
are not direct DNA-contact substitutions in the 6LTJ state.

## RepairPDB sensitivity

`RepairPDB` retained all 15,034 original heavy atoms after normalized DNA atom
naming and added nine protein terminal oxygens. Same-frame RMS displacement was
1.2862 A for all protein atoms, 1.6017 A for target SMARCA4 atoms, and 0.1041 A
for DNA atoms. The target membership change is retained as a scientific caution
rather than hidden as preprocessing.

## Acceptance

`DNAContact` is accepted as `FoldX-DNAContact-membership-v1`, an auxiliary
qualitative evidence surface. It is not accepted as pairwise contact evidence,
a distance source, a binding-energy axis, or a mutation-effect score.

The next external gate is a capture-only `AnalyseComplex` run with
`complexWithDNA=true`, followed by parser and interpretation validation before
any mutant comparison is attempted.
