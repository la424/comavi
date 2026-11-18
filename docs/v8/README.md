# COMAVI v8 development package

COMAVI v8 is the active development line for the public and congenital-heart-
defect workflows. It is intentionally separate from the frozen COMAVI v7
implementation used to generate the published benchmark.

## Scientific boundary

- The benchmark implementation remains in `scripts/comavi_v7/`.
- The frozen release is `v3.0.1-methods` at commit prefix `63c67fe`.
- V8 code lives in `src/comavi/` and does not import v7.
- `ISDS-v1` remains the name of the established structural score specification.
- Protein-DNA analysis is developed separately as `DNA-axis-beta1` and must not
  be folded into ISDS-v1 without a dedicated validation record.

The path-based boundary is enforced by:

```bash
python scripts/verify_frozen_v7_boundary.py
```

## Current scope: PR-00 through PR-05

The active foundation now establishes:

1. An installable Python 3.11 package.
2. Machine-readable engine and schema identifiers.
3. Immutable, validated domain records for genomic, transcript, protein,
   structure, mapping, analysis-view, result, annotation, and provenance data.
4. Fail-closed invariants for explicit partner definitions and result statuses.
5. Legacy protein CSV, exact genomic CSV, VCF, and VCF.GZ ingestion.
6. Stable links among source rows, genomic alleles, transcript consequences,
   and protein consequences.
7. Atomic normalization bundles with structured issues and SHA-256 manifests.
8. A separate v8 continuous-integration workflow.
9. mmCIF and gzipped-mmCIF source inspection.
10. Biological-assembly inventory and explicit assembly selection.
11. First-class protein, DNA, RNA, hybrid, and nonpolymer components.
12. Repeated physical component identities and author/label chain retention.
13. Method-aware cryo-EM provenance and residue coordinate-completeness review.
14. Hashed structure-preflight bundles generated without FoldX.
15. Verified reloading of structure-preflight bundles.
16. Explicit component-to-reference assignments using user-supplied FASTA.
17. Unique-placement and sequence-alignment mapping without uniform offsets.
18. Per-observed-residue reference-identity checks and structured mismatches.
19. Hashed reference-mapping bundles generated without FoldX.
20. Bounded, non-scoring inspection of a user-supplied FoldX executable.
21. Executable and rotabase provenance by SHA-256 without copying licensed assets.
22. Explicit base-command, DNA-capability, and execution-readiness statuses.
23. Sanitized, hashed FoldX runtime bundles and a metadata-only CI mock.

No FoldX command, benchmark score, or published scientific claim changes in
these tranches.

## Install and test

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e .
python -m unittest discover -s tests/v8 -p 'test_*.py' -v
comavi --version
comavi schema-info
comavi normalize tests/v8/fixtures/legacy_variants.csv \
  --out /tmp/comavi-normalized-smoke
comavi structure inspect tests/v8/fixtures/minimal_cryo_em.cif \
  --out /tmp/comavi-structure-smoke
# Then use component IDs from components.csv with an explicit FASTA and
# component-reference assignment table:
comavi structure map /tmp/comavi-structure-smoke \
  --fasta references.fasta \
  --assignments component_references.csv \
  --out /tmp/comavi-reference-mapping
chmod +x tests/v8/fixtures/mock_foldx.py
comavi foldx inspect \
  --binary tests/v8/fixtures/mock_foldx.py \
  --rotabase tests/v8/fixtures/mock_rotabase.txt \
  --out /tmp/comavi-foldx-runtime
```

## Design principles

- **Fail closed.** Missing chains, residues, mappings, or biological partners
  produce structured non-evaluable results rather than fallback calculations.
- **Preserve identity.** Genomic alleles, transcript consequences, protein
  consequences, structure components, and structure residues remain distinct,
  linked records.
- **Represent component copies.** Repeated subunits are physical instances, not
  one gene-to-chain dictionary entry.
- **Use explicit analysis views.** Large assemblies are reduced only through a
  declared, reviewable view with named components and supported axes.
- **Keep evidence dimensional.** Structural, evolutionary, regulatory, and
  clinical evidence remain separate records rather than uncalibrated votes.
- **Retain provenance.** Files and executables are identified by cryptographic
  hashes; run manifests avoid storing unnecessary absolute local paths.

## Planned next tranche

The next implementation tranche converts a selected biological assembly and
reviewed mappings into deterministic analysis views:

- Parse and expand non-identity biological-assembly operators.
- Preserve source identifiers while assigning reversible FoldX chain IDs.
- Select explicit component, DNA/RNA, histone, ligand, and ion membership.
- Validate target and partner groups against polymer types and assembly copies.
- Select alternate conformers through a documented deterministic policy.
- Export PDB views only after assembly, mapping, and target-residue gates pass.
- Capture a real 6LTJ preflight and view manifest from a pinned archive file.

FoldX scoring and `DNA-axis-beta1` remain later tranches. Runtime
inspection establishes identity and advertised capabilities only. A legacy v7
YAML
inventory importer will be added as a migration aid after the v8
structural-system schema is exercised against real BAF and CHD systems.
