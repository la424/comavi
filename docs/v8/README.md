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

## Current scope: PR-00 through PR-06

The active foundation now establishes:

1. An installable Python 3.11 package with machine-readable engine and schema
   identifiers.
2. Immutable, validated domain records for genomic, transcript, protein,
   structure, mapping, analysis-view, result, annotation, and provenance data.
3. Fail-closed invariants for explicit partner definitions, required residues,
   and result statuses.
4. Legacy protein CSV, exact genomic CSV, VCF, and VCF.GZ ingestion.
5. Atomic normalization bundles with stable links, structured issues, and
   SHA-256 manifests.
6. mmCIF and gzipped-mmCIF source inspection with first-class cryo-EM
   provenance.
7. Biological-assembly inventory and explicit assembly selection.
8. First-class protein, DNA, RNA, hybrid, nonpolymer, and repeated physical
   component identities.
9. Method-aware residue coordinate-completeness review without pseudo-pLDDT for
   experimental structures.
10. Explicit component-to-reference assignments using user-supplied FASTA.
11. Unique-placement and sequence-alignment mapping without uniform residue
    offsets.
12. Per-observed-residue reference-identity checks and structured mismatches.
13. Bounded, non-scoring inspection of a user-supplied FoldX executable.
14. Independent FoldX executable and rotabase provenance, including the
    documented FoldX 5 automatic-rotabase strategy.
15. Explicit command-capability, runtime-prerequisite, scoring-smoke-test, and
    scientific-validation statuses.
16. Realization of selected biological assemblies from mmCIF Cartesian
    operators, including repeated physical copies.
17. Explicit analysis-view specifications with named target, partners,
    nucleic-acid components, retained nonpolymers, and supported axes.
18. Deterministic alternate-conformer selection and reversible source-to-PDB
    chain and residue mappings.
19. Residue-gated, FoldX-compatible PDB export only after assembly, mapping,
    identity, coordinate, and legacy-format checks pass.
20. Review bundles for blocked views without emission of a misleading PDB.
21. Atomic, hashed outputs and integrity-checked reloaders at every implemented
    stage.

No FoldX scoring command, benchmark score, or published scientific claim is
changed in these tranches.

## Install and test

```bash
python3.11 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e .
python -m unittest discover -s tests/v8 -p 'test_*.py' -v
comavi --version
comavi schema-info
```

## Structural preparation workflow

The workflow deliberately separates source inspection, reference mapping,
assembly realization, and analysis-view export:

```bash
comavi structure inspect structure.cif \
  --assembly 1 \
  --out work/inspection

comavi structure map work/inspection \
  --fasta reference_sequences.fasta \
  --assignments component_references.csv \
  --out work/reference_mapping

comavi structure assemble structure.cif \
  --inspection work/inspection \
  --out work/assembly

comavi structure prepare-view structure.cif \
  --inspection work/inspection \
  --assembly work/assembly \
  --mapping work/reference_mapping \
  --spec analysis_view.json \
  --out work/prepared_view
```

`analysis_view.json` must identify every included physical component explicitly.
Large assemblies are never converted into all-versus-all interface jobs by
default. A blocked preparation writes a complete review bundle but no
`prepared_view.pdb`.

## FoldX runtime inspection

```bash
comavi foldx inspect \
  --binary /path/to/foldx \
  --out work/foldx_runtime
```

An external `rotabase.txt` can be supplied with `--rotabase`. For FoldX 5,
absence of an external file is represented as an automatic-generation strategy,
not as proof that a scientific run is ready. Execution remains disabled until a
controlled scoring smoke test captures the generated runtime assets and verifies
expected outputs.

## Design principles

- **Fail closed.** Missing chains, residues, mappings, or biological partners
  produce structured non-evaluable results rather than fallback calculations.
- **Preserve identity.** Genomic alleles, transcript consequences, protein
  consequences, source components, physical assembly copies, and exported PDB
  residues remain distinct linked records.
- **Represent component copies.** Repeated subunits are physical instances, not
  one gene-to-chain dictionary entry.
- **Use explicit analysis views.** Large assemblies are reduced only through a
  declared, reviewable view with named components and supported axes.
- **Keep evidence dimensional.** Structural, evolutionary, regulatory, and
  clinical evidence remain separate records rather than uncalibrated votes.
- **Retain provenance.** Files and executables are identified by cryptographic
  hashes; run manifests avoid storing unnecessary absolute local paths.
- **Separate capability from validation.** A command advertised by a runtime is
  not treated as scientifically validated merely because it exists.

## Planned next tranche

The next structural tranche will add a bounded FoldX execution adapter and a
controlled protein-only scoring smoke test:

- isolated per-run working directories;
- immutable input and runtime hashes;
- explicit command construction for `RepairPDB`, `BuildModel`, `Stability`, and
  protein-only `AnalyseComplex`;
- capture and hashing of any FoldX 5 auto-generated `rotabase.txt`;
- strict expected-output discovery and parsing;
- replicate accounting, resumability, and structured failure records;
- no DNA scoring until the standard command path is verified.

After that, DNA development proceeds in separate, reviewable steps:

1. independent protein-DNA contact geometry;
2. `DNAContact` execution and parsing;
3. controlled `complexWithDNA` tests;
4. a dedicated `DNA-axis-beta1` validation set;
5. BAF/nucleosome pilot calculations.

GPN-Star and AlphaGenome providers can be developed in parallel once exact
normalized genomic alleles are available. A legacy v7 YAML inventory importer
will remain a migration aid rather than a dependency of the new structural
model.
