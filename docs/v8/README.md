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

## Current scope: PR-00 through PR-09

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
22. Bounded, isolated protein-only FoldX execution from verified runtime and
    prepared-view bundles.
23. Strict RepairPDB gating without fallback to unrepaired coordinates.
24. FoldX 5 auto-generated or verified external rotabase provenance.
25. Exact BuildModel replicate accounting, optional Stability cross-checks, and
    explicit pairwise AnalyseComplex results.
26. Long-form structural results, command records, energy observations, selected
    raw outputs, and structured failure bundles.
27. Integrity-checked resume for identical successful runs and safe replacement
    of recognized untampered bundles.
28. Cross-validation of real FoldX BuildModel `Dif`, `Raw`, and `PdbList`
    output surfaces.
29. Exact AnalyseComplex chain-group validation against reviewed partner pairs.
30. Integrity and numerical verification of captured historical FoldX smoke
    contexts without inferring missing runtime provenance.
31. Fresh repeated protein-runtime attestation with separate execution,
    repeatability, historical-parity, and scientific-validation gates.
32. Real macOS FoldX 5.1 parity evidence showing four successful runs, zero
    repeat spread, and exact reproduction of all pinned protein metrics.
33. Explicit handling of the observed FoldX `--version` convention: a nonzero
    exit is informational only when an unambiguous version string is emitted.
34. Independent, deterministic protein-DNA heavy-atom contact geometry from a
    verified, explicitly DNA-containing prepared view.
35. Per-atom, per-residue, and per-nucleotide geometry evidence with exact
    minimum DNA distance for every required variant residue.
36. Atomic geometry bundles with cryptographic and semantic cross-record
    validation and an explicit non-energetic scientific contract.

No frozen benchmark score, published value, ISDS-v1 definition, or DNA/RNA
energy result is changed in these tranches. Fresh protein-only execution and
historical parity have been observed for the exact FoldX 5.1 binary. One PR-09
rerun is still required to emit the corrected machine-readable `pass` bundle.
The geometry layer does not invoke FoldX and is not a DNA binding-energy score.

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
absence of an external file is represented as an automatic-generation strategy.
PR-08 verifies captured real FoldX 5.1 output contracts and runs a fresh,
repeated protein-runtime attestation. The uploaded macOS run reproduced every
pinned protein metric exactly. PR-09 corrects the metadata-only warning caused
by this FoldX build returning status 255 after printing a valid version string;
a fresh PR-09 rerun is required to write the corrected `pass` bundle.

## Protein-only FoldX execution

```bash
comavi foldx run-protein \
  --view work/prepared_view \
  --runtime work/foldx_runtime \
  --binary /path/to/foldx \
  --spec protein_run.json \
  --out work/foldx_run
```

The adapter requires an exact binary hash match, a PASS residue gate, an explicit
axis, and explicit pairwise partner groups. It never substitutes unrepaired
coordinates after RepairPDB failure. See `foldx_protein_execution.md` for the
run specification, result bundle, resume rules, and current limitations.

## Independent protein-DNA geometry

```bash
comavi dna contacts \
  --view work/prepared_view \
  --out work/dna_geometry
```

The view must name the target protein and every DNA component and must declare
`contact_geometry`. The output reports deterministic coordinate geometry only:
it does not invoke FoldX, mutate the structure, estimate binding energy, or
score pathogenicity. See `protein_dna_contact_geometry.md` and ADR 0012.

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

The immediate external validation gates are:

1. rerun the pinned ZIC3 protein fixture with COMAVI 8.0.0a9 so that the
   corrected version-probe rule produces a machine-readable attestation;
2. run a real 6LTJ mmCIF inspection and biological-assembly preflight; and
3. review the BAF component, isoform, residue, and view definitions before any
   BAF energy calculation.

After those checks, DNA development proceeds in separate, reviewable steps:

1. compare the independent geometry layer with FoldX `DNAContact` output;
2. implement and validate a bounded `DNAContact` execution adapter;
3. perform controlled `complexWithDNA` comparisons;
4. build a dedicated `DNA-axis-beta1` validation set; and
5. run the BAF/nucleosome pilot.

GPN-Star and AlphaGenome providers can be developed in parallel once exact
normalized genomic alleles are available. A legacy v7 YAML inventory importer
will remain a migration aid rather than a dependency of the new structural
model.
