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

## Current scope: PR-00 through PR-18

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
37. A corrected machine-readable protein-runtime `pass` from the exact FoldX
    5.1 binary, with four successful fresh runs, zero repeat spread, and exact
    historical parity.
38. Coordinate-aware mmCIF reference-segment extraction that preserves
    canonical starts instead of resetting partial constructs to residue one.
39. Lossless gene-alias preservation without automatically selecting a
    canonical gene symbol from mixed archive aliases.
40. A pinned, atomic PDB 6LTJ BAF workflow with four explicit experimental
    views and eight residue-level preflight gates.
41. The first real BAF protein-DNA geometry result, retaining the histone
    octamer and both DNA strands.
42. Strict parsing of real FoldX 5.1 `DNAContact` outputs as independent
    protein and DNA residue sets.
43. Reversible mapping of every FoldX contact token to the reviewed analysis
    view, with prepared and repaired coordinate states retained separately.
44. Independent 4 A geometry comparison, `RepairPDB` displacement analysis,
    and required-residue evidence for the pinned 6LTJ capture.
45. An atomic, semantically verified `FoldX-DNAContact-membership-v1` bundle
    with an explicit non-pairwise and non-energetic scientific contract.
46. A real-output-backed `FoldX-AnalyseComplex-protein-DNA-wildtype-v1`
    verifier that cross-checks automatic DNA grouping against explicit reviewed
    chain groups and retains prepared-versus-repaired sensitivity.
47. Exact-allele GPN-Star annotation from pinned vertebrate, mammalian,
    and primate precomputed score families.
48. Optional AlphaGenome Atlas annotation through the official client, with
    long-form track metadata and explicit missing-credential behavior.
49. A capability doctor that reports optional dependencies without exposing
    executable paths, API keys, or secret values, with an opt-in
    `--live-gpn-star` check for all three model-specific remote sentinels.
50. An eight-variant PDB 6LTJ BAF pilot that runs five ARP-module variants
    through the verified protein FoldX contract and retains DNA geometry only
    for three ATPase-region variants.
51. A real pinned 6LTJ archive fixture and offline end-to-end integration test
    covering structure preparation, residue gates, explicit partners, FoldX
    subprocesses, geometry evidence, reporting, and semantic tamper rejection.
52. A thin public Colab workflow that invokes the same package and CLI rather
    than maintaining a second analysis implementation.
53. Exact AlphaMissense and Franklin CSV/TSV import providers with source-file
    hashing, isoform-aware matching, explicit missing values, and no clinical
    reinterpretation.
54. A pinned real-FoldX 6LTJ BAF regression fixture containing all five
    successful protein substitutions, 20 structural-axis results, and the
    retained three-variant geometry-only boundary.
55. GPN-Star remote-backend sentinel validation, a live-tested Polars 1.x
    compatibility range, and fail-closed provider errors instead of false
    allele-absence results.
56. First-class recognition of real FoldX 5.1 headerless 24-column Stability
    output without a legacy-parser warning.
57. A read-only benchmark-drift audit that distinguishes shared v7 engine,
    CHD/public execution, benchmark execution, benchmark analysis, v8,
    documentation, and local worktree changes.
58. Model-specific GPN-Star remote sentinels (vertebrate `21:5,010,065`;
    mammalian and primate `21:5,010,129`) with per-score-set backend state
    and `comavi doctor --live-gpn-star` (PR-15).
59. v8 integrated into Git as one commit per PR on branch `comavi-v8`, with
    path-scoped `.gitignore` exceptions so that `src/comavi/foldx`,
    `src/comavi/structures` and the real FoldX fixtures are tracked. The legacy
    rules had dropped 124 of 346 v8 files. FoldX binaries and `rotabase.txt`
    stay ignored (PR-16).
60. The frozen-v7 guard rebaselined to the audited `v7.7-finalize` commit and
    bound to its passing drift-audit evidence (ADR 0019, PR-16).
61. A repository-native live checkpoint runner,
    `scripts/run_live_gpn_star_checkpoint_macos.sh`, that installs COMAVI
    with its dependencies into an isolated venv and records every step's exit
    code (PR-16).
62. Feature-gated mutant protein-DNA binding axis `dna-axis-beta1`
    (`comavi dna binding-beta1`, ADR 0020). Matched wild-type pairing,
    all-copies mutation, fixed FoldX parameters and repair reuse. It refuses
    to run without `--enable-dna-axis-beta1` and is labelled not
    interpretable until the locked validation is adjudicated; it is never
    an ISDS-v1 input (PR-17).

63. BuildModel Raw/Dif cross-check tolerance follows FoldX six-significant-digit
    printing (PR-17b, amendment A4): totals of 1000 kcal/mol or more carry two
    decimals, so the fixed 0.002 tolerance rejected valid output for large
    unrepaired complexes.
64. Locked dna-axis-beta1 validation completed (542 measured protein-DNA
    mutants, 86 systems): Spearman rho 0.213 [0.114, 0.309], AUROC 0.617
    [0.554, 0.680], weak tier, pre-registered outcome D2b. FoldX does not
    exceed DNA contact count, and non-alanine substitutions show no signal
    (`validation/dna_axis_beta1/results/`).
65. D2b reporting (PR-18a, ADR 0021): with the recorded adjudication, the axis
    emits only a labelled qualitative flag, for alanine substitutions within
    4.5 A of DNA; magnitudes are withheld and FoldX is not run outside that scope.
66. Exact-allele ClinVar provider `comavi annotate clinvar` (PR-18b): canonical
    SPDI matching for GRCh38 SNVs via NCBI E-utilities, explicit statuses for
    indels, GRCh37 and other alleles at the same position.

No frozen benchmark score, published value, ISDS-v1 definition, or DNA/RNA
energy result is changed in these tranches. Fresh protein-only execution and
historical parity are machine-readably attested for the exact FoldX 5.1
binary. The geometry layer does not invoke FoldX and is not a DNA binding-
energy score.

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

comavi structure extract-references structure.cif \
  --inspection work/inspection \
  --component cmp_... \
  --out work/extracted_references

comavi structure map work/inspection \
  --fasta work/extracted_references/reference_segments.fasta \
  --assignments work/extracted_references/component_reference_assignments.csv \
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
repeated protein-runtime attestation. PR-09 corrects the metadata-only warning
caused by this FoldX build returning status 255 after printing a valid version
string. The subsequent macOS rerun produced a machine-readable `pass`, with
zero repeat spread and exact reproduction of all pinned protein metrics.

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

## FoldX DNAContact membership verification

```bash
comavi dna verify-foldx-contact-capture capture.zip \
  --view work/prepared_view \
  --geometry work/dna_geometry \
  --out work/dnacontact_verification \
  --allow-review
```

The command interprets FoldX output only as independent protein- and DNA-
residue sets. It does not infer residue pairs, distances, energies, or mutation
effects. See `foldx_dnacontact_membership.md` and ADR 0014.

## FoldX protein-DNA wild-type verification

```bash
comavi dna verify-foldx-complex-capture capture.zip \
  --view work/prepared_view \
  --out work/protein_dna_wildtype \
  --allow-review
```

This command verifies wild-type `AnalyseComplex` output only. It compares
automatic `complexWithDNA=true` grouping with explicit reviewed groups and
retains prepared and repaired coordinate states. It does not calculate a
mutation effect, validate the DNA energy axis, or modify ISDS-v1. See
`foldx_protein_dna_wildtype.md` and ADR 0015.


## Genomic annotation providers

```bash
python -m pip install -e '.[annotations]'

comavi annotate gpn-star normalized_variants \
  --out work/gpn_star

export ALPHA_GENOME_API_KEY='...'
comavi annotate alphagenome-atlas normalized_variants \
  --ontology-term UBERON:0000948 \
  --out work/alphagenome_atlas
```

Both providers require exact GRCh38 genomic alleles. Provider outputs are
atomic long-form evidence bundles and remain independent of ISDS-v1. See
`annotation_providers.md` for provider revisions, score interpretation, and
failure semantics.

## Pinned 6LTJ BAF pilot

```bash
PYTHONPATH=src python studies/baf_chd/prepare_6ltj.py \
  validation/structures/6LTJ.cif.gz \
  --out work/baf_6ltj

PYTHONPATH=src python studies/baf_chd/run_6ltj_protein_pilot.py \
  --study work/baf_6ltj \
  --runtime work/foldx_runtime \
  --binary "$FOLDX_BINARY" \
  --out results/baf_6ltj_pilot
```

The pilot makes no mutant protein-DNA energetic claim. Five variants receive
protein folding/interface evidence; three ATPase variants receive the validated
wild-type DNA-geometry context only.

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

Completed since the previous plan: source-verified CHD/BAF genomic alleles,
provider reruns on them, the ClinVar provider, and the measured protein-DNA
validation (outcome D2b). Remaining, deliberately bounded:

1. an optional Franklin API adapter alongside the validated local imports;
2. a generic project/report orchestrator around the verified stages;
3. report AlphaGenome values against same-gene synonymous controls (see
   `docs/v8/DNA_sequence_evidence_summary_method.md`);
4. any future protein-DNA energy axis needs a new specification string, a new
   pre-registration and a new validation; dna-axis-beta1 cannot be widened.

No unvalidated mutant DNA-energy result should be added merely to make the
pipeline appear more complete.
