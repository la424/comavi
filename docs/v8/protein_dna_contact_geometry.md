# Independent protein-DNA contact geometry

COMAVI v8 PR-09 adds a non-energetic geometry layer for prepared analysis views
that explicitly contain a target protein and one or more DNA components.

## Command

```bash
comavi dna contacts \
  --view work/prepared_view \
  --out work/dna_geometry
```

Optional parameters are explicit and recorded in the result bundle:

```bash
comavi dna contacts \
  --view work/prepared_view \
  --direct-cutoff 4.0 \
  --nearby-cutoff 8.0 \
  --polar-cutoff 3.5 \
  --salt-bridge-cutoff 4.0 \
  --out work/dna_geometry
```

Hydrogen and deuterium atoms are excluded by default because many experimental
structures do not contain them. Use `--include-hydrogens` only when their
coordinate provenance is understood.

## Required prepared-view contract

The source view must:

- pass prepared-view integrity verification;
- have a declared target protein component;
- name every included DNA component explicitly;
- declare `contact_geometry` as a supported axis; and
- retain any required variant residue through reference-to-structure mapping.

The geometry layer does not infer DNA chains from chain names and does not
construct an all-versus-all interaction set.

## Output bundle

The atomic bundle contains:

- `protein_dna_geometry.json`: canonical result metadata and parameters;
- `contact_pairs.jsonl` and `.csv`: direct atom-pair evidence;
- `residue_geometry.jsonl` and `.csv`: per-target-residue summaries;
- `nucleotide_geometry.jsonl` and `.csv`: per-nucleotide summaries;
- `geometry_issues.jsonl` and `.csv`: structured cautions and failures; and
- `protein_dna_geometry_manifest.json`: hashes and scientific contract.

The loader verifies file hashes and recomputes cross-record invariants. It
rejects a rehashed bundle when counts, identifiers, pair aggregation,
component identities, source hashes, or the scientific contract disagree.

## Interpretation

The output distinguishes:

- `direct`: at least one atom pair is within the direct cutoff;
- `nearby`: no direct pair, but the minimum distance is within the nearby
  cutoff; and
- `distal`: the residue is beyond the nearby cutoff.

For required variant residues, the minimum DNA distance is calculated exactly
even when the residue is distal. For other distal residues, the report may use
a documented lower bound to avoid unnecessary quadratic work.

DNA atoms are classified into phosphate, sugar, base, and unknown regions.
Unknown atom names are retained and flagged rather than silently forced into a
known class.

`polar_close_contact` is a distance-based screen. It is not a validated
hydrogen bond because donor/acceptor chemistry and angular geometry are not
fully evaluated.

`salt_bridge_compatible` is intentionally conservative. It reports only
recognized cationic ARG/LYS or explicitly protonated histidine side-chain atoms
near recognized DNA phosphate oxygens. It is not a claim that a stable salt
bridge exists.

## Scientific boundary

The manifest records:

```text
foldx_invoked = false
energetic_effect_estimated = false
wild_type_coordinates_only = true
mutant_coordinates_evaluated = false
hydrogen_bond_geometry_validated = false
salt_bridge_geometry_validated = false
```

Therefore this output must not be called a binding ΔΔG, a mutant effect, an
ISDS-v1 score, or a pathogenicity prediction.
