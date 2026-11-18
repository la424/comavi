# FoldX DNAContact residue-membership verification

COMAVI v8 PR-11 verifies captured FoldX 5.1 `DNAContact` output against a
reviewed analysis view and the independent protein-DNA geometry bundle.

## Command

```bash
comavi dna verify-foldx-contact-capture \
  capture.zip \
  --view work/prepared_view \
  --geometry work/dna_geometry \
  --out work/dnacontact_verification \
  --allow-review
```

The capture must contain cryptographically registered prepared-coordinate,
`RepairPDB`, and repaired-coordinate `DNAContact` runs. The prepared PDB hash
must match the reviewed analysis-view bundle, and the repaired PDB must be the
captured `RepairPDB` output.

## Parsing contract

FoldX emits five sections:

1. all contacts;
2. specific base/backbone contacts;
3. specific base/side-chain contacts;
4. nonspecific strand/backbone contacts; and
5. nonspecific strand/side-chain contacts.

The DNA and protein rows in a section are independent residue sets. COMAVI does
not infer protein-nucleotide pairs from the row positions, even when the two
rows happen to have equal length.

Every token is mapped to the reversible FoldX-chain/residue mapping from the
prepared-view bundle. A missing chain, residue, or identity mismatch blocks the
verification.

## Coordinate-state policy

Both coordinate states are retained:

- `prepared`: the deterministic COMAVI-exported coordinates;
- `repaired`: the exact output of FoldX `RepairPDB` under the pinned settings.

The repaired state is primary only because subsequent FoldX calculations use
repaired coordinates. The prepared state remains a required sensitivity
analysis. COMAVI reports atom additions/removals, protein/DNA displacement, and
Jaccard overlap between the two residue sets.

## Independent comparison

All-contact residue membership is compared with the declared heavy-atom
cutoff from `DNA-contact-geometry-v1` for:

- all protein components;
- the target protein component; and
- the declared DNA components.

The comparison records FoldX support, independent-geometry coverage, Jaccard
similarity, and the residue identities unique to either method. The independent
screen is a comparator; it is not assumed to reproduce FoldX's undocumented
contact criterion exactly.

## Output bundle

The atomic result includes:

- canonical verification and summary JSON;
- retained prepared and repaired FoldX output files;
- parsed section tables;
- mapped residue tables;
- geometry-comparison tables;
- prepared-versus-repaired sensitivity tables;
- `RepairPDB` displacement summary;
- required variant-residue evidence;
- structured issues;
- a scientific adjudication; and
- a complete SHA-256 manifest.

The loader verifies the entire file set, hashes, nested result records, summary
counts, target-contact counts, source output hashes, source identities, and the
scientific contract.

## Scientific boundary

The manifest states:

```text
foldx_dnacontact_invoked = true
residue_membership_interpreted = true
residue_pairs_inferred = false
foldx_distances_reported = false
binding_energy_estimated = false
mutation_effect_estimated = false
isds_v1_modified = false
prepared_and_repaired_states_retained = true
```

The result is therefore qualitative contact-membership evidence. It must not be
reported as binding free energy, a mutant effect, a pathogenicity score, or an
ISDS-v1 component.
