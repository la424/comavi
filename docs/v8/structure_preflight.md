# Structure source inspection and cryo-EM preflight

PR-03 adds an mmCIF-first inventory step. It answers **what is present in the
source and what must be resolved before modeling**. It does not yet create a
FoldX PDB view or calculate an energy.

## Command

```bash
comavi structure inspect structure.cif \
  --assembly 1 \
  --out structure_preflight \
  --json
```

Gzipped `.cif.gz` and `.mmcif.gz` sources are also supported.

When the file does not declare an experimental method, provide one explicitly:

```bash
comavi structure inspect predicted_model.cif \
  --method other-predicted \
  --provider user-upload \
  --out predicted_preflight
```

CLI options accept user-facing hyphens while canonical output values retain
underscores, such as `cryo_em` and `user_upload`.

## Assembly behavior

- If exactly one assembly is declared, COMAVI selects it and records that
  automatic choice.
- If several assemblies are declared, preflight writes an
  `assembly_selection_required` error until `--assembly` is supplied.
- If a requested assembly is absent, the command fails before output is
  presented as usable.
- Identity-only assembly generators can use the deposited chain inventory.
- Non-identity, repeated, or compound operators are retained and marked as a
  blocking `assembly_coordinate_expansion_required` error. PR-03 does not
  fabricate transformed copies or present deposited coordinates as a complete
  biological assembly.

A preflight bundle with structured errors is still written for review. The CLI
returns status 3 unless `--allow-partial` is used. `--allow-partial` does not
remove, downgrade, or hide the errors.

## Component identity

For every `_struct_asym` record, the output preserves:

- Label asym ID.
- Author chain ID or an explicit ambiguity error.
- Entity ID and description.
- Polymer type.
- Copy index among repeated instances of the entity.
- UniProt accession when the mmCIF supplies one unambiguously.
- Gene symbol when the source category supplies one unambiguously.
- Assembly membership.
- Chemical component ID and a coarse water/ion/ligand classification.
- Default nonpolymer-retention recommendation.

A zinc ion and a water molecule are not silently treated the same. Water is
marked for default removal; ions and ligands receive distinct review-required
retention recommendations. This classification is operational guidance, not an
automatic claim that a ligand or ion should be deleted before modeling.

## Residue coordinate completeness

For each modeled residue in the selected model, COMAVI records:

- Label and author residue numbers.
- Insertion code.
- Residue name and one-letter code when recognized.
- Atom names represented in the model.
- Alternate-location identifiers.
- Mean and minimum selected-atom occupancy.
- Protein-backbone completeness.
- Standard heavy-atom completeness for recognized protein residues.
- Machine-readable quality flags.

This is a coordinate observation, not a claim that the residue corresponds to a
particular transcript or UniProt position. Reference sequence mapping is a
separate, later gate.

## Output bundle

```text
structure_source.json
assemblies.csv
assemblies.jsonl
components.csv
components.jsonl
observed_residues.csv
observed_residues.jsonl
structure_issues.csv
structure_issues.jsonl
preflight_summary.json
structure_inspection_manifest.json
```

The manifest records source and output hashes, parser version, limitations, and
summary counts. Safe `--force` replacement is allowed only for a recognized
prior bundle whose files still match its manifest.


## Next gate: reference mapping

After reviewing `components.csv`, assign each protein component of interest to
an explicit protein FASTA record and accession:

```bash
comavi structure map structure_preflight \
  --fasta references.fasta \
  --assignments component_references.csv \
  --out reference_mapping
```

See [`reference_sequence_mapping.md`](reference_sequence_mapping.md). Sequence
mapping is a separate gate because coordinate numbering, construct sequence,
and reference-protein numbering must not be conflated.

## Important limitations of PR-03

- Biological-assembly coordinate transformations are not yet applied.
- No FoldX-compatible chain remapping is generated yet.
- No reference-protein sequence alignment is performed yet.
- Local cryo-EM map resolution is not inferred from global resolution.
- Alternate conformers are summarized for completeness but are not yet selected
  for a FoldX coordinate view.
- No FoldX command is invoked.

These limitations are deliberate. They keep structure identity and scientific
review ahead of energetic calculation.
