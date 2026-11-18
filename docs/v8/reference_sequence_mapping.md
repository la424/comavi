# Reference-sequence and residue mapping

`comavi structure map` connects reviewed structure components to explicit
protein references before any FoldX command is allowed to address a residue.
It replaces the assumption that one numeric offset adequately describes every
construct.

## Inputs

### Verified structure inspection

Create the inspection bundle first:

```bash
comavi structure inspect structure.cif \
  --assembly 1 \
  --out structure_preflight
```

PR-04 verifies every file recorded by
`structure_inspection_manifest.json`. Manual edits, extra files, missing files,
or changed hashes block mapping.

### Optional mmCIF reference-segment extraction

When the pinned mmCIF source declares one unambiguous UniProt segment for a
component, COMAVI can create a mapping-ready FASTA and assignment table:

```bash
comavi structure extract-references structure.cif.gz \
  --inspection structure_preflight \
  --component cmp_... \
  --out extracted_references
```

The extracted record preserves the declared canonical coordinate start. For
example, an ACTL6A construct mapped to UniProt interval 12-417 does not become
a position-one reference. Components with multiple reference segments are
blocked rather than concatenated automatically. This command is a convenience
and provenance layer; final manuscript analyses should still confirm the
intended versioned transcript and protein sequence.

### Protein FASTA

The FASTA may contain one or many protein references. Record IDs must be unique.
Canonical amino acids and the uncommon or ambiguous codes `U`, `B`, `Z`, `O`,
`J`, and `X` are accepted, but ambiguous positions cannot confirm a wild-type
residue identity.

A UniProt-style header is supported:

```text
>sp|P51532|SMCA4_HUMAN ...
```

A local record label is also supported:

```text
>SMARCA4_reference_selected_for_BAF
```

The authoritative accession is supplied explicitly in the assignment table.
When the FASTA header itself declares a recognizable accession, COMAVI checks
that it agrees with the assignment.

### Component-reference assignments

Create a CSV with one row per physical protein component to map:

```csv
component_id,reference_id,accession,reference_start,gene,notes
cmp_...,SMARCA4_reference_selected_for_BAF,P51532,1,SMARCA4,canonical human protein
cmp_...,ACTL6A_segment,O96019,12,ACTL6A,mmCIF-declared interval 12-417
```

Required columns:

- `component_id`: from `components.csv` in the inspection bundle.
- `reference_id`: exact FASTA record ID.
- `accession`: explicit protein accession, optionally including a version.

Optional columns:

- `reference_start`: canonical coordinate of the first FASTA residue; defaults
  to one for backward compatibility.
- `gene`: used for cross-checking, not for isoform inference.
- `notes`: retained as assignment provenance.

A component may have only one assignment in a mapping run. Repeated physical
copies have different component IDs and therefore receive separate rows.

## Command

```bash
comavi structure map structure_preflight \
  --fasta references.fasta \
  --assignments component_references.csv \
  --out reference_mapping \
  --json
```

A bundle with structured mapping errors is still written for review. The
command returns status 3 unless `--allow-partial` is supplied. That option does
not remove or downgrade any error.

## Alignment behavior

1. If the complete component polymer sequence occurs exactly once in the
   reference, COMAVI records a unique exact-subsequence placement.
2. If it occurs more than once, mapping is `ambiguous` and no placement is
   selected.
3. Otherwise COMAVI uses a global pairwise alignment with:
   - match `+2`
   - mismatch `-3`
   - gap open `-10`
   - gap extension `-0.5`
   - free terminal flanks on the reference protein
   - penalized unaligned residues in the structure construct
4. Equal-score alignments producing different residue maps are blocked.

Component mapping status is based on placement uniqueness, structure-sequence
coverage, and sequence identity. These thresholds are part of the versioned
`pairwise_global_v1` mapping specification and are recorded in the manifest.
They are not user-tunable in PR-04.

## Residue identity gate

For each observed protein residue, COMAVI compares:

- the mmCIF polymer-sequence amino acid,
- the coordinate residue amino acid,
- the assigned reference amino acid.

Only three-way agreement produces:

```text
status = exact
reference_identity_confirmed = true
```

A reference mismatch remains a mapping result and warning, not a silently
corrected residue. A later modeling stage must require an exact target-residue
mapping before constructing a FoldX mutation.

## Output bundle

```text
reference_sequences.csv
reference_sequences.jsonl
component_reference_assignments.csv
component_reference_assignments.jsonl
component_sequence_mappings.csv
component_sequence_mappings.jsonl
residue_sequence_mappings.csv
residue_sequence_mappings.jsonl
mapping_issues.csv
mapping_issues.jsonl
mapping_summary.json
reference_mapping_manifest.json
```

The manifest records hashes for the source inspection manifest, FASTA,
assignment table, and every generated output.

## Important limitations

- mmCIF extraction reproduces archive-declared reference segments; it does not
  perform a live sequence retrieval.
- COMAVI does not select a transcript or isoform from a gene symbol or alias.
- Successful sequence mapping does not establish adequate side-chain quality.
- Biological-assembly operators are not expanded in PR-04.
- No FoldX-compatible PDB or FoldX command is produced in PR-04.
