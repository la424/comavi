# Biological assemblies and explicit analysis views

PR-06 converts a verified mmCIF inspection and reference mapping into a
reviewable FoldX-facing coordinate view. It does not invoke FoldX.

## Workflow

### 1. Inspect the source and select an assembly

```bash
comavi structure inspect structure.cif \
  --assembly 1 \
  --out structure_inspection
```

### 2. Map protein components to reviewed reference sequences

```bash
comavi structure map structure_inspection \
  --fasta references.fasta \
  --assignments component_references.csv \
  --out reference_mapping
```

### 3. Realize physical copies in the selected assembly

```bash
comavi structure assemble structure.cif \
  --inspection structure_inspection \
  --out assembly_realization
```

Review `assembly_components.csv`. Each row is one physical copy with its source
chain, entity, copy index, operation sequence, and stable
`assembly_component_id`.

### 4. Fill the emitted analysis-view template

`assembly_realization/analysis_view_template.json` is a starting point. A DNA
view could look like:

```json
{
  "name": "atpase_nucleosome_view",
  "included_component_ids": [
    "acmp_target_protein",
    "acmp_histone_partner",
    "acmp_dna_strand_1",
    "acmp_dna_strand_2"
  ],
  "supported_axes": [
    "complex_folding",
    "protein_protein_binding",
    "contact_geometry",
    "protein_dna_binding"
  ],
  "target_component_id": "acmp_target_protein",
  "partner_groups": [
    {
      "label": "target_histone_interface",
      "member_component_ids": [
        "acmp_target_protein",
        "acmp_histone_partner"
      ]
    }
  ],
  "nucleic_acid_component_ids": [
    "acmp_dna_strand_1",
    "acmp_dna_strand_2"
  ],
  "retained_nonpolymer_ids": [],
  "required_reference_residues": [
    {
      "assembly_component_id": "acmp_target_protein",
      "protein_accession": "P51532",
      "reference_position": 894,
      "expected_amino_acid": "T",
      "label": "SMARCA4 T894"
    }
  ],
  "altloc_policy": "highest_residue_occupancy",
  "require_all_protein_mappings": true,
  "notes": [
    "Primary cBAF ATPase-nucleosome context; review before execution."
  ]
}
```

The example identifiers are placeholders. Use only IDs emitted by the selected
assembly bundle.

### 5. Prepare the view

```bash
comavi structure prepare-view structure.cif \
  --inspection structure_inspection \
  --assembly assembly_realization \
  --mapping reference_mapping \
  --spec analysis_view.json \
  --out prepared_view
```

A blocked view returns status 3 by default after writing its review bundle. Use
`--allow-partial` only when an automated workflow should continue after
capturing the blocked record. A blocked view never contains `prepared_view.pdb`.

## Output bundle

```text
analysis_view_specification.json
prepared_analysis_view.json
view_summary.json
chain_assignments.csv
chain_assignments.jsonl
exported_residues.csv
exported_residues.jsonl
altloc_selections.csv
altloc_selections.jsonl
required_residue_checks.csv
required_residue_checks.jsonl
view_issues.csv
view_issues.jsonl
removed_components.csv
prepared_view.pdb                 # only when all fatal gates pass
analysis_view_manifest.json
```

Every non-manifest file is listed by SHA-256 in the manifest. The loader
recomputes canonical identifiers, verifies the manifest summary, and rejects
extra files, missing files, symlinks, or hash mismatches.

## Status interpretation

- `complete`: no error or caution gate is present.
- `review_required`: the PDB is emitted, but warnings or caution-level residue
  findings require scientific review.
- `blocked`: at least one fatal issue exists; no PDB is emitted.

Examples of fatal issues include:

- unknown physical component ID;
- target component is not a protein;
- DNA or RNA declaration disagrees with the mmCIF polymer type;
- a protein partner group contains a nonprotein;
- a required target residue is missing, mismatched, or lacks a complete
  backbone;
- an assembly or reference-mapping bundle contains errors;
- a chain, atom serial, coordinate, or residue address cannot be represented in
  the conservative legacy-PDB contract.

## Current boundaries

- FoldX is not invoked.
- No repaired structure is generated.
- The 26 chain IDs `A`-`Z` are the current conservative export limit.
- Water is not retained.
- Ions and ligands require explicit inclusion and remain warnings until their
  FoldX parameter support is checked.
- Global cryo-EM resolution is preserved as provenance and is not transformed
  into a residue-level confidence score.
- Protein-DNA contact geometry and energies are not calculated in PR-06.
