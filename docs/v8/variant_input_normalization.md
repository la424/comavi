# Variant input normalization

The v8 `normalize` command converts source records into linked genomic,
transcript, and protein identities. It performs no structural scoring and does
not call external annotation services.

## Legacy protein CSV

Required columns:

```csv
gene,ref_aa,position,alt_aa
ACTB,E,117,D
```

Optional columns include `protein_accession`, `variant`, `source_variant_id`,
and the legacy `system` field. Other columns, including historical
AlphaMissense or Franklin columns, are listed as uninterpreted in the manifest
and remain available only in the hashed source. They are not silently treated
as current provider results.

```bash
comavi normalize variants.csv --out normalized_variants
```

A protein-only record can proceed to structural preflight. GPN-Star and
AlphaGenome must report that an exact genomic allele is required.

## Exact genomic CSV

Required allele fields are:

```csv
genome_build,chromosome,position,reference,alternate
GRCh38,chr7,5529173,C,A
```

The build can instead be supplied once:

```bash
comavi normalize alleles.csv \
  --genome-build GRCh38 \
  --out normalized_alleles
```

Optional linked consequence fields are:

```text
gene
transcript
hgvsc
consequence_type
protein
hgvsp
ref_aa
protein_position
alt_aa
source_variant_id
```

A transcript consequence is created only when all required transcript fields
are present. A missense protein consequence additionally requires all three
residue fields. Accession-prefixed HGVS values are checked against the supplied
transcript. A RefSeq HGVSp prefix may coexist with a UniProt structural protein
accession; that cross-namespace relationship is retained as an explicit
normalization action rather than treated as silent identity.

## VCF and VCF.GZ

```bash
comavi normalize variants.vcf.gz --out normalized_variants
```

If the VCF does not identify GRCh37 or GRCh38 in `##reference` or `##assembly`,
provide the build explicitly:

```bash
comavi normalize variants.vcf \
  --genome-build GRCh38 \
  --out normalized_variants
```

The reader:

- streams records rather than loading the entire VCF into memory;
- decomposes multiallelic records;
- retains source line and allele index;
- ignores sample and genotype values;
- rejects symbolic and breakend alleles;
- performs minimal VCF trimming but not reference-backed left alignment.

## Error handling

The normalizer always writes an issue table when it can parse the source. By
default, any row-level input error produces a nonzero exit status after the
review bundle is written.

```bash
comavi normalize variants.csv --out normalized_variants
```

`--allow-partial` changes only the process exit status. It does not erase or
downgrade issues and should be used only for an explicitly reviewed partial
batch.

```bash
comavi normalize variants.csv \
  --out normalized_variants \
  --allow-partial
```

Use `--force` to replace an existing output directory.

## Outputs

```text
normalization_manifest.json
protein_substitutions.jsonl
protein_substitutions.csv
genomic_alleles.jsonl
genomic_alleles.csv
transcript_consequences.jsonl
protein_consequences.jsonl
source_links.jsonl
input_issues.jsonl
input_issues.csv
```

The JSONL files are canonical machine-readable records. The CSV files are
review surfaces. The manifest records source identity, counts, normalization
scope, and SHA-256 hashes of generated files.
