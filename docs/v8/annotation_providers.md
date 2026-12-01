# Annotation providers

COMAVI v8 keeps structural calculations and genomic annotation providers
independent. A missing network connection, optional package, or API credential
must never invalidate a completed structural run.

## Exact allele prerequisite

GPN-Star and AlphaGenome Atlas accept only a verified genomic allele identity:

```text
assembly + chromosome + one-based position + REF + ALT
```

Protein-only substitutions remain valid for structural COMAVI, but these
providers return an explicit `requires_genomic_allele` or unsupported status.
COMAVI never guesses a genomic allele from a protein substitution.

## GPN-Star

Install the provider dependencies:

```bash
python -m pip install -e '.[gpn-star]'
```

Run all three pinned human GRCh38 score families:

```bash
comavi annotate gpn-star normalized_variants \
  --out annotations/gpn_star \
  --json
```

The provider queries the immutable `songlab/gpn-star-scores` revision recorded
in `comavi.annotations.gpn_star`. It retains vertebrate, mammalian, and primate
scores separately. The signed calibrated LLR and calibrated absolute LLR are
also retained separately; the latter is not reconstructed as the absolute
value of the signed score.

Remote access supports Polars `>=1.42.1,<3` and validates each requested
model against its own immutable shard-boundary sentinel before accepting any
query result. The vertebrate, mammalian, and primate chr21 shards begin at
different coordinates, so sentinels are never reused across models. A failed
sentinel query is a provider error and cannot become a false `not_available`
allele. `comavi doctor` reports whether the installed backend is eligible for
the live sentinel test; package presence alone is not represented as provider
readiness. Run all three model-specific remote checks explicitly with:

```bash
comavi doctor --live-gpn-star --json
```

The command returns a nonzero status if any model-specific read-path contract
fails. It performs no user-variant annotation. See
`GPN_STAR_BACKEND_VALIDATION.md`, ADR 0016, and ADR 0018.

For an air-gapped installation, pass a local score root:

```bash
comavi annotate gpn-star normalized_variants \
  --source-root /data/gpn-star-scores \
  --source-format parquet \
  --out annotations/gpn_star
```

GPN-Star evidence represents evolutionary sequence constraint. It is not a
clinical classification and is not inserted into ISDS-v1.

Official sources:

- https://gpn.readthedocs.io/en/latest/models/gpn-star/
- https://gpn.readthedocs.io/en/latest/development/validation/
- https://huggingface.co/datasets/songlab/gpn-star-scores

## AlphaGenome Atlas

Install the official optional client:

```bash
python -m pip install -e '.[alphagenome]'
```

Set the API key without writing it into a configuration file:

```bash
export ALPHA_GENOME_API_KEY='...'
```

Run the default multimodal panel:

```bash
comavi annotate alphagenome-atlas normalized_variants \
  --ontology-term UBERON:0000948 \
  --out annotations/alphagenome_atlas \
  --json
```

The default panel emphasizes expression, splicing, accessibility, and promoter
or transcription-start-site evidence. Scorers may be specified explicitly with
repeated `--scorer` arguments.

Atlas results are stored in long form because one allele may produce many
tissue-, gene-, and track-specific records. The complete raw score and
available quantile are retained with their track metadata. Results returned for
a different allele than the one requested are rejected.

`AVI_SCORE` and `AVI_SCORE_FEATURE_IMPORTANCE` are optional composite outputs.
They must not be counted as independent evidence from AlphaMissense. COMAVI
records this dependency in provider metadata.

AlphaGenome Atlas is currently used only for exact GRCh38 SNVs. Exact indels
will be routed to a later live-model provider rather than silently treated as
Atlas SNVs.

Official sources:

- https://github.com/google-deepmind/alphagenome
- https://www.alphagenomedocs.com/api/atlas.html
- https://www.alphagenomedocs.com/api/generated/alphagenome.data.genome.Variant.html

## ClinVar (exact allele)

`comavi annotate clinvar <normalized dir> --out <dir>` queries NCBI E-utilities
(`esearch` by GRCh38 chromosome and position, then `esummary`) and reports a
record only when its canonical SPDI equals the allele
(`<RefSeq chromosome>:<position-1>:<ref>:<alt>`). Records for other alleles at
the same position are counted in an INFO issue and never used. Indels and GRCh37
alleles return `unsupported_variant_type`. Network failures return
`provider_error` per allele. Score names: `germline_classification`,
`review_status`, `variation_id`, `accession`, `conditions`, `last_evaluated`.
The dataset revision is the retrieval date. No credential is required; an
`NCBI_API_KEY` environment variable raises the rate limit. ClinVar is clinical
context and never an ISDS-v1 or structural-axis input. Checked on the 155
CHD/BAF alleles: 107 exact records, identical to an independent E-utilities pull.

## Output contract

Every provider writes an atomic bundle containing:

```text
annotation_bundle.json
annotation_results.csv
annotation_results.jsonl
annotation_issues.csv
annotation_issues.jsonl
annotation_summary.json
annotation_manifest.json
```

The manifest hashes every output. Loading the bundle reconstructs stable
identifiers and summaries from the scientific records, so merely changing a
value and regenerating file hashes is rejected.

Provider statuses distinguish successful scores from missing credentials,
unsupported variant types, unavailable rows, provider errors, and records that
require an exact genomic allele.

## AlphaMissense and Franklin imports

Protein-level evidence can be attached to a hash-verified protein-substitution
bundle without reconstructing a genomic allele. COMAVI matches rows by exact:

```text
gene + reference amino acid + protein position + alternate amino acid
```

When a normalized bundle contains more than one protein accession for the same
protein substitution, the import must also provide an exact
`protein_accession`. Ambiguous rows fail rather than being assigned to an
arbitrary isoform.

A combined legacy table can be used for both providers:

```csv
gene,ref_aa,position,alt_aa,protein_accession,AlphaMissense,AlphaMissense_pathogenicity,franklin
ACTB,E,117,D,P60709,0.82,likely_pathogenic,VUS
```

Import the AlphaMissense columns:

```bash
comavi annotate alphamissense-import normalized_protein_variants evidence.csv \
  --out annotations/alphamissense
```

Import the Franklin classification column:

```bash
comavi annotate franklin-import normalized_protein_variants evidence.csv \
  --out annotations/franklin
```

The source file SHA-256 becomes the dataset revision. AlphaMissense numeric
scores must be within `[0, 1]`. Provider classifications are preserved exactly;
COMAVI does not apply new thresholds, reinterpret clinical labels, or count
Franklin and AlphaMissense as equivalent mechanistic evidence. Missing rows and
blank fields produce explicit `not_available` records rather than zeros.

CSV and TSV inputs are supported. Spreadsheet exports should first be saved as
one of those text formats so that the exact bytes used in the analysis can be
hashed and reviewed.
