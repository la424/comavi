# PR-10 review record: real 6LTJ BAF preflight and coordinate-aware references

## Scope

PR-10 closes the real-structure gates left by PR-09 without adding DNA energy
calculations. It:

1. records the successful external protein-runtime attestation;
2. preserves canonical coordinates for mmCIF-declared reference segments;
3. preserves multiple gene aliases without guessing a canonical symbol;
4. creates a pinned, reproducible 6LTJ BAF study workflow;
5. prepares four explicit experimental analysis views; and
6. generates the first real BAF protein-DNA geometry bundle.

The frozen v7 benchmark, ISDS-v1, and published values are unchanged.

## External validation incorporated

The PR-09 external validation used the exact FoldX 5.1 executable with SHA-256
`f8bf39841cba549a76c4ebc0b772c8aa32ea0693a557f9dd29ac26bd65796c50`.
The machine-readable attestation status was `pass`: four of four fresh runs
completed, repeat spread was zero, and all three pinned historical values were
reproduced.

The same validation captured PDB 6LTJ biological assembly 1 as a 3.7 A cryo-EM
structure with 18 protein components, two DNA components, one nonpolymer, and
no coordinate-preflight error. Four archive gene-symbol warnings were
adjudicated by preserving all aliases rather than selecting the first symbol.

## Real 6LTJ workflow

The study runner is:

```bash
PYTHONPATH=src python studies/baf_chd/prepare_6ltj.py \
  6LTJ.cif.gz \
  --out work/baf_6ltj \
  --json
```

It verifies the exact compressed or uncompressed source hash, then performs:

```text
mmCIF inspection
-> selected reference-segment extraction
-> component/reference mapping
-> biological-assembly realization
-> four explicit view preparations
-> independent protein-DNA geometry
-> golden-value verification
```

The top-level bundle is atomic and recursively hash registered.

## Experimental views

| View | Target | Components | Declared axes | Pilot residues |
|---|---|---|---|---|
| `cbaf_arp_smarca4` | SMARCA4 | SMARCA4, ACTL6A, ACTB | complex folding, explicit protein interfaces | R451, T453 |
| `cbaf_arp_actl6a` | ACTL6A | SMARCA4, ACTL6A, ACTB | complex folding, explicit protein interfaces | R377 |
| `cbaf_arp_actb` | ACTB | SMARCA4, ACTL6A, ACTB | complex folding, explicit protein interfaces | E117, N296 |
| `cbaf_atpase_nucleosome_smarca4` | SMARCA4 | SMARCA4, histone octamer, both DNA strands | complex folding, protein-DNA binding declaration, contact geometry | A826, T859, T894 |

All eight required residues passed exact reference-identity, backbone, side-
chain, and coordinate-export gates.

## DNA-geometry result

The real ATPase-nucleosome view contains ten direct SMARCA4-DNA heavy-atom
pairs under the declared 4 A cutoff. The three submitted pilot residues do not
directly contact DNA in 6LTJ:

| Residue | Minimum heavy-atom distance to DNA | Geometry class |
|---|---:|---|
| SMARCA4 A826 | 23.9489 A | distal |
| SMARCA4 T859 | 11.2121 A | distal |
| SMARCA4 T894 | 13.0889 A | distal |

These observations argue against describing the three variants as direct DNA-
contact substitutions in this structural state. They remain candidates for
folding, allosteric, ATPase, histone-context, or state-dependent effects.

## Scientific contract

The PR-10 study bundle records:

```text
foldx_invoked = false
dna_energetics_estimated = false
isds_v1_modified = false
both_dna_strands_retained = true
partners_inferred_all_versus_all = false
```

The geometry result is a wild-type coordinate baseline, not a mutation effect
or a protein-DNA binding free energy.

## Remaining gates

1. Capture real FoldX `DNAContact` output for the prepared ATPase-nucleosome
   view.
2. Implement a bounded parser and compare FoldX contacts with independent
   geometry.
3. Run controlled `complexWithDNA` tests only after the contact adapter passes.
4. Establish a dedicated DNA-axis-beta1 validation set before manuscript use.
5. Obtain source-verified genomic alleles before GPN-Star or AlphaGenome
   results are considered final.
