"""Command-line interface for the active COMAVI v8 package."""

from __future__ import annotations

import argparse
import importlib.util
import json
import re
import os
import sys
from collections.abc import Sequence
from pathlib import Path

from .audit import (
    BenchmarkAuditError,
    audit_benchmark_drift,
    write_benchmark_drift_audit,
)
from .annotations import (
    ALPHAGENOME_API_KEY_ENV,
    AnnotationError,
    AnnotationOutputExistsError,
    annotate_alphagenome_atlas,
    annotate_clinvar,
    annotate_alphamissense_import,
    annotate_franklin_import,
    annotate_gpn_star,
    installed_polars_version,
    polars_version_is_validated,
    probe_gpn_star_remote,
    load_verified_genomic_alleles,
    load_verified_protein_substitutions,
    score_sets_from_names,
    write_annotation_bundle,
)
from .dna import (
    FoldXDNAContactError,
    FoldXDNAContactOutputExistsError,
    ProteinDNAGeometryError,
    ProteinDNAGeometryOutputExistsError,
    ProteinDNAGeometryParameters,
    analyze_protein_dna_contacts,
    verify_foldx_complex_capture,
    verify_foldx_dnacontact_capture,
    write_protein_dna_geometry,
)
from .foldx import (
    FoldXExecutionError,
    FoldXExecutionOutputExistsError,
    FoldXInspectionError,
    FoldXOutputExistsError,
    attest_foldx_protein_runtime,
    inspect_foldx_runtime,
    run_foldx_protein,
    verify_historical_context,
    write_foldx_inspection,
)
from .inputs import (
    InputFormat,
    OutputExistsError,
    VariantInputError,
    load_variant_input,
    write_variant_bundle,
)
from .structures import (
    AnalysisViewOutputExistsError,
    AnalysisViewPreparationError,
    AssemblyOutputExistsError,
    MappingOutputExistsError,
    ReferenceExtractionOutputExistsError,
    ReferenceMappingError,
    StructureInspectionError,
    StructureOutputExistsError,
    extract_mmcif_reference_segments,
    inspect_mmcif,
    map_structure_references,
    prepare_analysis_view,
    realize_biological_assembly,
    write_assembly_realization,
    write_prepared_analysis_view,
    write_reference_extraction,
    write_reference_mapping,
    write_structure_inspection,
)
from .version import (
    ALPHAGENOME_ATLAS_SPECIFICATION,
    ALPHAMISSENSE_IMPORT_SPECIFICATION,
    DNA_CONTACT_GEOMETRY_SPECIFICATION,
    ENGINE_VERSION,
    FOLDX_DNA_CONTACT_SPECIFICATION,
    FOLDX_PROTEIN_DNA_COMPLEX_SPECIFICATION,
    FRANKLIN_IMPORT_SPECIFICATION,
    FROZEN_V7_COMMIT_PREFIX,
    FROZEN_V7_RELEASE,
    GPN_STAR_SPECIFICATION,
    PROTEIN_DNA_SPECIFICATION,
    SCHEMA_VERSION,
    STRUCTURAL_SCORE_SPECIFICATION,
)


def _parse_input_format(value: str) -> str:
    """Accept CLI-friendly hyphens while retaining canonical schema values."""

    return value.strip().lower().replace("-", "_")


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="comavi",
        description=(
            "COMAVI v8 alpha: active development package; the v7 benchmark "
            "implementation remains frozen."
        ),
    )
    parser.add_argument(
        "--version",
        action="version",
        version=f"COMAVI {ENGINE_VERSION}",
    )
    subparsers = parser.add_subparsers(dest="command")
    subparsers.add_parser(
        "schema-info",
        help="Print machine-readable engine, schema, and specification identifiers.",
    )
    normalize = subparsers.add_parser(
        "normalize",
        help="Normalize a protein CSV, exact genomic CSV, or VCF into v8 identities.",
    )
    normalize.add_argument("input", type=Path, help="Input CSV, VCF, or VCF.GZ file")
    normalize.add_argument(
        "--format",
        dest="input_format",
        type=_parse_input_format,
        choices=[item.value for item in InputFormat],
        default=InputFormat.AUTO.value,
        help="Input format; default: conservative auto-detection",
    )
    normalize.add_argument(
        "--genome-build",
        choices=("GRCh37", "GRCh38", "hg19", "hg38"),
        help="Required when an exact genomic source does not declare its build",
    )
    normalize.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for normalized identities, issues, and manifest",
    )
    normalize.add_argument(
        "--allow-partial",
        action="store_true",
        help=(
            "Return success even when some source records have structured input "
            "errors; valid records and all issues are still written"
        ),
    )
    normalize.add_argument(
        "--force",
        action="store_true",
        help="Replace an existing output directory",
    )
    normalize.add_argument(
        "--json",
        action="store_true",
        help="Print the normalization summary as JSON",
    )

    structure = subparsers.add_parser(
        "structure",
        help="Inspect and prepare structural coordinate sources",
    )
    structure_commands = structure.add_subparsers(
        dest="structure_command",
        required=True,
    )
    inspect_structure = structure_commands.add_parser(
        "inspect",
        help="Inventory an mmCIF source and declared biological assemblies",
    )
    inspect_structure.add_argument(
        "input",
        type=Path,
        help="Input .cif, .mmcif, .cif.gz, or .mmcif.gz file",
    )
    inspect_structure.add_argument(
        "--provider",
        type=_parse_input_format,
        choices=("auto", "pdb", "alphafold_db", "user_upload", "generated", "other"),
        default="auto",
        help="Coordinate provider; default: infer conservatively",
    )
    inspect_structure.add_argument(
        "--method",
        type=_parse_input_format,
        choices=(
            "auto",
            "alphafold",
            "other_predicted",
            "x_ray",
            "cryo_em",
            "nmr",
            "integrative",
            "other",
        ),
        default="auto",
        help="Structure method; default: read `_exptl.method`",
    )
    inspect_structure.add_argument(
        "--accession",
        help="Override or supply the source accession",
    )
    inspect_structure.add_argument(
        "--assembly",
        help="Select a declared biological assembly ID",
    )
    inspect_structure.add_argument(
        "--model",
        type=int,
        help="Select a coordinate model number; default: first declared model",
    )
    inspect_structure.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the inspection bundle",
    )
    inspect_structure.add_argument(
        "--allow-partial",
        action="store_true",
        help="Return success while retaining structured inspection errors",
    )
    inspect_structure.add_argument(
        "--force",
        action="store_true",
        help="Replace a recognized prior structure-inspection bundle",
    )
    inspect_structure.add_argument(
        "--json",
        action="store_true",
        help="Print the structure preflight summary as JSON",
    )

    extract_references = structure_commands.add_parser(
        "extract-references",
        help=(
            "Extract accession-mapped protein reference segments declared by "
            "the pinned mmCIF source"
        ),
    )
    extract_references.add_argument(
        "input",
        type=Path,
        help="Original mmCIF source used for structure inspection",
    )
    extract_references.add_argument(
        "--inspection",
        type=Path,
        required=True,
        help="Verified directory produced by `comavi structure inspect`",
    )
    extract_references.add_argument(
        "--component",
        dest="components",
        action="append",
        default=None,
        help=(
            "Component ID to extract; repeat as needed. Default: all protein "
            "components in the selected assembly"
        ),
    )
    extract_references.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for FASTA, assignments, issues, and manifest",
    )
    extract_references.add_argument(
        "--allow-partial",
        action="store_true",
        help="Return success while retaining blocked component extractions",
    )
    extract_references.add_argument(
        "--force",
        action="store_true",
        help="Replace a verified prior reference-extraction bundle",
    )
    extract_references.add_argument(
        "--json",
        action="store_true",
        help="Print the reference-extraction summary as JSON",
    )

    map_structure = structure_commands.add_parser(
        "map",
        help=(
            "Map reviewed protein components to explicit reference sequences "
            "without assuming uniform residue offsets"
        ),
    )
    map_structure.add_argument(
        "inspection",
        type=Path,
        help="Verified directory produced by `comavi structure inspect`",
    )
    map_structure.add_argument(
        "--fasta",
        type=Path,
        required=True,
        help="Protein reference FASTA; record IDs are selected explicitly",
    )
    map_structure.add_argument(
        "--assignments",
        type=Path,
        required=True,
        help=(
            "CSV with component_id, reference_id, accession, and optional "
            "gene/notes columns"
        ),
    )
    map_structure.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for reference and residue mappings",
    )
    map_structure.add_argument(
        "--allow-partial",
        action="store_true",
        help="Return success while retaining structured mapping errors",
    )
    map_structure.add_argument(
        "--force",
        action="store_true",
        help="Replace a recognized prior reference-mapping bundle",
    )
    map_structure.add_argument(
        "--json",
        action="store_true",
        help="Print the reference-mapping summary as JSON",
    )

    assemble_structure = structure_commands.add_parser(
        "assemble",
        help="Realize the biological assembly selected during structure inspection",
    )
    assemble_structure.add_argument(
        "input",
        type=Path,
        help="Original mmCIF source used for structure inspection",
    )
    assemble_structure.add_argument(
        "--inspection",
        type=Path,
        required=True,
        help="Verified directory produced by `comavi structure inspect`",
    )
    assemble_structure.add_argument(
        "--max-instances",
        type=int,
        default=4096,
        help="Explicit safety bound for realized component copies; default: 4096",
    )
    assemble_structure.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for assembly operators and physical component copies",
    )
    assemble_structure.add_argument(
        "--allow-partial",
        action="store_true",
        help="Return success while retaining structured assembly errors",
    )
    assemble_structure.add_argument(
        "--force",
        action="store_true",
        help="Replace a recognized prior assembly-realization bundle",
    )
    assemble_structure.add_argument(
        "--json",
        action="store_true",
        help="Print the biological-assembly realization summary as JSON",
    )

    prepare_view = structure_commands.add_parser(
        "prepare-view",
        help="Prepare an explicit, residue-gated FoldX-compatible PDB view",
    )
    prepare_view.add_argument(
        "input",
        type=Path,
        help="Original mmCIF source used for structure inspection",
    )
    prepare_view.add_argument(
        "--inspection",
        type=Path,
        required=True,
        help="Verified structure-inspection bundle",
    )
    prepare_view.add_argument(
        "--assembly",
        type=Path,
        required=True,
        help="Verified biological-assembly realization bundle",
    )
    prepare_view.add_argument(
        "--mapping",
        type=Path,
        required=True,
        help="Verified reference-sequence mapping bundle",
    )
    prepare_view.add_argument(
        "--spec",
        type=Path,
        required=True,
        help="Reviewed JSON analysis-view specification",
    )
    prepare_view.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the chain map, residue map, and optional PDB",
    )
    prepare_view.add_argument(
        "--allow-partial",
        action="store_true",
        help="Return success when the review bundle is blocked and no PDB is emitted",
    )
    prepare_view.add_argument(
        "--force",
        action="store_true",
        help="Replace a recognized prior analysis-view bundle",
    )
    prepare_view.add_argument(
        "--json",
        action="store_true",
        help="Print the analysis-view preparation summary as JSON",
    )

    foldx = subparsers.add_parser(
        "foldx",
        help="Inspect FoldX runtimes and run bounded protein-only calculations",
    )
    foldx_commands = foldx.add_subparsers(
        dest="foldx_command",
        required=True,
    )
    inspect_foldx = foldx_commands.add_parser(
        "inspect",
        help="Record the FoldX version, command surface, hashes, and readiness",
    )
    inspect_foldx.add_argument(
        "--binary",
        type=Path,
        help="FoldX executable; default: FOLDX_BINARY",
    )
    inspect_foldx.add_argument(
        "--rotabase",
        type=Path,
        help=(
            "Optional external rotabase.txt; otherwise use FOLDX_ROTABASE, "
            "unambiguous local discovery, or the documented FoldX 5 automatic "
            "generation strategy"
        ),
    )
    inspect_foldx.add_argument(
        "--timeout",
        type=float,
        default=20.0,
        help="Maximum seconds for each metadata probe; default: 20",
    )
    inspect_foldx.add_argument(
        "--output-limit",
        type=int,
        default=2_000_000,
        help="Maximum captured bytes per stdout/stderr stream; default: 2000000",
    )
    inspect_foldx.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the sanitized runtime-inspection bundle",
    )
    inspect_foldx.add_argument(
        "--allow-incomplete",
        action="store_true",
        help="Return success while retaining compatibility errors for review",
    )
    inspect_foldx.add_argument(
        "--force",
        action="store_true",
        help="Replace a recognized prior FoldX-inspection bundle",
    )
    inspect_foldx.add_argument(
        "--json",
        action="store_true",
        help="Print the FoldX runtime summary as JSON",
    )

    run_protein = foldx_commands.add_parser(
        "run-protein",
        help=(
            "Run strict protein-only RepairPDB, BuildModel, Stability, and "
            "pairwise AnalyseComplex steps from verified v8 bundles"
        ),
    )
    run_protein.add_argument(
        "--view",
        type=Path,
        required=True,
        help="Verified directory produced by `comavi structure prepare-view`",
    )
    run_protein.add_argument(
        "--runtime",
        type=Path,
        required=True,
        help="Verified directory produced by `comavi foldx inspect`",
    )
    run_protein.add_argument(
        "--binary",
        type=Path,
        help="Exact inspected FoldX executable; default: FOLDX_BINARY",
    )
    run_protein.add_argument(
        "--spec",
        type=Path,
        required=True,
        help="Reviewed JSON protein-run specification",
    )
    run_protein.add_argument(
        "--rotabase",
        type=Path,
        help=(
            "External rotabase matching runtime inspection; omit when the "
            "runtime selected FoldX 5 automatic generation"
        ),
    )
    run_protein.add_argument(
        "--timeout",
        type=float,
        default=1800.0,
        help="Maximum seconds for each FoldX command; default: 1800",
    )
    run_protein.add_argument(
        "--output-limit",
        type=int,
        default=5_000_000,
        help="Maximum retained bytes per stdout/stderr stream; default: 5000000",
    )
    run_protein.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the atomic FoldX execution bundle",
    )
    run_protein.add_argument(
        "--resume",
        action="store_true",
        help="Reuse a verified successful bundle with an identical fingerprint",
    )
    run_protein.add_argument(
        "--force",
        action="store_true",
        help="Replace a verified prior execution bundle",
    )
    run_protein.add_argument(
        "--allow-failure",
        action="store_true",
        help=(
            "Return success after writing a partial or failed audit bundle; "
            "numerical failures remain explicit in the output"
        ),
    )
    run_protein.add_argument(
        "--json",
        action="store_true",
        help="Print the execution summary as JSON",
    )

    verify_historical = foldx_commands.add_parser(
        "verify-historical",
        help=(
            "Verify checksums, FoldX output relationships, and recoverable "
            "runtime provenance in a captured v7 smoke context"
        ),
    )
    verify_historical.add_argument(
        "context",
        type=Path,
        help="Captured historical context directory or ZIP archive",
    )
    verify_historical.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the atomic verification report",
    )
    verify_historical.add_argument(
        "--allow-review",
        action="store_true",
        help="Return success for review_required while preserving all warnings",
    )
    verify_historical.add_argument(
        "--force",
        action="store_true",
        help="Replace a verified prior historical-context report",
    )
    verify_historical.add_argument(
        "--json",
        action="store_true",
        help="Print the historical-context summary as JSON",
    )

    attest_protein = foldx_commands.add_parser(
        "attest-protein-runtime",
        help=(
            "Run a pinned protein-only fixture repeatedly and compare the fresh "
            "results with historical FoldX values"
        ),
    )
    attest_protein.add_argument(
        "--fixture",
        type=Path,
        required=True,
        help="Pinned parity-fixture directory",
    )
    attest_protein.add_argument(
        "--binary",
        type=Path,
        help="FoldX executable; default: FOLDX_BINARY",
    )
    attest_protein.add_argument(
        "--rotabase",
        type=Path,
        help="Optional verified external rotabase.txt",
    )
    attest_protein.add_argument(
        "--repeats",
        type=int,
        default=2,
        help="Fresh executions per view; minimum 2; default: 2",
    )
    attest_protein.add_argument(
        "--expected-tolerance",
        type=float,
        default=0.001,
        help="Maximum absolute difference from pinned historical values",
    )
    attest_protein.add_argument(
        "--repeat-tolerance",
        type=float,
        default=0.001,
        help="Maximum range across fresh repeats",
    )
    attest_protein.add_argument(
        "--timeout",
        type=float,
        default=1800.0,
        help="Maximum seconds for each FoldX scoring command; default: 1800",
    )
    attest_protein.add_argument(
        "--output-limit",
        type=int,
        default=5_000_000,
        help="Maximum retained bytes per stdout or stderr stream",
    )
    attest_protein.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the atomic runtime-attestation bundle",
    )
    attest_protein.add_argument(
        "--allow-review",
        action="store_true",
        help="Return success for review_required while preserving all warnings",
    )
    attest_protein.add_argument(
        "--force",
        action="store_true",
        help="Replace a verified prior runtime-attestation bundle",
    )
    attest_protein.add_argument(
        "--json",
        action="store_true",
        help="Print the runtime-attestation summary as JSON",
    )

    dna = subparsers.add_parser(
        "dna",
        help="Evaluate explicitly declared protein-DNA geometry",
    )
    dna_commands = dna.add_subparsers(dest="dna_command", required=True)
    contacts = dna_commands.add_parser(
        "contacts",
        help=(
            "Calculate independent heavy-atom contact geometry from a verified "
            "DNA-containing analysis view"
        ),
    )
    contacts.add_argument(
        "--view",
        type=Path,
        required=True,
        help="Verified directory produced by `comavi structure prepare-view`",
    )
    contacts.add_argument(
        "--direct-cutoff",
        type=float,
        default=4.0,
        help="Heavy-atom direct-contact cutoff in angstroms; default: 4.0",
    )
    contacts.add_argument(
        "--nearby-cutoff",
        type=float,
        default=8.0,
        help="Nearby-residue cutoff in angstroms; default: 8.0",
    )
    contacts.add_argument(
        "--polar-cutoff",
        type=float,
        default=3.5,
        help=(
            "Distance screen for polar close contacts in angstroms; "
            "default: 3.5"
        ),
    )
    contacts.add_argument(
        "--salt-bridge-cutoff",
        type=float,
        default=4.0,
        help=(
            "Distance screen for cationic-sidechain/phosphate-oxygen contacts; "
            "default: 4.0"
        ),
    )
    contacts.add_argument(
        "--include-hydrogens",
        action="store_true",
        help="Include H/D atoms when present; default: heavy atoms only",
    )
    contacts.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the atomic geometry bundle",
    )
    contacts.add_argument(
        "--force",
        action="store_true",
        help="Replace a verified prior geometry bundle",
    )
    contacts.add_argument(
        "--allow-review",
        action="store_true",
        help="Return success when warnings remain in the geometry bundle",
    )
    contacts.add_argument(
        "--json",
        action="store_true",
        help="Print the geometry summary as JSON",
    )

    verify_dnacontact = dna_commands.add_parser(
        "verify-foldx-contact-capture",
        help=(
            "Verify a captured FoldX DNAContact run and compare residue-set "
            "membership with independent geometry"
        ),
    )
    verify_dnacontact.add_argument(
        "capture",
        type=Path,
        help="Integrity-checked DNAContact capture directory or ZIP",
    )
    verify_dnacontact.add_argument(
        "--view",
        type=Path,
        required=True,
        help="Verified prepared analysis-view bundle used by the capture",
    )
    verify_dnacontact.add_argument(
        "--geometry",
        type=Path,
        required=True,
        help="Verified independent protein-DNA geometry bundle",
    )
    verify_dnacontact.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the atomic DNAContact verification bundle",
    )
    verify_dnacontact.add_argument(
        "--allow-review",
        action="store_true",
        help="Return success when review warnings remain",
    )
    verify_dnacontact.add_argument(
        "--force",
        action="store_true",
        help="Replace a verified prior DNAContact verification bundle",
    )
    verify_dnacontact.add_argument(
        "--json",
        action="store_true",
        help="Print the DNAContact verification summary as JSON",
    )

    verify_complex = dna_commands.add_parser(
        "verify-foldx-complex-capture",
        help=(
            "Verify captured wild-type FoldX protein-DNA AnalyseComplex "
            "outputs and coordinate-state sensitivity"
        ),
    )
    verify_complex.add_argument(
        "capture",
        type=Path,
        help="Integrity-checked complexWithDNA capture directory or ZIP",
    )
    verify_complex.add_argument(
        "--view",
        type=Path,
        required=True,
        help="Verified prepared analysis-view bundle used by the capture",
    )
    verify_complex.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the atomic protein-DNA verification bundle",
    )
    verify_complex.add_argument(
        "--allow-review",
        action="store_true",
        help="Return success when coordinate-sensitivity warnings remain",
    )
    verify_complex.add_argument(
        "--force",
        action="store_true",
        help="Replace a verified prior protein-DNA verification bundle",
    )
    verify_complex.add_argument(
        "--json",
        action="store_true",
        help="Print the protein-DNA verification summary as JSON",
    )

    binding_beta1 = dna_commands.add_parser(
        "binding-beta1",
        help=(
            "Feature-gated mutant protein-DNA binding axis (ADR 0020); never an "
            "ISDS-v1 input"
        ),
    )
    binding_beta1.add_argument("--pdb", type=Path, required=True,
                               help="Analysis-view PDB containing protein and DNA")
    binding_beta1.add_argument("--variant-id", required=True)
    binding_beta1.add_argument("--protein-chains", required=True,
                               help="Explicit protein group, e.g. AB")
    binding_beta1.add_argument("--dna-chains", required=True,
                               help="Explicit DNA group, e.g. CD")
    binding_beta1.add_argument("--mutation", required=True,
                               help="Wild-type, PDB residue number, mutant, e.g. R183A")
    binding_beta1.add_argument("--mutated-chains", required=True,
                               help="Every copy of the mutated protein entity, e.g. AB")
    binding_beta1.add_argument("--coordinate-state", choices=("repaired", "prepared"),
                               default="repaired")
    binding_beta1.add_argument("--runs", type=int, default=5)
    binding_beta1.add_argument("--repaired-view-supplied", action="store_true",
                               help="--pdb is already a RepairPDB output for this view")
    binding_beta1.add_argument("--foldx", type=Path, required=True,
                               help="Attested FoldX 5.1 binary")
    binding_beta1.add_argument("--rotabase", type=Path, default=None)
    binding_beta1.add_argument("--out", type=Path, required=True,
                               help="Output JSON path")
    binding_beta1.add_argument("--enable-dna-axis-beta1", action="store_true",
                               dest="enable_dna_axis_beta1",
                               help="Required: the axis is disabled by default")
    gate = binding_beta1.add_mutually_exclusive_group(required=True)
    gate.add_argument("--validation-run", action="store_true",
                      help="Pre-registered validation run; output is not interpretable")
    gate.add_argument("--adjudication", type=Path,
                      help="Recorded validation adjudication enabling production use")
    annotate = subparsers.add_parser(
        "annotate",
        help="Add modular genomic annotations to a normalized variant bundle",
    )
    annotate_commands = annotate.add_subparsers(
        dest="annotation_command",
        required=True,
    )
    gpn_star = annotate_commands.add_parser(
        "gpn-star",
        help="Query pinned precomputed GPN-Star GRCh38 SNV scores",
    )
    gpn_star.add_argument(
        "variants",
        type=Path,
        help="Verified directory produced by `comavi normalize`",
    )
    gpn_star.add_argument(
        "--score-set",
        action="append",
        choices=("vertebrate", "mammalian", "primate"),
        help="Score family to query; repeat as needed; default: all three",
    )
    gpn_star.add_argument(
        "--source-root",
        help=(
            "Optional local CSV/Parquet root or alternate hf:// score root; "
            "default: immutable public Hugging Face release"
        ),
    )
    gpn_star.add_argument(
        "--source-format",
        choices=("auto", "csv", "parquet"),
        default="auto",
        help="Source format override; default: auto",
    )
    gpn_star.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the atomic GPN-Star bundle",
    )
    gpn_star.add_argument(
        "--allow-unavailable",
        action="store_true",
        help="Return success when provider/dependency results are unavailable",
    )
    gpn_star.add_argument("--force", action="store_true")
    gpn_star.add_argument("--json", action="store_true")

    clinvar = annotate_commands.add_parser(
        "clinvar",
        help="Exact-allele ClinVar germline classifications (NCBI E-utilities)",
    )
    clinvar.add_argument("variants", type=Path,
                         help="Verified directory produced by `comavi normalize`")
    clinvar.add_argument("--timeout", type=float, default=30.0,
                         help="Per-request timeout in seconds; default: 30")
    clinvar.add_argument("--retrieved-on", default=None,
                         help="Override the retrieval date recorded as dataset revision (YYYY-MM-DD)")
    clinvar.add_argument("--out", type=Path, required=True,
                         help="Output directory for the atomic ClinVar bundle")
    clinvar.add_argument("--allow-unavailable", action="store_true",
                         help="Return success when some alleles have no ClinVar record")
    clinvar.add_argument("--force", action="store_true")
    clinvar.add_argument("--json", action="store_true")

    alphagenome = annotate_commands.add_parser(
        "alphagenome-atlas",
        help="Query AlphaGenome Atlas with the official optional client",
    )
    alphagenome.add_argument(
        "variants",
        type=Path,
        help="Verified directory produced by `comavi normalize`",
    )
    alphagenome.add_argument(
        "--scorer",
        action="append",
        help=(
            "Atlas scorer name; repeat as needed. Default: a multimodal panel "
            "excluding AVI composite scores"
        ),
    )
    alphagenome.add_argument(
        "--ontology-term",
        action="append",
        help="Optional ontology filter such as UBERON:0000948; repeat as needed",
    )
    alphagenome.add_argument(
        "--api-key",
        help=(
            f"API key override; default: {ALPHAGENOME_API_KEY_ENV} environment "
            "variable. The key is never written to output."
        ),
    )
    alphagenome.add_argument(
        "--timeout",
        type=float,
        default=60.0,
        help="Atlas client timeout in seconds; default: 60",
    )
    alphagenome.add_argument(
        "--max-results-per-variant",
        type=int,
        default=100000,
        help="Safety bound for long-form output; default: 100000",
    )
    alphagenome.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the atomic AlphaGenome Atlas bundle",
    )
    alphagenome.add_argument(
        "--allow-unavailable",
        action="store_true",
        help="Return success for missing package, credentials, or unavailable rows",
    )
    alphagenome.add_argument("--force", action="store_true")
    alphagenome.add_argument("--json", action="store_true")

    alphamissense_import = annotate_commands.add_parser(
        "alphamissense-import",
        help="Import exact AlphaMissense scores from a local CSV or TSV",
    )
    alphamissense_import.add_argument(
        "variants",
        type=Path,
        help="Verified protein-variant directory produced by `comavi normalize`",
    )
    alphamissense_import.add_argument(
        "source",
        type=Path,
        help="AlphaMissense CSV or TSV containing exact protein identities",
    )
    alphamissense_import.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the atomic AlphaMissense import bundle",
    )
    alphamissense_import.add_argument(
        "--allow-unavailable",
        action="store_true",
        help="Return success when some normalized variants lack imported values",
    )
    alphamissense_import.add_argument("--force", action="store_true")
    alphamissense_import.add_argument("--json", action="store_true")

    franklin_import = annotate_commands.add_parser(
        "franklin-import",
        help="Import exact Franklin classifications from a local CSV or TSV",
    )
    franklin_import.add_argument(
        "variants",
        type=Path,
        help="Verified protein-variant directory produced by `comavi normalize`",
    )
    franklin_import.add_argument(
        "source",
        type=Path,
        help="Franklin CSV or TSV containing exact protein identities",
    )
    franklin_import.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the atomic Franklin import bundle",
    )
    franklin_import.add_argument(
        "--allow-unavailable",
        action="store_true",
        help="Return success when some normalized variants lack imported values",
    )
    franklin_import.add_argument("--force", action="store_true")
    franklin_import.add_argument("--json", action="store_true")

    audit = subparsers.add_parser(
        "audit",
        help="Audit repository boundaries and scientific drift",
    )
    audit_commands = audit.add_subparsers(dest="audit_command", required=True)
    benchmark_drift = audit_commands.add_parser(
        "benchmark-drift",
        help=(
            "Compare the frozen v7 release with the current Git checkout and "
            "classify benchmark-only versus shared-engine changes"
        ),
    )
    benchmark_drift.add_argument(
        "repository",
        type=Path,
        help="Path to the authoritative COMAVI Git checkout",
    )
    benchmark_drift.add_argument(
        "--baseline",
        default=FROZEN_V7_RELEASE,
        help=f"Frozen baseline ref (default: {FROZEN_V7_RELEASE})",
    )
    benchmark_drift.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Output directory for the atomic benchmark-drift audit",
    )
    benchmark_drift.add_argument("--force", action="store_true")
    benchmark_drift.add_argument("--json", action="store_true")

    doctor = subparsers.add_parser(
        "doctor",
        help="Report optional runtime capabilities without exposing secrets",
    )
    doctor.add_argument(
        "--live-gpn-star",
        action="store_true",
        help=(
            "Run the pinned model-specific GPN-Star remote sentinel checks; "
            "this performs network reads but does not annotate user variants"
        ),
    )
    doctor.add_argument("--json", action="store_true")

    # --- COMAVI v9 PR-1 commands ---
    run_cmd = subparsers.add_parser(
        "run",
        help="Run COMAVI v9 structural evaluation (supports --mode monomer)",
    )
    run_cmd.add_argument(
        "--mode",
        choices=("monomer",),
        default="monomer",
        help="Evaluation mode (default: monomer)",
    )
    run_cmd.add_argument("--variants", type=Path, required=True, help="Input variant CSV")
    run_cmd.add_argument("--uniprot", dest="uniprot_id", default=None, help="UniProt accession for AlphaFold DB monomer")
    run_cmd.add_argument("--structure", dest="structure_path", type=Path, default=None, help="Local monomer .cif or .pdb path")
    run_cmd.add_argument("--chain", default="A", help="Target chain ID (default: A)")
    run_cmd.add_argument("--geometry-only", action="store_true", help="Score geometry/QC/features without invoking FoldX")
    run_cmd.add_argument("--foldx", type=Path, default=None, help="FoldX 5.1 binary path (enables monomer BuildModel)")
    run_cmd.add_argument("--runs", type=int, default=3, help="FoldX replicates when --foldx is supplied (default: 3)")
    run_cmd.add_argument("--experimental", action="store_true", help="Treat structure as experimental (skip AF B-factor pLDDT check)")
    run_cmd.add_argument("--offline", action="store_true", help="Disable remote AFDB/UniProt network fetches")
    run_cmd.add_argument("--feature-json", type=Path, default=None, help="Optional local UniProt JSON fixture")
    run_cmd.add_argument("--out", type=Path, default=None, help="Optional output directory for CSV/JSON results")
    run_cmd.add_argument("--json", action="store_true", help="Print JSON summary to stdout")

    feat_cmd = subparsers.add_parser(
        "features",
        help="Annotate metal/cofactor coordination and UniProt IDR/functional motifs (v9)",
    )
    feat_cmd.add_argument("--position", type=int, required=True, help="1-based residue position")
    feat_cmd.add_argument("--structure", type=Path, default=None, help="Optional .cif or .pdb structure path")
    feat_cmd.add_argument("--chain", default="A", help="Chain ID in structure (default: A)")
    feat_cmd.add_argument("--uniprot", dest="uniprot_id", default=None, help="Optional UniProt accession")
    feat_cmd.add_argument("--plddt", type=float, default=None, help="Optional residue pLDDT for IDR motif advisory")
    feat_cmd.add_argument("--feature-json", type=Path, default=None, help="Optional local UniProt JSON file")
    feat_cmd.add_argument("--offline", action="store_true", help="Disable remote UniProt network fetches")
    feat_cmd.add_argument("--json", action="store_true", help="Print JSON annotation to stdout")

    # --- COMAVI v9 PR-2 commands ---
    sum_cmd = subparsers.add_parser(
        "summarize",
        help="Collapse multi-system COMAVI variant results into 1 QC-gated row per variant (v9)",
    )
    sum_cmd.add_argument("--input", dest="input_csv", type=Path, required=True, help="Input variant x system CSV")
    sum_cmd.add_argument("--out", dest="out_csv", type=Path, required=True, help="Output collapsed summary CSV")
    sum_cmd.add_argument("--json-out", dest="json_out", type=Path, default=None, help="Optional JSON summary output path")
    sum_cmd.add_argument("--md-out", dest="md_out", type=Path, default=None, help="Optional Markdown summary output path")
    sum_cmd.add_argument(
        "--no-qc-strict",
        action="store_true",
        help="Disable strict QC gating (do not exclude WT-clash binding or failed replicate CI axes)",
    )
    sum_cmd.add_argument(
        "--allow-mixed-backends",
        action="store_true",
        help=(
            "Override single-backend/calibration/cofactor consistency check "
            "(flags mixed_backend_override in qc_flags and suppresses clean_max_isds_v1)"
        ),
    )
    sum_cmd.add_argument("--json", action="store_true", help="Print collapsed summary JSON to stdout")

    # --- COMAVI v9 PR-3 commands ---
    ui_cmd = subparsers.add_parser(
        "ui",
        help="Launch the optional local COMAVI Streamlit workbench (requires `pip install 'comavi[ui]'`)",
    )
    ui_cmd.add_argument(
        "--port",
        type=int,
        default=8501,
        help="Local port for the Streamlit server (default: 8501)",
    )
    ui_cmd.add_argument(
        "--headless",
        action="store_true",
        help="Launch Streamlit in headless mode without opening a browser tab",
    )

    # --- COMAVI v9.1 multimer / PPI complex command ---
    mm_cmd = subparsers.add_parser(
        "multimer",
        help="Run first-class 3-axis multimer / PPI complex evaluation (v9.1)",
    )
    mm_cmd.add_argument("--structure", dest="structure_path", type=Path, required=True, help="Complex structure (.cif or .pdb)")
    mm_cmd.add_argument("--target-chain", dest="target_chain", required=True, help="Mutated target protein chain ID (e.g., A)")
    mm_cmd.add_argument(
        "--partner-chains",
        dest="partner_chains",
        required=True,
        help="Comma-separated partner protein chain ID(s) (e.g., B or B,C)",
    )
    mm_cmd.add_argument(
        "--variants",
        dest="variants",
        required=True,
        help="Comma-separated missense variants (e.g., K405E,S402P,C253S)",
    )
    mm_cmd.add_argument("--gene", default="UNKNOWN", help="Target gene symbol (default: UNKNOWN)")
    mm_cmd.add_argument("--system", dest="system_name", default=None, help="Optional system label for summary output")
    mm_cmd.add_argument("--uniprot", dest="uniprot_id", default=None, help="Optional UniProt accession for Phase 1 motif/metal annotations")
    mm_cmd.add_argument(
        "--backend",
        dest="backend_name",
        choices=("geometry_only", "stab_ddg", "foldx51"),
        default="geometry_only",
        help="Energetic scoring backend (default: geometry_only)",
    )
    mm_cmd.add_argument(
        "--cofactor-mode",
        dest="cofactor_mode",
        choices=("apo", "holo_zn"),
        default="apo",
        help="FoldX 5.1 cofactor mode: apo (canonical) or holo_zn (ADR 0022 Z2-Scoped)",
    )
    mm_cmd.add_argument("--open-ddg-python", dest="open_ddg_python", type=Path, default=None, help="Optional PyTorch sidecar Python for stab_ddg")
    mm_cmd.add_argument("--foldx-binary", dest="foldx_binary", type=Path, default=None, help="Local FoldX 5.1 binary path (for --backend foldx51)")
    mm_cmd.add_argument("--replicates", type=int, default=3, help="FoldX BuildModel replicate count (default: 3)")
    mm_cmd.add_argument(
        "--cutoff",
        dest="energy_cutoff_kcal",
        type=_energy_cutoff_arg,
        default=2.5,
        metavar="KCAL",
        help=(
            "Energy cutoff in kcal/mol for disruption calls, applied to |ddG| for isolated-subunit "
            "stability, assembled-complex stability and partner binding alike. Presets: 1.0 = exploratory "
            "(more calls, more false positives), 2.5 = balanced default (Paper 1 reference), "
            "3.0 = high confidence (fewer, stronger calls). Priority scores (ISDS) do not depend on it."
        ),
    )
    mm_cmd.add_argument("--out", dest="out_csv", type=Path, default=None, help="Output multimer results CSV path (comavi summarize compatible)")
    mm_cmd.add_argument("--offline", action="store_true", help="Do not query remote UniProt API")
    mm_cmd.add_argument("--json", action="store_true", help="Print full JSON result to stdout")

    return parser


def _schema_info() -> dict[str, object]:
    return {
        "engine_version": ENGINE_VERSION,
        "schema_version": SCHEMA_VERSION,
        "structural_score_specification": STRUCTURAL_SCORE_SPECIFICATION,
        "protein_dna_specification": PROTEIN_DNA_SPECIFICATION,
        "dna_contact_geometry_specification": DNA_CONTACT_GEOMETRY_SPECIFICATION,
        "foldx_dna_contact_specification": FOLDX_DNA_CONTACT_SPECIFICATION,
        "foldx_protein_dna_complex_specification": (
            FOLDX_PROTEIN_DNA_COMPLEX_SPECIFICATION
        ),
        "gpn_star_specification": GPN_STAR_SPECIFICATION,
        "alphagenome_atlas_specification": (
            ALPHAGENOME_ATLAS_SPECIFICATION
        ),
        "alphamissense_import_specification": (
            ALPHAMISSENSE_IMPORT_SPECIFICATION
        ),
        "franklin_import_specification": FRANKLIN_IMPORT_SPECIFICATION,
        "frozen_v7_release": FROZEN_V7_RELEASE,
        "frozen_v7_commit_prefix": FROZEN_V7_COMMIT_PREFIX,
    }


def _run_normalize(args: argparse.Namespace) -> int:
    try:
        bundle = load_variant_input(
            args.input,
            input_format=args.input_format,
            genome_build=args.genome_build,
        )
        output = write_variant_bundle(bundle, args.out, overwrite=args.force)
    except (VariantInputError, OutputExistsError, OSError, ValueError) as exc:
        print(f"COMAVI input error: {exc}", file=sys.stderr)
        return 2

    summary = bundle.summary() | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(f"Normalized source: {summary['source_name']}")
        print(f"Input format: {summary['source_format']}")
        if summary["genome_build"]:
            print(f"Genome build: {summary['genome_build']}")
        print(
            "Identities: "
            f"{summary['protein_substitution_count']} protein substitution(s), "
            f"{summary['genomic_allele_count']} genomic allele(s), "
            f"{summary['transcript_consequence_count']} transcript consequence(s), "
            f"{summary['protein_consequence_count']} protein consequence(s)"
        )
        print(
            "Input review: "
            f"{summary['error_count']} error(s), "
            f"{summary['warning_count']} warning(s), "
            f"{summary['info_count']} informational observation(s)"
        )
        print(f"Output: {output}")
    if bundle.has_errors and not args.allow_partial:
        print(
            "Normalization output was written for review, but input errors were "
            "detected. Correct them or rerun with --allow-partial.",
            file=sys.stderr,
        )
        return 3
    return 0


def _run_structure_inspect(args: argparse.Namespace) -> int:
    try:
        bundle = inspect_mmcif(
            args.input,
            provider=args.provider,
            method=None if args.method == "auto" else args.method,
            accession=args.accession,
            assembly_id=args.assembly,
            model_number=args.model,
        )
        output = write_structure_inspection(
            bundle,
            args.out,
            overwrite=args.force,
        )
    except (
        StructureInspectionError,
        StructureOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI structure input error: {exc}", file=sys.stderr)
        return 2

    summary = bundle.summary() | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(f"Inspected structure: {summary['source_name']}")
        print(
            "Method: "
            f"{summary['method']}; assembly: "
            f"{summary['selected_assembly_id'] or 'not selected'}; "
            f"model: {summary['selected_model_number']}"
        )
        print(
            "Inventory: "
            f"{summary['component_count']} component(s), "
            f"{summary['residue_count']} modeled residue(s)"
        )
        print(
            "Preflight: "
            f"{summary['error_count']} error(s), "
            f"{summary['warning_count']} warning(s), "
            f"{summary['info_count']} informational observation(s)"
        )
        print(f"Output: {output}")
    if bundle.has_errors and not args.allow_partial:
        print(
            "Structure output was written for review, but preflight errors were "
            "detected. Correct them or rerun with --allow-partial.",
            file=sys.stderr,
        )
        return 3
    return 0


def _run_structure_extract_references(args: argparse.Namespace) -> int:
    try:
        bundle = extract_mmcif_reference_segments(
            args.input,
            inspection_directory=args.inspection,
            component_ids=args.components,
        )
        output = write_reference_extraction(
            bundle,
            args.out,
            overwrite=args.force,
        )
    except (
        ReferenceMappingError,
        StructureInspectionError,
        ReferenceExtractionOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI reference-extraction error: {exc}", file=sys.stderr)
        return 2

    summary = bundle.summary() | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(f"Extracted references for: {summary['structure_id']}")
        print(
            "Segments: "
            f"{summary['reference_segment_count']} extracted for "
            f"{summary['selected_component_count']} selected component(s)"
        )
        print(
            "Extraction review: "
            f"{summary['error_count']} error(s), "
            f"{summary['warning_count']} warning(s), "
            f"{summary['info_count']} informational observation(s)"
        )
        print(f"Output: {output}")
    if bundle.has_errors and not args.allow_partial:
        print(
            "Reference extraction was written for review, but one or more "
            "selected components are blocked. Supply reviewed references or "
            "rerun with --allow-partial.",
            file=sys.stderr,
        )
        return 3
    return 0


def _run_structure_map(args: argparse.Namespace) -> int:
    try:
        bundle = map_structure_references(
            args.inspection,
            reference_fasta=args.fasta,
            assignments_csv=args.assignments,
        )
        output = write_reference_mapping(
            bundle,
            args.out,
            overwrite=args.force,
        )
    except (
        ReferenceMappingError,
        StructureInspectionError,
        MappingOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI reference-mapping error: {exc}", file=sys.stderr)
        return 2

    summary = bundle.summary() | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(f"Mapped structure: {summary['structure_id']}")
        print(
            "Component mappings: "
            f"{summary['component_mapping_count']}; residue mappings: "
            f"{summary['residue_mapping_count']}"
        )
        print(
            "Reference identity: "
            f"{summary['exact_residue_mapping_count']} exact, "
            f"{summary['reference_mismatch_residue_count']} mismatch, "
            f"{summary['missing_residue_mapping_count']} missing, "
            f"{summary['ambiguous_residue_mapping_count']} ambiguous"
        )
        print(
            "Mapping review: "
            f"{summary['error_count']} error(s), "
            f"{summary['warning_count']} warning(s), "
            f"{summary['info_count']} informational observation(s)"
        )
        print(f"Output: {output}")
    if bundle.has_errors and not args.allow_partial:
        print(
            "Reference-mapping output was written for review, but mapping errors "
            "were detected. Correct them or rerun with --allow-partial.",
            file=sys.stderr,
        )
        return 3
    return 0


def _run_structure_assemble(args: argparse.Namespace) -> int:
    try:
        bundle = realize_biological_assembly(
            args.input,
            args.inspection,
            maximum_instances=args.max_instances,
        )
        output = write_assembly_realization(
            bundle,
            args.out,
            overwrite=args.force,
        )
    except (
        StructureInspectionError,
        AssemblyOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI biological-assembly error: {exc}", file=sys.stderr)
        return 2

    summary = bundle.summary() | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(
            f"Realized assembly: {summary['assembly_id']} for "
            f"{summary['structure_id']}"
        )
        print(
            "Components: "
            f"{summary['assembly_component_count']} physical copy/copies; "
            f"{summary['transformed_component_count']} transformed"
        )
        print(
            "Assembly review: "
            f"{summary['error_count']} error(s), "
            f"{summary['warning_count']} warning(s), "
            f"{summary['info_count']} informational observation(s)"
        )
        print(f"Output: {output}")
    if bundle.has_errors and not args.allow_partial:
        print(
            "Assembly output was written for review, but realization errors were "
            "detected. Correct them or rerun with --allow-partial.",
            file=sys.stderr,
        )
        return 3
    return 0


def _run_structure_prepare_view(args: argparse.Namespace) -> int:
    try:
        artifacts = prepare_analysis_view(
            args.input,
            args.inspection,
            args.assembly,
            args.mapping,
            args.spec,
        )
        output = write_prepared_analysis_view(
            artifacts,
            args.out,
            overwrite=args.force,
        )
    except (
        AnalysisViewPreparationError,
        AnalysisViewOutputExistsError,
        StructureInspectionError,
        ReferenceMappingError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI analysis-view error: {exc}", file=sys.stderr)
        return 2

    prepared = artifacts.prepared_view
    summary = prepared.summary() | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(f"Prepared view: {summary['view_name']} ({summary['view_id']})")
        print(
            "Export: "
            f"{summary['included_component_count']} component(s), "
            f"{summary['pdb_atom_count']} atom(s), "
            f"status={summary['view_status']}"
        )
        print(
            "View review: "
            f"{summary['error_count']} error(s), "
            f"{summary['warning_count']} warning(s), "
            f"{summary['info_count']} informational observation(s)"
        )
        print(f"PDB emitted: {prepared.pdb_sha256 is not None}")
        print(f"Output: {output}")
    if prepared.has_errors and not args.allow_partial:
        print(
            "The view review bundle was written, but the view is blocked and no "
            "PDB was emitted. Correct it or rerun with --allow-partial.",
            file=sys.stderr,
        )
        return 3
    return 0


def _run_foldx_inspect(args: argparse.Namespace) -> int:
    try:
        bundle = inspect_foldx_runtime(
            args.binary,
            rotabase=args.rotabase,
            timeout_seconds=args.timeout,
            output_limit_bytes=args.output_limit,
        )
        output = write_foldx_inspection(
            bundle,
            args.out,
            overwrite=args.force,
        )
    except (
        FoldXInspectionError,
        FoldXOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI FoldX inspection error: {exc}", file=sys.stderr)
        return 2

    summary = bundle.runtime.summary() | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(
            f"FoldX runtime: {summary['reported_version'] or 'version unknown'}; "
            f"compatibility: {summary['compatibility_status']}"
        )
        print(
            "Capabilities: "
            f"base commands={summary['base_commands_ready']}, "
            f"DNA surface={summary['dna_capable']}, "
            f"rotabase strategy={summary['rotabase_strategy']}"
        )
        print(
            "Execution gates: "
            f"metadata prerequisites={summary['runtime_prerequisites_ready']}, "
            f"base smoke test={summary['scoring_smoke_tested']}, "
            f"execution ready={summary['execution_ready']}, "
            f"DNA smoke test={summary['dna_scoring_smoke_tested']}, "
            f"DNA execution ready={summary['dna_execution_ready']}"
        )
        print(
            "Inspection review: "
            f"{summary['error_count']} error(s), "
            f"{summary['warning_count']} warning(s), "
            f"{summary['info_count']} informational observation(s)"
        )
        print(f"Output: {output}")
    if bundle.runtime.has_errors and not args.allow_incomplete:
        print(
            "FoldX metadata was written for review, but compatibility errors were "
            "detected. Correct them or rerun with --allow-incomplete.",
            file=sys.stderr,
        )
        return 3
    return 0


def _run_foldx_protein(args: argparse.Namespace) -> int:
    binary = args.binary or os.environ.get("FOLDX_BINARY")
    if not binary:
        print(
            "COMAVI FoldX execution error: --binary or FOLDX_BINARY is required",
            file=sys.stderr,
        )
        return 2
    try:
        outcome = run_foldx_protein(
            prepared_view_directory=args.view,
            runtime_directory=args.runtime,
            binary=binary,
            specification_path=args.spec,
            output_directory=args.out,
            rotabase=args.rotabase,
            timeout_seconds=args.timeout,
            output_limit_bytes=args.output_limit,
            overwrite=args.force,
            resume=args.resume,
        )
    except (
        FoldXExecutionError,
        FoldXExecutionOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI FoldX execution error: {exc}", file=sys.stderr)
        return 2

    summary = outcome.summary | {
        "output_directory": str(outcome.output_directory),
        "resumed": outcome.resumed,
    }
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(
            f"FoldX protein run: {summary['run_id']}; "
            f"status={summary['status']}; resumed={summary['resumed']}"
        )
        print(
            "Evidence: "
            f"{summary['command_count']} command(s), "
            f"{summary['observation_count']} observation(s), "
            f"{summary['result_count']} result(s)"
        )
        print(
            "Execution review: "
            f"{summary['error_count']} error(s), "
            f"{summary['warning_count']} warning(s), "
            f"{summary['info_count']} informational observation(s)"
        )
        print(f"Output: {outcome.output_directory}")
    if summary.get("status") != "success" and not args.allow_failure:
        print(
            "The execution audit bundle was written, but one or more requested "
            "results failed. Correct the issue or rerun with --allow-failure "
            "when the nonzero status is expected.",
            file=sys.stderr,
        )
        return 3
    return 0



def _run_foldx_verify_historical(args: argparse.Namespace) -> int:
    try:
        outcome = verify_historical_context(
            args.context,
            args.out,
            overwrite=args.force,
        )
    except (
        FoldXExecutionError,
        FoldXExecutionOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI historical FoldX verification error: {exc}", file=sys.stderr)
        return 2

    summary = outcome.summary | {"output_directory": str(outcome.output_directory)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(
            f"Historical FoldX context: {summary['context_id']}; "
            f"status={summary['status']}"
        )
        print(
            "Recovered evidence: "
            f"{summary['checksums_verified']} checksum(s), "
            f"metrics={summary['metrics']}"
        )
        print(
            "Historical runtime identity: "
            f"exact binary hash known={summary['executed_binary_sha256_known']}"
        )
        print(f"Output: {outcome.output_directory}")
    if summary.get("status") == "fail":
        print(
            "The report was written, but the captured historical context failed "
            "one or more integrity or numerical checks.",
            file=sys.stderr,
        )
        return 3
    if summary.get("status") == "review_required" and not args.allow_review:
        print(
            "The report was written and numerical checks passed, but provenance "
            "warnings require review. Rerun with --allow-review only after "
            "accepting those limitations.",
            file=sys.stderr,
        )
        return 3
    return 0


def _run_foldx_attest_protein_runtime(args: argparse.Namespace) -> int:
    binary = args.binary or os.environ.get("FOLDX_BINARY")
    if not binary:
        print(
            "COMAVI FoldX attestation error: --binary or FOLDX_BINARY is required",
            file=sys.stderr,
        )
        return 2
    try:
        outcome = attest_foldx_protein_runtime(
            fixture_directory=args.fixture,
            binary=binary,
            rotabase=args.rotabase,
            repeats=args.repeats,
            expected_tolerance=args.expected_tolerance,
            repeat_tolerance=args.repeat_tolerance,
            timeout_seconds=args.timeout,
            output_limit_bytes=args.output_limit,
            output_directory=args.out,
            overwrite=args.force,
        )
    except (
        FoldXExecutionError,
        FoldXExecutionOutputExistsError,
        FoldXInspectionError,
        FoldXOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI FoldX attestation error: {exc}", file=sys.stderr)
        return 2

    summary = outcome.summary | {"output_directory": str(outcome.output_directory)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(
            f"FoldX protein-runtime attestation: {summary['attestation_id']}; "
            f"status={summary['status']}"
        )
        print(
            "Execution gates: "
            f"fresh={summary['fresh_execution_observed']}, "
            f"repeatable/attested={summary['runtime_execution_attested']}, "
            f"historical parity={summary['historical_parity_established']}, "
            f"scientifically validated={summary['scientifically_validated']}"
        )
        print(f"Metrics: {summary['metrics']}")
        print(f"Output: {outcome.output_directory}")
    if summary.get("status") == "fail":
        print(
            "The attestation bundle was written, but fresh execution, "
            "repeatability, or result extraction failed.",
            file=sys.stderr,
        )
        return 3
    if summary.get("status") == "review_required" and not args.allow_review:
        print(
            "Fresh execution completed, but compatibility or historical-parity "
            "warnings require review. Rerun with --allow-review only after "
            "accepting those limitations.",
            file=sys.stderr,
        )
        return 3
    return 0


def _run_dna_contacts(args: argparse.Namespace) -> int:
    try:
        parameters = ProteinDNAGeometryParameters(
            direct_contact_cutoff_angstrom=args.direct_cutoff,
            nearby_cutoff_angstrom=args.nearby_cutoff,
            polar_close_contact_cutoff_angstrom=args.polar_cutoff,
            salt_bridge_compatible_cutoff_angstrom=args.salt_bridge_cutoff,
            include_hydrogens=args.include_hydrogens,
        )
        bundle = analyze_protein_dna_contacts(args.view, parameters=parameters)
        output = write_protein_dna_geometry(
            bundle,
            args.out,
            overwrite=args.force,
        )
    except (
        ProteinDNAGeometryError,
        ProteinDNAGeometryOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI protein-DNA geometry error: {exc}", file=sys.stderr)
        return 2

    summary = bundle.result.summary() | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(
            f"Protein-DNA geometry: {summary['geometry_id']}; "
            f"status={summary['status']}"
        )
        print(
            "Geometry evidence: "
            f"{summary['contact_pair_count']} direct atom pair(s), "
            f"{summary['residue_summary_count']} target residue(s), "
            f"{summary['nucleotide_summary_count']} nucleotide(s)"
        )
        print(
            "Review: "
            f"{summary['error_count']} error(s), "
            f"{summary['warning_count']} warning(s), "
            f"{summary['info_count']} informational observation(s)"
        )
        print(f"Output: {output}")
    if summary.get("status") == "blocked":
        return 3
    if summary.get("status") == "review_required" and not args.allow_review:
        print(
            "The geometry bundle was written, but warnings require review. "
            "Rerun with --allow-review only after accepting those limitations.",
            file=sys.stderr,
        )
        return 3
    return 0


def _run_dna_verify_foldx_contact_capture(
    args: argparse.Namespace,
) -> int:
    try:
        outcome = verify_foldx_dnacontact_capture(
            args.capture,
            prepared_view_directory=args.view,
            geometry_directory=args.geometry,
            output_directory=args.out,
            overwrite=args.force,
        )
    except (
        FoldXDNAContactError,
        FoldXDNAContactOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI FoldX DNAContact verification error: {exc}", file=sys.stderr)
        return 2

    summary = outcome.summary | {"output_directory": outcome.output_directory}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(
            f"FoldX DNAContact verification: {summary['result_id']}; "
            f"status={summary['status']}"
        )
        print(
            "Target membership: "
            f"prepared={summary['target_prepared_contact_count']}, "
            f"repaired={summary['target_repaired_contact_count']}, "
            f"Jaccard={summary['target_raw_repaired_jaccard']}"
        )
        print(
            "Review: "
            f"{summary['error_count']} error(s), "
            f"{summary['warning_count']} warning(s), "
            f"{summary['info_count']} informational observation(s)"
        )
        print(f"Output: {outcome.output_directory}")
    if summary.get("status") == "blocked":
        return 3
    if summary.get("status") == "review_required" and not args.allow_review:
        print(
            "The verification bundle was written, but prepared-versus-repaired "
            "or geometry-comparison warnings require review. Rerun with "
            "--allow-review only after accepting those limitations.",
            file=sys.stderr,
        )
        return 3
    return 0


def _run_dna_verify_foldx_complex_capture(
    args: argparse.Namespace,
) -> int:
    try:
        outcome = verify_foldx_complex_capture(
            args.capture,
            prepared_view_directory=args.view,
            output_directory=args.out,
            overwrite=args.force,
        )
    except (
        FoldXDNAContactError,
        FoldXDNAContactOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(
            f"COMAVI FoldX protein-DNA verification error: {exc}",
            file=sys.stderr,
        )
        return 2

    summary = outcome.summary | {"output_directory": outcome.output_directory}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(
            f"FoldX protein-DNA verification: {summary['result_id']}; "
            f"status={summary['status']}"
        )
        print(
            "Grouping contract: "
            f"automatic/explicit equivalent="
            f"{summary['automatic_explicit_equivalent']}"
        )
        print(
            "Coordinate sensitivity: "
            f"prepared={summary['prepared_interaction_energy']}, "
            f"repaired={summary['repaired_interaction_energy']}, "
            f"change={summary['interaction_energy_change']}, "
            f"interface Jaccard={summary['interface_jaccard']}"
        )
        print(
            "Review: "
            f"{summary['error_count']} error(s), "
            f"{summary['warning_count']} warning(s), "
            f"{summary['info_count']} informational observation(s)"
        )
        print(f"Output: {outcome.output_directory}")
    if summary.get("status") == "failed":
        return 3
    if summary.get("status") == "review_required" and not args.allow_review:
        print(
            "The verification bundle was written, but RepairPDB or interface "
            "sensitivity requires review. Rerun with --allow-review only after "
            "accepting those limitations.",
            file=sys.stderr,
        )
        return 3
    return 0



def _annotation_exit_code(summary: dict[str, object], allow_unavailable: bool) -> int:
    status_counts = summary.get("status_counts")
    if not isinstance(status_counts, dict):
        return 2
    success = int(status_counts.get("success", 0))
    errors = int(status_counts.get("provider_error", 0))
    unavailable = sum(
        int(status_counts.get(name, 0))
        for name in (
            "not_available",
            "unsupported_variant_type",
            "requires_genomic_allele",
            "missing_credentials",
            "rate_limited",
        )
    )
    if errors:
        return 3
    if success == 0 and unavailable and not allow_unavailable:
        return 3
    return 0


def _print_annotation_summary(summary: dict[str, object]) -> None:
    print(
        f"Annotation provider: {summary['provider']} "
        f"({summary['dataset_revision']})"
    )
    print(
        f"Results: {summary['result_count']}; "
        f"statuses={summary['status_counts']}"
    )
    print(
        "Review: "
        f"{summary['error_count']} error(s), "
        f"{summary['warning_count']} warning(s), "
        f"{summary['info_count']} informational observation(s)"
    )
    print(f"Output: {summary['output_directory']}")


def _run_annotate_gpn_star(args: argparse.Namespace) -> int:
    try:
        alleles = load_verified_genomic_alleles(args.variants)
        bundle = annotate_gpn_star(
            alleles,
            input_manifest_sha256=alleles.manifest_sha256,
            score_sets=score_sets_from_names(args.score_set),
            source_root=args.source_root,
            source_format=args.source_format,
        )
        output = write_annotation_bundle(bundle, args.out, overwrite=args.force)
    except (
        AnnotationError,
        AnnotationOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI GPN-Star annotation error: {exc}", file=sys.stderr)
        return 2
    summary = bundle.summary() | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        _print_annotation_summary(summary)
    return _annotation_exit_code(summary, args.allow_unavailable)


def _run_annotate_clinvar(args: argparse.Namespace) -> int:
    try:
        alleles = load_verified_genomic_alleles(args.variants)
        bundle = annotate_clinvar(
            alleles,
            input_manifest_sha256=alleles.manifest_sha256,
            timeout_seconds=args.timeout,
            api_key=os.environ.get("NCBI_API_KEY") or None,
            retrieved_on=args.retrieved_on,
        )
        output = write_annotation_bundle(bundle, args.out, overwrite=args.force)
    except (
        AnnotationError,
        AnnotationOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI ClinVar annotation error: {exc}", file=sys.stderr)
        return 2
    summary = bundle.summary() | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        _print_annotation_summary(summary)
    return _annotation_exit_code(summary, args.allow_unavailable)


def _run_annotate_alphagenome(args: argparse.Namespace) -> int:
    try:
        alleles = load_verified_genomic_alleles(args.variants)
        kwargs: dict[str, object] = {}
        if args.scorer:
            kwargs["requested_scorers"] = tuple(args.scorer)
        bundle = annotate_alphagenome_atlas(
            alleles,
            input_manifest_sha256=alleles.manifest_sha256,
            ontology_terms=tuple(args.ontology_term or ()),
            api_key=args.api_key,
            timeout_seconds=args.timeout,
            max_results_per_variant=args.max_results_per_variant,
            **kwargs,
        )
        output = write_annotation_bundle(bundle, args.out, overwrite=args.force)
    except (
        AnnotationError,
        AnnotationOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI AlphaGenome annotation error: {exc}", file=sys.stderr)
        return 2
    summary = bundle.summary() | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        _print_annotation_summary(summary)
    return _annotation_exit_code(summary, args.allow_unavailable)



def _run_annotate_alphamissense_import(args: argparse.Namespace) -> int:
    try:
        substitutions = load_verified_protein_substitutions(args.variants)
        bundle = annotate_alphamissense_import(
            substitutions,
            args.source,
            input_manifest_sha256=substitutions.manifest_sha256,
        )
        output = write_annotation_bundle(bundle, args.out, overwrite=args.force)
    except (
        AnnotationError,
        AnnotationOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI AlphaMissense import error: {exc}", file=sys.stderr)
        return 2
    summary = bundle.summary() | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        _print_annotation_summary(summary)
    return _annotation_exit_code(summary, args.allow_unavailable)


def _run_annotate_franklin_import(args: argparse.Namespace) -> int:
    try:
        substitutions = load_verified_protein_substitutions(args.variants)
        bundle = annotate_franklin_import(
            substitutions,
            args.source,
            input_manifest_sha256=substitutions.manifest_sha256,
        )
        output = write_annotation_bundle(bundle, args.out, overwrite=args.force)
    except (
        AnnotationError,
        AnnotationOutputExistsError,
        OSError,
        ValueError,
    ) as exc:
        print(f"COMAVI Franklin import error: {exc}", file=sys.stderr)
        return 2
    summary = bundle.summary() | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        _print_annotation_summary(summary)
    return _annotation_exit_code(summary, args.allow_unavailable)


def _run_benchmark_drift_audit(args: argparse.Namespace) -> int:
    try:
        audit = audit_benchmark_drift(
            args.repository,
            baseline=args.baseline,
        )
        output = write_benchmark_drift_audit(
            audit,
            args.out,
            overwrite=args.force,
        )
    except (BenchmarkAuditError, OSError, ValueError) as exc:
        print(f"COMAVI benchmark drift audit error: {exc}", file=sys.stderr)
        return 2
    summary = {
        key: audit[key]
        for key in (
            "baseline_ref",
            "baseline_commit",
            "head_commit",
            "branch",
            "committed_change_count",
            "shared_calculation_engine_changed",
            "chd_public_execution_surface_changed",
            "benchmark_execution_surface_changed",
            "benchmark_analysis_or_results_changed",
            "working_tree_dirty",
            "conclusion",
        )
    } | {"output_directory": str(output)}
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print("COMAVI benchmark drift audit")
        print(f"Baseline: {summary['baseline_ref']} ({summary['baseline_commit']})")
        print(f"Current:  {summary['head_commit']} ({summary['branch']})")
        print(summary["conclusion"])
        print(f"Output: {output}")
    return 3 if audit["shared_calculation_engine_changed"] else 0


def _run_doctor(args: argparse.Namespace) -> int:
    foldx_binary = os.environ.get("FOLDX_BINARY")
    key_present = bool(os.environ.get(ALPHAGENOME_API_KEY_ENV))
    polars_version = installed_polars_version()
    alphagenome_installed = importlib.util.find_spec("alphagenome") is not None
    gpn_capability: dict[str, object] = {
        "available": polars_version_is_validated(polars_version),
        "polars_version": polars_version,
        "status": (
            "installed_requires_live_sentinel_test"
            if polars_version_is_validated(polars_version)
            else (
                "unsupported_polars_version"
                if polars_version is not None
                else "install_optional_annotations_extra"
            )
        ),
    }
    live_gpn_status: str | None = None
    if args.live_gpn_star:
        try:
            live_probe = probe_gpn_star_remote()
        except AnnotationError as exc:
            live_probe = {
                "status": "fail",
                "failure_reason": str(exc),
                "score_sets": [],
            }
        live_gpn_status = str(live_probe.get("status", "fail"))
        gpn_capability["live_probe"] = live_probe
        gpn_capability["available"] = live_gpn_status == "pass"
        gpn_capability["status"] = (
            "live_model_specific_sentinels_passed"
            if live_gpn_status == "pass"
            else "live_model_specific_sentinel_failed"
        )

    report = {
        "engine_version": ENGINE_VERSION,
        "python_version": sys.version.split()[0],
        "capabilities": {
            "cryo_em_mmcif": {"available": True, "status": "validated_on_6LTJ"},
            "dna_contact_geometry": {"available": True, "status": "validated_on_6LTJ"},
            "foldx_protein": {
                "configured": bool(foldx_binary),
                "path_disclosed": False,
                "status": "inspect_runtime_before_scoring",
            },
            "gpn_star_remote": gpn_capability,
            "alphamissense_import": {
                "available": True,
                "status": "ready_for_exact_local_export",
            },
            "franklin_import": {
                "available": True,
                "status": "ready_for_exact_local_export",
            },
            "alphagenome_atlas": {
                "package_installed": alphagenome_installed,
                "api_key_present": key_present,
                "api_key_value_disclosed": False,
                "status": (
                    "ready"
                    if alphagenome_installed and key_present
                    else "optional_dependency_or_credentials_missing"
                ),
            },
            "mutant_protein_dna_energy": {
                "available": False,
                "status": "scientific_validation_required",
            },
        },
    }
    if args.json:
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        print(f"COMAVI doctor: {ENGINE_VERSION}")
        for name, details in report["capabilities"].items():
            print(f"- {name}: {details['status']}")
    return 3 if args.live_gpn_star and live_gpn_status != "pass" else 0


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.command == "schema-info":
        print(json.dumps(_schema_info(), indent=2, sort_keys=True))
        return 0
    if args.command == "normalize":
        return _run_normalize(args)
    if args.command == "audit" and args.audit_command == "benchmark-drift":
        return _run_benchmark_drift_audit(args)
    if args.command == "doctor":
        return _run_doctor(args)
    if args.command == "annotate" and args.annotation_command == "gpn-star":
        return _run_annotate_gpn_star(args)
    if args.command == "annotate" and args.annotation_command == "clinvar":
        return _run_annotate_clinvar(args)
    if (
        args.command == "annotate"
        and args.annotation_command == "alphagenome-atlas"
    ):
        return _run_annotate_alphagenome(args)
    if (
        args.command == "annotate"
        and args.annotation_command == "alphamissense-import"
    ):
        return _run_annotate_alphamissense_import(args)
    if (
        args.command == "annotate"
        and args.annotation_command == "franklin-import"
    ):
        return _run_annotate_franklin_import(args)
    if args.command == "structure" and args.structure_command == "inspect":
        return _run_structure_inspect(args)
    if (
        args.command == "structure"
        and args.structure_command == "extract-references"
    ):
        return _run_structure_extract_references(args)
    if args.command == "structure" and args.structure_command == "map":
        return _run_structure_map(args)
    if args.command == "structure" and args.structure_command == "assemble":
        return _run_structure_assemble(args)
    if args.command == "structure" and args.structure_command == "prepare-view":
        return _run_structure_prepare_view(args)
    if args.command == "foldx" and args.foldx_command == "inspect":
        return _run_foldx_inspect(args)
    if args.command == "foldx" and args.foldx_command == "run-protein":
        return _run_foldx_protein(args)
    if args.command == "foldx" and args.foldx_command == "verify-historical":
        return _run_foldx_verify_historical(args)
    if args.command == "foldx" and args.foldx_command == "attest-protein-runtime":
        return _run_foldx_attest_protein_runtime(args)
    if args.command == "dna" and args.dna_command == "contacts":
        return _run_dna_contacts(args)
    if (
        args.command == "dna"
        and args.dna_command == "verify-foldx-contact-capture"
    ):
        return _run_dna_verify_foldx_contact_capture(args)
    if (
        args.command == "dna"
        and args.dna_command == "verify-foldx-complex-capture"
    ):
        return _run_dna_verify_foldx_complex_capture(args)
    if args.command == "dna" and args.dna_command == "binding-beta1":
        return _run_dna_binding_beta1(args)
    if args.command == "run":
        return _run_v9_monomer(args)
    if args.command == "features":
        return _run_v9_features(args)
    if args.command == "summarize":
        return _run_v9_summarize(args)
    if args.command == "ui":
        return _run_v9_ui(args)
    if args.command == "multimer":
        return _run_v9_multimer(args)

    parser.print_help()
    return 0


def _run_v9_monomer(args: argparse.Namespace) -> int:
    from .monomer import run_monomer_evaluation

    if args.structure_path is None and not args.uniprot_id:
        print("comavi run --mode monomer requires either --structure or --uniprot", file=sys.stderr)
        return 2
    geom_only = bool(args.geometry_only or args.foldx is None)
    try:
        res = run_monomer_evaluation(
            args.variants,
            structure_path=args.structure_path,
            uniprot_id=args.uniprot_id,
            chain_id=args.chain,
            foldx_binary=args.foldx,
            geometry_only=geom_only,
            number_of_runs=args.runs,
            is_alphafold=not args.experimental,
            offline=args.offline,
            feature_json=args.feature_json,
            out_dir=args.out,
        )
    except Exception as exc:
        print(f"comavi run --mode monomer failed: {exc}", file=sys.stderr)
        return 1
    if args.json:
        print(json.dumps(res.to_dict(), indent=2))
    else:
        print(
            f"COMAVI {ENGINE_VERSION} [scope={res.evaluation_scope}, "
            f"ppi_interfaces_evaluated={res.ppi_interfaces_evaluated}]: "
            f"{sum(1 for r in res.records if r.evaluable)}/{len(res.records)} evaluable"
        )
    return 0


def _run_v9_features(args: argparse.Namespace) -> int:
    from .features import annotate_variant_features

    ann = annotate_variant_features(
        position=args.position,
        structure=args.structure,
        chain_id=args.chain,
        uniprot_id=args.uniprot_id,
        plddt=args.plddt,
        offline=args.offline,
        feature_json=args.feature_json,
    )
    if args.json:
        print(json.dumps(ann.to_dict(), indent=2))
    else:
        print(
            f"pos={ann.position} metal_coordinating={ann.metal_coordinating} "
            f"source={ann.metal_flag_source} motifs={len(ann.idr_functional_motifs)}"
        )
    return 0


def _run_v9_summarize(args: argparse.Namespace) -> int:
    import pandas as pd

    from .summarize import MixedBackendError, collapse_variant_results, write_collapsed_summary

    try:
        df = pd.read_csv(args.input_csv)
        collapsed = collapse_variant_results(
            df,
            qc_strict=not args.no_qc_strict,
            allow_mixed_backends=bool(getattr(args, "allow_mixed_backends", False)),
        )
        written = write_collapsed_summary(
            collapsed,
            args.out_csv,
            json_path=args.json_out,
            markdown_path=args.md_out,
        )
    except MixedBackendError as exc:
        print(f"comavi summarize refused (mixed backend/mode): {exc}", file=sys.stderr)
        return 2
    except Exception as exc:
        print(f"comavi summarize failed: {exc}", file=sys.stderr)
        return 1
    if args.json:
        records = json.loads(collapsed.to_json(orient="records"))
        print(json.dumps({"written": written, "n_variants": len(collapsed), "records": records}, indent=2))
    else:
        print(f"COMAVI {ENGINE_VERSION} summarize: collapsed {len(df)} rows -> {len(collapsed)} variants ({written['csv']})")
    return 0


def _run_v9_ui(args: argparse.Namespace) -> int:
    import subprocess

    from .ui import UI_INSTALL_HINT, build_streamlit_launch_command, is_streamlit_available

    if not is_streamlit_available():
        print(UI_INSTALL_HINT, file=sys.stderr)
        return 2
    cmd = build_streamlit_launch_command(port=args.port, headless=args.headless)
    completed = subprocess.run(cmd, check=False)
    return int(completed.returncode)


def _energy_cutoff_arg(value: str) -> float:
    from .multimer import validate_energy_cutoff

    try:
        return validate_energy_cutoff(value)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(str(exc)) from exc


def _run_v9_multimer(args: argparse.Namespace) -> int:
    from .multimer import MultimerRunConfig, run_multimer_pipeline
    from .ui import detect_sidecar_open_ddg_python

    partners = [c.strip() for c in str(args.partner_chains).split(",") if c.strip()]
    py_bin = args.open_ddg_python
    if py_bin is None and args.backend_name == "stab_ddg":
        detected = detect_sidecar_open_ddg_python()
        py_bin = Path(detected) if detected else None

    try:
        cfg = MultimerRunConfig(
            structure_path=args.structure_path,
            target_chain=args.target_chain,
            partner_chains=partners,
            variants=args.variants,
            gene=args.gene,
            system_name=args.system_name,
            uniprot_id=args.uniprot_id,
            backend_name=args.backend_name,
            open_ddg_python=py_bin,
            foldx_binary=args.foldx_binary,
            cofactor_mode=args.cofactor_mode,
            replicates=args.replicates,
            offline=bool(args.offline),
            energy_cutoff_kcal=args.energy_cutoff_kcal,
        )
        res = run_multimer_pipeline(cfg)
        if args.out_csv is not None:
            res.write_csv(args.out_csv)
    except Exception as exc:
        print(f"comavi multimer failed: {exc}", file=sys.stderr)
        return 2

    if args.json:
        print(json.dumps(res.to_dict(), indent=2))
    else:
        print(
            f"COMAVI {ENGINE_VERSION} multimer [{res.energy_backend}] | "
            f"system={res.system} | target={res.target_chain} vs partners={','.join(res.partner_chains)} | "
            f"variants={len(res.records)} | cutoff={res.energy_cutoff_kcal:g} kcal/mol | "
            f"isds_v1_eligible={res.isds_v1_eligible}"
        )
        if args.out_csv is not None:
            print(f"Wrote: {args.out_csv}")
    return 0


def _run_dna_binding_beta1(args: argparse.Namespace) -> int:
    from .dna.binding_axis import (
        DnaAxisDisabledError,
        DnaAxisError,
        DnaAxisMode,
        DnaBindingSpecification,
        compute_dna_binding_axis,
    )

    match = re.fullmatch(r"([A-Z])(-?\d+[A-Z]?)([A-Z])", args.mutation.strip())
    if match is None:
        print(f"invalid --mutation: {args.mutation!r} (expected e.g. R183A)",
              file=sys.stderr)
        return 2
    if args.out.exists():
        print(f"output already exists: {args.out}", file=sys.stderr)
        return 2
    try:
        spec = DnaBindingSpecification(
            variant_id=args.variant_id,
            protein_chains=args.protein_chains,
            dna_chains=args.dna_chains,
            wild_type_residue=match.group(1),
            residue_number=match.group(2),
            mutant_residue=match.group(3),
            mutated_chains=args.mutated_chains,
            coordinate_state=args.coordinate_state,
            number_of_runs=args.runs,
        )
        result = compute_dna_binding_axis(
            spec,
            view_pdb=args.pdb,
            binary=args.foldx,
            enabled=args.enable_dna_axis_beta1,
            mode=DnaAxisMode.VALIDATION if args.validation_run else DnaAxisMode.PRODUCTION,
            adjudication_path=args.adjudication,
            rotabase=args.rotabase,
            repaired_view_supplied=args.repaired_view_supplied,
        )
    except DnaAxisDisabledError as exc:
        print(f"dna-axis-beta1 refused: {exc}", file=sys.stderr)
        return 3
    except (DnaAxisError, FoldXExecutionError) as exc:
        print(f"dna-axis-beta1 failed: {exc}", file=sys.stderr)
        return 1
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out.write_text(json.dumps(result.to_json(), indent=2, sort_keys=True) + "\n",
                        encoding="utf-8")
    if result.flag is not None:
        call = {True: "predicted weaker DNA binding", False: "no predicted change",
                None: "not reported"}[result.flag.predicted_weaker_dna_binding]
        print(f"{spec.variant_id}: {result.flag.status}: {call} "
              f"({result.interpretation}; magnitudes withheld)")
        return 0
    print(
        f"{spec.variant_id}: dna_binding {result.dna_binding_ddg:+.3f} "
        f"± {result.dna_binding_ddg_sd:.3f} kcal/mol ({result.interpretation})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
