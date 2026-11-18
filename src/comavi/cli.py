"""Command-line interface for the active COMAVI v8 package."""

from __future__ import annotations

import argparse
import json
import os
import sys
from collections.abc import Sequence
from pathlib import Path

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
    DNA_CONTACT_GEOMETRY_SPECIFICATION,
    ENGINE_VERSION,
    FOLDX_DNA_CONTACT_SPECIFICATION,
    FOLDX_PROTEIN_DNA_COMPLEX_SPECIFICATION,
    FROZEN_V7_COMMIT_PREFIX,
    FROZEN_V7_RELEASE,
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


def main(argv: Sequence[str] | None = None) -> int:
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.command == "schema-info":
        print(json.dumps(_schema_info(), indent=2, sort_keys=True))
        return 0
    if args.command == "normalize":
        return _run_normalize(args)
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

    parser.print_help()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
