#!/usr/bin/env python3
"""Prepare the pinned 6LTJ BAF study views and DNA-geometry baseline.

This workflow is intentionally study-specific. It resolves human-readable
mmCIF asym IDs against each verified source instead of committing opaque
component IDs that change when the exact source bytes change (for example,
compressed versus uncompressed archive files).
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import shutil
import sys
import tempfile
from pathlib import Path
from typing import Any

from comavi.dna import analyze_protein_dna_contacts, write_protein_dna_geometry
from comavi.domain import StructureProvider
from comavi.structures import (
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
from comavi.version import ENGINE_VERSION, SCHEMA_VERSION

_SCOPE = "baf_chd_6ltj_preflight_v1"
_MANIFEST = "baf_6ltj_study_manifest.json"
_SUMMARY = "baf_6ltj_study_summary.json"
_DEFAULT_LOCK = Path(__file__).resolve().parent / "structures" / "6LTJ.lock.json"
_REFERENCE_ASYM_IDS = tuple("ABCDEFGHIJK")
_VIEW_NAMES = (
    "cbaf_arp_smarca4",
    "cbaf_arp_actl6a",
    "cbaf_arp_actb",
    "cbaf_atpase_nucleosome_smarca4",
)


class BAF6LTJPreparationError(ValueError):
    """Raised when the pinned study workflow cannot be completed safely."""


def prepare_6ltj_study(
    source_mmcif: str | Path,
    output_directory: str | Path,
    *,
    lock_path: str | Path = _DEFAULT_LOCK,
    overwrite: bool = False,
) -> Path:
    """Prepare all pinned 6LTJ study views atomically and verify goldens."""

    source = Path(source_mmcif)
    if not source.is_file() or source.is_symlink():
        raise BAF6LTJPreparationError(
            f"6LTJ source must be a regular file: {source}"
        )
    lock_file = Path(lock_path)
    lock = _load_lock(lock_file)
    source_sha = _sha256_file(source)
    source_kind = _match_source_hash(lock, source_sha)

    target = Path(output_directory)
    if target.is_symlink():
        raise BAF6LTJPreparationError(
            f"study output path is a symbolic link: {target}"
        )
    if target.exists():
        if not overwrite:
            raise BAF6LTJPreparationError(
                f"study output already exists: {target}; use --force to replace"
            )
        _verify_existing_bundle(target)

    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(
        tempfile.mkdtemp(prefix=f".{target.name}.staging-", dir=target.parent)
    )
    try:
        inspection = inspect_mmcif(
            source,
            provider=StructureProvider.PDB,
            accession=lock["accession"],
            assembly_id=lock["assembly_id"],
        )
        _validate_inspection(inspection.summary(), lock["expected_inspection"])
        inspection_dir = staging / "inspection"
        write_structure_inspection(inspection, inspection_dir)

        inspected_by_asym = _unique_by_source_asym(inspection.components)
        missing_reference_components = sorted(
            set(_REFERENCE_ASYM_IDS) - set(inspected_by_asym)
        )
        if missing_reference_components:
            raise BAF6LTJPreparationError(
                "6LTJ is missing required protein asym IDs: "
                + ", ".join(missing_reference_components)
            )
        reference_component_ids = [
            inspected_by_asym[asym].component.component_id
            for asym in _REFERENCE_ASYM_IDS
        ]
        extraction = extract_mmcif_reference_segments(
            source,
            inspection_directory=inspection_dir,
            component_ids=reference_component_ids,
        )
        if extraction.has_errors:
            raise BAF6LTJPreparationError(
                "selected 6LTJ reference extraction contains errors"
            )
        reference_dir = staging / "references"
        write_reference_extraction(extraction, reference_dir)

        mapping = map_structure_references(
            inspection_dir,
            reference_fasta=reference_dir / "reference_segments.fasta",
            assignments_csv=(
                reference_dir / "component_reference_assignments.csv"
            ),
        )
        if mapping.has_errors:
            raise BAF6LTJPreparationError(
                "selected 6LTJ component-to-reference mapping contains errors"
            )
        mapping_dir = staging / "mapping"
        write_reference_mapping(mapping, mapping_dir)

        assembly = realize_biological_assembly(
            source,
            inspection_directory=inspection_dir,
        )
        if assembly.has_errors:
            raise BAF6LTJPreparationError(
                "6LTJ biological-assembly realization contains errors"
            )
        assembly_dir = staging / "assembly"
        write_assembly_realization(assembly, assembly_dir)
        assembly_by_asym = _unique_by_source_asym(assembly.components)

        specifications = _build_view_specifications(assembly_by_asym)
        specification_dir = staging / "view_specifications"
        specification_dir.mkdir()
        view_summaries: dict[str, dict[str, Any]] = {}
        for name in _VIEW_NAMES:
            spec_path = specification_dir / f"{name}.json"
            _write_json(spec_path, specifications[name])
            artifacts = prepare_analysis_view(
                source,
                inspection_dir,
                assembly_dir,
                mapping_dir,
                spec_path,
            )
            if artifacts.pdb_text is None or artifacts.prepared_view.has_errors:
                raise BAF6LTJPreparationError(
                    f"6LTJ analysis view {name} was blocked"
                )
            view_dir = staging / "views" / name
            write_prepared_analysis_view(artifacts, view_dir)
            view_summary = artifacts.prepared_view.summary()
            _validate_view_summary(
                name,
                view_summary,
                lock["expected_views"][name],
            )
            view_summaries[name] = view_summary

        geometry = analyze_protein_dna_contacts(
            staging / "views" / "cbaf_atpase_nucleosome_smarca4"
        )
        if geometry.result.has_errors:
            raise BAF6LTJPreparationError(
                "6LTJ protein-DNA geometry contains errors"
            )
        geometry_dir = staging / "dna_geometry"
        write_protein_dna_geometry(geometry, geometry_dir)
        required_geometry = _required_geometry_records(geometry)
        _validate_geometry(
            geometry.result.summary(),
            required_geometry,
            lock["expected_geometry"],
        )

        summary = {
            "accession": lock["accession"],
            "assembly_id": lock["assembly_id"],
            "engine_version": ENGINE_VERSION,
            "source_file_name": source.name,
            "source_sha256": source_sha,
            "source_lock_kind": source_kind,
            "inspection": inspection.summary(),
            "reference_extraction": extraction.summary(),
            "reference_mapping": mapping.summary(),
            "assembly": assembly.summary(),
            "views": view_summaries,
            "dna_geometry": geometry.result.summary(),
            "required_dna_geometry": required_geometry,
            "study_status": "complete",
            "scientific_contract": {
                "foldx_invoked": False,
                "dna_energetics_estimated": False,
                "isds_v1_modified": False,
                "source_hash_pinned": True,
                "both_dna_strands_retained": True,
                "partners_inferred_all_versus_all": False,
            },
        }
        _write_json(staging / _SUMMARY, summary)
        hashes = _hash_tree(staging)
        manifest = {
            "engine_version": ENGINE_VERSION,
            "schema_version": SCHEMA_VERSION,
            "study_scope": _SCOPE,
            "source": {
                "name": source.name,
                "sha256": source_sha,
                "lock_name": lock_file.name,
                "lock_sha256": _sha256_file(lock_file),
                "lock_kind": source_kind,
            },
            "summary": summary,
            "output_sha256": hashes,
            "limitations": [
                "The mmCIF-declared UniProt segments are pinned archive metadata, "
                "not live transcript or isoform resolution.",
                "The geometry bundle uses wild-type heavy-atom coordinates and "
                "does not estimate mutation-induced DNA-binding energy.",
                "The three submitted SMARCA4 ATPase variants are distal from DNA "
                "under the declared DNA-contact-geometry-v1 cutoffs in 6LTJ.",
                "FoldX DNAContact and complexWithDNA are not invoked by this study "
                "preflight.",
            ],
        }
        _write_json(staging / _MANIFEST, manifest)
        if target.exists():
            shutil.rmtree(target)
        os.replace(staging, target)
    except Exception:
        shutil.rmtree(staging, ignore_errors=True)
        raise
    return target


def _build_view_specifications(
    assembly_by_asym: dict[str, Any],
) -> dict[str, dict[str, Any]]:
    """Build reviewed view JSON using source-asym selectors resolved at runtime."""

    needed = set("ABCDEFGHIJKST")
    missing = sorted(needed - set(assembly_by_asym))
    if missing:
        raise BAF6LTJPreparationError(
            "6LTJ assembly is missing required asym IDs: " + ", ".join(missing)
        )

    def component(asym: str) -> str:
        return assembly_by_asym[asym].assembly_component_id

    def requirement(
        asym: str,
        accession: str,
        position: int,
        amino_acid: str,
        label: str,
    ) -> dict[str, Any]:
        return {
            "assembly_component_id": component(asym),
            "protein_accession": accession,
            "reference_position": position,
            "expected_amino_acid": amino_acid,
            "label": label,
        }

    def partner(label: str, *asyms: str) -> dict[str, Any]:
        return {
            "label": label,
            "member_component_ids": [component(asym) for asym in asyms],
        }

    arp_components = [component(asym) for asym in ("I", "J", "K")]
    return {
        "cbaf_arp_smarca4": {
            "name": "cbaf_arp_smarca4",
            "included_component_ids": arp_components,
            "supported_axes": ["complex_folding", "protein_protein_binding"],
            "target_component_id": component("I"),
            "partner_groups": [
                partner("SMARCA4_ACTL6A", "I", "J"),
                partner("SMARCA4_ACTB", "I", "K"),
            ],
            "nucleic_acid_component_ids": [],
            "retained_nonpolymer_ids": [],
            "required_reference_residues": [
                requirement("I", "P51532", 451, "R", "SMARCA4 R451"),
                requirement("I", "P51532", 453, "T", "SMARCA4 T453"),
            ],
            "require_all_protein_mappings": True,
            "notes": [
                "Experimental cBAF ARP-module view from PDB 6LTJ; explicit "
                "partners only."
            ],
        },
        "cbaf_arp_actl6a": {
            "name": "cbaf_arp_actl6a",
            "included_component_ids": arp_components,
            "supported_axes": ["complex_folding", "protein_protein_binding"],
            "target_component_id": component("J"),
            "partner_groups": [
                partner("ACTL6A_SMARCA4", "J", "I"),
                partner("ACTL6A_ACTB", "J", "K"),
            ],
            "nucleic_acid_component_ids": [],
            "retained_nonpolymer_ids": [],
            "required_reference_residues": [
                requirement("J", "O96019", 377, "R", "ACTL6A R377")
            ],
            "require_all_protein_mappings": True,
            "notes": [
                "Canonical ACTL6A coordinates are preserved from the mmCIF "
                "reference interval 12-417."
            ],
        },
        "cbaf_arp_actb": {
            "name": "cbaf_arp_actb",
            "included_component_ids": arp_components,
            "supported_axes": ["complex_folding", "protein_protein_binding"],
            "target_component_id": component("K"),
            "partner_groups": [
                partner("ACTB_SMARCA4", "K", "I"),
                partner("ACTB_ACTL6A", "K", "J"),
            ],
            "nucleic_acid_component_ids": [],
            "retained_nonpolymer_ids": [],
            "required_reference_residues": [
                requirement("K", "P60709", 117, "E", "ACTB E117"),
                requirement("K", "P60709", 296, "N", "ACTB N296"),
            ],
            "require_all_protein_mappings": True,
            "notes": [
                "ACTB L110 frameshift is intentionally excluded from the "
                "missense FoldX requirements."
            ],
        },
        "cbaf_atpase_nucleosome_smarca4": {
            "name": "cbaf_atpase_nucleosome_smarca4",
            "included_component_ids": [
                component(asym) for asym in tuple("ABCDEFGHI") + ("S", "T")
            ],
            "supported_axes": [
                "complex_folding",
                "protein_dna_binding",
                "contact_geometry",
            ],
            "target_component_id": component("I"),
            "partner_groups": [],
            "nucleic_acid_component_ids": [component("S"), component("T")],
            "retained_nonpolymer_ids": [],
            "required_reference_residues": [
                requirement("I", "P51532", 826, "A", "SMARCA4 A826"),
                requirement("I", "P51532", 859, "T", "SMARCA4 T859"),
                requirement("I", "P51532", 894, "T", "SMARCA4 T894"),
            ],
            "require_all_protein_mappings": True,
            "notes": [
                "Retains the complete histone octamer and both DNA strands from "
                "the experimental cBAF-nucleosome assembly.",
                "Protein-DNA energetics remain beta and are not part of ISDS-v1.",
            ],
        },
    }


def _unique_by_source_asym(items: tuple[Any, ...]) -> dict[str, Any]:
    grouped: dict[str, list[Any]] = {}
    for item in items:
        source_asym = (
            item.component.source_asym_id
            if hasattr(item, "component")
            else item.source_asym_id
        )
        grouped.setdefault(source_asym, []).append(item)
    duplicates = sorted(key for key, values in grouped.items() if len(values) != 1)
    if duplicates:
        raise BAF6LTJPreparationError(
            "source-asym selectors are not unique in the selected 6LTJ assembly: "
            + ", ".join(duplicates)
        )
    return {key: values[0] for key, values in grouped.items()}


def _required_geometry_records(bundle: Any) -> dict[str, dict[str, Any]]:
    records: dict[str, dict[str, Any]] = {}
    for residue in bundle.residue_summaries:
        if not residue.required_residue:
            continue
        if residue.reference_position is None:
            raise BAF6LTJPreparationError(
                "required DNA-geometry residue lacks a reference position"
            )
        records[str(residue.reference_position)] = {
            "amino_acid": residue.reference_amino_acid,
            "minimum_distance_angstrom": residue.minimum_distance_angstrom,
            "proximity_class": residue.proximity_class.value,
            "direct_atom_pair_count": residue.direct_atom_pair_count,
        }
    return dict(sorted(records.items(), key=lambda item: int(item[0])))


def _validate_inspection(
    observed: dict[str, Any], expected: dict[str, Any]
) -> None:
    for key, value in expected.items():
        if observed.get(key) != value:
            raise BAF6LTJPreparationError(
                f"6LTJ inspection mismatch for {key}: observed "
                f"{observed.get(key)!r}, expected {value!r}"
            )


def _validate_view_summary(
    name: str,
    observed: dict[str, Any],
    expected: dict[str, Any],
) -> None:
    if observed.get("view_status") != "complete":
        raise BAF6LTJPreparationError(f"view {name} is not complete")
    if observed.get("error_count") != 0:
        raise BAF6LTJPreparationError(f"view {name} contains errors")
    required_counts = observed.get("required_residue_status_counts", {})
    if required_counts.get("pass") != expected["required_residue_count"]:
        raise BAF6LTJPreparationError(
            f"view {name} required-residue pass count changed"
        )
    for key in ("pdb_atom_count", "pdb_sha256"):
        if observed.get(key) != expected[key]:
            raise BAF6LTJPreparationError(
                f"view {name} golden mismatch for {key}: observed "
                f"{observed.get(key)!r}, expected {expected[key]!r}"
            )


def _validate_geometry(
    observed_summary: dict[str, Any],
    observed_required: dict[str, dict[str, Any]],
    expected: dict[str, Any],
) -> None:
    if observed_summary.get("status") != "complete":
        raise BAF6LTJPreparationError("6LTJ DNA geometry is not complete")
    if observed_summary.get("contact_pair_count") != expected["contact_pair_count"]:
        raise BAF6LTJPreparationError(
            "6LTJ DNA direct-contact pair count changed"
        )
    if set(observed_required) != set(expected["required_residues"]):
        raise BAF6LTJPreparationError(
            "6LTJ required DNA-geometry residue set changed"
        )
    for position, expected_record in expected["required_residues"].items():
        observed = observed_required[position]
        for key in ("amino_acid", "proximity_class"):
            if observed.get(key) != expected_record[key]:
                raise BAF6LTJPreparationError(
                    f"6LTJ DNA geometry mismatch at {position} for {key}"
                )
        distance = observed.get("minimum_distance_angstrom")
        if distance is None or not math.isclose(
            distance,
            expected_record["minimum_distance_angstrom"],
            rel_tol=0.0,
            abs_tol=1e-9,
        ):
            raise BAF6LTJPreparationError(
                f"6LTJ DNA distance changed at reference position {position}"
            )


def _load_lock(path: Path) -> dict[str, Any]:
    try:
        value = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise BAF6LTJPreparationError(
            f"could not read 6LTJ source lock {path}: {exc}"
        ) from exc
    if not isinstance(value, dict) or value.get("accession") != "6LTJ":
        raise BAF6LTJPreparationError("invalid 6LTJ source lock")
    return value


def _match_source_hash(lock: dict[str, Any], observed_sha: str) -> str:
    for item in lock.get("coordinate_sources", []):
        if item.get("sha256") == observed_sha:
            return str(item.get("compression", "unknown"))
    allowed = sorted(
        str(item.get("sha256")) for item in lock.get("coordinate_sources", [])
    )
    raise BAF6LTJPreparationError(
        "6LTJ source SHA-256 is not pinned; observed "
        f"{observed_sha}, allowed {', '.join(allowed)}"
    )


def _verify_existing_bundle(target: Path) -> None:
    manifest_path = target / _MANIFEST
    try:
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError) as exc:
        raise BAF6LTJPreparationError(
            "--force refuses to replace an unrecognized study directory"
        ) from exc
    if manifest.get("study_scope") != _SCOPE:
        raise BAF6LTJPreparationError(
            "--force refuses to replace a directory with a different scope"
        )
    for relative, expected_sha in manifest.get("output_sha256", {}).items():
        path = target / relative
        if not path.is_file() or path.is_symlink():
            raise BAF6LTJPreparationError(
                f"existing study bundle is incomplete or unsafe: {relative}"
            )
        if _sha256_file(path) != expected_sha:
            raise BAF6LTJPreparationError(
                f"existing study bundle is modified: {relative}"
            )


def _hash_tree(root: Path) -> dict[str, str]:
    hashes: dict[str, str] = {}
    for path in sorted(root.rglob("*")):
        if not path.is_file() or path.is_symlink():
            continue
        relative = path.relative_to(root).as_posix()
        if relative == _MANIFEST:
            continue
        hashes[relative] = _sha256_file(path)
    return hashes


def _sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _write_json(path: Path, value: object) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(
        json.dumps(value, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description=(
            "Prepare and golden-check the pinned PDB 6LTJ cBAF structural views"
        )
    )
    parser.add_argument("source", help="Pinned 6LTJ.cif or 6LTJ.cif.gz")
    parser.add_argument("--out", required=True, help="Atomic study output directory")
    parser.add_argument(
        "--lock",
        default=str(_DEFAULT_LOCK),
        help="6LTJ source and golden lock JSON",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Replace only a recognized, hash-valid prior study bundle",
    )
    parser.add_argument(
        "--json",
        action="store_true",
        help="Print the completed study summary as JSON",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    args = _build_parser().parse_args(argv)
    try:
        output = prepare_6ltj_study(
            args.source,
            args.out,
            lock_path=args.lock,
            overwrite=args.force,
        )
    except (BAF6LTJPreparationError, ValueError, OSError) as exc:
        print(
            f"COMAVI BAF 6LTJ preparation failed: {exc}",
            file=sys.stderr,
        )
        return 2
    summary = json.loads((output / _SUMMARY).read_text(encoding="utf-8"))
    if args.json:
        print(json.dumps(summary, indent=2, sort_keys=True))
    else:
        print(f"Prepared pinned 6LTJ BAF study bundle: {output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
