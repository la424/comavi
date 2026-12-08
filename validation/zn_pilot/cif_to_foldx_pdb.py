#!/usr/bin/env python3
"""Convert AlphaFold 3 Server .cif output to FoldX 5.1-ready .pdb preserving ZN ions.

Explicitly preserves every ZN HETATM record with FoldX-compatible PDB formatting
(residue name 'ZN', atom name 'ZN', element 'ZN', unique residue numbers, and
dedicated single-character ion chain IDs disjoint from polymer chains), and
verifies that all 5 ZN ions coordinate canonical ZIC3 C2H2 Cys/His atoms within
1.9-2.6 Å.
"""
from __future__ import annotations

import argparse
import json
import math
import pathlib
import sys
from typing import Any

from Bio.PDB import MMCIFParser

# Canonical ZIC3 (UniProt O60481, 467 aa) C2H2 zinc-finger coordinating quartets
ZIC3_CANONICAL_ZFS: dict[str, tuple[tuple[int, str], ...]] = {
    "ZF1": ((253, "CYS"), (268, "CYS"), (281, "HIS"), (286, "HIS")),
    "ZF2": ((297, "CYS"), (302, "CYS"), (318, "HIS"), (322, "HIS")),
    "ZF3": ((330, "CYS"), (335, "CYS"), (348, "HIS"), (352, "HIS")),
    "ZF4": ((360, "CYS"), (365, "CYS"), (378, "HIS"), (382, "HIS")),
    "ZF5": ((390, "CYS"), (393, "CYS"), (406, "HIS"), (410, "HIS")),
}

COORDINATING_ATOMS = {
    "CYS": ("SG",),
    "HIS": ("NE2", "ND1"),
}

# Candidate single-character chain IDs for ZN ions (kept disjoint from protein chains)
ION_CHAIN_POOL = list("ZYXWVUTSRQPONMLKJIHGFEDCBA")


def _format_atom_name(atom_name: str, element: str) -> str:
    """Format PDB 4-char atom name field (cols 13-16) cleanly for FoldX 5.1."""
    name = atom_name.strip()
    elem = element.strip().upper()
    if elem == "ZN" or name == "ZN":
        return "ZN  "
    if len(name) == 4:
        return name
    if len(elem) == 2:
        return f"{name:<4s}"
    return f" {name:<3s}"


def _format_pdb_line(
    record: str,
    serial: int,
    atom_name: str,
    resname: str,
    chain_id: str,
    resseq: int,
    x: float,
    y: float,
    z: float,
    occ: float,
    bfac: float,
    element: str,
) -> str:
    aname = _format_atom_name(atom_name, element)
    rname = resname.strip().upper()
    elem = element.strip().upper()
    return (
        f"{record:<6s}{serial:5d} {aname:4s} {rname:>3s} {chain_id:1s}{resseq:4d}    "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{bfac:6.2f}          {elem:>2s}  \n"
    )


def _dist(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def convert_cif_to_foldx_pdb(
    cif_path: pathlib.Path,
    pdb_out: pathlib.Path,
    *,
    zic3_chain: str = "A",
    min_dist: float = 1.9,
    max_dist: float = 2.6,
    expected_zn: int = 5,
    expected_zic3_zn: int = 5,
) -> dict[str, Any]:
    parser = MMCIFParser(QUIET=True)
    structure = parser.get_structure("af3", str(cif_path))
    model = next(structure.get_models())

    protein_chains: list[Any] = []
    zn_atoms: list[dict[str, Any]] = []

    for chain in model:
        has_protein = False
        for res in chain:
            hetflag = res.id[0]
            rname = res.get_resname().strip().upper()
            if hetflag == " ":
                has_protein = True
            elif rname == "ZN":
                for atom in res:
                    elem = (atom.element or "ZN").strip().upper()
                    if elem == "ZN" or atom.get_name().strip().upper() == "ZN":
                        coord = tuple(float(v) for v in atom.get_coord())
                        zn_atoms.append(
                            {
                                "orig_chain": chain.id,
                                "orig_resseq": int(res.id[1]),
                                "coord": coord,
                                "bfactor": float(atom.get_bfactor()),
                                "occupancy": float(atom.get_occupancy() or 1.0),
                            }
                        )
        if has_protein:
            protein_chains.append(chain)

    used_chains = {ch.id for ch in protein_chains}
    avail_ion_chains = [cid for cid in ION_CHAIN_POOL if cid not in used_chains]
    if len(zn_atoms) > len(avail_ion_chains):
        raise ValueError(
            f"Not enough free single-char chain IDs for {len(zn_atoms)} ZN ions"
        )

    # Write PDB with explicit protein ATOM records + separate-chain ZN HETATM records
    pdb_lines: list[str] = []
    serial = 1
    protein_chain_ids: list[str] = []

    for chain in protein_chains:
        cid = chain.id
        if len(cid) != 1:
            raise ValueError(f"Protein chain ID '{cid}' is not single-character PDB-safe")
        protein_chain_ids.append(cid)
        last_resname = "ALA"
        last_resseq = 1
        for res in chain:
            if res.id[0] != " ":
                continue
            rname = res.get_resname().strip().upper()
            resseq = int(res.id[1])
            last_resname = rname
            last_resseq = resseq
            for atom in res:
                elem = (atom.element or atom.get_name()[0]).strip().upper()
                if elem in ("H", "D"):
                    continue
                x, y, z = (float(v) for v in atom.get_coord())
                pdb_lines.append(
                    _format_pdb_line(
                        "ATOM",
                        serial,
                        atom.get_name(),
                        rname,
                        cid,
                        resseq,
                        x,
                        y,
                        z,
                        float(atom.get_occupancy() or 1.0),
                        float(atom.get_bfactor()),
                        elem,
                    )
                )
                serial += 1
        pdb_lines.append(f"TER   {serial:5d}      {last_resname:>3s} {cid:1s}{last_resseq:4d}\n")
        serial += 1

    # Assign unique residue numbers (501..510+) and separate ion chain IDs (avoiding protein chains A/B/...)
    assigned_zns: list[dict[str, Any]] = []
    for idx, zinfo in enumerate(zn_atoms):
        ion_chain = avail_ion_chains[idx]
        ion_resseq = 501 + idx
        x, y, z = zinfo["coord"]
        pdb_lines.append(
            _format_pdb_line(
                "HETATM",
                serial,
                "ZN",
                "ZN",
                ion_chain,
                ion_resseq,
                x,
                y,
                z,
                zinfo["occupancy"],
                zinfo["bfactor"],
                "ZN",
            )
        )
        serial += 1
        pdb_lines.append(f"TER   {serial:5d}       ZN {ion_chain:1s}{ion_resseq:4d}\n")
        serial += 1
        assigned_zns.append(
            {
                "zn_index": idx + 1,
                "orig_chain": zinfo["orig_chain"],
                "pdb_chain": ion_chain,
                "pdb_resseq": ion_resseq,
                "coord": zinfo["coord"],
                "plddt": round(zinfo["bfactor"], 2),
            }
        )
    pdb_lines.append("END\n")

    pdb_out.parent.mkdir(parents=True, exist_ok=True)
    pdb_out.write_text("".join(pdb_lines), encoding="utf-8")

    # Verify ZN coordination to Cys/His coordinating atoms across all protein chains
    all_ch_ligands: list[tuple[str, int, str, str, tuple[float, float, float]]] = []
    for chain in protein_chains:
        for res in chain:
            if res.id[0] != " ":
                continue
            rname = res.get_resname().strip().upper()
            if rname not in COORDINATING_ATOMS:
                continue
            for aname in COORDINATING_ATOMS[rname]:
                if aname in res:
                    coord = tuple(float(v) for v in res[aname].get_coord())
                    all_ch_ligands.append((chain.id, int(res.id[1]), rname, aname, coord))

    # Build quick lookup of canonical ZIC3 ZF residue positions
    res_to_zf: dict[int, str] = {}
    for zf_name, quartet in ZIC3_CANONICAL_ZFS.items():
        for pos, _ in quartet:
            res_to_zf[pos] = zf_name

    zn_reports: list[dict[str, Any]] = []
    matched_zfs: set[str] = set()
    all_within_window = True

    for zrec in assigned_zns:
        zcoord = zrec["coord"]
        nearby = []
        for cid, pos, rname, aname, lcoord in all_ch_ligands:
            d = _dist(zcoord, lcoord)
            if d <= 3.5:
                nearby.append(
                    {
                        "chain": cid,
                        "resseq": pos,
                        "resname": rname,
                        "atom": aname,
                        "distance_angstrom": round(d, 3),
                        "in_window": min_dist <= d <= max_dist,
                        "zic3_zf": res_to_zf.get(pos) if cid == zic3_chain else None,
                    }
                )
        nearby.sort(key=lambda item: item["distance_angstrom"])
        in_win = [n for n in nearby if n["in_window"]]
        # Identify best matching ZIC3 ZF among in-window ligands
        zf_hits = sorted({n["zic3_zf"] for n in in_win if n["zic3_zf"] is not None})
        zf_assigned = zf_hits[0] if len(zf_hits) == 1 else (",".join(zf_hits) if zf_hits else None)
        if zf_assigned in ZIC3_CANONICAL_ZFS and len(in_win) >= 3:
            matched_zfs.add(zf_assigned)

        zn_reports.append(
            {
                "zn_index": zrec["zn_index"],
                "pdb_chain": zrec["pdb_chain"],
                "pdb_resseq": zrec["pdb_resseq"],
                "plddt": zrec["plddt"],
                "assigned_zic3_zf": zf_assigned,
                "primary_coordinated_chain": in_win[0]["chain"] if in_win else None,
                "n_ligands_in_window": len(in_win),
                "ligands_within_3p5A": nearby,
                "pass_1p9_2p6A": len(in_win) == 4,
                "pass_zic3_canonical_1p9_2p6A": (zf_assigned in ZIC3_CANONICAL_ZFS) and (len(in_win) == 4),
            }
        )

    zic3_passing_zfs = {
        r["assigned_zic3_zf"] for r in zn_reports if r["pass_zic3_canonical_1p9_2p6A"]
    }
    all_5_canonical = (
        len(assigned_zns) >= expected_zic3_zn
        and len(zic3_passing_zfs) == expected_zic3_zn
    )

    return {
        "input_cif": str(cif_path),
        "output_pdb": str(pdb_out),
        "protein_chains": protein_chain_ids,
        "zn_count": len(assigned_zns),
        "expected_zn_count": expected_zn,
        "expected_zic3_zn_count": expected_zic3_zn,
        "coordination_window_angstrom": [min_dist, max_dist],
        "matched_canonical_zic3_zfs": sorted(matched_zfs),
        "passing_canonical_zic3_zfs": sorted(zic3_passing_zfs),
        "missing_canonical_zic3_zfs": sorted(set(ZIC3_CANONICAL_ZFS) - zic3_passing_zfs),
        "all_5_zn_canonical_pass": all_5_canonical,
        "zn_details": zn_reports,
    }


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(
        description="Convert AF3 .cif to FoldX 5.1-ready .pdb preserving ZN HETATMs and auditing C2H2 coordination."
    )
    ap.add_argument("--cif", required=True, type=pathlib.Path, help="Input AlphaFold 3 .cif file")
    ap.add_argument("--out", required=True, type=pathlib.Path, help="Output FoldX-ready .pdb path")
    ap.add_argument("--zic3-chain", default="A", help="Chain ID of ZIC3 in the input CIF (default: A)")
    ap.add_argument("--min-dist", type=float, default=1.9, help="Min Zn-ligand distance in Å (default: 1.9)")
    ap.add_argument("--max-dist", type=float, default=2.6, help="Max Zn-ligand distance in Å (default: 2.6)")
    ap.add_argument("--expected-zn", type=int, default=5, help="Total expected ZN ions (5 for ZIC3 monomer, 10 for ZIC3+GLI3)")
    ap.add_argument("--expected-zic3-zn", type=int, default=5, help="Expected canonical ZIC3 C2H2 ZN ions (default: 5)")
    ap.add_argument("--report-json", type=pathlib.Path, default=None, help="Optional JSON report path")
    ap.add_argument("--strict", action="store_true", help="Exit non-zero if all 5 ZIC3 ZFs do not pass 1.9-2.6 Å gate")
    args = ap.parse_args(argv)

    report = convert_cif_to_foldx_pdb(
        args.cif,
        args.out,
        zic3_chain=args.zic3_chain,
        min_dist=args.min_dist,
        max_dist=args.max_dist,
        expected_zn=args.expected_zn,
        expected_zic3_zn=args.expected_zic3_zn,
    )
    if args.report_json is not None:
        args.report_json.parent.mkdir(parents=True, exist_ok=True)
        args.report_json.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")

    print(f"Converted: {report['input_cif']} -> {report['output_pdb']}")
    print(f"Protein chains: {report['protein_chains']} | ZN ions preserved: {report['zn_count']}/{report['expected_zn_count']}")
    print(f"Matched canonical ZIC3 ZFs: {report['matched_canonical_zic3_zfs']} | Missing: {report['missing_canonical_zic3_zfs']}")
    for z in report["zn_details"]:
        lig_s = ", ".join(
            f"{l['chain']}:{l['resname']}{l['resseq']}.{l['atom']}={l['distance_angstrom']:.2f}Å"
            for l in z["ligands_within_3p5A"][:4]
        )
        status = "PASS" if z["pass_1p9_2p6A"] else "CHECK"
        print(
            f"  ZN#{z['zn_index']} (chain {z['pdb_chain']} res {z['pdb_resseq']}, pLDDT={z['plddt']}) "
            f"-> {z['assigned_zic3_zf'] or 'UNASSIGNED'} [{status}] | {lig_s}"
        )

    if args.strict and not report["all_5_zn_canonical_pass"]:
        print("STRICT CHECK FAILED: Not all 5 ZN ions satisfy 1.9-2.6 Å canonical ZIC3 C2H2 coordination.", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
