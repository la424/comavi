"""Multi-chain complex inspection and chain/metal subset extraction (COMAVI v9.1)."""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from Bio.PDB import MMCIFParser, PDBParser

_PROTEIN_RESNAMES: frozenset[str] = frozenset(
    {
        "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
        "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
        "MSE", "HID", "HIE", "HIP", "CYX", "SEC", "PYL", "SEP", "TPO", "PTR",
    }
)
_DNA_RESNAMES: frozenset[str] = frozenset({"DA", "DT", "DG", "DC", "DI", "DU", "5CM", "BRU"})
_RNA_RESNAMES: frozenset[str] = frozenset({"A", "U", "G", "C", "I", "PSU", "M2G", "OMC", "OMG"})
METAL_ION_RESNAMES: frozenset[str] = frozenset({"ZN", "MG", "CA", "FE", "CU", "MN", "CO", "NI"})


@dataclass(frozen=True)
class ChainSummary:
    """Summary of a single polymer chain detected in a PDB/mmCIF complex."""

    chain_id: str
    polymer_type: str  # "protein" | "dna" | "rna" | "other"
    residue_count: int
    resseq_min: int | None
    resseq_max: int | None
    mean_plddt: float | None
    zeroed_bfactor_warning: bool
    ppi_selectable: bool

    def to_dict(self) -> dict[str, Any]:
        return {
            "chain_id": self.chain_id,
            "polymer_type": self.polymer_type,
            "residue_count": self.residue_count,
            "resseq_range": (
                f"{self.resseq_min}..{self.resseq_max}"
                if self.resseq_min is not None and self.resseq_max is not None
                else ""
            ),
            "resseq_min": self.resseq_min,
            "resseq_max": self.resseq_max,
            "mean_plddt": self.mean_plddt,
            "zeroed_bfactor_warning": self.zeroed_bfactor_warning,
            "ppi_selectable": self.ppi_selectable,
        }


@dataclass(frozen=True)
class MetalIonSummary:
    """Summary of a coordinated/bound HETATM metal ion in a complex structure."""

    chain_id: str
    resseq: int
    resname: str
    element: str

    def to_dict(self) -> dict[str, Any]:
        return {
            "chain_id": self.chain_id,
            "resseq": self.resseq,
            "resname": self.resname,
            "element": self.element,
        }


@dataclass(frozen=True)
class ComplexInspectionResult:
    """Complete chain, nucleic-acid, and HETATM metal inventory of a structure."""

    structure_path: str
    format: str
    chains: tuple[ChainSummary, ...]
    protein_chains: tuple[str, ...]
    nucleic_acid_chains: tuple[str, ...]
    metal_ions: tuple[MetalIonSummary, ...]
    warnings: tuple[str, ...] = field(default_factory=tuple)

    def to_dict(self) -> dict[str, Any]:
        return {
            "structure_path": self.structure_path,
            "format": self.format,
            "chains": [c.to_dict() for c in self.chains],
            "protein_chains": list(self.protein_chains),
            "nucleic_acid_chains": list(self.nucleic_acid_chains),
            "metal_ions": [m.to_dict() for m in self.metal_ions],
            "warnings": list(self.warnings),
        }


def _load_biopython_structure(structure_path: Path) -> tuple[Any, str]:
    suffix = structure_path.suffix.lower()
    if suffix in (".cif", ".mmcif"):
        parser = MMCIFParser(QUIET=True)
        fmt = "cif"
    elif suffix in (".pdb", ".ent"):
        parser = PDBParser(QUIET=True)
        fmt = "pdb"
    else:
        raise ValueError(
            f"Unsupported structure extension {suffix!r} for {structure_path.name}; expected .cif, .mmcif, or .pdb."
        )
    return parser.get_structure(structure_path.stem, str(structure_path)), fmt


def inspect_complex_structure(structure_path: str | Path) -> ComplexInspectionResult:
    """Auto-detect polymer chains (protein vs DNA/RNA), residue ranges, pLDDT, and metal HETATMs."""

    path = Path(structure_path)
    if not path.is_file():
        raise FileNotFoundError(f"Complex structure not found: {path}")

    structure, fmt = _load_biopython_structure(path)
    model = next(structure.get_models())

    chain_summaries: list[ChainSummary] = []
    protein_chains: list[str] = []
    nucleic_acid_chains: list[str] = []
    metal_ions: list[MetalIonSummary] = []
    warnings: list[str] = []

    for chain in model:
        cid = str(chain.id).strip() or "A"
        prot_resseqs: list[int] = []
        dna_resseqs: list[int] = []
        rna_resseqs: list[int] = []
        other_resseqs: list[int] = []
        bfactors: list[float] = []

        for res in chain:
            hetflag, resseq, _icode = res.id
            rname = res.get_resname().strip().upper()
            is_het = str(hetflag).strip() != ""

            # Detect HETATM metal ions on any chain (including dedicated AF3 ligand chains)
            if is_het:
                atom_elems = {
                    (a.element or a.get_name()).strip().upper()
                    for a in res.get_atoms()
                }
                matched_metal = None
                if rname in METAL_ION_RESNAMES:
                    matched_metal = rname
                else:
                    for elem in atom_elems:
                        if elem in METAL_ION_RESNAMES:
                            matched_metal = elem
                            break
                if matched_metal is not None:
                    metal_ions.append(
                        MetalIonSummary(
                            chain_id=cid,
                            resseq=int(resseq),
                            resname=rname,
                            element=matched_metal,
                        )
                    )
                    continue

            # Selenomethionine (HETATM MSE) counts as a standard protein residue
            if rname in _PROTEIN_RESNAMES and (not is_het or rname == "MSE"):
                prot_resseqs.append(int(resseq))
                if "CA" in res:
                    bfactors.append(float(res["CA"].get_bfactor()))
                else:
                    for a in res.get_atoms():
                        bfactors.append(float(a.get_bfactor()))
                        break
            elif rname in _DNA_RESNAMES and not is_het:
                dna_resseqs.append(int(resseq))
            elif rname in _RNA_RESNAMES and not is_het:
                rna_resseqs.append(int(resseq))
            elif not is_het:
                other_resseqs.append(int(resseq))

        # Classify polymer chain (skip metal-only ligand chains from polymer list)
        counts = {
            "protein": len(prot_resseqs),
            "dna": len(dna_resseqs),
            "rna": len(rna_resseqs),
            "other": len(other_resseqs),
        }
        best_type = max(counts, key=lambda k: counts[k])
        if counts[best_type] == 0:
            continue

        if best_type == "protein":
            resseqs = prot_resseqs
            protein_chains.append(cid)
            ppi_ok = True
        elif best_type in ("dna", "rna"):
            resseqs = dna_resseqs if best_type == "dna" else rna_resseqs
            nucleic_acid_chains.append(cid)
            ppi_ok = False
        else:
            resseqs = other_resseqs
            ppi_ok = False

        mean_bf = round(sum(bfactors) / len(bfactors), 2) if bfactors else None
        zero_bf = bool(bfactors) and all(abs(b) < 1e-6 for b in bfactors)
        if zero_bf:
            warnings.append(
                f"Chain {cid} has zeroed B-factors/pLDDT (0.00 across {len(bfactors)} residues); "
                "pLDDT confidence gating may be unreliable unless a sibling .cif is used."
            )

        chain_summaries.append(
            ChainSummary(
                chain_id=cid,
                polymer_type=best_type,
                residue_count=len(resseqs),
                resseq_min=min(resseqs) if resseqs else None,
                resseq_max=max(resseqs) if resseqs else None,
                mean_plddt=mean_bf,
                zeroed_bfactor_warning=zero_bf,
                ppi_selectable=ppi_ok,
            )
        )

    if nucleic_acid_chains:
        warnings.append(
            f"Nucleic acid chain(s) detected ({', '.join(nucleic_acid_chains)}): "
            "excluded from PPI partner selection per ADR 0021 (use dedicated DNA contact geometry)."
        )

    return ComplexInspectionResult(
        structure_path=str(path),
        format=fmt,
        chains=tuple(chain_summaries),
        protein_chains=tuple(protein_chains),
        nucleic_acid_chains=tuple(nucleic_acid_chains),
        metal_ions=tuple(metal_ions),
        warnings=tuple(warnings),
    )


def _format_pdb_atom_line(
    record: str,
    serial: int,
    atom_name: str,
    resname: str,
    chain_id: str,
    resseq: int,
    icode: str,
    x: float,
    y: float,
    z: float,
    occ: float,
    bfac: float,
    elem: str,
) -> str:
    an = atom_name.strip()
    el = elem.strip().upper()[:2]
    if record == "HETATM" and el in METAL_ION_RESNAMES:
        an_fmt = f"{el:<4s}"
    elif len(an) == 4:
        an_fmt = an
    elif len(el) == 2:
        an_fmt = f"{an:<4s}"
    else:
        an_fmt = f" {an:<3s}"
    ic = (icode or " ")[0]
    ch = (chain_id or "A")[0]
    return (
        f"{record:<6s}{serial:5d} {an_fmt:4s} {resname:>3s} {ch:1s}{resseq:4d}{ic:1s}   "
        f"{x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{bfac:6.2f}          {el:>2s}  "
    )


def extract_chain_subset_pdb(
    structure_path: str | Path,
    keep_chains: Iterable[str],
    out_pdb_path: str | Path,
    *,
    keep_metals: bool = False,
) -> Path:
    """Write a clean PDB subset for ``keep_chains``, optionally preserving HETATM metal ions.

    Converts selenomethionine (``MSE``) to ``MET``, keeps primary altloc (``' '``/``'A'``),
    emits ``TER`` records between chains, and formats metal ``HETATM`` lines cleanly for
    FoldX 5.1 / ProteinMPNN compatibility.
    """

    src = Path(structure_path)
    dst = Path(out_pdb_path)
    dst.parent.mkdir(parents=True, exist_ok=True)
    keep_set = {str(c).strip() for c in keep_chains if str(c).strip()}
    if not keep_set:
        raise ValueError("keep_chains must contain at least one chain ID.")

    structure, _fmt = _load_biopython_structure(src)
    model = next(structure.get_models())

    lines: list[str] = []
    metal_lines: list[str] = []
    serial = 1

    # 1. Polymer ATOM records for keep_chains (preserving input chain order)
    for chain in model:
        cid = str(chain.id).strip() or "A"
        if cid not in keep_set:
            continue
        wrote_chain = False
        for res in chain:
            hetflag, resseq, icode = res.id
            rname = res.get_resname().strip().upper()
            is_het = str(hetflag).strip() != ""
            if is_het and rname != "MSE":
                continue
            out_rname = "MET" if rname == "MSE" else rname
            for atom in res.get_atoms():
                altloc = atom.get_altloc()
                if altloc not in (" ", "A", ""):
                    continue
                aname = atom.get_name()
                if rname == "MSE" and aname.strip().upper() == "SE":
                    aname = "SD"
                    elem = "S"
                else:
                    elem = (atom.element or aname[0]).strip().upper()
                x, y, z = (float(v) for v in atom.get_coord())
                occ = float(atom.get_occupancy() if atom.get_occupancy() is not None else 1.0)
                bfac = float(atom.get_bfactor())
                lines.append(
                    _format_pdb_atom_line(
                        "ATOM", serial, aname, out_rname, cid, int(resseq), str(icode),
                        x, y, z, occ, bfac, elem,
                    )
                )
                serial += 1
                wrote_chain = True
        if wrote_chain:
            lines.append("TER")

    # 2. Optional HETATM metal ions (FoldX-compatible formatting, matching ADR 0022)
    if keep_metals:
        metal_serial = serial
        for chain in model:
            cid = str(chain.id).strip() or "A"
            for res in chain:
                hetflag, resseq, icode = res.id
                if str(hetflag).strip() == "":
                    continue
                rname = res.get_resname().strip().upper()
                for atom in res.get_atoms():
                    elem = (atom.element or atom.get_name()).strip().upper()
                    if rname not in METAL_ION_RESNAMES and elem not in METAL_ION_RESNAMES:
                        continue
                    metal_code = elem if elem in METAL_ION_RESNAMES else rname
                    x, y, z = (float(v) for v in atom.get_coord())
                    occ = float(atom.get_occupancy() if atom.get_occupancy() is not None else 1.0)
                    bfac = float(atom.get_bfactor())
                    metal_lines.append(
                        _format_pdb_atom_line(
                            "HETATM", metal_serial, metal_code, metal_code, cid, int(resseq),
                            str(icode), x, y, z, occ, bfac, metal_code,
                        )
                    )
                    metal_serial += 1
        if metal_lines:
            lines.extend(metal_lines)
            lines.append("TER")

    lines.append("END")
    dst.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return dst
