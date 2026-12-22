#!/usr/bin/env python3
"""Score the locked SHROOM3–ROCK2 interface controls with the CHD v1.2.0 conventions."""
from __future__ import annotations

import argparse
import csv
import json
import math
import os
import re
import shlex
import shutil
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from statistics import mean, stdev
from tempfile import mkdtemp

import numpy as np
import pandas as pd
from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from Bio.PDB import MMCIFParser, PDBIO, PDBParser, Select, ShrakeRupley
from Bio.SeqUtils import seq1
from scipy.spatial.distance import cdist
from scipy.stats import spearmanr

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "src"))

from comavi.backends.stab_ddg import (  # noqa: E402
    map_pdb_resseq_to_seq_index, resolve_models_dir, verify_pinned_checkpoints,
)
from comavi.scoring.isds_v2 import compute_isds_v2  # noqa: E402
from comavi_v7.constants import get_grantham, grantham_severity  # noqa: E402
from comavi_v7.isds import calculate_isds_v1  # noqa: E402
from comavi_v7.mechanism import assign_tier, compute_disruption_score  # noqa: E402
from comavi_v7.structure_loading import classify_burial, count_intra_contacts  # noqa: E402

BASE = REPO.parent / "foldx_chd_v12_recompute"
MANIFEST = REPO / "inputs/chd/shroom3_rock2_controls_v12.csv"
RESULTS_DIR = REPO / "reference_outputs"
DOMAIN = BASE / "stage_b_domain_complexes/shroom3_asd2_rock2_sbd"
INPUTS = BASE / "shroom3_rock2_controls"
HOME = Path.home()
AF3 = HOME / ("Desktop/COMAVI_for_Notebook/af3_domain_tests/extracted/"
              "fold_shroom3_asd2_1650_1996_plus_rock2_sbd_680_960_dimer_model_0.cif")
DVL_DIR = BASE / "dvl2_fzd7"
DVL_MIT = HOME / ("Documents/Codex/2026-12-18/ok-i-ve-been-working-on/"
                  "work/dvl2-mit")
DVL_FILENAME = "fold_dvl2_dep_fzd7_7tm_icl3_ctail_model_0.cif"
MONOMERS = {"SHROOM3": "fold_shroom3_model_0.pdb", "ROCK2": "rock2.pdb"}
TARGETS = {"SHROOM3": ("Q8TF72", "A", 1650, 1996),
           "ROCK2": ("O75116", "BC", 680, 960)}
POS = "positive_interface_control"
NEG = "negative_control"
REPS = 5
WT_CLASH_LIMIT = 15.0
CUTS = {"primary": (2.0, 3.0), "sensitivity": (2.5, 2.5)}
FIELDS = (
    "gene", "human_accession", "human_variant", "source_accession", "source_variant",
    "mouse_uniprot_variant", "native_5f5p_variant", "role", "provenance_id",
    "evidence", "verified_af3_chains", "wt_verified",
)
MUTATION = re.compile(r"[ACDEFGHIKLMNPQRSTVWY][1-9][0-9]*[ACDEFGHIKLMNPQRSTVWY]")
CRYSTAL_GROUPS = ("AB", "CD")
AXES = ("mono", "fold_cx", "bind")
SIGN_REVERSAL = "homodimer_abc_binding_sign_reversal_vs_ab"
DISTAL_OUTLIER = "distal_homodimer_sister_contact_fold_outlier"


def read_manifest(path):
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle)
        if tuple(reader.fieldnames or ()) != FIELDS:
            raise ValueError(f"Unexpected manifest schema in {path}")
        rows = list(reader)
    keys = set()
    for row in rows:
        gene, variant = row["gene"], row["human_variant"]
        if gene not in TARGETS or not MUTATION.fullmatch(variant):
            raise ValueError(f"Invalid human variant: {gene} {variant}")
        accession, chains, start, end = TARGETS[gene]
        if (gene, variant) in keys or variant[0] == variant[-1] or not (
            start <= int(variant[1:-1]) <= end
            and row["role"] in {POS, NEG}
            and row["human_accession"] == accession
            and row["verified_af3_chains"] == chains
            and row["wt_verified"] == "true"
            and MUTATION.fullmatch(row["source_variant"])
            and row["source_accession"] and row["provenance_id"] and row["evidence"]
            and all(not row[field] or MUTATION.fullmatch(row[field])
                    for field in ("mouse_uniprot_variant", "native_5f5p_variant"))
        ):
            raise ValueError(f"Invalid or duplicate manifest row: {row}")
        keys.add((gene, variant))
    if {r["role"] for r in rows} != {POS, NEG}:
        raise ValueError("Both control roles are required")
    return rows



def verify_manifest_alignment(rows, inputs):
    """Recheck the published construct numbering and the canonical homolog mappings."""
    accessions = {"NP_056571.2", "Q9QXN0", "Q8TF72", "Q13796", "Q13464", "O75116"}
    sequences = {
        accession: str(SeqIO.read(inputs / f"{accession}.fasta", "fasta").seq)
        for accession in accessions
    }
    aligner = Align.PairwiseAligner(
        substitution_matrix=substitution_matrices.load("BLOSUM62"),
        open_gap_score=-10, extend_gap_score=-0.5,
    )
    pairs = [("NP_056571.2", "Q9QXN0"), ("Q9QXN0", "Q8TF72"),
             ("Q13796", "Q8TF72"), ("Q13464", "O75116")]
    maps = {}
    for source, dest in pairs:
        alignment = aligner.align(sequences[source], sequences[dest])[0]
        maps[source, dest] = {int(i): int(j) for i, j in zip(*alignment.indices, strict=True) if i >= 0}

    # Confirm the individual sites independently in the published or deposited domains.
    legacy = maps["NP_056571.2", "Q9QXN0"]
    domains = {
        pairs[0]: ((1642, 1951), (legacy[1641] + 1, legacy[1950] + 1)),
        pairs[1]: ((legacy[1641] + 1, legacy[1950] + 1), (1650, 1996)),
        pairs[2]: ((1427, 1610), (1650, 1996)),
        pairs[3]: ((834, 913), (680, 960)),
    }
    aligner.mode = "local"
    domain_maps = {}
    for (source, dest), ((start, end), (target_start, target_end)) in domains.items():
        domain_maps[source, dest] = [
            {i + start - 1: j + target_start - 1 for i, j in zip(*aln.indices, strict=True) if i >= 0 and j >= 0}
            for aln in aligner.align(sequences[source][start-1:end], sequences[dest][target_start-1:target_end])
        ]
    if sequences["NP_056571.2"][1833:1840] != "SLSGRLA":
        raise ValueError("Das et al. RefSeq motif does not match")

    def transfer(source, dest, variant):
        pos = int(variant[1:-1]) - 1
        mapped = pos if source == dest else maps[source, dest][pos]
        if mapped < 0 or sequences[source][pos] != variant[0] or sequences[dest][mapped] != variant[0]:
            raise ValueError(f"Alignment WT mismatch for {source} {variant} to {dest}")
        if source != dest and {m.get(pos) for m in domain_maps[source, dest]} != {mapped}:
            raise ValueError(f"Domain/global alignment disagreement for {source} {variant} to {dest}")
        return f"{variant[0]}{mapped + 1}{variant[-1]}"

    for row in rows:
        source, variant = row["source_accession"], row["source_variant"]
        if source == "NP_056571.2":
            variant = transfer(source, "Q9QXN0", variant)
            if variant != row["mouse_uniprot_variant"]:
                raise ValueError(f"Mouse UniProt numbering mismatch: {row}")
            source = "Q9QXN0"
        mapped = transfer(source, row["human_accession"], variant)
        if mapped != row["human_variant"]:
            raise ValueError(f"Human UniProt numbering mismatch: {row}")


def load_pdb(path):
    return PDBParser(QUIET=True).get_structure(path.stem, path)


def checked_site(model, chain, variant):
    pos = int(variant[1:-1])
    key = (" ", pos, " ")
    if chain not in model or key not in model[chain]:
        raise ValueError(f"Missing residue {chain}:{variant} in {model.parent.id}")
    residue = model[chain][key]
    if seq1(residue.resname) != variant[0]:
        raise ValueError(f"WT mismatch at {chain}:{variant} in {model.parent.id}: {residue.resname}")
    return residue


class ProteinSelection(Select):
    def __init__(self, chains):
        self.chains = chains

    def accept_chain(self, chain):
        return chain.id in self.chains

    def accept_residue(self, residue):
        return residue.id[0] == " "

    def accept_atom(self, atom):
        return not atom.is_disordered() or atom.altloc in {" ", "A"}


def write_pdb(model, path, chains):
    io = PDBIO()
    io.set_structure(model)
    io.save(str(path), ProteinSelection(chains))


def canonical_pdb(cif, output, chain_specs, inputs):
    """Check the complete construct against UniProt before assigning canonical numbers."""
    model = MMCIFParser(QUIET=True).get_structure(cif.stem, cif)[0]
    if set(chain_specs) != {chain.id for chain in model}:
        raise ValueError(f"Unexpected chains in {cif}")
    for chain, (accession, start, end) in chain_specs.items():
        canonical = SeqIO.read(inputs / f"{accession}.fasta", "fasta").seq
        residues = list(model[chain])
        if ("".join(seq1(r.resname) for r in residues) != canonical[start - 1:end]
                or [r.id for r in residues] != [(" ", i, " ") for i in range(1, end - start + 2)]):
            raise ValueError(f"{cif.name} chain {chain} does not match {accession}:{start}-{end}")
        for new_pos, residue in reversed(list(zip(range(start, end + 1), residues, strict=True))):
            residue.id = (" ", new_pos, " ")
    write_pdb(model, output, chain_specs)


def partner_geometry(site, model, partners):
    """Minimum heavy-atom distance and count of distinct opposite-partner residues within 5 Å."""
    coords = [atom.coord for atom in site if atom.element not in {"H", "D"}]
    partner_atoms = [atom for chain in partners for residue in model[chain]
                     if residue.id[0] == " " for atom in residue if atom.element not in {"H", "D"}]
    distances = cdist(coords, [atom.coord for atom in partner_atoms]).min(axis=0)
    contacts = {partner_atoms[i].parent.full_id for i in np.flatnonzero(distances <= 5.0)}
    return float(distances.min()), len(contacts)


def locate_site(model, variant, copies, partner_chains):
    sites = [checked_site(model, chain, variant) for chain in copies]
    ranked = [(partner_geometry(site, model, partner_chains), site.parent.id, site) for site in sites]
    return min(ranked, key=lambda item: (item[0][0], item[1]))


def structural_rows(rows, complex_pdb, monomer_pdbs):
    complex_structure = load_pdb(complex_pdb)
    scoring_monomers = {gene: load_pdb(path) for gene, path in monomer_pdbs.items()}
    monomers = {}
    for gene, path in monomer_pdbs.items():
        cif = path.with_suffix(".cif")
        monomers[gene] = (MMCIFParser(QUIET=True).get_structure(cif.stem, cif)
                          if cif.is_file() else scoring_monomers[gene])
    monomer_chains = {gene: next(iter(structure[0])).id for gene, structure in monomers.items()}
    sasa = ShrakeRupley()
    for structure in [complex_structure, *monomers.values()]:
        sasa.compute(structure, level="R")
    contacts_by_gene = {
        gene: count_intra_contacts(structure, monomer_chains[gene],
                                   positions=[int(r["human_variant"][1:-1]) for r in rows if r["gene"] == gene])
        for gene, structure in monomers.items()
    }
    for row in rows:
        gene, variant = row["gene"], row["human_variant"]
        model = complex_structure[0]
        copies = row["verified_af3_chains"]
        partners = "BC" if copies == "A" else "A"
        (distance, contacts), chain, site = locate_site(model, variant, copies, partners)
        plddt = float(site["CA"].bfactor)
        if row["role"] == NEG and any(checked_site(model, ch, variant)["CA"].bfactor < 50 for ch in copies):
            raise ValueError(f"Negative control below pLDDT gate: {gene} {variant}")
        mono_site = checked_site(monomers[gene][0], monomer_chains[gene], variant)
        scoring_site = checked_site(scoring_monomers[gene][0], mono_site.parent.id, variant)
        if not np.allclose(mono_site["CA"].coord, scoring_site["CA"].coord, rtol=0, atol=0.002):
            raise ValueError(f"Geometry and scoring monomer coordinates differ for {gene} {variant}")
        mono_plddt = float(mono_site["CA"].bfactor)
        if mono_plddt <= 0:
            raise ValueError(f"Monomer pLDDT missing for {gene} {variant}; provide the matching AF CIF")
        consensus = compute_disruption_score(pd.Series({
            "substitution_severity": grantham_severity(get_grantham(variant[0], variant[-1])),
            "monomer_n_contacts": contacts_by_gene[gene][mono_site.id[1]] if mono_plddt >= 50 else 0,
            "monomer_burial": classify_burial(mono_site.sasa, variant[0]) if mono_plddt >= 50 else "unknown",
            "multi_partner_plddt": plddt,
            "multi_partner_inter_contacts": contacts,
            "multi_partner_is_interface": contacts > 0,
            "multi_partner_burial": classify_burial(site.sasa, variant[0]),
            "best_plddt": max(plddt, mono_plddt),
        }), ["partner"])
        row.update(chain=chain, mono_chain=mono_site.parent.id, mono_plddt=mono_plddt,
                   plddt=plddt, min_partner_dist_A=round(distance, 4),
                   n_interface_contacts=contacts, tier=assign_tier(consensus["comavi_score"]),
                   structural_score=float(consensus["comavi_score"]))


def annotate_assembly_qc(rows, model):
    """Document single-copy placement and observed assembly sensitivity without changing scores."""
    flags = {
        SIGN_REVERSAL: "Primary ROCK2 B-copy mutation scores negative for ABC (A vs BC) "
                       "and positive for A vs B with the same mutated copy.",
        DISTAL_OUTLIER: "ROCK2 M690K has no SHROOM3 contacts and contacts the sister ROCK2 "
                        "chain at the site of its large ABC folding score.",
    }
    counts = dict.fromkeys(flags, 0)
    distal_case = None
    for row in rows:
        rock2 = row["gene"] == "ROCK2"
        row["mutation_stoichiometry"] = "single_copy" if rock2 else "single_chain"
        row["stabddg_assembly_flag"] = ""
        if not rock2:
            continue
        chain, variant = row["chain"], row["human_variant"]
        contacts = row["n_interface_contacts"]
        abc, ab = row.get("mit_bind"), row.get("mit_bind_ab")
        if chain == "B" and contacts > 0 and abc is not None and ab is not None and abc < 0 < ab:
            row["stabddg_assembly_flag"] = SIGN_REVERSAL
            counts[SIGN_REVERSAL] += 1
        elif variant == "M690K" and contacts == 0 and row.get("mit_fold_cx") is not None:
            sister = "C" if chain == "B" else "B"
            site = checked_site(model, chain, variant)
            distance, sister_contacts = partner_geometry(site, model, sister)
            if sister_contacts:
                row["stabddg_assembly_flag"] = DISTAL_OUTLIER
                counts[DISTAL_OUTLIER] += 1
                distal_case = {
                    "gene": "ROCK2", "variant": variant, "mutated_chain": chain, "sister_chain": sister,
                    "shroom3_contacts_within_5_A": contacts,
                    "sister_contacts_within_5_A": sister_contacts,
                    "sister_min_heavy_atom_distance_A": round(distance, 2),
                    "mit_abc_fold_kcal_mol": row["mit_fold_cx"],
                    "mit_a_vs_bc_binding_kcal_mol": abc,
                }
    return {
        "mutation_stoichiometry": {
            "single_chain": "One SHROOM3 substitution on chain A.",
            "single_copy": "One ROCK2 substitution on the selected chain B or C. "
                           "The alternate copy is scored as a separate single-copy prediction.",
        },
        "flag_definitions": flags,
        "flag_counts": counts,
        "distal_case": distal_case,
        "interpretation": "Diagnostic annotations. Full-panel metrics retain every original score and call.",
    }


def dump_json(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def run_mit_job(args, raw, name, mode, pdb, mutations, **groups):
    if not mutations:
        return {}
    mono = mode == "thermompnn_fold"
    key = "seq_index_0based" if mono else "seq_index_1based"
    request = dict(mode=mode, pdb_path=str(pdb), seed=42, mc_samples=20, device="cpu",
                   mutations=[dict(
                       id=mid, chain_id=chain, pdb_position=int(var[1:-1]),
                       ref_aa=var[0], alt_aa=var[-1],
                       **{key: map_pdb_resseq_to_seq_index(
                           pdb, chain, int(var[1:-1]), var[0], one_based=not mono)},
                   ) for mid, chain, var in mutations], **groups)
    req, resp = raw / f"{name}.request.json", raw / f"{name}.response.json"
    dump_json(req, request)
    with (raw / f"{name}.log").open("w") as log:
        env = {**os.environ, "PYTHONPATH": str(REPO / "src"), "PYTHONDONTWRITEBYTECODE": "1",
               "OMP_NUM_THREADS": "2", "MKL_NUM_THREADS": "2"}
        subprocess.run([
            str(args.mit_python), "-c",
            "from comavi.backends._open_ddg_worker import _seed_all, main; _seed_all(42); raise SystemExit(main())",
            "--request", str(req), "--response", str(resp), "--models-dir", str(args.models_dir),
        ], check=True, env=env, stdout=log, stderr=subprocess.STDOUT)
    out = json.loads(resp.read_text())
    if {item["id"] for item in out["results"]} != {mid for mid, _, _ in mutations}:
        raise RuntimeError(f"Missing model predictions in {resp}")
    print(f"MIT {name}: {len(mutations)} predictions in {out['elapsed_s']:.1f}s", flush=True)
    return {item["id"]: 2 * item["ddg"] for item in out["results"]}


def mit_scores(args, raw, rows, af3, monomers, crystal):
    pins = verify_pinned_checkpoints(args.models_dir)
    if not pins or set(pins.values()) != {"ok"}:
        raise RuntimeError(f"MIT model checkpoint verification failed: {pins}")
    sites = [(r["human_variant"], r["chain"], r["human_variant"]) for r in rows]
    alternate = [(f"{v}@{other}", other, v) for v, c, _ in sites if c in "BC"
                 for other in "BC" if other != c]
    crystal_sites = []
    cx_model = load_pdb(crystal)[0]
    for row in rows:
        native = row["native_5f5p_variant"]
        if native:
            shroom = row["source_accession"] == "Q13796"
            copies, partners = CRYSTAL_GROUPS if shroom else CRYSTAL_GROUPS[::-1]
            (distance, n), chain, _ = locate_site(cx_model, native, copies, partners)
            row.update(crystal_chain=chain, crystal_dist_A=round(distance, 4), crystal_contacts=n)
            crystal_sites.append((row["human_variant"], chain, native))

    def submit(pool, name, mode, pdb, mutations, **groups):
        return pool.submit(run_mit_job, args, raw, name, mode, pdb, mutations, **groups)

    with ThreadPoolExecutor(max_workers=3) as pool:
        jobs = {
            f"mono_{gene}": submit(pool, f"mono_{gene}", "thermompnn_fold", pdb, [
                (r["human_variant"], r["mono_chain"], r["human_variant"]) for r in rows if r["gene"] == gene
            ], chain_id=next(r["mono_chain"] for r in rows if r["gene"] == gene))
            for gene, pdb in monomers.items()
        }
        jobs["fold_cx"] = submit(pool, "af3_fold", "stabddg_fold", af3, sites + alternate, chains=list("ABC"))
        jobs["crystal_fold"] = submit(pool, "5f5p_fold", "stabddg_fold", crystal, crystal_sites, chains=list("ABCD"))
        jobs["crystal_bind"] = submit(pool, "5f5p_bind", "stabddg_bind", crystal, crystal_sites,
                                      group1_chains=list("AB"), group2_chains=list("CD"))
        for group, field in [("BC", "bind"), ("B", "bind_ab"), ("C", "bind_ac")]:
            jobs[field] = submit(pool, f"af3_{field}", "stabddg_bind", af3,
                                 [s for s in sites + alternate if s[1] in "A" + group],
                                 group1_chains=["A"], group2_chains=list(group))
        results = {name: job.result() for name, job in jobs.items()}

    for row in rows:
        v = row["human_variant"]
        row["mit_mono"] = results[f"mono_{row['gene']}"][v]
        for field in ("fold_cx", "bind", "bind_ab", "bind_ac"):
            row[f"mit_{field}"] = results[field].get(v)
            if row["chain"] in "BC":
                other = "C" if row["chain"] == "B" else "B"
                row[f"mit_{field}_other_copy"] = results[field].get(f"{v}@{other}")
        for field in ("crystal_fold", "crystal_bind"):
            row[f"mit_{field}"] = results[field].get(v)


def foldx_table(path, header):
    with path.open() as handle:
        for line in handle:
            if line.startswith("Pdb\t"):
                records = list(csv.DictReader([line, *handle], delimiter="\t"))
                if records and header in records[0]:
                    return records
    raise ValueError(f"Missing FoldX {header!r} results in {path}")


def run_fx(binary, path, directory, command, **options):
    directory.mkdir(parents=True, exist_ok=True)
    if path.parent != directory:
        shutil.copy2(path, directory / path.name)
    cmd = [str(binary), f"--command={command}", f"--pdb={path.name}"]
    cmd += [f"--{option}={value}" for option, value in options.items()]
    log = directory / f"{command}.log"
    with log.open("w") as handle:
        handle.write(shlex.join(cmd) + "\n")
        handle.flush()
        result = subprocess.run(cmd, cwd=directory, stdout=handle, stderr=subprocess.STDOUT,
                                timeout=None if command == "RepairPDB" else 3600)
    text = log.read_text(errors="replace")
    if re.search(r"(?:license|licence|FoldX).{0,100}expired|expired.{0,100}(?:license|licence)", text, re.I):
        raise FoldXUnavailable(f"FoldX license expired; see {log}")
    if result.returncode:
        raise RuntimeError(f"FoldX {command} exited {result.returncode}; see {log}")
    return text


class FoldXUnavailable(RuntimeError):
    """FoldX 5.1 could not be run with an active license."""


def analyse_complex(binary, path, directory, groups):
    run_fx(binary, path, directory, "AnalyseComplex", analyseComplexChains=groups)
    records = foldx_table(directory / f"Interaction_{path.stem}_AC.fxout", "Interaction Energy")
    group1, group2 = groups.split(",")
    hits = [r for r in records if (r["Group1"], r["Group2"]) == (group1, group2)]
    if len(hits) != 1:
        raise RuntimeError(f"Expected one FoldX {groups} row for {path}; got {len(hits)}")
    row = hits[0]
    return {"ie": float(row["Interaction Energy"]), "vdw_clash": float(row["Van der Waals clashes"])}


def foldx_variant(binary, pdb, directory, chain, variant, groups=()):
    checked_site(load_pdb(pdb)[0], chain, variant)
    directory.mkdir(parents=True, exist_ok=True)
    mutation_file = directory / "individual_list.txt"
    mutation_file.write_text(f"{variant[0]}{chain}{variant[1:]};\n")
    run_fx(binary, pdb, directory, "BuildModel", **{
        "mutant-file": mutation_file.name, "numberOfRuns": REPS,
    })
    records = foldx_table(directory / f"Dif_{pdb.stem}.fxout", "total energy")
    replicates = {Path(r["Pdb"]).name: float(r["total energy"]) for r in records}
    mutants = [directory / f"{pdb.stem}_1_{i}.pdb" for i in range(REPS)]
    wildtypes = [m.with_name(f"WT_{m.name}") for m in mutants]
    if len(records) != REPS or set(replicates) != {m.name for m in mutants} or not all(
        p.is_file() and p.stat().st_size for p in mutants + wildtypes
    ):
        raise RuntimeError(f"Expected {REPS} matched WT and mutant replicates in {directory}")
    for mutant, wildtype in zip(mutants, wildtypes, strict=True):
        checked_site(load_pdb(mutant)[0], chain, variant[-1] + variant[1:])
        checked_site(load_pdb(wildtype)[0], chain, variant)
    axes = {"fold": summarize_replicates([replicates[m.name] for m in mutants])}
    for group in groups:
        differences = []
        for i, (mutant, wildtype) in enumerate(zip(mutants, wildtypes, strict=True)):
            mut_ie = analyse_complex(binary, mutant, directory / f"{group}/mut_{i}", group)["ie"]
            wt_ie = analyse_complex(binary, wildtype, directory / f"{group}/wt_{i}", group)["ie"]
            differences.append(mut_ie - wt_ie)
        axes[group] = summarize_replicates(differences)
    return axes


def summarize_replicates(values):
    if len(values) != REPS or not all(math.isfinite(v) for v in values):
        raise ValueError(f"Expected {REPS} finite FoldX replicates")
    return {"mean": mean(values), "sd": stdev(values), "replicates": values}


def fx_significant(value, sd, cutoff):
    return value is not None and sd is not None and abs(value) >= max(cutoff, 1.96 * sd)


def read_dvl_mit(root):
    values = {}
    for mode, axis in [("thermompnn_fold", "mono"), ("stabddg_fold", "fold_cx"), ("stabddg_bind", "bind")]:
        data = json.loads((root / f"{mode}.json").read_text())
        for run in data:
            for result in run["results"]:
                values.setdefault(result["id"], {})[axis] = result["adr0023_2x_ddg"]
    return values


def dvl_dep_monomer(binary, pdb, directory):
    """Score isolated DEP residues 414–511, the input to the existing ThermoMPNN run."""
    directory.mkdir(parents=True, exist_ok=True)
    dep = directory / "dvl2_dep.pdb"
    write_pdb(load_pdb(pdb)[0], dep, "A")
    run_fx(binary, dep, directory, "RepairPDB")
    repaired = directory / "dvl2_dep_Repair.pdb"
    return {variant: foldx_variant(binary, repaired, directory / variant, "A", variant)["fold"]
            for variant in ("D441Y", "R415Q")}


def dvl_qc(args, raw):
    root = args.dvl_out_dir
    root.mkdir(parents=True, exist_ok=True)
    pdb = raw / "dvl2_fzd7.pdb"
    canonical_pdb(args.dvl_cif, pdb, {"A": ("O14641", 414, 511), "B": ("O75084", 257, 574)}, args.inputs)
    repaired = root / f"{pdb.stem}_Repair.pdb"
    if not repaired.is_file():
        run_fx(args.foldx_binary, pdb, root, "RepairPDB")
    elif pdb.read_bytes() != (root / pdb.name).read_bytes():
        raise ValueError("DVL2–FZD7 repair input does not match the adopted CIF and numbering")
    if not repaired.is_file():
        raise RuntimeError(f"RepairPDB output missing: {repaired}")
    wt = analyse_complex(args.foldx_binary, repaired, root / "wt_qc", "A,B")
    result = {"status": "pass" if wt["vdw_clash"] < WT_CLASH_LIMIT else "fail_wt_clash", "wt": wt,
              "vdw_clash_limit_kcal_mol": WT_CLASH_LIMIT,
              "constructs": {"A": "DVL2 414–511", "B": "FZD7 257–574"}}
    if result["status"] == "pass":
        ml = read_dvl_mit(args.dvl_mit_dir)
        mono = dvl_dep_monomer(args.foldx_binary, pdb, root / raw.name / "dep_monomer")
        result["variants"] = {}
        for variant in ("D441Y", "R415Q"):
            fx = foldx_variant(args.foldx_binary, repaired, root / raw.name / variant, "A", variant, ["A,B"])
            result["variants"][variant] = {"mit": ml[variant], "foldx": {
                "mono": mono[variant], "fold_cx": fx["fold"], "bind": fx["A,B"],
            }}
    return result


def foldx_scores(args, raw, rows):
    if not args.foldx_binary.is_file() or not os.access(args.foldx_binary, os.X_OK):
        raise FoldXUnavailable(f"FoldX executable unavailable at {args.foldx_binary}")
    repaired = DOMAIN / "repaired/shroom3_asd2_rock2_sbd_Repair.pdb"
    meta = json.loads((DOMAIN / "repaired/shroom3_asd2_rock2_sbd_repair_meta.json").read_text())
    if not repaired.is_file() or not math.isfinite(meta["elapsed_s"]) or meta.get("timeout"):
        raise RuntimeError("Existing SHROOM3–ROCK2 RepairPDB provenance failed QC")
    log = (DOMAIN / "repaired/shroom3_asd2_rock2_sbd_repair.log").read_text()
    if "RC: 0" not in log or "timeout" in log.lower():
        raise RuntimeError("Archived SHROOM3–ROCK2 RepairPDB log failed QC")
    wt = {}
    for group in ("A,BC", "A,B", "A,C"):
        wt[group] = analyse_complex(args.foldx_binary, repaired, raw / f"wt_{group}", group)
    if any(x["vdw_clash"] >= WT_CLASH_LIMIT for x in wt.values()):
        raise RuntimeError(f"Repaired SHROOM3–ROCK2 failed WT clash QC: {wt}")
    if "FoldX 5.1" not in (raw / "wt_A,BC/AnalyseComplex.log").read_text():
        raise FoldXUnavailable("WT QC did not report FoldX 5.1")
    print(f"FoldX 5.1 active; repaired SHROOM3–ROCK2 WT QC: {wt}", flush=True)

    def score(row):
        gene, variant = row["gene"], row["human_variant"]
        mono = BASE / f"stage_a_monomers/{gene.lower()}/repaired/{Path(MONOMERS[gene]).stem}_Repair.pdb"
        dest = raw / f"{gene}_{variant}"
        mono_axes = foldx_variant(args.foldx_binary, mono, dest / "mono", row["mono_chain"], variant)
        groups = ("A,BC", "A,B", "A,C")
        cx_axes = foldx_variant(args.foldx_binary, repaired, dest / "cx", row["chain"], variant, groups)
        outputs = {"mono": mono_axes["fold"], "fold_cx": cx_axes["fold"],
                   "bind": cx_axes["A,BC"], "bind_ab": cx_axes["A,B"], "bind_ac": cx_axes["A,C"]}
        print(f"FoldX {gene} {variant}: 5 matched runs", flush=True)
        return outputs

    with ThreadPoolExecutor(max_workers=3) as pool:
        for row, values in zip(rows, pool.map(score, rows), strict=True):
            for axis, value in values.items():
                row[f"foldx_{axis}"] = value["mean"]
                row[f"foldx_{axis}_sd"] = value["sd"]
    return {"status": "scored", "wt": wt, "archived_repair_elapsed_s": meta["elapsed_s"]}



def set_isds_scores(rows):
    """Calculate each version using the confidence-gated axes from its own engine."""
    for row in rows:
        ml_axes = []
        fx_axes = {}
        for axis, label, partner, fx_column in (
            ("mono", "monomer", "", "ddg_monomer"),
            ("fold_cx", "complex_context", "A,BC", "ddg_fold_abc"),
            ("bind", "binding", "A,BC", "ddg_binding_abc"),
        ):
            if row["mono_plddt" if axis == "mono" else "plddt"] < 50:
                continue
            mit = row.get(f"mit_{axis}")
            fx = row.get(f"foldx_{axis}")
            if mit is not None:
                ml_axes.append((label, partner, mit))
            if fx_significant(fx, row.get(f"foldx_{axis}_sd"), 0):
                fx_axes[fx_column] = fx

        if ml_axes:
            row["mit_isds_v2"] = compute_isds_v2(
                comavi_tier=row["tier"], axes=ml_axes, energy_backend="stab_ddg",
                calibration_mode="uniform_2x_adr0023", evaluation_scope="multimer_complex",
                metal_coordinating=False,
            ).isds_v2
        else:
            row["mit_isds_v2"] = None
        isds = calculate_isds_v1(pd.Series({"comavi_tier": row["tier"], **fx_axes}), ["abc"])["isds_v1"]
        row["foldx_isds_v1"] = None if pd.isna(isds) else float(isds)


def mechanism_classes(row, engine, cutoff):
    hits = set()
    for axis in AXES:
        ddg = row.get(f"{engine}_{axis}")
        plddt = row["mono_plddt" if axis == "mono" else "plddt"]
        if ddg is None or plddt < 50 or abs(ddg) < cutoff:
            continue
        if engine == "foldx" and not fx_significant(ddg, row.get(f"foldx_{axis}_sd"), cutoff):
            continue
        hits.add(("binding" if axis == "bind" else "stability", "destabilizing" if ddg > 0 else "stabilizing"))
    return hits


def roc_auc(positive, negative):
    """P(score_pos > score_neg) plus half credit for ties."""
    if not positive or not negative:
        return None
    return sum((a > b) + 0.5 * (a == b) for a in positive for b in negative) / (len(positive) * len(negative))


def discrimination(rows, score_column):
    positives = [r[score_column] for r in rows if r["role"] == POS and r.get(score_column) is not None]
    negatives = [r[score_column] for r in rows if r["role"] == NEG and r.get(score_column) is not None]
    return {"auc": roc_auc(positives, negatives), "n_positive": len(positives), "n_negative": len(negatives)}


def engine_discrimination(rows):
    return {
        engine: {
            "binding_only_signed": discrimination(rows, f"{engine}_bind"),
            "max_abs_ddg": discrimination(rows, f"{engine}_max_abs"),
            isds: discrimination(rows, f"{engine}_{isds}"),
        }
        for engine, isds in (("mit", "isds_v2"), ("foldx", "isds_v1"))
    }


def subunit_discrimination(rows):
    summary = {}
    for gene in TARGETS:
        subset = [r for r in rows if r.get("gene") == gene]
        summary[gene] = {
            "n_positive": sum(r["role"] == POS for r in subset),
            "n_negative": sum(r["role"] == NEG for r in subset),
            **engine_discrimination(subset),
        }
    return summary


def hit_metrics(rows, eligible, hits):
    positive = [r for r in rows if r["role"] == POS and eligible(r)]
    negative = [r for r in rows if r["role"] == NEG and eligible(r)]
    tp = sum(hits(r) for r in positive)
    tn = sum(not hits(r) for r in negative)
    return {"sensitivity": tp / len(positive) if positive else None, "tp": tp, "n_positive": len(positive),
            "specificity": tn / len(negative) if negative else None, "tn": tn, "n_negative": len(negative)}


def summarize(rows):
    for engine in ("mit", "foldx"):
        for r in rows:
            energies = [r[f"{engine}_{a}"] for a in AXES if r.get(f"{engine}_{a}") is not None
                        and r["mono_plddt" if a == "mono" else "plddt"] >= 50]
            r[f"{engine}_max_abs"] = max(map(abs, energies), default=None)
    summary = engine_discrimination(rows)
    summary["per_subunit"] = subunit_discrimination(rows)
    for label, (fx_cut, ml_cut) in CUTS.items():
        both = lambda r: all(r.get(f"{e}_bind") is not None for e in ("foldx", "mit"))
        for r in rows:
            fx, ml = mechanism_classes(r, "foldx", fx_cut), mechanism_classes(r, "mit", ml_cut)
            r[f"dual_{label}"] = ("; ".join(" ".join(call) for call in sorted(fx & ml)) or "no concordant class"
                                   if both(r) else "unavailable")
        summary[label] = {
            "mit_binding_destabilization": hit_metrics(rows, lambda r: r.get("mit_bind") is not None,
                lambda r: r["plddt"] >= 50 and r["mit_bind"] >= ml_cut),
            "foldx_binding_destabilization": hit_metrics(rows, lambda r: r.get("foldx_bind") is not None,
                lambda r: r["plddt"] >= 50 and r["foldx_bind"] >= fx_cut
                and fx_significant(r["foldx_bind"], r.get("foldx_bind_sd"), fx_cut)),
            "dual_binding_destabilization": hit_metrics(rows, both,
                lambda r: "binding destabilizing" in r[f"dual_{label}"]),
            "dual_binding_destabilization_tier_1_2": hit_metrics(rows, both,
                lambda r: "binding destabilizing" in r[f"dual_{label}"] and r["tier"] in {"Tier 1", "Tier 2"}),
        }
    matched = [r for r in rows if r.get("mit_crystal_bind") is not None and r.get("mit_bind") is not None]
    crystal = {"n_matched": len(matched), "binding_auc": discrimination(matched, "mit_crystal_bind")}
    for label, fx, cx in [("binding", "mit_bind", "mit_crystal_bind"),
                          ("complex_fold", "mit_fold_cx", "mit_crystal_fold")]:
        if matched:
            a, b = [r[fx] for r in matched], [r[cx] for r in matched]
            rho = float(spearmanr(a, b).statistic) if len(set(a)) > 1 and len(set(b)) > 1 else None
            crystal[label] = {"spearman_rho": rho,
                              "sign_matches": sum(bool(np.sign(x) == np.sign(y)) for x, y in zip(a, b)),
                              "mean_abs_difference": mean(abs(x - y) for x, y in zip(a, b))}
    summary["5f5p_vs_af3_mit"] = crystal
    return summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--engine", choices=("mit", "foldx", "both"), default="both")
    parser.add_argument("--out-dir", type=Path, default=INPUTS, help="Untracked run artifacts")
    parser.add_argument("--results-dir", type=Path, default=RESULTS_DIR)
    parser.add_argument("--manifest", type=Path, default=MANIFEST)
    parser.add_argument("--inputs", type=Path, default=INPUTS, help="Canonical FASTAs and 5F5P.cif")
    parser.add_argument("--af3", type=Path, default=AF3)
    parser.add_argument("--monomer-dir", type=Path, default=HOME / "mavis_v8/structures")
    parser.add_argument("--mit-python", type=Path, default=REPO.parent / "venv-open-ddg/bin/python")
    parser.add_argument("--models-dir", type=Path, default=resolve_models_dir())
    parser.add_argument("--foldx-binary", type=Path, default=Path(
        shutil.which("foldx") or HOME / "Downloads/foldx5_Mac_0/foldx_20270131"))
    parser.add_argument("--dvl-cif", type=Path, default=DVL_MIT / DVL_FILENAME)
    parser.add_argument("--dvl-mit-dir", type=Path, default=DVL_MIT)
    parser.add_argument("--dvl-out-dir", type=Path, default=DVL_DIR)
    args = parser.parse_args()
    args.out_dir = args.out_dir.resolve()
    args.foldx_binary = args.foldx_binary.expanduser().absolute()
    args.out_dir.mkdir(parents=True, exist_ok=True)
    raw = Path(mkdtemp(dir=args.out_dir, prefix="run_"))
    print(f"Raw run artifacts: {raw}", flush=True)

    rows = read_manifest(args.manifest)
    verify_manifest_alignment(rows, args.inputs)
    af3 = raw / "shroom3_asd2_rock2_sbd.pdb"
    canonical_pdb(args.af3, af3, {c: (acc, s, e) for acc, chains, s, e in TARGETS.values() for c in chains},
                  args.inputs)
    monomers = {g: args.monomer_dir / name for g, name in MONOMERS.items()}
    structural_rows(rows, af3, monomers)
    crystal = raw / "5f5p_AB_vs_CD.pdb"
    if args.engine in {"both", "mit"}:
        model = MMCIFParser(QUIET=True).get_structure("5F5P", args.inputs / "5F5P.cif")[0]
        write_pdb(model, crystal, "ABCD")
    foldx_status = {"status": "not_requested"}
    dvl = {"status": "not_requested"}

    # Jobs write disjoint columns. Publish tables only after the selected jobs finish.
    with ThreadPoolExecutor(max_workers=2) as pool:
        mit_job = pool.submit(mit_scores, args, raw, rows, af3, monomers, crystal) if args.engine != "foldx" else None
        if args.engine != "mit":
            try:
                foldx_status = foldx_scores(args, raw, rows)
                dvl = dvl_qc(args, raw)
            except FoldXUnavailable as error:
                rerun = [sys.executable, str(Path(__file__).resolve()), "--engine", "both",
                         "--out-dir", str(args.out_dir), "--foldx-binary", str(args.foldx_binary)]
                foldx_status = {"status": "skipped", "reason": str(error), "rerun": shlex.join(rerun)}
                dvl = {"status": "foldx_unavailable"}
                print(f"{error}\nPost-renewal command: {foldx_status['rerun']}", flush=True)
        if mit_job is not None:
            mit_job.result()

    set_isds_scores(rows)
    summary = summarize(rows)
    summary["assembly_qc"] = annotate_assembly_qc(rows, load_pdb(af3)[0])
    summary.update(foldx_status=foldx_status, dvl2_fzd7=dvl, raw_dir=str(raw), n_controls=len(rows),
                   method={
                       "geometry": "COMAVI disruption score with the opposite protein as one partner; "
                                   "contacts count unique partner residues within 5 Å of a heavy atom at the site. "
                                   "Monomer confidence and geometry use the matching CIF when present, "
                                   "with CA coordinates verified against the scoring PDB.",
                       "rock_copy": "Nearest opposite-partner heavy atom chooses the primary ROCK chain before scoring",
                       "mit": "CPU, StaB-ddG seed 42 and 20 draws, ADR 0023 2x on all axes; "
                              "A vs BC retains both ROCK2 chains, A vs B/C uses the indicated physical subcomplex",
                       "5f5p": "Biological assembly 1, native AB Shroom2 vs CD ROCK1, matched published substitutions",
                       "foldx": "Five matched-WT replicates; significance requires |mean| >= 1.96 SD; "
                                "pairwise AnalyseComplex evaluates the indicated groups from the same mutant and WT",
                       "binding_auc": "Signed positive ΔΔG ranks expected binding loss above controls",
                       "classification": "Same sign and mechanism class on both engines; main binding axis is A vs BC",
                   })
    write_evaluation(args.results_dir, rows, summary)
    print(pd.DataFrame(rows).to_string(index=False, float_format=lambda v: f"{v:.4f}"), flush=True)
    return 0


def write_evaluation(results_dir, rows, summary):
    results_dir.mkdir(parents=True, exist_ok=True)
    geometry = ("chain", "mono_chain", "mono_plddt", "plddt", "min_partner_dist_A",
                "n_interface_contacts", "tier", "structural_score")
    engine_axes = (*AXES, "bind_ab", "bind_ac")
    fields = [
        *FIELDS, *geometry, "mutation_stoichiometry", "stabddg_assembly_flag",
        *(f"mit_{axis}" for axis in engine_axes), "mit_isds_v2", "mit_max_abs",
        *(f"mit_{axis}_other_copy" for axis in engine_axes[1:]),
        "crystal_chain", "crystal_dist_A", "crystal_contacts", "mit_crystal_fold", "mit_crystal_bind",
        *(f"foldx_{axis}{suffix}" for axis in engine_axes for suffix in ("", "_sd")),
        "foldx_isds_v1", "foldx_max_abs", "dual_primary", "dual_sensitivity",
    ]
    output = results_dir / "chd_shroom3_rock2_controls_v12.csv"
    with output.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    dump_json(results_dir / "chd_shroom3_rock2_controls_summary_v12.json", summary)


if __name__ == "__main__":
    raise SystemExit(main())
