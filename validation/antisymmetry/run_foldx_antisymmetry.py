#!/usr/bin/env python3
"""Direct/reverse antisymmetry for FoldX 5.1 on COMAVI's 63 measured comparisons.

Standard library only: it needs no pandas, numpy or torch, so any python3 >= 3.10 runs it.

For every row of inputs/calibration_measured_values.csv this computes the forward
ddG (wild type -> variant) and the reverse ddG (variant -> wild type, scored on the
FoldX-built mutant structure). Perfect antisymmetry gives ddG_rev = -ddG_fwd; the
reported statistics are the Pearson correlation between forward and reverse
(-1 is perfect) and the bias <delta> = mean(ddG_fwd + ddG_rev), following the
convention used for the S669 / Ssym benchmarks.

Stability rows (axis "Monomer fold") use BuildModel total energies.
Binding rows use BuildModel followed by AnalyseComplex on the wild-type and mutant
models, so the quantity is the interaction energy between the named chain groups.

The mutant structures FoldX builds are kept under <out>/structures/ so the same
reverse set can afterwards be scored with ThermoMPNN and StaB-ddG.

Run it natively on a machine with a licensed FoldX 5.1 (not inside the Claude
Science sandbox, which is Linux aarch64 and has no FoldX):

    export FOLDX_BINARY=/path/to/foldx           # or pass --foldx
    export COMAVI_STRUCTURES_DIR=/path/to/structures
    python validation/antisymmetry/run_foldx_antisymmetry.py --dry-run
    python validation/antisymmetry/run_foldx_antisymmetry.py --runs 5

--dry-run resolves every structure, chain and mutation and writes nothing, so the
mapping can be checked before spending the FoldX time.
"""
from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import csv

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "src"))
from comavi import paths as cpaths  # noqa: E402

# system -> (structure file, default mutated chain, partner chains for AnalyseComplex)
# Mirrors run_open_benchmark.run_calibration_sweep so both read the same structures.
SYSTEMS = {
    "BRCA1 BRCT":      ("1JNX_processed.pdb", "X", None),
    "Hb tetramer":     ("2HHB.pdb",           "B", ("B", "C")),
    "Barnase-barstar": ("1BRS.pdb",           None, ("A", "D")),
    "TEM1-BLIP":       ("1JTG.pdb",           None, ("B", "A")),
}
TOKEN = re.compile(r"^([A-Z])([A-Z]?)(\d+)([A-Z])$")


def norm_system(name: str) -> str:
    """Match the CSV's en-dash system names against the ASCII keys above."""
    return name.replace("–", "-").replace("—", "-").strip()


def parse_token(token: str, default_chain: str | None) -> tuple[str, str, int, str]:
    m = TOKEN.match(token.strip())
    if not m:
        raise ValueError(f"unparseable variant token: {token!r}")
    wt, chain, pos, alt = m.group(1), m.group(2), int(m.group(3)), m.group(4)
    if not chain:
        if default_chain is None:
            raise ValueError(f"{token!r} carries no chain and its system has no default")
        chain = default_chain
    return wt, chain, pos, alt


# Extra places this repository keeps structures that find_structure does not search.
IN_REPO_DIRS = (
    REPO / "supplement" / "brct" / "foldx_job",
    REPO / "validation" / "structures",
    REPO / "validation" / "zn_pilot" / "structures",
)


_FETCH_TRIED: dict[str, Path | None] = {}


def fetch_rcsb(filename: str, cache: Path) -> Path | None:
    """Download a bare 4-character RCSB entry into the cache. Returns None on failure.

    Memoised: several rows share a structure, so a miss is reported once, not once a row.
    """
    import urllib.request

    if filename in _FETCH_TRIED:
        return _FETCH_TRIED[filename]

    stem = Path(filename).stem
    if len(stem) != 4 or not stem.isalnum():
        return None
    cache.mkdir(parents=True, exist_ok=True)
    dest = cache / filename
    url = f"https://files.rcsb.org/download/{stem.upper()}.pdb"
    try:
        with urllib.request.urlopen(url, timeout=60) as r:
            if r.status != 200:
                _FETCH_TRIED[filename] = None
                return None
            data = r.read()
        if not data.startswith(b"HEADER") and b"ATOM" not in data[:4096]:
            _FETCH_TRIED[filename] = None
            return None
        dest.write_bytes(data)
        print(f"    fetched {url} -> {dest}")
        _FETCH_TRIED[filename] = dest
        return dest
    except Exception as exc:
        print(f"    could not fetch {url}: {type(exc).__name__}: {exc}")
        _FETCH_TRIED[filename] = None
        return None


def resolve_structure(filename: str, root: Path, allow_fetch: bool = True) -> Path:
    """Structures root, then the RCSB cache, then this repo, then RCSB itself."""
    p = cpaths.find_structure(filename, root, cpaths.TABLE1_SUBDIR, cpaths.RCSB_DERIVED_SUBDIR)
    if p.is_file():
        return p
    cache = cpaths.rcsb_cache_dir()
    cached = cache / filename
    if cached.is_file():
        return cached
    for d in IN_REPO_DIRS:
        candidate = d / filename
        if candidate.is_file():
            return candidate
    if allow_fetch:
        got = fetch_rcsb(filename, cache)
        if got is not None:
            return got
    return p


AA3TO1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
    "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
    "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "MSE": "M", "HSD": "H", "HSE": "H", "HSP": "H", "CSO": "C", "SEC": "U",
}


def residue_at(pdb: Path, chain: str, pos: int) -> str | None:
    """One-letter residue at (chain, author position), read from ATOM/HETATM records."""
    for raw in pdb.read_text(encoding="utf-8", errors="replace").splitlines():
        if not raw.startswith(("ATOM", "HETATM")):
            continue
        if raw[21:22].strip() != chain:
            continue
        resseq = raw[22:26].strip()
        icode = raw[26:27].strip()
        if icode or not resseq.lstrip("-").isdigit() or int(resseq) != pos:
            continue
        return AA3TO1.get(raw[17:20].strip().upper())
    return None


def check_wild_type(jobs: list[dict]) -> list[str]:
    """Confirm each job's WT residue is the one in its structure. Returns problem lines."""
    problems = []
    for j in jobs:
        if not j["structure"].is_file():
            continue
        found = residue_at(j["structure"], j["chain"], j["pos"])
        if found is None:
            problems.append(f"{j['system']:18s} {j['variant']:9s} "
                            f"chain {j['chain']} position {j['pos']} not present in "
                            f"{j['structure'].name}")
        elif found != j["wt"]:
            problems.append(f"{j['system']:18s} {j['variant']:9s} expects {j['wt']} at "
                            f"chain {j['chain']} {j['pos']} but {j['structure'].name} "
                            f"has {found}")
    return problems


def foldx(binary: Path, args: list[str], cwd: Path) -> None:
    subprocess.run([str(binary), *args, "--output-dir=.", "--ionStrength=0.05",
                    "--pH=7.0", "--temperature=298.0"],
                   cwd=cwd, capture_output=True, text=True, check=True)


def link_rotabase(binary: Path, work: Path) -> None:
    rb = Path(os.environ.get("FOLDX_ROTABASE", binary.parent / "rotabase.txt"))
    if rb.is_file() and not (work / "rotabase.txt").exists():
        try:
            os.symlink(rb, work / "rotabase.txt")
        except OSError:
            shutil.copy2(rb, work / "rotabase.txt")


def build_model(binary: Path, work: Path, pdb_name: str, mutation: str,
                runs: int) -> tuple[float, float]:
    """BuildModel one mutation; return (average total-energy ddG, replicate SD)."""
    (work / "individual_list.txt").write_text(mutation + ";\n", encoding="utf-8")
    foldx(binary, ["--command=BuildModel", f"--pdb={pdb_name}",
                   "--mutant-file=individual_list.txt", f"--numberOfRuns={runs}",
                   "--moveNeighbours=1"], work)
    avg = sorted(work.glob("Average_*.fxout"))
    if not avg:
        raise RuntimeError(f"no Average_*.fxout in {work}")
    # FoldX 5.1 writes the Pdb column of Average_*.fxout WITHOUT a .pdb extension
    # ("<stem>_Repair_1"), so the data row is identified by its numeric fields, not
    # by the file name. Columns: [0] Pdb, [1] SD, [2] total energy.
    for line in avg[0].read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 3 or parts[0].strip().lower() == "pdb":
            continue
        try:
            sd, total = float(parts[1]), float(parts[2])
        except ValueError:
            continue
        return total, sd
    raise RuntimeError(
        f"no energy row parsed in {avg[0]}; first lines: "
        + " | ".join(avg[0].read_text(errors="replace").splitlines()[:12])[:400])


_AC_SEQ = [0]


def analyse_complex(binary: Path, work: Path, pdb_name: str, pair: tuple[str, str]) -> float:
    """AnalyseComplex interaction energy for one chain pair.

    Each call runs in a directory of its own holding only the PDB being analysed.
    Globbing Interaction_*.fxout in a shared directory picks the alphabetically
    first file rather than this call's output, so once both the mutant and the
    WT_ model have been analysed in one place every call reads the same file and
    the mutant-minus-wild-type difference silently collapses to exactly 0.
    """
    _AC_SEQ[0] += 1
    run_dir = work / f"ac_{_AC_SEQ[0]:04d}"
    run_dir.mkdir()
    shutil.copy2(work / pdb_name, run_dir / pdb_name)
    link_rotabase(binary, run_dir)
    foldx(binary, ["--command=AnalyseComplex", f"--pdb={pdb_name}",
                   f"--analyseComplexChains={pair[0]},{pair[1]}"], run_dir)
    out = sorted(run_dir.glob("Interaction_*.fxout"))
    if len(out) > 1:
        raise RuntimeError(f"{len(out)} Interaction files in {run_dir}; expected exactly 1")
    if not out:
        raise RuntimeError(f"no Interaction_*.fxout in {run_dir}")
    # Interaction_*.fxout DOES carry the extension ("./view.pdb"). Columns:
    # [0] Pdb, [1] Group1, [2] Group2, [5] Interaction Energy. Groups can be
    # multi-chain strings, so compare them as chain sets rather than by membership.
    want = {frozenset(pair[0]), frozenset(pair[1])}
    for line in out[0].read_text(encoding="utf-8", errors="replace").splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) <= 5 or parts[0].strip().lower() == "pdb":
            continue
        if {frozenset(parts[1].strip()), frozenset(parts[2].strip())} != want:
            continue
        try:
            return float(parts[5])
        except ValueError:
            continue
    raise RuntimeError(
        f"no interaction row for {pair} in {out[0]}; first lines: "
        + " | ".join(out[0].read_text(errors="replace").splitlines()[:12])[:400])


def _spread(xs: list[float]) -> tuple[float, float]:
    """(mean, sample SD) of a short list."""
    n = len(xs)
    m = sum(xs) / n
    if n < 2:
        return m, 0.0
    return m, (sum((x - m) ** 2 for x in xs) / (n - 1)) ** 0.5


def binding_delta(binary: Path, work: Path, mut_pdbs: list[Path], wt_pdbs: list[Path],
                  pair: tuple[str, str]) -> tuple[float, float]:
    """Interaction-energy ddG over every replicate model pair; returns (mean, SD).

    Scoring only model 0 gives a point value with no scatter, so a bias cannot be
    told from FoldX's own replicate noise. AnalyseComplex is cheap next to
    BuildModel, so all replicates are scored.
    """
    muts = [analyse_complex(binary, work, p.name, pair) for p in mut_pdbs]
    wts = [analyse_complex(binary, work, p.name, pair) for p in wt_pdbs]
    if len(set(muts)) == 1 and len(set(wts)) == 1 and muts[0] == wts[0]:
        raise RuntimeError(
            f"mutant and wild-type interaction energies all identical ({muts[0]}); "
            "the wrong output file was read")
    k = min(len(muts), len(wts))
    deltas = [muts[i] - wts[i] for i in range(k)]
    return _spread(deltas)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--foldx", default=os.environ.get("FOLDX_BINARY"))
    ap.add_argument("--structures-dir", default=None)
    ap.add_argument("--runs", type=int, default=5, help="FoldX replicates (paper uses 5)")
    ap.add_argument("--out", default=str(REPO / "validation" / "antisymmetry" / "out"))
    ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--limit", type=int, default=0,
                    help="run only the first N rows of each system (smoke test)")
    ap.add_argument("--no-fetch", action="store_true",
                    help="do not download missing public RCSB entries")
    a = ap.parse_args()

    root = cpaths.structures_root(a.structures_dir)
    with open(REPO / "inputs" / "calibration_measured_values.csv", newline="",
              encoding="utf-8") as fh:
        cal = list(csv.DictReader(fh))
    out_dir = Path(a.out)
    struct_out = out_dir / "structures"

    jobs = []
    for i, r in enumerate(cal):
        sy = norm_system(str(r["system"]))
        if sy not in SYSTEMS:
            raise ValueError(f"row {i}: unknown system {r['system']!r}")
        fname, default_chain, pair = SYSTEMS[sy]
        wt, chain, pos, alt = parse_token(str(r["variant"]), default_chain)
        jobs.append({"row": i, "variant": str(r["variant"]), "system": sy,
                     "axis": str(r["axis"]), "measured_kcal": r["measured_kcal"],
                     "foldx_ddg_released": r.get("foldx_ddg"),
                     "structure": resolve_structure(fname, root, allow_fetch=not a.no_fetch),
                     "chain": chain,
                     "wt": wt, "pos": pos, "alt": alt, "pair": pair})

    missing = sorted({str(j["structure"]) for j in jobs if not j["structure"].is_file()})
    print(f"resolved {len(jobs)} rows across {len({j['system'] for j in jobs})} systems; "
          f"structures root {root}")
    for sy in sorted({j["system"] for j in jobs}):
        ex = [j for j in jobs if j["system"] == sy]
        print(f"  {sy:18s} n={len(ex):3d} structure={ex[0]['structure'].name:24s} "
              f"chains={sorted({j['chain'] for j in ex})} pair={ex[0]['pair']}")
    if missing:
        print("\nMISSING STRUCTURES \u2014 set --structures-dir or COMAVI_STRUCTURES_DIR"
              " (a public RCSB entry is fetched automatically unless --no-fetch):")
        for m in missing:
            print("   ", m)
        return 2
    if a.limit:
        kept, seen = [], {}
        for j in jobs:
            seen[j["system"]] = seen.get(j["system"], 0) + 1
            if seen[j["system"]] <= a.limit:
                kept.append(j)
        print(f"\n--limit {a.limit}: {len(kept)} of {len(jobs)} rows "
              f"({a.limit} per system) will be scored.")
        jobs = kept

    problems = check_wild_type(jobs)
    if problems:
        print(f"\nWILD-TYPE MISMATCHES ({len(problems)} of {len(jobs)}) — these would mutate the "
              "wrong residue or fail inside FoldX:")
        for line in problems:
            print("   ", line)
    else:
        print(f"\nwild-type residues verified against the structures for all {len(jobs)} rows.")

    if a.dry_run:
        print("\ndry run: nothing executed.")
        return 0
    if problems:
        print("refusing to run with wild-type mismatches; fix the mapping first.",
              file=sys.stderr)
        return 3
    if not a.foldx:
        print("error: no FoldX binary; pass --foldx or set FOLDX_BINARY", file=sys.stderr)
        return 2

    binary = Path(a.foldx).expanduser().resolve()
    out_dir.mkdir(parents=True, exist_ok=True)
    struct_out.mkdir(parents=True, exist_ok=True)
    rows, repaired_cache = [], {}

    with tempfile.TemporaryDirectory(prefix="comavi_antisym_") as tmp:
        base = Path(tmp)
        for n, j in enumerate(jobs, 1):
            tag = f"{j['system'].replace(' ', '_')}_{j['variant']}"
            print(f"[{n}/{len(jobs)}] {tag}", flush=True)
            try:
                key = str(j["structure"])
                if key not in repaired_cache:
                    rdir = base / f"repair_{len(repaired_cache)}"
                    rdir.mkdir()
                    shutil.copy2(j["structure"], rdir / j["structure"].name)
                    link_rotabase(binary, rdir)
                    foldx(binary, ["--command=RepairPDB", f"--pdb={j['structure'].name}"], rdir)
                    rep = next(rdir.glob("*_Repair.pdb"))
                    repaired_cache[key] = rep
                repaired = repaired_cache[key]

                # forward
                fdir = base / f"fwd_{n}"
                fdir.mkdir()
                shutil.copy2(repaired, fdir / repaired.name)
                link_rotabase(binary, fdir)
                fwd_stab, fwd_sd = build_model(
                    binary, fdir, repaired.name,
                    f"{j['wt']}{j['chain']}{j['pos']}{j['alt']}", a.runs)
                mut_pdbs = sorted(p for p in fdir.glob(f"{repaired.stem}_1_*.pdb")
                                  if not p.name.startswith("WT_"))
                wt_pdbs = sorted(fdir.glob(f"WT_{repaired.stem}_1_*.pdb"))
                if not mut_pdbs or not wt_pdbs:
                    raise RuntimeError("BuildModel produced no model PDBs")
                mut_pdb, wt_pdb = mut_pdbs[0], wt_pdbs[0]

                if j["pair"] is None:
                    fwd, fwd_spread = fwd_stab, fwd_sd
                else:
                    fwd, fwd_spread = binding_delta(binary, fdir, mut_pdbs, wt_pdbs, j["pair"])

                kept = struct_out / f"{tag}_mutant.pdb"
                shutil.copy2(mut_pdb, kept)

                # reverse, on the mutant structure
                rdir2 = base / f"rev_{n}"
                rdir2.mkdir()
                shutil.copy2(mut_pdb, rdir2 / "mutant.pdb")
                link_rotabase(binary, rdir2)
                rev_stab, rev_sd = build_model(
                    binary, rdir2, "mutant.pdb",
                    f"{j['alt']}{j['chain']}{j['pos']}{j['wt']}", a.runs)
                if j["pair"] is None:
                    rev, rev_spread = rev_stab, rev_sd
                else:
                    rmut = sorted(p for p in rdir2.glob("mutant_1_*.pdb")
                                  if not p.name.startswith("WT_"))
                    rwt = sorted(rdir2.glob("WT_mutant_1_*.pdb"))
                    if not rmut or not rwt:
                        raise RuntimeError("reverse BuildModel produced no model PDBs")
                    rev, rev_spread = binding_delta(binary, rdir2, rmut, rwt, j["pair"])

                rows.append({**{k: j[k] for k in ("variant", "system", "axis", "measured_kcal",
                                                  "foldx_ddg_released", "chain", "wt", "pos", "alt")},
                             "structure": j["structure"].name,
                             "ddg_fwd": round(fwd, 4), "ddg_rev": round(rev, 4),
                             "sd_fwd": round(fwd_spread, 4), "sd_rev": round(rev_spread, 4),
                             "sum_fwd_rev": round(fwd + rev, 4),
                             "mutant_pdb": kept.name, "status": "ok", "error": ""})
            except Exception as exc:  # one bad row must not lose the run
                rows.append({"variant": j["variant"], "system": j["system"], "axis": j["axis"],
                             "measured_kcal": j["measured_kcal"],
                             "foldx_ddg_released": j.get("foldx_ddg_released"),
                             "chain": j["chain"], "wt": j["wt"], "pos": j["pos"], "alt": j["alt"],
                             "structure": j["structure"].name, "ddg_fwd": None, "ddg_rev": None,
                             "sd_fwd": None, "sd_rev": None,
                             "sum_fwd_rev": None, "mutant_pdb": "", "status": "failed",
                             "error": f"{type(exc).__name__}: {exc}"[:300]})
                print(f"    FAILED: {rows[-1]['error']}", flush=True)

    fields = ["variant", "system", "axis", "measured_kcal", "foldx_ddg_released", "chain",
              "wt", "pos", "alt", "structure", "ddg_fwd", "ddg_rev", "sd_fwd", "sd_rev",
              "sum_fwd_rev", "mutant_pdb", "status", "error"]
    stem = f"foldx_antisymmetry_limit{a.limit}" if a.limit else "foldx_antisymmetry_63"
    out_csv = out_dir / f"{stem}.csv"
    with open(out_csv, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        for row in rows:
            w.writerow({k: row.get(k, "") for k in fields})

    ok = [r for r in rows if r["status"] == "ok"]
    print(f"\nwrote {out_csv}  ({len(ok)} ok, {len(rows) - len(ok)} failed)")
    print(f"mutant structures in {struct_out}")

    def pearson(xs: list[float], ys: list[float]) -> float | None:
        n = len(xs)
        if n < 3:
            return None
        mx, my = sum(xs) / n, sum(ys) / n
        sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
        sxx = sum((x - mx) ** 2 for x in xs)
        syy = sum((y - my) ** 2 for y in ys)
        if sxx <= 0 or syy <= 0:
            return None
        return sxy / (sxx * syy) ** 0.5

    if len(ok) > 2:
        print("\n=== antisymmetry (perfect = -1.000, bias 0.00) ===")
        groups = [("all", ok)]
        for ax in sorted({r["axis"] for r in ok}):
            groups.append((ax, [r for r in ok if r["axis"] == ax]))
        for label, grp in groups:
            if len(grp) > 2:
                r = pearson([g["ddg_fwd"] for g in grp], [g["ddg_rev"] for g in grp])
                bias = sum(g["sum_fwd_rev"] for g in grp) / len(grp)
                rtxt = f"{r:+.3f}" if r is not None else "n/a"
                noise = sum(g["sd_fwd"] + g["sd_rev"] for g in grp) / (2 * len(grp))
                print(f"  {label:14s} n={len(grp):3d}  r(fwd,rev) = {rtxt}  "
                      f"bias = {bias:+.3f}  mean replicate SD = {noise:.3f} kcal/mol")
        print("\nStatistics are descriptive here; the reported table is rebuilt in-session "
              "from this CSV alongside the ThermoMPNN and StaB-ddG passes.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
