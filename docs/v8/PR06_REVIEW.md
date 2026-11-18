# PR-06 review record: biological assemblies and deterministic analysis views

## Intended changes

- Parse PDBx/mmCIF biological-assembly operations.
- Expand operation expressions using PDBx right-to-left semantics.
- Assign stable identities to every generated physical component copy.
- Verify and load assembly-realization bundles.
- Require an explicit analysis-view specification.
- Validate target, partner, nucleic-acid, and nonpolymer roles.
- Transform coordinates only for selected physical copies.
- Select alternate conformers deterministically.
- Assign reversible FoldX-facing chain IDs.
- Gate export on reference-residue identity and coordinate completeness.
- Emit a PDB only when every fatal gate passes.
- Preserve blocked review bundles without a PDB.
- Correct set/frozenset serialization so hashes are stable across processes.
- Clarify FoldX 5 rotabase automatic generation without enabling scoring.

## Explicit non-changes

- No changes under `scripts/comavi_v7/`.
- No changes to the frozen benchmark or ISDS-v1.
- No FoldX command is invoked.
- No generated rotabase is captured yet.
- No `RepairPDB`, `BuildModel`, `Stability`, or `AnalyseComplex` result exists.
- No `DNAContact` or `complexWithDNA` result exists.
- No protein-DNA value is folded into ISDS-v1.
- No claim is made that the real 6LTJ archive file has passed this environment's
  integration test.

## Scientific review checklist

- [x] Assembly operators come from verified source mmCIF data.
- [x] Parenthetical operation groups are applied from right to left.
- [x] Operation expansion has an explicit maximum-instance bound.
- [x] Repeated copies have independent physical identifiers.
- [x] The source mmCIF, inspection, mapping, and assembly hashes are cross-checked.
- [x] Protein partners are explicit; all-versus-all inference is absent.
- [x] DNA/RNA roles are checked against source polymer types.
- [x] Retained nonpolymers are explicit and water is rejected.
- [x] Alternate-conformer selection is deterministic and recorded.
- [x] Target reference identity is checked before export.
- [x] Blocked views cannot emit a PDB.
- [x] Chain and residue mappings are reversible and hashed.
- [x] Manifest summaries are recomputed during verified loading.
- [x] FoldX readiness remains false until a scoring smoke test succeeds.

## Commands to run

```bash
python -m pip install -e .
python -m unittest discover -s tests/v8 -p 'test_*.py' -v
python -m compileall -q src/comavi tests/v8

tmp="$(mktemp -d)"
comavi structure inspect tests/v8/fixtures/minimal_cryo_em.cif \
  --assembly 1 \
  --out "$tmp/inspection"
comavi structure assemble tests/v8/fixtures/minimal_cryo_em.cif \
  --inspection "$tmp/inspection" \
  --out "$tmp/assembly"
```

Reference mapping and view preparation use the dynamic component IDs produced
by the preceding stages; the unit and CLI tests exercise the complete path.
