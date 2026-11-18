# PDB 6LTJ real-system integration gate

This directory records the expected high-level outcome of the first real
cryo-EM and nucleoprotein integration case for COMAVI v8. The coordinate file
is not committed here. Exact compressed and uncompressed archive hashes are
pinned in `studies/baf_chd/structures/6LTJ.lock.json`.

Reproduce the complete study preflight with:

```bash
PYTHONPATH=src python studies/baf_chd/prepare_6ltj.py \
  /path/to/6LTJ.cif.gz \
  --out work/baf_6ltj \
  --json
```

The command verifies structure inventory, mmCIF reference segments, component-
reference mappings, biological assembly, four explicit analysis views, eight
pilot residue gates, and the independent wild-type protein-DNA geometry
baseline. It does not invoke FoldX or estimate DNA binding energy.
