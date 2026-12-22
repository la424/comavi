"""Offline checks for the locked SHROOM3–ROCK2 control benchmark."""
from collections import Counter
import csv
import json
from pathlib import Path
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts"))
import run_shroom3_rock2_controls as controls  # noqa: E402


def test_locked_control_manifest():
    rows = controls.read_manifest(controls.MANIFEST)
    assert Counter(r["role"] for r in rows) == {controls.POS: 7, controls.NEG: 6}
    # Independently checked reference letters from Q8TF72/O75116 and both AF3 copies.
    expected_wt = {
        "SHROOM3": {1806: "T", 1833: "K", 1847: "L", 1854: "R", 1864: "G", 1894: "L"},
        "ROCK2": {690: "M", 871: "Y", 872: "F", 875: "L", 879: "Q", 882: "E"},
    }
    mapped = {}
    for row in rows:
        variant = row["human_variant"]
        assert expected_wt[row["gene"]][int(variant[1:-1])] == variant[0]
        if row["source_accession"] == "NP_056571.2":
            assert row["provenance_id"] == "PMID:25171888"
            mapped[row["source_variant"]] = (row["mouse_uniprot_variant"], variant)
    assert mapped == {"R1838C": ("R1844C", "R1854C"), "R1838A": ("R1844A", "R1854A")}


def test_manifest_rejects_duplicate_and_invalid_schema(tmp_path):
    original = controls.read_manifest(controls.MANIFEST)
    path = tmp_path / "manifest.csv"
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=controls.FIELDS)
        writer.writeheader()
        writer.writerows([*original, original[0]])
    with pytest.raises(ValueError, match="duplicate"):
        controls.read_manifest(path)
    path.write_text("gene,human_variant\nSHROOM3,R1854A\n")
    with pytest.raises(ValueError, match="schema"):
        controls.read_manifest(path)


def test_checks_wt_on_each_rock2_copy(tmp_path):
    pdb = tmp_path / "reference.pdb"
    pdb.write_text(
        "ATOM      1  CA  PHE B 872       0.000   0.000   0.000  1.00 90.00           C\n"
        "ATOM      2  CA  LEU C 872       5.000   0.000   0.000  1.00 90.00           C\n"
        "END\n"
    )
    model = controls.load_pdb(pdb)[0]
    assert controls.checked_site(model, "B", "F872A").resname == "PHE"
    with pytest.raises(ValueError, match="WT mismatch"):
        controls.checked_site(model, "C", "F872A")
    with pytest.raises(ValueError, match="Missing residue"):
        controls.checked_site(model, "B", "F873A")


def test_auc_missing_values_and_ties():
    rows = [
        {"role": controls.POS, "score": 2},
        {"role": controls.POS, "score": 3},
        {"role": controls.POS, "score": None},
        {"role": controls.NEG, "score": 2},
        {"role": controls.NEG, "score": 1},
    ]
    assert controls.discrimination(rows, "score") == {
        "auc": 0.875, "n_positive": 2, "n_negative": 2,
    }
    assert controls.roc_auc([1], []) is None


def test_thresholds_use_class_sign_tier_and_replicate_sd():
    def row(role, mit, foldx, sd, tier):
        return {"role": role, "plddt": 90, "mono_plddt": 90, "tier": tier,
                "mit_bind": mit, "foldx_bind": foldx, "foldx_bind_sd": sd}

    rows = [row(controls.POS, 3.1, 2.2, 0.1, "Tier 1"),
            row(controls.POS, 3.5, 2.7, 1.5, "Tier 2"),
            row(controls.NEG, 3.1, -3, 0.1, "Tier 1"),
            row(controls.NEG, 3.1, 3, 0.1, "Tier 3"),
            row(controls.NEG, 3.1, None, None, "Tier 1")]
    result = controls.summarize(rows)
    primary = result["primary"]["dual_binding_destabilization"]
    assert (primary["sensitivity"], primary["specificity"]) == (0.5, 0.5)
    assert primary["n_negative"] == 2
    assert result["primary"]["dual_binding_destabilization_tier_1_2"]["specificity"] == 1.0
    assert result["sensitivity"]["dual_binding_destabilization"]["sensitivity"] == 0.0


def test_foldx_five_replicate_guard():
    with pytest.raises(ValueError, match="5 finite"):
        controls.summarize_replicates([1, 2, 3, 4])
    assert controls.summarize_replicates([1, 1, 2, 3, 3])["sd"] == 1.0


def test_monomer_confidence_uses_coordinate_matched_cif(tmp_path):
    from Bio.PDB import MMCIFIO

    mono_pdb = tmp_path / "mono.pdb"
    mono_pdb.write_text(
        "ATOM      1  CA  ARG A1854       0.000   0.000   0.000  1.00  0.00           C\n"
        "END\n"
    )
    model = controls.load_pdb(mono_pdb)
    model[0]["A"][1854]["CA"].bfactor = 95.6
    writer = MMCIFIO()
    writer.set_structure(model)
    writer.save(str(mono_pdb.with_suffix(".cif")))
    complex_pdb = tmp_path / "complex.pdb"
    complex_pdb.write_text(
        "ATOM      1  CA  ARG A1854       0.000   0.000   0.000  1.00 90.00           C\n"
        "ATOM      2  CA  PHE B 872       4.000   0.000   0.000  1.00 90.00           C\n"
        "ATOM      3  CA  PHE C 872      15.000   0.000   0.000  1.00 90.00           C\n"
        "END\n"
    )
    row = {"gene": "SHROOM3", "human_variant": "R1854A", "role": controls.POS, "verified_af3_chains": "A"}
    controls.structural_rows([row], complex_pdb, {"SHROOM3": mono_pdb})
    assert row["mono_plddt"] == 95.6
    assert row["n_interface_contacts"] == 1
    model[0]["A"][1854]["CA"].coord[0] += 0.2
    writer.set_structure(model)
    writer.save(str(mono_pdb.with_suffix(".cif")))
    with pytest.raises(ValueError, match="coordinates differ"):
        controls.structural_rows([row], complex_pdb, {"SHROOM3": mono_pdb})



def test_published_control_stoichiometry_assembly_flags_and_auc():
    with (controls.RESULTS_DIR / "chd_shroom3_rock2_controls_v12.csv").open(newline="") as handle:
        reader = csv.DictReader(handle)
        assert {"mutation_stoichiometry", "stabddg_assembly_flag"} <= set(reader.fieldnames)
        rows = list(reader)

    expected_reversals = {"F872A", "L875A", "Y871A", "Q879A", "E882A"}
    assert len(rows) == 13
    assert {r["human_variant"] for r in rows if r["stabddg_assembly_flag"] == controls.SIGN_REVERSAL} == expected_reversals
    for row in rows:
        if row["gene"] == "SHROOM3":
            assert row["chain"] == "A"
            assert row["mutation_stoichiometry"] == "single_chain"
            assert row["stabddg_assembly_flag"] == ""
        else:
            assert row["gene"] == "ROCK2" and row["chain"] in {"B", "C"}
            assert row["mutation_stoichiometry"] == "single_copy"
            if row["human_variant"] == "M690K":
                assert row["stabddg_assembly_flag"] == controls.DISTAL_OUTLIER
                assert int(row["n_interface_contacts"]) == 0
            else:
                assert row["human_variant"] in expected_reversals
                assert float(row["mit_bind"]) < 0 < float(row["mit_bind_ab"])

    summary = json.loads((controls.RESULTS_DIR / "chd_shroom3_rock2_controls_summary_v12.json").read_text())
    qc = summary["assembly_qc"]
    assert qc["flag_counts"] == {controls.SIGN_REVERSAL: 5, controls.DISTAL_OUTLIER: 1}
    distal = qc["distal_case"]
    assert (distal["gene"], distal["variant"], distal["mutated_chain"], distal["sister_chain"]) == (
        "ROCK2", "M690K", "C", "B",
    )
    assert distal["shroom3_contacts_within_5_A"] == 0
    assert distal["sister_contacts_within_5_A"] == 4
    assert distal["sister_min_heavy_atom_distance_A"] == pytest.approx(2.93)

    shroom = summary["per_subunit"]["SHROOM3"]
    assert (shroom["n_positive"], shroom["n_negative"]) == (5, 2)
    for engine in ("foldx", "mit"):
        assert shroom[engine]["binding_only_signed"] == {"auc": 1.0, "n_positive": 5, "n_negative": 2}
    assert summary["n_controls"] == 13
    assert summary["foldx"]["isds_v1"]["auc"] == pytest.approx(39 / 42)
    assert summary["foldx"]["binding_only_signed"]["auc"] == pytest.approx(37 / 42)
    specificity = summary["primary"]["dual_binding_destabilization"]
    assert (specificity["tn"], specificity["n_negative"], specificity["specificity"]) == (6, 6, 1.0)


def test_published_dvl2_fzd7_repair_wt_qc_pass():
    summary = json.loads((controls.RESULTS_DIR / "chd_shroom3_rock2_controls_summary_v12.json").read_text())
    dvl = summary["dvl2_fzd7"]
    assert dvl["status"] == "pass"
    assert dvl["vdw_clash_limit_kcal_mol"] == 15.0
    assert dvl["wt"]["vdw_clash"] == pytest.approx(1.729)
    assert dvl["wt"]["vdw_clash"] < dvl["vdw_clash_limit_kcal_mol"]
    assert dvl["wt"]["ie"] == pytest.approx(-16.7034)
