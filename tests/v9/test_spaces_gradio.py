"""Hugging Face Space (deploy/spaces_gradio/app.py): energy cutoff wiring and plain-language labels.

Gradio is not installed in offline CI, so a minimal stand-in module records every string the
workbench passes to Gradio components (labels, button text, choices, info, Markdown). The test then
checks that none of the internal terms in ``JARGON_TERMS`` reach the screen.
"""
from __future__ import annotations

import importlib.util
import re
import sys
import types
import unittest
import warnings
from pathlib import Path
from unittest.mock import patch

import pandas as pd

REPO = Path(__file__).resolve().parents[2]
APP = REPO / "deploy" / "spaces_gradio" / "app.py"


def _load_app():
    spec = importlib.util.spec_from_file_location("comavi_space_app_under_test", APP)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


class _Recorder:
    def __init__(self) -> None:
        self.strings: list[str] = []
        self.components: list[tuple[str, dict]] = []

    def add(self, kind: str, args: tuple, kwargs: dict) -> None:
        self.components.append((kind, kwargs))
        for a in args:
            self._take(a)
        for key in ("label", "value", "info", "placeholder", "title", "choices"):
            if key in kwargs:
                self._take(kwargs[key])

    def _take(self, v) -> None:
        if isinstance(v, str):
            self.strings.append(v)
        elif isinstance(v, (list, tuple)):
            for x in v:
                self._take(x)
        elif isinstance(v, pd.DataFrame):
            self.strings.extend(str(c) for c in v.columns)
            for col in v.columns:
                self.strings.extend(str(x) for x in v[col].tolist() if isinstance(x, str))


def _fake_gradio(rec: _Recorder) -> types.ModuleType:
    gr = types.ModuleType("gradio")

    class _Component:
        def __init__(self, *args, **kwargs):
            rec.add(type(self).__name__, args, kwargs)

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def click(self, *a, **k):
            return None

        change = click

        def launch(self, *a, **k):
            return None

    for name in ("Blocks", "Tabs", "Tab", "Row", "Column", "Markdown", "Button", "Radio", "Slider", "Textbox", "File",
                 "Checkbox", "Dropdown", "Dataframe", "HTML", "CheckboxGroup", "State", "Accordion"):
        setattr(gr, name, type(name, (_Component,), {}))
    gr.update = lambda **kw: kw
    return gr


class SpaceCutoffTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        warnings.filterwarnings("ignore")
        cls.app = _load_app()

    SLIDER_VALUES = (1.0, 1.5, 2.0, 2.5, 3.0, 3.5)

    def test_slider_range_modes_and_parsing(self) -> None:
        app = self.app
        self.assertEqual((app.CUTOFF_MIN_KCAL, app.CUTOFF_MAX_KCAL, app.CUTOFF_STEP_KCAL), (1.0, 3.5, 0.5))
        self.assertEqual(app.CUTOFF_DEFAULT_KCAL, 2.5)
        self.assertEqual(app.CUTOFF_DEFAULT_KCAL, app.DEFAULT_ENERGY_CUTOFF_KCAL)
        self.assertEqual(tuple(v for v, _ in app.CUTOFF_MODES), self.SLIDER_VALUES)
        self.assertEqual(
            [app.cutoff_mode_name(v) for v in self.SLIDER_VALUES],
            ["Exploratory", "Moderate", "Moderate", "Balanced (default)", "High confidence", "Stringent"],
        )
        for value in self.SLIDER_VALUES:
            self.assertEqual(app.cutoff_from_label(value), value)
            self.assertEqual(app.cutoff_from_label("%.1f kcal/mol" % value), value)
        self.assertEqual(self.app.cutoff_from_label(None), 2.5)
        self.assertEqual(self.app.cutoff_from_label(3.0), 3.0)
        with self.assertRaises(ValueError):
            self.app.cutoff_from_label("0 kcal/mol")

    def test_cutoff_reaches_the_complex_pipeline(self) -> None:
        seen = []
        real = self.app.run_multimer_triage_for_ui

        def spy(**kwargs):
            seen.append(kwargs["energy_cutoff_kcal"])
            return real(**kwargs)

        demo = self.app.load_gradio_demo("barnase_barstar_1brs_multimer")
        with patch.object(self.app, "run_multimer_triage_for_ui", side_effect=spy):
            for value in self.SLIDER_VALUES:
                out = self.app._run_tab1_cpu_handler(
                    demo["mode"], None, demo["structure_path"], "", demo["gene"], "H102L, K27A",
                    "A", ["D"], False, value,
                )
                run_result = out[5]
                self.assertEqual(run_result["energy_cutoff_kcal"], value)
                Path(out[2]).unlink(missing_ok=True)
        self.assertEqual(seen, list(self.SLIDER_VALUES))

    def test_slider_value_reaches_multimer_run_config(self) -> None:
        """The float chosen on the slider is the MultimerRunConfig.energy_cutoff_kcal used for the run."""
        import comavi.multimer.pipeline as pipeline

        configs = []
        real_init = pipeline.MultimerRunConfig.__init__

        def spy_init(obj, *args, **kwargs):
            real_init(obj, *args, **kwargs)
            configs.append(obj.energy_cutoff_kcal)

        demo = self.app.load_gradio_demo("barnase_barstar_1brs_multimer")
        with patch.object(pipeline.MultimerRunConfig, "__init__", spy_init):
            for value in (1.5, 2.0, 2.5, 3.0, 3.5):
                out = self.app._run_tab1_cpu_handler(
                    demo["mode"], None, demo["structure_path"], "", demo["gene"], "H102L, K27A",
                    "A", ["D"], False, value,
                )
                Path(out[2]).unlink(missing_ok=True)
        self.assertEqual(configs, [1.5, 2.0, 2.5, 3.0, 3.5])
        self.assertTrue(all(isinstance(c, float) for c in configs))

    def test_single_chain_stability_call_follows_cutoff_and_csv_keeps_provenance(self) -> None:
        self.assertEqual(self.app.stability_call(1.2, 1.0), "Destabilizes fold")
        self.assertEqual(self.app.stability_call(1.2, 2.5), "Below cutoff")
        self.assertEqual(self.app.stability_call(-3.1, 3.0), "Stabilizes fold")
        self.assertEqual(self.app.stability_call(None, 2.5), "Energies not predicted")

        demo = self.app.load_gradio_demo("p53_2ocj_monomer")
        out = self.app.execute_tab1_run(
            mode=demo["mode"], structure_path=demo["structure_path"], uniprot_id="", gene_name="TP53",
            variants_text="C242S, V157F", target_chain="A", partner_chains=[], is_alphafold=False,
            backend_name="geometry_only", offline=True, energy_cutoff_kcal="1.0 kcal/mol — Exploratory",
        )
        csv = pd.read_csv(out["csv_file"])
        Path(out["csv_file"]).unlink(missing_ok=True)
        self.assertEqual(set(csv["energy_cutoff_kcal"]), {1.0})
        self.assertIn("energy_backend", csv.columns)  # technical provenance stays in the CSV
        self.assertIn("comavi_version", csv.columns)

    def test_priority_score_column_is_independent_of_cutoff(self) -> None:
        df = pd.DataFrame(
            {"variant_id": ["A1V"], "ddg_monomer": [1.4], "isds_v2": [0.41], "metal_coordinating": [True]}
        )
        low = self.app.to_display_table(df, cutoff=1.0)
        high = self.app.to_display_table(df, cutoff=3.0)
        col = "Priority score (0–1, ISDS-v2)"
        self.assertEqual(low[col].tolist(), high[col].tolist())
        self.assertEqual(low["Disruption call"].tolist(), ["Destabilizes fold"])
        self.assertEqual(high["Disruption call"].tolist(), ["Below cutoff"])
        self.assertEqual(low["Metal-binding site"].tolist(), ["⚠ yes"])


class SpacePlainLanguageTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        warnings.filterwarnings("ignore")
        cls.app = _load_app()
        cls.rec = _Recorder()
        with patch.dict(sys.modules, {"gradio": _fake_gradio(cls.rec)}):
            cls.app.build_demo()

    def _assert_plain(self, texts, where: str) -> None:
        hits = sorted({(term, t[:90]) for t in texts for term in self.app.JARGON_TERMS if term in t})
        self.assertEqual(hits, [], f"internal jargon in {where}: {hits}")

    def test_required_labels_are_rendered(self) -> None:
        s = self.rec.strings
        for expected in (
            "Check structural context & metal sites (instant, CPU)",
            "Predict stability & binding energies (MIT ML models, GPU)",
            "Load example: p53 DNA-binding domain (2OCJ, single chain with Zn²⁺)",
            "Load example: Barnase–Barstar (1BRS, two-chain complex)",
            "Energy cutoff (kcal/mol)",
            "1.0 Exploratory · 1.5–2.0 Moderate · 2.5 Balanced (default) · 3.0 High confidence · 3.5 Stringent. "
            "Applies to mechanism calls only; priority scores are cutoff-free.",
        ):
            self.assertIn(expected, s)
        joined = "\n".join(s)
        for phrase in (
            "Isolated-subunit stability",
            "Assembled-complex stability",
            "Partner binding",
            "Ranks overall likelihood of structural disruption; not a pathogenicity probability",
            "This residue coordinates a bound metal ion (e.g., Zn²⁺). Machine-learning models omit metal atoms "
            "and may underestimate disruption here.",
            "priority scores do not depend on it",
        ):
            self.assertIn(phrase, joined)

    def test_cutoff_selector_is_a_slider_with_info(self) -> None:
        sliders = [kw for kind, kw in self.rec.components if kind == "Slider"]
        self.assertEqual(len(sliders), 1)
        sl = sliders[0]
        self.assertEqual((sl["minimum"], sl["maximum"], sl["step"], sl["value"]), (1.0, 3.5, 0.5, 2.5))
        self.assertEqual(sl["label"], "Energy cutoff (kcal/mol)")
        self.assertIn("2.5 Balanced (default)", sl["info"])
        self.assertIn("priority scores are cutoff-free", sl["info"])
        radios = [kw for kind, kw in self.rec.components
                  if kind == "Radio" and any("kcal/mol" in str(c) for c in kw.get("choices", []))]
        self.assertEqual(radios, [], "the old 3-preset cutoff radio must be gone")

    def test_no_tier_preset_wording_in_space_package_or_readme(self) -> None:
        root = Path(__file__).resolve().parents[2]
        paths = [root / "deploy/spaces_gradio/app.py", root / "README.md", *sorted((root / "src/comavi").rglob("*.py"))]
        hits = [str(p.relative_to(root)) for p in paths
                if re.search(r"(?i)\b(?:3|three)-tier\b", p.read_text(encoding="utf-8"))]
        self.assertEqual(hits, [])

    def test_no_internal_jargon_in_rendered_labels(self) -> None:
        self._assert_plain(self.rec.strings, "build_demo() components")

    def test_no_internal_jargon_in_dynamic_messages(self) -> None:
        app = self.app
        texts = []
        for key in ("p53_2ocj_monomer", "barnase_barstar_1brs_multimer"):
            d = app.load_gradio_demo(key)
            texts.append(d["summary_md"])
            out = app.execute_tab1_run(
                mode=d["mode"], structure_path=d["structure_path"], uniprot_id="", gene_name=d["gene"],
                variants_text=d["variants_text"], target_chain=d["target_chain"], partner_chains=d["partner_chains"],
                is_alphafold=d["is_alphafold"], backend_name="geometry_only", offline=True,
            )
            Path(out["csv_file"]).unlink(missing_ok=True)
            texts.append(out["summary_md"])
            texts.extend(map(str, out["preview_df"].columns))
            texts.extend(str(v) for v in out["preview_df"].astype(str).to_numpy().ravel())
            texts.extend(map(str, out["qc_inspector_df"].columns))
            ws, msg, labels = app.add_run_to_workspace([], out["run_result"])
            texts += [msg, *labels]
            t2 = app.execute_tab2_summarize(
                source_mode=app.SOURCE_SESSION, workspace=ws, selected_workspace_labels=labels, uploaded_csv_paths=None
            )
            Path(t2["csv_file"]).unlink(missing_ok=True)
            Path(t2["md_file"]).unlink(missing_ok=True)
            texts.append(t2["status_md"])
            texts.extend(map(str, t2["display_df"].columns))
        # A synthetic metal advisory of the kind the backends emit is cleaned for display.
        texts.append(app._format_tab1_summary_md({
            "records": [{"metal_coordinating": True}], "backend_name": "stab_ddg", "evaluation_scope": "monomer_only",
            "isds_v2_eligible": True, "max_isds_v2": 0.5, "energy_cutoff_kcal": 2.5,
            "advisories": ["Neural backend omits coordinated metal ions (e.g., Zn2+); inspect Phase 1 "
                           "metal_coordinating flag (ADR 0022)", "Calibrated with uniform_2x_adr0023 (O3-Scoped)"],
        }))
        self._assert_plain(texts, "run summaries and tables")

    def test_mixed_engine_message_is_plain(self) -> None:
        app = self.app
        rec = {"gene": "G", "variant": "A1V", "energy_backend": "geometry_only", "evaluation_scope": "monomer_only"}
        ws = [
            {"label": "#1", "records": [dict(rec)]},
            {"label": "#2", "records": [dict(rec, energy_backend="stab_ddg", calibration_mode="uniform_2x_adr0023")]},
        ]
        out = app.execute_tab2_summarize(
            source_mode=app.SOURCE_SESSION, workspace=ws, selected_workspace_labels=["#1", "#2"], uploaded_csv_paths=None
        )
        self.assertFalse(out["ok"])
        self.assertIn("different energy engines", out["error_md"])
        self._assert_plain([out["error_md"]], "mixed-engine message")

    def test_space_readme_is_plain(self) -> None:
        body = (REPO / "deploy/spaces_gradio/README.md").read_text(encoding="utf-8").split("---", 2)[-1]
        hits = [t for t in ("ADR", "Phase 1", "uniform_2x_adr0023", "O3-Scoped", "I3-Scoped", "epistemic firewall")
                if t in body]
        self.assertEqual(hits, [])


if __name__ == "__main__":
    unittest.main()


class SpaceViewerColorTests(unittest.TestCase):
    """pLDDT coloring is never applied to crystallographic B-factors."""

    @classmethod
    def setUpClass(cls) -> None:
        warnings.filterwarnings("ignore")
        cls.app = _load_app()

    @staticmethod
    def _drawn_mode(iframe_html: str) -> str:
        import html as _html
        import re as _re
        m = _re.search(r"var colorBy = (\S+?);", _html.unescape(iframe_html))
        assert m, "colorBy not found in viewer HTML"
        return m.group(1).strip("\"'")

    def test_plddt_request_on_crystal_structure_falls_back_to_chain(self) -> None:
        app = self.app
        for key in ("p53_2ocj_monomer", "barnase_barstar_1brs_multimer"):
            d = app.load_gradio_demo(key)
            self.assertFalse(d["is_alphafold"], key)
            out = app.execute_tab1_run(
                mode=d["mode"], structure_path=d["structure_path"], uniprot_id="", gene_name=d["gene"],
                variants_text=d["variants_text"], target_chain=d["target_chain"], partner_chains=d["partner_chains"],
                is_alphafold=d["is_alphafold"], backend_name="geometry_only", offline=True,
            )
            Path(out["csv_file"]).unlink(missing_ok=True)
            run = out["run_result"]
            self.assertIs(run["is_alphafold"], False, key)
            self.assertEqual(out["color_default"], "Chain", key)
            self.assertFalse(app.run_supports_plddt_coloring(run), key)
            self.assertEqual(app.resolve_viewer_color(run, "pLDDT"), ("chain", app.PLDDT_CRYSTAL_NOTE), key)
            frame = app.render_run_3dmol_iframe(run, color_choice="pLDDT")
            self.assertEqual(self._drawn_mode(frame), "chain", key)
            self.assertIn("pLDDT coloring applies only to AlphaFold models", frame)
            # an explicit Chain request draws chains without the note
            plain = app.render_run_3dmol_iframe(run, color_choice="Chain")
            self.assertEqual(self._drawn_mode(plain), "chain", key)
            self.assertNotIn("comavi-viewer-note", plain)

    def test_plddt_coloring_is_kept_for_alphafold_models(self) -> None:
        app = self.app
        af = {"is_alphafold": True, "records": [{"plddt": 91.2}, {"plddt": None}]}
        self.assertTrue(app.run_supports_plddt_coloring(af))
        self.assertEqual(app.resolve_viewer_color(af, "pLDDT"), ("plddt", None))
        # flagged AlphaFold but every pLDDT null -> treated as experimental
        self.assertFalse(app.run_supports_plddt_coloring({"is_alphafold": True, "records": [{"plddt": None}]}))
        # is_alphafold False wins even if a B-factor-derived value is present
        self.assertFalse(app.run_supports_plddt_coloring({"is_alphafold": False, "records": [{"plddt": 35.0}]}))
        self.assertEqual(app.resolve_viewer_color(None, "pLDDT"), ("chain", app.PLDDT_CRYSTAL_NOTE))

    def test_viewer_note_is_plain_language(self) -> None:
        hits = [t for t in self.app.JARGON_TERMS if t in self.app.PLDDT_CRYSTAL_NOTE]
        self.assertEqual(hits, [])
        self.assertEqual(self.app.PLDDT_CRYSTAL_NOTE.count("."), 1, "note should be one sentence")


class PinnedModelCheckoutTests(unittest.TestCase):
    def test_checkout_uses_the_pinned_commit_not_upstream_head(self) -> None:
        import shutil
        import subprocess
        import tempfile

        if shutil.which("git") is None:
            self.skipTest("git required")
        app = _load_app()

        def git(cwd, *args):
            return subprocess.run(["git", *args], cwd=cwd, check=True, capture_output=True, text=True).stdout.strip()

        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            upstream = tmp / "upstream"
            upstream.mkdir()
            git(upstream, "init", "-q")
            git(upstream, "config", "user.email", "t@example.org")
            git(upstream, "config", "user.name", "T")
            (upstream / "ckpt.pt").write_bytes(b"pinned")
            git(upstream, "add", ".")
            git(upstream, "commit", "-q", "-m", "pinned")
            pinned = git(upstream, "rev-parse", "HEAD")
            (upstream / "ckpt.pt").write_bytes(b"newer upstream")
            git(upstream, "commit", "-q", "-am", "newer")

            models = tmp / "models"
            repos = (("Repo", f"file://{upstream}", pinned),)
            with patch.object(app, "_PINNED_REPOS", repos), \
                 patch.object(app, "REQUIRED_CHECKPOINT_RELPATHS", ("Repo/ckpt.pt",)), \
                 patch.object(app, "verify_pinned_checkpoints", return_value={"Repo/ckpt.pt": "ok"}), \
                 patch.dict("os.environ", {}, clear=False):
                app._MODELS_READY.clear()
                app.ensure_open_models(models)
                self.assertEqual(git(models / "Repo", "rev-parse", "HEAD"), pinned)
                self.assertEqual((models / "Repo" / "ckpt.pt").read_bytes(), b"pinned")

                # A checkpoint whose SHA-256 does not match is refused.
                app._MODELS_READY.clear()
                with patch.object(app, "verify_pinned_checkpoints", return_value={"Repo/ckpt.pt": "mismatch:abc"}):
                    with self.assertRaises(RuntimeError):
                        app.ensure_open_models(models)


_MINIMAL_TWO_CHAIN_CIF = """data_test_ab
loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
ATOM 1 N N . GLY A 1 1 ? 0.000 0.000 0.000 1.00 90.00 35 GLY A N 1
ATOM 2 C CA . GLY A 1 1 ? 1.458 0.000 0.000 1.00 90.00 35 GLY A CA 1
ATOM 3 C C . GLY A 1 1 ? 2.009 1.420 0.000 1.00 90.00 35 GLY A C 1
ATOM 4 O O . GLY A 1 1 ? 1.251 2.390 0.000 1.00 90.00 35 GLY A O 1
ATOM 5 N N . GLY A 1 2 ? 3.320 1.520 0.000 1.00 90.00 60 GLY A N 1
ATOM 6 C CA . GLY A 1 2 ? 3.980 2.820 0.000 1.00 90.00 60 GLY A CA 1
ATOM 7 C C . GLY A 1 2 ? 5.490 2.710 0.000 1.00 90.00 60 GLY A C 1
ATOM 8 O O . GLY A 1 2 ? 6.080 1.630 0.000 1.00 90.00 60 GLY A O 1
ATOM 9 N N . VAL A 1 3 ? 6.100 3.880 0.000 1.00 90.00 106 VAL A N 1
ATOM 10 C CA . VAL A 1 3 ? 7.550 4.000 0.000 1.00 90.00 106 VAL A CA 1
ATOM 11 C C . VAL A 1 3 ? 8.100 5.420 0.000 1.00 90.00 106 VAL A C 1
ATOM 12 O O . VAL A 1 3 ? 7.350 6.390 0.000 1.00 90.00 106 VAL A O 1
ATOM 13 N N . ALA B 2 1 ? 1.458 0.000 4.200 1.00 88.00 10 ALA B N 1
ATOM 14 C CA . ALA B 2 1 ? 2.916 0.000 4.200 1.00 88.00 10 ALA B CA 1
ATOM 15 C C . ALA B 2 1 ? 3.467 1.420 4.200 1.00 88.00 10 ALA B C 1
ATOM 16 O O . ALA B 2 1 ? 2.709 2.390 4.200 1.00 88.00 10 ALA B O 1
"""


class SpaceCifUxTests(unittest.TestCase):
    """Space-separated variant parsing, multi-chain .cif auto-switch/reset, and ValueError UI guard."""

    @classmethod
    def setUpClass(cls) -> None:
        warnings.filterwarnings("ignore")
        cls.app = _load_app()

    def test_space_separated_multimer_variants_parse_cleanly(self) -> None:
        from comavi.multimer.pipeline import _parse_multimer_variants

        three = _parse_multimer_variants("G35V G60V V106L", "SHROOM3")
        self.assertEqual([r["variant"] for r in three], ["G35V", "G60V", "V106L"])
        self.assertEqual({r["gene"] for r in three}, {"shroom3"})

        # Two space-separated plain variants must NOT be misread as "GENE VARIANT".
        two = _parse_multimer_variants("G35V G60V", "SHROOM3")
        self.assertEqual([r["variant"] for r in two], ["G35V", "G60V"])
        self.assertEqual({r["gene"] for r in two}, {"shroom3"})

        # Mixed commas, semicolons, newlines, and spaces.
        mixed = _parse_multimer_variants("G35V, G60V V106L\nD54A;p.R151C", "SHROOM3")
        self.assertEqual([r["variant"] for r in mixed], ["G35V", "G60V", "V106L", "D54A", "R151C"])

        # Gene-prefixed whitespace tokens remain intact.
        gene_prefixed = _parse_multimer_variants("ZIC3 K405E\nSHROOM3 G35V", "DEFAULT")
        self.assertEqual([(r["gene"], r["variant"]) for r in gene_prefixed], [("zic3", "K405E"), ("shroom3", "G35V")])

    def test_multichain_cif_upload_switches_mode_and_clears_stale_partner_chains(self) -> None:
        import tempfile

        app = self.app
        with tempfile.TemporaryDirectory() as tmp:
            cif_path = Path(tmp) / "shroom3_pdz_ctnnb1.cif"
            cif_path.write_text(_MINIMAL_TWO_CHAIN_CIF, encoding="utf-8")

            # Verify helper directly: switches to MODE_MULTIMER and sets partners to ['B'] (clearing stale ['D']).
            up = app.on_structure_upload_for_gradio(cif_path)
            self.assertEqual(up["mode"], app.MODE_MULTIMER)
            self.assertEqual(up["protein_chains"], ["A", "B"])
            self.assertEqual(up["target_chain"], "A")
            self.assertEqual(up["partner_chains"], ["B"])
            self.assertNotIn("D", up["partner_chains"])

            # Single-chain upload keeps MODE_MONOMER.
            p53_demo = app.load_gradio_demo("p53_2ocj_monomer")
            up_mono = app.on_structure_upload_for_gradio(p53_demo["structure_path"])
            self.assertEqual(up_mono["mode"], app.MODE_MONOMER)
            self.assertEqual(up_mono["target_chain"], "A")
            self.assertEqual(up_mono["partner_chains"], [])

            # Verify build_demo() wires struct_upload.change -> [active_struct, mode_radio, target, partners, ...].
            rec = _Recorder()
            gr = _fake_gradio(rec)
            change_calls: list[dict] = []

            def _capture_change(self_comp, *args, **kwargs):
                change_calls.append({"comp": type(self_comp).__name__, "args": args, "kwargs": kwargs})
                return None

            gr.File.change = _capture_change
            with patch.dict(sys.modules, {"gradio": gr}):
                app.build_demo()

            upload_callbacks = [c for c in change_calls if len(c["kwargs"].get("outputs", [])) == 6]
            self.assertEqual(len(upload_callbacks), 1)
            fn = upload_callbacks[0]["kwargs"]["fn"]
            out = fn(str(cif_path))
            self.assertEqual(out[0], str(cif_path))
            self.assertEqual(out[1], app.MODE_MULTIMER)
            self.assertEqual(out[2], {"choices": ["A", "B"], "value": "A"})
            self.assertEqual(out[3], {"choices": ["A", "B"], "value": ["B"]})

            # End-to-end CPU handler succeeds with space-separated variants on the uploaded 2-chain .cif.
            cpu_out = app._run_tab1_cpu_handler(
                up["mode"], str(cif_path), str(cif_path), "", "SHROOM3",
                "G35V G60V V106L", up["target_chain"], up["partner_chains"], True, 2.5,
            )
            self.assertIn("Analysis complete", cpu_out[0])
            self.assertEqual(len(cpu_out[5]["records"]), 3)
            Path(cpu_out[2]).unlink(missing_ok=True)

    def test_validation_valueerror_returns_plain_warning_instead_of_crashing(self) -> None:
        import tempfile

        app = self.app
        with tempfile.TemporaryDirectory() as tmp:
            cif_path = Path(tmp) / "shroom3_pdz_ctnnb1.cif"
            cif_path.write_text(_MINIMAL_TWO_CHAIN_CIF, encoding="utf-8")

            with patch.object(app, "ensure_open_models", return_value=Path(tmp)):
                # 1. Invalid variant token -> plain UI warning naming token, no ValueError crash.
                out_tok = app._run_tab1_zerogpu_handler(
                    app.MODE_MULTIMER, str(cif_path), str(cif_path), "", "SHROOM3",
                    "NOTAVARIANT", "A", ["B"], True, 2.5,
                )
                self.assertEqual(len(out_tok), 7)
                self.assertTrue(out_tok[0].startswith("**Input check failed:**"), out_tok[0])
                self.assertIn("NOTAVARIANT", out_tok[0])
                self.assertIsNone(out_tok[2])
                self.assertIsNone(out_tok[5])

                # 2. Stale partner chain ['D'] from 1BRS demo -> plain UI warning naming 'D', no crash.
                out_chain = app._run_tab1_zerogpu_handler(
                    app.MODE_MULTIMER, str(cif_path), str(cif_path), "", "SHROOM3",
                    "G35V G60V V106L", "A", ["D"], True, 2.5,
                )
                self.assertEqual(len(out_chain), 7)
                self.assertTrue(out_chain[0].startswith("**Input check failed:**"), out_chain[0])
                self.assertIn("D", out_chain[0])

            # CPU handler also returns plain warning rather than raising.
            out_cpu = app._run_tab1_cpu_handler(
                app.MODE_MULTIMER, str(cif_path), str(cif_path), "", "SHROOM3",
                "BADTOKEN", "A", ["B"], True, 2.5,
            )
            self.assertTrue(out_cpu[0].startswith("**Input check failed:**"), out_cpu[0])
            self.assertIn("BADTOKEN", out_cpu[0])

            # All warning strings are free of internal jargon.
            for msg in (out_tok[0], out_chain[0], out_cpu[0]):
                hits = [t for t in app.JARGON_TERMS if t in msg]
                self.assertEqual(hits, [], f"internal jargon in warning: {msg}")

    def test_space_requirements_tracks_main_not_stale_v102(self) -> None:
        req = (REPO / "deploy" / "spaces_gradio" / "requirements.txt").read_text(encoding="utf-8")
        self.assertIn("git+https://github.com/la424/comavi.git@main", req)
        self.assertNotIn("comavi.git@v1.0.2", req)
