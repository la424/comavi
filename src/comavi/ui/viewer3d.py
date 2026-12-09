"""Zero-dependency self-contained 3Dmol.js HTML viewer builder for COMAVI v9/v9.1 UI.

Pure Python (standard library only): safe to import and unit-test offline without
installing Streamlit or any JS/browser runtime. Supports both monomer structures and
multi-chain PPI complexes with distinct chain coloring, cyan PPI interface sticks,
gold metal spheres, crimson mutated residue highlights, and responsive auto-zoom.
"""

from __future__ import annotations

import json
import uuid
from collections.abc import Mapping, Sequence
from typing import Any

SUPPORTED_METAL_RESNAMES: tuple[str, ...] = ("ZN", "MG", "CA", "FE", "CU", "MN")
VALID_COLOR_MODES: tuple[str, ...] = ("plddt", "chain")
THREEDMOL_CDN_URL = "https://3Dmol.org/build/3Dmol-min.js"

# Crisp accessible palette for chain coloring: target chain in steel blue, partners in distinct tones
TARGET_CHAIN_COLOR = "#3B82F6"
PARTNER_CHAIN_PALETTE: tuple[str, ...] = (
    "#10B981",  # emerald
    "#8B5CF6",  # violet
    "#F59E0B",  # amber
    "#EC4899",  # pink
    "#14B8A6",  # teal
    "#6366F1",  # indigo
)


def _js_safe_json(obj: Any) -> str:
    """Serialize any Python object to JSON safe for embedding inside an HTML <script> tag."""

    return (
        json.dumps(obj, ensure_ascii=True)
        .replace("</", "<\\/")
        .replace("\u2028", "\\u2028")
        .replace("\u2029", "\\u2029")
    )


def _normalize_format(fmt: str) -> str:
    cleaned = (fmt or "cif").strip().lower().lstrip(".")
    if cleaned in ("cif", "mmcif"):
        return "cif"
    if cleaned == "pdb":
        return "pdb"
    raise ValueError(f"Unsupported 3Dmol structure format {fmt!r}; expected 'cif' or 'pdb'.")


def _normalize_highlight_residues(
    highlight_residues: Sequence[Any] | None,
    default_chain: str,
) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    if not highlight_residues:
        return out
    for item in highlight_residues:
        if isinstance(item, int):
            out.append({"chain": default_chain, "resi": int(item), "label": f"{default_chain}:{item}"})
        elif isinstance(item, (tuple, list)) and len(item) >= 2:
            pos = int(item[0])
            lbl = str(item[1])
            ch = str(item[2]).strip() if len(item) >= 3 and item[2] else default_chain
            out.append({"chain": ch, "resi": pos, "label": lbl})
        elif isinstance(item, dict):
            pos = int(item.get("position", item.get("resi")))
            ch = str(item.get("chain_id", item.get("chain", default_chain)) or default_chain).strip()
            lbl = str(item.get("label") or item.get("variant") or f"{ch}:{pos}")
            out.append({"chain": ch, "resi": pos, "label": lbl})
        else:
            raise ValueError(f"Unsupported highlight_residues entry: {item!r}")
    return out


def _normalize_interface_residues(
    interface_residues: Sequence[Any] | Mapping[str, Sequence[int]] | None,
    default_chain: str,
) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    if not interface_residues:
        return out
    if isinstance(interface_residues, Mapping):
        for ch_key, res_list in interface_residues.items():
            ch = str(ch_key).strip() or default_chain
            for pos in res_list:
                out.append({"chain": ch, "resi": int(pos)})
        return out
    for item in interface_residues:
        if isinstance(item, int):
            out.append({"chain": default_chain, "resi": int(item)})
        elif isinstance(item, (tuple, list)) and len(item) >= 2:
            out.append({"chain": str(item[0]).strip(), "resi": int(item[1])})
        elif isinstance(item, dict):
            pos = int(item.get("position", item.get("resi")))
            ch = str(item.get("chain_id", item.get("chain", default_chain)) or default_chain).strip()
            out.append({"chain": ch, "resi": pos})
        else:
            raise ValueError(f"Unsupported interface_residues entry: {item!r}")
    return out


def build_3dmol_html(
    structure_text: str,
    fmt: str = "cif",
    chain_id: str = "A",
    highlight_residues: Sequence[Any] | None = None,
    interface_residues: Sequence[Any] | Mapping[str, Sequence[int]] | None = None,
    partner_chains: Sequence[str] | None = None,
    color_by: str = "plddt",
    width: int = 720,
    height: int = 460,
) -> str:
    """Build self-contained 3Dmol.js HTML visualizing a monomer or multi-chain PPI complex.

    Features:
      - Responsive full-width container (``width: 100%``) with resize handling.
      - Backbone cartoon colored by AlphaFold pLDDT bands when ``color_by="plddt"``,
        or distinct per-chain colors (target chain steel blue, partner chains distinct tones)
        when ``color_by="chain"``.
      - Mutated residue(s) rendered as crimson sticks + spheres with floating labels.
      - Optional PPI interface residues (single-chain list OR multi-chain ``{chain: [resseqs]}``)
        highlighted in cyan sticks.
      - Coordinated ``HETATM`` metal ions (``ZN``, ``MG``, ``CA``, ``FE``, ``CU``, ``MN``)
        rendered as gold spheres (``radius: 1.2``) with coordinating residues as sticks.
      - Overlay camera controls (``Zoom to mutations``, ``Zoom to PPI interface``, ``Reset full view``)
        and corner legend pill, plus an offline fallback banner if CDN JS is blocked.
    """

    if not structure_text or not str(structure_text).strip():
        raise ValueError("structure_text must be a non-empty PDB or mmCIF string.")

    norm_fmt = _normalize_format(fmt)
    mode = (color_by or "plddt").strip().lower()
    if mode not in VALID_COLOR_MODES:
        raise ValueError(f"Unsupported color_by={color_by!r}; expected one of {VALID_COLOR_MODES}.")

    default_chain = (chain_id or "A").strip() or "A"
    highlights = _normalize_highlight_residues(highlight_residues, default_chain)
    interfaces = _normalize_interface_residues(interface_residues, default_chain)
    norm_partners = [
        str(c).strip()
        for c in (partner_chains or ())
        if str(c).strip() and str(c).strip() != default_chain
    ]

    # Build explicit chain color map when partner_chains are known
    chain_colors: dict[str, str] = {default_chain: TARGET_CHAIN_COLOR}
    for idx, pc in enumerate(norm_partners):
        chain_colors[pc] = PARTNER_CHAIN_PALETTE[idx % len(PARTNER_CHAIN_PALETTE)]

    _ = max(240, int(width))  # preserved for backward-compatible signature
    h = max(240, int(height))
    container_id = f"comavi-3dmol-{uuid.uuid4().hex[:10]}"

    struct_js = _js_safe_json(str(structure_text))
    fmt_js = _js_safe_json(norm_fmt)
    mode_js = _js_safe_json(mode)
    highlights_js = _js_safe_json(highlights)
    interfaces_js = _js_safe_json(interfaces)
    metals_js = _js_safe_json(list(SUPPORTED_METAL_RESNAMES))
    chain_colors_js = _js_safe_json(chain_colors)

    if mode == "plddt":
        legend_html = (
            '<span style="color:#0053D6;font-weight:600;">&#9632; pLDDT &ge;90</span> &nbsp;'
            '<span style="color:#65CBF3;font-weight:600;">&#9632; 70&ndash;90</span> &nbsp;'
            '<span style="color:#D9A700;font-weight:600;">&#9632; 50&ndash;70</span> &nbsp;'
            '<span style="color:#FF7D45;font-weight:600;">&#9632; &lt;50 (IDR)</span>'
        )
    elif norm_partners:
        partner_spans = " &nbsp;".join(
            f'<span style="color:{chain_colors[pc]};font-weight:600;">&#9632; Partner {pc}</span>'
            for pc in norm_partners
        )
        legend_html = (
            f'<span style="color:{TARGET_CHAIN_COLOR};font-weight:600;">&#9632; Target {default_chain}</span>'
            f" &nbsp;{partner_spans}"
        )
    else:
        legend_html = '<span style="color:#1E3A8A;font-weight:600;">Colored by chain</span>'

    iface_btn_html = (
        f'<button id="{container_id}-zoom-iface" type="button" class="comavi-viewer-btn">'
        "Zoom to PPI interface</button>"
        if interfaces
        else ""
    )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8" />
<style>
  html, body {{ width: 100%; margin: 0; padding: 0; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif; background: #ffffff; }}
  .comavi-viewer-wrap {{ width: 100%; box-sizing: border-box; border: 1px solid #E2E8F0; border-radius: 10px; overflow: hidden; background: #FFFFFF; }}
  .comavi-viewer-stage {{ position: relative; width: 100%; height: {h}px; background: #FFFFFF; }}
  .comavi-viewer-canvas {{ position: relative; width: 100%; height: 100%; background: #FFFFFF; }}
  .comavi-viewer-controls {{ position: absolute; top: 10px; right: 10px; z-index: 20; display: flex; flex-wrap: wrap; gap: 6px; }}
  .comavi-viewer-btn {{ background: rgba(255, 255, 255, 0.92); color: #0F172A; border: 1px solid #CBD5E1; border-radius: 6px; padding: 5px 10px; font-size: 12px; font-weight: 600; cursor: pointer; box-shadow: 0 1px 2px rgba(15, 23, 42, 0.08); }}
  .comavi-viewer-btn:hover {{ background: #F1F5F9; border-color: #94A3B8; }}
  .comavi-corner-pill {{ position: absolute; bottom: 10px; left: 10px; z-index: 20; background: rgba(255, 255, 255, 0.92); border: 1px solid #E2E8F0; border-radius: 999px; padding: 4px 10px; font-size: 11px; color: #334155; display: flex; gap: 8px; align-items: center; box-shadow: 0 1px 2px rgba(15, 23, 42, 0.06); }}
  .comavi-viewer-legend {{ font-size: 12px; color: #334155; padding: 6px 10px; background: #F8FAFC; border-top: 1px solid #E2E8F0; display: flex; flex-wrap: wrap; gap: 10px; align-items: center; }}
  .comavi-offline-fallback {{ display: none; padding: 18px; color: #7C2D12; background: #FFF7ED; font-size: 13px; line-height: 1.5; }}
</style>
<script src="{THREEDMOL_CDN_URL}"></script>
</head>
<body>
<div class="comavi-viewer-wrap">
  <div class="comavi-viewer-stage">
    <div class="comavi-viewer-controls">
      <button id="{container_id}-zoom-mut" type="button" class="comavi-viewer-btn">Zoom to mutations</button>
      {iface_btn_html}
      <button id="{container_id}-reset-view" type="button" class="comavi-viewer-btn">Reset full view</button>
    </div>
    <div id="{container_id}-pill" class="comavi-corner-pill">
      <span style="color:#DC2626;font-weight:600;">&#9679; Mutations</span>
      <span style="color:#06B6D4;font-weight:600;">&#9632; PPI Interface</span>
      <span style="color:#D97706;font-weight:600;">&#9679; Metals</span>
    </div>
    <div id="{container_id}" class="comavi-viewer-canvas">
      <div id="{container_id}-fallback" class="comavi-offline-fallback">
        <strong>3Dmol.js viewer unavailable offline.</strong>
        Unable to load <code>{THREEDMOL_CDN_URL}</code> (offline mode or blocked CDN).
        All structural coordinates, QC gates, and tabular variant annotations remain fully available in COMAVI.
      </div>
    </div>
  </div>
  <div class="comavi-viewer-legend">
    <span>{legend_html}</span>
    <span>|</span>
    <span style="color:#DC2626;font-weight:600;">&#9679; Mutated residue(s)</span>
    <span style="color:#06B6D4;font-weight:600;">&#9632; PPI Interface</span>
    <span style="color:#D97706;font-weight:600;">&#9679; Metal ions (ZN/MG/CA/FE/CU/MN)</span>
  </div>
</div>
<script>
(function() {{
  var container = document.getElementById({ _js_safe_json(container_id) });
  var fallback = document.getElementById({ _js_safe_json(container_id + "-fallback") });
  var btnZoomMut = document.getElementById({ _js_safe_json(container_id + "-zoom-mut") });
  var btnZoomIface = document.getElementById({ _js_safe_json(container_id + "-zoom-iface") });
  var btnReset = document.getElementById({ _js_safe_json(container_id + "-reset-view") });
  var pill = document.getElementById({ _js_safe_json(container_id + "-pill") });
  if (typeof window.$3Dmol === "undefined") {{
    if (fallback) fallback.style.display = "block";
    if (btnZoomMut) btnZoomMut.style.display = "none";
    if (btnZoomIface) btnZoomIface.style.display = "none";
    if (btnReset) btnReset.style.display = "none";
    if (pill) pill.style.display = "none";
    return;
  }}

  var structureText = {struct_js};
  var structureFmt = {fmt_js};
  var colorBy = {mode_js};
  var highlightResidues = {highlights_js};
  var interfaceResidues = {interfaces_js};
  var metalResnames = {metals_js};
  var chainColors = {chain_colors_js};
  var defaultChainId = { _js_safe_json(default_chain) };

  var viewer = window.$3Dmol.createViewer(container, {{ backgroundColor: "white" }});
  viewer.addModel(structureText, structureFmt);

  function plddtColorFunc(atom) {{
    var b = (atom && typeof atom.b === "number") ? atom.b : 0.0;
    if (b >= 90.0) return "#0053D6";
    if (b >= 70.0) return "#65CBF3";
    if (b >= 50.0) return "#FFDB13";
    return "#FF7D45";
  }}

  if (colorBy === "plddt") {{
    viewer.setStyle({{}}, {{ cartoon: {{ colorfunc: plddtColorFunc }} }});
  }} else {{
    viewer.setStyle({{}}, {{ cartoon: {{ colorscheme: "chain" }} }});
    var chainKeys = Object.keys(chainColors);
    if (chainKeys.length > 1) {{
      for (var k = 0; k < chainKeys.length; k++) {{
        var chKey = chainKeys[k];
        viewer.setStyle({{ chain: chKey, hetflag: false }}, {{ cartoon: {{ color: chainColors[chKey] }} }});
      }}
    }}
  }}

  // Optional PPI interface residues across target & partner chains rendered as cyan sticks
  var ifaceByChain = {{}};
  for (var j = 0; j < interfaceResidues.length; j++) {{
    var iface = interfaceResidues[j];
    if (!ifaceByChain[iface.chain]) ifaceByChain[iface.chain] = [];
    ifaceByChain[iface.chain].push(iface.resi);
  }}
  var ifaceChains = Object.keys(ifaceByChain);
  for (var c = 0; c < ifaceChains.length; c++) {{
    var ich = ifaceChains[c];
    viewer.addStyle(
      {{ chain: ich, resi: ifaceByChain[ich] }},
      {{ stick: {{ color: "#06B6D4", radius: 0.22 }} }}
    );
  }}

  // HETATM metal ions (ZN, MG, CA, FE, CU, MN) as gold spheres + coordinating residues as sticks
  var metalSel = {{ hetflag: true, resn: metalResnames }};
  viewer.setStyle(metalSel, {{ sphere: {{ color: "#D97706", radius: 1.2 }} }});
  viewer.addStyle(
    {{ hetflag: false, within: {{ distance: 3.0, sel: metalSel }}, byres: true }},
    {{ stick: {{ colorscheme: "Jmol", radius: 0.18 }} }}
  );

  // Mutated residue(s) rendered as crimson sticks + spheres with floating labels
  var resiList = [];
  for (var i = 0; i < highlightResidues.length; i++) {{
    var hr = highlightResidues[i];
    resiList.push(hr.resi);
    var sel = {{ chain: hr.chain, resi: hr.resi }};
    viewer.addStyle(sel, {{
      stick: {{ color: "#DC2626", radius: 0.28 }},
      sphere: {{ color: "#DC2626", radius: 0.42 }}
    }});
    viewer.addLabel(hr.label, {{
      position: sel,
      backgroundColor: "#DC2626",
      backgroundOpacity: 0.85,
      fontColor: "#FFFFFF",
      fontSize: 12,
      borderRadius: 4,
      inFront: true
    }}, sel);
  }}

  var chainId = highlightResidues.length > 0 ? highlightResidues[0].chain : defaultChainId;
  function zoomToMutations(durationMs) {{
    if (resiList.length > 0) {{
      viewer.zoomTo({{ chain: chainId, resi: resiList }}, durationMs || 0);
      viewer.zoom(0.85);
    }} else {{
      viewer.zoomTo({{}}, durationMs || 0);
    }}
    viewer.render();
  }}

  function zoomToInterface(durationMs) {{
    if (ifaceChains.length > 0) {{
      var allIfaceResi = [];
      for (var c2 = 0; c2 < ifaceChains.length; c2++) {{
        allIfaceResi = allIfaceResi.concat(ifaceByChain[ifaceChains[c2]]);
      }}
      viewer.zoomTo({{ chain: ifaceChains, resi: allIfaceResi }}, durationMs || 0);
      viewer.zoom(0.85);
    }} else {{
      viewer.zoomTo({{}}, durationMs || 0);
    }}
    viewer.render();
  }}

  function resetFullView(durationMs) {{
    viewer.zoomTo({{}}, durationMs || 0);
    viewer.render();
  }}

  if (btnZoomMut) {{
    if (resiList.length === 0) btnZoomMut.style.display = "none";
    btnZoomMut.addEventListener("click", function() {{ zoomToMutations(300); }});
  }}
  if (btnZoomIface) {{
    btnZoomIface.addEventListener("click", function() {{ zoomToInterface(300); }});
  }}
  if (btnReset) {{
    btnReset.addEventListener("click", function() {{ resetFullView(300); }});
  }}

  window.addEventListener("resize", function() {{
    viewer.resize();
    viewer.render();
  }});

  if (resiList.length > 0) {{
    zoomToMutations(0);
  }} else if (ifaceChains.length > 0) {{
    zoomToInterface(0);
  }} else {{
    resetFullView(0);
  }}
}})();
</script>
</body>
</html>
"""
