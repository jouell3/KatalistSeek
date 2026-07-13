"""3D pocket viewer — an embedded HTML/JS component (3Dmol.js) for the Pocket view.

Streamlit can't render an interactive 3D structure natively, so this drops a real WebGL
viewer into the page via st.components.v1.html. It resolves the AlphaFold model for a UniProt
accession through the AlphaFold prediction API (client-side, version-proof) and paints the
grounded pocket residues as sticks in the KatalistSeek semantic colours:

    binding = #1a7f37 (grounded green) · catalytic = #4f46e5 (accent) · site = #bf8700 (amber)

Everything here is presentation. No identifier is invented: the accession and residue
positions are passed in from the grounded pocket dossier; if the structure can't be fetched
the component shows an honest "unavailable" note and the residue TABLE (in pocket.py) still
renders. 3Dmol.js and the PDB are fetched over the network (like any CDN asset)."""
from __future__ import annotations
import json
import re
import streamlit.components.v1 as components

# Official UniProt accession pattern — used to recover the accession from an AlphaFold
# record id / URL (e.g. "AF-P28012-F1" or ".../entry/P28012") without inventing anything.
_ACC_RE = re.compile(
    r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2}")

_ROLE_COLOR = {"binding": "#1a7f37", "catalytic": "#4f46e5", "site": "#bf8700"}


def accession_from(pk: dict) -> str | None:
    """Best-effort UniProt accession for the AlphaFold model behind a pocket dossier.
    Prefers an explicit template_accession, else recovers it from the structure provenance
    (record id or URL). Returns None if nothing accession-shaped is present — caller then
    simply skips the 3D viewer (never guesses)."""
    if pk.get("template_accession"):
        m = _ACC_RE.search(str(pk["template_accession"]))
        if m:
            return m.group(0)
    struct = pk.get("structure") or {}
    prov = struct.get("provenance") if isinstance(struct, dict) else None
    for v in ((prov or {}).get("record_id"), (prov or {}).get("url")):
        if v:
            m = _ACC_RE.search(str(v))
            if m:
                return m.group(0)
    return None


def _viewer_html(accession: str, residues: list[dict], height: int) -> str:
    res_payload = [{"pos": r.get("position"), "role": r.get("role"),
                    "aa": r.get("amino_acid")}
                   for r in residues if r.get("position") is not None]
    data = json.dumps({"residues": res_payload, "colors": _ROLE_COLOR, "acc": accession})
    return f"""
<div style="font-family:system-ui,-apple-system,'Segoe UI',sans-serif">
  <div id="ks-viewer" style="width:100%;height:{height}px;position:relative;
       border:1px solid #e7e9ee;border-radius:12px;overflow:hidden;background:#fff"></div>
  <div style="display:flex;gap:16px;align-items:center;margin-top:8px;font-size:12px;color:#69707f">
    <span style="display:inline-flex;align-items:center;gap:6px"><span style="width:10px;height:10px;border-radius:2px;background:#1a7f37"></span>binding</span>
    <span style="display:inline-flex;align-items:center;gap:6px"><span style="width:10px;height:10px;border-radius:2px;background:#4f46e5"></span>catalytic</span>
    <span style="display:inline-flex;align-items:center;gap:6px"><span style="width:10px;height:10px;border-radius:2px;background:#bf8700"></span>site</span>
    <span style="margin-left:auto;font-family:ui-monospace,Menlo,monospace">AF-{accession}-F1 · drag to rotate</span>
  </div>
</div>
<script src="https://3Dmol.org/build/3Dmol-min.js"></script>
<script>
(function(){{
  const CFG = {data};
  const el = document.getElementById('ks-viewer');
  function fail(msg){{
    el.innerHTML = '<div style="display:flex;height:100%;align-items:center;justify-content:center;'
      + 'color:#69707f;font-size:13px;text-align:center;padding:16px">3D structure unavailable — '
      + msg + '<br>(the residue table below still applies)</div>';
  }}
  if (typeof $3Dmol === 'undefined') {{ fail('viewer library did not load'); return; }}
  const viewer = $3Dmol.createViewer(el, {{backgroundColor:'white'}});
  function draw(pdb){{
    viewer.addModel(pdb, 'pdb');
    viewer.setStyle({{}}, {{cartoon:{{color:'#cbd0da'}}}});
    const sel = [];
    CFG.residues.forEach(function(res){{
      const c = CFG.colors[res.role] || '#4f46e5';
      viewer.setStyle({{resi:res.pos}}, {{cartoon:{{color:c}}, stick:{{color:c, radius:0.22}}}});
      sel.push(res.pos);
    }});
    if (sel.length) {{
      viewer.addResLabels({{resi:sel}}, {{fontSize:10, fontColor:'#1b1e26',
        backgroundColor:'white', backgroundOpacity:0.65, showBackground:true}});
      viewer.zoomTo({{resi:sel}});
    }} else {{ viewer.zoomTo(); }}
    viewer.render();
  }}
  // AlphaFold prediction API -> correct, version-proof pdbUrl (empty array = no model exists).
  fetch('https://alphafold.ebi.ac.uk/api/prediction/' + CFG.acc)
    .then(function(r){{ if(!r.ok) throw new Error('API HTTP '+r.status); return r.json(); }})
    .then(function(arr){{
      if (!arr || !arr.length || !arr[0].pdbUrl) throw new Error('no AlphaFold model');
      return fetch(arr[0].pdbUrl).then(function(r){{ if(!r.ok) throw new Error('PDB HTTP '+r.status); return r.text(); }});
    }})
    .then(draw)
    .catch(function(e){{ fail(String(e.message||e)); }});
}})();
</script>
"""


def render(accession: str, residues: list[dict], height: int = 420) -> None:
    """Embed the 3D viewer for `accession`, highlighting `residues` (each a dict with
    position / role / amino_acid). Adds ~64px for the legend row."""
    components.html(_viewer_html(accession, residues or [], height), height=height + 64)
