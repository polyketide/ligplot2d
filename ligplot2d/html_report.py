"""Zero-CDN interactive HTML viewer for ligplot2d: 2D SVG <-> Contacts Table bidirectional hover highlighting."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Any


def parse_contacts_tsv(tsv_text: str) -> list[dict[str, str]]:
    lines = [ln for ln in tsv_text.splitlines() if ln.strip()]
    if not lines:
        return []
    hdr = lines[0].split("\t")
    rows = []
    for ln in lines[1:]:
        cols = ln.split("\t")
        rows.append({hdr[i]: (cols[i] if i < len(cols) else "") for i in range(len(hdr))})
    return rows


def render_ligplot_html(datasets: list[dict[str, Any]], standalone: bool = True) -> str:
    """Render one or more {id, label_en, label_ja, svg, contacts, summary} views into an interactive HTML page."""
    data_json = json.dumps(datasets, ensure_ascii=False).replace("</", r"<\/")
    mode_sub_en = "100% Standalone HTML (Bidirectional SVG ↔ Contact Table Inspector)" if standalone else "Interactive 2D Protein–Ligand Inspector (Mode B CLI: ligplot2d ... --html out.html)"
    mode_sub_ja = "完全スタンドアロンHTML（2D相互作用図 ↔ 接触テーブル双方向ハイライト）" if standalone else "タンパク質–リガンド2D相互作用ビューア（CLI: ligplot2d ... --html out.html 対応）"
    return f"""<!doctype html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>ligplot2d — Interactive 2D Protein–Ligand Interaction Viewer</title>
<style>
  *{{box-sizing:border-box;margin:0;padding:0}}
  body{{background:#f1f5f9;color:#0f172a;font-family:-apple-system,BlinkMacSystemFont,"Segoe UI",Roboto,"Hiragino Sans","Noto Sans JP",sans-serif;padding:20px}}
  .wrap{{max-width:1220px;margin:0 auto}}
  .hdr{{background:#0f172a;color:#f8fafc;padding:16px 22px;border-radius:12px;display:flex;align-items:center;justify-content:space-between;flex-wrap:wrap;gap:12px;margin-bottom:16px}}
  .hdr h1{{font-size:17.5px;font-weight:700}}
  .btn{{border:1px solid #475569;background:#1e293b;color:#e2e8f0;padding:6px 12px;border-radius:7px;font-size:12px;cursor:pointer;text-decoration:none;font-weight:600}}
  .btn.act{{background:#2563eb;border-color:#3b82f6;color:#fff}}
  .split{{display:grid;grid-template-columns:1.15fr 0.85fr;gap:16px}}
  @media(max-width:960px){{.split{{grid-template-columns:1fr}}}}
  .panel{{background:#fff;border:1px solid #cbd5e1;border-radius:12px;padding:16px}}
  .svg-box{{overflow:auto;border:1px solid #e2e8f0;border-radius:8px;background:#fff;text-align:center;max-height:680px}}
  .svg-box svg{{max-width:100%;height:auto}}
  .hl-text{{fill:#dc2626 !important;font-weight:900 !important;text-decoration:underline}}
  table{{width:100%;border-collapse:collapse;font-size:12px;font-family:"SF Mono",Menlo,Consolas,monospace}}
  th,td{{padding:6px 8px;border-bottom:1px solid #e2e8f0;text-align:left}}
  th{{background:#f8fafc;font-family:sans-serif;position:sticky;top:0}}
  tr.crow{{cursor:pointer}}
  tr.crow:hover,tr.crow.hi{{background:#dbeafe}}
  .tag{{padding:2px 7px;border-radius:999px;font-size:11px;font-weight:700}}
  .t-hb{{background:#dcfce7;color:#166534}}
  .t-hy{{background:#fef3c7;color:#92400e}}
  .t-rj{{background:#fee2e2;color:#991b1b}}
</style>
</head>
<body>
<div class="wrap">
  <div class="hdr">
    <div>
      <h1 data-en="ligplot2d — Interactive 2D Protein–Ligand Interaction Diagram" data-ja="ligplot2d — インタラクティブ 2D タンパク質–リガンド相互作用図">ligplot2d — Interactive 2D Protein–Ligand Interaction Diagram</h1>
      <div style="font-size:12px;color:#94a3b8;margin-top:3px" data-en="{mode_sub_en}" data-ja="{mode_sub_ja}">{mode_sub_en}</div>
    </div>
    <div style="display:flex;gap:8px;align-items:center;flex-wrap:wrap">
      <div id="ds-tabs" style="display:flex;gap:6px"></div>
      <button class="btn" onclick="dlSvg()">⬇ SVG</button>
      <a class="btn" href="https://github.com/polyketide/ligplot2d" target="_blank" rel="noopener">GitHub</a>
      <button class="btn act" id="b-en" onclick="setL('en')">EN</button>
      <button class="btn" id="b-ja" onclick="setL('ja')">日本語</button>
    </div>
  </div>

  <div class="split">
    <div class="panel">
      <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:8px;flex-wrap:wrap;gap:8px">
        <span style="font-weight:700;font-size:13.5px" data-en="2D Vector Diagram (hover table rows to locate residue)" data-ja="2D ベクター図（右表の行にマウスを乗せると残基を強調表示）">2D Vector Diagram (hover table rows to locate residue)</span>
        <label style="font-size:12px"><span data-en="Zoom:" data-ja="ズーム:">Zoom:</span> <input type="range" min="0.8" max="2.0" step="0.1" value="1.0" oninput="document.getElementById('svg-wrap').style.transform='scale('+this.value+')'"></label>
      </div>
      <div class="svg-box"><div id="svg-wrap" style="transform-origin:top center"></div></div>
    </div>

    <div class="panel">
      <div style="display:flex;justify-content:space-between;align-items:center;margin-bottom:10px;flex-wrap:wrap;gap:8px">
        <span style="font-weight:700;font-size:13.5px" data-en="Measured Contacts &amp; Near-Miss Audit" data-ja="計測済み相互作用・角度棄却・境界近傍リスト">Measured Contacts &amp; Near-Miss Audit</span>
        <select id="flt" onchange="renderTable()" style="padding:4px 8px;border-radius:6px;border:1px solid #cbd5e1;font-size:12px">
          <option value="all">All rows</option>
          <option value="hbond">H-bonds only</option>
          <option value="hydrophobic">Hydrophobic only</option>
          <option value="audit">Rejected / Near-miss</option>
        </select>
      </div>
      <div style="max-height:620px;overflow-y:auto"><table id="ctbl"></table></div>
    </div>
  </div>
</div>

<script>
const DS = {data_json};
let IDX = 0, LANG = 'en';

function setL(l){{
  LANG = l;
  document.getElementById('b-en').classList.toggle('act', l==='en');
  document.getElementById('b-ja').classList.toggle('act', l==='ja');
  document.querySelectorAll('[data-en]').forEach(el=>{{ el.textContent = el.getAttribute('data-'+l); }});
  renderTabs(); renderTable();
}}
function renderTabs(){{
  if(DS.length <= 1){{ document.getElementById('ds-tabs').innerHTML=''; return; }}
  document.getElementById('ds-tabs').innerHTML = DS.map((d,i)=>
    `<button class="btn ${{i===IDX?'act':''}}" onclick="selDs(${{i}})">${{LANG==='en'?d.label_en:d.label_ja}}</button>`
  ).join('');
}}
function selDs(i){{ IDX = i; renderTabs(); loadSvg(); renderTable(); }}
function loadSvg(){{
  document.getElementById('svg-wrap').innerHTML = DS[IDX].svg;
}}
function hiRes(resi, resn, on){{
  const texts = document.querySelectorAll('#svg-wrap svg text');
  texts.forEach(t=>{{
    const s = (t.textContent||'');
    if(resi && s.includes(resi)){{
      t.classList.toggle('hl-text', on);
    }}
  }});
}}
function renderTable(){{
  const rows = DS[IDX].contacts || [];
  const f = document.getElementById('flt').value;
  const keep = rows.filter(r=>{{
    if(f==='hbond') return r.type==='hbond' && r.status==='drawn';
    if(f==='hydrophobic') return r.type==='hydrophobic' && r.status==='drawn';
    if(f==='audit') return r.status!=='drawn';
    return true;
  }});
  const hdr = LANG==='en' ? ['Status','Type','Residue','Atoms','d (Å)','Note'] : ['判定','種別','残基','原子対','距離 (Å)','理由'];
  if(!keep.length){{
    document.getElementById('ctbl').innerHTML = '<tr><td style="padding:12px;color:#64748b">'+(LANG==='en'?'No contact rows for this filter.':'該当する接触データがありません。')+'</td></tr>';
    return;
  }}
  const body = keep.map(r=>{{
    const cls = r.status!=='drawn'?'t-rj':(r.type==='hbond'?'t-hb':'t-hy');
    const resLbl = `${{r.resn}}${{r.resi}}(${{r.chain}})`;
    const pair = `${{r.res_atom}}–${{r.lig_atom}}`;
    return `<tr class="crow" onmouseenter="hiRes('${{r.resi}}','${{r.resn}}',true)" onmouseleave="hiRes('${{r.resi}}','${{r.resn}}',false)">
      <td><span class="tag ${{cls}}">${{r.status}}</span></td>
      <td>${{r.type}}</td>
      <td><b>${{resLbl}}</b></td>
      <td>${{pair}}</td>
      <td>${{r.distance}}</td>
      <td style="font-family:sans-serif;color:#64748b">${{r.reason||''}}</td>
    </tr>`;
  }}).join('');
  document.getElementById('ctbl').innerHTML = '<thead><tr>'+hdr.map(h=>'<th>'+h+'</th>').join('')+'</tr></thead><tbody>'+body+'</tbody>';
}}
function dlSvg(){{
  const a = document.createElement('a');
  a.href = URL.createObjectURL(new Blob([DS[IDX].svg], {{type:'image/svg+xml'}}));
  a.download = (DS[IDX].id||'ligplot2d')+'.svg'; a.click();
}}
renderTabs(); loadSvg(); renderTable();
</script>
</body>
</html>"""
