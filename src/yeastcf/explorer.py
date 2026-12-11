"""Self-contained interactive explorer (one HTML file, Plotly from a CDN).

Every knockout appears on the overview map. Full per-protein profiles are
embedded for the ``max_detail`` most-perturbed knockouts (plus any you ask for)
to keep the file small; the rest show their top surprises only.
"""
from __future__ import annotations

import base64
import json

import numpy as np

SIGNATURE = "Kasey Markel and Claude Opus 5.5"


def _b64_int16(a, scale):
    q = np.where(np.isfinite(a), np.clip(np.round(a * scale), -32767, 32767), -32768).astype("<i2")
    return base64.b64encode(q.tobytes()).decode()


def _rnd(a):
    return [None if not np.isfinite(v) else round(float(v), 4) for v in a]


def build_explorer(res, strains, ko_label, prot_label, selfm, top, summary, out_html,
                   title, subtitle, banner=None, max_detail=500, extra_detail=(),
                   z_thresh=5.0, n_top=300, n_prot_top=15, method_note="", narrative=None, page_title=None):
    """Write the explorer as one HTML file.

    ``narrative`` is an optional (before_html, after_html) pair: the page then reads as
    a write-up, with the live explorer in the middle of the story. Either way the page
    honours links of the form ``#ko=<knockout label>`` and ``#protein=<protein name>``,
    which open that knockout or protein and scroll to the explorer.
    """
    n, p = res.measured.shape
    order = np.argsort(-(summary["n_specific_surprises"].to_numpy() * 1000
                         + summary["n_naive_outliers"].to_numpy()))
    detail = list(order[:max_detail])
    for s in extra_detail:
        hits = np.where(strains == s)[0]
        if hits.size and hits[0] not in detail:
            detail.append(int(hits[0]))
    detail = np.array(sorted(detail), dtype=int)
    detail_index = np.full(n, -1)
    detail_index[detail] = np.arange(detail.size)
    self_j = np.full(n, -1)
    si, sj = np.where(selfm)
    self_j[si] = sj

    zc_clean = np.where(selfm, np.nan, res.surprise_z)
    absz = np.abs(np.nan_to_num(zc_clean))
    prot_top = []
    for j in range(p):
        o = np.argsort(-absz[:, j])[:n_prot_top]
        prot_top.append([[int(i), round(float(zc_clean[i, j]), 1)] for i in o if absz[i, j] > 0])

    t = top.head(n_top)
    data = {
        "meta": dict(title=title, subtitle=subtitle, banner=banner, lam=res.lam,
                     median_r2=float(np.nanmedian(res.r2)), n_strains=int(n), n_proteins=int(p),
                     z_thresh=z_thresh, n_detail=int(detail.size), signature=SIGNATURE,
                     method_note=method_note),
        "proteins": list(map(str, prot_label)),
        "r2": [None if not np.isfinite(v) else round(float(v), 3) for v in res.r2],
        "strains": dict(id=list(map(str, strains)), label=list(map(str, ko_label)),
                        ncf=summary["n_specific_surprises"].astype(int).tolist(),
                        nnaive=summary["n_naive_outliers"].astype(int).tolist(),
                        top=summary["top_surprises"].tolist(),
                        detail=detail_index.tolist(), self=self_j.tolist()),
        "detail": dict(meas=_b64_int16(res.measured[detail], 100),
                       pred=_b64_int16(res.predicted[detail], 100),
                       rsd=_rnd(res.residual_sd), med=_rnd(res.protein_median),
                       xsd=_rnd(res.protein_sd)),
        "top": [[int(r.row_i), int(r.col_j), round(float(r.measured_log2), 2),
                 round(float(r.counterfactual_log2), 2), round(float(r.surprise_z), 1),
                 round(float(r.naive_z), 1), int(bool(getattr(r, "neighbouring_gene", False)))]
                for r in t.itertuples()],
        "protTop": prot_top,
    }
    html = TEMPLATE.replace("/*__DATA__*/", "const DATA = " + json.dumps(data, separators=(",", ":")) + ";")
    html = html.replace("__TITLE__", page_title or title)
    before, after = narrative if narrative else ("", "")
    html = html.replace("<!--__BEFORE__-->", before).replace("<!--__AFTER__-->", after)
    if narrative:  # the write-up carries its own title; the explorer gets a section heading
        html = html.replace('<h1 id="title"></h1>', '<h2 class="xh" id="title"></h2>')
    with open(out_html, "w") as f:
        f.write(html)
    return out_html


TEMPLATE = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>__TITLE__</title>
<script src="https://cdn.jsdelivr.net/npm/plotly.js-dist-min@2.35.2/plotly.min.js"></script>
<style>
.viz-root{color-scheme:light;--surface-1:#ffffff;--surface-2:#f6f6f6;--text-primary:#191919;--text-secondary:#666666;--border:#e2e2e2;--up:#ec4647;--down:#257de0;--mid:#bdbdbd;--accent:#257de0}
@media (prefers-color-scheme: dark){.viz-root{color-scheme:dark;--surface-1:#191919;--surface-2:#232323;--text-primary:#efefef;--text-secondary:#9c9c9c;--border:#383838;--up:#eb6263;--down:#338ced;--mid:#5a5a5a;--accent:#338ced}}
html,body{margin:0;background:var(--surface-1)}
body{font:15px/1.45 -apple-system,BlinkMacSystemFont,"Segoe UI",Helvetica,Arial,sans-serif}
.viz-root{background:var(--surface-1);color:var(--text-primary);max-width:1280px;margin:0 auto;padding:24px 20px 40px}
h1{font-size:26px;margin:0 0 4px}
.sub{color:var(--text-secondary);margin:0 0 14px;max-width:900px}
.banner{background:var(--up);color:#fff;font-weight:700;padding:8px 12px;border-radius:6px;margin:0 0 14px}
.controls{display:flex;gap:12px;flex-wrap:wrap;align-items:center;margin:8px 0 14px}
.controls label{font-size:13px;color:var(--text-secondary)}
input{font:inherit;padding:6px 10px;border:1px solid var(--border);border-radius:6px;background:var(--surface-2);color:var(--text-primary);width:200px}
.grid{display:grid;grid-template-columns:1fr 1fr;gap:16px}
@media (max-width:900px){.grid{grid-template-columns:1fr}}
.card{background:var(--surface-2);border:1px solid var(--border);border-radius:10px;padding:12px}
.card h2{font-size:15px;margin:0 0 2px}
.card p.note{font-size:13px;color:var(--text-secondary);margin:0 0 6px}
.plot{height:520px}
table{border-collapse:collapse;width:100%;font-size:13px}
th,td{text-align:left;padding:5px 8px;border-bottom:1px solid var(--border)}
th{color:var(--text-secondary);font-weight:600}
td.num{text-align:right;font-variant-numeric:tabular-nums}
tr.row:hover{background:var(--surface-1);cursor:pointer}
.up{color:var(--up);font-weight:600}.down{color:var(--down);font-weight:600}
.scroll{max-height:420px;overflow:auto}
.tag{font-size:11px;color:var(--text-secondary);border:1px solid var(--border);border-radius:4px;padding:0 4px;margin-left:4px}
.prose{max-width:820px;margin:0 auto;font-size:16px;line-height:1.6}
.prose h1{font-size:30px;line-height:1.2;margin:8px 0 6px}.prose h2{font-size:21px;margin:32px 0 8px}.prose h3{font-size:17px;margin:24px 0 6px}
.prose img{max-width:100%;height:auto;border-radius:6px;background:#fff}
.prose a,.viz-root a{color:var(--accent)}
.prose blockquote{margin:16px 0;padding:4px 16px;border-left:3px solid var(--border);color:var(--text-secondary)}
.prose code{background:var(--surface-2);padding:1px 4px;border-radius:4px;font-size:90%}
.prose pre{background:var(--surface-2);padding:12px;border-radius:8px;overflow:auto}.prose pre code{background:none;padding:0}
.prose table{margin:12px 0}
.xh{font-size:21px;margin:8px 0 4px}
#explorer{scroll-margin-top:12px;margin:28px 0 8px;padding-top:8px;border-top:1px solid var(--border)}
footer{margin-top:18px;color:var(--text-secondary);font-size:12px;display:flex;justify-content:space-between;gap:12px;flex-wrap:wrap}
</style></head>
<body><div class="viz-root">
<div class="prose"><!--__BEFORE__--></div>
<section id="explorer">
<div id="banner"></div>
<h1 id="title"></h1>
<p class="sub" id="subtitle"></p>
<div class="controls">
  <label>Knockout <input id="koSearch" list="koList" placeholder="e.g. a gene name"></label>
  <datalist id="koList"></datalist>
  <label>Protein <input id="protSearch" list="protList" placeholder="e.g. a protein name"></label>
  <datalist id="protList"></datalist>
</div>
<div class="grid">
  <div class="card"><h2>All knockouts</h2>
    <p class="note">Each dot is one deletion strain. Across: how many proteins moved far from their usual level. Up: how many moved far from what the rest of that strain's proteome predicts. Click a dot.</p>
    <div id="map" class="plot"></div></div>
  <div class="card"><h2 id="detailTitle">One knockout</h2>
    <p class="note" id="detailNote">Each dot is one protein. On the diagonal means the protein sits where the rest of the proteome says it should.</p>
    <div id="detail" class="plot"></div></div>
  <div class="card"><h2>Biggest surprises</h2>
    <p class="note">Protein–knockout pairs furthest from their counterfactual. Click a row to open that knockout.</p>
    <div class="scroll"><table id="topTable"></table></div></div>
  <div class="card"><h2 id="protTitle">One protein</h2>
    <p class="note" id="protNote">Pick a protein to see the knockouts where it is most surprising.</p>
    <div id="prot" class="plot" style="height:420px"></div></div>
</div>
<footer><span id="method"></span><span id="sig"></span></footer>
</section>
<div class="prose"><!--__AFTER__--></div>
</div>
<script>
/*__DATA__*/
const css = n => getComputedStyle(document.querySelector('.viz-root')).getPropertyValue(n).trim();
const C = {ink:css('--text-primary'), ink2:css('--text-secondary'), border:css('--border'), up:css('--up'), down:css('--down'), mid:css('--mid')};
const M = DATA.meta, S = DATA.strains, P = DATA.proteins, NP = M.n_proteins;
function dec(b64, scale){const bin=atob(b64);const buf=new ArrayBuffer(bin.length);const u=new Uint8Array(buf);for(let i=0;i<bin.length;i++)u[i]=bin.charCodeAt(i);const a=new Int16Array(buf);const f=new Float32Array(a.length);for(let i=0;i<a.length;i++)f[i]=a[i]===-32768?NaN:a[i]/scale;return f;}
const D = {meas:dec(DATA.detail.meas,100), pred:dec(DATA.detail.pred,100)};
const RSD=DATA.detail.rsd, MED=DATA.detail.med, XSD=DATA.detail.xsd;
D.zc=new Float32Array(D.meas.length); D.zn=new Float32Array(D.meas.length);
for(let q=0;q<D.meas.length;q++){const j=q%NP; D.zc[q]=RSD[j]?(D.meas[q]-D.pred[q])/RSD[j]:NaN; D.zn[q]=XSD[j]?(D.meas[q]-MED[j])/XSD[j]:NaN;}
const fmt=(v,d=1)=>Number.isFinite(v)?v.toFixed(d):'n/a';
const sgn=v=>(v>0?'+':'')+fmt(v);
const layoutBase = () => ({paper_bgcolor:'rgba(0,0,0,0)', plot_bgcolor:'rgba(0,0,0,0)', font:{color:C.ink, size:12},
  margin:{l:60,r:16,t:10,b:50}, hoverlabel:{bgcolor:css('--surface-1'), bordercolor:C.border, font:{color:C.ink}},
  xaxis:{gridcolor:C.border, zerolinecolor:C.border, linecolor:C.ink2}, yaxis:{gridcolor:C.border, zerolinecolor:C.border, linecolor:C.ink2}});
const divScale = [[0,C.down],[0.5,C.mid],[1,C.up]];

document.getElementById('title').textContent = M.title;
document.getElementById('subtitle').textContent = M.subtitle;
if (M.banner) document.getElementById('banner').innerHTML = '<div class="banner">'+M.banner+'</div>';
document.getElementById('sig').textContent = M.signature;
document.getElementById('method').textContent = M.method_note || ('Ridge counterfactual, cross-fitted over strains; penalty '+M.lam+'; median out-of-fold R² across proteins '+M.median_r2.toFixed(2)+'.');
document.getElementById('koList').innerHTML = S.label.map(l=>'<option value="'+l+'">').join('');
document.getElementById('protList').innerHTML = P.map(l=>'<option value="'+l+'">').join('');

// ---- overview map
const jit = i => ((i*2654435761)%1000)/1000*0.3-0.15;
const mx = S.nnaive.map((v,i)=>Math.log10(v+1)+jit(i)*0.1), my = S.ncf.map((v,i)=>Math.log10(v+1)+jit(i+7)*0.1);
const tickv=[1,2,6,21,101].map(v=>Math.log10(v));
Plotly.newPlot('map', [{type:'scattergl', mode:'markers', x:mx, y:my,
  marker:{size:7, color:S.ncf.map(v=>Math.log10(v+1)), colorscale:[[0,C.mid],[1,C.up]], opacity:0.75, line:{width:0}},
  customdata:S.label.map((l,i)=>[l,S.nnaive[i],S.ncf[i],S.top[i]||'none']),
  hovertemplate:'<b>%{customdata[0]}</b><br>far from usual level: %{customdata[1]}<br>far from counterfactual: %{customdata[2]}<br>top: %{customdata[3]}<extra></extra>'}],
  Object.assign(layoutBase(), {xaxis:Object.assign(layoutBase().xaxis,{title:'proteins with naive |z| > '+M.z_thresh, tickvals:tickv, ticktext:['0','1','5','20','100']}),
    yaxis:Object.assign(layoutBase().yaxis,{title:'proteins with counterfactual |z| > '+M.z_thresh, tickvals:tickv, ticktext:['0','1','5','20','100']})}),
  {displaylogo:false, responsive:true});
document.getElementById('map').on('plotly_click', e => showStrain(e.points[0].pointIndex));

// ---- one knockout
function showStrain(i){
  const lab=S.label[i]; document.getElementById('detailTitle').textContent='Inside '+lab;
  const k=S.detail[i];
  if(k<0){Plotly.purge('detail'); document.getElementById('detailNote').innerHTML='Full profile not embedded for this knockout (the page keeps the '+M.n_detail+' most-perturbed ones). Top surprises: <b>'+(S.top[i]||'none')+'</b>'; return;}
  document.getElementById('detailNote').textContent='Each dot is one protein. On the diagonal means it sits where the rest of '+lab+"'s proteome says it should. "+S.ncf[i]+' proteins have |z| > '+M.z_thresh+'.';
  const xs=[],ys=[],cs=[],cd=[],idx=[];
  for(let j=0;j<NP;j++){const m=D.meas[k*NP+j],p=D.pred[k*NP+j]; if(!Number.isFinite(m)||j===S.self[i])continue; xs.push(p);ys.push(m);cs.push(Math.max(-8,Math.min(8,D.zc[k*NP+j]))); cd.push([P[j],fmt(m,2),fmt(p,2),sgn(D.zc[k*NP+j]),sgn(D.zn[k*NP+j]),DATA.r2[j]===null?'n/a':DATA.r2[j].toFixed(2)]); idx.push(j);}
  const all=xs.concat(ys), lo=Math.min(...all)-0.5, hi=Math.max(...all)+0.5;
  const order=idx.map((j,n)=>n).sort((a,b)=>Math.abs(cs[b])-Math.abs(cs[a])).slice(0,8);
  const ann=order.filter(n=>Math.abs(cs[n])>=3).map(n=>({x:xs[n],y:ys[n],text:cd[n][0],showarrow:true,arrowhead:0,arrowwidth:0.8,arrowcolor:C.ink2,ax:cs[n]>0?-30:30,ay:cs[n]>0?-22:22,font:{size:11,color:C.ink}}));
  const traces=[{type:'scattergl',mode:'markers',x:xs,y:ys,customdata:cd,
    marker:{size:8,color:cs,cmin:-8,cmax:8,colorscale:divScale,line:{width:1,color:css('--surface-2')},colorbar:{title:{text:'z',side:'top'},thickness:10,len:0.6}},
    hovertemplate:'<b>%{customdata[0]}</b><br>measured %{customdata[1]} · counterfactual %{customdata[2]}<br>counterfactual z %{customdata[3]} · naive z %{customdata[4]}<br>how predictable this protein is (R²): %{customdata[5]}<extra></extra>'},
    {type:'scatter',mode:'lines',x:[lo,hi],y:[lo,hi],line:{color:C.ink2,dash:'dash',width:1},hoverinfo:'skip'}];
  const sj=S.self[i];
  if(sj>=0 && Number.isFinite(D.pred[k*NP+sj])){traces.push({type:'scatter',mode:'markers',x:[D.pred[k*NP+sj]],y:[Number.isFinite(D.meas[k*NP+sj])?D.meas[k*NP+sj]:lo+0.3],marker:{symbol:'x',size:12,color:C.ink},
    hovertemplate:'<b>'+P[sj]+' (the deleted gene)</b><br>'+(Number.isFinite(D.meas[k*NP+sj])?'still detected':'not detected, drawn at the floor')+'<extra></extra>'});}
  Plotly.react('detail',traces,Object.assign(layoutBase(),{showlegend:false,annotations:ann,
    xaxis:Object.assign(layoutBase().xaxis,{title:'counterfactual level (log2)',range:[lo,hi]}),
    yaxis:Object.assign(layoutBase().yaxis,{title:'measured level (log2)',range:[lo,hi],scaleanchor:'x'})}),{displaylogo:false,responsive:true});
}

// ---- one protein
function showProtein(j){
  document.getElementById('protTitle').textContent=P[j]+' across knockouts';
  const rows=DATA.protTop[j]; const r2=DATA.r2[j];
  document.getElementById('protNote').textContent='Knockouts where '+P[j]+' is furthest from its counterfactual. How well the rest of the proteome predicts it overall (R²): '+(r2===null?'n/a':r2.toFixed(2))+'. Click a bar to open the knockout.';
  const ys=rows.map(r=>S.label[r[0]]).reverse(), xs=rows.map(r=>r[1]).reverse();
  Plotly.react('prot',[{type:'bar',orientation:'h',x:xs,y:ys,marker:{color:xs.map(v=>v>0?C.up:C.down)},customdata:rows.map(r=>r[0]).reverse(),
    hovertemplate:'%{y}: z %{x:+.1f}<extra></extra>'}],Object.assign(layoutBase(),{margin:{l:110,r:16,t:10,b:44},
    xaxis:Object.assign(layoutBase().xaxis,{title:'counterfactual z'}),yaxis:Object.assign(layoutBase().yaxis,{automargin:true})}),{displaylogo:false,responsive:true});
  document.getElementById('prot').on('plotly_click',e=>showStrain(e.points[0].customdata));
}

// ---- table
const tb=['<tr><th>Protein</th><th>Knockout</th><th class="num">z</th><th class="num">naive z</th></tr>'];
DATA.top.slice(0,150).forEach(r=>{tb.push('<tr class="row" data-i="'+r[0]+'" data-j="'+r[1]+'"><td>'+P[r[1]]+'</td><td>'+S.label[r[0]]+(r[6]?' <span class="tag" title="the deleted gene sits next to this protein\'s gene">neighbour</span>':'')+'</td><td class="num '+(r[4]>0?'up':'down')+'">'+sgn(r[4])+'</td><td class="num">'+sgn(r[5])+'</td></tr>');});
const tt=document.getElementById('topTable'); tt.innerHTML=tb.join('');
tt.addEventListener('click',e=>{const tr=e.target.closest('tr.row'); if(!tr)return; showStrain(+tr.dataset.i); showProtein(+tr.dataset.j);});

document.getElementById('koSearch').addEventListener('change',e=>{const i=S.label.indexOf(e.target.value); if(i<0){const k=S.id.indexOf(e.target.value); if(k>=0)showStrain(k);} else showStrain(i);});
document.getElementById('protSearch').addEventListener('change',e=>{const j=P.indexOf(e.target.value); if(j>=0)showProtein(j);});
function fromHash(scroll){
  const h=new URLSearchParams(decodeURIComponent(location.hash.slice(1)).replace(/^#/,''));
  let hit=false;
  if(h.has('ko')){const i=S.label.indexOf(h.get('ko')); if(i>=0){showStrain(i); hit=true;}}
  if(h.has('strain')){const i=S.id.indexOf(h.get('strain')); if(i>=0){showStrain(i); hit=true;}}
  if(h.has('protein')){const j=P.indexOf(h.get('protein')); if(j>=0){showProtein(j); hit=true;}}
  if((hit||location.hash==='#explorer')&&scroll) document.getElementById('explorer').scrollIntoView();
  return hit;
}
if(DATA.top.length){showStrain(DATA.top[0][0]); showProtein(DATA.top[0][1]);}
fromHash(true);
window.addEventListener('hashchange',()=>fromHash(true));
</script></body></html>
"""
