"""Package existing standalone case viewers into one offline HTML download."""
import base64,gzip,hashlib,json
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
source=ROOT/'runs/full_anneal_combined_20261124'
rows=json.loads((source/'validated_analysis.json').read_text())
cases=[]
extra=ROOT/'runs/polyimide_shapes_20261204/cases'
paths={r['case']:source/'cases'/r['case'] for r in rows}
for folder in sorted(extra.glob('*')):
    if (folder/'status.json').exists() and json.loads((folder/'status.json').read_text())['status']=='completed':
        config=json.loads((folder/'config.json').read_text())
        rows.append(dict(case=folder.name,**{k:config[k] for k in ['temperature_C','dielectric','recess_nm','center_offset_nm']}))
        paths[folder.name]=folder
for row in rows:
 raw=(paths[row['case']]/'evolution.html').read_bytes()
 cases.append(dict(name=row['case'],temperature=row['temperature_C'],dielectric=row['dielectric'],recess=row['recess_nm'],offset=row['center_offset_nm'],sha256=hashlib.sha256(raw).hexdigest(),payload=base64.b64encode(gzip.compress(raw,compresslevel=9,mtime=0)).decode()))
comparison=ROOT/'share/cu_profile_contours.html'
if comparison.exists():
    raw=comparison.read_bytes()
    cases.append(dict(name='Cu cross-section comparison',temperature=250,dielectric='SiO2 / Polyimide A',recess=3.5,offset='−3.5 / 0 / +3.5',sha256=hashlib.sha256(raw).hexdigest(),payload=base64.b64encode(gzip.compress(raw,compresslevel=9,mtime=0)).decode()))
page='''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Hybrid bonding — anneal evolutions and Cu contours</title>
<style>body{margin:0;background:#f4f7fa;color:#203043;font:16px system-ui,sans-serif}header{max-width:1100px;margin:24px auto;padding:0 20px}h1{font-size:30px;margin-bottom:8px}p{line-height:1.5}select,button{font:inherit;padding:10px;border:1px solid #aab6c4;border-radius:6px;background:white;color:#203043}select{max-width:100%;min-width:260px}a{color:#006e80}iframe{display:block;width:100%;height:1500px;border:0;background:#f4f7fa}#status{min-height:24px;color:#526779}.controls{display:flex;gap:12px;flex-wrap:wrap;align-items:center}small{line-height:1.5;display:block}button{cursor:pointer}</style></head>
<body><header><h1>Hybrid bonding: anneal evolutions and Cu contours</h1><p>Choose a completed 7,000 s case or the Cu cross-section comparison, then use Play or the time slider. Pending comparison cases are explicitly labeled.</p>
<div class="controls"><label for="case">Case</label><select id="case"></select><button id="download">Download selected playback</button></div>
<p id="details"></p><p id="status" role="status">Loading embedded results…</p>
<small>One-factor sweeps plus a two-material, three-shape comparison. Radius: axis at 0 nm, Cu edge at 250 nm. Center offsets describe prescribed initial shape; recess is measured at the rim.<br>Scope: free pad with two-way coupling and Cu J2 plasticity. No creep, opposing-pad contact or bond formation. Numerical checks are not experimental validation.<br>This file includes all playback data and works offline in a recent Chrome, Edge, Firefox or Safari. Nothing is uploaded. Share the HTML file itself, or host it on a static web server.</small></header>
<iframe id="viewer" title="Selected anneal evolution" sandbox="allow-scripts"></iframe>
<script id="embedded-cases" type="application/json">PAYLOAD</script>
<script>
'use strict';
const cases=JSON.parse(document.getElementById('embedded-cases').textContent);
const select=document.getElementById('case'),status=document.getElementById('status'),frame=document.getElementById('viewer');
let generation=0,currentHTML=null;
for(const c of cases){const o=document.createElement('option');o.value=c.name;o.textContent=`${c.name} — ${c.temperature} °C · ${c.dielectric}`;select.appendChild(o)}
async function decode(c){
 if(!('DecompressionStream' in window))throw new Error('This browser needs an update. Open this file in a recent Chrome, Edge, Firefox or Safari.');
 const bytes=Uint8Array.from(atob(c.payload),v=>v.charCodeAt(0));
 return await new Response(new Blob([bytes]).stream().pipeThrough(new DecompressionStream('gzip'))).text();
}
async function show(){
 const id=++generation,c=cases.find(x=>x.name===select.value);currentHTML=null;frame.srcdoc='';status.textContent='Loading '+c.name+'…';
 document.getElementById('details').textContent=`${c.temperature} °C | ${c.dielectric} | rim recess ${c.recess} nm | center offset ${c.offset} nm | 7,000 s`;
 try{const content=await decode(c);if(id!==generation)return;currentHTML=content;frame.srcdoc=content;status.textContent='Ready — '+c.name;}
 catch(error){if(id===generation)status.textContent=error.message;}
}
select.addEventListener('change',show);
document.getElementById('download').addEventListener('click',()=>{
 if(currentHTML===null)return;
 const url=URL.createObjectURL(new Blob([currentHTML],{type:'text/html;charset=utf-8'}));
 const a=document.createElement('a');a.href=url;a.download=select.value+'_evolution.html';document.body.appendChild(a);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),10000);
});
show();
</script></body></html>'''.replace('PAYLOAD',json.dumps(cases,separators=(',',':')))
out=ROOT/'share/hybrid_bonding_all_evolutions.html';out.parent.mkdir(exist_ok=True);out.write_text(page)
# Lossless packaging: verify every embedded viewer against the original bytes.
for c in cases:
 recovered=gzip.decompress(base64.b64decode(c['payload']))
 assert hashlib.sha256(recovered).hexdigest()==c['sha256']
print(f'{len(cases)} losslessly verified viewers; {out.stat().st_size/1e6:.1f} MB; {out}')
