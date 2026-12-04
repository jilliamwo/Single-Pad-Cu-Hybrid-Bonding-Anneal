"""Standalone browser playback of saved phase contours and phase fields."""
import argparse
import csv
import json
from pathlib import Path


def export_xdmf_phase(folder):
    """Optional conversion for older saved runs; requires h5py, never reruns FEA."""
    import h5py
    import xml.etree.ElementTree as ET
    folder=Path(folder)
    root=ET.parse(folder/'phi.xdmf').getroot()
    def read(item):
        filename,dataset=item.text.strip().split(':',1)
        with h5py.File(folder/filename,'r') as h5:return h5[dataset][:]
    mesh=root.find('./Domain/Grid[@GridType="Uniform"]')
    coordinates=read(mesh.find('./Geometry/DataItem'))[:,:2]*500
    triangles=read(mesh.find('./Topology/DataItem'))
    frames=[]
    for grid in root.findall('./Domain/Grid[@CollectionType="Temporal"]/Grid'):
        frames.append({'time_s':float(grid.find('Time').get('Value')),'phi':read(grid.find('./Attribute/DataItem')).ravel().tolist()})
    data={'coordinates_nm':coordinates.tolist(),'triangles':triangles.tolist(),'frames':frames}
    (folder/'phase_playback.json').write_text(json.dumps(data,allow_nan=False))


def build(folder):
    folder=Path(folder)
    settings=json.loads((folder/'coupling.json').read_text())
    config=json.loads((folder/'config.json').read_text())
    mode=settings.get('driving_mode','two-way')
    mode_label={'two-way':'Evolving mechanical feedback','frozen':'Fixed initial mechanical force; FEA is diagnostic','none':'No mechanical phase force; FEA is diagnostic'}[mode]
    with (folder/'geometry_history.csv').open() as f:rows=list(csv.DictReader(f))
    frames=[]
    for row in rows:
        t=float(row['time_s'])
        if not frames or frames[-1]['t']!=t:frames.append({'t':t,'r':[],'z':[],'d':[]})
        for key,name in [('r','r_nm'),('z','reference_graph_z_nm'),('d','change_nm')]:frames[-1][key].append(float(row[name]))
    with (folder/'energy_history.csv').open() as f:history=[{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
    phase=json.loads((folder/'phase_playback.json').read_text()) if (folder/'phase_playback.json').exists() else None
    kind='reference_graph';nominal=None
    if (folder/'phase_contour_history.csv').exists():
        geometry=json.loads((folder/'geometry.json').read_text())
        nominal=geometry['base_thickness_nm']+geometry['pad_height_nm']-geometry['recess_nm']
        frames=[]
        with (folder/'phase_contour_history.csv').open() as f:
            for row in csv.DictReader(f):
                t=float(row['time_s'])
                if not frames or frames[-1]['t']!=t:frames.append({'t':t,'r':[],'z':[],'d':[]})
                frames[-1]['r'].append(float(row['r_nm']))
                frames[-1]['z'].append(float(row['z_phase_nm'])+geometry['base_thickness_nm'])
                frames[-1]['d'].append(float(row['change_from_initial_nm']))
        if not frames:raise ValueError('Empty saved contour history')
        kind='phase_contour'
    explanation=('Orange: saved φ=0.5 surface contour. Gray dashed: thermally initialized contour. Gray dotted: original recessed top. Blue: change since thermal initialization. No additional FEA displacement is added; this is not an opposing-pad contact calculation.' if kind=='phase_contour' else 'Mechanics reference graph only: initial thermal displacement is omitted. These plots are not the φ=0.5 contour or total physical displacement.')
    payload=json.dumps({'frames':frames,'history':history,'phase':phase,'surface_kind':kind,'nominal_top_nm':nominal},allow_nan=False)
    html='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width"><title>Coupled anneal evolution</title>
<style>body{font:16px system-ui;margin:30px auto;padding:0 20px;max-width:1000px;color:#203043;background:#f4f7fa}section{background:white;padding:20px;border-radius:12px;margin:16px 0}svg{width:100%;height:auto}button{padding:10px 20px}input{width:65%}p{line-height:1.5}#stats{font-variant-numeric:tabular-nums}text{font:13px system-ui;fill:#203043}</style>
<h1>Coupled anneal evolution</h1><p>TEMPERATURE_LABEL °C isothermal Cu/DIELECTRIC_LABEL model · RECESS_LABEL nm rim recess · SHAPE_LABEL nm center-minus-rim offset · evolving J2 plasticity · small verification mesh</p><p>Energy normalization: NORMALIZATION_LABEL</p><p>DRIVING_LABEL</p>
<section><p>SURFACE_EXPLANATION</p><button id="play">Play</button> <input id="slider" type="range" min="0" value="0" aria-label="Saved simulation frame"> <b id="time"></b><p id="stats"></p>
<svg viewBox="0 0 920 350" role="img" aria-label="Saved Cu profile and change from initialization"><g id="axes"></g><path id="initial" fill="none" stroke="#999" stroke-dasharray="5 4"/><path id="nominal" fill="none" stroke="#999" stroke-dasharray="2 4"/><path id="surface" fill="none" stroke="#c75c15" stroke-width="3"/><path id="change" fill="none" stroke="#1767b3" stroke-width="3"/></svg></section>
<section id="phasepanel"><h2>Phase field near the Cu surface</h2><canvas id="phase" width="920" height="330" style="width:100%"></canvas><p>Element-average φ: purple = void (0), yellow = Cu (1). Display colors clip to [0,1]; numerical extrema are shown above. Phase z is measured from the Cu bottom.</p></section>
<p>Vertical scales are exaggerated. The separate geometry_history.csv stores the mass-equivalent mechanics reference graph; it is a different observable from the phase contour. ParaView files contain the phase field itself.</p>
<p>Scope: local plastic history remains in spatial cells; no history advection, thermal ramp, creep, contact or bond formation. The REFERENCE_LABEL °C stress-free reference and occupancy smoothing width remain assumptions. This playback is not validation of a full anneal prediction.</p>
<script>
const data=PAYLOAD, frames=data.frames, slider=document.getElementById('slider');slider.max=frames.length-1;
const extent=k=>{let lo=Infinity,hi=-Infinity;for(const f of frames)for(const v of f[k]){lo=Math.min(lo,v);hi=Math.max(hi,v)}if(k==='z'&&data.nominal_top_nm!==null){lo=Math.min(lo,data.nominal_top_nm);hi=Math.max(hi,data.nominal_top_nm)}const pad=Math.max(.01,(hi-lo)*.15);return [lo-pad,hi+pad]};
const zlim=extent('z'),dlim=extent('d'), yr=(v,lim)=>280-220*(v-lim[0])/(lim[1]-lim[0]);
function path(f,k,x0,lim){return f.r.map((r,i)=>(i?'L':'M')+(x0+350*r/250).toFixed(2)+','+yr(f[k][i],lim).toFixed(2)).join(' ')}
let axes='';for(const [x,lim,title] of [[70,zlim,data.surface_kind==='phase_contour'?'Phase contour global z (nm)':'Reference graph z (nm)'],[550,dlim,data.surface_kind==='phase_contour'?'Change since thermal initialization (nm)':'Change from initial (nm)']]){axes+=`<text x="${x}" y="24">${title}</text><path d="M${x} 50V280H${x+350}" fill="none" stroke="#bbb"/>`;for(let j=0;j<=4;j++){const v=lim[0]+j*(lim[1]-lim[0])/4;axes+=`<text x="${x-5}" y="${yr(v,lim)+4}" text-anchor="end">${v.toFixed(3)}</text>`}for(const r of [0,125,250])axes+=`<text x="${x+350*r/250}" y="303" text-anchor="middle">${r}</text>`;axes+=`<text x="${x+100}" y="332">Reference radius (nm)</text>`}document.getElementById('axes').innerHTML=axes;
document.getElementById('initial').setAttribute('d',path(frames[0],'z',70,zlim));
if(data.nominal_top_nm!==null)document.getElementById('nominal').setAttribute('d',path({...frames[0],z:frames[0].r.map(()=>data.nominal_top_nm)},'z',70,zlim));
function update(){const f=frames[+slider.value];document.getElementById('surface').setAttribute('d',path(f,'z',70,zlim));document.getElementById('change').setAttribute('d',path(f,'d',550,dlim));document.getElementById('time').textContent=f.t.toPrecision(5)+' s';const h=data.history.reduce((a,b)=>Math.abs(b.time_s-f.t)<Math.abs(a.time_s-f.t)?b:a);document.getElementById('stats').textContent='Relative mass drift: '+h.relative_mass_drift.toExponential(2)+' · Stored energy: '+h.total_benchmark_energy_J.toExponential(5)+' J · Cumulative plastic dissipation: '+h.cumulative_plastic_dissipation_J.toExponential(3)+' J'}
function drawPhase(i){if(!data.phase){document.getElementById('phasepanel').hidden=true;return}const p=data.phase, f=p.frames.reduce((a,b)=>Math.abs(b.time_s-frames[i].t)<Math.abs(a.time_s-frames[i].t)?b:a),ctx=document.getElementById('phase').getContext('2d');ctx.clearRect(0,0,920,330);ctx.save();ctx.beginPath();ctx.rect(70,20,800,260);ctx.clip();for(const tri of p.triangles){const avg=tri.reduce((v,j)=>v+f.phi[j],0)/3,c=Math.max(0,Math.min(1,avg));ctx.fillStyle=`rgb(${Math.round(68+185*c)},${Math.round(1+230*c)},${Math.round(84-47*c)})`;ctx.beginPath();tri.forEach((j,k)=>{const [r,z]=p.coordinates_nm[j],x=70+800*r/250,y=280-260*(z-450)/100;k?ctx.lineTo(x,y):ctx.moveTo(x,y)});ctx.closePath();ctx.fill()}ctx.restore();ctx.fillStyle='#203043';ctx.font='14px system-ui';ctx.fillText('0 nm',70,305);ctx.fillText('250 nm radius',770,305);ctx.fillText('550',25,30);ctx.fillText('450',25,280);ctx.fillText('Phase z (nm)',70,325)}
const updateGeometry=update;update=()=>{updateGeometry();drawPhase(+slider.value);const h=data.history.reduce((a,b)=>Math.abs(b.time_s-frames[+slider.value].t)<Math.abs(a.time_s-frames[+slider.value].t)?b:a);document.getElementById('stats').textContent+=' · φ range: '+h.phi_min.toFixed(3)+' to '+h.phi_max.toFixed(3)};
let timer=null;document.getElementById('play').onclick=()=>{if(timer){clearInterval(timer);timer=null;document.getElementById('play').textContent='Play'}else{timer=setInterval(()=>{slider.value=(+slider.value+1)%frames.length;update()},200);document.getElementById('play').textContent='Pause'}};slider.oninput=update;update();
</script></html>'''.replace('PAYLOAD',payload).replace('SHAPE_LABEL',str(config.get('center_offset_nm',0.))).replace('DIELECTRIC_LABEL',config.get('dielectric','SiO2')).replace('SURFACE_EXPLANATION',explanation).replace('DRIVING_LABEL',mode_label).replace('TEMPERATURE_LABEL',str(config['temperature_C'])).replace('REFERENCE_LABEL',str(config['reference_C'])).replace('RECESS_LABEL',str(config.get('recess_nm',3.5))).replace('NORMALIZATION_LABEL',config.get('energy_normalization','legacy_half_energy'))
    (folder/'evolution.html').write_text(html)
    return folder/'evolution.html'


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('folder');parser.add_argument('--from-xdmf',action='store_true',help='Convert older saved fields using h5py')
    args=parser.parse_args()
    if args.from_xdmf:export_xdmf_phase(args.folder)
    print(build(args.folder))
