"""Mirrored phi=0.5 surface contours for the 2-material x 3-shape comparison.
No new mechanics or physical interpolation is performed by this visualization.
"""
import argparse,json,sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from run_study import summarize
OLD=ROOT/'runs/full_anneal_combined_20261124/cases'
NEW=ROOT/'runs/polyimide_shapes_20261204/cases'
OUT=ROOT/'reports/profile_contours_20261204'
CASES=[('SiO2','Concave dishing',OLD/'dished'),('SiO2','Flat',OLD/'baseline'),('SiO2','Protrusion',OLD/'protruded'),('PolyimideA','Concave dishing',NEW/'PolyimideA_dished'),('PolyimideA','Flat',OLD/'PolyimideA'),('PolyimideA','Protrusion',NEW/'PolyimideA_protruded')]

def collect():
    result=[]
    for material,shape,path in CASES:
        item=dict(material=material,shape=shape,case=path.name,available=False)
        if (path/'status.json').exists() and json.loads((path/'status.json').read_text())['status']=='completed':
            metrics=summarize(path,path.name)
            cfg=json.loads((path/'config.json').read_text());g=json.loads((path/'geometry.json').read_text())
            assert cfg['temperature_C']==250 and cfg['dielectric']==material and cfg['recess_nm']==3.5
            a=np.genfromtxt(path/'phase_contour_history.csv',delimiter=',',names=True);times=np.unique(a['time_s']);frames=[]
            for t in times:
                s=a[a['time_s']==t];assert np.all(np.isfinite(s['z_phase_nm']))
                r=s['r_nm'];x=np.r_[-r[:0:-1],r];z=s['z_phase_nm']+g['base_thickness_nm']
                frames.append(dict(t=float(t),z=np.r_[z[:0:-1],z].tolist()))
            cold=1000-cfg['recess_nm']+cfg['center_offset_nm']*(1-(x/250)**2)
            item.update(available=True,x=x.tolist(),cold=cold.tolist(),frames=frames,metrics=metrics,offset=cfg['center_offset_nm'])
        result.append(item)
    return result

def figures(cases):
    OUT.mkdir(parents=True,exist_ok=True)
    colors=['#172f4a','#5b7abc','#008a96','#6aa348','#d09328','#bb443b']
    for material in ['SiO2','PolyimideA']:
        fig,axs=plt.subplots(1,3,figsize=(15,5.5),sharex=True,sharey=True)
        for ax,c in zip(axs,[c for c in cases if c['material']==material]):
            ax.set_title(c['shape']);ax.set(xlim=(-280,280),ylim=(955,1055),xlabel='Signed reference radial coordinate (nm)')
            ax.axhline(1000,color='#7b8794',ls=':',lw=1);ax.axvline(0,color='#bcc5cc',lw=.6)
            ax.fill_between([-280,-250],955,1000,color='#d3e2f3');ax.fill_between([250,280],955,1000,color='#d3e2f3')
            if not c['available']:
                ax.text(0,1005,'Simulation pending',ha='center',fontsize=13);continue
            x=np.array(c['x']);ax.fill_between(x,955,c['frames'][-1]['z'],color='#d47737',alpha=.12)
            ax.plot(x,c['cold'],color='#333',ls='--',lw=1.2,label='Before heating')
            times=np.array([f['t'] for f in c['frames']])
            for t,color in zip([0,100,500,1000,3000,7000],colors):
                frame=c['frames'][int(np.argmin(abs(times-t)))];label='Thermal start (0 s)' if t==0 else f'{frame["t"]:.0f} s'
                ax.plot(x,frame['z'],color=color,lw=1.6,label=label)
            ax.legend(fontsize=8,loc='upper right');ax.grid(alpha=.12)
        axs[0].set_ylabel('Phase surface contour: global z (nm)')
        fig.suptitle(f'{material} / Cu — 250°C isothermal anneal, fixed rim recess 3.5 nm',fontsize=16)
        fig.text(.5,.025,'Mirrored axisymmetric φ = 0.5 contours; vertical scale exaggerated. Dotted z = 1000 nm is the original dielectric plane.\nBlue side regions are reference context, not deformed dielectric or a resolved liner. No contact or creep.',ha='center',fontsize=10)
        fig.tight_layout(rect=(0,.09,1,.93));fig.savefig(OUT/f'{material}_contours.png',dpi=190);fig.savefig(OUT/f'{material}_contours.pdf');plt.close(fig)

def html(cases):
    template='''<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1"><title>Cu anneal cross-sections</title>
<style>body{font:16px system-ui;background:#f3f6fa;color:#17324a;margin:25px auto;max-width:1450px;padding:0 20px}h1{margin-bottom:8px}p{line-height:1.5}.controls{position:sticky;top:0;background:#f3f6fa;padding:14px 0;z-index:2;display:flex;gap:15px;align-items:center;flex-wrap:wrap}button,select{font:inherit;padding:8px}input{flex:1;min-width:180px}.grid{display:grid;grid-template-columns:repeat(3,minmax(0,1fr));gap:15px}article{background:white;border-radius:10px;padding:12px}svg{width:100%}h2{font-size:20px}small{display:block;color:#526779;line-height:1.5}@media(max-width:950px){.grid{grid-template-columns:1fr}}</style>
<h1>Cu profile evolution during thermal annealing</h1><p>250°C · SiO₂ and Polyimide A · Concave dishing, flat and protruded initial surfaces · 7,000 s hold</p>
<div class="controls"><button id="play">Play</button><input id="time" aria-label="Anneal time" type="range" min="0" max="7000" step="10" value="0"><strong id="clock"></strong><label>View <select id="zoom"><option value="surface">Surface detail</option><option value="full">Full Cu pad</option></select></label></div>
<p>Orange: current Cu region inferred below the surface contour. Dark blue: thermally initialized surface. Gray dashed: initial profile before heating. Dotted line: original dielectric top at z = 1000 nm.</p>
<div id="grid" class="grid"></div><p><strong>Interpretation:</strong> Shapes are prescribed before heating with the same 3.5 nm rim recess and center offsets −3.5 / 0 / +3.5 nm. Thermal deformation can lift even an initially dished surface above the original dielectric plane. Shape cases have different initial Cu volumes.</p>
<small>The display mirrors axisymmetric φ = 0.5 contours about r = 0; negative coordinates represent the other half of the pad, not negative physical radius. Intermediate playback times linearly interpolate saved contours for display only. Vertical magnification is intentional; full-pad view uses equal horizontal/vertical scales. Dielectric context is undeformed and no finite-thickness Ta/TaN liner is drawn. These are reference-radius/vertical-shift profiles, not fully pushed-forward mechanical contact surfaces. No opposing pad, contact, creep, polymer curing or array erosion is modeled. No image-derived quantitative geometry was used. All displayed data is embedded for offline sharing.</small>
<script id="data" type="application/json">DATA</script><script>
const cases=JSON.parse(document.getElementById('data').textContent),slider=document.getElementById('time'),grid=document.getElementById('grid');
let timer=null;
function surface(c,t){const a=c.frames;let j=a.findIndex(f=>f.t>=t);if(j<=0)return a[j<0?a.length-1:0].z;const f=(t-a[j-1].t)/(a[j].t-a[j-1].t);return a[j].z.map((v,i)=>a[j-1].z[i]*(1-f)+v*f)}
function render(){const t=+slider.value,full=document.getElementById('zoom').value==='full';document.getElementById('clock').textContent=t+' s';
 const lo=full?500:955,hi=1055,W=520,H=full?(70+450/560*555):340,L=55,R=15,T=25,B=45,pw=W-L-R,ph=H-T-B;
 const x=r=>L+(r+280)/560*pw,y=z=>T+(hi-z)/(hi-lo)*ph;
 grid.innerHTML=cases.map(c=>{if(!c.available)return `<article><h2>${c.material} · ${c.shape}</h2><p>Simulation pending — no synthetic results shown.</p></article>`;
 const z=surface(c,t),path=vals=>c.x.map((r,i)=>(i?'L':'M')+x(r)+','+y(vals[i])).join(' '),line=path(z),fill=line+` L${x(250)},${y(lo)} L${x(-250)},${y(lo)} Z`;
 const ticks=[lo,(lo+hi)/2,hi].map(v=>`<text x="4" y="${y(v)+4}" font-size="12">${v}</text>`).join('');
 return `<article><h2>${c.material} · ${c.shape}</h2><svg viewBox="0 0 ${W} ${H}" role="img" aria-label="${c.material} ${c.shape} profile at ${t} seconds"><defs><clipPath id="clip${c.case}"><rect x="${L}" y="${T}" width="${pw}" height="${ph}"/></clipPath></defs><g clip-path="url(#clip${c.case})"><rect x="${x(-280)}" y="${y(1000)}" width="${x(-250)-x(-280)}" height="${y(lo)-y(1000)}" fill="#d3e2f3"/><rect x="${x(250)}" y="${y(1000)}" width="${x(280)-x(250)}" height="${y(lo)-y(1000)}" fill="#d3e2f3"/><path d="${fill}" fill="#d87832" opacity=".7"/><path d="${path(c.cold)}" fill="none" stroke="#666" stroke-dasharray="5 4"/><path d="${path(c.frames[0].z)}" fill="none" stroke="#17324a" stroke-width="1.6"/><path d="${line}" fill="none" stroke="#a64816" stroke-width="2"/><path d="M${L},${y(1000)}H${W-R}" stroke="#728295" stroke-dasharray="2 4"/></g>${ticks}<path d="M${L},${T}V${H-B}H${W-R}" fill="none" stroke="#8293a0"/>${[-250,0,250].map(r=>`<text text-anchor="middle" x="${x(r)}" y="${H-B+18}" font-size="12">${r}</text>`).join('')}<text x="${W/2}" y="${H-6}" text-anchor="middle" font-size="12">Signed reference radial coordinate (nm)</text><text x="${L}" y="15" font-size="12">Global z (nm)</text></svg><small>Center: ${z[(z.length-1)/2].toFixed(2)} nm · ${t===0?'Thermally initialized state':'Saved contours interpolated for display'}</small></article>`}).join('')}
slider.addEventListener('input',render);document.getElementById('zoom').addEventListener('change',render);
document.getElementById('play').onclick=()=>{if(timer){clearInterval(timer);timer=null;document.getElementById('play').textContent='Play';return}if(+slider.value>=7000)slider.value=0;document.getElementById('play').textContent='Pause';timer=setInterval(()=>{slider.value=Math.min(7000,+slider.value+50);render();if(+slider.value>=7000){clearInterval(timer);timer=null;document.getElementById('play').textContent='Play'}},100)};render();
</script></html>'''
    target=ROOT/'share/cu_profile_contours.html';target.write_text(template.replace('DATA',json.dumps(cases,separators=(',',':'))));return target

def deck(cases):
    if not all(c['available'] for c in cases):return
    sys.path.insert(0,'/tmp/hybrid_presentation_deps')
    from pptx import Presentation
    from pptx.util import Inches,Pt
    src=ROOT/'reports/hybrid_bonding_20261126/Hybrid_Bonding_Research_Results.pptx'
    prs=Presentation(src)
    for material in ['SiO2','PolyimideA']:
        s=prs.slides.add_slide(prs.slide_layouts[6]);b=s.shapes.add_textbox(Inches(.5), Inches(.3), Inches(12.3), Inches(.7));p=b.text_frame.paragraphs[0];p.text=f'{material}: three starting Cu profiles through anneal';p.font.size=Pt(28)
        s.shapes.add_picture(str(OUT/f'{material}_contours.png'), Inches(.45), Inches(1.3), width=Inches(12.4))
        s.notes_slide.notes_text_frame.text='Source: reports/profile_contours_20261204/profile_contours.json and original per-case phase_contour_history.csv. 250 C, 7000 s, 3.5 nm rim recess, initial ±3.5 nm center offsets. Fixed-rim shape changes initial Cu volume; no creep or contact. Reference-radius contours, not full deformed contact geometry.'
    prs.save(OUT/'Hybrid_Bonding_Results_with_Contours.pptx')

def main():
    cases=collect();figures(cases);target=html(cases)
    (OUT/'profile_contours.json').write_text(json.dumps(cases,separators=(',',':')))
    deck(cases)
    print(f'{sum(c["available"] for c in cases)}/6 completed cases; {target}')
if __name__=='__main__':main()
