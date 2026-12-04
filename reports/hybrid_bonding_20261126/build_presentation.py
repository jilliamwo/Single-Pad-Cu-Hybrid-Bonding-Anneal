from pathlib import Path
import sys,json,html,csv
sys.path.insert(0,'/tmp/hybrid_presentation_deps')
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pptx import Presentation
from pptx.util import Inches,Pt
from pptx.dml.color import RGBColor
ROOT=Path(__file__).resolve().parents[2];OUT=Path(__file__).parent;AS=OUT/'assets'
VIEW=ROOT/'runs/full_anneal_combined_20261124'
rows=json.loads((VIEW/'validated_analysis.json').read_text());by={r['case']:r for r in rows}
plt.rcParams.update({'font.size':13,'axes.spines.top':False,'axes.spines.right':False,'figure.facecolor':'white'})
# One local index for every completed animation.
items=[]
for r in rows:
 p=VIEW/'cases'/r['case'];assert (p/'evolution.html').exists()
 href='full_anneal_combined_20261124/cases/'+r['case']+'/evolution.html'
 items.append(f'<tr><td><a href="{href}">{html.escape(r["case"])}</a></td><td>{r["temperature_C"]:g}</td><td>{r["dielectric"]}</td><td>{r["recess_nm"]:g}</td><td>{r["center_offset_nm"]:g}</td><td>{r["center_phase_change_nm"]:.2f}</td></tr>')
(ROOT/'runs/evolutions.html').write_text('''<!doctype html><meta charset="utf-8"><title>Hybrid bonding — all evolutions</title><style>body{font:18px system-ui;max-width:1100px;margin:50px auto;color:#173044;background:#f5f7fa}table{border-collapse:collapse;width:100%;background:white}th,td{padding:13px;text-align:left;border-bottom:1px solid #ddd}a{color:#007c91}h1{font-size:36px}</style><h1>All 14 anneal evolutions</h1><p>Each case completed 7,000 s. Select a case, then use Play or the time slider. These are isothermal free-pad simulations, with no opposing-pad contact or creep.</p><p>Radius is measured from the axis (0 nm) to the Cu rim (250 nm). Center change is relative to each case’s thermally initialized surface, not its original unheated surface.</p><table><tr><th>Open animation</th><th>°C</th><th>Dielectric</th><th>Rim recess (nm)</th><th>Center offset (nm)</th><th>Final center change (nm)</th></tr>'''+''.join(items)+'</table><p>Keep the run directories in place: viewers and ParaView fields remain in their original case folders.</p>')
# Calibration figures, using actual exported comparison data.
a=np.genfromtxt(ROOT/'new/calibration_results/plasticity/baseline160/250_500nm_3.5_SiO2_surface.csv',delimiter=',',names=True)
fig,ax=plt.subplots(figsize=(11,4.3))
for k,label,c in [('ansys_uz_nm','ANSYS','#15324e'),('elastic_uz_nm','Native elastic','#cb7336'),('plastic_uz_nm','Native J2 plastic','#008e91')]:ax.plot(a['r_nm'],a[k],label=label,color=c,lw=2.5)
ax.set(xlabel='Reference radius (nm)',ylabel='Vertical displacement (nm)',title='250°C Cu/SiO₂ — refined calibration comparison');ax.legend();ax.grid(alpha=.2);fig.tight_layout();fig.savefig(AS/'calibration.png',dpi=180);plt.close(fig)
j=json.loads((ROOT/'new/calibration_results/plasticity/sweep/results.json').read_text())
names=['200_500nm_3.5.csv','250_500nm_3.5_SiO2.csv','300_500nm_3.5.csv','350_500nm_3.5.csv','250_500nm_3.5_SiCN.csv','250_500nm_3.5_BCB.csv','250_500nm_3.5_PolyimideA.csv','250_500nm_3.5_PolyimideB.csv','250_500nm_3.5_SiCOH.csv']
fig,ax=plt.subplots(figsize=(11,4.2));x=np.arange(len(names))
for dx,k,col in [(-.19,'elastic','#cb7336'),(.19,'plastic','#008e91')]:ax.bar(x+dx,[j['cases'][n]['predictions'][k]['surface_nm']['rmse'] for n in names],.38,label=k,color=col)
ax.set_xticks(x,['200°C','250°C','300°C','350°C','SiCN','BCB','PI A','PI B','SiCOH']);ax.set(ylabel='Surface RMSE vs ANSYS (nm)',title='Fixed-law comparison • 40 radial cells, 20 load increments');ax.legend();fig.tight_layout();fig.savefig(AS/'calibration_sweep.png',dpi=180);plt.close(fig)
# Readable slide figures separate evolution histories and final profiles.
groups={'temperature':['t200','baseline','t300','t350'],'dielectric':['baseline','SiCOH','SiCN','PolyimideA','PolyimideB','BCB','Diamond'],'shape':['baseline','dished','protruded'],'recess':['recess1','baseline','recess7']}
for group,names in groups.items():
 fig,axes=plt.subplots(1,2,figsize=(12,4.4))
 for name in names:
  a=np.genfromtxt(VIEW/'cases'/name/'phase_contour_history.csv',delimiter=',',names=True);c=a[np.isclose(a['r_nm'],0)];last=a[a['time_s']==7000]
  label=('250°C' if name=='baseline' else name.replace('t','')+'°C') if group=='temperature' else ('SiO₂' if name=='baseline' and group=='dielectric' else name)
  axes[0].plot(c['time_s'],c['change_from_initial_nm'],lw=2,label=label)
  axes[1].plot(last['r_nm'],last['z_phase_nm']+500,lw=2,label=label)
 axes[0].set(xlabel='Anneal hold time (s)',ylabel='Center change from thermal start (nm)');axes[1].set(xlabel='Reference radius (nm)',ylabel='Final phase contour: global z (nm)')
 for ax in axes:ax.grid(alpha=.2);ax.legend(fontsize=10)
 fig.tight_layout();fig.savefig(AS/(group+'.png'),dpi=180);plt.close(fig)
# Slide system.
prs=Presentation();prs.slide_width=Inches(13.333);prs.slide_height=Inches(7.5)
NAVY='15324E';TEAL='008E91';GRAY='526779';WHITE='FFFFFF'
def box(sl,x,y,w,h,text,size=22,color=NAVY,bold=False):
 sh=sl.shapes.add_textbox(Inches(x),Inches(y),Inches(w),Inches(h));tf=sh.text_frame;tf.word_wrap=True
 for i,line in enumerate(text.split('\n')):
  p=tf.paragraphs[0] if i==0 else tf.add_paragraph();p.text=line;p.font.size=Pt(size);p.font.bold=bold;p.font.color.rgb=RGBColor.from_string(color);p.space_after=Pt(12)
 return sh
sources=[]
def slide(title,subtitle='',source=''):
 sl=prs.slides.add_slide(prs.slide_layouts[6]);sl.background.fill.solid();sl.background.fill.fore_color.rgb=RGBColor.from_string('F6F8FB')
 box(sl,.55,.3,12.2,.65,title,29,bold=True)
 if subtitle:box(sl,.58,1.05,12.1,.62,subtitle,16,GRAY)
 box(sl,.6,7.07,11.8,.25,'HYBRID BONDING  |  Research update · 26 Nov 2026',10,GRAY)
 box(sl,12.35,7.02,.5,.3,str(len(prs.slides)),11,GRAY)
 if source:sl.notes_slide.notes_text_frame.text='Evidence / provenance:\n'+source;sources.append((len(prs.slides),source))
 return sl
def bullets(title,lines,subtitle='',source=''):
 sl=slide(title,subtitle,source)
 box(sl,.75,1.9,11.8,4.9,'\n'.join('• '+s for s in lines),23)
 return sl
def pic(title,path,caption,source):
 sl=slide(title,'',source);sl.shapes.add_picture(str(path),Inches(.65),Inches(1.45),width=Inches(12.0),height=Inches(4.4));box(sl,.75,6.05,11.8,.85,caption,18,GRAY);return sl
def table(title,headers,data,subtitle='',source=''):
 sl=slide(title,subtitle,source);shape=sl.shapes.add_table(len(data)+1,len(headers), Inches(.65), Inches(1.85), Inches(12), Inches(min(4.85,.43*(len(data)+1))));t=shape.table
 for i,row in enumerate([headers]+data):
  for k,val in enumerate(row):
   cell=t.cell(i,k);cell.text=str(val);cell.fill.solid();cell.fill.fore_color.rgb=RGBColor.from_string(NAVY if i==0 else ('FFFFFF' if i%2 else 'E8EFF4'))
   for p in cell.text_frame.paragraphs:p.font.size=Pt(15);p.font.color.rgb=RGBColor.from_string(WHITE if i==0 else NAVY)
 return sl
sl=slide('Hybrid bonding multiphysics','ANSYS replacement • calibration • full-anneal parameter studies', 'MODEL_STATUS.md; runs/full_anneal_combined_20261124/validated_analysis.json')
box(sl,.75,2.2,11.8,1.5,'14 completed scenarios\n7,000 s isothermal anneals',36,TEAL,True)
box(sl,.75,4.45,11.8,1.6,'Axisymmetric Cu deformation and surface evolution\nTwo-way FEA / phase-field coupling with evolving J2 plasticity\nResearch prototype: free pad, before opposing-pad contact',23)
bullets('What we have achieved', ['Native FEniCSx mechanics replaces the essential ANSYS field-generation step.','Cu plasticity substantially reduces the baseline ANSYS displacement mismatch.','Two-way coupling now advances surface morphology and mechanical equilibrium together.','All 14 full-anneal cases completed; saved mass and driving-energy checks pass.','Creep, opposing-pad contact and bond closure are not included in these results.'],source='MODEL_STATUS.md; new/calibration_results/plasticity/REPORT.md')
table('Capability status — implemented versus planned',['Component','Current status','Important boundary'],[['Axisymmetric FEA','Implemented','Quasi-static; small strain'],['Cu J2 plasticity','Implemented + evolving history','Rate-independent, spatial history'],['Phase-field surface evolution','Implemented','Prescribed isothermal temperature'],['Two-way coupling','Implemented prototype','Energy-derived geometry feedback'],['7000 s sweeps','14 cases completed','One factor at a time'],['Creep / viscoelasticity','Not implemented','Material-law data needed'],['Opposing-pad contact / bonding','Not implemented','No closure or bond-strength claims']],source='new/thermoelastic_solver.py; new/plasticity.py; run_variational_demo.py')
bullets('Geometry, constraints and reference states',['Cu radius 250 nm; dielectric outer radius 500 nm. Base thickness 500 nm.','Nominal Cu height 500 nm; baseline 3.5 nm recess → initial top z = 996.5 nm.','Axis: ur = 0. Bottom: ur = uz = 0. Outer side: ur = 0. Free top before contact.','Uniform anneal temperature; 22°C stress-free reference remains an assumption.','Ta/TaN liner represented by effective wall energy only, not a separate mechanical domain.'],source='new/thermoelastic_solver.py; FULL_ANNEAL_SWEEP.md')
bullets('From ANSYS export to an integrated Python model',['Previous workflow: ANSYS thermal/structural output → imported fields → phase evolution.','Native replacement: geometry + materials + boundary conditions → displacement, stress and stored energy.','Axisymmetric equilibrium: ∇·σ = 0, with hoop strain εθθ = ur/r.','Constitutive split: σ = C:(ε − εthermal − εplastic). Axisymmetric integration uses 2πr.','Current anneals prescribe temperature; they do not reproduce the ANSYS transient heat/inertia history.'],source='new/thermoelastic_solver.py; new/static_coupling.py; new/calibration_results/plasticity/REPORT.md')
pic('Calibration: plasticity closes much of the baseline gap',AS/'calibration.png','Refined 250°C SiO₂ comparison: surface RMSE 0.535 → 0.0467 nm (≈91% reduction). Center: ANSYS 2.821 nm; native J2 2.753 nm.', 'new/calibration_results/plasticity/baseline160/250_500nm_3.5_SiO2_surface.csv; new/calibration_results/plasticity/REPORT.md. Historical refined mesh, not the coarse production sweep mesh.')
pic('Calibration across temperature and dielectric',AS/'calibration_sweep.png','Plasticity helps strongly for SiO₂ and SiCN, but does not improve every material. Surface agreement alone does not validate stresses or the assigned material law.','new/calibration_results/plasticity/sweep/results.json. Diamond export excluded here: suspect 1050 Pa modulus; older 250°C export has different boundary-condition hypothesis.')
bullets('What calibration establishes — and what it does not',['Cu law: initial yield 172.3 MPa; uniaxial tangent 517 MPa from the supplied material sheet.','Analytical material-point, unloading, elastic-limit and yield-consistency checks passed.','Remaining ANSYS differences include thermal reference/history, constitutive assignment, mesh and field-recovery conventions.','Historical Polyimide exports used different Cu elastic constants. New sweeps deliberately hold Cu fixed.','Historical diamond export implied 1050 Pa; the new diamond scenario uses 1050 GPa and is not calibrated against that export.'],source='new/calibration_results/plasticity/REPORT.md; new/calibration_results/plasticity/verification.json; new/dielectric_materials.py')
bullets('Two-way coupling: mechanics enters the evolution law',['Conservative phase-column mass changes update the Cu reference-height graph.','The graph determines smooth Cu occupancy; FEA re-equilibrates and updates J2 trial history.','A variational mechanical contribution enters chemical potential through the geometry-transfer derivative.','Cahn–Hilliard form: ∂φ/∂t = ∇·(M∇μ), with μ from phase, wall and mechanical contributions.','Accept only steps satisfying mass and incremental energy/dissipation checks; commit histories afterward.'],source='run_variational_demo.py; new/regularized_plastic_force.py; new/VARIATIONAL_COUPLING.md; new/PHYSICAL_NORMALIZATION.md')
bullets('Surface physics and the earlier center depression',['Surface energy 1.7 J/m²; effective Ta/TaN wall-energy difference −0.651 J/m².','An early mesh-orientation artifact was isolated; symmetric crossed triangles removed the flat-control pit.','Later center depression persists as wall-driven redistribution under the chosen inputs.','Independent nonlinear radial capillary model reproduces dip → recovery → central dome.','For the 250°C baseline, the nonlinear reference differs by 0.171 nm profile RMS at 7000 s; both share uncertain physical inputs.'],source='new/CENTER_TRANSPORT_AUDIT.md; new/WALL_ENERGY_AUDIT.md; runs/full_anneal_review_20261123/summary.json; new/verification_results/nonlinear_radial.json')
pic('Full-anneal baseline: a transient dip, then a central dome',ROOT/'runs/full_anneal_review_20261123/anneal_evolution.png','250°C: center minimum ≈ −1.36 nm near 500 s; recovery near 1000 s; maximum near the axis by ≈3200 s. Times are sampled-output estimates.','runs/full_anneal_review_20261123; reference comparison uses the previous equivalent 7000 s baseline, not a new experiment.')
table('Study design: 14 one-factor scenarios',['Factor','Values','Held constant'],[['Temperature','200 / 250 / 300 / 350°C','SiO₂, flat, 3.5 nm recess'],['Dielectric','SiO₂, SiCOH, SiCN, PI A/B, BCB, diamond','250°C, flat, 3.5 nm recess'],['Initial shape','Flat / −3.5 nm dished / +3.5 nm protruded','250°C, SiO₂, fixed rim'],['Initial recess','1 / 3.5 / 7 nm','250°C, SiO₂, flat']],subtitle='Shared baseline counted once: 1 + 3 + 6 + 2 + 2 = 14. Not a full factorial study.',source='studies/full_anneal_ofat.json; studies/full_anneal_extension.json')
pic('Temperature changes the evolution timescale',AS/'temperature.png','200°C remains off-center at 7000 s; 250–350°C develop central maxima. Similar final rises at 300/350°C do not imply identical trajectories or thermal displacement.','runs/full_anneal_combined_20261124/validated_analysis.json; per-case phase_contour_history.csv')
table('Temperature: thermal response and subsequent rise',['T (°C)','Initial center uz (nm)','Anneal center change (nm)','Final global z (nm)','Peak radius (nm)'],[[f'{by[n]["temperature_C"]:g}',f'{by[n]["initial_center_thermomechanical_uz_nm"]:.2f}',f'{by[n]["center_phase_change_nm"]:.2f}',f'{by[n]["final_center_global_z_nm"]:.2f}',f'{by[n]["final_peak_radius_nm"]:.2f}'] for n in groups['temperature']],subtitle='Anneal change is relative to each thermally initialized phase contour. It is not pure thermal expansion.',source='runs/full_anneal_combined_20261124/validated_analysis.json')
pic('Dielectric sensitivity: initial constraints matter',AS/'dielectric.png','At 250°C, subsequent center rises cluster near 18.5–18.9 nm. Initial thermal deformation shifts the final absolute heights. This does not establish dielectric independence in real devices.','runs/full_anneal_combined_20261124/validated_analysis.json; constant-property material assumptions in research_metadata.json')
pic('Initial shape: fixed rim, different initial Cu volumes',AS/'shape.png','Parabolic ±3.5 nm center-to-rim offset is applied before thermal loading. Both shapes evolve to a central maximum; their volume difference must be considered when comparing final heights.','studies/full_anneal_ofat.json; new/initial_profile.py; per-case phase_contour_history.csv')
pic('Recess sensitivity: each surface starts flat',AS/'recess.png','Recess 1 / baseline / recess 7 = 1 / 3.5 / 7 nm below z = 1000 nm. Initial tops: 999 / 996.5 / 993 nm. Reference radius runs from the axis (0) to the Cu rim (250 nm).','studies/full_anneal_ofat.json; per-case initial_reference_profile.csv and phase_contour_history.csv')
bullets('Numerical checks and their limits',['All 14 cases reached 7000 s. Maximum reported mass drift across cases ≈3×10⁻¹⁴; no rejected steps.','Saved driving-energy plus applicable plastic-dissipation inequalities passed.','Production mesh retained: 30×66 crossed phase layout and small 8×8 mechanics controls, with surface/headroom allocation.','Baseline maximum-step sensitivity was checked at shorter times; full-duration/all-material mesh and time convergence is not established.','350°C completed and saved outputs before an MPI shutdown error. Saved-result validation and summary recovery passed; no anneal rerun was needed.'],source='runs/full_anneal_combined_20261124/validated_analysis.json; runs/full_anneal_extension_20261124/recovery_note.txt; runs/time_step_review_20261123')
bullets('Plasticity is included; creep is the next constitutive question',['Implemented: rate-independent J2 return mapping, isotropic hardening, elastic energy and plastic dissipation.','Plastic histories evolve during accepted coupled steps; local memory remains tied to spatial cells.','Not implemented: time-dependent Cu creep or dielectric viscoelasticity. Long hold duration alone does not activate creep.','Next: obtain temperature/stress-dependent law parameters, then verify material-point creep and stress relaxation.','Compare creep-on versus creep-off trajectories before treating long-hold predictions as device-accurate.'],source='new/plasticity.py; new/regularized_plastic_force.py; new/cohort_mechanics.py; MODEL_STATUS.md')
bullets('Contact and bond closure: a new physical milestone',['Current results describe a single free pad; no opposing pad, contact pressure or bonding kinetics is solved.','A phase contour above the original dielectric plane is not evidence of bond closure.','Specify opposing geometry, initial separation, loading and thermal schedule first.','Next formulation: nonpenetration/contact equilibrium with verified gap and force balance; then couple surface transport consistently.','Adhesion, interfacial diffusion and void closure require additional physics beyond simply detecting first contact.'],source='new/thermoelastic_solver.py explicitly rejects contact_state != pre; MODEL_STATUS.md. Listed steps are proposed work, not implemented results.')
sl=bullets('Where to view every evolution',['Open runs/evolutions.html for a single index of all 14 cases.','Select a case, then use Play or the time slider for saved phase-field evolution.','For ParaView, open the case’s phi.xdmf with its HDF5 file alongside it.','Mechanics initial/final XDMF exports show displacement, stress and stored-energy fields.','Browser links require the local run directories; this PowerPoint embeds static figures, not the full animations.'],source='runs/evolutions.html; runs/full_anneal_combined_20261124/cases/*/evolution.html')
sh=box(sl,.9,6.45,10,.4,'OPEN ALL 14 EVOLUTION VIEWERS',17,TEAL,True);sh.text_frame.paragraphs[0].runs[0].hyperlink.address=(ROOT/'runs/evolutions.html').as_uri()
bullets('Next research decisions',['Analyze temperature histories using a common diffusion-timescale normalization.','Separate initial thermal response, subsequent redistribution and initial-volume effects.','Test time-step sensitivity for selected extreme cases before quantitative ranking.','Resolve thermal-reference and wall/mobility uncertainty with external measurements where available.','Prioritize calibrated creep and specified opposing-pad contact after documenting the free-pad baseline.'],source='Proposed follow-up based on completed sweeps; no new creep/contact results claimed.')
table('Appendix: all completed 7000 s cases',['Case','T (°C)','Dielectric','Center change (nm)','Final global z (nm)'],[[r['case'],f'{r["temperature_C"]:g}',r['dielectric'],f'{r["center_phase_change_nm"]:.3f}',f'{r["final_center_global_z_nm"]:.3f}'] for r in rows[:7]],subtitle='Center change measured from each thermal start; part 1 of 2.',source='runs/full_anneal_combined_20261124/validated_analysis.json')
table('Appendix: all completed 7000 s cases',['Case','T (°C)','Dielectric','Center change (nm)','Final global z (nm)'],[[r['case'],f'{r["temperature_C"]:g}',r['dielectric'],f'{r["center_phase_change_nm"]:.3f}',f'{r["final_center_global_z_nm"]:.3f}'] for r in rows[7:]],subtitle='Center change measured from each thermal start; part 2 of 2.',source='runs/full_anneal_combined_20261124/validated_analysis.json')
bullets('Evidence and assumptions',['ANSYS comparisons: new/calibration_results/plasticity/REPORT.md and per-case CSV/JSON files.','Full-run metrics: runs/full_anneal_combined_20261124/validated_analysis.json.','Coupling: new/VARIATIONAL_COUPLING.md, PHYSICAL_NORMALIZATION.md and current driver source.','Diamond: Element Six CVD Diamond Handbook (2024); E 1050 GPa, ν 0.1, 300 K CTE 1.07×10⁻⁶/K held constant provisionally.','Speaker notes record slide-level sources. Numerical verification and ANSYS agreement are distinct from experimental physical validation.'],source='https://e6cvd.com/media/wysiwyg/pdf/Diamond_Handbook_2024.pdf; all local source paths above')
prs.save(OUT/'Hybrid_Bonding_Research_Results.pptx')
(OUT/'slide_sources.txt').write_text('\n\n'.join(f'Slide {i}\n{s}' for i,s in sources))
with (OUT/'all_case_metrics.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
print('Created',len(prs.slides),'slides;',len(rows),'evolution links')
