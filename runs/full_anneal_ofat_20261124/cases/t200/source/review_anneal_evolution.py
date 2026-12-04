"""Review a completed coupled anneal against the independent nonlinear reference."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def review(folder,reference,output):
    p=Path(folder);out=Path(output)
    if out.exists():raise ValueError('Choose a new review directory')
    summary=json.loads((p/'summary.json').read_text());cfg=json.loads((p/'config.json').read_text());g=json.loads((p/'geometry.json').read_text())
    if not summary['completed']:raise ValueError('Anneal is incomplete')
    e=np.genfromtxt(p/'energy_history.csv',delimiter=',',names=True)
    defect=np.diff(e['acceptance_potential_J'])+e['step_plastic_dissipation_J'][1:]
    if np.any(defect>1e-12*abs(e['acceptance_potential_J'][:-1])):raise ValueError('Energy acceptance failed')
    if max(abs(e['relative_mass_drift']))>1e-10:raise ValueError('Mass failed')
    a=np.genfromtxt(p/'phase_contour_history.csv',delimiter=',',names=True);times=np.unique(a['time_s']);frames=[a[a['time_s']==t] for t in times]
    if times[-1]!=summary['final_time_s'] or not np.all(np.isfinite(a['z_phase_nm'])):raise ValueError('Missing final contour')
    center=np.array([f['change_from_initial_nm'][0] for f in frames]);peak=np.array([f['r_nm'][np.argmax(f['z_phase_nm'])] for f in frames]);minimum=int(np.argmin(center))
    recover=np.flatnonzero((np.arange(len(times))>minimum)&(center>=0))
    central=np.flatnonzero((np.arange(len(times))>minimum)&(peak<=5.))
    with np.load(Path(reference)/'profiles.npz') as ref:
        rt=ref['time_s'];rr=ref['r_nm'];rh=ref['z_phase_nm']
    refcfg=json.loads((Path(reference)/'source_config.json').read_text())
    for key in ['temperature_C','recess_nm','diffusivity_factor','wall_energy_J_m2','reference_C']:
        if cfg[key]!=refcfg[key]:raise ValueError('Reference input mismatch: '+key)
    if times[-1]>rt[-1]:raise ValueError('Reference is too short')
    reference_final=np.array([np.interp(times[-1],rt,rh[:,i]) for i in range(len(rr))])
    phase_on_ref=np.interp(rr,frames[-1]['r_nm'],frames[-1]['z_phase_nm'])
    report=dict(source=str(p.resolve()),duration_s=float(times[-1]),accepted_steps=summary['accepted_steps'],rejected_steps=summary['rejected_steps'],elapsed_s=summary['elapsed_s'],max_mass_drift=float(max(abs(e['relative_mass_drift']))),energy_check_passed=True,phi_range=[float(min(e['phi_min'])),float(max(e['phi_max']))],
                sampled_center_minimum_time_s=float(times[minimum]),minimum_center_change_nm=float(center[minimum]),
                sampled_thermal_height_recovery_time_s=float(times[recover[0]]) if len(recover) else None,
                sampled_peak_within_central_5nm_time_s=float(times[central[0]]) if len(central) else None,
                final_center_change_nm=float(center[-1]),final_center_global_z_nm=float(frames[-1]['z_phase_nm'][0]+g['base_thickness_nm']),
                final_center_above_original_top_nm=float(frames[-1]['z_phase_nm'][0]-(g['pad_height_nm']-g['recess_nm'])),final_peak_radius_nm=float(peak[-1]),
                final_contour_rms_vs_nonlinear_reference_nm=float(np.sqrt(np.mean((phase_on_ref-reference_final)**2))),
                scope='Isothermal isolated free pad with effective Ta/TaN wall energy. No opposing pad/contact, no thermal ramp or creep. Event times are sampled-output estimates. Numerical success is not experimental validation; mesh/time and material uncertainty remain.')
    fig,axes=plt.subplots(2,2,figsize=(12,8),layout='constrained')
    axes[0,0].plot(times,center,label='Coupled FEA + phase field');axes[0,0].plot(rt,rh[:,0]-rh[0,0],'--',label='Nonlinear capillary reference')
    axes[0,0].axhline(0,color='0.5',ls=':');axes[0,0].set(xlabel='Time (s)',ylabel='Center change since thermal initialization (nm)',title='Does the center rise again?')
    for target in [0,300,1000,3000,times[-1]]:
        if target>times[-1]:continue
        i=int(np.argmin(abs(times-target)));f=frames[i];axes[0,1].plot(f['r_nm'],f['z_phase_nm']+g['base_thickness_nm'],label=f'{times[i]:.0f} s')
    axes[0,1].set(xlabel='Radius (nm)',ylabel='Global phase-contour height (nm)',title='Free surface; no bond closure calculation')
    axes[1,0].plot(times,peak,label='Radius of global maximum');axes[1,0].set(xlabel='Time (s)',ylabel='Radius (nm)',title='Ridge migration toward the axis')
    axes[1,1].plot(e['time_s'],(e['total_benchmark_energy_J']-e['total_benchmark_energy_J'][0])*1e15,label='Stored energy change')
    axes[1,1].plot(e['time_s'],e['cumulative_plastic_dissipation_J']*1e15,label='Cumulative plastic dissipation')
    axes[1,1].set(xlabel='Time (s)',ylabel='Energy (fJ)',title='Energy diagnostics')
    for ax in axes.flat:ax.grid(alpha=.2);ax.legend(fontsize=8)
    out.mkdir(parents=True);fig.savefig(out/'anneal_evolution.png',dpi=180);plt.close(fig)
    (out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    np.savetxt(out/'center_history.csv',np.column_stack([times,center,peak]),delimiter=',',header='time_s,center_change_since_thermal_nm,peak_radius_nm',comments='')
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('folder');p.add_argument('--reference',required=True);p.add_argument('--output',required=True);a=p.parse_args();review(a.folder,a.reference,a.output)
