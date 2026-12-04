"""Compare a corrected baseline and duration extension using saved phase contours."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def review(baseline,extension,output):
    paths=[Path(baseline),Path(extension)];out=Path(output)
    if out.exists():raise ValueError('Choose a new review directory')
    configs=[json.loads((p/'config.json').read_text()) for p in paths]
    for c in configs:
        for key in ('duration_s','save_interval_s'):c.pop(key,None)
    if configs[0]!=configs[1]:raise ValueError('Model settings differ beyond duration/output cadence')
    coupling=[json.loads((p/'coupling.json').read_text()) for p in paths]
    if coupling[0]!=coupling[1]:raise ValueError('Coupling or mesh differs')
    profiles=[];metrics=[]
    for p in paths:
        summary=json.loads((p/'summary.json').read_text())
        if not summary['completed']:raise ValueError('Incomplete run')
        a=np.genfromtxt(p/'phase_contour_history.csv',delimiter=',',names=True);profiles.append(a)
        e=np.genfromtxt(p/'energy_history.csv',delimiter=',',names=True)
        defect=np.diff(e['acceptance_potential_J'])+e['step_plastic_dissipation_J'][1:]
        if np.any(defect>1e-12*abs(e['acceptance_potential_J'][:-1])):raise ValueError('Energy acceptance failure')
        if max(abs(e['relative_mass_drift']))>1e-10:raise ValueError('Mass failure')
        b=a[a['time_s']==summary['final_time_s']]
        if not len(b) or not np.all(np.isfinite(b['z_phase_nm'])):raise ValueError('Missing final contour')
        g=json.loads((p/'geometry.json').read_text());base=g['base_thickness_nm'];nominal=base+g['pad_height_nm']-g['recess_nm']
        metrics.append(dict(path=str(p),time_s=summary['final_time_s'],center_global_z_nm=float(base+b['z_phase_nm'][0]),center_above_nominal_nm=float(base+b['z_phase_nm'][0]-nominal),center_change_since_thermal_nm=float(b['change_from_initial_nm'][0]),peak_radius_nm=float(b['r_nm'][np.argmax(b['z_phase_nm'])]),peak_global_z_nm=float(base+max(b['z_phase_nm'])),edge_change_nm=float(b['change_from_initial_nm'][-1]),max_mass_drift=float(max(abs(e['relative_mass_drift']))),energy_check_passed=True,rejected_steps=summary['rejected_steps'],elapsed_s=summary['elapsed_s']))
    initial=[a[a['time_s']==0] for a in profiles]
    np.testing.assert_array_equal(initial[0]['r_nm'],initial[1]['r_nm'])
    np.testing.assert_allclose(initial[0]['z_phase_nm'],initial[1]['z_phase_nm'],atol=1e-7,rtol=0)
    # Check repeatability at every exactly shared saved time, without interpolation.
    common=np.intersect1d(np.unique(profiles[0]['time_s']),np.unique(profiles[1]['time_s']))
    overlap=max(float(np.max(abs(profiles[0][profiles[0]['time_s']==t]['z_phase_nm']-profiles[1][profiles[1]['time_s']==t]['z_phase_nm']))) for t in common)
    fig,axes=plt.subplots(1,2,figsize=(11,4.5),layout='constrained')
    axes[0].plot(initial[0]['r_nm'],initial[0]['z_phase_nm']+base,'k:',label='Thermal initialization')
    for a,m in zip(profiles,metrics):
        b=a[a['time_s']==m['time_s']];axes[0].plot(b['r_nm'],base+b['z_phase_nm'],label=f"{m['time_s']:g} s")
    axes[0].axhline(nominal,color='0.5',ls='--',label='Original recessed top')
    a=profiles[-1];times=np.unique(a['time_s']);center=[a[a['time_s']==t]['change_from_initial_nm'][0] for t in times]
    axes[1].plot(times,center);axes[1].axhline(0,color='0.5',ls=':')
    axes[0].set(xlabel='Radius (nm)',ylabel='Global phase-contour z (nm)',title='Duration extension');axes[0].legend()
    axes[1].set(xlabel='Isothermal phase evolution (s)',ylabel='Center change since thermal initialization (nm)',title='Center rise is not monotonic')
    for ax in axes:ax.grid(alpha=.2)
    out.mkdir(parents=True);fig.savefig(out/'duration_extension.png',dpi=180);plt.close(fig)
    report=dict(cases=metrics,shared_saved_times=len(common),maximum_shared_contour_difference_nm=overlap,scope='Numerical checks and duration sensitivity; not experimental validation, contact closure, or full spatial convergence.')
    (out/'comparison.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('baseline');p.add_argument('extension');p.add_argument('--output',required=True);a=p.parse_args();review(a.baseline,a.extension,a.output)
