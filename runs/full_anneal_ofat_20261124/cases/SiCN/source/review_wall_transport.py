"""Compare matched saved wall-energy controls, including surface and center histories."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def review(paths,output):
    out=Path(output)
    if out.exists():raise ValueError('Choose a new output directory')
    if len(paths)<2:raise ValueError('At least two wall-energy controls required')
    cases=[];reference=None;initial_reference=None;times_reference=None
    for path in paths:
        p=Path(path);config=json.loads((p/'config.json').read_text());summary=json.loads((p/'summary.json').read_text())
        coupling=json.loads((p/'coupling.json').read_text());geometry=json.loads((p/'geometry.json').read_text())
        if not summary['completed']:raise ValueError('Incomplete run')
        match={k:v for k,v in config.items() if k!='wall_energy_J_m2'}
        signature=(match,coupling,geometry)
        if reference is None:reference=signature
        elif signature!=reference:raise ValueError('Controls must differ only in wall energy')
        a=np.genfromtxt(p/'phase_contour_history.csv',delimiter=',',names=True)
        initial=a[a['time_s']==0];b=a[a['time_s']==summary['final_time_s']]
        if not len(b) or not np.all(np.isfinite(a['z_phase_nm'])):raise ValueError('Missing or nonfinite surface')
        if initial_reference is None:initial_reference=initial
        else:
            np.testing.assert_array_equal(initial['r_nm'],initial_reference['r_nm'])
            np.testing.assert_allclose(initial['z_phase_nm'],initial_reference['z_phase_nm'],rtol=0,atol=1e-7)
        e=np.genfromtxt(p/'energy_history.csv',delimiter=',',names=True)
        if times_reference is None:times_reference=e['time_s']
        else:np.testing.assert_allclose(e['time_s'],times_reference,rtol=0,atol=1e-12)
        defect=np.diff(e['acceptance_potential_J'])
        if coupling['driving_mode']=='two-way':defect+=e['step_plastic_dissipation_J'][1:]
        if np.any(defect>1e-12*abs(e['acceptance_potential_J'][:-1])):raise ValueError('Driving energy check failed')
        if max(abs(e['relative_mass_drift']))>1e-10:raise ValueError('Mass balance failed')
        cases.append((p,config,summary,geometry,a,b))
    fig,axes=plt.subplots(1,3,figsize=(15,4.5),constrained_layout=True);records=[]
    for p,config,summary,geometry,a,b in cases:
        difference=config['wall_energy_J_m2'];angle=float(np.degrees(np.arccos(difference/1.7)));base=geometry['base_thickness_nm']
        nominal=base+geometry['pad_height_nm']-geometry['recess_nm']
        label=f'Δγ = {difference:+.3f} J/m² ({angle:.1f}° target)'
        axes[0].plot(b['r_nm'],base+b['z_phase_nm'],label=label)
        axes[1].plot(b['r_nm'],b['change_from_initial_nm'],label=label)
        times=np.unique(a['time_s']);center=[a[a['time_s']==t]['change_from_initial_nm'][0] for t in times]
        axes[2].plot(times,center,label=label)
        records.append(dict(case=str(p),duration_s=summary['final_time_s'],wall_difference_J_m2=difference,equivalent_Young_angle_deg=angle,center_change_nm=float(b['change_from_initial_nm'][0]),center_above_nominal_nm=float(base+b['z_phase_nm'][0]-nominal),edge_change_nm=float(b['change_from_initial_nm'][-1]),maximum_phase_rise_nm=float(max(b['change_from_initial_nm'])),peak_radius_nm=float(b['r_nm'][np.argmax(b['z_phase_nm'])]),peak_above_center_nm=float(max(b['z_phase_nm'])-b['z_phase_nm'][0]),max_mass_drift=summary['max_absolute_mass_drift'],rejected_steps=summary['rejected_steps'],driving_energy_check_passed=True))
    axes[0].plot(initial_reference['r_nm'],base+initial_reference['z_phase_nm'],'k:',label='Thermal initialization')
    axes[0].set(title=f"Phase contours at {summary['final_time_s']:g} s",ylabel='Global z (nm)',xlabel='Radius (nm)')
    axes[1].set(title='Change since thermal initialization',ylabel='Change (nm)',xlabel='Radius (nm)')
    axes[2].set(title='Center evolution',ylabel='Center change (nm)',xlabel='Time (s)')
    for ax in axes[1:]:ax.axhline(0,color='0.5',ls=':')
    for ax in axes:ax.grid(alpha=.2);ax.legend(fontsize=7)
    fig.suptitle('Wall-energy controls — model sensitivity, not material validation')
    out.mkdir(parents=True);fig.savefig(out/'wall_controls.png',dpi=180);plt.close(fig)
    (out/'comparison.json').write_text(json.dumps(records,indent=2)+'\n');print(json.dumps(records,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('runs',nargs='*');parser.add_argument('--output',default='runs/wall_transport_review')
    args=parser.parse_args();review(args.runs or ['runs/center_fixed_coupled','runs/wall_audit_neutral_crossed','runs/wall_audit_positive_crossed'],args.output)
