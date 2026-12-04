"""Compare matched saved two-way, fixed-force and phase-only driving controls."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def review(paths,output):
    out=Path(output)
    if out.exists() and any(out.iterdir()):raise ValueError('Choose a new review directory')
    cases={}
    for path in map(Path,paths):
        summary=json.loads((path/'summary.json').read_text())
        if not summary['completed']:raise ValueError('Incomplete case')
        mode=summary.get('driving_mode','two-way')
        if mode in cases:raise ValueError('Duplicate driving mode')
        config=json.loads((path/'config.json').read_text());config.setdefault('recess_nm',3.5);config.setdefault('energy_normalization','legacy_half_energy')
        coupling=json.loads((path/'coupling.json').read_text());coupling.pop('driving_mode',None);coupling.setdefault('surface_layers',0)
        history=np.genfromtxt(path/'energy_history.csv',delimiter=',',names=True)
        graph=np.genfromtxt(path/'geometry_history.csv',delimiter=',',names=True)
        visual=json.loads((path/'phase_playback.json').read_text())
        contour=np.genfromtxt(path/'phase_contour_history.csv',delimiter=',',names=True) if (path/'phase_contour_history.csv').exists() else None
        with np.load(path/'final_fields.npz') as f:phase=f['phase'].copy();coords=f['coordinates'].copy()
        cases[mode]=(path,summary,config,coupling,history,graph,visual,phase,coords,contour)
    if set(cases)!= {'two-way','frozen','none'}:raise ValueError('Supply all three driving modes')
    base=cases['two-way'];end=base[1]['final_time_s']
    final=lambda c:c[5][c[5]['time_s']==end]
    target=final(base)
    has_contours=all(c[9] is not None for c in cases.values())
    contour_metrics={}
    if has_contours:
        contour_fig,contour_axes=plt.subplots(1,2,figsize=(11,4.5))
        target_contour=base[9][base[9]['time_s']==end]
        if not len(target_contour):raise ValueError('Missing final contour')
    fig,axes=plt.subplots(1,2,figsize=(11,4.5));metrics={}
    labels={'two-way':'Evolving mechanical feedback','frozen':'Fixed initial mechanical force','none':'No mechanical phase force'}
    for mode,c in cases.items():
        if c[2]!=base[2] or c[3]!=base[3]:raise ValueError('Controls must have matching physical/numerical configuration')
        if c[1]['final_time_s']!=end:raise ValueError('Final times differ')
        np.testing.assert_allclose(c[6]['frames'][0]['phi'],base[6]['frames'][0]['phi'],rtol=0,atol=1e-10)
        np.testing.assert_array_equal(c[8],base[8])
        f=final(c);np.testing.assert_array_equal(f['r_nm'],target['r_nm'])
        delta=f['reference_graph_z_nm']-target['reference_graph_z_nm']
        acceptance_check=None
        if 'acceptance_potential_J' in c[4].dtype.names:
            energy=c[4]['acceptance_potential_J']
            defect=np.diff(energy)
            if mode=='two-way':defect=defect+c[4]['step_plastic_dissipation_J'][1:]
            tolerance=1e-12*np.maximum(abs(energy[:-1]),np.finfo(float).tiny)
            acceptance_check=bool(np.all(defect<=tolerance))
            if not acceptance_check:raise ValueError('Saved history fails the driving-energy acceptance check')
        metrics[mode]={'path':str(c[0]),'initial_phase_max_difference':float(np.max(np.abs(np.array(c[6]['frames'][0]['phi'])-np.array(base[6]['frames'][0]['phi'])))),'accepted_steps':c[1]['accepted_steps'],'rejected_steps':c[1]['rejected_steps'],
            'saved_driving_energy_check_passed':acceptance_check,
            'same_accepted_time_grid':bool(c[4]['time_s'].shape==base[4]['time_s'].shape and np.allclose(c[4]['time_s'],base[4]['time_s'],rtol=0,atol=1e-12)),
            'graph_rmse_vs_two_way_nm':float(np.sqrt(np.mean(delta**2))),
            'graph_max_difference_vs_two_way_nm':float(np.max(abs(delta))),
            'phase_max_nodal_difference_vs_two_way':float(np.max(abs(c[7]-base[7]))),
            'final_graph_change_range_nm':[float(min(f['change_nm'])),float(max(f['change_nm']))],
            'max_mass_drift':float(max(abs(c[4]['relative_mass_drift'])))}
        axes[0].plot(f['r_nm'],f['change_nm'],label=labels[mode])
        axes[1].plot(c[4]['time_s'],(c[4]['phase_potential_J']-c[4]['phase_potential_J'][0])*1e15,label=labels[mode])
        if has_contours:
            surface=c[9][c[9]['time_s']==end]
            np.testing.assert_array_equal(surface['r_nm'],target_contour['r_nm'])
            if not np.all(np.isfinite(surface['z_phase_nm'])):raise ValueError('Nonfinite contour')
            difference=surface['z_phase_nm']-target_contour['z_phase_nm']
            contour_metrics[mode]={
                'contour_rmse_vs_two_way_nm':float(np.sqrt(np.mean(difference**2))),
                'contour_max_difference_vs_two_way_nm':float(np.max(abs(difference))),
                'center_change_since_thermal_initialization_nm':float(surface['change_from_initial_nm'][0]),
                'edge_change_since_thermal_initialization_nm':float(surface['change_from_initial_nm'][-1]),
                'peak_radius_nm':float(surface['r_nm'][np.argmax(surface['z_phase_nm'])])}
            contour_axes[0].plot(surface['r_nm'],surface['change_from_initial_nm'],label=labels[mode])
            contour_axes[1].plot(surface['r_nm'],difference,label=labels[mode])
    axes[0].set(xlabel='Reference radius (nm)',ylabel='Reference graph change (nm)',title=f'Geometry after {end:g} s')
    axes[1].set(xlabel='Time (s)',ylabel='Change in phase potential (fJ)',title='Interface and wall potential only')
    for ax in axes:ax.legend(fontsize=8);ax.grid(alpha=.25)
    fig.suptitle('Mechanical feedback controls: same small mesh and initial state');fig.tight_layout()
    out.mkdir(parents=True);fig.savefig(out/'coupling_effect.png',dpi=170);plt.close(fig)
    if has_contours:
        contour_axes[0].set(xlabel='Radius (nm)',ylabel='Contour change since thermal initialization (nm)',title=f'Phase surface after {end:g} s')
        contour_axes[1].set(xlabel='Radius (nm)',ylabel='Contour difference from two-way (nm)',title='Effect of the mechanical driving choice')
        for ax in contour_axes:ax.legend(fontsize=8);ax.grid(alpha=.25)
        contour_fig.tight_layout();contour_fig.savefig(out/'contour_coupling_effect.png',dpi=170);plt.close(contour_fig)
    report={'completed':True,'duration_s':end,'cases':metrics,'phase_contour_metrics':contour_metrics,'scope':'Frozen force is the initial variational derivative, not the archived ANSYS sampled-W law. Controls retain the same thermally initialized phase and evolve passive diagnostic FEA but do not feed its updated force back into phase. No contact or bond formation is inferred.'}
    (out/'comparison.json').write_text(json.dumps(report,indent=2)+'\n')
    lines=['# Effect of mechanical feedback','',f'Matched {end:g} s holds with matching model configuration and initial phase within 1e-10 nodal tolerance.','',
        '| Phase driving | Graph RMS difference from two-way (nm) | Maximum difference (nm) |','|---|---:|---:|']
    for mode,m in metrics.items():lines.append(f"| {labels[mode]} | {m['graph_rmse_vs_two_way_nm']:.6g} | {m['graph_max_difference_vs_two_way_nm']:.6g} |")
    if has_contours:
        lines+=['','| Phase driving | Contour RMS difference (nm) | Maximum contour difference (nm) |','|---|---:|---:|']
        for mode,m in contour_metrics.items():lines.append(f"| {labels[mode]} | {m['contour_rmse_vs_two_way_nm']:.6g} | {m['contour_max_difference_vs_two_way_nm']:.6g} |")
    lines+=['','The reference graph is the mass-equivalent geometry supplied to mechanics, not the deformed surface or phi=0.5 contour.',
        '', 'Two-way acceptance uses stored energy plus plastic dissipation. The fixed-force control uses phase potential plus the fixed linear mechanical potential; the no-force control uses phase potential alone. Passive FEA stored energy and dissipation are recorded in both controls but do not define their phase driving or acceptance.',
        '',report['scope'],'','The small mesh, local spatial plastic history and assumed smoothing/reference temperature still limit physical interpretation. These differences measure model sensitivity, not experimental accuracy.']
    (out/'REVIEW.md').write_text('\n'.join(lines)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('runs',nargs=3);p.add_argument('--output',required=True);a=p.parse_args();review(a.runs,a.output)
