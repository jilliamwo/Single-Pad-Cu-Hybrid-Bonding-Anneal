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
        with np.load(path/'final_fields.npz') as f:phase=f['phase'].copy();coords=f['coordinates'].copy()
        cases[mode]=(path,summary,config,coupling,history,graph,visual,phase,coords)
    if set(cases)!= {'two-way','frozen','none'}:raise ValueError('Supply all three driving modes')
    base=cases['two-way'];end=base[1]['final_time_s']
    final=lambda c:c[5][c[5]['time_s']==end]
    target=final(base)
    fig,axes=plt.subplots(1,2,figsize=(11,4.5));metrics={}
    labels={'two-way':'Evolving mechanical feedback','frozen':'Fixed initial mechanical force','none':'No mechanical phase force'}
    for mode,c in cases.items():
        if c[2]!=base[2] or c[3]!=base[3]:raise ValueError('Controls must have matching physical/numerical configuration')
        if c[1]['final_time_s']!=end:raise ValueError('Final times differ')
        np.testing.assert_allclose(c[6]['frames'][0]['phi'],base[6]['frames'][0]['phi'],rtol=0,atol=1e-10)
        np.testing.assert_array_equal(c[8],base[8])
        f=final(c);np.testing.assert_array_equal(f['r_nm'],target['r_nm'])
        delta=f['reference_graph_z_nm']-target['reference_graph_z_nm']
        metrics[mode]={'path':str(c[0]),'initial_phase_max_difference':float(np.max(np.abs(np.array(c[6]['frames'][0]['phi'])-np.array(base[6]['frames'][0]['phi'])))),'accepted_steps':c[1]['accepted_steps'],'rejected_steps':c[1]['rejected_steps'],
            'same_accepted_time_grid':bool(c[4]['time_s'].shape==base[4]['time_s'].shape and np.allclose(c[4]['time_s'],base[4]['time_s'],rtol=0,atol=1e-12)),
            'graph_rmse_vs_two_way_nm':float(np.sqrt(np.mean(delta**2))),
            'graph_max_difference_vs_two_way_nm':float(np.max(abs(delta))),
            'phase_max_nodal_difference_vs_two_way':float(np.max(abs(c[7]-base[7]))),
            'final_graph_change_range_nm':[float(min(f['change_nm'])),float(max(f['change_nm']))],
            'max_mass_drift':float(max(abs(c[4]['relative_mass_drift'])))}
        axes[0].plot(f['r_nm'],f['change_nm'],label=labels[mode])
        axes[1].plot(c[4]['time_s'],(c[4]['phase_potential_J']-c[4]['phase_potential_J'][0])*1e15,label=labels[mode])
    axes[0].set(xlabel='Reference radius (nm)',ylabel='Reference graph change (nm)',title=f'Geometry after {end:g} s')
    axes[1].set(xlabel='Time (s)',ylabel='Change in phase potential (fJ)',title='Interface and wall potential only')
    for ax in axes:ax.legend(fontsize=8);ax.grid(alpha=.25)
    fig.suptitle('Mechanical feedback controls: same small mesh and initial state');fig.tight_layout()
    out.mkdir(parents=True);fig.savefig(out/'coupling_effect.png',dpi=170);plt.close(fig)
    report={'completed':True,'duration_s':end,'cases':metrics,'scope':'Frozen force is the initial variational derivative, not the archived ANSYS sampled-W law. Controls evolve passive diagnostic FEA but do not feed its updated force back into phase. No contact or bond formation is inferred.'}
    (out/'comparison.json').write_text(json.dumps(report,indent=2)+'\n')
    lines=['# Effect of mechanical feedback','',f'Matched {end:g} s holds with matching model configuration and initial phase within 1e-10 nodal tolerance.','',
        '| Phase driving | Graph RMS difference from two-way (nm) | Maximum difference (nm) |','|---|---:|---:|']
    for mode,m in metrics.items():lines.append(f"| {labels[mode]} | {m['graph_rmse_vs_two_way_nm']:.6g} | {m['graph_max_difference_vs_two_way_nm']:.6g} |")
    lines+=['','The reference graph is the mass-equivalent geometry supplied to mechanics, not the deformed surface or phi=0.5 contour.',
        '', 'Two-way acceptance uses stored energy plus plastic dissipation. The fixed-force control uses phase potential plus the fixed linear mechanical potential; the no-force control uses phase potential alone. Passive FEA stored energy and dissipation are recorded in both controls but do not define their phase driving or acceptance.',
        '',report['scope'],'','The small mesh, local spatial plastic history and assumed smoothing/reference temperature still limit physical interpretation. These differences measure model sensitivity, not experimental accuracy.']
    (out/'REVIEW.md').write_text('\n'.join(lines)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('runs',nargs=3);p.add_argument('--output',required=True);a=p.parse_args();review(a.runs,a.output)
