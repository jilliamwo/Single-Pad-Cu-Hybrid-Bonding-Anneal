"""Review saved coupled runs differing only in phase mesh resolution/layout."""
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
    records=[];profiles=[];base=None;fig,ax=plt.subplots(figsize=(9,5))
    for path in map(Path,paths):
        config=json.loads((path/'config.json').read_text());config.setdefault('recess_nm',3.5);config.setdefault('energy_normalization','legacy_half_energy');summary=json.loads((path/'summary.json').read_text())
        coupling=json.loads((path/'coupling.json').read_text());coupling.setdefault('driving_mode','two-way')
        layers=coupling.pop('surface_layers',0)
        if not summary['completed'] or coupling['driving_mode']!='two-way':raise ValueError('Completed two-way runs required')
        shape=(config.pop('phase_nr'),config.pop('phase_nz'))
        graph=np.genfromtxt(path/'geometry_history.csv',delimiter=',',names=True)
        end=summary['final_time_s'];final=graph[graph['time_s']==end]
        if base is None:base=(config,coupling,end,final)
        if config!=base[0] or coupling!=base[1] or end!=base[2]:raise ValueError('Only phase mesh settings may differ')
        np.testing.assert_array_equal(final['r_nm'],base[3]['r_nm'])
        delta=final['change_nm']-base[3]['change_nm']
        label=f'{shape[0]} × {shape[1]}'+(f', {layers} surface layers' if layers else ', uniform')
        ax.plot(final['r_nm'],final['change_nm'],label=label)
        record={'path':str(path),'phase_cells':shape,'surface_layers':layers,'final_time_s':end,
            'graph_rmse_from_first_nm':float(np.sqrt(np.mean(delta**2))),
            'graph_max_difference_from_first_nm':float(np.max(abs(delta))),
            'graph_change_range_nm':[float(min(final['change_nm'])),float(max(final['change_nm']))],
            'accepted_steps':summary['accepted_steps'],'rejected_steps':summary['rejected_steps'],'elapsed_s':summary['elapsed_s']}
        history=np.genfromtxt(path/'energy_history.csv',delimiter=',',names=True)
        record.update({'max_mass_drift':float(max(abs(history['relative_mass_drift']))),'final_phi_range':[float(history['phi_min'][-1]),float(history['phi_max'][-1])]})
        records.append(record);profiles.append(final['change_nm'].copy())
    ax.set(xlabel='Reference radius (nm)',ylabel='Mass-equivalent reference graph change (nm)',title=f'Phase mesh sensitivity after {base[2]:g} s; same mechanics mesh')
    ax.legend();ax.grid(alpha=.25);fig.tight_layout();out.mkdir(parents=True);fig.savefig(out/'phase_mesh_comparison.png',dpi=170);plt.close(fig)
    pairs=[{'left':records[i]['path'],'right':records[j]['path'],'graph_rmse_nm':float(np.sqrt(np.mean((profiles[i]-profiles[j])**2))),'graph_max_difference_nm':float(np.max(abs(profiles[i]-profiles[j])))} for i in range(len(profiles)) for j in range(i+1,len(profiles))]
    report={'completed':True,'cases':records,'pairwise':pairs,'interpretation':'Phase discretization sensitivity including initial diffuse-field representation. Same analytic initialization and reference graph, but initial nodal fields/masses differ by discretization. Not a convergence proof.'}
    (out/'comparison.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('runs',nargs='+');p.add_argument('--output',required=True);a=p.parse_args();review(a.runs,a.output)
