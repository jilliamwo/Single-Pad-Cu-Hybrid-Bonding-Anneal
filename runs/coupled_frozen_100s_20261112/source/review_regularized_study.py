"""Compare saved regularization-width benchmarks without rerunning simulations."""
import argparse
import json
from pathlib import Path
import shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def review(runs,output):
    out=Path(output)
    if out.exists() and any(out.iterdir()):raise ValueError('Choose a new or empty review directory')
    out.mkdir(parents=True,exist_ok=True)
    data=[]
    for path in map(Path,runs):
        summary=json.loads((path/'summary.json').read_text())
        if not summary.get('regularized'):raise ValueError('All cases must use regularized occupancy')
        with np.load(path/'final_fields.npz') as fields:
            phase=fields['phase'].copy();force=fields['mechanical_chemical_potential'].copy();coords=fields['coordinates'].copy()
        data.append((path,summary,np.atleast_1d(np.genfromtxt(path/'energy_history.csv',delimiter=',',names=True)),phase,force,coords,
            json.loads((path/'config.json').read_text())))
    reference=next((item for item in data if item[1]['smoothing_half_width_nm']==.2),None)
    if reference is None:raise ValueError('Include the 0.2 nm half-width reference case')
    fig,axes=plt.subplots(1,2,figsize=(11,4));rows=[]
    for path,summary,history,phase,force,coords,config in sorted(data,key=lambda item:item[1]['smoothing_half_width_nm']):
        if summary.get('plastic_evolution',False)!=reference[1].get('plastic_evolution',False):raise ValueError('Do not mix elastic and plastic benchmarks')
        if config!=reference[6]:raise ValueError('Configurations must match apart from separately recorded smoothing width')
        np.testing.assert_array_equal(coords,reference[5])
        np.testing.assert_allclose(history['time_s'],reference[2]['time_s'],rtol=0,atol=1e-14)
        width=summary['smoothing_half_width_nm'];label=f'half-width {width:g} nm'
        axes[0].plot(history['time_s']*1000,(history['total_benchmark_energy_J']-history['total_benchmark_energy_J'][0])*1e18,marker='o',label=label)
        axes[1].plot(history['time_s']*1000,history['min_reference_height_change_nm'],label=label+' min')
        axes[1].plot(history['time_s']*1000,history['max_reference_height_change_nm'],'--',label=label+' max')
        record={'half_width_nm':width,'phase_max_absolute_difference_from_02':float(np.max(np.abs(phase-reference[3]))),
            'mechanical_force_relative_L2_difference_from_02':float(np.linalg.norm(force-reference[4])/np.linalg.norm(reference[4])),
            'initial_FEA_energy_relative_difference_from_02':float(history['FEA_elastic_energy_J'][0]/reference[2]['FEA_elastic_energy_J'][0]-1),
            'energy_change_J':float(history['total_benchmark_energy_J'][-1]-history['total_benchmark_energy_J'][0]),
            'maximum_absolute_mass_drift':float(np.max(np.abs(history['relative_mass_drift']))),
            'final_height_change_range_nm':[float(history['min_reference_height_change_nm'][-1]),float(history['max_reference_height_change_nm'][-1])]}
        rows.append(record)
        case=out/f'width_{width:g}nm';case.mkdir()
        for name in ('summary.json','config.json','energy_history.csv'):shutil.copy2(path/name,case/name)
    for ax in axes:ax.grid(alpha=.25);ax.legend(fontsize=7);ax.set_xlabel('Time (ms)')
    axes[0].set_ylabel('Benchmark energy change (aJ)');axes[1].set_ylabel('Reference graph movement from initial (nm)')
    fig.suptitle('Conservative geometry regularization: small-mesh sensitivity, not calibration')
    fig.tight_layout();fig.savefig(out/'width_sensitivity.png',dpi=160);plt.close(fig)
    report={'completed':True,'plastic_evolution':reference[1].get('plastic_evolution',False),'cases':rows,'scope':'Same small mesh and four-step evolution; widths are explicit numerical/model choices, not a converged or physically calibrated length.'}
    (out/'comparison.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',required=True);parser.add_argument('runs',nargs='+')
    args=parser.parse_args();review(args.runs,args.output)
