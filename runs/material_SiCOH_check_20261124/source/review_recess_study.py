"""Compare recess cases while keeping thermal and morphology diagnostics distinct."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def review(folder):
    folder=Path(folder);results=json.loads((folder/'results.json').read_text())
    if any(c['status']!='completed' for c in results['cases']):raise ValueError('Recess study contains failed cases')
    fig,axes=plt.subplots(1,3,figsize=(14,4.5));records=[];baseline=None
    for metric in sorted(results['metrics'],key=lambda x:x['recess_nm']):
        case=folder/'cases'/metric['case'];config=json.loads((case/'config.json').read_text());recess=config.pop('recess_nm')
        coupling=json.loads((case/'coupling.json').read_text())
        if baseline is None:baseline=(config,coupling)
        if (config,coupling)!=baseline:raise ValueError('Only recess may differ')
        geometry=json.loads((case/'geometry.json').read_text());assert geometry['recess_nm']==recess
        history=np.genfromtxt(case/'energy_history.csv',delimiter=',',names=True)
        assert max(abs(history['relative_mass_drift']))<1e-10
        assert np.all(np.diff(history['total_benchmark_energy_J'])+history['step_plastic_dissipation_J'][1:]<=1e-12*abs(history['total_benchmark_energy_J'][0]))
        data=np.genfromtxt(case/'phase_contour_history.csv',delimiter=',',names=True);end=max(data['time_s']);last=data[data['time_s']==end]
        assert np.all(np.isfinite(last['z_phase_nm']))
        thermal=np.genfromtxt(case/'initial_thermomechanical_surface.csv',delimiter=',',names=True)
        meta=json.loads((case/'research_metadata.json').read_text());initial_stats=json.loads((case/'mechanics_initial_stats.json').read_text())
        reference_edge=500+meta['mechanics']['statistics']['dielectric_edge_UY_nm']
        expected=np.pi*(250e-9)**2*((500-recess)*1e-9)
        np.testing.assert_allclose(initial_stats['Cu_volume_m3'],expected,rtol=1e-10,atol=0)
        label=f'{recess:g} nm recess'
        axes[0].plot(thermal['reference_r_nm'],thermal['uz_nm'],label=label)
        axes[1].plot(last['r_nm'],last['change_from_initial_nm'],label=label)
        axes[2].plot(last['r_nm'],last['z_phase_nm']-reference_edge,label=label)
        records.append({'recess_nm':recess,'initial_Cu_volume_m3':expected,'initial_center_uz_nm':metric['initial_center_thermomechanical_uz_nm'],
            'maximum_contour_rise_nm':float(max(last['change_from_initial_nm'])),
            'final_max_contour_relative_to_initial_dielectric_edge_nm':float(max(last['z_phase_nm']-reference_edge)),
            'max_mass_drift':float(max(abs(history['relative_mass_drift']))),'energy_gate_passed':True})
    axes[0].set(xlabel='Reference radius (nm)',ylabel='Initial constrained uz (nm)',title='Thermomechanical initialization')
    axes[1].set(xlabel='Reference radius (nm)',ylabel='Change of phase contour (nm)',title=f'Morphological change after {end:g} s')
    axes[2].set(xlabel='Reference radius (nm)',ylabel='Relative phase-contour height (nm)',title='Relative to INITIAL dielectric edge')
    axes[2].axhline(0,color='black',lw=.7,ls='--')
    for ax in axes:ax.grid(alpha=.25);ax.legend(fontsize=8)
    fig.suptitle('Initial recess sensitivity — no contact or bonding inferred');fig.tight_layout();fig.savefig(folder/'recess_overview.png',dpi=170);plt.close(fig)
    report={'passed':True,'cases':records,'scope':'The dielectric reference is its initial thermally displaced Cu-side edge, held fixed for diagnostics. This is not an evolving physical gap or opposing-pad contact test. Recess changes initial Cu volume; mass is conserved separately within each case.'}
    (folder/'recess_review.json').write_text(json.dumps(report,indent=2)+'\n')
    lines=['# Initial recess study','', '| Recess (nm) | Initial center uz (nm) | Maximum contour rise (nm) | Final maximum contour relative to initial dielectric edge (nm) |','|---:|---:|---:|---:|']
    for r in records:lines.append(f"| {r['recess_nm']:g} | {r['initial_center_uz_nm']:.5g} | {r['maximum_contour_rise_nm']:.5g} | {r['final_max_contour_relative_to_initial_dielectric_edge_nm']:.5g} |")
    lines+=['',report['scope'],'','Geometry volume, finite contour, mass and incremental-energy gates pass. Constant material properties, local plastic history, smoothing and limited mesh convergence remain assumptions; these are sensitivity results, not validation of bonding conditions.']
    (folder/'REVIEW.md').write_text('\n'.join(lines)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder');review(p.parse_args().folder)
