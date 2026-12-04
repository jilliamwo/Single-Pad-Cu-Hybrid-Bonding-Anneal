"""Review controlled mobility/wall sensitivity and the rate-rescaling gate."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def load_case(path):
    path=Path(path);config=json.loads((path/'config.json').read_text());config.setdefault('recess_nm',3.5);config.setdefault('energy_normalization','legacy_half_energy');summary=json.loads((path/'summary.json').read_text())
    if not summary['completed'] or abs(summary['final_time_s']-config['duration_s'])>1e-10:raise ValueError('Incomplete case')
    history=np.genfromtxt(path/'energy_history.csv',delimiter=',',names=True)
    if np.max(abs(history['relative_mass_drift']))>=1e-10:raise ValueError('Mass gate failed')
    if np.any(np.diff(history['total_benchmark_energy_J'])+history['step_plastic_dissipation_J'][1:]>1e-12*abs(history['total_benchmark_energy_J'][0])):raise ValueError('Energy/dissipation gate failed')
    contour=np.genfromtxt(path/'phase_contour_history.csv',delimiter=',',names=True)
    if not np.all(np.isfinite(contour['z_phase_nm'])):raise ValueError('Missing contour')
    final=contour[contour['time_s']==summary['final_time_s']]
    with np.load(path/'final_fields.npz') as f:phase=f['phase'].copy();coords=f['coordinates'].copy()
    return {'config':config,'summary':summary,'history':history,'contour':final,'phase':phase,'coords':coords,
            'initial':np.loadtxt(path/'initial_thermomechanical_surface.csv',delimiter=',',skiprows=1),
            'coupling':json.loads((path/'coupling.json').read_text())}


def review(study,scaled,output):
    study=Path(study);out=Path(output)
    if out.exists() and any(out.iterdir()):raise ValueError('Choose a new review directory')
    cases={name:load_case(study/'cases'/name) for name in ('baseline','mobility_half','mobility_double','wall_weak','wall_strong')}
    base=cases['baseline'];metrics={}
    fig,axes=plt.subplots(1,2,figsize=(12,4.5))
    for name,c in cases.items():
        changed={key for key in base['config'] if base['config'][key]!=c['config'][key]}
        allowed={'diffusivity_factor'} if name.startswith('mobility') else {'wall_energy_J_m2'} if name.startswith('wall') else set()
        if changed!=allowed:raise ValueError(f'{name}: unexpected configuration changes {changed}')
        if c['coupling']!=base['coupling']:raise ValueError('Coupling controls differ')
        np.testing.assert_allclose(c['initial'],base['initial'],rtol=0,atol=1e-8)
        np.testing.assert_array_equal(c['contour']['r_nm'],base['contour']['r_nm'])
        delta=c['contour']['change_from_initial_nm'];difference=delta-base['contour']['change_from_initial_nm']
        metrics[name]={'diffusivity_factor':c['config']['diffusivity_factor'],'wall_energy_J_m2':c['config']['wall_energy_J_m2'],
            'maximum_contour_rise_nm':float(max(delta)),'maximum_contour_drop_nm':float(min(delta)),
            'peak_radius_nm':float(c['contour']['r_nm'][np.argmax(delta)]),
            'contour_change_rmse_from_baseline_nm':float(np.sqrt(np.mean(difference**2))),
            'max_mass_drift':float(max(abs(c['history']['relative_mass_drift']))),
            'accepted_steps':c['summary']['accepted_steps'],'rejected_steps':c['summary']['rejected_steps']}
        if name=='baseline' or name.startswith('mobility'):
            axes[0].plot(c['contour']['r_nm'],delta,label=f"Mobility factor {c['config']['diffusivity_factor']:g}")
        if name=='baseline' or name.startswith('wall'):
            axes[1].plot(c['contour']['r_nm'],delta,label=f"Wall energy {c['config']['wall_energy_J_m2']:g} J/m²")
    for ax,title in zip(axes,['Mobility at fixed wall energy','Wall energy at fixed mobility']):
        ax.set(xlabel='Reference radius (nm)',ylabel='Phase contour change from initial (nm)',title=title);ax.grid(alpha=.25);ax.legend(fontsize=8)
    fig.suptitle(f"250 °C, {base['summary']['final_time_s']:g} s: controlled model sensitivities")
    fig.tight_layout();out.mkdir(parents=True);fig.savefig(out/'sensitivity.png',dpi=170);plt.close(fig)
    other=load_case(scaled)
    # Scale the complete time discretization, not merely the final time.
    ratio=base['config']['diffusivity_factor']/other['config']['diffusivity_factor']
    allowed={'diffusivity_factor','duration_s','dt_s','min_dt_s','max_dt_s','save_interval_s'}
    for key in base['config']:
        if key not in allowed and base['config'][key]!=other['config'][key]:raise ValueError('Invalid time-rescaling control')
    for key in allowed-{'diffusivity_factor'}:np.testing.assert_allclose(other['config'][key],base['config'][key]*ratio,rtol=1e-14,atol=0)
    if base['coupling']!=other['coupling']:raise ValueError('Time-rescaling coupling differs')
    np.testing.assert_allclose(other['history']['time_s']/ratio,base['history']['time_s'],rtol=1e-13,atol=1e-13)
    np.testing.assert_array_equal(other['coords'],base['coords'])
    phase_error=float(np.max(abs(other['phase']-base['phase'])))
    contour_error=float(np.max(abs(other['contour']['change_from_initial_nm']-base['contour']['change_from_initial_nm'])))
    np.testing.assert_allclose(other['phase'],base['phase'],rtol=0,atol=1e-8)
    np.testing.assert_allclose(other['contour']['change_from_initial_nm'],base['contour']['change_from_initial_nm'],rtol=0,atol=1e-6)
    report={'passed':True,'cases':metrics,'time_scaling':{'mobility_ratio':ratio,'max_nodal_phase_difference':phase_error,'max_contour_change_difference_nm':contour_error,'passed':True},
        'scope':'Parameter brackets are sensitivity hypotheses, not measured confidence intervals. Rate-rescaling is a numerical property of this isothermal, rate-independent local-history model; not physical validation.'}
    (out/'results.json').write_text(json.dumps(report,indent=2)+'\n')
    lines=['# Mobility and wall-energy study','', 'All cases use the same thermal initialization, temperature, mesh, coupling and numerical controls. Only the named physical parameter changes.','',
      '| Case | Maximum contour rise (nm) | Maximum contour drop (nm) | RMS difference from baseline (nm) |','|---|---:|---:|---:|']
    for name,m in metrics.items():lines.append(f"| {name} | {m['maximum_contour_rise_nm']:.5g} | {m['maximum_contour_drop_nm']:.5g} | {m['contour_change_rmse_from_baseline_nm']:.5g} |")
    lines+=['',f"Halving mobility and doubling all times reproduces the baseline with maximum phase error {phase_error:.3e} and contour error {contour_error:.3e} nm. This verifies that the mobility multiplier changes the model clock under the specified assumptions.",'',report['scope'],
      '', 'Contours are phi=0.5 in phase coordinates. They are not reference graphs or contact surfaces. Conservation, energy/dissipation and controlled-input gates passed. No contact, bond closure, temperature-dependent CTE or plastic-history transport validation is implied.']
    (out/'REVIEW.md').write_text('\n'.join(lines)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('study');p.add_argument('scaled_case');p.add_argument('--output',required=True);a=p.parse_args();review(a.study,a.scaled_case,a.output)
