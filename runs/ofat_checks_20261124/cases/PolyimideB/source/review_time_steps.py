"""Matched final-contour sensitivity to the maximum coupled time step."""
import argparse,json
from pathlib import Path
import numpy as np


def review(paths,output):
    out=Path(output)
    if out.exists():raise ValueError('Choose a new review directory')
    cases=[]
    for path in paths:
        p=Path(path);cfg=json.loads((p/'config.json').read_text());s=json.loads((p/'summary.json').read_text());coupling=json.loads((p/'coupling.json').read_text())
        if not s['completed']:raise ValueError('Incomplete case')
        a=np.genfromtxt(p/'phase_contour_history.csv',delimiter=',',names=True);final=a[a['time_s']==s['final_time_s']];initial=a[a['time_s']==0]
        e=np.genfromtxt(p/'energy_history.csv',delimiter=',',names=True)
        defect=np.diff(e['acceptance_potential_J'])+e['step_plastic_dissipation_J'][1:]
        if np.any(defect>1e-12*abs(e['acceptance_potential_J'][:-1])) or max(abs(e['relative_mass_drift']))>1e-10:raise ValueError('Numerical acceptance failure')
        cases.append((p,cfg,s,coupling,final,initial))
    cases.sort(key=lambda c:c[1]['max_dt_s']);base=cases[0];results=[]
    for p,cfg,s,coupling,final,initial in cases:
        same=lambda c:{k:v for k,v in c.items() if k not in ['max_dt_s','save_interval_s']}
        if same(cfg)!=same(base[1]) or coupling!=base[3]:raise ValueError('Unmatched inputs')
        np.testing.assert_array_equal(final['r_nm'],base[4]['r_nm'])
        np.testing.assert_allclose(initial['z_phase_nm'],base[5]['z_phase_nm'],rtol=0,atol=1e-7)
        difference=final['z_phase_nm']-base[4]['z_phase_nm']
        rms=float(np.sqrt(np.mean(difference**2)));maximum=float(max(abs(difference)))
        results.append(dict(path=str(p),max_dt_s=cfg['max_dt_s'],duration_s=s['final_time_s'],contour_rms_difference_nm=rms,contour_max_difference_nm=maximum,passed_provisional_gate=rms<.02 and maximum<.05,accepted_steps=s['accepted_steps'],rejected_steps=s['rejected_steps'],elapsed_s=s['elapsed_s']))
    report=dict(cases=results,thresholds_nm=dict(rms=.02,maximum=.05),scope='Provisional temporal sensitivity gate at the tested duration only: maximum tolerance is 1% of the 5 nm interface width. Not full-anneal time convergence or physical validation.')
    out.mkdir(parents=True);(out/'summary.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('runs',nargs='+');p.add_argument('--output',required=True);a=p.parse_args();review(a.runs,a.output)
