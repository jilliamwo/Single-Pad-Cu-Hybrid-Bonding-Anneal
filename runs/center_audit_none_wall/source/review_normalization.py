"""Compare a corrected run with a preserved legacy run and the analytic benchmark."""
import argparse,json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def final_contour(path,*,from_fields=False):
    file=path/'phase_contour_history.csv'
    if file.exists() and not from_fields:
        data=np.genfromtxt(file,delimiter=',',names=True)
        return data[data['time_s']==max(data['time_s'])]
    # Older runs predate contour CSV export. Recover from their original P1
    # connectivity, not a newly generated triangulation or a graph approximation.
    import matplotlib.tri as tri
    data=json.loads((path/'phase_playback.json').read_text())
    coords=np.array(data['coordinates_nm']);mesh=tri.Triangulation(coords[:,0],coords[:,1],data['triangles'])
    r=np.linspace(0,.5,201)*500;z=np.linspace(.85,1.1-1e-10,401)*500
    rr,zz=np.meshgrid(np.clip(r,5e-8,250-5e-8),z,indexing='ij');profiles=[]
    for frame in (data['frames'][0],data['frames'][-1]):
        values=np.asarray(tri.LinearTriInterpolator(mesh,frame['phi'])(rr,zz));height=np.full(len(r),np.nan)
        for i,row in enumerate(values):
            cross=np.flatnonzero((row[:-1]>=.5)&(row[1:]<.5))
            if len(cross):
                j=cross[-1];height[i]=z[j]+(.5-row[j])/(row[j+1]-row[j])*(z[j+1]-z[j])
        profiles.append(height)
    if not np.all(np.isfinite(profiles)):raise ValueError('Missing contour in saved fields')
    out=np.empty(len(r),dtype=[('r_nm',float),('z_phase_nm',float),('change_from_initial_nm',float)])
    out['r_nm']=r;out['z_phase_nm']=profiles[-1];out['change_from_initial_nm']=profiles[-1]-profiles[0]
    return out


def review(legacy,physical,output):
    out=Path(output)
    if out.exists() and any(out.iterdir()):raise ValueError('Choose a new review directory')
    cases=[]
    for p in map(Path,[legacy,physical]):
        c=json.loads((p/'config.json').read_text());c.setdefault('energy_normalization','legacy_half_energy');c.setdefault('recess_nm',3.5)
        s=json.loads((p/'summary.json').read_text());assert s['completed'] and s['final_time_s']==c['duration_s']
        a=final_contour(p)
        h=np.genfromtxt(p/'energy_history.csv',delimiter=',',names=True)
        assert max(abs(h['relative_mass_drift']))<1e-10
        assert np.all(np.diff(h['total_benchmark_energy_J'])+h['step_plastic_dissipation_J'][1:]<=abs(h['total_benchmark_energy_J'][0])*1e-12)
        cases.append((c,s,a))
    assert cases[0][0]['energy_normalization']=='legacy_half_energy' and cases[1][0]['energy_normalization']=='physical_v1'
    assert {k for k in cases[0][0] if cases[0][0][k]!=cases[1][0][k]}=={'energy_normalization'}
    np.testing.assert_array_equal(cases[0][2]['r_nm'],cases[1][2]['r_nm'])
    delta=cases[1][2]['change_from_initial_nm']-cases[0][2]['change_from_initial_nm']
    wave=json.loads(Path('new/verification_results/surface_relaxation.json').read_text());assert wave['passed']
    fig,axes=plt.subplots(1,2,figsize=(11,4.5))
    for (_,_,a),label in zip(cases,['Legacy half-energy balance','Corrected physical energy balance']):axes[0].plot(a['r_nm'],a['change_from_initial_nm'],label=label)
    times=np.array(wave['time_s']);amps=np.array(wave['amplitude_dimless']);axes[1].plot(times,amps/amps[0],'o',markersize=3,label='Production phase residual')
    axes[1].plot(times,np.exp(-wave['expected_decay_rate_per_s']*times),label='Analytical small-slope decay')
    axes[0].set(xlabel='Reference radius (nm)',ylabel='Phase contour change (nm)',title=f"Coupled baseline at {cases[0][1]['final_time_s']:g} s")
    axes[1].set(xlabel='Time (s)',ylabel='Wave amplitude / initial amplitude',title='Independent surface-relaxation test')
    for ax in axes:ax.grid(alpha=.25);ax.legend(fontsize=8)
    fig.tight_layout();out.mkdir(parents=True);fig.savefig(out/'normalization_review.png',dpi=170);plt.close(fig)
    report={'passed':True,'contour_change_rmse_nm':float(np.sqrt(np.mean(delta**2))),'contour_change_max_difference_nm':float(max(abs(delta))),
        'legacy_max_rise_nm':float(max(cases[0][2]['change_from_initial_nm'])),'physical_max_rise_nm':float(max(cases[1][2]['change_from_initial_nm'])),
        'surface_decay_rate_relative_error':wave['relative_rate_error'],'scope':'Normalization correction with unchanged kinetic coefficient and material parameters; quantitative physical hybrid-bonding validation remains open.'}
    (out/'comparison.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('legacy');p.add_argument('physical');p.add_argument('--output',required=True);a=p.parse_args();review(a.legacy,a.physical,a.output)
