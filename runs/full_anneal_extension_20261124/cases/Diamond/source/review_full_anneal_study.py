"""Compare full-anneal OFAT groups using saved contours, without rerunning FEA."""
import argparse
import json
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from run_study import summarize


def review(folder):
    out=Path(folder)
    status=json.loads((out/'status.json').read_text())
    if status['status']!='completed':raise ValueError('Study is not complete; inspect status.json and per-case logs')
    design=json.loads((out/'design.json').read_text())
    groups={'temperature':('temperature_C',),'dielectric':('dielectric',),'shape':('center_offset_nm',),'recess':('recess_nm',)}
    records=[summarize(out/'cases'/c['name'],c['name']) for c in design['cases']]
    for group,keys in groups.items():
        fig,axes=plt.subplots(1,3,figsize=(15,4.5))
        for c in design['cases']:
            physical=set(c['parameters'])-{'max_dt_s'}
            if physical and not physical.intersection(keys):continue
            case=out/'cases'/c['name'];a=np.genfromtxt(case/'phase_contour_history.csv',delimiter=',',names=True)
            cfg=json.loads((case/'config.json').read_text());g=json.loads((case/'geometry.json').read_text())
            center=a[np.isclose(a['r_nm'],0)];last=a[a['time_s']==a['time_s'].max()];first=a[a['time_s']==0]
            axes[0].plot(center['time_s'],center['change_from_initial_nm'],label=c['name'])
            axes[1].plot(last['r_nm'],last['z_phase_nm']+g['base_thickness_nm'],label=c['name'])
            axes[2].plot(first['r_nm'],first['z_phase_nm']+g['base_thickness_nm'],label=c['name'])
        axes[0].set(xlabel='Hold time (s)',ylabel='Center change from thermal initialization (nm)')
        axes[1].set(xlabel='Reference radius (nm)',ylabel='Final phase contour, global z (nm)')
        axes[2].set(xlabel='Reference radius (nm)',ylabel='Initial thermal phase contour, global z (nm)')
        for ax in axes:ax.grid(alpha=.2);ax.legend(fontsize=8)
        fig.suptitle(f'{group.capitalize()} sensitivity: isothermal free pad, no contact')
        fig.tight_layout();fig.savefig(out/f'comparison_{group}.png',dpi=170);plt.close(fig)
    (out/'validated_analysis.json').write_text(json.dumps(records,indent=2)+'\n')
    print(f'Four comparison figures and validated_analysis.json: {out}')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder');review(p.parse_args().folder)
