"""Compare saved wall-energy mechanism controls on the corrected phase mesh."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    out=Path('runs/wall_transport_review');out.mkdir(exist_ok=True)
    fig,axes=plt.subplots(1,2,figsize=(11,4.5),constrained_layout=True);records=[]
    for name in ['center_fixed_coupled','wall_audit_neutral_crossed','wall_audit_positive_crossed']:
        p=Path('runs')/name;config=json.loads((p/'config.json').read_text());summary=json.loads((p/'summary.json').read_text())
        assert summary['completed'] and summary['final_time_s']==10
        a=np.genfromtxt(p/'phase_contour_history.csv',delimiter=',',names=True);b=a[a['time_s']==10];initial=a[a['time_s']==0]
        difference=config['wall_energy_J_m2'];angle=float(np.degrees(np.arccos(difference/1.7)))
        label=f'Δγ = {difference:+.3f} J/m² (Young angle {angle:.1f}°)'
        axes[0].plot(b['r_nm'],500+b['z_phase_nm'],label=label)
        axes[1].plot(b['r_nm'],b['change_from_initial_nm'],label=label)
        records.append(dict(case=name,wall_difference_J_m2=difference,equivalent_Young_angle_deg=angle,center_change_nm=float(b['change_from_initial_nm'][0]),edge_change_nm=float(b['change_from_initial_nm'][-1]),maximum_phase_rise_nm=float(max(b['change_from_initial_nm'])),max_mass_drift=summary['max_absolute_mass_drift'],rejected_steps=summary['rejected_steps']))
    axes[0].plot(initial['r_nm'],500+initial['z_phase_nm'],'k:',label='Thermally initialized surface')
    axes[1].axhline(0,color='0.5',ls=':')
    axes[0].set(title='Phase contours at 10 s',ylabel='Global z (nm)')
    axes[1].set(title='Change since thermal initialization',ylabel='Change (nm)')
    for ax in axes:ax.set_xlabel('Radius (nm)');ax.grid(alpha=.2);ax.legend(fontsize=8)
    fig.suptitle('Wall-energy mechanism controls — alternative assumptions, not fitted material data')
    fig.savefig(out/'wall_controls.png',dpi=180);plt.close(fig)
    (out/'comparison.json').write_text(json.dumps(records,indent=2)+'\n');print(json.dumps(records,indent=2))


if __name__=='__main__':main()
