"""Plot the saved center-pit controls and coupled correction without rerunning."""
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def main():
    out=Path('runs/center_transport_review');out.mkdir(exist_ok=True)
    fig,axes=plt.subplots(1,3,figsize=(15,4.6),constrained_layout=True)
    for folder,label in [('center_flat_p1','Original triangles'),('center_flat_crossed','Crossed triangles'),('center_flat_quad','Quadrilateral control')]:
        a=np.genfromtxt(Path('runs')/folder/'contours.csv',delimiter=',',names=True)
        axes[0].plot(a['r_nm'],a['final_nm']-a['initial_nm'],label=label)
    records=[]
    cases=[('physical_baseline_20261112/cases/baseline_physical','Original, 10 s'),('center_fixed_coupled','Corrected, 10 s'),('center_fixed_coupled_100s','Corrected, 100 s')]
    for folder,label in cases:
        p=Path('runs')/folder
        if not (p/'summary.json').exists():continue
        a=np.genfromtxt(p/'phase_contour_history.csv',delimiter=',',names=True);last=a[a['time_s']==max(a['time_s'])];initial=a[a['time_s']==0]
        axes[1].plot(last['r_nm'],last['change_from_initial_nm'],label=label)
        axes[2].plot(last['r_nm'],500+last['z_phase_nm'],label=label)
        summary=json.loads((p/'summary.json').read_text())
        records.append(dict(case=folder,center_change_nm=float(last['change_from_initial_nm'][0]),center_global_z_nm=float(500+last['z_phase_nm'][0]),peak_radius_nm=float(last['r_nm'][np.argmax(last['z_phase_nm'])]),max_mass_drift=summary['max_absolute_mass_drift'],rejected_steps=summary['rejected_steps'],elapsed_s=summary['elapsed_s']))
    axes[2].plot(initial['r_nm'],500+initial['z_phase_nm'],'k:',label='Thermally initialized contour')
    axes[2].axhline(996.5,color='0.5',ls='--',label='Nominal recessed Cu top')
    for ax,title in zip(axes,['Flat interface: numerical control (10 s)','Coupled phase change since initialization','Coupled phase contours: global height']):
        ax.set(title=title,xlabel='Radius (nm)',ylabel='nm');ax.grid(alpha=.2);ax.legend(fontsize=8)
    axes[0].axhline(0,color='0.5',lw=.5);axes[1].axhline(0,color='0.5',lw=.5)
    fig.savefig(out/'center_correction.png',dpi=180);plt.close(fig)
    (out/'comparison.json').write_text(json.dumps(records,indent=2)+'\n');print(json.dumps(records,indent=2))


if __name__=='__main__':main()
