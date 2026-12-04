"""Generate research figures from completed study datasets without rerunning FEA."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def review(folder):
    out=Path(folder);result=json.loads((out/'results.json').read_text())
    if any(c['status']!='completed' for c in result['cases']):raise ValueError('Study has failed cases; inspect status before interpreting results')
    fig,axes=plt.subplots(1,3,figsize=(14,4.5))
    rows=result['metrics']
    for row in rows:
        case=out/'cases'/row['case']
        thermal=np.genfromtxt(case/'initial_thermomechanical_surface.csv',delimiter=',',names=True)
        surface=np.genfromtxt(case/'phase_contour_history.csv',delimiter=',',names=True);surface=surface[surface['time_s']==row['duration_s']]
        axes[0].plot(thermal['reference_r_nm'],thermal['uz_nm'],label=row['case'])
        axes[1].plot(surface['r_nm'],surface['change_from_initial_nm'],label=row['case'])
    x=np.arange(len(rows));axes[2].bar(x,[r['kinetic_rate_per_s'] for r in rows]);axes[2].set_xticks(x,[r['case'] for r in rows]);axes[2].set_yscale('log' if all(r['kinetic_rate_per_s']>0 for r in rows) else 'linear')
    axes[0].set(xlabel='Reference radius (nm)',ylabel='Initial constrained displacement uz (nm)',title='Thermoelastoplastic initialization')
    axes[1].set(xlabel='Reference radius (nm)',ylabel='Phase contour change from initial (nm)',title=f"Morphology after {rows[0]['duration_s']:g} s")
    axes[2].set(ylabel='Kinetic coefficient (1/s)',title='Existing Arrhenius kinetics')
    for ax in axes:ax.grid(alpha=.2)
    axes[0].legend();axes[1].legend();fig.suptitle('Fixed-property Cu/SiO₂ sensitivity — thermal response and morphology kept separate')
    fig.tight_layout();fig.savefig(out/'study_overview.png',dpi=170);plt.close(fig)
    lines=['# Coupled research study','', 'This is a fixed-property sensitivity dataset, not temperature/material calibration.','',
        '| Case | T (C) | Initial center uz (nm) | Maximum contour change (nm) | Kinetic coefficient (1/s) |',
        '|---|---:|---:|---:|---:|']
    for r in rows:lines.append(f"| {r['case']} | {r['temperature_C']:g} | {r['initial_center_thermomechanical_uz_nm']:.6g} | {r['phase_contour_change_max_nm']:.6g} | {r['kinetic_rate_per_s']:.6g} |")
    lines+=['','Initial uz includes constraint-induced elastic and plastic response to thermal mismatch. It is not isolated free thermal expansion. Phase contour change measures subsequent morphology in the phase coordinate convention; the mass-equivalent reference graph is a different exported quantity. No sum of these outputs is asserted to be a valid deformed contact surface.',
        '', 'The study changes both thermal loading and Arrhenius kinetics. It does not separate their causal effects. Cu/SiO2 E, nu, alpha, yield, hardening and surface energy remain fixed; only the specified controls change. Local spatial plastic history, the assumed thermal reference, smoothing and finite mesh resolution limit physical interpretation.',
        '', 'Mechanical XDMF files contain displacement in metres, stress components in Pa and total stored elastic energy density in J/m³, on reference coordinates normalized by 500 nm. Phase contours are phi=0.5, with z measured from the Cu bottom. No bonding/contact event is inferred.']
    (out/'REVIEW.md').write_text('\n'.join(lines)+'\n')
    print(out/'study_overview.png')


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder');review(p.parse_args().folder)
