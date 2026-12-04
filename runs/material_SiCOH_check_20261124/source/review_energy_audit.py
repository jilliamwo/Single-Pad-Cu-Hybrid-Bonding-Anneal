"""Review/plot a saved energy audit without rerunning FEniCS."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def review(folder):
    folder=Path(folder);report=json.loads((folder/'comparison.json').read_text())
    fig,axes=plt.subplots(2,2,figsize=(12,8));lines=[]
    colors={'frozen':'black','stress_free_at_attachment':'tab:blue','nearest_cu_strain':'tab:orange'}
    for case in report['cases']:
        data=np.atleast_1d(np.genfromtxt(folder/case['folder']/'phase_energy_history.csv',delimiter=',',names=True))
        label=f"{case['case']}, dt={case['dt_s']:g} s";style='-' if case['dt_s']==.025 else '--'
        values=[data['potential_after_W_refresh']-data['potential_before'][0],
            np.cumsum(data['diffusive_dissipation_dt']),np.cumsum(data['W_refresh_potential_change']),
            np.cumsum(data['phase_step_energy_defect'])]
        for ax,value in zip(axes.flat,values):
            ax.plot(data['time_s'],value,style,color=colors[case['case']],label=label)
        lines.append(f"| {case['case']} | {case['dt_s']:g} | {case['phase_energy_defect_sum']:.6g} | {case['phase_refresh_change_sum']:.6g} | {case['plastic_endpoint_work_sum_J']:.6g} |")
    for ax,title in zip(axes.flat,['Phase potential change','Accumulated diffusive dissipation','Potential change from W refresh','Accumulated phase-step energy defect']):
        ax.set_title(title);ax.set_xlabel('Simulated time (s)');ax.set_ylabel('Normalized functional units');ax.grid(alpha=.25);ax.ticklabel_format(axis='y',style='sci',scilimits=(0,0))
    axes[0,0].legend(fontsize=7)
    fig.suptitle('Small-mesh coupling audit: separate phase potential and FEA energy budgets')
    fig.tight_layout();fig.savefig(folder/'energy_audit.png',dpi=160);plt.close(fig)
    text='''# Coupled energy audit review

The implemented phase chemical potential is the variation of a frozen-W
potential with a **negative** mechanical term, -b h(phi) W. The independent
finite-difference test verifies bulk, gradient, wall and mechanical signs against
the actual residual. This is not the positive stored elastic energy of the FEA.
It must not be added to the FEA energy or plastic work as a total-energy balance.

The audit separates phase evolution with fixed W, diffusive dissipation,
finite-step energy defect, and the change caused by refreshing W after mechanics.
The partition residual checks bookkeeping; it is not a separate conservation law.
No unconditional energy-stability theorem is assumed for the time integrator.

| Case | dt (s) | Phase defect sum (normalized) | W-refresh change (normalized) | Endpoint plastic work (J) |
|---|---:|---:|---:|---:|
'''+ '\n'.join(lines)+'''

Six cases completed on mechanics 8-by-8 per main layer and phase 20-by-44,
through 0.05 s. The two timestep settings also change mechanics update cadence;
this is a combined temporal sensitivity check, not an isolated phase-order study.
These coarse results are not quantitative anneal predictions or proof of a
physical attachment law. The positive dissipation term does not by itself prove
that the full coupled model dissipates a common physical free energy.

## What this establishes

- Phase energy accounting now runs end to end alongside elastic transfer and
  plastic-work accounting, for both birth-reference hypotheses.
- Accepted steps alone appear in the phase audit; retry equivalence is tested.
- The current W-based forcing is an inherited driving prescription. A common
  total-energy derivative through geometry transfer and history evolution has
  not been established. Do not fix this by simply reversing its sign or adding
  plastic work to W.

The next implementation should derive the mechanical phase force from an
explicit transport/reference-state rule and test its directional derivative
against total energy. Existing calibrated results remain the reference comparison.

View energy_audit.png for the normalized phase budgets. Each case also contains
phi.xdmf and mechanical_energy.xdmf, with their H5 companions, for ParaView.
'''
    (folder/'ANALYSIS.md').write_text(text)
    print(folder/'ANALYSIS.md');print(folder/'energy_audit.png')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('folder');review(parser.parse_args().folder)
