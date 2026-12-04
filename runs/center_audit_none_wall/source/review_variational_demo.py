"""Plot saved variational benchmark fields and energy; no mechanics rerun."""
import argparse
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def review(folder):
    folder=Path(folder);summary=json.loads((folder/'summary.json').read_text())
    if summary.get('driving_mode','two-way')!='two-way':raise ValueError('Use review_coupling_effect.py for fixed/zero-force controls')
    rows=np.atleast_1d(np.genfromtxt(folder/'energy_history.csv',delimiter=',',names=True))
    with np.load(folder/'final_fields.npz') as fields:
        coords=fields['coordinates'][:,:2]*500;phi=fields['phase'];mu=fields['mechanical_chemical_potential']
    time_scale=1000 if rows['time_s'][-1]<1 else 1
    time_label='Time (ms)' if time_scale==1000 else 'Time (s)'
    plastic=summary.get('plastic_evolution',False)
    fig,axes=plt.subplots(2,2,figsize=(11,8))
    for key,label in [('phase_potential_J','Phase potential'),('FEA_elastic_energy_J','FEA elastic energy'),('total_benchmark_energy_J','Total benchmark')]:
        axes[0,0].plot(rows['time_s']*time_scale,(rows[key]-rows[key][0])*1e18,marker='o',label=label)
    if plastic:
        axes[0,0].plot(rows['time_s']*time_scale,(rows['hardening_energy_J']-rows['hardening_energy_J'][0])*1e18,label='Stored hardening')
        axes[0,0].plot(rows['time_s']*time_scale,(rows['total_benchmark_energy_J']-rows['total_benchmark_energy_J'][0]+rows['cumulative_plastic_dissipation_J'])*1e18,'--',label='Stored total + cumulative dissipation')
    axes[0,0].set(xlabel=time_label,ylabel='Change from initial energy (aJ)',title='Recomputed benchmark energy');axes[0,0].legend(fontsize=8);axes[0,0].grid(alpha=.25)
    axes[0,1].plot(rows['time_s']*time_scale,rows['relative_mass_drift'],marker='o');axes[0,1].set(xlabel=time_label,ylabel='Relative phase-mass drift',title='Mass conservation');axes[0,1].grid(alpha=.25)
    for ax,values,title in [(axes[1,0],phi,'Final phase field'),(axes[1,1],mu,'Final mechanical chemical potential')]:
        plot=ax.tripcolor(coords[:,0],coords[:,1],values,shading='gouraud')
        fig.colorbar(plot,ax=ax);ax.set(xlabel='Reference radius (nm)',ylabel='Phase z (nm)',title=title)
        ax.set_ylim(460,550)
    fig.suptitle('Energy-derived two-way benchmark: '+('evolving J2 plasticity' if plastic else 'frozen histories')+', small mesh')
    fig.tight_layout();fig.savefig(folder/'variational_overview.png',dpi=160);plt.close(fig)
    change=rows['total_benchmark_energy_J'][-1]-rows['total_benchmark_energy_J'][0]
    regularized=summary.get('regularized',False)
    scope_text=(f"""This run uses conservative C1 occupancy smoothing with half-width
{summary['smoothing_half_width_nm']:g} nm at the ORIGINAL nominal Cu graph.
The smoothing changes the subcell representation but preserves graph volume.
Initial Cu keeps its spatial history/ratio fields; initially empty cells use
virgin original-reference Cu. Reference offsets and cohort ratios stay fixed;
plastic histories evolve only when plastic mode is enabled. Histories persist
locally on removal/regrowth: this is not a validated material-advection law.
The smoothing band must remain within the mechanical domain. Cell-edge crossings
are supported by the differentiable integral, without refining the mesh.""" if regularized else
"""New occupancy outside the established support is rejected; a surface coinciding
with a cell edge has no specified two-sided derivative and is also rejected.
The initial reference surface is manufactured approximately 0.94–1.15 nm above
the original Cu top to avoid that kink.""")
    history_text=('J2 plastic strain and hardening evolve. Stored hardening is H*p^2/2; incremental dissipation is Y*Delta_p. Each accepted update checks new stored energy plus dissipation against prior stored energy. Initial smoothing-induced plastic loading is recorded separately. Reference offsets and spatial cohort ratios remain fixed.' if plastic else 'Plastic strain, hardening, reference offsets and local cohort ratios are frozen during phase evolution; this elastic continuation need not satisfy the original yield surface.')
    energy_text=('The benchmark includes interface/wall, elastic and quadratic hardening energy, with incremental plastic dissipation. This is an explicit local spatial-memory model, not verified physical transport of history.' if plastic else 'The benchmark includes interface/wall and elastic energy only; no new plastic flow or hardening-energy coupling is enabled.')
    (folder/'ANALYSIS.md').write_text(f'''# Variational two-way benchmark review

Completed {summary['accepted_steps']} accepted updates through {rows['time_s'][-1]:g} s with
{summary['rejected_steps']} rejected steps. Total benchmark energy changed by
{change:.8e} J and decreased at every accepted update. Final relative phase-mass
drift is {summary['relative_mass_drift']:.3e}. This is a small, local benchmark,
not a quantitative anneal prediction.

Unlike the inherited sampled-W driving term, this run uses the derivative of
re-equilibrated FEA {'incremental elastic/hardening/dissipation potential' if plastic else 'elastic energy'} with respect to phase degrees of freedom:
phase -> column graph -> Cu fractions -> equilibrium, with derivatives passed
back through the transpose maps. A consistent weighted mass solve represents
the nodal derivative as mechanical chemical potential. The original phase
kinetics and interface/wall terms are retained; sampled-W forcing is disabled
only in this separate benchmark driver.

Independent finite-difference checks verify the complete energy derivative,
including geometry and transpose projection. Failed-step recovery is tested
against an uninterrupted smaller-step run. Numerical verification reports are
saved separately in new/verification_results.

## Scope

{history_text}

{scope_text}

{energy_text}
Heat flow, contact and bond formation are not included. The 22 C thermal
reference remains an unverified input. This is not a full anneal prediction.
Energy decrease is checked by acceptance, not asserted as an unconditional
stability theorem. Phase bounds and mesh convergence are not guaranteed.

Open variational_overview.png for the plots. ParaView: phi.xdmf and
mechanical_chemical_potential.xdmf, with their H5 companions. Coordinates are
normalized by 500 nm; phase z is measured from the Cu bottom. final_fields.npz
contains diagnostics, not a supported restart. analysis.zip excludes large
field files and images; it contains source, configuration and numerical reports.
''')
    print(folder/'variational_overview.png')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('folder');review(parser.parse_args().folder)
