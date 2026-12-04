"""Complete phase DOF -> graph -> occupancy -> equilibrated FEA derivative test."""
import json
from pathlib import Path
from dataclasses import replace
import numpy as np
import ufl
from dolfinx import fem,mesh as dm
from mpi4py import MPI
from thermoelastic_solver import ReferenceGeometry,cu_at_250C,sio2_dielectric,solve
from plasticity import BilinearPlasticity
from validate_baseline import create_baseline_mesh
from cohort_mechanics import CohortMechanics
from column_mass_transfer import ColumnMassTransfer
from frozen_history_force import FrozenHistoryForce,chemical_potential_field


def main():
    g=ReferenceGeometry();mesh=create_baseline_mesh(g,8,8)
    cu=replace(cu_at_250C(),T_ref_K=295.15);d=replace(sio2_dielectric(),T_ref_K=295.15);law=BilinearPlasticity()
    initial=solve(None,mesh,cu,523.15,g.L0_m,.5,.993,geometry=g,material_dielectric=d,plasticity_cu=law,load_steps=4)
    engine=CohortMechanics(mesh,g,cu,d,523.15,law,initial,attachment_reference='original')
    radii=np.linspace(0,.5,41);height=g.cu_top+.002+.0003*np.cos(4*radii)
    engine.commit(engine.propose(radii,height-1+engine.mapping.shift(radii)))
    phase_mesh=dm.create_rectangle(MPI.COMM_WORLD,[[0.,0.],[.5,1.1]],[20,44])
    V=fem.functionspace(phase_mesh,('Lagrange',1));phi=fem.Function(V)
    phi.interpolate(lambda x:.5*(1-np.tanh((x[1]-.995)/.014)))
    transfer=ColumnMassTransfer(phi,radii);model=FrozenHistoryForce(engine,transfer.projector,height)
    baseline,gradient=model.evaluate(phi.x.array)
    scale=2*np.pi*g.L0_m**3*1.7/(5e-9)
    mu=chemical_potential_field(V,gradient,physical_energy_scale_J=scale)
    r=ufl.SpatialCoordinate(phase_mesh)[0];integrate=lambda e:float(fem.assemble_scalar(fem.form(e*r*ufl.dx)))
    direction=fem.Function(V);direction.interpolate(lambda x:np.cos(7*x[0])*(1+.2*x[1]))
    direction.x.array[:]-=integrate(direction)/integrate(fem.Constant(phase_mesh,1.))
    expected=float(gradient@direction.x.array)
    np.testing.assert_allclose(integrate(mu*direction)*scale,expected,rtol=1e-10,atol=1e-28)
    errors=[]
    for step in (1e-4,3e-5,1e-5):
        energies=[]
        for sign in (-1,1):
            result,_=model.evaluate(phi.x.array+sign*step*direction.x.array)
            energies.append(result.stats['total_stored_elastic_energy_J'])
        fd=(energies[1]-energies[0])/(2*step)
        errors.append({'step':step,'finite_difference_J':fd,'relative_error':abs(fd-expected)/abs(expected)})
    assert errors[-1]['relative_error']<1e-3
    # Use the actual pulled-back force for a constrained descent demonstration.
    descent=-mu.x.array.copy();descent-=integrate(mu*-1)/integrate(fem.Constant(phase_mesh,1.))
    descent/=np.max(np.abs(descent));slope=float(gradient@descent)
    assert slope<0
    energy0=baseline.stats['total_stored_elastic_energy_J'];step=1e-4
    for attempt in range(12):
        try:
            candidate,_=model.evaluate(phi.x.array+step*descent)
            energy1=candidate.stats['total_stored_elastic_energy_J']
            if energy1<=energy0+1e-4*step*slope:break
        except ValueError:pass
        step*=.5
    else:raise AssertionError('No admissible energy-decreasing phase perturbation')
    varied=fem.Function(V);varied.x.array[:]=step*descent
    assert abs(integrate(varied))<1e-14
    report={'passed':True,'directional_derivative_J':expected,'finite_differences':errors,
        'descent':{'step':step,'energy_before_J':energy0,'energy_after_J':energy1,'phase_mass_change_without_2pi':integrate(varied)},
        'scope':'Differentiable frozen-history retained-mixture benchmark. Descent is an optimization step, not annealing time integration.',
        'checks':['full phase-to-equilibrated-FEA directional derivative','consistent chemical potential preserves virtual work',
            'mass-conserving force-driven perturbation lowers re-equilibrated FEA energy']}
    Path('new/verification_results/variational_transfer.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':main()
