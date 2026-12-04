"""Envelope derivative of total FEA elastic energy at frozen cohort histories.

Vary one retained cohort fraction, replacing residual void, then re-equilibrate.
This is not a derivative through birth, removal, plastic evolution or phase maps.
"""
import json
from pathlib import Path
from dataclasses import replace
import numpy as np
import ufl
from dolfinx import fem
from thermoelastic_solver import ReferenceGeometry,cu_at_250C,sio2_dielectric,solve,axisymmetric_strain
from plasticity import BilinearPlasticity
from validate_baseline import create_baseline_mesh
from cohort_mechanics import CohortMechanics
from cohort_plasticity import copy_field


def main():
    g=ReferenceGeometry();mesh=create_baseline_mesh(g,8,8)
    cu=replace(cu_at_250C(),T_ref_K=295.15);d=replace(sio2_dielectric(),T_ref_K=295.15)
    law=BilinearPlasticity();initial=solve(None,mesh,cu,523.15,g.L0_m,.5,.993,geometry=g,material_dielectric=d,plasticity_cu=law,load_steps=4)
    engine=CohortMechanics(mesh,g,cu,d,523.15,law,initial,attachment_reference='original')
    rgrid=np.linspace(0,.5,41);base=engine.propose(rgrid,.993+engine.mapping.shift(rgrid)+.003)
    # Accepted birth/load establishes distinct cohorts. Subsequent experiments
    # deliberately freeze all plastic histories by using an unreachable yield.
    frozen_law=replace(law,yield_stress_Pa=1e30)
    def equilibrate(groups):
        occupancy=copy_field(base.occupancy)
        occupancy.x.array[:]=sum(group.weight.x.array for group in groups)
        occupancy.x.scatter_forward()
        return solve(None,mesh,cu,523.15,g.L0_m,.5,.993,geometry=g,material_dielectric=d,
            plasticity_cu=frozen_law,load_factors=[1.],initial_displacement=base.result.u_dimless_field,
            cu_occupancy=occupancy,fractional_occupancy=True,cohorts=groups,
            residual_void_E_Pa=engine.residual_void_E_Pa)
    fixed=equilibrate(base.result.cohorts);target=fixed.cohorts[-1]
    r=ufl.SpatialCoordinate(mesh)[0];strain=axisymmetric_strain(fixed.u_dimless_field,r)
    elastic=strain-cu.alpha_1_K*(523.15-cu.T_ref_K)*ufl.Identity(3)-target.offset-target.state.strain
    stress=2*cu.lame_mu_Pa*elastic+cu.lame_lambda_Pa*ufl.tr(elastic)*ufl.Identity(3)
    # Per-unit-fraction energy derivative includes the displaced void energy.
    derivative_density=.5*ufl.inner(stress,elastic)-.5*engine.residual_void_E_Pa*ufl.inner(strain,strain)
    dx=ufl.dx(metadata={'quadrature_degree':4})
    analytic=float(fem.assemble_scalar(fem.form(target.weight*derivative_density*r*dx)))*2*np.pi*g.L0_m**3
    assert abs(analytic)>1e-22
    comparisons=[]
    for h in (.01,.003,.001):
        energies=[]
        for sign in (-1,1):
            groups=[group.copy() for group in fixed.cohorts]
            groups[-1].weight.x.array[:]*=1+sign*h;groups[-1].weight.x.scatter_forward()
            result=equilibrate(groups)
            for old,new in zip(fixed.cohorts,result.cohorts):
                for a,b in zip(old.state.snapshot(),new.state.snapshot()):np.testing.assert_array_equal(a,b)
            energies.append(result.stats['total_stored_elastic_energy_J'])
        fd=(energies[1]-energies[0])/(2*h)
        comparisons.append({'fraction_scale_increment':h,'finite_difference_J':fd,'relative_error':abs(fd-analytic)/abs(analytic)})
    assert comparisons[-1]['relative_error']<1e-4
    report={'passed':True,'analytic_total_energy_directional_derivative_J':analytic,'comparisons':comparisons,
        'scope':'Elastic re-equilibration with fixed reference offsets/plastic histories, varying one cohort fraction; not a complete phase force.',
        'finding':'Derivative is intrinsic cohort elastic energy minus displaced residual-void energy, not occupancy-weighted Cu energy with an arbitrary sign.'}
    Path('new/verification_results/cohort_energy_gradient.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':main()
