"""Incremental J2 energy derivative, yield admissibility and transactional history."""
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
from regularized_plastic_force import RegularizedPlasticForce
from frozen_yield_audit import frozen_yield_audit


def main(headroom_nm=0.):
    g=ReferenceGeometry(headroom_nm=headroom_nm);mesh=create_baseline_mesh(g,8,8);cu=replace(cu_at_250C(),T_ref_K=295.15);d=replace(sio2_dielectric(),T_ref_K=295.15);law=BilinearPlasticity()
    initial=solve(None,mesh,cu,523.15,g.L0_m,.5,.993,geometry=g,material_dielectric=d,plasticity_cu=law,load_steps=4)
    engine=CohortMechanics(mesh,g,cu,d,523.15,law,initial)
    phase_mesh=dm.create_rectangle(MPI.COMM_WORLD,[[0.,0.],[.5,1.1]],[20,44]);V=fem.functionspace(phase_mesh,('Lagrange',1))
    phi=fem.Function(V);phi.interpolate(lambda x:.5*(1-np.tanh((x[1]-.993)/.014)))
    radii=np.linspace(0,.5,41);transfer=ColumnMassTransfer(phi,radii)
    model=RegularizedPlasticForce(engine,transfer.projector,np.full_like(radii,g.cu_top),half_width_nm=.2)
    snapshots=[group.state.snapshot() for group in model.groups]
    result,gradient=model.evaluate(phi.x.array)
    assert result.stats['plastic_dissipation_J']>0
    physical=frozen_yield_audit(result,cu,523.15,law)
    assert physical['max_original_yield_excess_Pa']<1.
    direction=fem.Function(V);direction.interpolate(lambda x:np.cos(7*x[0])*(1+.2*x[1]))
    r=ufl.SpatialCoordinate(phase_mesh)[0];integral=lambda f:float(fem.assemble_scalar(fem.form(f*r*ufl.dx)))
    direction.x.array[:]-=integral(direction)/integral(fem.Constant(phase_mesh,1.))
    expected=float(gradient@direction.x.array);errors=[]
    for step in (1e-4,1e-5,1e-6):
        values=[]
        for sign in (-1,1):
            candidate,_=model.evaluate(phi.x.array+sign*step*direction.x.array)
            assert frozen_yield_audit(candidate,cu,523.15,law)['max_original_yield_excess_Pa']<1.
            values.append(candidate.stats['incremental_potential_J'])
        finite=(values[1]-values[0])/(2*step);errors.append({'step':step,'relative_error':abs(finite-expected)/abs(expected)})
    assert errors[-1]['relative_error']<1e-3
    for group,snapshot in zip(model.groups,snapshots):
        for a,b in zip(group.state.snapshot(),snapshot):np.testing.assert_array_equal(a,b)
    assert model.version==0
    stats=result.stats.copy();model.accepted_gradient(result,phi.x.array)
    assert result.stats==stats
    model.commit(result);assert model.version==1
    try:model.commit(result)
    except ValueError:pass
    else:raise AssertionError('Stale material trial committed')
    again,_=model.evaluate(phi.x.array)
    assert abs(again.stats['plastic_dissipation_J'])<1e-10*again.stats['stored_benchmark_energy_J']
    for old,new in zip(result.cohorts,again.cohorts):
        assert np.all(new.state.equivalent_strain.x.array>=old.state.equivalent_strain.x.array-1e-13)
    report={'passed':True,'headroom_nm':headroom_nm,'initialization_plastic_dissipation_J':result.stats['plastic_dissipation_J'],
        'directional_derivative_J':expected,'finite_differences':errors,'original_yield_audit':physical,
        'checks':['full incremental potential derivative including hardening and dissipation','original J2 yield surface respected',
            'positive plastic loading exercised','uncommitted trials do not modify history','post-acceptance tangent preserves trial accounting',
            'stale commit rejected','same-state continuation produces negligible new dissipation'],
        'scope':'C1 geometry with explicit local spatial-memory transport assumption, quadratic hardening and Y*Delta_p rate-independent dissipation.'}
    Path('new/verification_results/'+('plastic_headroom_transfer' if headroom_nm else 'plastic_variational_transfer')+'.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser();parser.add_argument('--headroom-nm',type=float,default=0.)
    main(parser.parse_args().headroom_nm)
