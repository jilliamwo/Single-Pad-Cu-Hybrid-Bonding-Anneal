"""Whole derivative chain at the original graph/mesh edge, plus width sensitivity."""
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
from regularized_history_force import RegularizedHistoryForce
from frozen_history_force import chemical_potential_field


def main():
    g=ReferenceGeometry();mesh=create_baseline_mesh(g,8,8)
    cu=replace(cu_at_250C(),T_ref_K=295.15);dielectric=replace(sio2_dielectric(),T_ref_K=295.15);law=BilinearPlasticity()
    initial=solve(None,mesh,cu,523.15,g.L0_m,.5,.993,geometry=g,material_dielectric=dielectric,plasticity_cu=law,load_steps=4)
    engine=CohortMechanics(mesh,g,cu,dielectric,523.15,law,initial)
    original_history=initial.plastic_state.snapshot()
    from frozen_yield_audit import frozen_yield_audit
    native_yield=frozen_yield_audit(replace(initial,cohorts=engine.groups),cu,523.15,law)
    assert native_yield['max_original_yield_excess_Pa']<1.
    radii=np.linspace(0,.5,41);height=np.full_like(radii,g.cu_top)
    phase_mesh=dm.create_rectangle(MPI.COMM_WORLD,[[0.,0.],[.5,1.1]],[20,44]);V=fem.functionspace(phase_mesh,('Lagrange',1))
    phi=fem.Function(V);phi.interpolate(lambda x:.5*(1-np.tanh((x[1]-.993)/.014)))
    transfer=ColumnMassTransfer(phi,radii);r=ufl.SpatialCoordinate(phase_mesh)[0]
    integral=lambda expression:float(fem.assemble_scalar(fem.form(expression*r*ufl.dx)))
    direction=fem.Function(V);direction.interpolate(lambda x:np.cos(7*x[0])*(1+.2*x[1]))
    direction.x.array[:]-=integral(direction)/integral(fem.Constant(phase_mesh,1.))
    cases=[]
    for width in (.1,.2,.4):
        print(f'Full derivative at original graph, smoothing half-width={width} nm',flush=True)
        model=RegularizedHistoryForce(engine,transfer.projector,height,half_width_nm=width)
        result,gradient=model.evaluate(phi.x.array);slope=float(gradient@direction.x.array)
        assert abs(slope)>1e-20
        scale=2*np.pi*g.L0_m**3*1.7/(5e-9)
        force=chemical_potential_field(V,gradient,physical_energy_scale_J=scale)
        np.testing.assert_allclose(integral(force*direction)*scale,slope,rtol=1e-10,atol=1e-28)
        assert np.any(result.cohorts[-1].weight.x.array>0)
        assert not np.any(result.cohorts[-1].state.strain.x.array) and not np.any(result.cohorts[-1].state.equivalent_strain.x.array)
        errors=[]
        for step in (1e-4,1e-5,1e-6):
            energies=[]
            for sign in (-1,1):
                candidate,_=model.evaluate(phi.x.array+sign*step*direction.x.array)
                energies.append(candidate.stats['total_stored_elastic_energy_J'])
                np.testing.assert_allclose(candidate.stats['Cu_volume_m3'],result.stats['Cu_volume_m3'],rtol=1e-10,atol=0)
            finite=(energies[1]-energies[0])/(2*step)
            errors.append({'step':step,'relative_error':abs(finite-slope)/abs(slope)})
        assert errors[-1]['relative_error']<1e-3
        # Advance above and below the original graph, then return: no hidden
        # accumulated state in this explicitly frozen spatial material model.
        for offset in (-.001,.001):model.evaluate(phi.x.array+offset)
        restored,restored_gradient=model.evaluate(phi.x.array)
        np.testing.assert_allclose(restored.stats['total_stored_elastic_energy_J'],result.stats['total_stored_elastic_energy_J'],rtol=1e-12,atol=0)
        np.testing.assert_allclose(restored_gradient,gradient,rtol=1e-12,atol=1e-28)
        from frozen_yield_audit import frozen_yield_audit
        yield_audit=frozen_yield_audit(result,cu,523.15,law)
        cases.append({'half_width_nm':width,'directional_derivative_J':slope,'finite_differences':errors,
            'initial_smoothed_FEA_energy_J':result.stats['total_stored_elastic_energy_J'],'original_yield_audit':yield_audit})
    for a,b in zip(original_history,initial.plastic_state.snapshot()):np.testing.assert_array_equal(a,b)
    report={'passed':True,'native_yield_audit':native_yield,'cases':cases,'checks':['original graph accepted at cell edge','mass-conserving full-chain finite differences',
        'consistent chemical potential virtual work','initially empty cells use zero reference/plastic histories','crossing and returning preserves frozen state'],
        'scope':'Conservative C1 smoothing with explicit virgin-history elastic spatial extension. Width sensitivity is not physical calibration or convergence.'}
    Path('new/verification_results/regularized_transfer.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':main()
