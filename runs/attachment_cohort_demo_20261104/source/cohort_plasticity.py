"""Experimental spatial Cu cohorts: independent reference and J2 histories.

Uniform strain within each cell, separate stresses and stored energies. No
history averaging or material advection. All inputs are copied before solving.
"""
from dataclasses import dataclass
import numpy as np
import ufl
from dolfinx import fem
from dolfinx.fem.petsc import NonlinearProblem
from plasticity import PlasticState, radial_return


def copy_field(source, name=None):
    target=fem.Function(source.function_space, name=name or source.name)
    target.x.array[:]=source.x.array
    target.x.scatter_forward()
    return target


@dataclass
class FECohort:
    weight: object
    offset: object
    state: PlasticState

    def copy(self):
        return FECohort(copy_field(self.weight),copy_field(self.offset),
            PlasticState(copy_field(self.state.strain),copy_field(self.state.equivalent_strain)))


def solve_cohorts(V,eps,cu,dielectric,law,bcs,measure,occupancy,dielectric_mask,
                  constituents,initial_displacement,groups):
    """One fixed-temperature equilibrium; histories commit only after convergence."""
    if not groups or initial_displacement is None:
        raise ValueError('Cohort continuation requires groups and displacement')
    mesh=V.mesh
    if mesh.comm.size!=1:raise ValueError('Cohort prototype requires one rank')
    total=np.zeros_like(occupancy.x.array)
    for group in groups:
        for field in (group.weight,group.offset,group.state.strain,group.state.equivalent_strain):
            if field.function_space.mesh is not mesh or not np.all(np.isfinite(field.x.array)):
                raise ValueError('Cohort fields must be finite and share the mechanics mesh')
        if np.any(group.weight.x.array<0) or group.weight.x.array.shape!=total.shape:
            raise ValueError('Cohort weights must be nonnegative DG0 cell fractions')
        total+=group.weight.x.array
    if not np.allclose(total,occupancy.x.array,rtol=0,atol=1e-12):
        raise ValueError('Cohort fractions must sum to occupancy')
    groups=tuple(group.copy() for group in groups)
    u=fem.Function(V,name="displacement_dimless")
    u.x.array[:]=initial_displacement.x.array
    u.x.scatter_forward()
    C=lambda e:2*cu.lame_mu_Pa*e+cu.lame_lambda_Pa*ufl.tr(e)*ufl.Identity(3)
    Cd=lambda e:2*dielectric.lame_mu_Pa*e+dielectric.lame_lambda_Pa*ufl.tr(e)*ufl.Identity(3)
    thermal=constituents['theta_cu']*ufl.Identity(3)
    ed=eps(u)-constituents['theta_dielectric']*ufl.Identity(3)
    background=dielectric_mask*Cd(ed)+constituents['void']*constituents['void_E']*eps(u)
    stress=background; updates=[]
    H=law.hardening_modulus(cu.E_Pa)
    for group in groups:
        state=group.state
        active=ufl.conditional(ufl.gt(group.weight,0),1.,0.)
        s,dep,dp=radial_return(eps(u)-thermal-group.offset-state.strain,C,cu.lame_mu_Pa,
            state.equivalent_strain,law.yield_stress_Pa,H,active)
        stress+=group.weight*s
        updates.append((state.strain+dep,state.equivalent_strain+dp))
    r=ufl.SpatialCoordinate(mesh)[0]
    F=ufl.inner(stress,eps(ufl.TestFunction(V)))/cu.E_Pa*r*measure
    problem=NonlinearProblem(F,u,bcs=bcs,petsc_options_prefix='cohort_',petsc_options={
        'snes_type':'newtonls','snes_linesearch_type':'bt','snes_rtol':1e-9,
        'snes_atol':1e-11,'snes_stol':1e-12,'snes_max_it':60,
        'snes_error_if_not_converged':True,'ksp_type':'preonly','pc_type':'lu',
        'pc_factor_mat_solver_type':'mumps','mat_mumps_icntl_14':100,'ksp_error_if_not_converged':True})
    problem.solve()
    if problem.solver.getConvergedReason()<=0:raise RuntimeError('Cohort equilibrium did not converge')
    u.x.scatter_forward()
    # Evaluate all candidate histories before mutating any accepted expressions.
    candidates=[]
    for group,(ep,p) in zip(groups,updates):
        fields=[]
        for source,expression in ((group.state.strain,ep),(group.state.equivalent_strain,p)):
            f=fem.Function(source.function_space)
            f.interpolate(fem.Expression(expression,f.function_space.element.interpolation_points))
            f.x.scatter_forward()
            if not np.all(np.isfinite(f.x.array)):raise RuntimeError('Nonfinite cohort history')
            fields.append(f)
        if np.any(fields[1].x.array<group.state.equivalent_strain.x.array-1e-13):
            raise RuntimeError('Cohort accumulated plastic strain decreased')
        candidates.append(PlasticState(*fields))
    stress=background;Wcu=0.;pmax=0.;violation=0.
    for group,state in zip(groups,candidates):
        group.state=state
        elastic=eps(u)-thermal-group.offset-state.strain
        s=C(elastic);stress+=group.weight*s
        Wcu+=group.weight*.5*ufl.inner(s,elastic)
        Q=state.equivalent_strain.function_space
        active=fem.Function(Q);active.interpolate(fem.Expression(group.weight,Q.element.interpolation_points))
        mask=active.x.array>0
        pmax=max(pmax,float(np.max(state.equivalent_strain.x.array[mask],initial=0.)))
        q=fem.Function(Q)
        q.interpolate(fem.Expression(ufl.sqrt(1.5*ufl.inner(ufl.dev(s),ufl.dev(s)))-law.yield_stress_Pa-H*state.equivalent_strain,Q.element.interpolation_points))
        violation=max(violation,float(np.max(q.x.array[mask],initial=0.)))
    constituents['cu_energy']=Wcu
    constituents['energy']=Wcu+dielectric_mask*.5*ufl.inner(Cd(ed),ed)+constituents['void']*.5*constituents['void_E']*ufl.inner(eps(u),eps(u))
    history=[{'load_factor':1.,'newton_iterations':int(problem.solver.getIterationNumber()),
        'snes_reason':int(problem.solver.getConvergedReason()),'max_equivalent_plastic_strain':pmax,
        'max_yield_violation_Pa':violation,'cohort_count':len(groups)}]
    return u,stress,groups,history
