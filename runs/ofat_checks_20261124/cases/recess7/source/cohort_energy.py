"""Stored-energy bookkeeping for cohort transfer, not a dissipation balance."""
import numpy as np
import ufl
from dolfinx import fem
from thermoelastic_solver import axisymmetric_strain


def energy_expression(groups,u,material,temperature):
    r=ufl.SpatialCoordinate(u.function_space.mesh)[0]
    strain=axisymmetric_strain(u,r)
    thermal=material.alpha_1_K*(temperature-material.T_ref_K)*ufl.Identity(3)
    energies=[]
    for group in groups:
        elastic=strain-thermal-group.offset-group.state.strain
        stress=2*material.lame_mu_Pa*elastic+material.lame_lambda_Pa*ufl.tr(elastic)*ufl.Identity(3)
        energies.append(group.weight*.5*ufl.inner(stress,elastic))
    return energies


def transfer_energy_budget(engine,occupancy,prepared,result):
    """Partition geometry transfer at fixed old displacement, then relaxation.

    The removed fraction follows the adapter's proportional local removal rule.
    Added energy includes the chosen birth reference. Neither change is plastic
    work: open-system transport, chemical energy and dissipation are not closed.
    """
    r=ufl.SpatialCoordinate(engine.mesh)[0]
    dx=ufl.dx(metadata={'quadrature_degree':4})
    scale=2*np.pi*engine.g.L0_m**3
    integral=lambda expr:float(fem.assemble_scalar(fem.form(expr*r*dx)))*scale
    old=energy_expression(engine.groups,engine.result.u_dimless_field,engine.cu,engine.temperature)
    prepared_energy=energy_expression(prepared,engine.result.u_dimless_field,engine.cu,engine.temperature)
    final=energy_expression(result.cohorts,result.u_dimless_field,engine.cu,engine.temperature)
    keep=ufl.conditional(ufl.gt(engine.occupancy,0),
        ufl.min_value(engine.occupancy,occupancy)/ufl.max_value(engine.occupancy,1e-300),0.)
    before=integral(sum(old));removed=integral((1-keep)*sum(old))
    transferred=integral(sum(prepared_energy));after=integral(sum(final))
    # A newly appended cohort has zero plastic history. Existing survivors precede it.
    gained=bool(np.any(occupancy.x.array>engine.occupancy.x.array))
    added=integral(prepared_energy[-1]) if gained else 0.
    return {'Cu_energy_before_J':before,'removed_Cu_energy_at_old_displacement_J':removed,
        'added_Cu_energy_at_birth_J':added,'Cu_energy_after_transfer_at_old_displacement_J':transferred,
        'transfer_balance_residual_J':transferred-before+removed-added,
        'Cu_energy_after_equilibrium_J':after,'Cu_equilibration_energy_change_J':after-transferred,
        'final_cohort_energies_J':[integral(e) for e in final],
        'interpretation':'Stored elastic energy only. Transfer balance is bookkeeping, not total energy conservation or dissipation.'}


def plastic_increment_budget(engine,prepared,result):
    """Endpoint plastic work under an explicit quadratic hardening-energy convention.

    This is NOT a thermal heat source or an exact time-integrated work estimate.
    For backward Euler J2: sigma_new:dep = (Y+H*p_new)*dp. With
    psi_h=H*p^2/2 the remainder is Y*dp+H*dp^2/2. The last term is
    endpoint-integration excess, not extra measured physical dissipation.
    Geometry transfer precedes this fixed-fraction increment.
    """
    if len(prepared)!=len(result.cohorts):raise ValueError('Matching prepared and final cohorts required')
    r=ufl.SpatialCoordinate(engine.mesh)[0]
    dx=ufl.dx(metadata={'quadrature_degree':4});scale=2*np.pi*engine.g.L0_m**3
    integral=lambda e:float(fem.assemble_scalar(fem.form(e*r*dx)))*scale
    strain=axisymmetric_strain(result.u_dimless_field,r)
    thermal=engine.cu.alpha_1_K*(engine.temperature-engine.cu.T_ref_K)*ufl.Identity(3)
    H=engine.law.hardening_modulus(engine.cu.E_Pa);Y=engine.law.yield_stress_Pa
    rows=[]
    for old,new in zip(prepared,result.cohorts):
        if (not np.array_equal(old.weight.x.array,new.weight.x.array)
                or not np.array_equal(old.offset.x.array,new.offset.x.array)):
            raise ValueError('Plastic work requires fixed cohort fractions and reference offsets during equilibration')
        p0=old.state.equivalent_strain;p1=new.state.equivalent_strain
        dp=p1-p0;dep=new.state.strain-old.state.strain
        elastic=strain-thermal-new.offset-new.state.strain
        stress=2*engine.cu.lame_mu_Pa*elastic+engine.cu.lame_lambda_Pa*ufl.tr(elastic)*ufl.Identity(3)
        f=new.weight
        work=integral(f*ufl.inner(stress,dep))
        stored=integral(f*.5*H*(p1*p1-p0*p0))
        yield_part=integral(f*Y*dp);excess=integral(f*.5*H*dp*dp)
        rows.append({'endpoint_plastic_work_J':work,'quadratic_hardening_energy_increment_J':stored,
            'yield_resistance_work_J':yield_part,'endpoint_integration_excess_J':excess,
            'identity_residual_J':work-stored-yield_part-excess})
    totals={key:sum(row[key] for row in rows) for key in rows[0]}
    return {**totals,'cohorts':rows,
        'interpretation':'Fixed-fraction mechanics increment; assumes psi_h=H*p^2/2. Endpoint work is not exact integrated work or heat. Transport and chemical/surface energy are excluded.'}
