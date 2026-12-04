"""Check frozen-history elastic states against the original Cu yield surface.

This reports overstress; it does not perform a return mapping or alter state.
"""
import numpy as np
import ufl
from dolfinx import fem
from thermoelastic_solver import axisymmetric_strain


def frozen_yield_audit(result,cu,temperature,law):
    mesh=result.u_dimless_field.function_space.mesh
    template=result.cohorts[0].state
    strain=fem.Function(template.strain.function_space)
    strain.interpolate(fem.Expression(axisymmetric_strain(result.u_dimless_field,ufl.SpatialCoordinate(mesh)[0]),strain.function_space.element.interpolation_points))
    total=strain.x.array.reshape(-1,3,3);thermal=cu.alpha_1_K*(temperature-cu.T_ref_K)*np.eye(3)
    H=law.hardening_modulus(cu.E_Pa);maximum=0.;active_count=0;over_count=0
    for group in result.cohorts:
        ee=total-thermal-group.offset.x.array.reshape(-1,3,3)-group.state.strain.x.array.reshape(-1,3,3)
        stress=2*cu.lame_mu_Pa*ee+cu.lame_lambda_Pa*np.trace(ee,axis1=1,axis2=2)[:,None,None]*np.eye(3)
        dev=stress-np.trace(stress,axis1=1,axis2=2)[:,None,None]*np.eye(3)/3
        excess=np.sqrt(1.5*np.sum(dev*dev,axis=(1,2)))-law.yield_stress_Pa-H*group.state.equivalent_strain.x.array
        weights=fem.Function(template.equivalent_strain.function_space)
        weights.interpolate(fem.Expression(group.weight,weights.function_space.element.interpolation_points))
        active=weights.x.array>1e-12
        maximum=max(maximum,float(np.max(excess[active],initial=0.)))
        active_count+=int(active.sum());over_count+=int(np.count_nonzero(active&(excess>1.)))
    return {'max_original_yield_excess_Pa':maximum,'active_cohort_quadrature_points':active_count,
        'cohort_quadrature_points_above_yield_plus_1Pa':over_count,
        'interpretation':'Frozen elastic benchmark checked against original Cu J2 law; not a return-map consistency diagnostic or volume fraction.'}
