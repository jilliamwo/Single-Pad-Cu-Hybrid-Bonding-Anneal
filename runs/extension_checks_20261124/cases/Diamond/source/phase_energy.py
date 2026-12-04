"""Variational audit of the implemented phase functional, in normalized units.

The planar interfacial integral is epsilon/2 in normalized coordinates.
Corrected coupled physical conversion is defined in phase_normalization.py.

This is the potential whose frozen-W variation yields the existing chemical
potential equation. It is NOT the positive stored energy of the cohort FEA.
"""
import math
import ufl
from dolfinx import fem


def phase_potential(config,phi,W,ds):
    r=ufl.SpatialCoordinate(phi.ufl_domain())[0]
    dx=ufl.Measure('dx',domain=phi.ufl_domain())
    eps=config.interface_width_nm/500.
    a=3/math.sqrt(2);b=config.interface_width_nm*1e-9/1.7
    h=10*phi**3-15*phi**4+6*phi**5
    wall=-.5*eps*(config.wall_energy_J_m2/1.7)*(3*phi**2-2*phi**3)
    return (a*(phi**2*(1-phi)**2+.5*eps**2*ufl.inner(ufl.grad(phi),ufl.grad(phi)))-b*h*W)*r*dx+wall*r*ds(1)


class PhaseEnergyAudit:
    def __init__(self,config,current,old,W,ds,rate):
        phi,mu=ufl.split(current);previous,_=ufl.split(old)
        r=ufl.SpatialCoordinate(current.function_space.mesh)[0]
        self.before=fem.form(phase_potential(config,previous,W,ds))
        self.after=fem.form(phase_potential(config,phi,W,ds))
        self.dissipation=fem.form(rate*16*previous**2*(1-previous)**2*ufl.inner(ufl.grad(mu),ufl.grad(mu))*r*ufl.dx)

    def before_refresh(self,dt):
        assemble=lambda form:float(fem.assemble_scalar(form))
        return assemble(self.before),assemble(self.after),dt*assemble(self.dissipation)

    def after_refresh(self,values):
        before,frozen,dissipation=values
        refreshed=float(fem.assemble_scalar(self.after))
        refresh_work=refreshed-frozen
        defect=frozen-before+dissipation
        return {'potential_before':before,'potential_after_phase_frozen_W':frozen,
            'potential_after_W_refresh':refreshed,'diffusive_dissipation_dt':dissipation,
            'W_refresh_potential_change':refresh_work,'phase_step_energy_defect':defect,
            'partition_residual':refreshed-before+dissipation-refresh_work-defect}
