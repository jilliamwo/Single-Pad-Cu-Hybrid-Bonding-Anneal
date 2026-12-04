"""Physical normalization of the existing dimensionless phase functional.

For q=.5*(1-tanh(z/(sqrt(2)*eps))), integral a*(f+.5 eps² q'²) dz
=eps/2, and integral 16*q²*(1-q)² dz=8*eps/(3*sqrt(2)).
The physical_v1 energy density scale is therefore 2*gamma/eps.
The existing kinetic_rate already produces B=Ds*factor*delta*gamma*Omega/kBT;
it must NOT be doubled when fixing the mechanical/phase energy balance.
"""
import math

VERSIONS=('legacy_half_energy','physical_v1')


def energy_scale(config,L0_m=500e-9):
    version=getattr(config,'energy_normalization','legacy_half_energy')
    if version not in VERSIONS:raise ValueError('Unknown energy normalization')
    factor=2. if version=='physical_v1' else 1.
    return factor*2*math.pi*L0_m**3*1.7/(config.interface_width_nm*1e-9)


def metadata(config):
    corrected=config.energy_normalization=='physical_v1'
    return {'version':config.energy_normalization,'phase_energy_scale_J':energy_scale(config),
            'nominal_surface_energy_J_m2':1.7,'planar_surface_energy_J_m2':1.7 if corrected else .85,
            'wall_energy_magnitude_scale':1. if corrected else .5,
            'kinetic_rate_changed':False,
            'scope':'Planar-interface and sharp-interface kinetic normalization; not validation of diffusivity, material properties, or physical history transport.'}
