"""Small Cartesian sinusoidal-interface relaxation versus Mullins' B*k^4 rate.

Uses the production phase residual with only its cylindrical weight disabled.
No wall, mechanics or fitting; this tests the normalization of surface kinetics.
"""
import json
from pathlib import Path
from dataclasses import replace
import math
import numpy as np
import ufl
from mpi4py import MPI
from dolfinx import fem,mesh as dm
from dolfinx.fem.petsc import NonlinearProblem
from basix.ufl import element,mixed_element
from model_config import smoke_config
from phase_field_solver import residual


def main():
    config=replace(smoke_config(),wall_energy_J_m2=0.,energy_normalization='physical_v1')
    L0=500e-9;length=.5;height=.2;eps=config.interface_width_nm/500.;k=2*np.pi/length
    mesh=dm.create_rectangle(MPI.COMM_WORLD,[[0.,0.],[length,height]],[60,80])
    P=element('Lagrange',mesh.basix_cell(),1);V=fem.functionspace(mesh,P);M=fem.functionspace(mesh,mixed_element([P,P]))
    u=fem.Function(M);old=fem.Function(M);zero=fem.Function(V)
    u.sub(0).interpolate(lambda x:.5*(1-np.tanh((x[1]-(height/2+.001*np.cos(k*x[0])))/(np.sqrt(2)*eps))))
    old.x.array[:]=u.x.array;step=2.5;dt=fem.Constant(mesh,step)
    F=residual(config,u,old,zero,dt,ufl.Measure('ds',domain=mesh),axisymmetric=False)
    problem=NonlinearProblem(F,u,petsc_options_prefix='wave_',petsc_options={'snes_type':'newtonls','snes_rtol':1e-10,'snes_atol':1e-12,'snes_max_it':40,'ksp_type':'preonly','pc_type':'lu'})
    phi=fem.Function(V);phi.interpolate(u.sub(0));x=ufl.SpatialCoordinate(mesh)
    moment=fem.form(2/length*phi*ufl.cos(k*x[0])*ufl.dx);mass=fem.form(phi*ufl.dx)
    amplitudes=[float(fem.assemble_scalar(moment))];m0=float(fem.assemble_scalar(mass));times=[0.];drifts=[0.]
    for i in range(20):
        problem.solve();assert problem.solver.getConvergedReason()>0
        phi.interpolate(u.sub(0));amplitudes.append(float(fem.assemble_scalar(moment)));times.append((i+1)*step)
        drifts.append((float(fem.assemble_scalar(mass))-m0)/m0)
        old.x.array[:]=u.x.array;old.x.scatter_forward()
    T=config.temperature_C+273.15;Ds=.26e-4*math.exp(-20.7*4184/(8.314462618*T))
    B=config.diffusivity_factor*Ds*.30e-9*1.7*1.18e-29/(1.380649e-23*T)
    expected=B*(k/L0)**4
    measured=-float(np.polyfit(times,np.log(np.array(amplitudes)/amplitudes[0]),1)[0])
    error=abs(measured/expected-1)
    report={'passed':bool(error<.1 and max(abs(np.array(drifts)))<1e-10),'expected_decay_rate_per_s':expected,
            'measured_decay_rate_per_s':measured,'relative_rate_error':error,'tolerance':.1,
            'maximum_relative_mass_drift':float(max(abs(np.array(drifts)))),'time_s':times,'amplitude_dimless':amplitudes,
            'mesh':[60,80],'dt_s':step,'scope':'Small-slope finite-width Cartesian test using production residual; 10% gate allows finite-width/spatial/time errors. No physical diffusivity validation or full convergence claim.'}
    Path('new/verification_results/surface_relaxation.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2));assert report['passed']


if __name__=='__main__':main()
