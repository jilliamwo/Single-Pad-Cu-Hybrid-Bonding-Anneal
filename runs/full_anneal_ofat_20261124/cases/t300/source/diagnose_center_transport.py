"""Bounded phase-only audit: a planar interface must not develop a radial pit."""
import argparse,json
from pathlib import Path
from dataclasses import replace
import numpy as np
import ufl
from mpi4py import MPI
from dolfinx import fem,mesh as dm
from dolfinx.fem.petsc import NonlinearProblem
from basix.ufl import element,mixed_element
from model_config import smoke_config
from phase_field_solver import residual,SurfaceSampler


def run(degree,shape,output,cell="right",duration_s=10.):
    if not np.isfinite(duration_s) or duration_s<=0:raise ValueError('Positive finite duration required')
    config=replace(smoke_config(),wall_energy_J_m2=0.)
    mesh=dm.create_rectangle(MPI.COMM_WORLD,[[0.,0.],[.5,1.1]],[30,66], **({"cell_type":dm.CellType.quadrilateral} if cell=="quad" else {"diagonal":getattr(dm.DiagonalType,cell)}))
    mesh.geometry.x[:,1]=np.interp(mesh.geometry.x[:,1],[0.,1.1*26/66,1.1],[0.,.9,1.1])
    P=element('Lagrange',mesh.basix_cell(),degree);V=fem.functionspace(mesh,P);M=fem.functionspace(mesh,mixed_element([P,P]))
    u=fem.Function(M);old=fem.Function(M);zero=fem.Function(V)
    profile=(np.genfromtxt('runs/physical_baseline_20261112/cases/baseline_physical/initial_thermomechanical_surface.csv',delimiter=',',names=True)
             if shape=='thermal' else None)
    def height(r):
        return .993+(np.interp(r*500,profile['reference_r_nm'],profile['uz_nm']) if shape=='thermal' else np.full_like(r,2.547261241430476))/500
    u.sub(0).interpolate(lambda x:.5*(1-np.tanh((x[1]-height(x[0]))/(np.sqrt(2)*.01))))
    old.x.array[:]=u.x.array
    dt=fem.Constant(mesh,.1)
    F=residual(config,u,old,zero,dt,ufl.Measure('ds',domain=mesh))
    problem=NonlinearProblem(F,u,petsc_options_prefix='center_',petsc_options={'snes_type':'newtonls','snes_rtol':1e-10,'snes_atol':1e-12,'snes_max_it':40,'ksp_type':'preonly','pc_type':'lu'})
    phi=fem.Function(V);phi.interpolate(u.sub(0));sampler=SurfaceSampler(mesh);h0=sampler.sample(phi)
    r=ufl.SpatialCoordinate(mesh)[0];mass=fem.form(phi*r*ufl.dx);m0=float(fem.assemble_scalar(mass))
    # Recover the discrete variational chemical potential before transport.
    # A flat continuum interface has no radial chemical-potential gradient.
    from dolfinx.fem.petsc import LinearProblem
    trial,test=ufl.TrialFunction(V),ufl.TestFunction(V)
    rhs=3/np.sqrt(2)*(2*phi*(1-phi)*(1-2*phi)*test+.01**2*ufl.inner(ufl.grad(phi),ufl.grad(test)))*r*ufl.dx
    mu=LinearProblem(trial*test*r*ufl.dx,rhs,petsc_options_prefix='center_mu_',petsc_options={'ksp_type':'preonly','pc_type':'lu'}).solve()
    radial_mu_gradient=float(np.sqrt(fem.assemble_scalar(fem.form(mu.dx(0)**2*r*ufl.dx))))
    t=0.;i=0
    while t<duration_s-1e-12:
        dt.value=min(.1 if i<20 else .4,duration_s-t)
        problem.solve();assert problem.solver.getConvergedReason()>0
        old.x.array[:]=u.x.array;old.x.scatter_forward()
        t+=float(dt.value);i+=1
    phi.interpolate(u.sub(0));h=sampler.sample(phi)
    report=dict(cell=cell,degree=degree,shape=shape,time_s=t,initial_radial_mu_gradient_norm=radial_mu_gradient,center_change_nm=float((h[0]-h0[0])*500),radial_height_range_nm=float(np.ptp(h)*500),mass_drift=(float(fem.assemble_scalar(mass))-m0)/m0)
    output=Path(output);output.mkdir(parents=True,exist_ok=False)
    np.savetxt(output/'contours.csv',np.column_stack([sampler.r*500,h0*500,h*500]),delimiter=',',header='r_nm,initial_nm,final_nm',comments='')
    (output/'report.json').write_text(json.dumps(report,indent=2));print(report)
    return report

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--duration-s',type=float,default=10.);p.add_argument('--cell',default='right');p.add_argument('--degree',type=int,default=1);p.add_argument('--shape',choices=['flat','thermal'],default='flat');p.add_argument('--output',required=True);a=p.parse_args();run(a.degree,a.shape,a.output,a.cell,a.duration_s)
