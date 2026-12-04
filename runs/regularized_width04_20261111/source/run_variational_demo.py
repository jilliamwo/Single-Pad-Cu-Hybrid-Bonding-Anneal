#!/usr/bin/env python3
"""Four-step variational FEA/phase benchmark with frozen retained Cu histories.

This is a local differentiable model, not the full birth/plastic-transport model.
Geometry kinks, newly occupied cells and energy-increasing steps are rejected.
"""
import argparse
import contextlib
import csv
import json
from pathlib import Path
from dataclasses import replace
import shutil
import time
from run_model import ROOT,Tee,write_json,environment
from run_feedback_pilot import archive


def run(output,*,step_s=.00025,regularized=False,half_width_nm=.2):
    import numpy as np
    import ufl
    from basix.ufl import element,mixed_element
    from dolfinx import fem,mesh as dm,io
    from dolfinx.fem.petsc import NonlinearProblem
    from mpi4py import MPI
    from model_config import smoke_config
    from static_coupling import build_static_mechanics
    from thermoelastic_solver import ReferenceGeometry,cu_at_250C,sio2_dielectric
    from plasticity import BilinearPlasticity
    from cohort_mechanics import CohortMechanics
    from column_mass_transfer import ColumnMassTransfer
    from frozen_history_force import FrozenHistoryForce,chemical_potential_field
    from phase_field_solver import residual
    from phase_energy import phase_potential
    out=Path(output).resolve()
    if out.exists() and any(out.iterdir()):raise ValueError(f'Refusing to overwrite nonempty directory: {out}')
    out.mkdir(parents=True,exist_ok=True)
    if not np.isfinite(step_s) or not 0<step_s<=.00025:raise ValueError('Benchmark step must be in (0, 0.00025] s')
    config=replace(smoke_config(),mechanics_nr=8,mechanics_nz=8,duration_s=.001,
        dt_s=step_s,min_dt_s=step_s/64,max_dt_s=step_s)
    write_json(out/'config.json',config.to_dict());write_json(out/'environment.json',environment())
    source=out/'source';source.mkdir()
    for path in [ROOT/'run_variational_demo.py',*sorted((ROOT/'new').glob('*.py'))]:shutil.copy2(path,source/path.name)
    started=time.perf_counter()
    with (out/'run.log').open('w') as log,contextlib.redirect_stdout(Tee(__import__('sys').stdout,log)):
        static=build_static_mechanics(config);initial=static.native_result;g=ReferenceGeometry()
        engine=CohortMechanics(initial.u_dimless_field.function_space.mesh,g,
            replace(cu_at_250C(),T_ref_K=295.15),replace(sio2_dielectric(),T_ref_K=295.15),523.15,BilinearPlasticity(),initial,attachment_reference='original')
        radii=np.linspace(0,.5,41)
        height=np.full_like(radii,g.cu_top) if regularized else g.cu_top+.002+.0003*np.cos(4*radii)
        if not regularized:engine.commit(engine.propose(radii,height-1+engine.mapping.shift(radii)))
        mesh=dm.create_rectangle(MPI.COMM_WORLD,[[0.,0.],[.5,1.1]],[20,44])
        P=element('Lagrange',mesh.basix_cell(),1);V=fem.functionspace(mesh,P);M=fem.functionspace(mesh,mixed_element([P,P]))
        u=fem.Function(M);old=fem.Function(M)
        u.sub(0).interpolate(lambda x:.5*(1-np.tanh((x[1]-(np.interp(x[0],radii,height)-1+engine.mapping.shift(x[0])))/(np.sqrt(2)*.01))))
        old.x.array[:]=u.x.array
        phi=fem.Function(V,name='phi');phi.interpolate(u.sub(0));initial_phi=phi.x.array.copy()
        transfer=ColumnMassTransfer(phi,radii)
        if regularized:
            from regularized_history_force import RegularizedHistoryForce
            model=RegularizedHistoryForce(engine,transfer.projector,height,half_width_nm=half_width_nm)
        else:model=FrozenHistoryForce(engine,transfer.projector,height)
        result,gradient=model.evaluate(phi.x.array)
        scale=2*np.pi*g.L0_m**3*1.7/(config.interface_width_nm*1e-9)
        force=chemical_potential_field(V,gradient,physical_energy_scale_J=scale)
        zero=fem.Function(V);r=ufl.SpatialCoordinate(mesh)[0]
        facets=np.sort(dm.locate_entities_boundary(mesh,1,lambda x:np.isclose(x[0],.5)))
        tags=dm.meshtags(mesh,1,facets,np.ones(len(facets),dtype=np.int32));ds=ufl.Measure('ds',domain=mesh,subdomain_data=tags)
        dt=fem.Constant(mesh,config.dt_s);_,v=ufl.TestFunctions(M)
        F=residual(config,u,old,zero,dt,ds)-force*v*r*ufl.dx
        problem=NonlinearProblem(F,u,petsc_options_prefix='variational_demo_',petsc_options={
            'snes_type':'newtonls','snes_linesearch_type':'bt','snes_rtol':1e-9,'snes_atol':1e-11,
            'snes_max_it':80,'ksp_type':'preonly','pc_type':'lu'})
        phase_form=fem.form(phase_potential(config,phi,zero,ds));mass_form=fem.form(phi*r*ufl.dx)
        phase_energy=lambda:float(fem.assemble_scalar(phase_form))*scale
        mass=lambda:float(fem.assemble_scalar(mass_form))
        initial_mass=mass();total=phase_energy()+result.stats['total_stored_elastic_energy_J']
        rows=[];rejections=[];t=0.;step=0;next_dt=config.dt_s
        with io.XDMFFile(mesh.comm,str(out/'phi.xdmf'),'w') as series,io.XDMFFile(mesh.comm,str(out/'mechanical_chemical_potential.xdmf'),'w') as forces:
            series.write_mesh(mesh);forces.write_mesh(mesh)
            def record():
                height_change,_=transfer.projector.project(phi.x.array)
                rows.append({'time_s':t,'phase_potential_J':phase_energy(),
                    'FEA_elastic_energy_J':result.stats['total_stored_elastic_energy_J'],
                    'total_benchmark_energy_J':total,'relative_mass_drift':(mass()-initial_mass)/initial_mass,
                    'phi_min':float(phi.x.array.min()),'phi_max':float(phi.x.array.max()),
                    'min_reference_height_change_nm':float(height_change.min()*g.L0_nm),
                    'max_reference_height_change_nm':float(height_change.max()*g.L0_nm)})
                series.write_function(phi,t);forces.write_function(force,t)
                with (out/'energy_history.csv').open('w',newline='') as f:
                    writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
            record()
            while t<config.duration_s-1e-14:
                if step>=64:raise RuntimeError('Bounded benchmark step cap reached')
                attempt=min(next_dt,config.duration_s-t)
                while True:
                    dt.value=attempt;u.x.array[:]=old.x.array;u.x.scatter_forward()
                    try:
                        problem.solve()
                        if problem.solver.getConvergedReason()<=0 or not np.all(np.isfinite(u.x.array)):
                            raise RuntimeError('Phase solve failed')
                        phi.interpolate(u.sub(0))
                        candidate,candidate_gradient=model.evaluate(phi.x.array)
                        candidate_force=chemical_potential_field(V,candidate_gradient,physical_energy_scale_J=scale)
                        candidate_total=phase_energy()+candidate.stats['total_stored_elastic_energy_J']
                        if candidate_total>total+1e-12*abs(total):raise ValueError('True benchmark energy increased')
                        if abs((mass()-initial_mass)/initial_mass)>1e-10:raise RuntimeError('Phase mass balance failed')
                        break
                    except (ValueError,RuntimeError) as error:
                        rejections.append({'time_s':t,'dt_s':attempt,'reason':str(error)})
                        u.x.array[:]=old.x.array;u.x.scatter_forward();phi.interpolate(u.sub(0))
                        if attempt/2<config.min_dt_s:
                            write_json(out/'rejections.json',rejections);raise
                        attempt/=2
                # Commit phase and mechanical force together, only after checks.
                next_dt=attempt
                result=candidate;force.x.array[:]=candidate_force.x.array;force.x.scatter_forward()
                total=candidate_total;old.x.array[:]=u.x.array;old.x.scatter_forward();t+=attempt;step+=1
                record();print(f't={t:g} s | total benchmark energy={total:.9e} J | mass drift={rows[-1]["relative_mass_drift"]:.3e}',flush=True)
        assert all(b['total_benchmark_energy_J']<=a['total_benchmark_energy_J']+1e-12*abs(a['total_benchmark_energy_J']) for a,b in zip(rows,rows[1:]))
        assert np.max(np.abs(phi.x.array-initial_phi))>0
        np.savez_compressed(out/'final_fields.npz',phase=phi.x.array,mechanical_chemical_potential=force.x.array,coordinates=V.tabulate_dof_coordinates())
        write_json(out/'summary.json',{'completed':True,'accepted_steps':step,'rejected_steps':len(rejections),
            'elapsed_s':time.perf_counter()-started,'initial_total_benchmark_energy_J':rows[0]['total_benchmark_energy_J'],
            'final_total_benchmark_energy_J':total,'relative_mass_drift':rows[-1]['relative_mass_drift'],
            'regularized':regularized,'smoothing_half_width_nm':half_width_nm if regularized else None,
            'scope':('C1 conservative occupancy; fixed spatial history/ratio fields; initially empty cells have virgin original-reference Cu. No plastic evolution or history transport.' if regularized else 'Frozen intrinsic histories, retained cohort ratios, differentiable graph neighborhood; no birth, plastic evolution or transported history during phase steps.'),
            'force':'Derivative of total equilibrated FEA elastic energy, pulled through graph Jacobian and transpose column projection; consistent mass-matrix representation.',
            'acceptance':'Energy-decreasing staggered updates checked against recomputed total benchmark energy; not an unconditional stability theorem.',
            'initial_geometry':('Original nominal Cu graph with volume-preserving occupancy smoothing.' if regularized else 'Manufactured surface approximately 0.94 to 1.15 nm above original reference Cu top to avoid the initial graph/mesh-edge kink.'),
            'reference_C':22.,'ANSYS_reference_verified':False})
        write_json(out/'rejections.json',rejections)
    print(f'Variational benchmark complete: {out}\nAnalysis archive: {archive(out)}')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',required=True)
    parser.add_argument('--regularized',action='store_true',help='Use conservative smoothing and explicit frozen spatial Cu extension')
    parser.add_argument('--half-width-nm',type=float,default=.2,help='Regularization half-width (nm); only used with --regularized')
    args=parser.parse_args();run(args.output,regularized=args.regularized,half_width_nm=args.half_width_nm)
