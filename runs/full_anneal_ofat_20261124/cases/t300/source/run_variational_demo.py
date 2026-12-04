#!/usr/bin/env python3
"""Variational FEA/phase integration shared by verification and coupled runs.

Direct CLI defaults retain the short frozen-history benchmark. run_model.py
coupled enables regularized geometry, evolving J2 histories, adaptive time steps
and empty headroom. History remains spatial rather than advected with Cu.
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


def run(output,*,step_s=.00025,regularized=False,half_width_nm=.2,plastic_evolution=False,
        duration_s=.001,max_dt_s=None,adaptive=False,max_steps=10000,save_interval_s=None,headroom_nm=0.,driving_mode="two-way",phase_nr=20,phase_nz=44,surface_layers=0,temperature_C=250.,reference_C=22.,diffusivity_factor=.1,wall_energy_J_m2=-.651,recess_nm=3.5,energy_normalization="legacy_half_energy",phase_diagonal="right",dielectric="SiO2",center_offset_nm=0.):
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
    if driving_mode not in ('two-way','frozen','none'):raise ValueError('Unknown mechanical driving mode')
    if phase_diagonal not in ('right','crossed'):raise ValueError('Unknown phase triangulation')
    if plastic_evolution and not regularized:raise ValueError('Variational plastic evolution requires regularized geometry')
    if MPI.COMM_WORLD.size!=1:raise ValueError('Run the coupled model with one MPI rank')
    max_dt_s=step_s if max_dt_s is None else max_dt_s
    save_interval_s=step_s if save_interval_s is None else save_interval_s
    if not all(np.isfinite(x) and x>0 for x in (step_s,duration_s,max_dt_s,save_interval_s,half_width_nm)) or max_dt_s<step_s:
        raise ValueError('Require finite positive times/width and max_dt >= initial dt')
    if not isinstance(max_steps,int) or max_steps<1:raise ValueError('max_steps must be a positive integer')
    if not isinstance(surface_layers,int) or not 0<=surface_layers<phase_nz:raise ValueError('surface_layers must be an integer in [0, phase_nz)')
    out=Path(output).resolve()
    if out.exists() and any(out.iterdir()):raise ValueError(f'Refusing to overwrite nonempty directory: {out}')
    out.mkdir(parents=True,exist_ok=True)
    config=replace(smoke_config(),center_offset_nm=center_offset_nm,dielectric=dielectric,energy_normalization=energy_normalization,recess_nm=recess_nm,temperature_C=temperature_C,reference_C=reference_C,
        diffusivity_factor=diffusivity_factor,wall_energy_J_m2=wall_energy_J_m2,mechanics_nr=8,mechanics_nz=8,duration_s=duration_s,
        phase_nr=phase_nr,phase_nz=phase_nz,dt_s=step_s,min_dt_s=step_s/64,max_dt_s=max_dt_s,save_interval_s=save_interval_s).validate()
    write_json(out/'coupling.json',{'surface_layers':surface_layers,'driving_mode':driving_mode,'adaptive':adaptive,'max_steps':max_steps,'regularized':regularized,'plastic_evolution':plastic_evolution,'half_width_nm':half_width_nm,'headroom_nm':headroom_nm,'history_transport':'local spatial memory, no advection'});write_json(out/'config.json',config.to_dict());write_json(out/'environment.json',environment());write_json(out/'status.json',{'status':'running'})
    source=out/'source';source.mkdir()
    for path in [ROOT/'run_variational_demo.py',ROOT/'run_coupled.py',ROOT/'run_model.py',ROOT/'run_feedback_pilot.py',*sorted((ROOT/'new').glob('*.py'))]:shutil.copy2(path,source/path.name)
    started=time.perf_counter()
    with (out/'run.log').open('w') as log,contextlib.redirect_stdout(Tee(__import__('sys').stdout,log)):
        g=ReferenceGeometry(headroom_nm=headroom_nm,recess_nm=config.recess_nm)
        from dataclasses import asdict
        write_json(out/"geometry.json",asdict(g))
        static=build_static_mechanics(config,geometry=g,profile_half_width_nm=half_width_nm);initial=static.native_result
        from dielectric_materials import material as dielectric_material
        engine=CohortMechanics(initial.u_dimless_field.function_space.mesh,g,
            replace(cu_at_250C(),T_ref_K=config.reference_C+273.15),dielectric_material(config.dielectric,config.reference_C),config.temperature_C+273.15,BilinearPlasticity(),initial,attachment_reference='original')
        from research_outputs import initialize_research_outputs,export_mechanics
        initialize_research_outputs(out,config,static)
        export_mechanics(out,'initial',initial)
        radii=np.linspace(0,.5,41)
        from initial_profile import height as initial_height
        height=initial_height(g,radii,config.center_offset_nm) if regularized else g.cu_top+.002+.0003*np.cos(4*radii)
        if not regularized:engine.commit(engine.propose(radii,height-1+engine.mapping.shift(radii)))
        mesh=dm.create_rectangle(MPI.COMM_WORLD,[[0.,0.],[.5,1.1]],[config.phase_nr,config.phase_nz],diagonal=getattr(dm.DiagonalType,phase_diagonal))
        mesh_info=json.loads((out/'coupling.json').read_text())
        mesh_info.update(phase_diagonal=phase_diagonal,phase_cells=mesh.topology.index_map(2).size_global)
        write_json(out/'coupling.json',mesh_info)
        if surface_layers:
            mesh.geometry.x[:,1]=np.interp(mesh.geometry.x[:,1],[0.,1.1*(phase_nz-surface_layers)/phase_nz,1.1],[0.,.9,1.1])
        P=element('Lagrange',mesh.basix_cell(),1);V=fem.functionspace(mesh,P);M=fem.functionspace(mesh,mixed_element([P,P]))
        u=fem.Function(M);old=fem.Function(M)
        u.sub(0).interpolate(lambda x:.5*(1-np.tanh((x[1]-(np.interp(x[0],radii,height)-1+engine.mapping.shift(x[0])))/(np.sqrt(2)*.01))))
        old.x.array[:]=u.x.array
        phi=fem.Function(V,name='phi');phi.interpolate(u.sub(0));initial_phi=phi.x.array.copy()
        from phase_field_solver import SurfaceSampler
        sampler=SurfaceSampler(mesh);initial_contour=sampler.sample(phi);contour_rows=[]
        transfer=ColumnMassTransfer(phi,radii)
        if regularized:
            from regularized_history_force import RegularizedHistoryForce
            if plastic_evolution:
                from regularized_plastic_force import RegularizedPlasticForce
                model=RegularizedPlasticForce(engine,transfer.projector,height,half_width_nm=half_width_nm)
            else:model=RegularizedHistoryForce(engine,transfer.projector,height,half_width_nm=half_width_nm)
        else:model=FrozenHistoryForce(engine,transfer.projector,height)
        result,gradient=model.evaluate(phi.x.array)
        initialization_dissipation=result.stats.get('plastic_dissipation_J',0.)
        if plastic_evolution:
            gradient=model.accepted_gradient(result,phi.x.array)
            model.commit(result)
        from phase_normalization import energy_scale,metadata as normalization_metadata
        scale=energy_scale(config,g.L0_m)
        write_json(out/'normalization.json',normalization_metadata(config))
        print(f'Energy normalization: {config.energy_normalization}; planar surface energy {normalization_metadata(config)["planar_surface_energy_J_m2"]:g} J/m²',flush=True)
        initial_gradient=gradient.copy()
        force=chemical_potential_field(V,gradient if driving_mode!='none' else np.zeros_like(gradient),physical_energy_scale_J=scale)
        np.savez_compressed(out/'initial_fields.npz',phase=initial_phi,mechanical_chemical_potential=force.x.array,coordinates=V.tabulate_dof_coordinates())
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
        stored_energy=lambda result:result.stats.get('stored_benchmark_energy_J',result.stats['total_stored_elastic_energy_J'])
        initial_mass=mass();initial_stored=stored_energy(result);total=phase_energy()+initial_stored
        def acceptance_energy(physical_total):
            if driving_mode=='two-way':return physical_total
            return phase_energy()+initial_stored+(float(initial_gradient@(phi.x.array-initial_phi)) if driving_mode=='frozen' else 0.)
        accepted_potential=acceptance_energy(total)
        last_dissipation=0.;cumulative_dissipation=0.
        rows=[];rejections=[];t=0.;step=0;next_dt=config.dt_s;last_saved=-float("inf");surface_rows=[]
        visual={"coordinates_nm":(V.tabulate_dof_coordinates()[:,:2]*g.L0_nm).tolist(),
                "triangles":[V.dofmap.cell_dofs(c).tolist() for c in range(mesh.topology.index_map(2).size_local)],"frames":[]}
        with io.XDMFFile(mesh.comm,str(out/'phi.xdmf'),'w') as series,io.XDMFFile(mesh.comm,str(out/'mechanical_chemical_potential.xdmf'),'w') as forces:
            series.write_mesh(mesh);forces.write_mesh(mesh)
            def record():
                nonlocal last_saved
                height_change,_=transfer.projector.project(phi.x.array)
                rows.append({'time_s':t,'phase_potential_J':phase_energy(),
                    'FEA_elastic_energy_J':result.stats['total_stored_elastic_energy_J'],
                    'hardening_energy_J':result.stats.get('hardening_energy_J',0.),
                    'integrator_yield_violation_Pa':result.stats['plastic_load_history'][-1]['max_yield_violation_Pa'],
                    'step_plastic_dissipation_J':last_dissipation,'cumulative_plastic_dissipation_J':cumulative_dissipation,
                    'total_benchmark_energy_J':total,'acceptance_potential_J':accepted_potential,'relative_mass_drift':(mass()-initial_mass)/initial_mass,
                    'phi_min':float(phi.x.array.min()),'phi_max':float(phi.x.array.max()),
                    'min_reference_height_change_nm':float(height_change.min()*g.L0_nm),
                    'max_reference_height_change_nm':float(height_change.max()*g.L0_nm)})
                write_json(out/'progress.json',{'time_s':t,'duration_s':duration_s,'accepted_steps':step,'rejected_steps':len(rejections),'dt_s':float(dt.value),'relative_mass_drift':rows[-1]['relative_mass_drift']})
                if t-last_saved>=save_interval_s-1e-12 or t>=duration_s-1e-12:
                    series.write_function(phi,t);forces.write_function(force,t);last_saved=t
                    contour=sampler.sample(phi)
                    contour_rows.extend(zip(np.full(len(sampler.r),t),sampler.r*g.L0_nm,contour*g.L0_nm,(contour-initial_contour)*g.L0_nm))
                    np.savetxt(out/'phase_contour_history.csv',contour_rows,delimiter=',',header='time_s,r_nm,z_phase_nm,change_from_initial_nm',comments='')
                    visual['frames'].append({'time_s':t,'phi':phi.x.array.tolist()})
                    write_json(out/'phase_playback.json',visual)
                    surface_rows.extend(zip(np.full(len(radii),t),radii*g.L0_nm,(height+height_change)*g.L0_nm,height_change*g.L0_nm))
                    np.savetxt(out/'geometry_history.csv',surface_rows,delimiter=',',header='time_s,r_nm,reference_graph_z_nm,change_nm',comments='')
                with (out/'energy_history.csv').open('w',newline='') as f:
                    writer=csv.DictWriter(f,fieldnames=list(rows[0]));writer.writeheader();writer.writerows(rows)
            record()
            while t<config.duration_s-1e-14:
                if step>=max_steps:raise RuntimeError('Accepted-step limit reached; inspect progress and choose a shorter duration or larger step budget')
                attempt=min(next_dt,config.duration_s-t)
                had_rejection=False
                while True:
                    dt.value=attempt;u.x.array[:]=old.x.array;u.x.scatter_forward()
                    try:
                        problem.solve()
                        if problem.solver.getConvergedReason()<=0 or not np.all(np.isfinite(u.x.array)):
                            raise RuntimeError('Phase solve failed')
                        phi.interpolate(u.sub(0))
                        candidate,candidate_gradient=model.evaluate(phi.x.array)
                        if plastic_evolution:candidate_gradient=model.accepted_gradient(candidate,phi.x.array)
                        candidate_force=chemical_potential_field(V,candidate_gradient,physical_energy_scale_J=scale)
                        candidate_total=phase_energy()+stored_energy(candidate)
                        candidate_potential=acceptance_energy(candidate_total)
                        candidate_dissipation=candidate.stats.get('plastic_dissipation_J',0.)
                        if not np.isfinite(candidate_total+candidate_dissipation) or candidate_dissipation < -1e-12*abs(total):raise RuntimeError('Invalid incremental energy/dissipation')
                        acceptance_dissipation=candidate_dissipation if driving_mode=='two-way' else 0.
                        if candidate_potential+acceptance_dissipation>accepted_potential+1e-12*abs(accepted_potential):raise ValueError('Driving potential plus applicable dissipation exceeds accepted value')
                        if abs((mass()-initial_mass)/initial_mass)>1e-10:raise RuntimeError('Phase mass balance failed')
                        break
                    except (ValueError,RuntimeError) as error:
                        had_rejection=True
                        rejections.append({'time_s':t,'dt_s':attempt,'reason':str(error)})
                        write_json(out/'rejections.json',rejections)
                        u.x.array[:]=old.x.array;u.x.scatter_forward();phi.interpolate(u.sub(0))
                        if attempt/2<config.min_dt_s:
                            write_json(out/'rejections.json',rejections);raise
                        attempt/=2
                # Commit phase and mechanical force together, only after checks.
                next_dt=min(config.max_dt_s,attempt*1.5) if adaptive and not had_rejection else attempt
                if plastic_evolution:model.commit(candidate)
                last_dissipation=candidate_dissipation;cumulative_dissipation+=candidate_dissipation
                result=candidate
                if driving_mode=='two-way':force.x.array[:]=candidate_force.x.array;force.x.scatter_forward()
                accepted_potential=candidate_potential
                total=candidate_total;old.x.array[:]=u.x.array;old.x.scatter_forward();t+=attempt;step+=1
                record();print(f't={t:g} s | total benchmark energy={total:.9e} J | mass drift={rows[-1]["relative_mass_drift"]:.3e}',flush=True)
        assert all(b['acceptance_potential_J']<=a['acceptance_potential_J']+1e-12*abs(a['acceptance_potential_J']) for a,b in zip(rows,rows[1:]))
        export_mechanics(out,'final',result)
        np.savez_compressed(out/'final_fields.npz',phase=phi.x.array,mechanical_chemical_potential=force.x.array,coordinates=V.tabulate_dof_coordinates())
        write_json(out/'summary.json',{'completed':True,'energy_normalization':config.energy_normalization,'driving_mode':driving_mode,'final_time_s':t,'duration_s':duration_s,'accepted_steps':step,'rejected_steps':len(rejections),
            'elapsed_s':time.perf_counter()-started,'initial_total_benchmark_energy_J':rows[0]['total_benchmark_energy_J'],
            'final_total_benchmark_energy_J':total,'relative_mass_drift':rows[-1]['relative_mass_drift'],
            'plastic_evolution':plastic_evolution,'initialization_plastic_dissipation_J':initialization_dissipation,
            'cumulative_phase_step_plastic_dissipation_J':cumulative_dissipation,
            'max_original_Cu_yield_violation_Pa':max(row['integrator_yield_violation_Pa'] for row in rows) if plastic_evolution else None,
            'headroom_nm':headroom_nm,'max_absolute_mass_drift':max(abs(row['relative_mass_drift']) for row in rows),
            'minimum_phi':min(row['phi_min'] for row in rows),'maximum_phi':max(row['phi_max'] for row in rows),
            'regularized':regularized,'smoothing_half_width_nm':half_width_nm if regularized else None,
            'scope':('C1 conservative occupancy with evolving J2 histories, quadratic hardening and Y*Delta_p dissipation; local spatial memory persists on removal/regrowth, with no history advection.' if plastic_evolution else 'C1 conservative occupancy; fixed spatial history/ratio fields; initially empty cells have virgin original-reference Cu. No plastic evolution or history transport.' if regularized else 'Frozen intrinsic histories, retained cohort ratios, differentiable graph neighborhood; no birth, plastic evolution or transported history during phase steps.'),
            'force':('Zero mechanical phase driving; evolving passive FEA.' if driving_mode=='none' else 'Fixed initial energy derivative; evolving passive FEA.' if driving_mode=='frozen' else 'Derivative of incremental elastic-plus-hardening energy and Y*Delta_p dissipation, pulled through graph and transpose column maps.' if plastic_evolution else 'Derivative of total equilibrated FEA elastic energy, pulled through graph Jacobian and transpose column projection; consistent mass-matrix representation.'),
            'acceptance':('Stored energy plus plastic dissipation decreases.' if driving_mode=='two-way' else 'Phase potential plus the initial linear mechanical potential decreases; passive FEA energy/dissipation are diagnostic only.' if driving_mode=='frozen' else 'Phase potential decreases; passive FEA energy/dissipation are diagnostic only.'),
            'initial_geometry':('Original nominal Cu graph with volume-preserving occupancy smoothing.' if regularized else 'Manufactured surface approximately 0.94 to 1.15 nm above original reference Cu top to avoid the initial graph/mesh-edge kink.'),
            'temperature_C':config.temperature_C,'reference_C':config.reference_C,'ANSYS_reference_verified':False})
        write_json(out/'rejections.json',rejections)
    print(f'Variational benchmark complete: {out}\nAnalysis archive: {archive(out)}')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',required=True)
    parser.add_argument('--regularized',action='store_true',help='Use conservative smoothing and explicit frozen spatial Cu extension')
    parser.add_argument('--half-width-nm',type=float,default=.2,help='Regularization half-width (nm); only used with --regularized')
    parser.add_argument('--plastic',action='store_true',help='Evolve J2 histories with incremental energy accounting; requires --regularized')
    args=parser.parse_args();run(args.output,regularized=args.regularized,half_width_nm=args.half_width_nm,plastic_evolution=args.plastic)
