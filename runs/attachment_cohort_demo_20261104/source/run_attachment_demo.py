#!/usr/bin/env python3
"""Bounded small-mesh comparison of two experimental Cu attachment references."""
import argparse
import contextlib
from dataclasses import replace
import shutil
import time
import traceback
from pathlib import Path
from run_model import ROOT,Tee,environment,write_json
from run_feedback_pilot import archive


def run(output):
    import numpy as np
    from model_config import smoke_config
    from static_coupling import build_static_mechanics
    from thermoelastic_solver import ReferenceGeometry,cu_at_250C,sio2_dielectric
    from plasticity import BilinearPlasticity
    from cohort_mechanics import CohortMechanics
    from feedback_coupling import MechanicalFeedback
    from phase_field_solver import run_phase_field
    from dolfinx.io import XDMFFile
    out=Path(output).resolve()
    if out.exists() and any(out.iterdir()):raise ValueError(f'Refusing to overwrite nonempty directory: {out}')
    out.mkdir(parents=True,exist_ok=True)
    config=replace(smoke_config(),mechanics_nr=8,mechanics_nz=8,dt_s=.025,min_dt_s=.025,max_dt_s=.025,
        measure_interval_s=.025,save_interval_s=.025,write_fields=True)
    config.validate()
    write_json(out/'config.json',config.to_dict());write_json(out/'environment.json',environment())
    source=out/'source';source.mkdir()
    for path in [ROOT/'run_attachment_demo.py',*sorted((ROOT/'new').glob('*.py'))]:shutil.copy2(path,source/path.name)
    write_json(out/'study.json',{'experimental':True,'duration_s':.1,'purpose':'spatial attachment-state workflow comparison, not a converged anneal prediction',
        'attachment_references':['original','stress_free_at_attachment'],'removal':'proportional local cohort loss',
        'max_cohorts':8,'initial_reference_C':22.,'ANSYS_reference_verified':False,
        'limitations':['no history advection','frozen initial column coordinates','stress-free birth uses previous displacement including residual void',
            'stored elastic energy only; no diffusion/plastic-dissipation thermodynamic closure','coarse mesh deliberately chosen for workflow verification']})
    started=time.perf_counter()
    with (out/'run.log').open('w') as log,contextlib.redirect_stdout(Tee(__import__('sys').stdout,log)):
        try:
            static=build_static_mechanics(config);initial=static.native_result;g=ReferenceGeometry()
            summaries={};surfaces={};energy={}
            for reference in ('original','stress_free_at_attachment'):
                folder=out/reference;folder.mkdir()
                engine=CohortMechanics(initial.u_dimless_field.function_space.mesh,g,
                    replace(cu_at_250C(),T_ref_K=config.reference_C+273.15),
                    replace(sio2_dielectric(),T_ref_K=config.reference_C+273.15),
                    config.temperature_C+273.15,BilinearPlasticity(),initial,attachment_reference=reference)
                feedback=MechanicalFeedback(engine,interval_steps=1,transfer_mode='column_mass')
                summary=run_phase_field(config,static,folder,feedback=feedback)
                summary['cohort_count']=len(engine.groups);summaries[reference]=summary
                write_json(folder/'summary.json',summary)
                surfaces[reference]=np.loadtxt(folder/'final_surface.csv',delimiter=',',skiprows=1)
                energy[reference]=np.loadtxt(folder/'latest_energy_samples.csv',delimiter=',',skiprows=1)
                # Field exports are visualization diagnostics, not restart files.
                with XDMFFile(engine.mesh.comm,str(folder/'final_mechanics.xdmf'),'w') as xdmf:
                    xdmf.write_mesh(engine.mesh)
                    xdmf.write_function(engine.result.u_field,.1)
                    xdmf.write_function(engine.result.W_field,.1)
                    for i,group in enumerate(engine.groups):
                        group.weight.name=f'Cu_fraction_cohort_{i}'
                        xdmf.write_function(group.weight,.1)
            a,b=surfaces.values();delta=b[:,1]-a[:,1]
            ea,eb=energy.values()
            comparison={'cases':summaries,'elapsed_s':time.perf_counter()-started,
                'surface_difference_native_csv_units_rms':float(np.sqrt(np.mean(delta**2))),
                'surface_difference_native_csv_units_max':float(np.max(np.abs(delta))),
                'surface_csv_header':(out/'original'/'final_surface.csv').read_text().splitlines()[0],
                'sampled_energy_relative_L2':float(np.linalg.norm(eb[:,-1]-ea[:,-1])/np.linalg.norm(ea[:,-1])),
                'interpretation':'Coarse 0.1-second implementation demonstration only; neither attachment closure is physically established.'}
            write_json(out/'comparison.json',comparison)
            (out/'README.md').write_text('Experimental spatial attachment-cohort comparison\n\n'
                'Open either case phi.xdmf and mechanical_energy.xdmf in ParaView for the four-step evolution. '
                'final_mechanics.xdmf contains displacement in meters, Cu energy density, and separate cohort fractions. '
                'Phase and mesh coordinates are normalized by 500 nm; phase z is relative to the Cu bottom. '
                'These deliberately coarse results verify the workflow, not mesh convergence or physical attachment assumptions.\n')
        except Exception:
            (out/'failure.txt').write_text(traceback.format_exc());archive(out);raise
    print(f'Demo complete: {out}\nAnalysis archive: {archive(out)}')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',required=True,help='New or empty output directory')
    args=parser.parse_args();run(args.output)
