#!/usr/bin/env python3
"""Small end-to-end audit separating phase potential, FEA energy and plastic work."""
import argparse
import contextlib
from dataclasses import replace
from pathlib import Path
import shutil
import time
import traceback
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
    out=Path(output).resolve()
    if out.exists() and any(out.iterdir()):raise ValueError(f'Refusing to overwrite nonempty directory: {out}')
    out.mkdir(parents=True,exist_ok=True)
    config=replace(smoke_config(),mechanics_nr=8,mechanics_nz=8,duration_s=.05,
        dt_s=.025,min_dt_s=.025,max_dt_s=.025,measure_interval_s=.025,save_interval_s=.025,write_fields=True)
    write_json(out/'config.json',config.to_dict());write_json(out/'environment.json',environment())
    source=out/'source';source.mkdir()
    for path in [ROOT/'run_energy_audit.py',*sorted((ROOT/'new').glob('*.py'))]:shutil.copy2(path,source/path.name)
    write_json(out/'study.json',{'experimental':True,'purpose':'verify energy accounting of existing staggered coupling, not a closed thermodynamic model',
        'meshes':{'mechanics_per_layer':8,'phase':[20,44]},'duration_s':.05,'time_steps_s':[.025,.0125],
        'cases':['frozen','stress_free_at_attachment','nearest_cu_strain'],
        'phase_energy_units':'normalized functional, excluding 2pi; do not add to FEA joules',
        'mechanics_energy_units':'J including physical axisymmetric volume',
        'reference_C':22.,'ANSYS_reference_verified':False})
    started=time.perf_counter();cases=[]
    with (out/'run.log').open('w') as log,contextlib.redirect_stdout(Tee(__import__('sys').stdout,log)):
        try:
            static=build_static_mechanics(config);initial=static.native_result;g=ReferenceGeometry()
            for reference in ('frozen','stress_free_at_attachment','nearest_cu_strain'):
                for dt in (.025,.0125):
                    label=reference+('_dt_base' if dt==.025 else '_dt_half');folder=out/label;folder.mkdir()
                    cfg=replace(config,dt_s=dt,min_dt_s=dt,max_dt_s=dt,measure_interval_s=dt,save_interval_s=dt)
                    feedback=None
                    if reference!='frozen':
                        engine=CohortMechanics(initial.u_dimless_field.function_space.mesh,g,
                            replace(cu_at_250C(),T_ref_K=cfg.reference_C+273.15),replace(sio2_dielectric(),T_ref_K=cfg.reference_C+273.15),
                            cfg.temperature_C+273.15,BilinearPlasticity(),initial,attachment_reference=reference)
                        feedback=MechanicalFeedback(engine,interval_steps=1,transfer_mode='column_mass')
                    print(f'Energy audit: {label}',flush=True)
                    summary=run_phase_field(cfg,static,folder,feedback=feedback)
                    rows=np.atleast_1d(np.genfromtxt(folder/'phase_energy_history.csv',delimiter=',',names=True))
                    assert len(rows)==summary['accepted_steps'] and summary['rejected_steps']==0
                    assert np.max(np.abs(rows['partition_residual']))<1e-12
                    assert np.min(rows['diffusive_dissipation_dt'])>=0
                    if feedback is None:assert np.max(np.abs(rows['W_refresh_potential_change']))==0
                    records=[] if feedback is None else feedback.records
                    record={'case':reference,'dt_s':dt,'folder':label,'summary':summary,
                        'phase_potential_initial':float(rows['potential_before'][0]),
                        'phase_potential_final':float(rows['potential_after_W_refresh'][-1]),
                        'phase_dissipation_sum':float(rows['diffusive_dissipation_dt'].sum()),
                        'phase_refresh_change_sum':float(rows['W_refresh_potential_change'].sum()),
                        'phase_energy_defect_sum':float(rows['phase_step_energy_defect'].sum()),
                        'max_phase_potential_increase_frozen_W':float(np.max(rows['potential_after_phase_frozen_W']-rows['potential_before'])),
                        'plastic_endpoint_work_sum_J':sum(row['plastic_increment_budget']['endpoint_plastic_work_J'] for row in records),
                        'birth_elastic_energy_sum_J':sum(row['stored_energy_budget']['added_Cu_energy_at_birth_J'] for row in records)}
                    cases.append(record);write_json(folder/'summary.json',record)
            report={'completed':True,'elapsed_s':time.perf_counter()-started,'cases':cases,
                'interpretation':'Phase potential has -b*h(phi)*W; FEA elastic energy is positive. Separate budgets do not establish a common variational energy. Timestep comparison also changes mechanics update cadence.'}
            write_json(out/'comparison.json',report)
        except Exception:
            (out/'failure.txt').write_text(traceback.format_exc());archive(out);raise
    print(f'Energy audit complete: {out}\nShare diagnostics: {archive(out)}')


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',required=True)
    run(parser.parse_args().output)
