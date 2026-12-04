"""Small-mesh prescribed-geometry replay; not a coupled anneal prediction."""
import argparse,json,hashlib
from dataclasses import replace
from pathlib import Path
import numpy as np
from thermoelastic_solver import ReferenceGeometry,cu_at_250C,sio2_dielectric,solve
from plasticity import BilinearPlasticity
from validate_baseline import create_baseline_mesh
from evolving_mechanics import EvolvingMechanics


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case',type=Path)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--mesh-n',type=int,default=12,help='Even radial cells and axial cells per main layer')
    parser.add_argument('--max-updates',type=int,default=20,help='Maximum source updates to replay, preserving endpoints')
    parser.add_argument('--thermal-steps',type=int,default=4)
    args=parser.parse_args()
    if args.mesh_n<4 or args.mesh_n%2 or args.max_updates<2 or args.thermal_steps<1:
        raise ValueError('Require even mesh-n >=4, max-updates >=2, thermal-steps >=1')
    if args.output.exists() and any(args.output.iterdir()):raise ValueError('Output must be empty')
    records=json.loads((args.case/'coupling_history.json').read_text())
    if not records:raise ValueError('No source geometry updates')
    cfg=json.loads((args.case.parent/'config.json').read_text())
    if cfg['temperature_C']!=250 or cfg['reference_C']!=22:raise ValueError('Replay currently verifies the 250 C / 22 C baseline only')
    # Explicit replay controls; defaults retain the inexpensive diagnostic preset.
    indices=np.unique(np.linspace(0,len(records)-1,min(args.max_updates,len(records)),dtype=int))
    g=ReferenceGeometry();mesh=create_baseline_mesh(g,args.mesh_n,args.mesh_n)
    cu=replace(cu_at_250C(),T_ref_K=295.15);die=replace(sio2_dielectric(),T_ref_K=295.15);law=BilinearPlasticity()
    initial=solve(None,mesh,cu,523.15,g.L0_m,.5,.993,geometry=g,material_dielectric=die,plasticity_cu=law,load_steps=args.thermal_steps)
    initial_snapshot=initial.plastic_state.snapshot()
    policies=['virgin_at_reference','local_inherit']
    engines=[EvolvingMechanics(mesh,g,cu,die,523.15,law,initial,new_cu_history=p,occupancy_mode='fractional') for p in policies]
    args.output.mkdir(parents=True,exist_ok=True)
    source_paths=[Path(__file__),Path(__file__).with_name('evolving_mechanics.py'),Path(__file__).with_name('plasticity.py'),Path(__file__).with_name('thermoelastic_solver.py'),args.case/'coupling_history.json']
    (args.output/'source_hashes.json').write_text(json.dumps({str(p):hashlib.sha256(p.read_bytes()).hexdigest() for p in source_paths},indent=2)+'\n')
    output=[]
    for index in indices:
        record=records[index];graph=record['mechanics_surface']
        r=np.asarray(graph['r_reference_dimless']);height=np.asarray(graph['z_reference_dimless'])
        trials=[]
        for engine in engines:
            phase=height-engine.mapping.base_z+engine.mapping.shift(r)
            trial=engine.propose(r,phase)
            np.testing.assert_allclose(trial.diagnostics['mechanics_surface']['z_reference_dimless'],height,atol=1e-14,rtol=0)
            volume=trial.result.stats['Cu_volume_m3'];budget=trial.diagnostics['history_budget']
            assert abs(budget['transfer_balance_residual_m3'])<1e-12*volume
            assert budget['mechanical_loading_increment_m3']>=-1e-12*volume
            assert trial.result.stats['plastic_load_history'][-1]['max_yield_violation_Pa']<1
            trials.append(trial)
        np.testing.assert_array_equal(trials[0].occupancy.x.array,trials[1].occupancy.x.array)
        a,b=[t.result for t in trials]
        row={'source_step':record['step'],'source_time_s':record['time_s'],
             'max_displacement_difference_nm':float(np.max(np.abs(a.u_dimless_field.x.array-b.u_dimless_field.x.array))*500),
             'max_equivalent_plastic_strain_difference':float(np.max(np.abs(a.plastic_state.equivalent_strain.x.array-b.plastic_state.equivalent_strain.x.array))),
             'Cu_energy_relative_difference':float((a.stats['Cu_stored_elastic_energy_J']-b.stats['Cu_stored_elastic_energy_J'])/a.stats['Cu_stored_elastic_energy_J']),
             'policies':{policy:{'history_budget':trial.diagnostics['history_budget'],'growth_overlap':trial.diagnostics['growth_overlap']} for policy,trial in zip(policies,trials)}}
        for engine,trial in zip(engines,trials):engine.commit(trial)
        output.append(row)
        (args.output/'replay_history.json').write_text(json.dumps(output,indent=2)+'\n')
        print(f"replayed source time {record['time_s']:g} s",flush=True)
    for actual,expected in zip(initial.plastic_state.snapshot(),initial_snapshot):np.testing.assert_array_equal(actual,expected)
    report={'source_case':str(args.case),'mechanics_nr':args.mesh_n,'mechanics_nz_per_layer':args.mesh_n,'thermal_load_steps':args.thermal_steps,'max_updates_requested':args.max_updates,
            'source_updates':len(records),'replayed_updates':len(output),'phase_solves':0,
            'selected_source_times_s':[row['source_time_s'] for row in output],
            'first_positive_local_assignment_source_time_s':next((row['source_time_s'] for row in output if row['policies']['local_inherit']['history_budget']['assigned_to_gained_Cu_weighted_p_m3']>0),None),
            'positive_local_assignment_steps':sum(row['policies']['local_inherit']['history_budget']['assigned_to_gained_Cu_weighted_p_m3']>0 for row in output),
            'max_displacement_difference_nm':max(row['max_displacement_difference_nm'] for row in output),
            'max_equivalent_plastic_strain_difference':max(row['max_equivalent_plastic_strain_difference'] for row in output),
            'max_abs_Cu_energy_relative_difference':max(abs(row['Cu_energy_relative_difference']) for row in output),
            'final_comparison':{k:v for k,v in output[-1].items() if k!='policies'},
            'checks':['identical prescribed graph and occupancy for both rules','history budgets balance','nonnegative mechanical plastic loading','yield consistency','initial state unchanged'],
            'limitations':['Diagnostic replay settings may differ from source mechanics mesh, thermal path and geometry sampling; not an automatic reproduction of the original history',
                'Prescribed source geometry was generated using the virgin policy; no feedback to phase is recomputed',
                'No surface evolution difference can be inferred; mechanical displacement is not added onto the prescribed surface',
                'Neither policy is physically validated by this test']}
    (args.output/'summary.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))

if __name__=='__main__':main()
