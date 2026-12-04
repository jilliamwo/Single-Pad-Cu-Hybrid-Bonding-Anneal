"""Small, prescribed-geometry comparison of two unvalidated history closures."""
import json
from pathlib import Path
from dataclasses import replace
import numpy as np
from dolfinx import fem
from thermoelastic_solver import ReferenceGeometry,cu_at_250C,sio2_dielectric,solve
from plasticity import BilinearPlasticity
from validate_baseline import create_baseline_mesh
from evolving_mechanics import EvolvingMechanics,prepare_history


def main():
    g=ReferenceGeometry();mesh=create_baseline_mesh(g,8,8)
    cu=replace(cu_at_250C(),T_ref_K=295.15);die=replace(sio2_dielectric(),T_ref_K=295.15)
    law=BilinearPlasticity()
    initial=solve(None,mesh,cu,523.15,g.L0_m,.5,.993,geometry=g,material_dielectric=die,plasticity_cu=law,load_steps=4)
    snapshot=initial.plastic_state.snapshot()
    policies=['virgin_at_reference','local_inherit']
    engines=[EvolvingMechanics(mesh,g,cu,die,523.15,law,initial,occupancy_mode='fractional',new_cu_history=p) for p in policies]
    # Direct constitutive bookkeeping: no equilibrium solve can mask this difference.
    V=engines[0].occupancy.function_space;old=fem.Function(V);new=fem.Function(V)
    old.x.array[:]=.25;new.x.array[:]=.5
    virgin,_=prepare_history(initial.plastic_state,old,new,policies[0])
    inherit,_=prepare_history(initial.plastic_state,old,new,policies[1])
    np.testing.assert_allclose(virgin.equivalent_strain.x.array,.5*snapshot[1])
    np.testing.assert_array_equal(inherit.equivalent_strain.x.array,snapshot[1])
    np.testing.assert_array_equal(inherit.strain.x.array,snapshot[0])
    old.x.array[:]=0
    empty,_=prepare_history(initial.plastic_state,old,new,policies[1])
    assert not np.any(empty.strain.x.array) and not np.any(empty.equivalent_strain.x.array)
    old.x.array[:]=.5;new.x.array[:]=.25
    a,_=prepare_history(initial.plastic_state,old,new,policies[0]);b,_=prepare_history(initial.plastic_state,old,new,policies[1])
    np.testing.assert_array_equal(a.equivalent_strain.x.array,b.equivalent_strain.x.array)
    new.x.array[:]=0
    gone,_=prepare_history(initial.plastic_state,old,new,policies[1])
    assert not np.any(gone.equivalent_strain.x.array)
    # Smooth graph changes with exactly zero axisymmetric volume change.
    # First tilt; then partly reverse it, so previously depleted cells regrow.
    radii=initial.UY_r_dimless;shape=1-1.5*radii/.5
    surface=.993+initial.UY_dimless
    records=[]
    for amplitude in (.001,.0005):
        trials=[engine.propose(radii,surface+amplitude*shape) for engine in engines]
        np.testing.assert_allclose(trials[0].occupancy.x.array,trials[1].occupancy.x.array,atol=0,rtol=0)
        for engine,trial in zip(engines,trials):
            volume=trial.result.stats['Cu_volume_m3'];budget=trial.diagnostics['history_budget']
            assert abs(trial.diagnostics['relative_reference_Cu_volume_change'])<1e-12
            assert abs(budget['transfer_balance_residual_m3'])<1e-12*volume
            assert budget['mechanical_loading_increment_m3']>=-1e-12*volume
            overlap=trial.diagnostics['growth_overlap']
            np.testing.assert_allclose(sum(v for k,v in overlap.items() if k.startswith('gained_volume_')),budget['gained_Cu_volume_m3'],rtol=1e-10,atol=1e-30)
            if engine.policy=='local_inherit':
                np.testing.assert_allclose(overlap['potential_local_history_assignment_m3'],budget['assigned_to_gained_Cu_weighted_p_m3'],rtol=1e-12,atol=1e-30)
            assert trial.result.stats['plastic_load_history'][-1]['max_yield_violation_Pa']<1.
            engine.commit(trial)
        a,b=[t.result for t in trials]
        records.append({'prescribed_amplitude_dimless':amplitude,
            'max_displacement_difference_nm':float(np.max(abs(a.u_dimless_field.x.array-b.u_dimless_field.x.array))*500),
            'max_equivalent_plastic_strain_difference':float(np.max(abs(a.plastic_state.equivalent_strain.x.array-b.plastic_state.equivalent_strain.x.array))),
            'Cu_energy_relative_difference':float((a.stats['Cu_stored_elastic_energy_J']-b.stats['Cu_stored_elastic_energy_J'])/a.stats['Cu_stored_elastic_energy_J']),
            'policy_diagnostics':{p:t.diagnostics['history_budget'] for p,t in zip(policies,trials)}})
    assert records[-1]['policy_diagnostics']['local_inherit']['assigned_to_gained_Cu_weighted_p_m3']>0
    assert records[-1]['max_equivalent_plastic_strain_difference']>1e-10
    for a,b in zip(initial.plastic_state.snapshot(),snapshot):np.testing.assert_array_equal(a,b)
    report={'passed':True,'checks':['partial-growth dilution versus local inheritance','empty cells remain virgin','loss handling agrees',
        'same volume-preserving geometry for both paths','history budgets balance','intrinsic yield consistency','input state unchanged'],
        'records':records,'scope':'Synthetic prescribed shapes on 8x8-per-layer mesh; no phase evolution, physical validation, error bound, or production policy change'}
    Path('new/verification_results/history_policy_sensitivity.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
