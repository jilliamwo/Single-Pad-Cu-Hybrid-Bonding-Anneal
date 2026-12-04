"""Bounded residual-void stiffness sensitivity of the attachment prototype.

Manufactured geometry cycle on two small meshes, not an anneal prediction.
Varying the magnitude of the same void law does not test alternative extension
fields, transport rules, or mesh convergence.
"""
import json
import time
from pathlib import Path
from dataclasses import replace
import numpy as np
from thermoelastic_solver import ReferenceGeometry,cu_at_250C,sio2_dielectric,solve
from plasticity import BilinearPlasticity
from validate_baseline import create_baseline_mesh
from cohort_mechanics import CohortMechanics


def main():
    started=time.perf_counter();g=ReferenceGeometry()
    cu=replace(cu_at_250C(),T_ref_K=295.15);dielectric=replace(sio2_dielectric(),T_ref_K=295.15)
    law=BilinearPlasticity();r=np.linspace(0,.5,41);cases=[];fields={}
    for resolution in (8,12):
        mesh=create_baseline_mesh(g,resolution,resolution)
        for void_E in (100.,1000.,10000.):
            initial=solve(None,mesh,cu,523.15,g.L0_m,.5,.993,geometry=g,
                material_dielectric=dielectric,plasticity_cu=law,load_steps=4,residual_void_E_Pa=void_E)
            for reference in ('original','stress_free_at_attachment'):
                print(f'Mechanics mesh {resolution}: void E={void_E:g} Pa, attachment={reference}',flush=True)
                engine=CohortMechanics(mesh,g,cu,dielectric,523.15,law,initial,attachment_reference=reference)
                # A no-op must retain the configured stiffness, not reset to default.
                same=engine.propose(r,.993+engine.mapping.shift(r))
                assert same.result.stats['residual_void_E_Pa']==void_E
                np.testing.assert_allclose(same.result.u_dimless_field.x.array,initial.u_dimless_field.x.array,atol=1e-9,rtol=1e-6)
                rows=[]
                for step,shift in enumerate((.003,-.002,0.)):
                    trial=engine.propose(r,.993+engine.mapping.shift(r)+shift)
                    stats=trial.result.stats;history=stats['plastic_load_history'][-1]
                    budget=trial.diagnostics['stored_energy_budget']
                    assert stats['residual_void_E_Pa']==void_E
                    assert history['normalized_residual_norm']<1e-9
                    assert history['max_yield_violation_Pa']<1.
                    assert abs(budget['transfer_balance_residual_J'])<1e-11*budget['Cu_energy_before_J']
                    fields[(resolution,void_E,reference,step)]=trial.result.u_dimless_field.x.array.copy()*g.L0_nm
                    rows.append({'surface_shift_nm':shift*g.L0_nm,'center_displacement_nm':stats['UY_center_nm'],
                        'Cu_energy_J':stats['Cu_stored_elastic_energy_J'],'cohort_count':len(trial.result.cohorts),
                        'normalized_residual_norm':history['normalized_residual_norm'],
                        'max_yield_violation_Pa':history['max_yield_violation_Pa'],
                        'stored_energy_budget':budget})
                    engine.commit(trial)
                cases.append({'mesh_per_layer':resolution,'residual_void_E_Pa':void_E,'reference':reference,'steps':rows})
    comparisons=[]
    for case in cases:
        n=case['mesh_per_layer'];E=case['residual_void_E_Pa'];reference=case['reference']
        baseline=next(c for c in cases if c['mesh_per_layer']==n and c['residual_void_E_Pa']==1000 and c['reference']==reference)
        comparisons.append({'mesh_per_layer':n,'residual_void_E_Pa':E,'reference':reference,
            'maximum_all_domain_displacement_difference_from_1000Pa_nm':max(float(np.max(np.abs(fields[n,E,reference,i]-fields[n,1000.,reference,i]))) for i in range(3)),
            'maximum_relative_Cu_energy_difference_from_1000Pa':max(abs(a['Cu_energy_J']/b['Cu_energy_J']-1) for a,b in zip(case['steps'],baseline['steps']))})
    report={'completed':True,'elapsed_s':time.perf_counter()-started,'cases':cases,'comparisons':comparisons,
        'scope':'Two small meshes; same isotropic residual-void extension law with 100, 1000, 10000 Pa. Not physical attachment validation or mesh convergence.',
        'checks':['configured void stiffness retained through continuation','no-op reproduces initial mechanics',
            'growth/removal/regrowth equilibria and yield consistency','stored-energy transfer balance']}
    path=Path('new/verification_results/attachment_void_sensitivity.json');path.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='cases'},indent=2))


if __name__=='__main__':main()
