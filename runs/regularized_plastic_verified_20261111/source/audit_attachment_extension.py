"""Compare local void strain and nearest-Cu strain as hypothetical birth references."""
import json
import time
from pathlib import Path
from dataclasses import replace
import numpy as np
from thermoelastic_solver import ReferenceGeometry,cu_at_250C,sio2_dielectric,solve
from plasticity import BilinearPlasticity
from validate_baseline import create_baseline_mesh
from cohort_mechanics import CohortMechanics
from attachment_extension import nearest_occupied_values


def main():
    # Independent donor-selection check, including preservation of occupied data.
    points=np.array([[0.,0.],[2.,0.],[.1,0.],[1.9,0.]])
    values=np.array([10.,20.,90.,99.]);mask=np.array([True,True,False,False])
    np.testing.assert_array_equal(nearest_occupied_values(points,values,mask),[10.,20.,10.,20.])
    np.testing.assert_array_equal(values,[10.,20.,90.,99.])
    started=time.perf_counter();g=ReferenceGeometry();r=np.linspace(0,.5,41)
    cu=replace(cu_at_250C(),T_ref_K=295.15);d=replace(sio2_dielectric(),T_ref_K=295.15);law=BilinearPlasticity()
    cases=[];fields={};cu_masks={}
    for n in (8,12):
        mesh=create_baseline_mesh(g,n,n)
        initial=solve(None,mesh,cu,523.15,g.L0_m,.5,.993,geometry=g,material_dielectric=d,plasticity_cu=law,load_steps=4)
        coords=initial.u_dimless_field.function_space.tabulate_dof_coordinates()
        cu_masks[n]=(coords[:,0]<=.5+1e-12)&(coords[:,1]>=1.-1e-12)&(coords[:,1]<=g.cu_top+1e-12)
        for reference in ('stress_free_at_attachment','nearest_cu_strain'):
            print(f'Mesh {n}, birth reference {reference}',flush=True)
            engine=CohortMechanics(mesh,g,cu,d,523.15,law,initial,attachment_reference=reference)
            rows=[]
            for step,shift in enumerate((.003,-.002,0.)):
                trial=engine.propose(r,.993+engine.mapping.shift(r)+shift)
                stats=trial.result.stats;history=stats['plastic_load_history'][-1];budget=trial.diagnostics['stored_energy_budget']
                assert history['normalized_residual_norm']<1e-9 and history['max_yield_violation_Pa']<1.
                assert abs(budget['transfer_balance_residual_J'])<1e-11*budget['Cu_energy_before_J']
                fields[n,reference,step]=trial.result.u_dimless_field.x.array.copy()*g.L0_nm
                rows.append({'surface_shift_nm':shift*g.L0_nm,'Cu_energy_J':stats['Cu_stored_elastic_energy_J'],
                    'stored_energy_budget':budget,'equilibrium':history})
                engine.commit(trial)
            cases.append({'mesh_per_layer':n,'reference':reference,'steps':rows})
    comparisons=[]
    for n in (8,12):
        a,b=[c for c in cases if c['mesh_per_layer']==n]
        comparisons.append({'mesh_per_layer':n,
            'max_all_domain_displacement_difference_nm':max(float(np.max(np.abs(fields[n,a['reference'],i]-fields[n,b['reference'],i]))) for i in range(3)),
            'max_initial_Cu_region_displacement_difference_nm':max(float(np.max(np.abs((fields[n,a['reference'],i]-fields[n,b['reference'],i]).reshape(-1,2)[cu_masks[n]]))) for i in range(3)),
            'max_relative_Cu_energy_difference':max(abs(y['Cu_energy_J']/x['Cu_energy_J']-1) for x,y in zip(a['steps'],b['steps']))})
    assert max(c['max_all_domain_displacement_difference_nm'] for c in comparisons)>1e-6
    report={'passed':True,'elapsed_s':time.perf_counter()-started,'cases':cases,'comparisons':comparisons,
        'scope':'Manufactured geometry cycle. Nearest-Cu total-strain reference is a sensitivity hypothesis, not material advection or a stress-free state at the local void strain.',
        'checks':['nearest donor selection and source immutability','spatial equilibrium and yield consistency','stored-energy transfer partition','alternative birth strain exercises distinct response']}
    path=Path('new/verification_results/attachment_extension.json');path.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps({k:v for k,v in report.items() if k!='cases'},indent=2))


if __name__=='__main__':main()
