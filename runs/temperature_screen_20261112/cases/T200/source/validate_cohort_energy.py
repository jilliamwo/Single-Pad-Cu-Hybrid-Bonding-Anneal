"""Spatial growth/removal energy audit, deliberately on a small mechanics mesh."""
import json
from pathlib import Path
from dataclasses import replace
import numpy as np
from model_config import smoke_config
from static_coupling import build_static_mechanics
from thermoelastic_solver import ReferenceGeometry,cu_at_250C,sio2_dielectric
from plasticity import BilinearPlasticity
from cohort_mechanics import CohortMechanics


def main():
    config=replace(smoke_config(),mechanics_nr=8,mechanics_nz=8)
    initial=build_static_mechanics(config).native_result;g=ReferenceGeometry()
    r=np.linspace(0,.5,41);cases={}
    for reference in ('original','stress_free_at_attachment','nearest_cu_strain'):
        engine=CohortMechanics(initial.u_dimless_field.function_space.mesh,g,
            replace(cu_at_250C(),T_ref_K=config.reference_C+273.15),
            replace(sio2_dielectric(),T_ref_K=config.reference_C+273.15),
            config.temperature_C+273.15,BilinearPlasticity(),initial,attachment_reference=reference)
        rows=[]
        # Grow, remove more than was added, then regrow. Same initial/final graph
        # need not imply identical histories or energy in this open-system model.
        for shift in (.003,-.002,0.):
            trial=engine.propose(r,g.cu_top-engine.mapping.base_z+engine.mapping.shift(r)+shift)
            budget=trial.diagnostics['stored_energy_budget'];stats=trial.result.stats
            scale=budget['Cu_energy_before_J']
            assert abs(budget['transfer_balance_residual_J'])<1e-11*scale
            np.testing.assert_allclose(budget['Cu_energy_after_equilibrium_J'],stats['Cu_stored_elastic_energy_J'],rtol=1e-11,atol=0)
            assert min(budget['final_cohort_energies_J'])>=0
            assert stats['plastic_load_history'][-1]['normalized_residual_norm']<1e-9
            assert stats['plastic_load_history'][-1]['max_yield_violation_Pa']<1.
            if reference=='stress_free_at_attachment':
                assert abs(budget['added_Cu_energy_at_birth_J'])<1e-20*scale
            plastic=trial.diagnostics['plastic_increment_budget']
            for row in plastic['cohorts']:
                assert abs(row['identity_residual_J'])<1e-10*scale
                for key in ('endpoint_plastic_work_J','quadratic_hardening_energy_increment_J',
                            'yield_resistance_work_J','endpoint_integration_excess_J'):
                    assert row[key]>=-1e-12*scale
            rows.append({'surface_shift_nm':shift*g.L0_nm,**budget,'plastic_increment_budget':plastic})
            engine.commit(trial)
        cases[reference]=rows
    assert abs(cases['stress_free_at_attachment'][0]['plastic_increment_budget']['endpoint_plastic_work_J'])<1e-10*cases['stress_free_at_attachment'][0]['Cu_energy_before_J']
    assert cases['original'][0]['plastic_increment_budget']['yield_resistance_work_J']>0
    assert cases['original'][0]['added_Cu_energy_at_birth_J']>0
    assert cases['original'][1]['removed_Cu_energy_at_old_displacement_J']>0
    report={'passed':True,'cases':cases,'scope':'Manufactured geometry cycle, not a diffusion trajectory or thermodynamic validation',
        'checks':['transfer partition closes at fixed displacement','stress-free birth adds zero elastic energy before equilibrium',
            'original-reference birth can add stored elastic energy','removal carries stored energy out',
            'separate cohort energies sum to solver Cu energy','per-cohort endpoint plastic-work identity','nonnegative plastic work, quadratic hardening increment and yield-resistance work','positive plastic loading exercised','equilibrium residual and yield consistency across growth/removal/regrowth']}
    target=Path('new/verification_results/cohort_energy.json');target.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
