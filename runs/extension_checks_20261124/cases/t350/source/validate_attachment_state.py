"""Isolated elastic attachment-state identities; no production law is changed.

These are prescribed-strain constitutive examples, not FEA or anneal predictions.
"""
import json
from pathlib import Path
import numpy as np


def main():
    E=129e9;nu=.34;mu=E/(2*(1+nu));lam=E*nu/((1+nu)*(1-2*nu))
    C=lambda e:2*mu*e+lam*np.trace(e)*np.eye(3)
    energy=lambda e:.5*np.sum(C(e)*e)
    thermal=17e-6*(250-22)*np.eye(3)
    strain=thermal+np.diag([1e-4,2e-4,3e-4])
    ep_old=np.diag([2e-5,-1e-5,-1e-5]);ep_new=np.zeros((3,3))
    zero_reference=np.zeros((3,3))
    # Reference offset is separate from plastic strain and can contain volume change.
    attachment_offset=strain-thermal-ep_new
    elastic=lambda eps,ep,offset:eps-thermal-ep-offset
    old_reference_trial=C(elastic(strain,ep_new,zero_reference))
    attached_trial=C(elastic(strain,ep_new,attachment_offset))
    assert np.linalg.norm(old_reference_trial)>1e6
    np.testing.assert_allclose(attached_trial,0,atol=1e-7)
    assert abs(np.trace(attachment_offset))>1e-4
    np.testing.assert_allclose(np.trace(ep_old),0,atol=1e-20)
    # Subsequent deformation responds elastically with its offset held fixed.
    delta=np.diag([2e-5,-1e-5,-1e-5])
    np.testing.assert_allclose(C(elastic(strain+delta,ep_new,attachment_offset)),C(delta),rtol=1e-12,atol=1e-6)
    # Mixing history has an energy consequence even for linear elasticity.
    a=.6;b=.2;f=a+b
    e_old=elastic(strain,ep_old,zero_reference)
    e_new=elastic(strain,ep_new,zero_reference)
    mean_e=(a*e_old+b*e_new)/f
    resolved_energy=a*energy(e_old)+b*energy(e_new)
    averaged_energy=f*energy(mean_e)
    variance_loss=a*b/f*energy(e_old-e_new)
    np.testing.assert_allclose(resolved_energy-averaged_energy,variance_loss,rtol=1e-10)
    np.testing.assert_allclose(a*C(e_old)+b*C(e_new),f*C(mean_e),rtol=1e-12)
    assert variance_loss>0
    # Counterexample: equal mean stress does not imply equal stored energy.
    report={'passed':True,'checks':['zero plastic strain is not zero stress at nonzero elastic strain',
        'separate attachment offset can set zero elastic trial stress at attachment',
        'attachment offset may have nonzero trace and is not J2 plastic strain',
        'fixed offset retains ordinary subsequent elastic response',
        'averaging internal strains preserves linear mean stress but removes a positive energy variance'],
        'example':{'original_reference_virgin_trial_stress_Pa':old_reference_trial.tolist(),
            'stress_free_attachment_trial_stress_Pa':attached_trial.tolist(),
            'attachment_offset_trace':float(np.trace(attachment_offset)),
            'separate_cohort_energy_J_m3':float(resolved_energy),
            'averaged_history_energy_J_m3':float(averaged_energy),
            'energy_difference_J_m3':float(variance_loss)},
        'scope':'Analytic small-strain elastic identities under prescribed strain, not an equilibrium, plastic-loading, anneal, or physical attachment prediction'}
    out=Path('new/verification_results/attachment_state.json');out.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
