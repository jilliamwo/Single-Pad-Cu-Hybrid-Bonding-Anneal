"""Analytic and plastic-path checks of isolated attachment cohorts."""
import json
from pathlib import Path
import numpy as np
from attachment_point import Material,PointState,trial


def main():
    m=Material();T=523.15;eps=m.thermal(T)+np.diag([1e-4,2e-4,3e-4])
    original=PointState().attach(.6,eps,T,m,reference='original')
    attached=original.attach(.2,eps,T,m,reference='stress_free_at_attachment')
    candidate,r=trial(attached,eps,T,m)
    np.testing.assert_allclose(r['cohorts'][1]['stress_Pa'],0,atol=1e-7)
    np.testing.assert_allclose(r['stress_Pa'],.6*m.stress(eps-m.thermal(T)),rtol=1e-12)
    expected=.6*.5*np.sum(m.stress(eps-m.thermal(T))*(eps-m.thermal(T)))
    np.testing.assert_allclose(r['stored_elastic_energy_J_m3'],expected,rtol=1e-12)
    # Changing only temperature at fixed strain preserves distinct reference states.
    _,heated=trial(candidate,eps,T+1,m)
    np.testing.assert_allclose(heated['cohorts'][1]['stress_Pa'],m.stress(-m.alpha*np.eye(3)),rtol=1e-10,atol=1e-6)
    # A single cohort reduces to the standard J2 radial-return analytic increment.
    base=PointState().attach(1,np.zeros((3,3)),m.reference_K,m,reference='original')
    load=np.diag([.01,-.005,-.005]);_,one=trial(base,load,m.reference_K,m)
    q=np.sqrt(1.5*np.sum(m.stress(load)**2));dp=(q-m.yield_Pa)/(3*m.mu+m.H)
    np.testing.assert_allclose(one['cohorts'][0]['dp'],dp,rtol=1e-12)
    # Independent histories survive loading, unloading and reloading.
    histories=[];state=candidate
    for scale in (1.,0.,-.5,1.2):
        next_state,result=trial(state,eps+scale*load,T,m)
        for old,new,record in zip(state.groups,next_state.groups,result['cohorts']):
            assert new.p>=old.p and abs(np.trace(new.plastic_strain))<1e-12
            assert record['yield_violation_Pa']<1e-5 and record['elastic_energy_J_m3']>=0
        state=next_state;histories.append(result)
    assert state.groups[0].p!=state.groups[1].p
    np.testing.assert_array_equal(attached.groups[0].plastic_strain,0)
    # Discarding a candidate is rollback; originals and their arrays are unchanged.
    try:trial(attached,np.full((3,3),np.nan),T,m)
    except ValueError:pass
    else:raise AssertionError('Invalid trial accepted')
    assert all(g.p==0 for g in attached.groups)
    try:attached.groups[0].plastic_strain[0,0]=1
    except ValueError:pass
    else:raise AssertionError('State array mutable')
    reduced=state.retain([.3,0]);assert len(reduced.groups)==1
    np.testing.assert_array_equal(reduced.groups[0].plastic_strain,state.groups[0].plastic_strain)
    assert reduced.groups[0].p==state.groups[0].p
    try:attached.attach(.3,eps,T,m,reference='original')
    except ValueError:pass
    else:raise AssertionError('Overfilled material point accepted')
    report={'passed':True,'checks':['separate attachment stress states','weighted energy equals explicit cohort sum',
        'thermal response with fixed birth reference','single-cohort analytic J2 return','independent load/unload histories',
        'nondecreasing hardening, traceless plastic strain and yield consistency','immutable/discardable candidates',
        'explicit removal retains surviving history','overfill rejected'],
        'attachment_response':r,'loading_history':histories,
        'scope':'Prescribed-strain material-point prototype only; no FEA/phase integration or validated physical attachment law'}
    Path('new/verification_results/attachment_point.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))

if __name__=='__main__':main()
