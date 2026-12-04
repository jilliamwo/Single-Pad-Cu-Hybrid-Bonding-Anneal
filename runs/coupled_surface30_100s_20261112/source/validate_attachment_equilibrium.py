"""One affine axial element with constrained lateral strain and separate cohorts.

Scalar force equilibrium is solved from immutable accepted histories. This is a
small mechanics benchmark, not the axisymmetric production FEA or phase model.
"""
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from attachment_point import Material,PointState,trial


def equilibrate(state,material,T,target,*,bracket=(-.1,.1)):
    """Target axial stress is force divided by full reference cross-section.

    Lateral strains are prescribed zero; resulting lateral stresses are reactions.
    Each residual evaluation starts from the SAME accepted constitutive state.
    """
    calls=0
    def evaluate(ezz):
        nonlocal calls
        calls+=1
        strain=np.diag([0.,ezz,0.])
        candidate,result=trial(state,strain,T,material)
        return result['stress_Pa'][1][1]-target,candidate,result
    strain=brentq(lambda value:evaluate(value)[0],*bracket,xtol=1e-14,rtol=1e-12)
    residual,candidate,result=evaluate(strain)
    if abs(residual)>max(1e-4,abs(target)*1e-9):raise RuntimeError('Axial equilibrium residual too large')
    return candidate,{'axial_strain':float(strain),'force_residual_Pa':float(residual),
                      'constitutive_evaluations':calls,**result}


def main():
    m=Material();T=m.reference_K;K=m.lam+2*m.mu
    # Initial group carries prescribed load before a second group is attached.
    initial=PointState().attach(.6,np.zeros((3,3)),T,m,reference='original')
    target=8e6
    accepted,first=equilibrate(initial,m,T,target)
    np.testing.assert_allclose(first['axial_strain'],target/(.6*K),rtol=1e-10)
    assert accepted.groups[0].p==0
    birth=np.diag([0.,first['axial_strain'],0.])
    reference=accepted.attach(.2,birth,T,m,reference='original')
    stressfree=accepted.attach(.2,birth,T,m,reference='stress_free_at_attachment')
    _,reference_result=equilibrate(reference,m,T,target)
    free_state,free_result=equilibrate(stressfree,m,T,target)
    # Original-reference growth adds stiffness and contracts at fixed force.
    np.testing.assert_allclose(reference_result['axial_strain'],target/(.8*K),rtol=1e-10)
    # Stress-free-at-current-state growth adds no force at birth.
    np.testing.assert_allclose(free_result['axial_strain'],first['axial_strain'],rtol=1e-10)
    np.testing.assert_allclose(free_result['cohorts'][1]['stress_Pa'],0,atol=1e-3)
    # Incremental stiffness includes both cohorts after attachment.
    _,loaded=equilibrate(free_state,m,T,target+2e6)
    np.testing.assert_allclose(loaded['axial_strain']-free_result['axial_strain'],2e6/(.8*K),rtol=1e-9)
    # Reversible thermal change in this elastic benchmark has an analytic result.
    _,heated=equilibrate(free_state,m,T+1,target)
    expected_shift=(3*m.lam+2*m.mu)*m.alpha/K
    np.testing.assert_allclose(heated['axial_strain']-free_result['axial_strain'],expected_shift,rtol=1e-9)
    # Elastic stored-energy derivative equals full-cell axial stress.
    h=1e-7;e=free_result['axial_strain']
    energies=[]
    for offset in (-h,h):
        _,r=trial(free_state,np.diag([0.,e+offset,0.]),T,m)
        energies.append(r['stored_elastic_energy_J_m3'])
    np.testing.assert_allclose((energies[1]-energies[0])/(2*h),target,rtol=1e-8)
    # Commit once per converged load increment; never commit root iterations.
    path=[];state=free_state
    for force in (150e6,350e6,0.,-150e6):
        old=state
        state,result=equilibrate(old,m,T,force)
        for a,b,detail in zip(old.groups,state.groups,result['cohorts']):
            assert b.p>=a.p and abs(np.trace(b.plastic_strain))<1e-12
            assert detail['yield_violation_Pa']<1e-5
        path.append(result)
    assert any(g.p>0 for g in state.groups)
    snapshot=[(g.p,g.plastic_strain.copy(),g.reference_offset.copy()) for g in state.groups]
    try:equilibrate(state,m,T,1e9,bracket=(0.,1e-12))
    except ValueError:pass
    else:raise AssertionError('Unbracketed equilibrium should fail')
    for g,(p,ep,A) in zip(state.groups,snapshot):
        assert g.p==p;np.testing.assert_array_equal(g.plastic_strain,ep);np.testing.assert_array_equal(g.reference_offset,A)
    report={'passed':True,'checks':['axial force equilibrium','analytic original-reference growth response',
        'stress-free birth preserves equilibrium at attachment','correct added incremental stiffness',
        'analytic constrained thermal response','elastic energy derivative equals force density',
        'plastic loading/unloading with unmodified Newton/root trial histories','failed equilibrium leaves accepted state intact'],
        'initial_equilibrium':first,'original_reference_growth':reference_result,
        'stress_free_growth':free_result,'plastic_path':path,
        'scope':'One affine element, zero lateral strain and prescribed axial force. Not a free-lateral uniaxial test, spatial FEA verification, phase evolution, or physical attachment validation.'}
    Path('new/verification_results/attachment_equilibrium.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':main()
