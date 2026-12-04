"""Essential gates for the independent nonlinear radial diffusion benchmark."""
import json
from pathlib import Path
import numpy as np
from scipy.special import j0,jn_zeros
from nonlinear_radial_diffusion import RadialGraph


def main():
    m=RadialGraph(250,100,4878.751107422539,-.651/1.7)
    rng=np.random.default_rng(73);h=.02*rng.normal(size=m.n)
    curvature,_=m.curvature(h);gradient=-m.w*curvature
    identity=float(gradient@m.rhs(0,h)+m.dissipation(h))
    assert abs(identity)<1e-10*m.dissipation(h)
    direction=rng.normal(size=m.n);step=1e-5
    fd=(m.energy(h+step*direction)-m.energy(h-step*direction))/(2*step)
    assert abs(fd-gradient@direction)<1e-5
    # Exactly constant discrete curvature gives a stationary spherical-cap analogue.
    q=m.c*m.edges[1:-1]/m.R
    cap=np.r_[0.,np.cumsum(m.dr*q/np.sqrt(1-q*q))]
    cap_speed=float(np.max(abs(m.rhs(0,cap))))
    assert cap_speed<1e-8
    k=float(jn_zeros(1,1)[0])/250
    neutral=RadialGraph(250,200,m.B,0.)
    initial=.001*j0(k*neutral.r)
    wave,diag,_=neutral.solve(neutral.r,initial,[0,300],rtol=1e-9,atol=1e-12)
    centered=initial-np.dot(neutral.w,initial)/sum(neutral.w)
    measured=float(np.dot(neutral.w*centered,wave[-1])/np.dot(neutral.w*centered,initial))
    expected=float(np.exp(-m.B*k**4*300));error=abs(measured/expected-1)
    assert error<.001
    flat,_,_=neutral.solve([0,250],[1,1],[0,300]);assert np.max(abs(flat-1))<1e-12
    a=np.genfromtxt('runs/symmetric_300s_retry/phase_contour_history.csv',delimiter=',',names=True);a=a[a['time_s']==0]
    times=np.linspace(0,7000,701);coarse,dc,_=m.solve(a['r_nm'],a['z_phase_nm'],times)
    fine_model=RadialGraph(250,200,m.B,m.c);fine,df,_=fine_model.solve(a['r_nm'],a['z_phase_nm'],times)
    projected=np.array([np.interp(m.r,fine_model.r,row) for row in fine])
    max_mesh_rms=float(max(np.sqrt(np.mean((coarse-projected)**2,axis=1))))
    assert max_mesh_rms<.02
    tighter,_,_=fine_model.solve(a['r_nm'],a['z_phase_nm'],times,rtol=1e-8,atol=1e-9)
    time_error=float(np.max(abs(tighter-fine)));assert time_error<.001
    report=dict(passed=True,energy_gradient_directional_error=float(abs(fd-gradient@direction)),energy_dissipation_identity_defect=identity,stationary_cap_max_speed_nm_per_s=cap_speed,radial_mode_relative_amplitude_error=error,maximum_100_vs_200_cell_profile_rms_nm=max_mesh_rms,tighter_integrator_max_difference_nm=time_error,coarse_conservation=dc,fine_conservation=df,scope='Independent capillary graph model verification. No experimental validation or coupled FEA convergence claim.')
    Path('new/verification_results/nonlinear_radial.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':main()
