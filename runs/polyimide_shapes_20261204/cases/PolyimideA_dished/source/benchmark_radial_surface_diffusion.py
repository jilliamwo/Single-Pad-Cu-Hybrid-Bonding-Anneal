"""Independent small-slope Mullins benchmark for the radial pad surface.

h_t=-B Laplacian_r(Laplacian_r h), h_r(R)=s, (Laplacian_r h)_r(R)=0.
Annular finite volumes and a matrix exponential; no phase field or mechanics solve.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.special import j0,jn_zeros
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt


def evolve(radius,n,B,slope,initial_r,initial_h,times):
    edges=np.linspace(0,radius,n+1);dr=radius/n;r=(edges[:-1]+edges[1:])/2
    weights=(edges[1:]**2-edges[:-1]**2)/2
    L=np.zeros((n,n))
    for i in range(n-1):
        g=edges[i+1]/dr
        L[i,i]-=g/weights[i];L[i,i+1]+=g/weights[i]
        L[i+1,i]+=g/weights[i+1];L[i+1,i+1]-=g/weights[i+1]
    b=np.zeros(n);b[-1]=radius*slope/weights[-1]
    root=np.sqrt(weights);symmetric=root[:,None]*L/root[None,:]
    np.testing.assert_allclose(symmetric,symmetric.T,atol=1e-14)
    eigen,U=eigh(symmetric);eigen[-1]=0.
    h0=np.interp(r,initial_r,initial_h);mean=np.dot(weights,h0)/sum(weights)
    coefficient=U.T@(root*(h0-mean));forcing=U.T@(root*(-B*L@b));forcing[-1]=0.
    rate=B*eigen**2;profiles=[]
    for t in times:
        gain=np.divide(-np.expm1(-rate*t),rate,out=np.full_like(rate,t),where=rate>0)
        profiles.append(mean+(U@(np.exp(-rate*t)*coefficient+gain*forcing))/root)
    return r,h0,np.array(profiles),weights


def main(folder,output):
    p=Path(folder);out=Path(output)
    if out.exists():raise ValueError('Choose a new output directory')
    cfg=json.loads((p/'config.json').read_text());g=json.loads((p/'geometry.json').read_text())
    a=np.genfromtxt(p/'phase_contour_history.csv',delimiter=',',names=True);initial=a[a['time_s']==0]
    T=cfg['temperature_C']+273.15
    Ds=.26e-4*np.exp(-20.7*4184/(8.314462618*T))
    B=cfg['diffusivity_factor']*Ds*.30e-9*1.7*1.18e-29/(1.380649e-23*T)*1e36
    cosine=cfg['wall_energy_J_m2']/1.7
    if abs(cosine)>=1:raise ValueError('Finite contact slope required')
    slope=cosine/np.sqrt(1-cosine*cosine)
    times=np.unique(a['time_s']);R=g['pad_radius_nm'];rows=[];solutions=[]
    for n in [100,200]:
        r,h0,h,w=evolve(R,n,B,slope,initial['r_nm'],initial['z_phase_nm'],times)
        mass_error=float(max(abs((h-h0)@w))/sum(w))
        assert mass_error<1e-9
        solutions.append((r,h0,h,w))
        actual=a[a['time_s']==times[-1]];sample=np.interp(r,actual['r_nm'],actual['z_phase_nm'])
        rows.append(dict(radial_cells=n,innermost_radius_nm=float(r[0]),center_cell_change_nm=float(h[-1,0]-h0[0]),phase_center_cell_change_nm=float(sample[0]-h0[0]),final_contour_rmse_nm=float(np.sqrt(np.mean((h[-1]-sample)**2))),peak_radius_nm=float(r[np.argmax(h[-1])]),maximum_mean_height_mass_error_nm=mass_error))
    r,h0,h,w=solutions[-1]
    r1,h01,h1,_=solutions[0]
    difference=h1[-1]-np.interp(r1,r,h[-1]);mesh_rmse=float(np.sqrt(np.mean(difference**2)))
    assert mesh_rmse<.02, 'Reference radial resolution gate failed'
    # Flat neutral surface must remain exactly flat; isolates integration errors.
    _,flat0,flat,_=evolve(R,100,B,0.,np.array([0.,R]),np.array([1.,1.]),times)
    assert np.max(abs(flat-flat0))<1e-12
    # Independent analytical radial eigenmode: J0(k*r), J1(k*R)=0.
    # With neutral boundaries its amplitude decays as exp(-B*k^4*t).
    k=float(jn_zeros(1,1)[0])/R
    mode_r=(np.arange(200)+.5)*R/200;mode=j0(k*mode_r)
    _,mode0,mode_h,mode_w=evolve(R,200,B,0.,mode_r,mode,[0.,times[-1]])
    centered=mode0-np.dot(mode_w,mode0)/sum(mode_w)
    measured=float(np.dot(mode_w*centered,mode_h[-1])/np.dot(mode_w*centered,mode0))
    expected=float(np.exp(-B*k**4*times[-1]));rate_error=abs(measured/expected-1)
    assert rate_error<.001, 'Analytical radial mode decay gate failed'
    fig,axes=plt.subplots(1,2,figsize=(11,4.5),layout='constrained')
    actual=a[a['time_s']==times[-1]]
    axes[0].plot(actual['r_nm'],actual['z_phase_nm']+g['base_thickness_nm'],label='Coupled phase field')
    axes[0].plot(r,h[-1]+g['base_thickness_nm'],'--',label='Independent small-slope diffusion')
    axes[0].set(xlabel='Radius (nm)',ylabel='Global height (nm)',title=f'Final surface at {times[-1]:g} s')
    axes[1].plot(times,[a[a['time_s']==t]['change_from_initial_nm'][0] for t in times],label='Phase field at axis')
    axes[1].plot(times,h[:,0]-h0[0],'--',label=f'Independent diffusion at r={r[0]:g} nm')
    axes[1].set(xlabel='Time (s)',ylabel='Change since thermal initialization (nm)',title='Center evolution');axes[1].axhline(0,color='0.5',ls=':')
    for ax in axes:ax.legend(fontsize=8);ax.grid(alpha=.2)
    report=dict(B_nm4_per_s=float(B),wall_slope=float(slope),cases=rows,reference_resolution_rmse_nm=mesh_rmse,flat_neutral_check_passed=True,analytical_radial_mode=dict(measured_amplitude_ratio=measured,expected_amplitude_ratio=expected,relative_error=rate_error,tolerance=.001),scope='Independent sharp-interface small-slope numerical model sharing the assumed diffusivity and wall preference. No FEA feedback, plasticity, phase thickness, experimental validation, or proof of full nonlinear spatial convergence. Moderate wall slopes make linearization approximate.')
    out.mkdir(parents=True);fig.savefig(out/'sharp_interface_comparison.png',dpi=180);plt.close(fig)
    (out/'comparison.json').write_text(json.dumps(report,indent=2)+'\n');np.savetxt(out/'center_history.csv',np.column_stack([times,h[:,0]-h0[0]]),delimiter=',',header='time_s,innermost_cell_height_change_nm',comments='');print(json.dumps(report,indent=2))


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder');p.add_argument('--output',required=True);a=p.parse_args();main(a.folder,a.output)
