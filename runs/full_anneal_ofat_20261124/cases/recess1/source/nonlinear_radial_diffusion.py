"""Conservative nonlinear axisymmetric graph surface diffusion in nm and seconds.

kappa = (r*h_r/sqrt(1+h_r^2))_r/r
h_t = -B*(r*kappa_r/sqrt(1+h_r^2))_r/r
Outer slope obeys h_r/sqrt(1+h_r^2)=Delta_gamma/gamma; zero outer flux.
No FEA or contact; an independent capillary benchmark, not a replacement model.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import diags


class RadialGraph:
    def __init__(self,radius,n,B,wall_cosine):
        if radius<=0 or n<4 or B<=0 or abs(wall_cosine)>=1:raise ValueError('Invalid graph parameters')
        self.R=radius;self.n=n;self.B=B;self.c=wall_cosine;self.dr=radius/n
        self.edges=np.linspace(0,radius,n+1);self.r=(self.edges[1:]+self.edges[:-1])/2
        self.w=(self.edges[1:]**2-self.edges[:-1]**2)/2

    def curvature(self,h):
        slopes=np.diff(h)/self.dr
        q=np.r_[0.,slopes/np.sqrt(1+slopes**2),self.c]
        return np.diff(self.edges*q)/self.w,slopes

    def rhs(self,t,h):
        k,slopes=self.curvature(h)
        flux=np.zeros(self.n+1)
        flux[1:-1]=-self.B*self.edges[1:-1]*np.diff(k)/self.dr/np.sqrt(1+slopes**2)
        return np.diff(flux)/self.w

    def energy(self,h):
        slopes=np.diff(h)/self.dr
        # Dimensionless gamma and omitted constant area factors. Exact discrete
        # gradient is -w*kappa; the outer slope is encoded as wall work.
        return np.sum(self.edges[1:-1]*self.dr*(np.sqrt(1+slopes**2)-1))-self.R*self.c*h[-1]

    def dissipation(self,h):
        k,s=self.curvature(h)
        return self.B*np.sum(self.edges[1:-1]/self.dr/np.sqrt(1+s*s)*np.diff(k)**2)

    def solve(self,initial_r,initial_h,times,rtol=1e-7,atol=1e-8):
        times=np.asarray(times,dtype=float)
        if times[0]!=0 or np.any(np.diff(times)<=0):raise ValueError('Increasing times starting at zero required')
        h0=np.interp(self.r,initial_r,initial_h);mean=np.dot(self.w,h0)/sum(self.w)
        sparsity=diags([np.ones(self.n-abs(k)) for k in range(-2,3)],range(-2,3),format='csc')
        result=solve_ivp(self.rhs,(0,float(times[-1])),h0-mean,t_eval=times,method='BDF',rtol=rtol,atol=atol,jac_sparsity=sparsity)
        if not result.success:raise RuntimeError(result.message)
        relative=result.y.T;heights=relative+mean
        energies=np.array([self.energy(h) for h in relative])
        mass_error=float(max(abs((relative-relative[0])@self.w))/sum(self.w))
        energy_increase=float(max(np.diff(energies)))
        if mass_error>1e-7 or energy_increase>1e-7*max(1.,abs(energies[0])):
            raise RuntimeError('Nonlinear graph conservation/energy gate failed')
        return heights,dict(maximum_mean_height_mass_error_nm=mass_error,maximum_saved_energy_increment=energy_increase,nfev=result.nfev,njev=result.njev),energies


def run_reference(folder,output,duration_s=7000.):
    import json
    from pathlib import Path
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from benchmark_radial_surface_diffusion import evolve
    folder=Path(folder);output=Path(output)
    if output.exists():raise ValueError('Choose a new reference output directory')
    if not np.isfinite(duration_s) or duration_s<=0:raise ValueError('Positive finite duration required')
    config=json.loads((folder/'config.json').read_text());geometry=json.loads((folder/'geometry.json').read_text())
    data=np.genfromtxt(folder/'phase_contour_history.csv',delimiter=',',names=True);initial=data[data['time_s']==0]
    T=config['temperature_C']+273.15
    Ds=.26e-4*np.exp(-20.7*4184/(8.314462618*T))
    B=config['diffusivity_factor']*Ds*.30e-9*1.7*1.18e-29/(1.380649e-23*T)*1e36
    c=config['wall_energy_J_m2']/1.7
    model=RadialGraph(geometry['pad_radius_nm'],200,B,c)
    times=np.unique(np.r_[np.linspace(0,duration_s,701),[t for t in [100,300,1000,3000] if t<duration_s]])
    h,diagnostics,energies=model.solve(initial['r_nm'],initial['z_phase_nm'],times)
    _,_,linear,_=evolve(model.R,model.n,B,c/np.sqrt(1-c*c),initial['r_nm'],initial['z_phase_nm'],times)
    change=h[:,0]-h[0,0];minimum=int(np.argmin(change))
    recover=np.flatnonzero((np.arange(len(times))>minimum)&(change>=0))
    center_peak=np.flatnonzero((np.arange(len(times))>minimum)&(np.argmax(h,axis=1)==0))
    base=geometry['base_thickness_nm'];nominal=base+geometry['pad_height_nm']-geometry['recess_nm']
    report=dict(source_run=str(folder.resolve()),duration_s=float(duration_s),radial_cells=model.n,B_nm4_per_s=float(B),wall_cosine=c,diagnostics=diagnostics,
                sampled_minimum_time_s=float(times[minimum]),minimum_center_change_nm=float(change[minimum]),
                sampled_thermal_height_recovery_time_s=float(times[recover[0]]) if len(recover) else None,
                sampled_near_axis_peak_time_s=float(times[center_peak[0]]) if len(center_peak) else None,
                final_center_change_nm=float(change[-1]),final_center_above_nominal_nm=float(h[-1,0]+base-nominal),final_peak_radius_nm=float(model.r[np.argmax(h[-1])]),
                scope='Nonlinear capillary reference only; same assumed diffusivity and wall energy, thermally initialized shape, no FEA feedback or opposing-pad contact. Event times have output-grid resolution, not experimental precision.')
    output.mkdir(parents=True)
    np.savez_compressed(output/'profiles.npz',r_nm=model.r,time_s=times,z_phase_nm=h,linear_z_phase_nm=linear,normalized_energy=energies)
    np.savetxt(output/'center_history.csv',np.column_stack([times,change,h[:,0]+base,model.r[np.argmax(h,axis=1)],energies]),delimiter=',',header='time_s,center_change_nm,center_global_z_nm,peak_radius_nm,normalized_energy',comments='')
    (output/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
    (output/'source_config.json').write_text(json.dumps(config,indent=2)+'\n')
    fig,axes=plt.subplots(1,2,figsize=(11,4.5),layout='constrained')
    axes[0].plot(times,change,label='Nonlinear curvature and surface metric')
    axes[0].plot(times,linear[:,0]-linear[0,0],'--',label='Small-slope reference')
    axes[0].axhline(0,color='0.5',ls=':');axes[0].set(xlabel='Isothermal time (s)',ylabel='Near-axis change since thermal initialization (nm)',title='Independent capillary prediction')
    for t in [0.,300.,1000.,3000.,duration_s]:
        if t>duration_s:continue
        i=np.argmin(abs(times-t));axes[1].plot(model.r,h[i]+base,label=f'{times[i]:g} s')
    axes[1].set(xlabel='Radius (nm)',ylabel='Global height (nm)',title='Free surface: no opposing pad')
    for ax in axes:ax.legend(fontsize=8);ax.grid(alpha=.2)
    fig.savefig(output/'nonlinear_evolution.png',dpi=180);plt.close(fig)
    print(json.dumps(report,indent=2))


if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('folder');p.add_argument('--output',required=True);p.add_argument('--duration-s',type=float,default=7000.)
    a=p.parse_args();run_reference(a.folder,a.output,a.duration_s)
