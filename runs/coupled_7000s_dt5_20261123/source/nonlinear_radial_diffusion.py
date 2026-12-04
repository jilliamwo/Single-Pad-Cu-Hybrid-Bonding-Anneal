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
