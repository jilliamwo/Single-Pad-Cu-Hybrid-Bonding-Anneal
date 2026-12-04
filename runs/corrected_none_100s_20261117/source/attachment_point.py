"""Isolated small-strain Cu cohort prototype; NOT used by the FEA solver.

Each group retains its own reference offset, plastic strain and hardening state.
Prescribed strain is shared. No material-group merging or transport is inferred.
"""
from dataclasses import dataclass,replace
import numpy as np


def tensor(value):
    a=np.array(value,dtype=float,copy=True)
    if a.shape!=(3,3) or not np.all(np.isfinite(a)) or not np.allclose(a,a.T,atol=1e-14,rtol=0):
        raise ValueError('Expected finite symmetric 3x3 tensor')
    a.setflags(write=False)
    return a


@dataclass(frozen=True)
class Material:
    E:float=129e9
    nu:float=.34
    alpha:float=17e-6
    reference_K:float=295.15
    yield_Pa:float=172.3e6
    tangent_Pa:float=517e6

    def __post_init__(self):
        if not np.all(np.isfinite([self.E,self.nu,self.alpha,self.reference_K,self.yield_Pa,self.tangent_Pa])):
            raise ValueError('Finite material properties required')
        if self.E<=0 or not -1<self.nu<.5 or self.reference_K<=0 or self.yield_Pa<=0 or not 0<=self.tangent_Pa<self.E:
            raise ValueError('Invalid material properties')

    @property
    def mu(self):return self.E/(2*(1+self.nu))
    @property
    def lam(self):return self.E*self.nu/((1+self.nu)*(1-2*self.nu))
    @property
    def H(self):return self.E*self.tangent_Pa/(self.E-self.tangent_Pa)
    def stress(self,e):return 2*self.mu*e+self.lam*np.trace(e)*np.eye(3)
    def thermal(self,T):
        if not np.isfinite(T) or T<=0:raise ValueError('Positive finite temperature required')
        return self.alpha*(T-self.reference_K)*np.eye(3)


@dataclass(frozen=True)
class Cohort:
    fraction:float
    reference_offset:np.ndarray
    plastic_strain:np.ndarray
    p:float=0.

    def __post_init__(self):
        if not np.isfinite(self.fraction) or self.fraction<=0 or not np.isfinite(self.p) or self.p<0:
            raise ValueError('Positive fraction and nonnegative finite history required')
        object.__setattr__(self,'reference_offset',tensor(self.reference_offset))
        object.__setattr__(self,'plastic_strain',tensor(self.plastic_strain))
        if abs(np.trace(self.plastic_strain))>1e-12:raise ValueError('J2 plastic strain must be traceless')
        if np.sqrt(2/3*np.sum(self.plastic_strain**2))>self.p+1e-12:
            raise ValueError('Equivalent history cannot be smaller than net plastic strain norm')


@dataclass(frozen=True)
class PointState:
    groups:tuple=()

    def __post_init__(self):
        groups=tuple(self.groups)
        if any(not isinstance(g,Cohort) for g in groups) or sum(g.fraction for g in groups)>1+1e-12:
            raise ValueError('Cohorts must fit within unit total volume')
        object.__setattr__(self,'groups',groups)

    def attach(self,fraction,strain,T,material,*,reference):
        eps=tensor(strain);thermal=material.thermal(T)
        if reference=='original':offset=np.zeros((3,3))
        elif reference=='stress_free_at_attachment':offset=eps-thermal
        else:raise ValueError('Explicit attachment reference required')
        return PointState(self.groups+(Cohort(fraction,offset,np.zeros((3,3))),))

    def retain(self,fractions):
        """Explicit remaining fraction per group; no implicit mixing/removal rule."""
        if len(fractions)!=len(self.groups):raise ValueError('One retained fraction per group required')
        groups=[]
        for group,fraction in zip(self.groups,fractions):
            if not np.isfinite(fraction) or not 0<=fraction<=group.fraction:
                raise ValueError('Retained fractions must lie between zero and old fraction')
            if fraction:groups.append(replace(group,fraction=float(fraction)))
        return PointState(tuple(groups))


def trial(state,strain,T,material):
    """Pure constitutive update: return a candidate, leaving input unchanged.

    Stress/energy are per full cell volume, weighted once by cohort fraction.
    The unoccupied fraction contributes nothing in this isolated prototype.
    """
    eps=tensor(strain);thermal=material.thermal(T)
    groups=[];stress=np.zeros((3,3));energy=0.;records=[]
    for group in state.groups:
        e_trial=eps-thermal-group.reference_offset-group.plastic_strain
        sigma_trial=material.stress(e_trial)
        dev=sigma_trial-np.trace(sigma_trial)/3*np.eye(3)
        q=float(np.sqrt(1.5*np.sum(dev**2)))
        dp=max(q-material.yield_Pa-material.H*group.p,0)/(3*material.mu+material.H)
        dep=(1.5*dp/q)*dev if q>0 else np.zeros((3,3))
        new=replace(group,plastic_strain=group.plastic_strain+dep,p=group.p+dp)
        elastic=eps-thermal-new.reference_offset-new.plastic_strain
        sigma=material.stress(elastic);W=.5*float(np.sum(sigma*elastic))
        deviator=sigma-np.trace(sigma)/3*np.eye(3)
        violation=float(np.sqrt(1.5*np.sum(deviator**2))-material.yield_Pa-material.H*new.p)
        stress+=new.fraction*sigma;energy+=new.fraction*W;groups.append(new)
        records.append({'fraction':new.fraction,'p':new.p,'dp':dp,'yield_violation_Pa':violation,'elastic_energy_J_m3':W,'stress_Pa':sigma.tolist()})
    if not np.all(np.isfinite(stress)) or not np.isfinite(energy):raise ValueError('Nonfinite constitutive result')
    return PointState(tuple(groups)),{'stress_Pa':stress.tolist(),'stored_elastic_energy_J_m3':energy,
        'weighted_p':sum(g.fraction*g.p for g in groups),'cohorts':records}
