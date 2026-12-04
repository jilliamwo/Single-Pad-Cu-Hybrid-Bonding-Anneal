"""Independent planar-energy, kinetic-normalization and coupled scaling checks."""
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from dataclasses import replace
from tempfile import TemporaryDirectory
import json,math
import numpy as np
from model_config import smoke_config
from phase_normalization import energy_scale
from phase_field_solver import kinetic_rate
from run_variational_demo import run


def main():
    cfg=replace(smoke_config(),energy_normalization='physical_v1');L0=500e-9;eps=cfg.interface_width_nm*1e-9
    z=np.linspace(-20,20,200001);phi=.5*(1-np.tanh(z/np.sqrt(2)));dp=-(.5/np.sqrt(2))/np.cosh(z/np.sqrt(2))**2
    integral=np.trapezoid(3/np.sqrt(2)*(phi**2*(1-phi)**2+.5*dp**2),z)
    measured=energy_scale(cfg)/(2*np.pi*L0**2)*(eps/L0)*integral
    np.testing.assert_allclose(measured,1.7,rtol=1e-12)
    wall_jump=energy_scale(cfg)/(2*np.pi*L0**2)*(-.5*eps/L0*cfg.wall_energy_J_m2/1.7)
    np.testing.assert_allclose(wall_jump,-cfg.wall_energy_J_m2,rtol=1e-12)
    mobility_integral=np.trapezoid(16*phi**2*(1-phi)**2,z)
    np.testing.assert_allclose(mobility_integral,8/(3*np.sqrt(2)),rtol=1e-12)
    rates=[]
    for temp in (200.,250.,300.):
        for width in (2.5,5.,10.):
            c=replace(cfg,temperature_C=temp,interface_width_nm=width);e=width*1e-9;T=temp+273.15
            derived=kinetic_rate(c)*L0**4*mobility_integral*(e/L0)**2/2
            Ds=.26e-4*np.exp(-20.7*4184/(8.314462618*T));expected=c.diffusivity_factor*Ds*.3e-9*1.7*1.18e-29/(1.380649e-23*T)
            np.testing.assert_allclose(derived,expected,rtol=1e-12,atol=0);rates.append({'T_C':temp,'width_nm':width,'B_m4_s':derived})
    with TemporaryDirectory(prefix='physical-normalization-') as tmp:
        root=Path(tmp);saved={}
        for version in ('legacy_half_energy','physical_v1'):
            for mode in ('none','two-way'):
                out=root/(version+'_'+mode)
                run(out,regularized=True,plastic_evolution=True,energy_normalization=version,driving_mode=mode)
                with np.load(out/'initial_fields.npz') as f:initial={k:f[k].copy() for k in f.files}
                with np.load(out/'final_fields.npz') as f:final=f['phase'].copy()
                saved[version,mode]=(initial,final)
        np.testing.assert_allclose(saved['physical_v1','none'][1],saved['legacy_half_energy','none'][1],rtol=0,atol=1e-11)
        np.testing.assert_allclose(saved['physical_v1','two-way'][0]['mechanical_chemical_potential'],.5*saved['legacy_half_energy','two-way'][0]['mechanical_chemical_potential'],rtol=1e-8,atol=1e-11)
        with np.load('runs/regularized_plastic_verified_20261111/final_fields.npz') as f:np.testing.assert_allclose(saved['legacy_half_energy','two-way'][1],f['phase'],rtol=0,atol=1e-10)
    report={'passed':True,'planar_surface_energy_J_m2':measured,'wall_energy_jump_J_m2':wall_jump,'mobility_integral_over_eps':mobility_integral,'kinetic_checks':rates,
        'checks':['planar gamma equals input 1.7','wall jump equals negative configured wall-energy difference','integrated kinetic coefficient equals Ds*factor*delta*gamma*Omega/kBT for three temperatures/widths','pure phase trajectory unchanged','initial mechanical chemical potential halved','legacy benchmark reproduced']}
    Path('new/verification_results/physical_normalization.json').write_text(json.dumps(report,indent=2)+'\n');print('PASS: physical normalization and compatibility')


if __name__=='__main__':main()
