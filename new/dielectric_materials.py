"""Frozen mechanical inputs for controlled dielectric sensitivity studies.

E and nu are the rounded export-reconstructed inputs in the archived plasticity
comparison; CTEs are its declared nominal inputs, not fits made by this module.
Copper remains fixed across this sweep, including the Polyimide cases.
"""
DIELECTRICS={
    'Diamond': dict(E_Pa=1050e9,nu=.1,alpha_1_K=1.07e-6),
    'SiO2': dict(E_Pa=73e9,nu=.17,alpha_1_K=.55e-6),
    'SiCOH': dict(E_Pa=6e9,nu=.22,alpha_1_K=12e-6),
    'SiCN': dict(E_Pa=150e9,nu=.25,alpha_1_K=3e-6),
    'PolyimideA': dict(E_Pa=1.7e9,nu=.34,alpha_1_K=55e-6),
    'PolyimideB': dict(E_Pa=3.2e9,nu=.34,alpha_1_K=23e-6),
    'BCB': dict(E_Pa=2.9e9,nu=.34,alpha_1_K=42e-6),
}


def material(name,reference_C=22.):
    from dataclasses import replace
    from thermoelastic_solver import sio2_dielectric
    if name not in DIELECTRICS:raise ValueError('Unsupported dielectric: '+str(name))
    # Heat transport is not solved in this workflow. Unspecified transport
    # coefficients are explicit None rather than borrowed SiO2 measurements.
    transport={} if name=='SiO2' else dict(k_W_mK=None,rho_cp_J_m3K=None)
    return replace(sio2_dielectric(),name=name,T_ref_K=reference_C+273.15,**DIELECTRICS[name],**transport)


def metadata(name):
    return dict(name=name,**DIELECTRICS[name],source=('https://e6cvd.com/media/wysiwyg/pdf/Diamond_Handbook_2024.pdf' if name=='Diamond' else 'new/calibration_results/plasticity/sweep/results.json'),
                diamond_assumption=('Isotropic elastic approximation; 300 K CTE 1.07e-6/K held constant across the full thermal increment. Actual diamond CTE rises with temperature; not a measured film-specific or temperature-integrated model.' if name=='Diamond' else None),
                scope='Constant elastic dielectric and nominal CTE; no viscoelasticity, dielectric plasticity or temperature-dependent constitutive properties. Heat-transport properties are not supplied for non-SiO2 materials; this is an isothermal study.',
                copper_policy='Fixed Cu E=129 GPa, nu=0.34, alpha=17e-6/K and existing J2 law for all cases; does not reproduce the different Cu elastic constants in legacy Polyimide exports.')
