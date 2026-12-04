"""Explicitly separated mechanics, phase and material metadata for research runs."""
import json
from pathlib import Path
import numpy as np


def initialize_research_outputs(out,config,static):
    from phase_field_solver import kinetic_rate
    from phase_normalization import metadata as normalization_metadata
    from dielectric_materials import metadata as dielectric_metadata
    out=Path(out)
    r=static.radii*500;uz=static.uz*500
    np.savetxt(out/'initial_thermomechanical_surface.csv',np.column_stack((r,uz)),delimiter=',',header='reference_r_nm,uz_nm',comments='')
    if static.native_result is not None:
        from initial_profile import height
        from thermoelastic_solver import ReferenceGeometry
        g=ReferenceGeometry(recess_nm=config.recess_nm)
        z=height(g,static.radii,config.center_offset_nm)*g.L0_nm
        np.savetxt(out/'initial_reference_profile.csv',np.column_stack((r,z,z+uz)),delimiter=',',header='reference_r_nm,reference_z_nm,thermally_shifted_z_nm',comments='')
    data={'initial_profile':{'center_offset_nm':config.center_offset_nm,'shape':'parabolic, fixed rim; negative dished, positive protruded','initial_Cu_volume_m3':static.native_result.stats['Cu_volume_m3'] if static.native_result else None},'dielectric':dielectric_metadata(config.dielectric),'normalization':normalization_metadata(config),'recess_nm':config.recess_nm,'reference_Cu_top_nm':1000-config.recess_nm,'temperature_C':config.temperature_C,'reference_C':config.reference_C,
          'kinetic_rate_per_s':kinetic_rate(config),'diffusivity_factor':config.diffusivity_factor,
          'wall_energy_J_m2':config.wall_energy_J_m2,'nominal_surface_energy_J_m2':1.7,'surface_energy_J_m2':normalization_metadata(config)['planar_surface_energy_J_m2'],
          'wall_energy_convention':'Delta gamma = gamma_wall_void - gamma_wall_Cu; negative values favor exposing the wall and produce a downward outward surface slope.',
          'wall_equivalent_Young_angle_deg':float(np.degrees(np.arccos(np.clip(config.wall_energy_J_m2/1.7,-1,1)))),
          'wall_interface':'Cu/Ta-TaN liner; liner presence confirmed by user.',
          'liner_representation':'Effective phase wall energy only; no separate liner mechanics domain or liner diffusion pathway.',
          'wall_parameter_provenance':'The default -0.651 J/m2 is inherited from the legacy Cu/Ta-TaN apparent-angle interpretation. Liner identity is confirmed, but this numerical value is not independently validated for the current sample; nondefault values are prescribed scenario inputs.',
          'initial_center_uz_nm':float(uz[0]),'initial_max_uz_nm':float(max(uz)),
          'material_assumption':'Cu and selected dielectric E, nu, CTE, and Cu J2 yield/hardening remain constant across temperature. Dielectric is elastic; polymers have no viscoelasticity/creep. Ta/TaN wall energy is unchanged across dielectric choices.',
          'mechanics':static.metadata,
          'coordinates':'FEA reference z is phase z + 500 nm. Mechanical XDMF coordinates normalized by 500 nm; displacement fields in metres, stresses in Pa, energy density in J/m³.',
          'interpretation':'Initial uz is constrained thermoelastoplastic response, not free thermal expansion. Phase contour change and mass-equivalent reference graph change are separate diagnostics; do not add them to uz as a physical contact surface.'}
    (out/'research_metadata.json').write_text(json.dumps(data,indent=2)+'\n')


def export_mechanics(out,stage,result):
    from dolfinx import io
    mesh=result.u_field.function_space.mesh
    with io.XDMFFile(mesh.comm,str(Path(out)/f'mechanics_{stage}.xdmf'),'w') as x:
        x.write_mesh(mesh)
        for field in (result.u_field,*result.sigma_components.values(),result.W_full_field):x.write_function(field,0.)
    (Path(out)/f'mechanics_{stage}_stats.json').write_text(json.dumps(result.stats,indent=2,default=float)+'\n')
