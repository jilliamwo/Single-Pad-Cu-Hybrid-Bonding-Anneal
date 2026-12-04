"""Bounded experimental attachment-cohort adapter for phase/mechanics feedback.

Loss removes each local cohort proportionally. Growth is virgin Cu, attached
at original reference or stress-free in the previous displacement field. The
latter uses residual-void displacement in previously empty cells. These are
explicit hypotheses, not a validated diffusion/history transport law.
"""
import numpy as np
import ufl
from dolfinx import fem
from cohort_plasticity import FECohort,copy_field
from plasticity import PlasticState
from evolving_mechanics import EvolvingMechanics,MechanicalTrial
from conservative_occupancy import conservative_occupancy
from thermoelastic_solver import solve,axisymmetric_strain


class CohortMechanics(EvolvingMechanics):
    def __init__(self,*args,attachment_reference='stress_free_at_attachment',max_cohorts=8,**kwargs):
        if attachment_reference not in ('original','stress_free_at_attachment'):
            raise ValueError('Unknown attachment reference')
        if not isinstance(max_cohorts,int) or max_cohorts<1:raise ValueError('Positive cohort cap required')
        super().__init__(*args,occupancy_mode='fractional',**kwargs)
        self.attachment_reference=attachment_reference;self.max_cohorts=max_cohorts
        state=self.result.plastic_state
        self.groups=(FECohort(copy_field(self.occupancy),fem.Function(state.strain.function_space),
            PlasticState(copy_field(state.strain),copy_field(state.equivalent_strain))),)

    def prepare(self,occupancy):
        old=self.occupancy.x.array;new=occupancy.x.array
        keep=np.divide(np.minimum(new,old),old,out=np.zeros_like(old),where=old>0)
        groups=[]
        for source in self.groups:
            group=source.copy();group.weight.x.array[:]*=keep;group.weight.x.scatter_forward()
            if np.any(group.weight.x.array>0):groups.append(group)
        gained=np.maximum(new-old,0.)
        if np.any(gained>0):
            if len(groups)>=self.max_cohorts:
                raise ValueError('Attachment cohort cap reached; no automatic history merging is allowed')
            weight=copy_field(occupancy);weight.x.array[:]=gained;weight.x.scatter_forward()
            template=self.groups[0].state
            offset=fem.Function(template.strain.function_space,name='attachment_reference_offset')
            if self.attachment_reference=='stress_free_at_attachment':
                r=ufl.SpatialCoordinate(self.mesh)[0]
                expr=axisymmetric_strain(self.result.u_dimless_field,r)-self.cu.alpha_1_K*(self.temperature-self.cu.T_ref_K)*ufl.Identity(3)
                offset.interpolate(fem.Expression(expr,offset.function_space.element.interpolation_points))
                offset.x.scatter_forward()
            state=PlasticState(fem.Function(template.strain.function_space),fem.Function(template.equivalent_strain.function_space))
            groups.append(FECohort(weight,offset,state))
        return tuple(groups)

    def propose(self,radii,phase_surface):
        reference=self.mapping.reference_surface(radii,phase_surface)
        occupancy,gd=conservative_occupancy(self.mesh,self.g,radii,reference)
        groups=self.prepare(occupancy)
        result=solve(None,self.mesh,self.cu,self.temperature,self.g.L0_m,
            self.g.pad_radius_nm/self.g.L0_nm,(self.g.pad_height_nm-self.g.recess_nm)/self.g.L0_nm,
            geometry=self.g,material_dielectric=self.dielectric,plasticity_cu=self.law,
            load_factors=[1.],initial_displacement=self.result.u_dimless_field,
            cu_occupancy=occupancy,fractional_occupancy=True,cohorts=groups)
        r=ufl.SpatialCoordinate(self.mesh)[0]
        integral=lambda f:float(fem.assemble_scalar(fem.form(f*r*ufl.dx)))
        before=integral(self.occupancy);after=integral(occupancy)
        diagnostics={'occupancy_mode':'fractional','attachment_reference':self.attachment_reference,
            'removal_policy':'proportional_local_cohorts','cohort_count':len(result.cohorts),
            'conservative_geometry':gd,'changed_cells':int(np.count_nonzero(occupancy.x.array!=self.occupancy.x.array)),
            'previous_reference_Cu_volume_without_2pi':before,'trial_reference_Cu_volume_without_2pi':after,
            'relative_reference_Cu_volume_change':(after-before)/before,
            'fractional_volume_error_relative_to_graph':(after-gd['graph_volume_without_2pi'])/gd['graph_volume_without_2pi'],
            'mechanics_surface':{'r_reference_dimless':np.asarray(radii).tolist(),'z_reference_dimless':reference.tolist()},
            'mechanics':{k:result.stats[k] for k in ('Cu_volume_m3','Cu_stored_elastic_energy_J',
                'total_stored_elastic_energy_J','W_max_J_m3','W_mean_J_m3','max_equivalent_plastic_strain','solve_time_s')}}
        diagnostics['mechanics'].update(result.stats['plastic_load_history'][-1])
        return MechanicalTrial(self,self.version,occupancy,result,diagnostics,occupancy)

    def commit(self,trial):
        if trial.owner is not self or trial.version!=self.version:
            raise ValueError('Cannot commit a foreign or stale cohort trial')
        if trial.result.cohorts is None:raise ValueError('Missing cohort histories')
        super().commit(trial)
        self.groups=trial.result.cohorts
