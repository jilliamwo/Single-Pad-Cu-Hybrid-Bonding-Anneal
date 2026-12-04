"""Smooth variational elastic benchmark with an explicit frozen spatial extension.

Initial Cu retains its local cohort ratios/history. Initially empty cells are
assigned virgin, original-reference Cu when occupied. These reference/history
fields are fixed in space, including on loss and regrowth; they are NOT material
advection or a validated birth law. Only occupancy and equilibrium evolve.
"""
import numpy as np
from dolfinx import fem
from plasticity import PlasticState
from cohort_plasticity import FECohort,copy_field
from frozen_history_force import FrozenHistoryForce
from smooth_occupancy import smooth_occupancy


class RegularizedHistoryForce(FrozenHistoryForce):
    def __init__(self,engine,projector,reference_height,*,half_width_nm):
        self.engine=engine;self.projector=projector
        self.reference_height=np.array(reference_height,dtype=float,copy=True)
        self.half_width_nm=float(half_width_nm)
        if not np.isfinite(self.half_width_nm) or self.half_width_nm<=0:raise ValueError('Positive finite regularization width required')
        if self.reference_height.shape!=projector.radii.shape:raise ValueError('Reference graph shape mismatch')
        self.initial_displacement=engine.result.u_dimless_field
        self.occupancy=engine.occupancy.x.array.copy()
        # Store cohort ratios, not material fractions; evaluate multiplies by f.
        ratios=[]
        for source in engine.groups:
            group=source.copy()
            group.weight.x.array[:]=np.divide(group.weight.x.array,self.occupancy,
                out=np.zeros_like(self.occupancy),where=self.occupancy>0)
            group.weight.x.scatter_forward();ratios.append(group)
        template=engine.groups[0]
        weight=copy_field(template.weight);weight.x.array[:]=(self.occupancy==0);weight.x.scatter_forward()
        virgin=PlasticState(fem.Function(template.state.strain.function_space),fem.Function(template.state.equivalent_strain.function_space))
        ratios.append(FECohort(weight,fem.Function(template.offset.function_space),virgin))
        self.groups=tuple(ratios)
        if not np.allclose(sum(g.weight.x.array for g in self.groups),1.,rtol=0,atol=1e-12):
            raise ValueError('Frozen spatial cohort ratios must partition every cell')
        self._geometry(self.reference_height) # Validate geometry and smoothing support now.

    def _geometry(self,height):
        return smooth_occupancy(self.engine.mesh,self.engine.g,self.projector.radii,height,self.half_width_nm)

    def _groups_for(self,occupancy):
        groups=[group.copy() for group in self.groups]
        for group in groups:
            group.weight.x.array[:]*=occupancy.x.array;group.weight.x.scatter_forward()
        return groups
