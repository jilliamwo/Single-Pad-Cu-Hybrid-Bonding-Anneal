"""Incremental variational J2 extension of the regularized spatial-history model.

Assumes psi_h=H*p^2/2 and dissipation Y*Delta_p. Local histories persist on
removal/regrowth (Eulerian memory); no material-history advection is claimed.
"""
from cohort_plasticity import copy_field
from plasticity import PlasticState
from regularized_history_force import RegularizedHistoryForce


class RegularizedPlasticForce(RegularizedHistoryForce):
    plastic_evolution=True

    def __init__(self,*args,**kwargs):
        super().__init__(*args,**kwargs)
        self.version=0

    def evaluate(self,phase_values):
        result,gradient=super().evaluate(phase_values)
        result._force_owner=self;result._force_version=self.version
        return result,gradient

    def accepted_gradient(self,result,phase_values):
        """Derivative for the next increment: zero accumulated trial dissipation.

        Restore proposal statistics after evaluating the next-increment tangent.
        No accepted material state is changed here.
        """
        self._check(result)
        change,_=self.projector.project(phase_values)
        occupancy,J=self._geometry(self.reference_height+change)
        stats=result.stats.copy()
        try:return self._differentiate(result,occupancy,J,result.cohorts)
        finally:result.stats=stats

    def _check(self,result):
        if getattr(result,'_force_owner',None) is not self or getattr(result,'_force_version',None)!=self.version:
            raise ValueError('Foreign or stale variational material trial')

    def commit(self,result):
        self._check(result)
        # Ratios remain fixed; only converged integration-point histories advance.
        groups=[group.copy() for group in self.groups]
        for group,solved in zip(groups,result.cohorts):
            group.state=PlasticState(copy_field(solved.state.strain),copy_field(solved.state.equivalent_strain))
        self.groups=tuple(groups);self.initial_displacement=result.u_dimless_field
        self.version+=1
