"""Experimental variational mechanics force for a retained, frozen cohort mixture.

A local differentiable benchmark, not a birth/removal law. Occupied cells retain
fixed cohort ratios and all intrinsic histories. Crossing into an initially
empty cell is rejected. The returned nodal derivative includes the exact graph
Jacobian and transpose column-mass projection.
"""
from dataclasses import replace
import numpy as np
import ufl
from dolfinx import fem
from dolfinx.fem import petsc
from petsc4py import PETSc
from conservative_occupancy import conservative_occupancy
from geometry_energy_gradient import fraction_height_jacobian,pull_back_graph_gradient
from cohort_energy import energy_expression
from thermoelastic_solver import solve,axisymmetric_strain


class FrozenHistoryForce:
    def __init__(self,engine,projector,reference_height):
        self.engine=engine;self.projector=projector
        self.reference_height=np.array(reference_height,dtype=float,copy=True)
        self.occupancy=engine.occupancy.x.array.copy()
        self.groups=tuple(group.copy() for group in engine.groups)
        self.initial_displacement=engine.result.u_dimless_field
        if self.reference_height.shape!=projector.radii.shape:raise ValueError('Reference graph shape mismatch')
        mapped,_=conservative_occupancy(engine.mesh,engine.g,projector.radii,self.reference_height)
        if not np.allclose(mapped.x.array,self.occupancy,atol=1e-12,rtol=0):
            raise ValueError("Reference graph does not match accepted cohort occupancy")

    def _geometry(self,height):
        e=self.engine;g=e.g
        occupancy,_=conservative_occupancy(e.mesh,g,self.projector.radii,height)
        triangles=e.mesh.geometry.x[e.mesh.geometry.dofmap,:2]
        J=fraction_height_jacobian(triangles,self.projector.radii,height,radius=g.pad_radius_nm/g.L0_nm,
            base=g.base_thickness_nm/g.L0_nm,top=g.mesh_top)
        return occupancy,J

    def _groups_for(self,occupancy):
        if np.any((occupancy.x.array>1e-12)&(self.occupancy==0)):
            raise ValueError('Frozen-history benchmark cannot assign history in previously empty cells')
        ratio=np.divide(occupancy.x.array,self.occupancy,out=np.zeros_like(self.occupancy),where=self.occupancy>0)
        groups=[group.copy() for group in self.groups]
        for group in groups:group.weight.x.array[:]*=ratio;group.weight.x.scatter_forward()
        return groups

    def evaluate(self,phase_values):
        e=self.engine;g=e.g
        change,_=self.projector.project(phase_values);height=self.reference_height+change
        occupancy,J=self._geometry(height)
        groups=self._groups_for(occupancy)
        # Unreachable yield makes this an elastic continuation of accepted plastic
        # histories. Verify explicitly that no history changes during the solve.
        law=e.law if getattr(self,"plastic_evolution",False) else replace(e.law,yield_stress_Pa=1e30)
        result=solve(None,e.mesh,e.cu,e.temperature,g.L0_m,g.pad_radius_nm/g.L0_nm,
            (g.pad_height_nm-g.recess_nm)/g.L0_nm,geometry=g,material_dielectric=e.dielectric,
            plasticity_cu=law,load_factors=[1.],initial_displacement=self.initial_displacement,
            cu_occupancy=occupancy,fractional_occupancy=True,cohorts=groups,residual_void_E_Pa=e.residual_void_E_Pa)
        for old,new in zip(groups,result.cohorts):
            for a,b in zip(old.state.snapshot(),new.state.snapshot()):
                if not getattr(self,"plastic_evolution",False) and not np.array_equal(a,b):raise RuntimeError('Frozen-history solve changed material history')
        phase_gradient=self._differentiate(result,occupancy,J,groups)
        return result,phase_gradient

    def _differentiate(self,result,occupancy,J,prepared):
        e=self.engine;g=e.g
        r=ufl.SpatialCoordinate(e.mesh)[0];strain=axisymmetric_strain(result.u_dimless_field,r)
        weighted=sum(energy_expression(result.cohorts,result.u_dimless_field,e.cu,e.temperature))
        if getattr(self,"plastic_evolution",False):
            H=e.law.hardening_modulus(e.cu.E_Pa);Y=e.law.yield_stress_Pa
            hardening=sum(group.weight*.5*H*group.state.equivalent_strain**2 for group in result.cohorts)
            dissipation=sum(new.weight*Y*(new.state.equivalent_strain-old.state.equivalent_strain)
                for old,new in zip(prepared,result.cohorts))
            integral=lambda expr:float(fem.assemble_scalar(fem.form(expr*r*ufl.dx(metadata={'quadrature_degree':4}))))*2*np.pi*g.L0_m**3
            result.stats['hardening_energy_J']=integral(hardening)
            result.stats['plastic_dissipation_J']=integral(dissipation)
            result.stats['stored_benchmark_energy_J']=result.stats['total_stored_elastic_energy_J']+result.stats['hardening_energy_J']
            result.stats['incremental_potential_J']=result.stats['stored_benchmark_energy_J']+result.stats['plastic_dissipation_J']
            weighted=weighted+hardening+dissipation
        intrinsic=ufl.conditional(ufl.gt(occupancy,0),weighted/ufl.max_value(occupancy,1e-300),0.)
        derivative=intrinsic-.5*e.residual_void_E_Pa*ufl.inner(strain,strain)
        V=occupancy.function_space;q=ufl.TestFunction(V)
        vector=petsc.assemble_vector(fem.form(derivative*q*r*ufl.dx(metadata={'quadrature_degree':4})))
        dof_gradient=vector.array.copy()*2*np.pi*g.L0_m**3;vector.destroy()
        cell_gradient=np.array([dof_gradient[V.dofmap.cell_dofs(c)[0]] for c in range(e.mesh.topology.index_map(2).size_local)])
        phase_gradient=pull_back_graph_gradient(self.projector,J.T@cell_gradient)
        return phase_gradient


def chemical_potential_field(V,nodal_energy_gradient,*,physical_energy_scale_J):
    """Consistent weighted mass solve, so integral(mu*dphi*r dx)=g.dphi/scale."""
    if physical_energy_scale_J<=0 or not np.isfinite(physical_energy_scale_J):raise ValueError('Positive finite energy scale required')
    r=ufl.SpatialCoordinate(V.mesh)[0];q,v=ufl.TrialFunction(V),ufl.TestFunction(V)
    matrix=petsc.assemble_matrix(fem.form(q*v*r*ufl.dx));matrix.assemble()
    rhs=matrix.createVecRight();solution=matrix.createVecRight()
    gradient=np.asarray(nodal_energy_gradient,dtype=float)
    if gradient.shape!=rhs.array.shape or not np.all(np.isfinite(gradient)):raise ValueError('Invalid nodal energy derivative')
    rhs.array[:]=gradient/physical_energy_scale_J
    solver=PETSc.KSP().create(V.mesh.comm);solver.setOperators(matrix);solver.setType('preonly');solver.getPC().setType('lu')
    solver.solve(rhs,solution)
    if solver.getConvergedReason()<=0:raise RuntimeError('Mechanical chemical-potential projection failed')
    field=fem.Function(V,name='mechanical_chemical_potential_normalized');field.x.array[:]=solution.array;field.x.scatter_forward()
    solver.destroy();matrix.destroy();rhs.destroy();solution.destroy()
    return field
