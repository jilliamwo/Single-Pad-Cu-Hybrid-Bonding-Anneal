"""Independent finite-difference check of the implemented phase driving potential."""
import json
from pathlib import Path
import numpy as np
import ufl
from basix.ufl import element,mixed_element
from dolfinx import fem,mesh as dm
from mpi4py import MPI
from model_config import smoke_config
from phase_field_solver import residual
from phase_energy import phase_potential


def main():
    config=smoke_config();mesh=dm.create_rectangle(MPI.COMM_WORLD,[[0.,0.],[.5,1.1]],[8,12])
    P=element('Lagrange',mesh.basix_cell(),1);V=fem.functionspace(mesh,P)
    M=fem.functionspace(mesh,mixed_element([P,P]))
    current=fem.Function(M);old=fem.Function(M);direction=fem.Function(M)
    current.sub(0).interpolate(lambda x:.23+.18*x[0]+.12*x[1])
    current.sub(1).interpolate(lambda x:.7-.2*x[1]);old.x.array[:]=current.x.array
    direction.sub(1).interpolate(lambda x:.4+.13*x[0]-.08*x[1])
    phi=fem.Function(V);phi.interpolate(current.sub(0));eta=fem.Function(V);eta.interpolate(direction.sub(1))
    mu=fem.Function(V);mu.interpolate(current.sub(1));W=fem.Function(V)
    W.interpolate(lambda x:1e7*(1+.6*x[0]-.1*x[1]))
    facets=np.sort(dm.locate_entities_boundary(mesh,1,lambda x:np.isclose(x[0],.5)))
    tags=dm.meshtags(mesh,1,facets,np.ones(len(facets),dtype=np.int32));ds=ufl.Measure('ds',domain=mesh,subdomain_data=tags)
    r=ufl.SpatialCoordinate(mesh)[0];assemble=lambda e:float(fem.assemble_scalar(fem.form(e)))
    F=residual(config,current,old,W,fem.Constant(mesh,.025),ds)
    # q=0, v=eta selects the chemical-potential equation, including the wall.
    expected=assemble(mu*eta*r*ufl.dx)-assemble(ufl.action(F,direction))
    energy=fem.form(phase_potential(config,phi,W,ds));base=phi.x.array.copy();errors=[]
    for h in (1e-4,1e-5,1e-6):
        phi.x.array[:]=base+h*eta.x.array;plus=float(fem.assemble_scalar(energy))
        phi.x.array[:]=base-h*eta.x.array;minus=float(fem.assemble_scalar(energy))
        derivative=(plus-minus)/(2*h);errors.append(abs(derivative-expected))
    phi.x.array[:]=base
    assert errors[-1]<1e-9*max(abs(expected),1.)
    before=float(fem.assemble_scalar(energy));change=fem.Function(V);change.x.array[:]=.2*W.x.array
    W.x.array[:]+=change.x.array
    refresh=float(fem.assemble_scalar(energy))-before
    hphi=10*phi**3-15*phi**4+6*phi**5
    exact=assemble(-config.interface_width_nm*1e-9/1.7*hphi*change*r*ufl.dx)
    np.testing.assert_allclose(refresh,exact,rtol=1e-12,atol=1e-15)
    assert refresh<0 # Increasing positive W lowers this frozen driving potential.
    report={'passed':True,'directional_derivative_from_chemical_equation':expected,
        'finite_difference_absolute_errors':errors,'W_refresh_potential_change':refresh,
        'checks':['bulk, gradient, wall and mechanical signs match existing weak form',
            'finite W refresh matches exact linear potential change'],
        'interpretation':'Normalized phase potential contains -b*h(phi)*W; it is not positive FEA elastic energy.'}
    Path('new/verification_results/phase_energy_variation.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))


if __name__=='__main__':main()
