"""Manufactured tilted-interface check of the production wall-energy sign."""
import json,math
from dataclasses import replace
from pathlib import Path
import numpy as np
import ufl
from dolfinx import fem,mesh as dm
from mpi4py import MPI
from model_config import smoke_config
from phase_energy import phase_potential


def main():
    mesh=dm.create_rectangle(MPI.COMM_WORLD,[[.4,.9],[.5,1.1]],[4,20])
    facets=np.sort(dm.locate_entities_boundary(mesh,1,lambda x:np.isclose(x[0],.5)))
    tags=dm.meshtags(mesh,1,facets,np.ones(len(facets),dtype=np.int32));ds=ufl.Measure('ds',domain=mesh,subdomain_data=tags)
    x=ufl.SpatialCoordinate(mesh);eps=.01;a=3/math.sqrt(2);cases=[]
    for difference in [-.651,0.,.651]:
        c=difference/1.7;slope=c/math.sqrt(1-c*c)
        distance=(x[1]-1-slope*(x[0]-.5))/math.sqrt(1+slope*slope)
        phi=ufl.variable(.5*(1-ufl.tanh(distance/(math.sqrt(2)*eps))))
        cfg=replace(smoke_config(),wall_energy_J_m2=difference)
        wall=next(i.integrand() for i in phase_potential(cfg,phi,0.,ds).integrals() if i.integral_type()=='exterior_facet')
        # Boundary integrand includes r. Variation must cancel the gradient term.
        defect=a*eps**2*phi.dx(0)*x[0]+ufl.diff(wall,phi)
        error=math.sqrt(abs(float(fem.assemble_scalar(fem.form(defect**2*ds(1))))))
        assert error<1e-12
        cases.append(dict(wall_difference_J_m2=difference,young_angle_through_Cu_deg=math.degrees(math.acos(c)),outward_surface_slope=slope,boundary_residual_norm=error))
    report=dict(passed=True,cases=cases,scope='Manufactured local planar interface at the vertical outer wall; checks energy/sign convention, not finite-mesh contact-angle convergence or a measured interface property.')
    Path('new/verification_results/wall_contact_angle.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))


if __name__=='__main__':main()
