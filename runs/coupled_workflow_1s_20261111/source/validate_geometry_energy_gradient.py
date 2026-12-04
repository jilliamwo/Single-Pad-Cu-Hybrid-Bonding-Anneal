"""Finite-difference and virtual-work checks for geometry energy transfer."""
import json
from pathlib import Path
import numpy as np
from conservative_occupancy import triangle_fractions
from geometry_energy_gradient import fraction_height_jacobian,pull_back_graph_gradient
from column_mass_transfer import NodalColumnMassTransfer


def main():
    coords=np.array([[0,0],[.5,0],[0,1],[.5,1]],dtype=float)
    cells=np.array([[0,1,2],[1,3,2]])
    triangles=coords[cells];r=np.linspace(0,.5,7);h=.63+.08*r
    args=dict(radius=.5,base=0.,top=1.)
    J=fraction_height_jacobian(triangles,r,h,**args)
    direction=np.cos(3*r);errors=[]
    for step in (1e-3,1e-4,1e-5):
        plus,_=triangle_fractions(triangles,r,h+step*direction,**args)
        minus,_=triangle_fractions(triangles,r,h-step*direction,**args)
        errors.append(float(np.max(np.abs((plus-minus)/(2*step)-J@direction))))
    assert errors[-1]<1e-8
    projector=NodalColumnMassTransfer(coords,cells,np.zeros(4),r)
    gradient=np.sin(r)+.3;variation=np.array([.4,-.7,.9,-.1])
    projected,_=projector.project(variation)
    pulled=pull_back_graph_gradient(projector,gradient)
    np.testing.assert_allclose(gradient@projected,pulled@variation,atol=1e-14)
    # Horizontal graph along a shared cell edge: no unique two-sided derivative.
    try:fraction_height_jacobian(np.array([[[0,0],[.5,0],[0,.5]],[[0,.5],[.5,0],[.5,.5]]]),r,np.full_like(r,.5),**args)
    except ValueError as error:assert 'one-sided' in str(error)
    else:raise AssertionError('Unspecified graph-edge derivative must be rejected')
    report={'passed':True,'fraction_jacobian_errors':errors,
        'adjoint_virtual_work_error':float(gradient@projected-pulled@variation),
        'checks':['exact clipped-graph derivative','transpose projection preserves virtual work','graph-edge kinks rejected']}
    Path('new/verification_results/geometry_energy_gradient.json').write_text(json.dumps(report,indent=2)+'\n');print(report)


if __name__=='__main__':main()
