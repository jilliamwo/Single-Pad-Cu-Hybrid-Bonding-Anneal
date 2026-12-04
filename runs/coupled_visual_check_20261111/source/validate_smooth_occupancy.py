"""Exact mass and differentiability checks at a graph/mesh-edge crossing."""
import json
from pathlib import Path
import numpy as np
from smooth_occupancy import smooth_triangle_fractions
from conservative_occupancy import graph_volume


def main():
    # Two layers sharing the horizontal edge z=.5, exactly on the initial graph.
    points=np.array([[0,0],[.5,0],[0,.5],[.5,.5],[0,1],[.5,1.]])
    triangles=points[np.array([[0,1,2],[1,3,2],[2,3,4],[3,5,4]])]
    r=np.linspace(0,.5,7);height=np.full_like(r,.5);direction=np.cos(3*r)
    rows=[]
    for width in (.02,.05,.1):
        kwargs=dict(radius=.5,base=0.,top=1.,half_width=width)
        f,vol,J=smooth_triangle_fractions(triangles,r,height,**kwargs)
        np.testing.assert_allclose(vol@f,graph_volume(r,height,0.),rtol=1e-12)
        errors=[]
        for step in (1e-3,1e-4,1e-5):
            plus,_,_=smooth_triangle_fractions(triangles,r,height+step*direction,**kwargs)
            minus,_,_=smooth_triangle_fractions(triangles,r,height-step*direction,**kwargs)
            errors.append(float(np.max(np.abs((plus-minus)/(2*step)-J@direction))))
        assert errors[-1]<1e-7
        np.testing.assert_allclose(vol@(J@direction),graph_volume(r,height+direction,0.)-graph_volume(r,height,0.),rtol=1e-12)
        for shift in (-.07,0,.07):
            values,_,_=smooth_triangle_fractions(triangles,r,height+shift,**kwargs)
            np.testing.assert_allclose(vol@values,graph_volume(r,height+shift,0.),rtol=1e-12)
        rows.append({'half_width':width,'finite_difference_errors':errors})
    try:smooth_triangle_fractions(triangles,r,np.full_like(r,.99),radius=.5,base=0,top=1,half_width=.02)
    except ValueError:pass
    else:raise AssertionError('Clipped smoothing band must be rejected, not lose mass')
    report={'passed':True,'cases':rows,'checks':['exact graph mass at and across cell edge','smooth derivative verified by decreasing perturbations','derivative preserves graph-volume variation','boundary band truncation rejected']}
    Path('new/verification_results/smooth_occupancy.json').write_text(json.dumps(report,indent=2)+'\n');print(report)


if __name__=='__main__':main()
