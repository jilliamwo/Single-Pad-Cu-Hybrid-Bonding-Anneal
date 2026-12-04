"""Exact local graph/occupancy derivative and transpose transfer of energy.

Valid away from a graph lying along a triangle edge. Such kinks require an
explicit one-sided rule and are rejected rather than averaged silently.
"""
import numpy as np
from scipy.sparse import coo_matrix
from scipy.linalg import cho_solve
from conservative_occupancy import validate_surface,radial_moment


def fraction_height_jacobian(triangles,radii,height,*,radius,base,top):
    r,h=validate_surface(radii,height,radius,base,top)
    triangles=np.asarray(triangles,dtype=float)
    rows=[];cols=[];values=[]
    for cell,tri in enumerate(triangles):
        if tri[:,0].min()>=radius or tri[:,1].max()<=base:continue
        volume=radial_moment(tri)
        if volume<=0:raise ValueError('Degenerate triangle')
        inverse=np.linalg.inv(np.column_stack((np.ones(3),tri)))
        for k in range(len(r)-1):
            if r[k]>=tri[:,0].max() or r[k+1]<=tri[:,0].min():continue
            start=np.array([r[k],h[k]]);end=np.array([r[k+1],h[k+1]])
            b0=np.r_[1.,start]@inverse;b1=np.r_[1.,end]@inverse
            lo=0.;hi=1.;edge=False
            for x,y in zip(b0,b1):
                slope=y-x
                if abs(slope)<1e-12:
                    if x < -1e-12:hi=-1.;break
                    if abs(x)<1e-12:edge=True
                elif slope>0:lo=max(lo,-x/slope)
                else:hi=min(hi,-x/slope)
            if hi-lo<=1e-12:continue
            if edge:raise ValueError('Graph coincides with a mechanics cell edge; derivative is one-sided')
            middle=(lo+hi)/2;half=(hi-lo)/2
            contribution=np.zeros(2)
            for sign in (-1,1):
                t=middle+sign*half/np.sqrt(3);rr=r[k]+t*(r[k+1]-r[k])
                contribution+=half*(r[k+1]-r[k])*rr*np.array([1-t,t])/volume
            for j,value in enumerate(contribution):
                rows.append(cell);cols.append(k+j);values.append(value)
    return coo_matrix((values,(rows,cols)),shape=(len(triangles),len(r))).tocsr()


def pull_back_graph_gradient(projector,graph_gradient):
    """If dh=M^-1 B dphi, then dE/dphi=B^T M^-T dE/dh.

    Returns nodal energy derivatives (covector), NOT sampled chemical potential.
    A mass-matrix solve is required to represent this as a field.
    """
    gradient=np.asarray(graph_gradient,dtype=float)
    if gradient.shape!=projector.radii.shape or not np.all(np.isfinite(gradient)):
        raise ValueError('Finite energy gradient matching the radial graph required')
    return np.asarray(projector.B.T@cho_solve(projector.factor,gradient)).ravel()
