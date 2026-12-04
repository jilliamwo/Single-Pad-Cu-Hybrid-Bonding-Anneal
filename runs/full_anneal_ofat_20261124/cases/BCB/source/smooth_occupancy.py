"""Conservative C1 graph-to-cell fractions with an explicit vertical smoothing band.

Integrates S((h(r)-z)/w), where S is the compact cubic cumulative kernel.
Clipped polynomial pieces use exact degree-four triangle quadrature. No mesh
refinement or sampling of a thin band is required. The smoothing width is a
numerical/model parameter, not a calibrated material length.
"""
import numpy as np
from scipy.sparse import coo_matrix
from conservative_occupancy import clip_polygon,radial_moment,validate_surface,graph_volume

_gauss,_weights=np.polynomial.legendre.leggauss(3)
_gauss=(_gauss+1)/2;_weights=_weights/2


def polygon_quadrature(polygon):
    for j in range(1,len(polygon)-1):
        origin,a,b=polygon[0],polygon[j],polygon[j+1]
        va=a-origin;vb=b-origin;det=abs(va[0]*vb[1]-va[1]*vb[0])
        for u,wu in zip(_gauss,_weights):
            for v,wv in zip(_gauss,_weights):
                yield origin+u*va+(1-u)*v*vb,det*(1-u)*wu*wv


def smooth_triangle_fractions(triangles,radii,height,*,radius,base,top,half_width):
    r,h=validate_surface(radii,height,radius,base,top)
    w=float(half_width)
    if not np.isfinite(w) or w<=0:raise ValueError('Positive finite smoothing half-width required')
    if np.min(h)-w<base or np.max(h)+w>top:
        raise ValueError('Entire smoothing band must stay inside the Cu-column vertical domain')
    triangles=np.asarray(triangles,dtype=float)
    if triangles.ndim!=3 or triangles.shape[1:]!=(3,2) or not np.all(np.isfinite(triangles)):
        raise ValueError('Finite affine triangles required')
    volumes=np.array([radial_moment(t) for t in triangles])
    if np.any(volumes<=0):raise ValueError('Positive radial triangle volumes required')
    fractions=np.zeros(len(triangles));rows=[];cols=[];entries=[]
    for cell,tri in enumerate(triangles):
        lo=tri.min(axis=0);hi=tri.max(axis=0)
        if lo[0]>=radius or hi[1]<=base or lo[1]>=np.max(h)+w:continue
        if hi[0]<=radius and lo[1]>=base and hi[1]<=np.min(h)-w:
            fractions[cell]=1.;continue
        polygon=clip_polygon(clip_polygon(clip_polygon(tri,-1,0,0),1,0,radius),0,-1,-base)
        for k in range(max(0,np.searchsorted(r,lo[0],side='right')-1),min(len(r)-1,np.searchsorted(r,hi[0],side='left')+1)):
            if r[k]>=hi[0] or r[k+1]<=lo[0]:continue
            part=clip_polygon(clip_polygon(polygon,-1,0,-r[k]),1,0,r[k+1])
            slope=(h[k+1]-h[k])/(r[k+1]-r[k]);intercept=h[k]-slope*r[k]
            full=clip_polygon(part,-slope,1,intercept-w)
            band=clip_polygon(clip_polygon(part,-slope,1,intercept+w),slope,-1,-intercept+w)
            integral=radial_moment(full);derivative=np.zeros(2)
            for point,weight in polygon_quadrature(band):
                rr,z=point;x=np.clip((slope*rr+intercept-z)/w,-1.,1.)
                S=.5+.75*x-.25*x**3;dS=.75*(1-x*x)/w
                right=(rr-r[k])/(r[k+1]-r[k])
                integral+=weight*rr*S;derivative+=weight*rr*dS*np.array([1-right,right])
            fractions[cell]+=integral/volumes[cell]
            for j,value in enumerate(derivative):
                if value:rows.append(cell);cols.append(k+j);entries.append(value/volumes[cell])
    if np.any(fractions < -1e-10) or np.any(fractions>1+1e-10):raise RuntimeError('Smoothed fraction outside [0,1]')
    fractions=np.clip(fractions,0,1)
    target=graph_volume(r,h,base);actual=float(volumes@fractions)
    if abs(actual-target)>1e-10*target:raise ValueError('Smoothed occupancy does not preserve graph volume')
    J=coo_matrix((entries,(rows,cols)),shape=(len(triangles),len(r))).tocsr()
    return fractions,volumes,J


def smooth_occupancy(mesh,g,radii,height,half_width_nm):
    from dolfinx import fem
    if mesh.comm.size!=1 or mesh.geometry.dofmap.shape[1]!=3:raise ValueError('Serial affine triangular mesh required')
    triangles=mesh.geometry.x[mesh.geometry.dofmap,:2]
    values,volumes,J=smooth_triangle_fractions(triangles,radii,height,
        radius=g.pad_radius_nm/g.L0_nm,base=g.base_thickness_nm/g.L0_nm,top=g.mesh_top,half_width=half_width_nm/g.L0_nm)
    V=fem.functionspace(mesh,('DG',0));field=fem.Function(V,name='smooth_Cu_fraction')
    for cell,value in enumerate(values):field.x.array[V.dofmap.cell_dofs(cell)[0]]=value
    field.x.scatter_forward()
    return field,J
