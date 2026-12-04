"""Axisymmetric parabolic initial surface; rim recess and shape are independent."""
import numpy as np

def height(g,r,center_offset_nm):
    r=np.asarray(r)
    return g.cu_top+center_offset_nm/g.L0_nm*(1-(r/(g.pad_radius_nm/g.L0_nm))**2)

def sample_displacement(result,r,z):
    from dolfinx import geometry
    mesh=result.u_dimless_field.function_space.mesh
    points=np.zeros((len(r),3));points[:,0]=r;points[:,1]=z
    tree=geometry.bb_tree(mesh,mesh.topology.dim)
    hits=geometry.compute_colliding_cells(mesh,geometry.compute_collisions_points(tree,points),points)
    cells=np.array([hits.links(i)[0] if len(hits.links(i)) else -1 for i in range(len(points))],dtype=np.int32)
    if np.any(cells<0):raise ValueError('Initial surface outside mechanics mesh')
    return result.u_dimless_field.eval(points,cells)
