"""Experimental birth-reference strain extension; no material-history transport."""
import numpy as np
from scipy.spatial import cKDTree
from dolfinx import fem


def nearest_occupied_values(points,values,occupied):
    """Copy nearest occupied quadrature-point value into empty points.

    Euclidean distance in reference (r,z); no averaging, volume weighting or
    plastic-history inheritance. Equidistant donors follow cKDTree ordering.
    """
    points=np.asarray(points);values=np.asarray(values);occupied=np.asarray(occupied,dtype=bool)
    if points.ndim!=2 or values.shape[0]!=len(points) or occupied.shape!=(len(points),):
        raise ValueError('Matching quadrature coordinates, values and occupancy required')
    if not np.all(np.isfinite(points)) or not np.all(np.isfinite(values)) or not np.any(occupied):
        raise ValueError('Finite values and at least one occupied donor required')
    output=values.copy()
    if np.any(~occupied):
        donors=np.flatnonzero(occupied)
        _,indices=cKDTree(points[occupied]).query(points[~occupied])
        output[~occupied]=values[donors[indices]]
    return output


def extend_offset_from_cu(offset,occupancy,scalar_quadrature_space):
    """Retain local birth offset in Cu; extend its total-strain reference into void."""
    Q=scalar_quadrature_space
    sampled=fem.Function(Q)
    sampled.interpolate(fem.Expression(occupancy,Q.element.interpolation_points))
    points=Q.tabulate_dof_coordinates()[:,:2]
    values=offset.x.array.reshape(-1,3,3)
    values[:]=nearest_occupied_values(points,values,sampled.x.array>0)
    offset.x.scatter_forward()
