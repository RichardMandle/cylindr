'''
complied geometry kernel shared by the CDF and the optional dense export

these functions give a lot of the speedup present in v3.0 of cylindr.
'''

import math

import numpy as np
from numba import get_thread_id, njit, prange


@njit(cache=True)
def _triclinic(x, y, z, box, inv, short_range):
    # reduce to the centred parallelepiped in fractional coordinates.
    a = x*inv[0, 0] + y*inv[1, 0] + z*inv[2, 0]
    b = x*inv[0, 1] + y*inv[1, 1] + z*inv[2, 1]
    c = x*inv[0, 2] + y*inv[1, 2] + z*inv[2, 2]
    a -= np.rint(a)
    b -= np.rint(b)
    c -= np.rint(c)
    x = a*box[0, 0] + b*box[1, 0] + c*box[2, 0]
    y = a*box[0, 1] + b*box[1, 1] + c*box[2, 1]
    z = a*box[0, 2] + b*box[1, 2] + c*box[2, 2]
    
    if short_range:
        # all points of interest are inside the inscribed sphere.
        return x, y, z

    # fractional rounding alone is not the closest-image rule for skew cells.
    # if |d| <= best_radius then |(d @ inv)[k]| <= best_radius * |inv[:,k]| :-).
    best = x*x + y*y + z*z
    da = math.sqrt(best * (inv[0, 0]**2 + inv[1, 0]**2 + inv[2, 0]**2))
    db = math.sqrt(best * (inv[0, 1]**2 + inv[1, 1]**2 + inv[2, 1]**2))
    dc = math.sqrt(best * (inv[0, 2]**2 + inv[1, 2]**2 + inv[2, 2]**2))
    ox, oy, oz = x, y, z
    
    for i in range(math.ceil(a-da), math.floor(a+da)+1):
        for j in range(math.ceil(b-db), math.floor(b+db)+1):
            for k in range(math.ceil(c-dc), math.floor(c+dc)+1):
                if i == j == k == 0:
                    continue
                    
                xx = ox - i*box[0, 0] - j*box[1, 0] - k*box[2, 0]
                yy = oy - i*box[0, 1] - j*box[1, 1] - k*box[2, 1]
                zz = oz - i*box[0, 2] - j*box[1, 2] - k*box[2, 2]
                dsq = xx*xx + yy*yy + zz*zz
                
                if dsq < best:
                    best, x, y, z = dsq, xx, yy, zz
                    
    return x, y, z


@njit(inline='always')
def _delta(x, y, z, kind, box, inv, short_range):
    if kind == 1:
        x -= np.rint(x * inv[0, 0]) * box[0, 0]
        y -= np.rint(y * inv[1, 1]) * box[1, 1]
        z -= np.rint(z * inv[2, 2]) * box[2, 2]
        
    elif kind == 2:
        return _triclinic(x, y, z, box, inv, short_range)
        
    return x, y, z


@njit(inline='always')
def _radius2(x, y, z, axis):
    # cross product avoids cancellation at small radii.
    return ((y*axis[2] - z*axis[1])**2 + (z*axis[0] - x*axis[2])**2
            + (x*axis[1] - y*axis[0])**2)


@njit(inline='always')
def _bin(hist, h, ir, length, res):
    if -length <= h < length:
        # add the integral offset after flooring, to preserve small negative h.
        ih = math.floor(h * res) + length * res
        if 0 <= ih < hist.shape[0] and ir < hist.shape[1]:
            hist[ih, ir] += 1


@njit(cache=True, parallel=True)
def accumulate(sites, centres, axis, kind, boxes, inverses, short_range,
               length, radius, res, both, like, private):
    '''
    one pass, no pair matrices. 
    each thread/worker writes only to its own integer grid
    '''
    
    frames, n = sites.shape[:2]
    sphere2 = length*length + radius*radius
    
    for row in prange(frames * n):
        f, i = row // n, row % n
        hist = private[get_thread_id()]
        box, inv = boxes[f], inverses[f]
        sx, sy, sz = sites[f, i, 0], sites[f, i, 1], sites[f, i, 2]
        # reverse displacements are cheap only when both ends are the same site type.
        first = 0 if both and not like else i + 1
        
        for j in range(first, n):
            if i == j:
                continue
                
            x, y, z = _delta(sx - centres[f, j, 0], sy - centres[f, j, 1],
                             sz - centres[f, j, 2], kind, box, inv, short_range)
            
            if x*x + y*y + z*z > sphere2:
                continue
                
            h = x*axis[0] + y*axis[1] + z*axis[2]
            
            if abs(h) > length:
                continue
                
            r2 = _radius2(x, y, z, axis)
            
            if r2 < radius*radius:
                ir = math.floor(math.sqrt(r2) * res)
                _bin(hist, h, ir, length, res)
                
                if both and like:
                    _bin(hist, -h, ir, length, res)


@njit(cache=True, parallel=True)
def export_rows(sites, centres, axis, kind, boxes, inverses, both, radial, first_row, out):
    '''
    write one component of a bounded row block, including out-of-map pairs.
    '''
    n = sites.shape[1]
    for row in prange(len(out)):
        f, i = (first_row + row) // n, (first_row + row) % n
        for j in range(n):
            if i == j or (not both and j < i):
                out[row, j] = 10000.  # pre-existing lookup sentinel
                continue
            x, y, z = _delta(sites[f, i, 0] - centres[f, j, 0],
                             sites[f, i, 1] - centres[f, j, 1],
                             sites[f, i, 2] - centres[f, j, 2],
                             kind, boxes[f], inverses[f], False)
            if radial:
                out[row, j] = math.sqrt(_radius2(x, y, z, axis))
            else:
                out[row, j] = x*axis[0] + y*axis[1] + z*axis[2]
