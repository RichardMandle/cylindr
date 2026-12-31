'''
Read consecutive pair rows from standard cylindr NPZ files, 
including any and alllegacy keys
'''

import argparse
from pathlib import Path
from zipfile import ZipFile

import numpy as np


def _bounds(text):
    try:
        a = [float(x) for x in text.split(',')]
        
        if len(a) == 1:
            a.append(a[0] + 1.)
            
        if len(a) != 2 or not np.isfinite(a).all() or a[1] <= a[0]:
            raise ValueError
            
    except ValueError:
        raise argparse.ArgumentTypeError('<<ERROR>>: Expected two increasing bounds, e.g. 0,5') from None
    return a


def _header(stream):
    version = np.lib.format.read_magic(stream)
    if version == (1, 0):
        header = np.lib.format.read_array_header_1_0(stream)
        
    elif version == (2, 0):
        header = np.lib.format.read_array_header_2_0(stream)
        
    else:
        raise ValueError(f"<<ERROR>>: Unsupported NPY version {version}")
        
    shape, fortran, dtype = header
    
    if len(shape) != 3 or fortran or dtype.kind not in 'fiu':
        raise ValueError("<<ERROR>>: Expected C-order numerical pair arrays [frame, i, j]")
        
    return shape, dtype


def _read(stream, count, dtype):
    raw = stream.read(count * dtype.itemsize)
    
    if len(raw) != count * dtype.itemsize:
        raise ValueError("Truncated pair data")
        
    return np.frombuffer(raw, dtype=dtype)


def contacts(path, length, radius, original_frames=False, block_size=500_000):
    '''
    Yield batches of zero-based frame and one-based residue indices
    '''
    
    with ZipFile(path) as data:
        names = next(((a, b) for a, b in [('dist_length.npy', 'dist_radius.npy'),
                                          ('Dist_L.npy', 'Dist_R.npy')]
                      if a in data.namelist() and b in data.namelist()), None)
        
        if names is None:
            raise ValueError("<<ERROR>>: Expected a pair archive from -save")
            
        frames = None
        
        if original_frames:
            if 'frame_indices.npy' not in data.namelist():
                raise ValueError("<<ERROR>>: Archive has no original frame indices")
                
            with data.open('frame_indices.npy') as stream:
                frames = np.lib.format.read_array(stream, allow_pickle=False)
                
        with data.open(names[0]) as left, data.open(names[1]) as right:
            shape, lh = _header(left)
            other, rh = _header(right)
            
            if shape != other or (frames is not None and frames.shape != (shape[0],)):
                raise ValueError("<<ERROR>>: Inconsistent pair data dimensions")
                
            total = int(shape[0]) * shape[1] * shape[2]
            
            for start in range(0, total, block_size):
                n = min(block_size, total - start)
                h = _read(left, n, lh)
                r = _read(right, n, rh)
                keep = ((h >= length[0]) & (h < length[1]) & (r >= radius[0]) &
                        (r < radius[1]) & ~((h == 10000) & (r == 10000)))
                        
                if keep.any():
                    t, i, j = np.unravel_index(start + np.flatnonzero(keep), shape)
                    
                    if frames is not None:
                        t = frames[t]
                    yield np.column_stack((t, i + 1, j + 1))


def main(argv=None):
    p = argparse.ArgumentParser(description='Find contacts in half-open [lower,upper) windows in Å.')
    p.add_argument('-i', '--input_name', required=True, help='Pair NPZ, with or without extension')
    p.add_argument('-L', '--L_range', required=True, type=_bounds, help='Signed axial range, e.g. -L=-7,-6')
    p.add_argument('-R', '--R_range', required=True, type=_bounds, help='Radial range, e.g. 0,5')
    p.add_argument('-o', '--output_name', help='Output CSV prefix')
    p.add_argument('--original-frames', action='store_true', help='Use original frame indices from new archives')
    a = p.parse_args(argv)
    path = Path(a.input_name if a.input_name.endswith('.npz') else a.input_name + '.npz')
    name = a.output_name or (f"{path.with_suffix('')}_L{a.L_range[0]}-{a.L_range[1]}"
                             f"_R{a.R_range[0]}-{a.R_range[1]}")
    output = name if name.endswith('.csv') else name + '.csv'
    with open(output, 'w') as stream:
        for rows in contacts(path, a.L_range, a.R_range, a.original_frames):
            np.savetxt(stream, rows, fmt='%d', delimiter=',')
    print(f"Saved {output}")


if __name__ == '__main__':
    main()
