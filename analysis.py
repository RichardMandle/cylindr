"""Pair counting and normalisation. Public call order matches main.py and gui.py."""
import os
import tempfile
import warnings
from contextlib import contextmanager
from pathlib import Path
from zipfile import ZIP_DEFLATED, ZipFile

import numba
import numpy as np
from pair_kernel import accumulate, export_rows
from tqdm import tqdm


@contextmanager
def _workers(requested):
    old = numba.get_num_threads()
    limit = numba.config.NUMBA_NUM_THREADS
    allocation = os.environ.get('SLURM_CPUS_PER_TASK')
    
    if allocation:
        limit = min(limit, int(allocation))
    
    threads = requested if requested is not None else min(old, limit)
    
    if not 1 <= threads <= limit:
        raise ValueError(f"<<ERROR>>: Choose 1 to {limit} threads. Check NUMBA_NUM_THREADS and SLURM_CPUS_PER_TASK.")
    
    numba.set_num_threads(threads)
    
    try:
        yield threads
        
    finally:
        numba.set_num_threads(old)


class CDFAnalysis:
    def __init__(self, config, traj_processor):
        self.config = config
        self.traj_processor = traj_processor
        args, tp = config.args, traj_processor
        self.sites = tp.com if tp.sel is None else tp.sel
        self.like = tp.sel is None
        self.both = args.symmetric or (not self.like and not args.upper_only)
        self.frames, self.n = self.sites.shape[:2]
        self.counts = self.volume = self.cdf = None
        self.dist_length = self.dist_radius = None  # deliberately never materialised
        self.exposure = None
        self.short_range = False
        
        if tp.box_kind:
            self.boxes, self.inverses = tp.boxes, tp.inv_boxes
            self._check_box()
        else:
            # One dummy view, without allocating F copies.
            self.boxes = self.inverses = np.broadcast_to(np.eye(3), (self.frames, 3, 3))

    def _check_box(self):
        args, tp = self.config.args, self.traj_processor
        length, radius = args.cutoff_length, args.cutoff_radius
        half_height = .5 / np.linalg.norm(self.inverses, axis=1).max()
        self.short_range = np.hypot(length, radius) < half_height
        fits = self.short_range
        
        if tp.box_kind == 1:
            # Exact support of a cylinder along each laboratory coordinate.
            extent = length * np.abs(tp.axis) + radius * np.sqrt(np.maximum(0., 1. - tp.axis**2))
            fits = np.all(extent <= .5 * np.diagonal(self.boxes, axis1=1, axis2=2))
        
        if not fits:
            msg = ("<<ERROR>>: Full cylinder not guaranteed inside the minimum-image cell. "
                   f"Outer bins may be depleted. A conservative limit for hypot(L,R) is < {half_height:.4g} Å.")
            if args.normalization == 'bulk':
                raise ValueError(msg)
            warnings.warn(msg)

        else:
            pairs = self.n * (self.n - 1) // (1 if self.both else 2)
            self.exposure = float(pairs * np.sum(1. / np.linalg.det(self.boxes)))

    def calculate_distances(self):
        '''
        project and histogram each pair immediately. 
        
        don't keep per-frame histograms (& so save RAM).
        '''
        args, tp = self.config.args, self.traj_processor
        length, radius, res = args.cutoff_length, args.cutoff_radius, args.res
        
        if min(length, radius, res) <= 0:
            raise ValueError("<<ERROR>>: Length, radius and resolution must be positive")
        
        self.h_edges = np.arange(-length*res, length*res + 1, dtype=float) / res
        self.r_edges = np.arange(radius*res + 1, dtype=float) / res
        
        shape = len(self.h_edges) - 1, len(self.r_edges) - 1
        
        with _workers(args.threads) as workers:
            self.threads = workers
            
            print(f"Counting {'i != j' if self.both else 'i < j'} with {workers} thread(s)")
            
            private = np.zeros((workers, *shape), dtype=np.int64)
            step = max(1, 64_000_000 // self.n**2)
            
            for start in tqdm(range(0, self.frames, step), desc='CDF', unit='block', disable=None):
                block = slice(start, start + step)
                accumulate(self.sites[block], tp.com[block], tp.axis, tp.box_kind,
                           self.boxes[block], self.inverses[block], self.short_range,
                           length, radius, res, self.both, self.like, private)
            
            self.counts = private.sum(axis=0)
        self.cdf = None
        return self.counts

    def cylindrical_pcf(self):
        '''
        returns a 2-D map using the same edges as the counting kernel
        '''
        if self.counts is None:
            self.calculate_distances()
            
        self.volume = np.pi * np.diff(self.h_edges)[:, None] * np.diff(self.r_edges**2)[None, :]
        
        density = self.counts / self.volume
        
        if self.config.args.normalization == 'bulk':
            self.cdf = density / self.exposure
        
        else:
            scale = density.mean()
            
            if scale == 0:
                warnings.warn("<<WARNING>>: No pairs in the cylinder!!! Returning a zero map. Check the cutoffs.")
            self.cdf = density / scale if scale else density
        return self.cdf

    def save_additional_data(self, filename):
        '''
        Stream standard NPZ members in two passes with a bounded float32 buffer
        '''
        tp = self.traj_processor
        shape = (self.frames, self.n, self.n)
        nrows = self.frames * self.n
        block = min(nrows, max(1, 2**22 // self.n))
        buf = np.empty((block, self.n), dtype=np.float32)
        path = Path(filename)
        
        print(f"Saving {8*nrows*self.n/1e9:.3g} GB of pair data before compression")
        
        # write beside the destination, so an interrupted export cannot replace a good file.
        with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
            temporary = Path(tmp.name)
            
        try:
            with _workers(self.config.args.threads), ZipFile(temporary, 'w', ZIP_DEFLATED, compresslevel=1) as z:
                for radial, name in ((False, 'dist_length'), (True, 'dist_radius')):
                    with z.open(name + '.npy', 'w', force_zip64=True) as output:
                        np.lib.format.write_array_header_1_0(output, {
                            'descr': buf.dtype.str, 'fortran_order': False, 'shape': shape})
                        for start in range(0, nrows, block):
                            rows = buf[:min(block, nrows - start)]
                            export_rows(self.sites, tp.com, tp.axis, tp.box_kind, self.boxes,
                                        self.inverses, self.both, radial, start, rows)
                            output.write(memoryview(rows).cast('B'))
                            
                with z.open('frame_indices.npy', 'w') as output:
                    np.save(output, tp.frame_indices, allow_pickle=False)
                    
                with z.open('pbc.npy', 'w') as output:
                    np.save(output, bool(tp.box_kind), allow_pickle=False)
                    
            os.replace(temporary, path)
        finally:
            temporary.unlink(missing_ok=True)
