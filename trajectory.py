'''
One topology pass, whole-trajectory alignment and mass-weighted sites in Å
'''

import warnings

import mdtraj as md
import numpy as np
from tqdm import tqdm


def _h5md(f, args):
    '''
    The forthcoming support for h5 in gromacs looks interesting. Assuming 
    we move to using this more than we do trr/xtb, we should support it in cylindr.
    
    This is my attempt. Ref: https://manual.gromacs.org/2027-beta/doxygen/html-user/classgmx_1_1H5md.xhtml
    
    Its full-system H5MD in the GROMACS layout. Coordinates are already whole
    
    This needs testing a bit with real data, so might have issues I fix in V3.1 in 2027.
    '''
    def text(value):
        return value.decode() if isinstance(value, bytes) else str(value)

    try:
        system = f['particles/system']
        pos = system['position']
        xyz = pos['value']
        box = system['box']
        edges = box['edges']
        vectors = edges['value']
        
    # time to throw useful errors:    
    except KeyError as e:
        raise ValueError("<<ERROR>>: Expected GROMACS H5MD with particles/system/position/value "
                         "and particles/system/box/edges/value") from e

    # older GROMACS H5MD files can omit the nm unit attribute.
    creator = f.get('h5md/creator')
    gmx = creator is not None and text(creator.attrs.get('name', '')).upper() == 'GROMACS'
    
    for dataset in (xyz, vectors):
        unit = text(dataset.attrs.get('unit', 'nm' if gmx else ''))
        if unit != 'nm':
            raise ValueError(f"<<ERROR>>: Expected nm in {dataset.name}. Found {unit!r}.")
    
    top = md.load_topology(args.topology)
    
    if xyz.ndim != 3 or xyz.shape[1:] != (top.n_atoms, 3) or not len(xyz):
        raise ValueError(f"<<ERROR>>: H5MD positions {xyz.shape} do not match {top.n_atoms} atoms")
    
    if vectors.shape != (len(xyz), 3, 3):
        raise ValueError("<<ERROR>>: Expected one 3 by 3 GROMACS box per position frame")
    
    for field in ('step', 'time'):
        if field in pos and field in edges and not np.array_equal(pos[field][...], edges[field][...]):
            raise ValueError(f"<<ERROR>>: H5MD {field} values for coordinates and cells differ")
    
    if args.pbc_mode != 'off':
        flags = [text(flag) for flag in box.attrs.get('boundary', [])]
        if flags != ['periodic'] * 3:
            raise ValueError("<<ERROR>>: H5MD requires three periodic directions or explicit --no-pbc")
    
    # read straight into MDTraj's coordinate dtype, even from a double precision file.
    traj = md.Trajectory(xyz.astype('f4')[:], top)
    if args.pbc_mode != 'off':
        cells = vectors[:]
        # MDTraj stores angles and lengths and reconstructs lower triangular cells.
        # reject all other bases to avoid rotating the cell without rotating the atoms<<!!>>
        if (not np.isfinite(cells).all() or np.any(np.triu(cells, 1) != 0)
                or np.any(np.diagonal(cells, axis1=1, axis2=2) <= 0)):
            raise ValueError("<<ERROR>>: Expected valid lower triangular GROMACS box vectors")
        traj.unitcell_vectors = cells
    return traj


def _check_dump(args):
    '''
    aim to have the ability (i.e. to improve) to the way we use LAMMPS dump trajectories.
    '''
    # MDTraj uses the first frame to pick a single coordinate triplet for the file.
    with open(args.trajectory, encoding='ascii') as stream:
        for line in stream:
            if line.startswith('ITEM: BOX BOUNDS') and args.pbc_mode != 'off':
                if line.split()[-3:] != ['pp'] * 3:
                    raise ValueError("<<ERROR>>: Use fully periodic LAMMPS boxes or explicit --no-pbc")
            
            if line.startswith('ITEM: ATOMS'):
                fields = set(line.split()[2:])
                break
                
        else:
            raise ValueError("<<ERROR>>: LAMMPS dump lacks an ITEM: ATOMS header")
    choices = [{'x', 'y', 'z'}, {'xu', 'yu', 'zu'}]
    
    if (sum(trio <= fields for trio in choices) != 1
            or {'xs', 'ys', 'zs'} <= fields or {'xsu', 'ysu', 'zsu'} <= fields):
        raise ValueError("<<ERROR>>: Supply one Cartesian coordinate set in Å. Use a LAMMPS "
                         "custom dump with id mol type xu yu zu and no scaled columns.")
    
    if choices[0] <= fields:
        warnings.warn("<<ERROR>>: LAMMPS x y z coordinates must keep each molecule whole. "
                      "Use xu yu zu with consistent image flags if atoms cross the box.")


def _load_trajectory(args):
    '''
    generic trajectory loading function.
    '''
    suffix = str(args.trajectory).lower().rsplit('.', 1)[-1]
    if suffix == 'lammpstrj':
        _check_dump(args)
    
    if suffix in ('h5md', 'h5', 'hdf5'):
        try:
            import h5py
        except ImportError as e:
            if suffix == 'h5md':
                raise ValueError("<<ERROR>>: Install h5py to read GROMACS H5MD files") from e
        else:
            with h5py.File(args.trajectory, 'r') as f:
                if 'h5md' in f or suffix == 'h5md':
                    return _h5md(f, args)
                    
    return md.load(args.trajectory, top=args.topology)


def _apply_element_overrides(topology, rules):
    '''
    keep the MDTraj assignments, except where explicitly overridden by the user.
    i.e let them have what they ask for.
    '''
    if not rules:
        return {}
        
    overrides = {}
    
    for rule in rules:
        name, sep, symbol = rule.partition('=')
        name = name.strip()
        
        if not name or not sep or name in overrides:
            raise ValueError(f"<<ERROR>>: Expected a unique NAME=ELEMENT, got {rule!r}")
        
        try:
            overrides[name] = md.element.get_by_symbol(symbol)
        
        except KeyError:
            raise ValueError(f"<<ERROR>>: Unknown element in {rule!r}") from None
    
    names = {a.name for a in topology.atoms}
    
    if overrides.keys() - names:
        raise ValueError(f"<<ERROR>>: Unknown names in --element-map: {sorted(overrides.keys() - names)}")
    
    for a in topology.atoms:
        if a.name in overrides:
            a.element = overrides[a.name]
    return {k: v.symbol for k, v in overrides.items()}


def _selection(args):
    '''
    There was a silly bug in the V2 of cylindr around hybrid selections reorinting the 
    trajectory twice; this should fix that.
    '''
    if args.selection == 'com':
        return None
        
    if args.selection == 'name':
        values = args.selection_name
        
    elif args.selection == 'element':
        values = args.selection_element
        
    else:
        raise ValueError("<<ERROR>>: Expected -sel com, name or element")
        
    values = {x.strip() for x in values.split(',') if x.strip()}
    
    if not values:
        raise ValueError(f"<<ERROR>>: -sel {args.selection} requires -sel{args.selection}")
    
    if args.selection == 'element':
        try:
            values = {md.element.get_by_symbol(v).symbol for v in values}
        except KeyError as exc:
            raise ValueError(f"<<ERROR>>: Unknown element {exc.args[0]!r}") from None
    return values


def _groups(topology, args):
    '''
    reuse boundaries and two sets of weights in topology order
    '''
    
    wanted = _selection(args)
    seen = set()
    starts, mass, mask = [], [], []
    
    for res in topology.residues:
        starts.append(len(mass))
        for atom in res.atoms:
            
            if atom.index != len(mass):
                raise ValueError("<<ERROR>>: Expected contiguous residues in topology order")
            
            if atom.element is None or not np.isfinite(atom.element.mass) or atom.element.mass <= 0:
                raise ValueError(f"<<ERROR>>: Residue {res.index}, atom {atom.name}: no positive mass. "
                                 "Check elements or use --element-map NAME=ELEMENT.")
            mass.append(atom.element.mass)
            key = atom.name if args.selection == 'name' else atom.element.symbol
            match = wanted is None or key in wanted
            mask.append(match)
            
            if match:
                seen.add(key)
                
        if not any(mask[starts[-1]:]):
            raise ValueError(f"<<ERROR>>: Residue {res.index} ({res}): no atoms match {sorted(wanted or [])}")
    
    if wanted and wanted - seen:
        raise ValueError(f"<<ERROR>>: No atoms match {sorted(wanted - seen)}")
    
    if len(starts) < 2:
        raise ValueError("<<ERROR>>: Need at least two residues. The topology should have one molecule per residue.")
    
    starts = np.asarray(starts)
    ids = np.repeat(np.arange(len(starts)), np.diff(np.r_[starts, len(mass)]))
    
    if wanted:
        sizes = np.add.reduceat(np.asarray(mask, dtype=np.int64), starts)
        msg = f"Selected {args.selection} {', '.join(sorted(wanted))}"
        print(f"{msg} ({sizes.min()}–{sizes.max()} matching atoms per residue)")
        
        if sizes.min() != sizes.max():
            warnings.warn("Selection sizes differ between residues. Check the selected groups.")
    
    mass = np.asarray(mass)

    def weights(m):
        return (m / np.add.reduceat(m, starts)[ids])[:, None]

    full = weights(mass)
    selected = full if all(mask) else weights(mass * np.asarray(mask))
    
    return starts, ids, full, selected


def _axis_sum(centered, weights, starts):
    '''
    sum of u u^T over molecules.
    
    the largest gyration axis is the smallest inertia axis
    '''
    cov = np.empty((len(centered), len(starts), 3, 3))
    
    for i in range(3):
        for j in range(i + 1):
            products = centered[..., i] * centered[..., j] * weights[:, 0]
            cov[..., i, j] = cov[..., j, i] = np.add.reduceat(products, starts, axis=1)
    
    eig, axes = np.linalg.eigh(cov)
    valid = eig[..., 2] - eig[..., 1] > 1e-10 * np.maximum(eig[..., 2], 1e-12)
    u = axes[..., :, 2][valid]
    
    return u.T @ u, len(u)


def _director(moment, samples):
    ''' 
    get nematic director
    '''
    if not samples:
        raise ValueError("<<ERROR>>: No unique molecular long axes. Use -ori user -vec x,y,z or -ori none.")
    
    q = (3 * moment / samples - np.eye(3)) / 2
    values, vectors = np.linalg.eigh(q)
    
    if values[-1] - values[-2] < 1.e-6:
        warnings.warn("<<ERROR>>: Global Q has no well-separated leading axis. Check the director or supply -ori user.")
    
    axis = vectors[:, -1]
    # a nematic director has no polarity (+n == -n); no sign... Choose a repeatable sign for plotting.
    
    if axis[np.argmax(np.abs(axis))] < 0:
        axis *= -1
        
    return axis, float(values[-1])


def _unit(v):
    v = np.asarray(v, dtype=float)
    norm = np.linalg.norm(v)
    if v.shape != (3,) or not np.isfinite(norm) or norm == 0:
        raise ValueError("Expected a finite, non-zero three-vector for -vec")
    return v / norm


def _orientation(args, director):
    ''' 
    if the user doesn't supply a 3-vector to align the director too, do it to [1,0,0]
    so it puts the director along the "length" of the cylinder we use for the binning.
    '''
    if args.orientation == 'none':
        return np.array([1., 0., 0.])
        
    if args.orientation == 'user':
        return _unit(args.orientation_vector.split(','))
        
    if args.orientation == 'nem':
        return director
        
    ref = [0., 1., 0.] if abs(director[2]) > .9 else [0., 0., 1.]
    perp = _unit(np.cross(director, ref))
    
    return perp if args.orientation == 'perp1' else _unit(np.cross(director, perp))


class TrajectoryProcessor:
    '''
    trajectory processor class
    '''
    def __init__(self, config):
        self.config = config
        args = config.args
        if not args.trajectory or not args.topology:
            raise ValueError("<<ERROR>>: Supply both -traj and -top")
            
        if args.normalization == 'bulk' and args.pbc_mode == 'off':
            raise ValueError("<<ERROR>>: Bulk normalisation is incompatible with --no-pbc")
            
        print(f"Trajectory {args.trajectory}   Topology {args.topology}")
        
        traj = _load_trajectory(args)
        key = slice(args.first_frame, args.end_frame, args.stride)
        
        self.frame_indices = np.arange(traj.n_frames)[key]
        
        if self.frame_indices.size == 0:
            raise ValueError("<<ERROR>>: No frames in the requested range")
            
        self.traj = traj.slice(key, copy=False)
        del traj
        self.element_map = _apply_element_overrides(self.traj.topology, args.element_map)
        self._prepare_box()
        self._prepare()

    def _prepare_box(self):
        '''
        resolve one distance convention for the entire selected interval
        '''
        
        args = self.config.args
        self.boxes = self.inv_boxes = None
        self.box_kind = 0
        
        if args.pbc_mode == 'off':
            print("Using direct intermolecular distances (--no-pbc)")
            return
            
        boxes = self.traj.unitcell_vectors
        
        if boxes is None:
            if args.pbc_mode == 'required':
                raise ValueError("<<ERROR>>: --pbc requires a trajectory with box vectors")
            
            if args.normalization == 'bulk':
                raise ValueError("<<ERROR>>: Bulk normalisation requires a trajectory with box vectors")
            
            warnings.warn("<<WARNING>>: No box vectors in the trajectory. Using direct intermolecular distances.",
                          stacklevel=2)
            return
            
        self.boxes = np.asarray(boxes, dtype=np.float64) * 10.
        
        if not np.all(np.isfinite(self.boxes)) or np.any(np.linalg.det(self.boxes) <= 0):
            raise ValueError("<<ERROR>>: Invalid unit cell in the selected frames. Check the box vectors "
                             "or choose --no-pbc for a non-periodic system.")
        
        self.inv_boxes = np.linalg.inv(self.boxes)
        
        # MDTraj returns row vectors in the canonical cell basis.
        
        self.box_kind = 1 if np.all(self.boxes[:, ~np.eye(3, dtype=bool)] == 0) else 2
        
        cell = "orthorhombic" if self.box_kind == 1 else "triclinic"
        print(f"Using minimum-image intermolecular distances ({cell} cells)")

    def _prepare(self):
        '''
        wrapper function to prepare everything
        '''
        args, traj = self.config.args, self.traj
        starts, ids, weights, selected = _groups(traj.topology, args)
        f, n = traj.n_frames, len(starts)
        
        print(f"{f} frames, {n} molecules (residues), {traj.n_atoms} atoms")
        
        hybrid = args.selection_mode == 'hybrid' and args.selection != 'com'
        needs_axis = args.orientation in ('nem', 'perp1', 'perp2')
        
        self.com = np.empty((f, n, 3), dtype=np.float64)
        self.sel = np.empty_like(self.com) if hybrid else None
        self.director = self.s2 = None
        moment, samples = np.zeros((3, 3)), 0
        
        # bound the temporary coordinate and eigensolver arrays independently of F.
        step = max(1, min(256, 250_000 // traj.n_atoms))
        
        for i in tqdm(range(0, f, step), desc="Molecular sites", unit="block", disable=None):
            sl = slice(i, min(f, i + step))
            xyz = traj.xyz[sl].astype(np.float64)
            xyz *= 10.
            
            if not np.isfinite(xyz).all():
                raise ValueError(f"<<ERROR>>: Non-finite coordinates in the block starting at frame {i}")
            
            # molecules are expected to be supplied whole across periodic boundaries!!. Only intermolecular displacements
            # in the pair kernel can use periodic images.
            full = np.add.reduceat(xyz * weights, starts, axis=1)
            site = full if selected is weights else np.add.reduceat(xyz * selected, starts, axis=1)
            self.com[sl] = full if hybrid else site
            
            if hybrid:
                self.sel[sl] = site
                
            if needs_axis:
                xyz -= full[:, ids]
                total, count = _axis_sum(xyz, weights, starts)
                moment += total
                samples += count
                
        if needs_axis:
            self.director, self.s2 = _director(moment, samples)
            
            if samples < f * n:
                warnings.warn(f"<<WARNING>>: Skipped {f*n - samples} degenerate molecular axes in Q.")
                
            print(f"Global director {self.director}   S2 {self.s2:.5f}")
            
        self.axis = _orientation(args, self.director)
        print(f"Cylinder axis {self.axis}")
        # both point sets stay in laboratory coordinates. the projection happens
        # only after taking any minimum image in the original simulation box.
