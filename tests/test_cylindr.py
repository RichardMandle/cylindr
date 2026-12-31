"""
regression tests for trajectory processing, pair geometry and 
command-line interface (CLI) round trips.

Cylindr V3.0

"""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from itertools import product
from pathlib import Path
from types import SimpleNamespace
from unittest.mock import patch

import mdtraj as md
import numba
import numpy as np
from analysis import CDFAnalysis
from config import Config
from lookup import contacts
from plotting import Plotting
from trajectory import TrajectoryProcessor, _director

ROOT = Path(__file__).resolve().parents[1]
C, N, O = md.element.carbon, md.element.nitrogen, md.element.oxygen
MOL = [('C1', C), ('N1', N), ('O1', O)]


def make_trajectory(root, residues, xyz, box=None):
    '''
    make a fake trajectory object for testing purposes.
    '''
    
    top = md.Topology()
    chain = top.add_chain()
    
    for atoms in residues:
        res = top.add_residue('MOL', chain)
        
        for name, element in atoms:
            top.add_atom(name, element, res)
            
    tr = md.Trajectory(np.asarray(xyz) / 10, top)
    
    if box is not None:
        tr.unitcell_vectors = np.asarray(box) / 10
        
    tr[0].save_pdb(str(root / 'top.pdb'))
    tr[0].save_gro(str(root / 'top.gro'))
    tr.save_xtc(str(root / 'data.xtc'))
    tr.save_trr(str(root / 'data.trr'))
    return tr


def synthetic(points, sites=None, axis=(1., 0., 0.), boxes=None, args=()):
    '''
    construct a pair problem directly in Å, bypassing file precision inherrent to
    .trr, .xtc, .h5md etc
    '''
    
    config = Config(list(args))
    kind, inverse = 0, None
    
    if boxes is not None:
        kind = 2 if boxes[:, ~np.eye(3, dtype=bool)].any() else 1
        inverse = np.linalg.inv(boxes)
        
    tp = SimpleNamespace(com=points, 
                         sel=sites, 
                         axis=np.asarray(axis) / np.linalg.norm(axis),
                         box_kind=kind, 
                         boxes=boxes, 
                         inv_boxes=inverse,
                         frame_indices=np.arange(len(points)))
    
    analysis = CDFAnalysis(config, tp)
    analysis.calculate_distances()
    analysis.cylindrical_pcf()
    
    return analysis


def reference(points, sites, axis, boxes, both, h_edges, r_edges):
    '''
    construct the reference via an independent,
    brute-force image search in small, deliberately skewed boxes
    '''
    
    shifts = np.array(list(product(range(-2, 3), repeat=3)))
    shape = (*points.shape[:2], points.shape[1])
    H, R = np.full(shape, 10000.), np.full(shape, 10000.)
    
    for t, i, j in np.ndindex(shape):
        if i == j or (not both and j < i):
            continue
            
        delta = sites[t, i] - points[t, j]
        
        if boxes is not None:
            candidates = delta + shifts @ boxes[t]
            delta = candidates[np.linalg.norm(candidates, axis=1).argmin()]
            
        H[t, i, j] = delta @ axis
        R[t, i, j] = np.linalg.norm(delta - H[t, i, j] * axis)
        
    keep = (H < h_edges[-1]) & (R < r_edges[-1])
    hist = np.histogram2d(H[keep], R[keep], bins=(h_edges, r_edges))[0]
    
    return H, R, hist


class TrajectoryTests(unittest.TestCase):
    ''' 
    trajectory test class
    '''
    
    def setUp(self):
        d = tempfile.TemporaryDirectory()
        self.addCleanup(d.cleanup)
        self.dir = Path(d.name)
        xyz = np.array([[1, 1, 1], [2, 1, 1], [1, 2, 1],
                        [5, 7, 3], [5, 9, 3], [6, 7, 4]], dtype=float)
        self.xyz = np.array([xyz, xyz + (3, -1, 2), xyz - (1, 1, 0)])
        self.box = np.tile(np.diag([100., 101., 102.]), (len(self.xyz), 1, 1))
        make_trajectory(self.dir, [MOL, MOL], self.xyz, self.box)
        self.com = np.average(self.xyz.reshape(3, 2, 3, 3), axis=2,
                              weights=[C.mass, N.mass, O.mass])
        self.site = self.xyz[:, 1::3]

    def load(self, *extra, top='top.pdb', traj='data.xtc'):
        cfg = Config(['-top', str(self.dir / top), '-traj', str(self.dir / traj),
                      '-ori', 'none', *extra])
        return TrajectoryProcessor(cfg)

    def test_com_site_and_named_group(self):
        p = self.load()
        np.testing.assert_allclose(p.com, self.com, atol=1e-5)
        self.assertIsNone(p.sel)
        p = self.load('-sel', 'name', '-selname', 'N1')
        np.testing.assert_allclose(p.com, self.site, atol=1e-5)
        self.assertIsNone(p.sel)
        
        for option, values in (('name', 'N1, O1'), ('element', 'n, O')):
            p = self.load('-mode', 'hybrid', '-sel', option, '-sel'+option, values)
            weighted = np.average(self.xyz.reshape(3, 2, 3, 3)[:, :, 1:],
                                  weights=[N.mass, O.mass], axis=2)
            np.testing.assert_allclose(p.sel, weighted, atol=1e-5)
            np.testing.assert_allclose(p.com, self.com, atol=1e-5)

    def test_only_explicit_overrides_change_elements(self):
        # the same labels must work independently of the topology format!!
        for top in ('top.gro', 'top.pdb'):
            with self.subTest(top=top):
                p = self.load('-sel', 'element', '-selelement', 'N', '-mode', 'hybrid', top=top)
                self.assertEqual(p.element_map, {})
                np.testing.assert_allclose(p.sel, self.site, atol=1e-5)
                np.testing.assert_allclose(p.com, self.com, atol=1e-5)
                p = self.load('--element-map', 'N1=O', '--element-map', 'O1=N',
                              '-sel', 'element', '-selelement', 'N', '-mode', 'hybrid', top=top)
                
                self.assertEqual(p.element_map, {'N1': 'O', 'O1': 'N'})
                np.testing.assert_allclose(p.sel, self.xyz[:, 2::3], atol=1e-5)
                expected = np.average(self.xyz.reshape(3, 2, 3, 3), axis=2,
                                      weights=[C.mass, O.mass, N.mass])
                
                np.testing.assert_allclose(p.com, expected, atol=1e-5)

    def test_boxless_trajectory_and_explicit_modes(self):
        make_trajectory(self.dir, [MOL, MOL], self.xyz)
        
        with self.assertWarnsRegex(UserWarning, 'No box vectors'):
            p = self.load()
        self.assertEqual(p.box_kind, 0)
        
        np.testing.assert_array_equal(p.com, self.load('--no-pbc').com)
        
        for opts in (('--pbc',), ('--normalization', 'bulk')):
            with self.assertRaisesRegex(ValueError, 'box vectors'):
                self.load(*opts)

    def test_bad_cell_does_not_silently_switch_off_pbc(self):
        broken = self.box.copy()
        broken[1, 1, 1] = 0.
        invalid_cells = md.Trajectory.unitcell_vectors.getter(lambda t: broken)
        
        with patch.object(md.Trajectory, 'unitcell_vectors', invalid_cells):
            for flags in ((), ('--pbc',)):
                with self.assertRaisesRegex(ValueError, "Invalid unit cell"):
                    self.load(*flags)
            self.assertEqual(self.load('--no-pbc').box_kind, 0)

    def test_missing_and_invalid(self):
        for args, msg in [(('-sel', 'name'), '-selname'), (('-sel', 'element'), '-selelement'),
                          (('-sel', 'name', '-selname', 'no'), 'Residue 0'),
                          (('-sel', 'name', '-selname', 'C1,no'), 'no'),
                          (('--element-map', 'bad=N'), 'bad'), (('--element-map', 'N1=Xx'), 'Unknown'),
                          (('-ori', 'user'), 'non-zero'), (('-ori', 'user', '-vec', 'nan,1,1'), 'finite'),
                          (('-b', '3'), 'No frames'),
                          (('--no-pbc', '--normalization', 'bulk'), '--no-pbc')]:
            
            with self.subTest(args=args), self.assertRaisesRegex(ValueError, msg):
                self.load(*args)

    def test_trr_slice_and_hybrid_com(self):
        p = self.load('-mode', 'hybrid', '-b', '0', '--stride', '2', traj='data.trr')
        np.testing.assert_array_equal(p.frame_indices, [0, 2])
        np.testing.assert_allclose(p.com, self.com[::2], atol=1e-5)
        self.assertIsNone(p.sel)
        p = self.load('-b', '1', '-e', '2')
        np.testing.assert_allclose(p.com, self.com[1:2], atol=1e-5)

    def test_director_uses_all_atoms_even_for_a_single_selected_site(self):
        dirs = []
        
        for ori in ('nem', 'perp1', 'perp2'):
            p = self.load('-ori', ori, '-sel', 'name', '-selname', 'N1', '-mode', 'hybrid')
            dirs.append(p.axis)
            u = md.compute_directors(p.traj, 'residues').reshape(-1, 3)
            values, expected = np.linalg.eigh(1.5 * u.T @ u / len(u) - .5 * np.eye(3))
            self.assertAlmostEqual(abs(expected[:, -1] @ p.director), 1., places=7)
            self.assertAlmostEqual(values[-1], p.s2, places=7)
        
        np.testing.assert_allclose(np.array(dirs) @ np.array(dirs).T, np.eye(3), atol=1e-10)

    def test_apolar_director(self):
        u = np.array([[0., 1., 0.], [0., -1., 0.]])
        axis, s2 = _director(u.T @ u, 2)
        np.testing.assert_array_equal(axis, [0., 1., 0.])
        self.assertAlmostEqual(s2, 1.)

    def test_different_residue_sizes_use_topology(self):
        make_trajectory(self.dir, [MOL, MOL[:2]], self.xyz[:, :5], self.box)
        p = self.load('-ori', 'nem', '-sel', 'element', '-selelement', 'N', '-mode', 'hybrid')
        np.testing.assert_allclose(p.sel, self.site, atol=1e-5)
        expected = np.average(self.xyz[:, 3:5], axis=1, weights=[C.mass, N.mass])
        np.testing.assert_allclose(p.com[:, 1], expected, atol=1e-5)
        
        with self.assertRaisesRegex(ValueError, 'Residue 1'):
            self.load('-sel', 'name', '-selname', 'O1')

    def test_whole_molecules_and_across_boundary_pairs(self):
        xyz = np.array([[[29.5, 0., 0.], [30.5, 0., 0.], [31., 0., 0.],
                         [3., 1., 0.], [4., 1., 0.], [5., 1., 0.]]])
        make_trajectory(self.dir, [MOL, MOL], xyz, np.array([np.diag([30., 31., 32.])]))
        p = self.load('-ori', 'nem', '-sym', '-l', '10', '-r', '6', '--normalization', 'bulk')
        
        self.assertEqual(p.box_kind, 1)
        np.testing.assert_allclose(p.axis, [1, 0, 0], atol=1.e-5)
        x0 = np.average([29.5, 30.5, 31.], weights=[C.mass, N.mass, O.mass])
        
        self.assertAlmostEqual(p.com[0, 0, 0], x0, places=5)
        a = CDFAnalysis(p.config, p)
        a.cylindrical_pcf()
        
        self.assertEqual(a.counts.sum(), 2)
        direct = self.load('-ori', 'nem', '--no-pbc', '-sym', '-l', '10', '-r', '6')
        np.testing.assert_array_equal(p.com, direct.com)
        np.testing.assert_array_equal(p.axis, direct.axis)
        self.assertEqual(CDFAnalysis(direct.config, direct).calculate_distances().sum(), 0)
        with self.assertRaisesRegex(ValueError, 'cylinder'):
            q = self.load('--pbc', '--normalization', 'bulk')
            CDFAnalysis(q.config, q)

    def test_default_periodic_hybrid_and_export_in_variable_cells(self):
        # if we translate a whole molecule by a different lattice vector each frame
        # then we must leave every periodic contact AND *signed* displacement unchanged.
        for skew in (False, True):
            boxes = self.box.copy()
            boxes[:, 1, 1] += [1., 4., 7.]
            if skew:
                boxes[:, 1, 0] = [18., 20., 22.]
            
            shifted = self.xyz.copy()
            shifted[:, 3:, :] += boxes[:, 1, None, :]
            make_trajectory(self.dir, [MOL, MOL], shifted, boxes)
            opts = ('-mode', 'hybrid', '-sel', 'name', '-selname', 'N1',
                    '-ori', 'user', '-vec', '0,1,0', '-l', '15', '-r', '12')
            default = self.load(*opts)
            
            self.assertEqual(default.box_kind, 2 if skew else 1)
            histograms = {}
            
            for flags in ((), ('--pbc',), ('--no-pbc',)):
                p = self.load(*opts, *flags)
                a = CDFAnalysis(p.config, p)
                histograms[flags] = a.calculate_distances()
                out = self.dir / 'pairs.npz'
                a.save_additional_data(out)
                direct = flags == ('--no-pbc',)
                
                with np.load(out) as data:
                    self.assertEqual(data['pbc'].item(), not direct)
                    delta = self.site[:, 1] - self.com[:, 0]
                    if direct:
                        delta = delta + boxes[:, 1, :]
                    np.testing.assert_allclose(data['dist_length'][:, 1, 0], delta[:, 1], atol=3e-5)
                    np.testing.assert_allclose(data['dist_radius'][:, 1, 0],
                                               np.hypot(delta[:, 0], delta[:, 2]), atol=3e-5)
            
            np.testing.assert_array_equal(histograms[()], histograms[('--pbc',)])
            
            self.assertEqual(histograms[()].sum(), 6)
            self.assertEqual(histograms[('--no-pbc',)].sum(), 0)

    def test_input_geometry_preserved_for_long_whole_molecules(self):
        # a whole molecule can span over half a cell. 
        # folding atoms back to the nearest image seems like it
        # would corrupt this molecular axis...
        
        rod = np.array([[1., 2., 0.], [10., 5., 0.], [19., 8., 0.]])
        xyz = np.vstack((rod, rod + [17., 2., 0.]))[None, :, :]
        box = np.array([np.diag([30., 31., 32.])])
        make_trajectory(self.dir, [MOL, MOL], xyz, box)
        opts = ('-ori', 'nem', '-mode', 'hybrid', '-sel', 'name', '-selname', 'O1')
        expected = np.average(xyz.reshape(1, 2, 3, 3), axis=2, weights=[C.mass, N.mass, O.mass])
        
        # check both --pbc and --no-pbc case!!
        for flags in ((), ('--pbc',), ('--no-pbc',)):
            p = self.load(*opts, *flags)
            np.testing.assert_allclose(p.com, expected, atol=1e-5)
            np.testing.assert_allclose(p.sel, xyz[:, 2::3], atol=1e-5)
            np.testing.assert_allclose(p.director, np.array([3., 1., 0.]) / np.sqrt(10.), atol=1e-6)
            np.testing.assert_allclose(p.traj.xyz * 10, xyz, atol=1e-5)

    def test_only_traj_and_top(self):
        run = subprocess.run(
            [sys.executable, str(ROOT / 'main.py'), '-top', 'top.pdb', '-traj', 'data.trr', '--no-plot'],
            cwd=self.dir, text=True, capture_output=True, check=False)
        self.assertEqual(run.returncode, 0, run.stdout + run.stderr)
        with np.load(self.dir / 'noname_CDF_data.npz') as data:
            settings = json.loads(str(data['config_json']))
            self.assertTrue(settings['pbc'])
            self.assertEqual(settings['pbc_mode'], 'auto')
            self.assertEqual(settings['normalization'], 'mean')
            self.assertEqual(data['counts'].sum(), 3)
            self.assertEqual(data['cdf'].shape, (320, 80))
            self.assertEqual(len(data['frame_indices']), 3)
        self.assertFalse(list(self.dir.glob('*.png')))

    def test_cli_export_and_lookup(self):
        def run(name, *args):
            out = subprocess.run([sys.executable, str(ROOT / name), *args], check=False, cwd=self.dir,
                                 text=True, capture_output=True, env=dict(os.environ, MPLBACKEND='Agg'))
            self.assertEqual(out.returncode, 0, out.stdout + out.stderr)
        run('main.py', '-top', 'top.gro', '-traj', 'data.xtc', '-o', 'map', '-ori', 'user',
            '-vec', '0,1,0', '-sel', 'name', '-selname', 'N1', '-mode', 'hybrid',
            '-save', '-fig_size', '2', '-l', '12', '-r', '11', '--stride', '2')
        for filename in ('map_CDF.png', 'map_log_CDF.pdf', 'map.txt'):
            self.assertTrue((self.dir / filename).is_file())
        with np.load(self.dir / 'map_CDF_data.npz') as data:
            self.assertEqual(data['counts'].sum(), 4)
            self.assertEqual(data['cdf'].shape, (96, 44))
            np.testing.assert_allclose(data['cdf'].mean(), 1.)
            np.testing.assert_array_equal(data['frame_indices'], [0, 2])
            self.assertIn('N1', str(data['config_json']))
        with np.load(self.dir / 'map_pair_data.npz') as data:
            self.assertTrue(data['pbc'].item())
            h, r = data['dist_length'], data['dist_radius']
            for i, j in ((0, 1), (1, 0)):
                delta = self.site[::2, i] - self.com[::2, j]
                np.testing.assert_allclose(h[:, i, j], delta[:, 1], atol=1e-5)
                np.testing.assert_allclose(r[:, i, j], np.hypot(delta[:, 0], delta[:, 2]), atol=1e-5)
            np.savez_compressed(self.dir / 'old.npz', Dist_L=h, Dist_R=r)
        for fname in ('map_pair_data.npz', 'old'):
            run('lookup.py', '-i', fname, '-L', '6,9', '-R', '0,10', '-o', 'contacts')
            out = np.loadtxt(self.dir / 'contacts.csv', delimiter=',')
            np.testing.assert_array_equal(out, [[0, 2, 1], [1, 2, 1]])
        rows = np.vstack(list(contacts(self.dir / 'map_pair_data.npz', [6, 9], [0, 10], True, 3)))
        np.testing.assert_array_equal(rows, [[0, 2, 1], [2, 2, 1]])
        run('main.py', '-replot', '-o', 'map_CDF_data.npz', '-diameter', '-fig_size', '2')
        self.assertTrue((self.dir / 'map_diameter_CDF.png').exists())
        settings = Config([])
        Plotting(settings).load_plot_data(str(self.dir / 'map'))
        self.assertEqual((settings.args.cutoff_length, settings.args.cutoff_radius), (12, 11))


class PairTests(unittest.TestCase):
    ''' 
    pair test class
    '''
    def setUp(self):
        rng = np.random.default_rng(71)
        self.f, self.n = 5, 19
        self.frac = rng.random((self.f, self.n, 3))
        self.offset = rng.uniform(-.055, .055, size=self.frac.shape)
        self.axis = np.array([1.3, -2.7, 1.8])
        self.axis /= np.linalg.norm(self.axis)
        self.rect = np.tile(np.diag([22., 25., 24.]), (self.f, 1, 1))
        self.rect[:, 0, 0] += np.arange(self.f)
        self.skew = self.rect + np.array([[0., 0., 0.], [8., 0., 0.], [-9., 11., 0.]])

    def test_direct_and_periodic_against_independent_enumeration(self):
    
        for boxes in (None, self.rect, self.skew):
            cell = self.rect if boxes is None else boxes
            pts = self.frac @ cell
            
            for mode in ('default', 'symmetric', 'hybrid', 'upper'):
                extra = {'default': [], 'symmetric': ['-sym'], 'hybrid': [], 'upper': ['--upper-only']}[mode]
                site = (self.frac + self.offset) @ cell if mode in ('hybrid', 'upper') else None
                args = ['-l', '6', '-r', '5', '-res', '3', *extra]
                
                if boxes is not None:
                    args += ['--pbc', '--normalization', 'bulk']
                
                with self.subTest(kind=str(cell[0]), mode=mode):
                    a = synthetic(pts, site, self.axis, boxes, args)
                    h, r, ref = reference(pts, pts if site is None else site, self.axis,
                                          boxes, mode in ('symmetric', 'hybrid'), a.h_edges, a.r_edges)
                    np.testing.assert_array_equal(a.counts, ref)
                    
                    self.assertEqual(a.counts.dtype, np.int64)
                    self.assertIsNone(a.dist_length)
                    self.assertIsNone(a.dist_radius)
                    with tempfile.TemporaryDirectory() as tmp:
                        name = Path(tmp) / 'pairs.npz'
                        a.save_additional_data(name)
                        
                        with np.load(name) as saved:
                            np.testing.assert_allclose(saved['dist_length'], h, atol=1.e-5)
                            np.testing.assert_allclose(saved['dist_radius'], r, atol=1.e-5)

    def test_skew_outside_inscribed_sphere(self):
        pts = self.frac @ self.skew
        
        with self.assertWarnsRegex(UserWarning, 'Outer bins'):
            a = synthetic(pts, None, self.axis, self.skew, ['--pbc', '-sym', '-l', '15', '-r', '16'])
        
        self.assertFalse(a.short_range)
        _h, _r, ref = reference(pts, pts, self.axis, self.skew, True, a.h_edges, a.r_edges)
        np.testing.assert_array_equal(a.counts, ref)

    def test_half_open_grid_and_shell_volume(self):
        pts = np.array([[[0., 0., 0.], [2., 0., 0.], [0., 1., 0.]]])
        a = synthetic(pts, args=['-sym', '-l', '2', '-r', '1', '-res', '1'])
        np.testing.assert_array_equal(a.counts[:, 0], [1, 0, 0, 0])
        np.testing.assert_allclose(a.volume[:, 0], np.pi)
        np.testing.assert_array_equal(a.h_edges, [-2, -1, 0, 1, 2])
        np.testing.assert_array_equal(a.r_edges, [0, 1])

    def test_bulk_npt_exposure_and_shape(self):
        pts = self.frac @ self.rect
        for sym in (True, False):
            args = ['--pbc', '--normalization', 'bulk', '-l', '7', '-r', '3', '-res', '2']
            a = synthetic(pts, boxes=self.rect, args=args + (['-sym'] if sym else []))
            self.assertEqual(a.counts.shape, (28, 6))
            self.assertAlmostEqual(a.volume.sum(), np.pi * 3**2 * 14)
            exposure = 19 * 18 * sum(1. / ((22. + i)*25*24) for i in range(5)) / (1 if sym else 2)
            self.assertAlmostEqual(a.exposure, exposure)
            np.testing.assert_allclose(a.cdf * exposure * a.volume, a.counts)

    def test_reordering_hybrid_residues(self):
        pts = self.frac @ self.rect
        sites = pts + self.offset
        a = synthetic(pts, sites, self.axis)
        b = synthetic(pts[:, ::-1].copy(), sites[:, ::-1].copy(), self.axis)
        np.testing.assert_array_equal(a.counts, b.counts)
        self.assertTrue(a.both)

    def test_threads_and_slurm(self):
        pts = self.frac @ self.rect
        sites = pts + self.offset
        before = numba.get_num_threads()
        with patch.dict(os.environ, SLURM_CPUS_PER_TASK='1'):
            a = synthetic(pts, sites, self.axis)
            self.assertEqual(a.threads, 1)
            with self.assertRaisesRegex(ValueError, 'SLURM'):
                synthetic(pts, sites, self.axis, args=['--threads', '2'])
        self.assertEqual(numba.get_num_threads(), before)
        with patch.dict(os.environ, SLURM_CPUS_PER_TASK='3'):
            b = synthetic(pts, sites, self.axis, args=['--threads', str(min(3, before))])
        np.testing.assert_array_equal(a.counts, b.counts)

    def test_uniform_periodic_gas(self):
        rng = np.random.default_rng(101)
        box = np.tile(np.diag([30., 30., 30.]), (30, 1, 1))
        points = rng.random((30, 250, 3)) * 30.
        a = synthetic(points, boxes=box, args=['--pbc', '--normalization', 'bulk',
                                                '-l', '8', '-r', '7', '-res', '1', '-sym'])
        expected = np.pi * 7**2 * 16 / 30**3 * 30 * 250 * 249
        self.assertLess(abs(a.counts.sum() / expected - 1.), .02)
        self.assertLess(abs(a.cdf.mean() - 1.), .03)

    def test_no_pairs(self):
        with self.assertWarnsRegex(UserWarning, 'No pairs'):
            a = synthetic(np.array([[[0., 0., 0.], [0., 0., 54.]]]))
        self.assertTrue(np.isfinite(a.cdf).all())
        self.assertFalse(a.counts.any())


if __name__ == '__main__':
    unittest.main()
