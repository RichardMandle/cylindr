"""Reproducible measurements for one source tree. Run each case in a new process."""

import argparse
import contextlib
import json
import os
import resource
import sys
import tempfile
import time
from pathlib import Path
from types import SimpleNamespace

import mdtraj as md
import numba as nb
import numpy as np


def make_data(path, n, f, m):
    '''
    this function generates the synthetic test data.
    '''
    rng = np.random.default_rng(217)
    top = md.Topology()
    chain = top.add_chain()
    for i in range(n):
        r = top.add_residue("MOL", chain)
        for j in range(m):
            top.add_atom("C" + str(j + 1), md.element.carbon, r)
    
    # whole molecules in a 12 nm box, major axis near x.
    xyz = rng.uniform(0.1, 11.9, (f, n, 1, 3)) + rng.normal(0, 0.034, (f, n, m, 3))
    xyz[:, :, :, 0] += np.linspace(-1, 1, m)
    tr = md.Trajectory(
        xyz.reshape(f, -1, 3),
        top,
        unitcell_lengths=np.full((f, 3), 12.0),
        unitcell_angles=np.full((f, 3), 90.0),
    )
    tr[0].save_gro(str(path / "top.gro"))
    tr.save_xtc(str(path / "data.xtc"))


def main():
    p = argparse.ArgumentParser()
    p.add_argument("tree", type=Path)
    p.add_argument("mode", choices=["pairs", "full", "hybrid"])
    p.add_argument("--pbc", action=argparse.BooleanOptionalAction, default=None,
                   help="Force a distance mode. By default follow the tested code")
    p.add_argument("--threads", type=int, default=1)
    p.add_argument("--residues", type=int, default=2000)
    p.add_argument("--frames", type=int, default=32)
    p.add_argument("--atoms", type=int, default=24)
    p.add_argument("--repeats", type=int, default=3)
    opts = p.parse_args()
    sys.path.insert(0, str(opts.tree.resolve()))
    from analysis import CDFAnalysis
    from config import Config
    from trajectory import TrajectoryProcessor

    if opts.mode != "pairs":
        from plotting import Plotting
    nb.set_num_threads(opts.threads)
    n, f = opts.residues, opts.frames
    timed = []
    active_pbc = None
    with tempfile.TemporaryDirectory() as tmp:
        d = Path(tmp)
        if opts.mode != "pairs":
            make_data(d, 3, 2, opts.atoms)
            (d / "top.gro").rename(d / "warm.gro")
            (d / "data.xtc").rename(d / "warm.xtc")
            make_data(d, n, f, opts.atoms)
        xyz = np.random.default_rng(91).uniform(0.0, 120.0, (f, n, 3))

        def run(warm):
            nonlocal active_pbc
            top = "warm.gro" if warm else "top.gro"
            traj = "warm.xtc" if warm else "data.xtc"
            sys.argv = ["main.py", "-top", str(d / top), "-traj", str(d / traj), "-sym", "-e", str(f)]
            if opts.pbc is not None:
                sys.argv.append("--pbc" if opts.pbc else "--no-pbc")
            if opts.mode == "hybrid":
                sys.argv += ["-mode", "hybrid", "-sel", "name", "-selname", "C1"]
            cfg = Config()
            if hasattr(cfg.args, "threads"):
                cfg.args.threads = opts.threads
            start = time.perf_counter()
            if opts.mode == "pairs":
                points = xyz[:2, :8].copy() if warm else xyz
                tp = SimpleNamespace(
                    com=points,
                    sel=None,
                    axis=np.array([1.0, 0.0, 0.0]),
                    boxes=None,
                    inv_boxes=None,
                    box_kind=0,
                )
                periodic = getattr(cfg.args, "pbc_mode", "off") != "off"
                if periodic or getattr(cfg.args, "pbc", False):
                    tp.box_kind = 1
                    tp.boxes = np.repeat((np.eye(3) * 120.0)[None], len(points), axis=0)
                    tp.inv_boxes = np.linalg.inv(tp.boxes)
            else:
                tp = TrajectoryProcessor(cfg)
            active_pbc = bool(getattr(tp, "box_kind", 0))
            prepared = time.perf_counter()
            analysis = CDFAnalysis(cfg, tp)
            analysis.calculate_distances()
            analysis.cylindrical_pcf()
            if opts.mode != "pairs" and not warm:
                Plotting(cfg, analysis).generate_cdf()
            end = time.perf_counter()
            if not warm:
                timed.append([prepared - start, end - prepared, end - start])

        with (
            open(os.devnull, "w") as null,
            contextlib.redirect_stdout(null),
            contextlib.redirect_stderr(null),
        ):
            run(True)
            for i in range(opts.repeats):
                run(False)
        print(
            json.dumps(
                {
                    "tree": opts.tree.resolve().name,
                    "mode": opts.mode,
                    "pbc": active_pbc,
                    "threads": opts.threads,
                    "n": n,
                    "f": f,
                    "atoms": opts.atoms,
                    "repeats": len(timed),
                    "median_s": np.median(timed, axis=0).round(6).tolist(),
                    "peak_mib": round(
                        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
                        / (1024**2 if sys.platform == "darwin" else 1024),
                        1,
                    ),
                }
            )
        )


if __name__ == "__main__":
    main()
