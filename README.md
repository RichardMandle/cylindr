# cylindr

Calculate a cylindrical distribution function (CDF) from an MD trajectory. The only required files are a trajectory and its matching MDTraj topology. Supply whole molecules, one per residue. Atom order must match the trajectory. Molecules may contain different numbers of atoms.

[Richard J. Mandle, PLOS ONE 17, e0279679 (2022)](https://doi.org/10.1371/journal.pone.0279679) · [Project](https://github.com/RichardMandle/cylindr)

## Quick start

Run the following commands from the extracted `cylindr` directory. The dependency list includes both HDF5 readers. The filenames and atom names in the examples are illustrative. Replace them with the names in your data. **Intermolecular distances use periodic boundaries by default** when box vectors are available.

```bash
python -m pip install -r requirements.txt
python main.py -traj trajectory.xtc -top structure.pdb -o com
python main.py -traj trajectory.xtc -top structure.pdb -o site_site -sel name -selname N1 -sym
python main.py -traj trajectory.xtc -top structure.pdb -o com_site -mode hybrid -sel name -selname N1
python main.py --help
```

For a periodic simulation with valid box vectors, the following gives a bulk-normalised map. Use identical cutoffs when comparing materials. Reduce them if the cylinder exceeds the box limits.

```bash
python main.py -traj trajectory.xtc -top structure.pdb -o bulk \
    -mode hybrid -sel name -selname N1 --normalization bulk -j 4
```

**Recalculate earlier maps from the trajectory** when comparing results across versions. Changes to the periodic distance convention, site selection, director calculation and bin edges can affect the map.

## Trajectory formats

Use `-top` with a matching GRO or PDB. The topology provides residue boundaries, atom names and elements. The trajectory must already contain whole molecules. For GROMACS, `gmx trjconv -pbc whole` is suitable preparation. A simulation TPR, force-field include or LAMMPS DATA file is unnecessary for analysis.

| Trajectory | Usage |
| --- | --- |
| GROMACS XTC and TRR | Read directly. Double-precision TRR is accepted. MDTraj stores coordinates in single precision. |
| GROMACS H5MD | Use `h5py` and a matching topology. The reader recognises the H5MD layout in `.h5md`, `.h5` and `.hdf5`. |
| MDTraj HDF5 | Uses PyTables (`tables`) and the embedded topology. Supply the matching `-top` argument as usual. |
| Multi-frame GRO and PDB | Read directly. |
| LAMMPS | Use a Cartesian `.lammpstrj` dump or an unwrapped DCD and a matching GRO or PDB. |
| TNG and G96 | Convert to TRR or XTC with `gmx trjconv` first. |

The GROMACS H5MD reader expects full-system positions in nm under `particles/system/position/value` with one lower-triangular 3 × 3 box per frame under `particles/system/box/edges/value`. Periodic calculations require three periodic directions. The reader checks for matching frame steps and times when present.

```bash
python main.py -traj whole.trr -top structure.gro -o com
python main.py -traj whole.h5md -top structure.gro -o hybrid -mode hybrid -sel name -selname O1
```

For LAMMPS, use consistent image flags, Cartesian coordinates in Å and atom IDs starting at 1 in topology order. A suitable dump command for `units real` is

```text
dump whole all custom 100 whole.lammpstrj id mol type xu yu zu
dump_modify whole sort id
```

Keep the columns and boundary flags consistent across frames. The first header is checked on input. Scaled and mixed coordinate sets are rejected. Wrapped `x y z` columns trigger a warning because a molecule split across a box face gives a misleading centre of mass. The code never unwraps individual molecules.

## Which pairs are counted?

| Options | Signed displacement before projection | Default pair indices |
| --- | --- | --- |
| No selection, or `-sel com` in either mode | COMᵢ − COMⱼ | i < j |
| `-sel name -selname N1` | siteᵢ − siteⱼ | i < j |
| `-sel element -selelement N` | Selected siteᵢ − selected siteⱼ | i < j |
| `-mode hybrid -sel name -selname N1` | siteᵢ − COMⱼ | i ≠ j |
| `-mode hybrid -sel name -selname C1,O1` | COM of C1 and O1 on i − full COMⱼ | i ≠ j |

- Each selection gives **one mass-weighted point per residue**. Names are exact and case-sensitive. Element symbols are case-insensitive. Lists are unions of matching atoms. A name absent everywhere, an empty selection on any residue or an unknown mass raises an error. Different numbers of matched atoms trigger a warning.
- `-sym` includes both orders. For identical site types this removes the arbitrary ordering of molecules along the signed axis. For hybrid site–COM maps the two orders generally differ, so both are included by default. `--upper-only` restores index-dependent i < j sampling. Self pairs are always excluded. This is an intermolecular analysis.
- Elements and masses come from MDTraj. Some formats lack explicit element information, so check any inferred assignments. Supply `--element-map NAME=ELEMENT` to override an exact atom name. Repeat the option for additional names. The override applies consistently to selections, COMs and the director. Elemental masses can differ from force-field masses.

## Director and distances

The default `-ori nem` uses a single global director over all selected frames. For each whole molecule, take the longest mass-weighted gyration axis **u** (the smallest principal moment of inertia). The leading eigenvector of **Q** = (3⟨**u u**ᵀ⟩ − **I**)/2 defines the cylinder axis **n**. Its eigenvalue is the global S₂. Opposite choices of sign for **u** contribute equally. Degenerate molecular axes are excluded with a warning. If none is defined, choose a fixed axis.

The largest-magnitude component of the global director is made positive for reproducibility. This convention carries no information about the sign of polar order. For a fixed signed laboratory axis use `-ori user -vec 0,1,0`, or `-vec=-1,0,0` for negative x. `-ori none` means +x. Both fixed choices skip the eigensolver. `-ori perp1` and `-ori perp2` give mutually perpendicular axes normal to **n**.

For a displacement **d**, the height is **d** · **n** and the radius is |**d** × **n**|. Both positions remain in the original laboratory frame. The code projects the displacement once.

## Frames, box and normalisation

- `-b` is the zero-based first frame. `-e` is an exclusive stop. Omitting `-e` includes the last frame. `--stride 10` samples every tenth frame starting at `-b`. The whole trajectory is loaded before slicing. A stride reduces computation and the size of the site arrays. It does not avoid the initial load.
- All modes use the supplied atomic geometry to calculate molecular COMs, selected sites and the director. Make molecules whole before analysis. Atoms may lie outside the primary box. Frame-to-frame continuity is unnecessary for the CDF.
- With a valid cell, cylindr uses the nearest periodic image for every pair in every frame before projecting the displacement. This covers orthorhombic and triclinic cells, including time-dependent boxes. Both the CDF and `-save` use the same convention. For example, two centres at 0.1 and 9.9 nm along one axis of a 10 nm cube are 0.2 nm apart across the boundary.
- If the trajectory has no cell information, cylindr warns and uses direct distances. Pass `--pbc` to require valid periodic data. An invalid cell in the selected frames raises an error. Use `--no-pbc` for direct Cartesian distances, including for a non-periodic system with a placeholder box. Keep cell vectors and coordinates in the same reference frame.
- `-l` is the axial half-length L (40 Å), `-r` the radius R (20 Å) and `-res` the number of bins per Å (4). The grid covers [−L, L) × [0, R) in half-open bins. Shell volumes use the very same edges, ΔV = π(r²ₒᵤₜ − r²ᵢₙ) Δh. All radial bins are displayed, including the one at the axis.
- `--normalization mean` is the default. The pooled count in each bin is divided by its volume and the resulting map is divided by its arithmetic mean. This scale depends on the plotted window. An empty histogram gives a warning and a zero map.
- `--normalization bulk` requires periodic cells and divides each count by ΔV × ∑ₜ P/Vₜ. Here Vₜ is the frame volume and P = N(N−1) for both orders, or half that for i < j. A uniform ideal gas has expected value one. In a rectangular box the cylinder must fit along each box axis. Tilted cells use the more conservative condition √(L² + R²) < half the smallest face-to-face height. If the check fails, bulk mode stops and mean mode warns that outer bins may be depleted.

## Speed and memory

The full trajectory is available for the director. The code computes the mass weights once, uses bounded coordinate blocks and accumulates 64-bit integer counts in one grid per Numba worker. The default grid uses 200 KiB per worker. Ordinary runs do not retain pair matrices or per-frame maps. Pair work still scales as frames × molecules². Numba compiles during the first run and caches the compiled code where possible.

`-j 4` or `--threads 4` requests four workers for the pair loop. By default the program uses the available Numba pool, capped by `SLURM_CPUS_PER_TASK` when set. On an allocated node, for example, run one Python process with

```bash
export NUMBA_NUM_THREADS="${SLURM_CPUS_PER_TASK:-4}"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python main.py -traj trajectory.xtc -top structure.pdb -o run -sym --no-plot
```

## Outputs and lookup

`run_CDF_data.npz` contains the 2-D `cdf`, raw `counts`, `volume`, `h_edges`, `r_edges`, `axis`, `frame_indices` and `config_json`. Automatic orientation adds `director` and `S2`. A valid periodic window adds `exposure` and `cdf_bulk`, including in mean mode. Height is the first array dimension. The legacy `config` entry is retained. Use `config_json` to avoid loading a pickled object. `run.txt` records the settings in JSON. The `pbc_mode` field stores the requested mode (auto, required or off). The boolean `pbc` records whether minimum images were actually used. The pair archive also includes this boolean.

Linear and log plots are written when the data permit. Use `--no-plot` for numerical output only, `-diameter` to mirror the display, or `-min`, `-max`, `-cmap` and `-interp` to adjust presentation. New archives preserve plot extents. Supply the original `-l` and `-r` when replotting earlier files.

```bash
python main.py -replot -o run_CDF_data.npz -diameter
python main.py -traj trajectory.xtc -top structure.pdb -o short -b 0 -e 50 -save -sym
python lookup.py -i short_pair_data.npz -L=-7,-6 -R 0,5 -o hits --original-frames
```

`-save` recomputes and streams the dense float32 distance arrays to a standard NPZ, one component per pass. The uncompressed pair data still cost 8 × frames × N² bytes. Use this option for the slices you need. `lookup.py` reads the new keys and the older `Dist_L` and `Dist_R` keys in bounded blocks. Its CSV columns are the zero-based frame within the slice, then one-based residues i and j. `--original-frames` uses source frame numbers when available. Windows include their lower bound and exclude the upper bound. Stored float32 values can round across a bin edge compared with the double-precision CDF calculation.

## Verification

Run `python -m unittest discover -s tests -v` from this directory. The suite builds its own small XTC, TRR, PDB and GRO fixtures. The benchmark driver in `benchmarks/measure.py` accepts the path to either source tree. See [the benchmark guide](benchmarks/README.md) for reproducible timing commands.
