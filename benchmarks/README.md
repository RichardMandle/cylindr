# Benchmarking cylindr (v3.0)

Run the .py file from the project root. 

The benchmark builds synthetic data in a temporary directory using a fixed seed. You can change the seed if you like

The point of synthetic benchmark data is to avoid _messy_ experimental MD runs; to feed in stuff where we know the answer explicitly.

It needs no simulation files. Each command tests a separate workload.

Cylindr V3.0 introduces multithreads, so we can use these via ```export NUMBA_NUM_THREADS```

```bash
export NUMBA_NUM_THREADS=4 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python benchmarks/measure.py . pairs --threads 1 --repeats 5
python benchmarks/measure.py . pairs --threads 4 --repeats 5
python benchmarks/measure.py . pairs --no-pbc --threads 4 --repeats 5
python benchmarks/measure.py . full --threads 4 --residues 128 --frames 40
python benchmarks/measure.py . hybrid --threads 4 --residues 2000 --frames 32 --atoms 75
```

- `pairs` starts from uniformly distributed points in a 12 nm cube and measures pair counting and histogram processing.
- `full` reads a generated XTC and GRO and computes the global director and COM map.
- `hybrid` uses the same synthetic system and measures a map between full molecular COMs and one named site per molecule.

By default the driver uses the source tree's distance convention. The current version uses periodic boundary conditions for these data. Pass `--no-pbc` to time direct distances. When comparing versions, check that the output field `pbc` agrees and use the same frame count, system size and thread count. Set the first positional argument to the source directory to test.

The JSON field `median_s` gives the median preparation, pair calculation and total wall times in seconds after a warm-up. Medians are computed independently. The timings exclude imports, generating input files, initial compilation, plotting and output. `peak_mib` measures the peak resident memory of the entire process, including setup and warm-up, using the Unix `resource` module. Run one command at a time to compare workloads.
