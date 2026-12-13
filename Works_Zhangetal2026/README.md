# Validation and runtime experiments for Zhang et al. (2026)

This directory accompanies *An exact line-integral formulation for evaluating tesseroid potentials and their derivatives through third order*.

| Folder | Manuscript tests | Current data |
| --- | --- | --- |
| [Gauge dimensional reduction](Test1_GaugeDimensionalReduction) | 1 | Independent 3D, radial-reduced 2D and 1D arbitrary-precision calculations, with the production all-20 C++ kernel at 1 and 400 km |
| [Polar axes](Test3_PolarValidation) | 2–5 | Four polar configurations and 2,349 heights each, with metre-scale sampling at key positions, compared against high-precision analytical references |
| [Complete spherical shell](Test2_SphericalShellValidation) | 6–8 | Job 11825, uniform-shell TLI on a 1° grid with 64,800 observations per height and [errors for all 20 components](Test2_SphericalShellValidation/Results_Shell/shell_summary.csv) |
| [Laplace and Poisson](Test4_LaplacePoissonValidation) | 9–11 | Full 160,801-point grids at three heights and four trace identities |
| [Single-prism timing](RunTimeTest1) | 12 | Job 11823, individual timings for 20 components at 160,801 locations and their per-location sum |
| [Topographic-shell timing](RunTimeTest2) | 13 | Continuous MMSI at eight spacings, all 20 and dedicated Vz timings from job 11822 |
| [Magnetic-shell timing](RunTimeTest3) | 14 | Continuous MMSI at 0.25°, all ten components and the three-axis field vector from job 11824 |

## Public files and external inputs

The repository includes source, scripts, run summaries and compact
statistics. The [data inventory](../docs/DATA_MANIFEST.csv) lists the
paths, sizes and SHA-256 digests of large inputs and outputs kept outside
Git. Recreate or restore the files needed by each experiment before
plotting. Job logs and generated figures are separate from these records.
See [reproduction instructions](../docs/REPRODUCIBILITY.md).

For input generation, set `TLI_REFERENCE_ROOT` to the external
two-dimensional Tesseroid project. For regional maps, set
`TLI_GEOCONTOUR_DIR` to the external cartographic helper directory.
The shell validation inputs can be generated without either dependency.

## Cluster submission

Each of the four manuscript cluster experiments is independent. Place its `Cluster_*.sha256` file and every listed file in a fresh directory. Submit from that directory. The public scripts use the Slurm submission directory. Their refreshed upload manifests can differ from the historical package hashes in `RunConfig.txt`. Compare a new job against its own manifest.

```bash
sbatch run.pbs
```

| Directory | Source | Cases | Results | Local MATLAB entry |
| --- | --- | ---: | --- | --- |
| RunTimeTest1 | `RunTimeTest1.cpp` | 1 | `Results_RT1/` | `Analyze_RuntimeTest1` |
| RunTimeTest2 | `RunTimeTest2.cpp` | 16 | `Results_RT2/` | `PlotRunTimeTest2Vz` |
| RunTimeTest3 | `RunTimeTest3.cpp` | 2 | `Results_RT3/` | `PlotRunTimeTest3Magnetic` |
| Test2_SphericalShellValidation | `Test2.cpp` | 3 | `Results_Shell/` | `plot_shell_results` |

Each job verifies the upload, compiles its standalone C++17 program with
`mpiicpc` and checks results before publishing them. `PROFILE=intel-llvm`
selects `mpiicpx` and `PROFILE=gnu` selects `mpicxx`. The cluster needs
only Bash, Linux utilities and the MPI toolchain.

Each case uses 40 nodes with 45 MPI ranks per node and one core per rank.
Node samplers read local shared memory. An independent monitor reports
global progress in the job `.out` at each 1% threshold, with a heartbeat
after 10 seconds without a new threshold. Progress uses no MPI messages.
A monitoring failure leaves the computation running. Check each case
in `RuntimeSummary.csv` and the Slurm exit status to confirm completion.
See the [cluster operating notes](MUSTClusterREADME.md) for restart rules,
log interpretation and the evidence from jobs 11819 and 11822.

Every MMSI experiment requires the [continuous model](../TLI_MMSI/README.md).
RunTimeTest2 uses weighted TLI at all eight source spacings and RunTimeTest3
uses it at 0.25°. Test2 uses its uniform-shell specialization at all three
heights. Both AVX2/FMA and scalar builds use the same numerical method.
Unsupported inputs stop the computation. Check the `[MMSI] continuous model`
line in the log. Work2 computes gravity Vz or the magnetic vector directly.
RunTimeTest3 also accepts `sbatch run.pbs axes` to time Vx, Vy and Vz separately.

RunTimeTest1 and Tests 1, 3 and 4 exercise the single-tesseroid TLI kernel.
Use a fresh results directory when changing the package or allocation.
The [RunTimeTest2 record](RunTimeTest2/README.md) for job 11822 covers
16 successful cases. Program times total 556.74 s for all 20 components
and 244.25 s for the dedicated Vz calculation.
The [RunTimeTest3 record](RunTimeTest3/README.md) for job 11824 covers
241,001 points. The ten-component run took 96.80 s and the field vector
took 44.78 s. See the [trace and direct integration checks](RunTimeTest3/magnetic_trace_analysis.md).

## Local maintenance

Run [sync_cluster.py](sync_cluster.py) from this directory.

| Command | Purpose |
| --- | --- |
| `python sync_cluster.py --check-sources` | Check all four embedded programs and public manifests without external `.ForPar` files. |
| `python sync_cluster.py --prepare-shell` | Generate missing Test2 inputs from its `Inputs.json` and refresh only the Test2 package. |
| `python sync_cluster.py --check` | Verify all packages and input hashes without writing. Requires the Test2, RunTimeTest2 and RunTimeTest3 parameter files. |
| `python sync_cluster.py` | Refresh standalone programs and manifests after changing the kernels or monitor. Requires the same parameter files as the full check. |

Edit the kernels under `../C++Codes` or `../TLI_MMSI`, and the shared
monitor in `cluster_progress.h`. Synchronization retains the driver
below the last `#line 1 "<program>.cpp"` directive. No separate header
upload is needed.

See the individual folders above for local validations. Test1 uses
up to 15 worker processes. The threaded validation runs use 15 OpenMP
threads.
