# Build and run

## C++ and CTest

Configure from the repository root with CMake 3.18 or later and a C++17 compiler.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel 2
cd build
ctest -C Release --output-on-failure
cd ..
```

The example executable is `build/tli_example` with a single-configuration generator or `build/Release/tli_example.exe` with Visual Studio. The default configuration registers six local tests.

| CTest names | Coverage |
| --- | --- |
| `tli_smoke`, `tli_mmsi_smoke` | Separate checks of the TLI and TLI-MMSI interfaces |
| `independent_volume_reference`, `analytic_shell_reference` | Comparisons with independent volume integration and a uniform-shell solution |
| `tli_stability`, `mmsi_stability` | Regression checks against [stored reference values](../Tests/stability_reference.txt) |

These checks run without MATLAB, MPI, OpenMP or the full experiment data. The paper experiments are separate.

| CMake option | Default | Targets |
| --- | --- | --- |
| `BUILD_TESTING` | ON | Local regression tests |
| `TLI_BUILD_OPENMP` | OFF | OpenMP gravity and magnetic drivers for TLI |
| `TLI_BUILD_MPI` | OFF | MPI drivers for TLI and TLI-MMSI |
| `TLI_BUILD_RESEARCH` | OFF | Polar and trace validations (require OpenMP), kernel studies and, on Linux with MPI, four standalone experiments |

Build the research targets on Linux with an MPI C++ toolchain and the OpenMP development libraries. Only the polar and trace validation targets link OpenMP in this configuration.

```sh
cmake -S . -B build-mpi -DCMAKE_BUILD_TYPE=Release -DTLI_BUILD_MPI=ON -DTLI_BUILD_RESEARCH=ON
cmake --build build-mpi --parallel 2 --target Test2 RunTimeTest1 RunTimeTest2 RunTimeTest3
```

The Slurm scripts below compile their own executables. They do not require this CMake build. Keep MPI and OpenMP flags separate. MPI jobs use one CPU per rank.

## Production file drivers

Each driver reads and writes in its working directory. Use a separate directory for each run. Input files contain binary integer and floating-point records. See [API and units](API.md) before preparing data.

| Driver | Input | Output |
| --- | --- | --- |
| Ordinary gravity | `TFG.ForPar` | `Result_TFG.dat` |
| Ordinary magnetics | `TFM.ForPar` | `Result_TFM.dat` |
| Mass shell | `MSIG.ForPar` | `ResultG.dat` |
| Magnetization shell | `MSIM.ForPar` | `ResultM.dat` |

The ordinary [parameter generators](../C++Codes/) create the first two inputs. The ordinary drivers accept a component name such as `Vz` or default to all components. In the [shell drivers](../TLI_MMSI/README.md), Work1 calculates the full field, while Work2 selects gravity Vz, the magnetic vector or an individual magnetic axis. Unrequested columns in the fixed-width output files contain NaN.

## MATLAB

The supplied Windows build uses Intel oneAPI C++ with Visual Studio C++ tools. If needed, set `TLI_ONEAPI_ROOT` to the oneAPI installation before running MATLAB. The build function sets `TLI_MATLAB_ROOT` from the active MATLAB installation. Run these commands from the repository root.

```matlab
addpath('Functions')
build_Tesseroid_LineIntegration_mex
run('examples/demo_matlab.m')
```

Use `Tesseroid_GravityEstimate` or `Tesseroid_MagneticEstimate` for serial evaluation. The corresponding `P` functions use OpenMP in the MEX module. An explicit final argument such as `'Vz'` selects one component. Use `'vector'` for three first derivatives. Omitting that argument requests consecutive outputs starting at the potential, so `[~,~,~,Vz]` requests four components.

## Manuscript experiments

Run local checks from their respective directories under [Works_Zhangetal2026](../Works_Zhangetal2026/). Each directory documents its inputs and additional dependencies.

| Directory | Entry point | Purpose |
| --- | --- | --- |
| [Test1_GaugeDimensionalReduction](../Works_Zhangetal2026/Test1_GaugeDimensionalReduction/) | `python -B test1.py --self-test` after installing `requirements.txt` | Check the high-precision implementation before the full 3D, 2D and 1D calculations |
| [Test3_PolarValidation](../Works_Zhangetal2026/Test3_PolarValidation/) | `./RunPolarValidation.ps1` | Compare TLI with stored polar references or regenerate them with the external analytical routine |
| [Test4_LaplacePoissonValidation](../Works_Zhangetal2026/Test4_LaplacePoissonValidation/) | `./RunTraceValidation.ps1` | Evaluate four trace identities at three heights using the corresponding parameter files |

### Prepare an MPI experiment

From the repository root, verify that the standalone programs match the production kernels and shared monitor. This read-only check skips external `.ForPar` files.

```sh
python Works_Zhangetal2026/sync_cluster.py --check-sources
```

| Directory | Source | Required model inputs | Output directory |
| --- | --- | --- | --- |
| `Test2_SphericalShellValidation` | `Test2.cpp` | Three uniform-shell files | `Results_Shell/` |
| `RunTimeTest1` | `RunTimeTest1.cpp` | Geometry defined in the program | `Results_RT1/` |
| `RunTimeTest2` | `RunTimeTest2.cpp` | Eight `MSIG_*.ForPar` files | `Results_RT2/` |
| `RunTimeTest3` | `RunTimeTest3.cpp` | `MSIM.ForPar` | `Results_RT3/` |

The [data manifest](DATA_MANIFEST.csv) records the separately stored inputs and raw outputs by path, size and SHA-256. Restore the inputs required for the chosen experiment. For Test2, `python Works_Zhangetal2026/sync_cluster.py --prepare-shell` can regenerate missing inputs from `Inputs.json` and refresh the Test2 package. Once all four experiments have their full inputs, `python Works_Zhangetal2026/sync_cluster.py --check` verifies every upload manifest.

### Submit from the upload directory

Copy the selected experiment's `Cluster_*.sha256` and every file listed in it to a dedicated directory on the cluster. Keep filenames and line endings unchanged. No separate headers, Python or MATLAB are required on the compute nodes.

Run the following from that directory. The script checks the manifest, compiles the bundled program and launches its cases.

```sh
sbatch run.pbs
```

The defaults request 40 nodes with 45 ranks per node and use `mpiicpc` and `srun --mpi=pmi2`. Select `PROFILE=intel-llvm` for `mpiicpx` or `PROFILE=gnu` for `mpicxx`. Use Slurm command-line options for site-specific resource settings so the script checksum stays valid. For example, on a GNU MPI installation with compatible Slurm support, use `PROFILE=gnu sbatch run.pbs`.

The global progress monitor uses node-local shared memory without MPI progress messages. Check the Slurm exit state and each case in `RuntimeSummary.csv` for completion. Save logs before resubmitting because the top-level `.out` and `.err` files are overwritten. See the [experiment guide](../Works_Zhangetal2026/README.md) for plotting and optional magnetic-axis runs.
