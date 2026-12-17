# Reproducing the numerical experiments

Run the commands below from the repository root. Tests 1–12 generate their inputs locally. Tests 13 and 14 need the original global source grids. The [checksums](checksums.csv) identify the source files, prepared inputs and archived outputs. [Online Resource 1](../SInfo/ESM_1.pdf) gives the full statistics and maps. [Online Resource 2](../SInfo/ESM_2.pdf) gives the mathematical details.

## Build

Use a C++17 compiler, CMake 3.18 or newer, OpenMP and MPI. The default configuration builds the serial TLI drivers and the binary64 reduction test. Enable both options below for all experiments.

```sh
cmake -S Reproducibility -B build -DCMAKE_BUILD_TYPE=Release -DTLI_BUILD_OPENMP=ON -DTLI_BUILD_MPI=ON
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
python -m pip install "numpy>=1.22" mpmath==1.4.1 gmpy2==2.3.2 "matplotlib>=3.6"
```

With Intel oneAPI on Windows, run both the build and MPI commands in the initialized oneAPI command prompt. The MPI launcher and the compiler runtime DLLs must remain on the search path.

Use Python 3.11 or newer. Only Test 1 uses mpmath, gmpy2 and Matplotlib. The examples assume a single-configuration build. For Visual Studio, use `build/Release` as the executable directory and add `.exe` to executable paths. Pass `--bin build/Release` to [run.py](run.py).

The published MPI runs used 40 nodes with 45 single-threaded ranks per node, Intel C++ 19.1.1 and `-O2 -std=c++17 -fp-model strict -no-ftz`. The shell runs also used `-march=core-avx2` and the default MMSI level 10. Add `-DTLI_MMSI_AVX2=ON` at configuration time only if every target CPU supports AVX2 and FMA. Keep fast math disabled.

## Test 1 · Dimensional reduction

```sh
python Reproducibility/Validation/reduction.py --self-test
python Reproducibility/Validation/reduction.py --workers 6
python Reproducibility/Validation/reduction.py --production build/reduction
python Reproducibility/Validation/reduction.py --plot-only
```

The [reference calculation](Validation/reduction.py) compares independent volume, surface and line integrals at 28, 40 and 52 decimal digits. The [binary64 calculation](Validation/reduction.cpp) uses the ordinary TLI kernel. Both evaluate 20 quantities at 10.7° N, 22.55° E. Results and Figure 2 go to `reduction-results/`. The table gives maximum relative differences from the volume integral.

| Height | Surface | Line | Binary64 TLI |
| --- | ---: | ---: | ---: |
| 1 km | 3.75e−50 | 5.46e−36 | 6.35e−15 |
| 400 km | 3.40e−51 | 4.80e−47 | 1.84e−15 |

## Tests 2–5 · Polar observations

Run `build/polar polar_cpp_results.csv`. The [driver](Validation/polar.cpp) uses 15 OpenMP threads and tolerances of $10^{-14}$. Each geometry has 2,349 heights on the polar axis, with extra samples near zero crossings and local peaks. The [analytical check](Validation/polar_reference.m) evaluates the corner primitives at 128 decimal digits. In MATLAB with Symbolic Math Toolbox, run

```matlab
addpath(fullfile(pwd,'Reproducibility','Validation'))
summary = polar_reference('polar_cpp_results.csv');
```

The output `polar_summary.csv` gives maximum and RMS errors for eight components. Compare absolute errors when a reference value is close to zero. The archived CSV used Intel `icx-cl /O2 /fp:precise /arch:AVX2 /Qopenmp`. The archived MAT checksum identifies the original reference workspace.

| Test | Geometry | Maximum relative error | Largest relative RMS among components |
| --- | --- | ---: | ---: |
| 2 | Normal | 2.45e−9 | 7.21e−11 |
| 3 | Small | 2.10e−9 | 5.23e−11 |
| 4 | Thin | 3.15e−9 | 8.29e−11 |
| 5 | Zonal band | 2.47e−9 | 7.46e−11 |

## Tests 6–11 · Spherical shell and trace identities

[run.py](run.py) generates the input files, checks their hashes and verifies the returned coordinate order, dimensions and requested components. It writes one CSV of residuals per test. Use `--sample` for a short run under `results/sample/`. Omitting it selects the complete grid. The MPI launcher defaults to `mpiexec -n 2`. On a cluster, supply the launcher for the allocated ranks and use a shared output directory.

```sh
python Reproducibility/run.py 6 --sample
python Reproducibility/run.py 9
```

Repeat Test 6 with numbers 7 and 8, and Test 9 with numbers 10 and 11. All six tests use radii 6341.2 and 6371.2 km with $G\rho=1$.

* Tests 6–8 use the production MPI mass-shell program on a 1° global grid of 64,800 cell centres. The two tolerance fields in the uniform shell input are zero. The continuous shell path uses its own quadrature settings. Errors are absolute differences from the analytical shell field.
* Tests 9–11 use [trace.cpp](Validation/trace.cpp) on 15 OpenMP threads with both tolerances set to $10^{-16}$. The 20° × 20° tesseroid spans 30°–50° N and 110°–130° E. The 401 × 401 observation grid starts at 20.05° N, 100.05° E and has 0.1° spacing. The Hessian trace is compared with $-4\pi$ inside the mass and zero elsewhere. Its three Cartesian derivatives are compared with zero.

| Location | Height | Shell test | Max. potential error (km²/s²) | Trace test | Max. Hessian trace residual (s⁻²) |
| --- | ---: | ---: | ---: | ---: | ---: |
| Above | 1 km | 6 | 7.08e−8 | 9 | 4.44e−16 |
| Below | −31 km | 7 | 6.89e−8 | 10 | 4.44e−16 |
| Within the radial layer | −15 km | 8 | 6.66e−8 | 11 | 1.78e−15 |

## Test 12 · One tesseroid

```sh
python Reproducibility/run.py 12 --launcher "mpiexec -n 4" --sample
```

Remove `--sample` for all 160,801 observations. The [benchmark](Runtime/benchmark.cpp) warms up each component twice and times ten calls with `MPI_Wtime`. The sum of the 20 individual mean times at each site had a median of 167.15 ms and a mean of 379.64 ms across the grid. These are separate calls. The complete MPI benchmark took 1,589.16 s on the original system.

## Tests 13–14 · Regional observations above global shells

Use the original prepared `MSIG_<spacing>.ForPar` and `MSIM.ForPar` files in `data/` or regenerate them from the following archived grids with [prepare_model.m](Runtime/prepare_model.m). External grids and full result arrays are excluded from Git. Product names alone do not specify the original resampling and magnetization processing.

* **Test 13** uses ETOPO1 relief. Each `ETOPO_<spacing>Degree.dat` contains longitude (degrees), latitude (degrees) and elevation (km), with latitude varying fastest. The preparation uses WGS84 ellipsoidal heights for both interfaces, a lower height of −20 km and unit scaled density.
* **Test 14** uses `7-VIMModel.dat`, a 1440 × 720 grid. Columns 1–4 specify cell bounds, 5–6 give lower and upper geocentric radii in km and 7–9 hold the three magnetization values. The layer lies between the sediment base and Moho from ECM1. The source combines the remanent model of Sun et al. (2025) with an induced contribution based on Hemant and Maus (2005). The original arrays are required. Converting vertically integrated values to volume magnetization requires an explicit thickness convention.

```matlab
addpath(fullfile(pwd,'Reproducibility','Runtime'))
for spacing = [10 5 2 1 0.5 0.25 0.1 0.05]
    prepare_model('path/to/relief','data',spacing)
end
prepare_model('path/to/magnetic','data')
```

```sh
python Reproducibility/run.py 13 --spacing 10 --sample
python Reproducibility/run.py 14 --sample
```

Omit `--spacing` to run all eight source grids. Remove `--sample` to calculate all 241,001 points at 6386.2 km radius from 130° to 150° E and 10° to 40° N in steps of 0.05°. Even a small sample processes the global source model. Each rank stores its own copy. The 0.05° mass model alone occupies about 593 MiB per rank.

The driver reports the maximum rank time, including array distribution and result collection. Launch and file I/O are excluded. The progress display follows the local workload of rank 0. It can reach 100% before the other ranks finish. The table gives the original times in seconds at 1,800 ranks.

| Test | Source spacing | Full field | Selected field | Selection |
| --- | ---: | ---: | ---: | --- |
| 13 | 10° | 37.189 | 3.910 | Vz |
| 13 | 5° | 38.931 | 4.037 | Vz |
| 13 | 2° | 37.513 | 4.185 | Vz |
| 13 | 1° | 38.808 | 4.370 | Vz |
| 13 | 0.5° | 28.878 | 5.479 | Vz |
| 13 | 0.25° | 32.063 | 9.112 | Vz |
| 13 | 0.1° | 75.673 | 43.624 | Vz |
| 13 | 0.05° | 267.691 | 169.538 | Vz |
| 14 | 0.25° | 96.801 | 44.779 | Magnetic vector |

The full magnetic result has an absolute trace of 1.09e−14, 3.64e−14 and 7.89e−14 pT/m at the 50th, 90th and 99th percentiles. Its maximum is 4.44e−13 pT/m. The magnetic percentiles use linear interpolation at index $(N-1)p$. Tests 9–11 use the original MATLAB midpoint convention.

Use checksums for byte-level identification. Floating-point results may vary with the compiler and instruction set. Timing data also depend on hardware, placement and system load.

## File interfaces

Run each standalone executable in a directory containing its input. The [MATLAB scripts](../TLI/MATLAB/) write and read ordinary TLI files. All files use little-endian 32-bit integer counts and binary64 values, one complete column at a time.

| Executable | Input | Output | Selection |
| --- | --- | --- | --- |
| `Work1_GravityEstimate` | `TFG.ForPar` | `Result_TFG.dat` | All 20, a named component or `vector` |
| `Work1_MagneticEstimate` | `TFM.ForPar` | `Result_TFM.dat` | All 10, a named component or `vector` |
| `Work1_MassShellIntegrationMPI` | `MSIG.ForPar` | `ResultG.dat` | All 20 |
| `Work2_MassShellIntegrationVzMPI` | `MSIG.ForPar` | `ResultG.dat` | Vz |
| `Work1_MagnetizationShellIntegrationMPI` | `MSIM.ForPar` | `ResultM.dat` | All 10 |
| `Work2_MagnetizationShellIntegrationVectorMPI` | `MSIM.ForPar` | `ResultM.dat` | `vector`, `vx`, `vy` or `vz` |

Append `OpenMP` or `MPI` to an ordinary TLI executable for its parallel variant. The optional selector is the command-line argument. Standalone runs overwrite the named output. The reproduction script saves separate files for each mode.

1. Ordinary inputs begin with absolute and relative tolerances, a source count and seven or nine source columns in the [MATLAB order](../README.md#matlab).
2. Shell inputs begin with the two tolerances, first and last longitude, first and last latitude, two angular steps, longitude and latitude counts, upper and lower radius columns, then density or three magnetization columns.
3. Both input formats end with the observation count, longitude, latitude and radius columns. Outputs repeat this block and append the [field columns](../README.md#coordinates-units-and-column-order). Unrequested columns contain NaN.
