# Tesseroid Line Integration

C++17 and MATLAB software for gravity and magnetic forward modelling in spherical geometry. The [`main` branch](https://github.com/ZhangPan-666/Tesseroid-LineIntegration/tree/main) contains the current source. Record its commit hash when reporting results.

[中文说明](README.zh-CN.md) · [Build and run](docs/BUILD.md) · [API and units](docs/API.md) · [Method](docs/METHOD.md) · [Experiments](Works_Zhangetal2026/README.md)

## Choose a solver

- **[TLI](C++Codes/)** reduces the volume integral of a homogeneous tesseroid to explicit spherical terms and two pairs of one-dimensional boundary integrals. The batch near-field solver shares transformed quadrature nodes across the requested components. Full output covers the potential and its Cartesian derivatives through order three (20 gravity quantities), or 10 magnetic quantities.
- **[TLI-MMSI](TLI_MMSI/README.md)** evaluates gridded mass and magnetization shells. For eligible observation grids, weighted TLI treats the near region, shared radial moments cover the transition band, and local solid harmonics represent the far field. Constructing the far-field coefficients still requires source quadrature. A separate path handles uniform shells. Dedicated modes evaluate gravity `Vz`, the magnetic vector or an individual magnetic axis.

The TLI reduction is exact in real arithmetic. Numerical quadrature, interpolation and truncated expansions introduce different errors. A quadrature tolerance alone cannot bound the total error of a shell calculation.

## Quick start

From the repository root, use CMake 3.18 or later and a C++17 compiler. The default build and six CTest checks need no external models, MPI, OpenMP or MATLAB.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel 2
cd build
ctest -C Release --output-on-failure
cd ..
```

Run `build/tli_example` or `build/Release/tli_example.exe` with Visual Studio. The [example](examples/gravity.cpp) prints each value with its error estimate and convergence flag. Use the CMake target `Tesseroid::tli` for individual tesseroids or `Tesseroid::mmsi` for shells. Keep the two header implementations in separate programs.

## MATLAB and units

The [MATLAB wrappers](Functions/) expose single-tesseroid TLI. The supplied build script uses Intel oneAPI and Visual Studio on Windows. From the repository root in MATLAB, request just the radial derivative with

```matlab
addpath('Functions')
build_Tesseroid_LineIntegration_mex
model = [34.8 35.2 119.7 120.3 6341.2 6371.2 2670];
point = [35.11 120.08 6771.2];
Vz = Tesseroid_GravityEstimate(model, point, 1e-12, 1e-9, 'Vz');
```

The example uses degrees, kilometres and scaled gravity with `G = 1`. The C++ `estimate_all` interface uses radians and defaults to the SI gravitational constant. Local axes point north, east and radially outward. Check [component order and units](docs/API.md) before comparing outputs. The `P` wrappers enable OpenMP inside the MEX file.

## Paper and experiments

The software accompanies *An exact line-integral formulation for evaluating tesseroid potentials and their derivatives through third order* by Pan Zhang and Jinsong Du.

- [ESM 1](supplementary/ESM_1.pdf) contains validation figures and statistical summaries.
- [ESM 2](supplementary/ESM_2.pdf) contains mathematical derivations and implementation details.

[Works_Zhangetal2026](Works_Zhangetal2026/) contains three local validations and four independent MPI experiments. Each MPI directory has a single C++ source file with embedded kernels, a Slurm script and a checksum manifest.

| Experiment | Calculation | Execution |
| --- | --- | --- |
| Test1 | Independent high-precision 3D, 2D and 1D calculations | Local |
| Test3 | Eight analytical components at 2,349 heights per polar configuration | Local |
| Test4 | Laplace and Poisson identities at three heights | Local |
| Test2 | Uniform shell on a 1° grid at three heights | MPI |
| RunTimeTest1 | Individual component timings for one tesseroid | MPI |
| RunTimeTest2 | Topographic shell at eight spacings, all 20 components and dedicated Vz | MPI |
| RunTimeTest3 | Magnetized shell at 0.25°, all 10 quantities and the field vector | MPI |

GitHub includes the source, scripts, compact summaries and both supplements. Large inputs and raw numerical outputs are kept separately. [DATA_MANIFEST.csv](docs/DATA_MANIFEST.csv) lists their relative paths, byte counts and SHA-256 digests. See [build and submission instructions](docs/BUILD.md) for source checks, input preparation and `sbatch run.pbs`.

[Software citation](CITATION.cff) · [MIT license](LICENSE). External datasets remain subject to their own terms.
