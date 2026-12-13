# Polar analytical validation

This folder covers manuscript Tests 2–5. The North Pole observations use latitude 90° and longitude 0°. Heights are measured from 6371.2 km, and field values are normalized to Gρ = 1.

| Test | Tesseroid | Latitude | Longitude | Thickness (km) |
| --- | --- | --- | --- | --- |
| 2 | Normal | 69.99°–89.99° | −10°–10° | 30 |
| 3 | Small | 89.89°–89.99° | −0.05°–0.05° | 1 |
| 4 | Thin | 69.99°–89.99° | −10°–10° | 0.01 |
| 5 | ZonalBand | 69.99°–89.99° | −180°–180° | 30 |

Each case uses the same 2,349 heights. The original 2,001 heights at 1 km intervals from −1000 to +1000 km are included.

- At the radial boundaries h = −30, −1 and 0 km, spacing is 100 m within 1 km. Within 5 m of h = −30, −1, −0.01 and 0 km, spacing is 1 m.
- At the 24 distinct metre-rounded analytical zero crossings, samples are added at offsets of ±1, ±5, ±20 and ±100 m. The 128-digit analytical profiles bracketed each associated crossing within 1 m of its rounded height.
- At 21 error-peak heights from the previous 1 km grid, samples are added at offsets of ±100 and ±250 m. The centers include each component's absolute-error peak and relative-error peaks within 100 km of the outer radius.

The C++ driver calls the production `Tesseroid::estimate_all_degrees` with 15 OpenMP threads, requests absolute and relative tolerances of 1e−14, and computes all 20 components at each point. The analytical reference supplies V, Vz, Vxx, Vyy, Vzz, Vxxz, Vyyz and Vzzz for comparison.

The reference uses 128-digit analytical values. The default run reuses compatible entries from `results/polar_validation.mat` if available. Missing heights require the external `Tesseroid_AnalyticalPolar_vpa.m` function and its dependencies. The relative-error denominator is the absolute reference value with a realmin floor at numerical zero. Around a zero crossing, use the absolute error at the same sampled height to interpret a large relative error.

## Run locally

From this folder in PowerShell, run `.\RunPolarValidation.ps1` with Intel oneAPI, MSVC and MATLAB R2025b available. Adjust `-CompilerBin`, `-VcVars` and `-Matlab` to your installation. Use `-Smoke` for the 40-point C++ check. To regenerate the full reference, pass `-AnalyticalFolder` with the external function directory and use MATLAB Symbolic Math Toolbox.

The C++ build reads the current single-tesseroid headers in `../../C++Codes/` directly. MATLAB comparison and plotting share one entry point. Run `Test3_PolarValidation(PlotOnly=true)` to redraw the twelve profiles from the saved MAT file without compiling or recomputing the reference. For a separate directory containing the MAT file, use `Test3_PolarValidation(folder,PlotOnly=true)`.

## Results and generated files

Git contains the [statistical summary](results/polar_summary.csv). The [data inventory](../../docs/DATA_MANIFEST.csv) identifies the full C++ output and the MAT file needed for plot-only mode. A fresh full run writes the following files.

- `results/polar_cpp_results.csv` contains all 9,396 numerical observations and the eight comparison components.
- `results/polar_summary.csv` reports maximum and RMS errors, the heights of the maxima, the absolute error at the relative maximum, and relative RMS on the original 1 km grid.
- `results/polar_validation.mat` stores the geometry, samples, reference and errors used for the manuscript statistics.
- `results/polar_run.json` records the numerical run, analytical cache and SHA-256 source and output fingerprints for that run.
- `Test3_*.png` contains the field and error profiles. The error plots use asinh height spacing to show the additional points. The vertical labels remain physical heights.
