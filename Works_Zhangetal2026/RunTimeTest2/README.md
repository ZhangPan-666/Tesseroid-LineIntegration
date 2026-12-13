# Test No. 13 · Global topographic-shell runtime

[Measured times](Results_RT2/RuntimeSummary.csv) · [Input definitions](Inputs.json) · [External files](../../docs/DATA_MANIFEST.csv)

## Job 11822 · 13 December 2026

All 16 cases passed on 40 nodes with 45 MPI ranks per node. The log shows 20 components for Work1 and one for Work2 at every spacing. Each case covered 0–100% and recorded 1,800 returns from MPI_Finalize. The log spans 14 min 36 s, including compilation and job steps.

| Source spacing | All 20 (s) | Vz only (s) | Time ratio (all 20 / Vz) | Vz relative L₂ difference from 0.05° |
| ---: | ---: | ---: | ---: | ---: |
| 10° | 37.189 | 3.910 | 9.51× | 3.4812% |
| 5° | 38.931 | 4.037 | 9.64× | 3.1162% |
| 2° | 37.513 | 4.185 | 8.96× | 1.9731% |
| 1° | 38.808 | 4.370 | 8.88× | 1.1331% |
| 0.5° | 28.878 | 5.479 | 5.27× | 0.5474% |
| 0.25° | 32.063 | 9.112 | 3.52× | 0.2100% |
| 0.1° | 75.673 | 43.624 | 1.73× | 0.0345% |
| 0.05° | 267.691 | 169.538 | 1.58× | Reference |
| **Total** | **556.745** | **244.255** | **2.28×** | |

The dedicated Vz runs took 56.13% less program time in total. Each combination ran once. The top panel uses separate scales for all 20 quantities (left) and Vz (right).

The 20-component time reaches its minimum at 0.5°, where the four quadrature orders fall from 5/7/8/15 to 4/5/6/10. From 0.1° to 0.05° the source cell count quadruples with fixed quadrature orders. The measured times increase by 3.54× for all 20 and 3.89× for Vz. Both modes still traverse the global source model.

## Numerical checks

All 16 output hashes match the summary. Coordinates match the inputs, all requested values are finite and the 19 unused columns of each Vz file contain NaNs.

Of 1,928,008 paired Vz values, 1,537,645 agree bit for bit, including every point at 0.25°, 0.1° and 0.05°. The largest absolute difference is 6.82 × 10⁻¹³ in scaled units and the largest relative difference is 3.33 × 10⁻¹⁵. The two paths use different derivative orders and refinement criteria. These differences measure internal agreement.

At (130° E, 10° N) and (140° E, 25° N), comparison with independent level-3 direct volume quadrature across all spacings gives a maximum relative difference of 3.93 × 10⁻¹⁰ for the 320 all-mode values and 1.98 × 10⁻¹⁴ for the 16 dedicated Vz values. These two sites provide a spot check only.

The largest absolute Laplace residual is 1.87 × 10⁻¹⁴ for the Hessian trace and 1.46 × 10⁻¹⁴ across its three derivatives, in the respective scaled units. Between 0.1° and 0.05°, Vz correlation is 0.999981. Relative L₂ differences are 0.000483% for the potential, 0.0484% for the gradient, 5.84% for second derivatives and 17.90% for third derivatives. Each independent component enters once and the denominator is the 0.05° field norm. Refinement changes the source model, so these differences include sensitivity to relief resolution.

## Run configuration

The [cluster configuration](Results_RT2/RunConfig.txt) records ICC 19.1.1 and the original package hash. Job 11822 used level 10 and AVX2/FMA. The [public manifest](Cluster_RT2.sha256) reflects the current sources and submission-directory script. Use each run's own manifest when checking package hashes.

## Geometry and files

Source spacings are 10°, 5°, 2°, 1°, 0.5°, 0.25°, 0.1°, and 0.05°. The observations use longitude `130:0.05:150`°, latitude `10:0.05:40`°, and radius `6371.2+15 km`, giving 241,001 points. The timing summaries are in `Results_RT2/`. Plotting also requires the all-component files `Results20G_*Degree.dat` and the Vz-only files `ResultsVz_*Degree.dat`. `Inputs.json` lists the ETOPO sources and input hashes.

To regenerate the eight missing parameter files, set `TLI_REFERENCE_ROOT` to the external two-dimensional Tesseroid project. MATLAB reads `Works_Zhangetal2026/RunTimeTest2/ETOPO_<spacing>Degree.dat` below that root. The lower ellipsoidal height is −20 km and scaled density is 1.

```matlab
for h = [10 5 2 1 0.5 0.25 0.1 0.05]
    PlotRunTimeTest2Vz('prepare', h, sprintf('MSIG_%g.ForPar',h))
end
```

Check the parameter files against `Inputs.json` before submission.

## Current implementation and new runs

The standalone `RunTimeTest2.cpp` provides `all20`, `vz`, output validation and an optional communication check.

All eight source spacings use the [continuous model](../../TLI_MMSI/README.md)
with weighted near-field line integrals, a point-dependent band and shared
local solid harmonics. Coarse cells are subdivided for quadrature using
the same bilinear interpolant. Both AVX2/FMA and scalar builds log
`[MMSI] continuous model | weighted TLI`. Unsupported grids stop the run.

Work2 evaluates only Vz. The near field uses first-order radial terms,
the band uses the radial gradient, and the far field projects the
Cartesian gradient onto the observation radius. The refined setting checks
Vz cancellation independently. Confirm `[MMSI] computing 1 of 20 components`
in the new log. Program time includes broadcasting, evaluation, result collection and
reordering. File input and output are excluded. The [global monitor](../MUSTClusterREADME.md)
reports 1% thresholds separately for each spacing and mode. The source
scan may advance before the first observations are complete.

Upload `Cluster_RT2.sha256` and the listed files to a new directory.
From there, submit `sbatch run.pbs` with a fresh `Results_RT2/` directory. Follow
`TLI_RuntimeTest2.out` and check for 16 `OK` rows in `RuntimeSummary.csv`.
Download the 16 data files, `RuntimeSummary.csv`, `RunTimeRecord.m` and
`RunConfig.txt` to `Results_RT2/`. Keep the job log in this directory.
Set `TLI_GEOCONTOUR_DIR` to the external map helper directory and run `PlotRunTimeTest2Vz` in MATLAB to regenerate both figures. The maps
use the dedicated Vz files and the refinement plot uses the all-20 files.

To repeat only the 0.1° and 0.05° all-20 timings with separate logs, submit `sbatch -o TLI_RT2_compare.out -e TLI_RT2_compare.err run.pbs compare`. Both runs use the full set of 241,001 observations and write their times and output hashes to `Results_RT2_compare/RuntimeSummary.csv`.

For a communication-only check, upload the manifest, source and job script. Run `sbatch run.pbs check`. It tests 3 and 241,001 points, verifies all 20 components and checks the maximum rank time with global monitoring disabled. The regular experiment omits this probe.
