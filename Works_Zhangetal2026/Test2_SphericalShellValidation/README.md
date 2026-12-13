# Complete spherical-shell validation (Tests 6–8)

[Component errors](Results_Shell/shell_summary.csv) · [Measured times](Results_Shell/RuntimeSummary.csv) · [Input definitions](Inputs.json) · [Data inventory](../../docs/DATA_MANIFEST.csv)

## Job 11825 · 13 December 2026

All three runs completed on 40 nodes with 45 MPI ranks per node. The [run configuration](Results_Shell/RunConfig.txt) identifies the original package. The [public manifest](Cluster_Shell.sha256) covers the submission-directory version. The three historical output hashes are recorded in the timing summary. The log records the uniform-shell AVX2/FMA solver, every 1% progress threshold and 1,800 returns from MPI_Finalize at each height. Program times totalled 47.020469 s. The three job steps took 57.337 s in total.

The table gives the largest absolute error across all points and components of each order. All 3,888,000 component values were finite.

| Test | Height | Program time (s) | Potential (km² s⁻²) | First (km s⁻²) | Second (s⁻²) | Third (km⁻¹ s⁻²) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 6 | +1 km | 15.683433 | 7.0781×10⁻⁸ | 5.3433×10⁻¹² | 1.2615×10⁻¹⁴ | 6.2352×10⁻¹⁶ |
| 7 | −31 km | 15.826272 | 6.8918×10⁻⁸ | 5.5707×10⁻¹² | 1.1102×10⁻¹⁴ | 5.6921×10⁻¹⁶ |
| 8 | −15 km | 15.510764 | 6.6590×10⁻⁸ | 5.3433×10⁻¹² | 8.8818×10⁻¹⁵ | 6.6224×10⁻¹⁶ |

The maximum relative error in the potential was 2.96×10⁻¹⁴. Many derivatives vanish analytically, including all 19 derivatives in the cavity. The figures and CSV use absolute differences from the double-precision MATLAB reference. A zero in a map means that the two double-precision values agree. An independent check using the difference of two uniform solid spheres at 72-digit precision confirmed the error scales.

The maximum absolute residual of `Vxx + Vyy + Vzz` against its analytical value was 2.22×10⁻¹⁵ s⁻² outside the shell, 2.44×10⁻¹⁵ s⁻² in the cavity and 7.11×10⁻¹⁵ s⁻² in the shell material. The expected trace is zero in Tests 6 and 7 and −4π s⁻² in Test 8. Across all heights and all three axes, the largest absolute sum `Vxxi + Vyyi + Vzzi` was 4.30×10⁻¹⁷ km⁻¹ s⁻².

## Model and reproduction

A uniform shell with inner and outer radii of 6341.2 and 6371.2 km and normalized Gρ=1 uses a cell-centred global 1°×1° MMSI source grid. The observation mesh has longitudes −179.5° to 179.5° and latitudes −89.5° to 89.5° at 1° intervals. `Test2.cpp` evaluates all 20 components at all 360×180 positions for each height. The source and observation grids remain at 1° for all three heights.

| Manuscript test | Height relative to the outer radius | Observations | Work output |
| --- | ---: | ---: | --- |
| 6, exterior | +1 km | 64,800 | `ShellDirect_1km.dat` |
| 7, cavity | −31 km | 64,800 | `ShellDirect_-31km.dat` |
| 8, shell material | −15 km | 64,800 | `ShellDirect_-15km.dat` |

From `Works_Zhangetal2026/`, run `python sync_cluster.py --prepare-shell` to generate the three missing inputs from `Inputs.json` and refresh the Test2 package. This step is independent of the RunTimeTest2 and RunTimeTest3 grids.

Upload `Cluster_Shell.sha256` and its listed files to a fresh directory. From there, submit `sbatch run.pbs` with a fresh `Results_Shell/` directory. Both scalar and AVX2/FMA builds require the [continuous model](../../TLI_MMSI/README.md).

Check `TLI_SphericalShell.out` for `[MMSI] continuous model | uniform shell TLI` at each height. The [global monitor](../MUSTClusterREADME.md) reports 1% thresholds across 64,800 points, restarting at each height. Verify three `OK` rows in `RuntimeSummary.csv` before plotting.

The shell is rotationally invariant. At high latitudes or near the longitude seam the solver rotates the local frame before numerical evaluation, retaining the original output coordinates. Each point has its own constant near patch evaluated by adaptive TLI, an empty transition band and a far field evaluated with local solid harmonics. The cluster run computes each observation directly. Only the validation script uses the analytical shell solution.

This rotation explains the repeated patterns in the error maps. In job 11825, the first 90 latitude rows match the last 90 in every component. The columns at −179.5° and +179.5° also match +0.5° and −0.5°, respectively. The [polar validation](../Test3_PolarValidation/) tests the single-tesseroid kernel separately.

The Work format starts with a little-endian int32 observation count followed by 23 float64 arrays for longitude, latitude, radius and the 20 components. Latitude varies fastest in each array.

Download the three `ShellDirect_*.dat` files, `RuntimeSummary.csv` and `RunConfig.txt` from the same run into `Results_Shell/`. Verify each binary against its SHA-256 in the CSV and the submitted manifest hash against the matching `RunConfig.txt`. Keep `TLI_SphericalShell.out` beside this README.

Run `plot_shell_results` in MATLAB. The script compares all observations with the piecewise analytical solution, writes `Results_Shell/shell_summary.csv`, and exports three 20-panel figures in `Results_Shell/Figures/`. Each 4×5 figure shows global maps of the pointwise absolute errors. The three figures share an eight-band logarithmic colour scale, with exact zeros in light grey and the analytical reference shown above each panel. The CSV also records the longitude differences from the corresponding 0.5° E values.

The optional `./RunShellValidation.ps1 -OutputDir <new-directory>` builds the same source with `TLI_SHELL_SAMPLE` and runs the same uniform-shell solver on 539 sample points per height with 15 OpenMP threads. Only this local test expands the samples by symmetry. The script builds a fresh executable in the specified output directory. Use the full cluster outputs for manuscript Tests 6–8.
