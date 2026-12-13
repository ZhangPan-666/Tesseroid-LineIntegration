# Numerical validation and timings

The [experiment folders](../Works_Zhangetal2026/) contain the source and compact records for the 14 manuscript tests. [ESM 1](../supplementary/ESM_1.pdf) gives the distributions in Tables S1–S16. [ESM 2](../supplementary/ESM_2.pdf) describes the mathematics. See [Reproduction](REPRODUCIBILITY.md) for the inputs and commands.

## Single tesseroid

- **Test 1.** At heights of 1 and 400 km, the [largest relative differences](../Works_Zhangetal2026/Test1_GaugeDimensionalReduction/results/maximum_differences.csv) between binary64 TLI and the high-precision volume integral were `6.35e-15` and `1.84e-15` across 20 components. The corresponding high-precision line versus volume comparisons gave `5.46e-36` and `4.80e-47`. Each denominator is the larger absolute value with a floor of `1e-100`. The binary64 comparison includes input rounding and output serialization.
- **Tests 2–5.** Four [North Pole profiles](../Works_Zhangetal2026/Test3_PolarValidation/results/polar_summary.csv) compare eight quantities at 2,349 heights each with 128-digit analytical references. The largest relative discrepancy, `3.15e-9`, occurs near a zero of Vzzz for the 10 m layer at 52.745 km. The absolute discrepancy at that height is `3.02e-22` km⁻¹ s⁻².
- **Tests 9–11.** On [three grids of 160,801 points](../Works_Zhangetal2026/Test4_LaplacePoissonValidation/trace_statistics.csv), the maximum absolute Hessian-trace residual was `1.78e-15` s⁻². The maximum across its three directional derivatives was `1.11e-16` km⁻¹ s⁻². The Hessian trace uses −4πGρ at the 40,000 interior points and zero outside.

## Uniform shell

**Tests 6–8** used the uniform-shell solver on a global 1° grid at each of three radii. All 3,888,000 component values were finite. The table gives the [maximum absolute difference](../Works_Zhangetal2026/Test2_SphericalShellValidation/Results_Shell/shell_summary.csv) from the analytical shell solution over all 64,800 points and independent components of each order, with Gρ = 1 s⁻². In the cavity, all 19 analytical derivatives vanish.

| Height | Potential (km² s⁻²) | First (km s⁻²) | Second (s⁻²) | Third (km⁻¹ s⁻²) |
| --- | ---: | ---: | ---: | ---: |
| +1 km | 7.08e-8 | 5.34e-12 | 1.26e-14 | 6.24e-16 |
| −31 km | 6.89e-8 | 5.57e-12 | 1.11e-14 | 5.69e-16 |
| −15 km | 6.66e-8 | 5.34e-12 | 8.88e-15 | 6.62e-16 |

## Cluster measurements

The jobs on 13 December 2026 used 1,800 MPI ranks across 40 nodes, one thread per rank. Each configuration ran once. Program times describe the timed sections. The linked summaries also record job-step durations and output SHA-256 hashes.

| Test | Job | Workload | Program time (s) |
| --- | --- | --- | ---: |
| 6–8 | [11825](../Works_Zhangetal2026/Test2_SphericalShellValidation/Results_Shell/RuntimeSummary.csv) | Uniform shell at +1, −31 and −15 km | 15.683, 15.826, 15.511 |
| 12 | [11823](../Works_Zhangetal2026/RunTimeTest1/Results_RT1/RuntimeSummary.csv) | Separately timed TLI components, including warm-ups | 1,589.160 |
| 13 | [11822](../Works_Zhangetal2026/RunTimeTest2/Results_RT2/RuntimeSummary.csv) | Topography, totals over eight grids, all 20 and Vz only | 556.745, 244.255 |
| 14 | [11824](../Works_Zhangetal2026/RunTimeTest3/Results_RT3/RuntimeSummary.csv) | Magnetization, all ten and field vector only | 96.801, 44.779 |

**Test 12.** At each point, two warm-ups preceded ten timed calls per component. Summing the 20 individual means gave a [median of 167.15 ms and a mean of 379.64 ms](../Works_Zhangetal2026/RunTimeTest1/Results_RT1/runtime_rank_region_statistics.csv) over 160,801 points. This measures 20 separate calls. The timing CSV uses seconds.

**Test 13.** Over 241,001 points at each spacing, the largest absolute difference between joint and dedicated Vz values was `6.82e-13` in scaled units. Changing source spacing from 0.1° to 0.05° gave relative L₂ differences of 0.000483%, 0.0484%, 5.84% and 17.90% for orders zero through three. Each independent component enters once and the denominator is the finer field norm. These changes include the effect of resolving different relief.

**Test 14.** Across 241,001 points, the [absolute magnetic-gradient trace](../Works_Zhangetal2026/RunTimeTest3/Results_RT3/magnetic_trace_statistics.csv) had median `1.09e-14`, P99 `7.89e-14` and maximum `4.44e-13` pT/m. Opposing component errors can cancel in a trace. At [284 selected points](../Works_Zhangetal2026/RunTimeTest3/Results_RT3/magnetic_direct_check.csv), maximum absolute differences from direct integration were `1.49e-13` mT m for the scalar, `2.46e-11` nT for the vector and `6.18e-12` pT/m for the gradient. Those comparisons cover the sample only. The units assume volume magnetization in A/m in the north, east and outward basis.
