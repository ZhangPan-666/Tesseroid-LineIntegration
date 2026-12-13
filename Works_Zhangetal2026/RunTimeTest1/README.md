# Test No. 12 · Single-tesseroid runtime

[Component statistics](Results_RT1/runtime_component_statistics.csv) · [Regional statistics](Results_RT1/runtime_rank_region_statistics.csv) · [LaTeX tables](Results_RT1/runtime_statistics_tables.tex)

## Job 11823 · 13 December 2026

The [run summary](Results_RT1/RuntimeSummary.csv) records a successful run on 40 nodes with 45 MPI ranks per node. The [configuration](Results_RT1/RunConfig.txt) identifies the original job. The [public manifest](Cluster_RT1.sha256) covers the submission-directory version of the script. The SHA-256 of the full timing CSV is recorded in the [data inventory](../../docs/DATA_MANIFEST.csv). The original log recorded every 1% progress threshold and all 1,800 returns from MPI_Finalize.

### Time per observation

The driver measures each component independently with two warm-up evaluations followed by ten timed evaluations. At each location it adds the 20 individual mean times. This sum measures 20 separate calls. Test No. 1 uses a joint evaluation of all 20 components.

| Region | Locations | Mean (ms) | P50 (ms) | P90 (ms) | P99 (ms) | Maximum (ms) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| All | 160,801 | 379.64 | 167.15 | 1,078.48 | 1,655.85 | 3,069.91 |
| Inside footprint | 40,000 | 615.54 | 379.75 | 1,303.94 | 1,794.85 | 3,069.91 |
| Outside footprint | 120,801 | 301.53 | 118.34 | 901.24 | 1,569.19 | 2,783.33 |

The inside mean is 2.04 times the outside mean. Second and third derivatives account for 96.85% of the cumulative mean. The largest sum occurs at 110.95° E, 30.05° N. The highest single-component mean is 901.60 ms for Vyyx at 113.35° E, 48.65° N.

### Cluster elapsed time

The slowest rank spent 1,589.16 s in the benchmark loop, including warm-up. The job step took 1,596.875 s. The monitor reported 99% at 1,006 s and 100% at 1,591 s.

The driver assigns contiguous blocks of 89 or 90 locations. Rank 1346 received 89 consecutive locations along 50.05° N, from 109.55° E to 118.35° E, close to the northern edge of the source. Multiplying the sum of that block’s per-location times by 12 gives 1,588.45 s if warm-ups cost the same as timed evaluations. This estimate agrees with the measured maximum and points to uneven computational work across ranks. The benchmark timer stops before MPI result collection and file output.

## Model and measured quantity

- Tesseroid latitude `[30,50]`°, longitude `[110,130]`°, radii `[6341.2,6371.2]` km.
- Observations at `RE+1 km`, with `RE=6371.2 km`.
- The 401 × 401 grid spans `20.05:0.1:60.05`° latitude and `100.05:0.1:140.05`° longitude for 160,801 points.
- The single-component kernel uses absolute and relative tolerances of 1 × 10⁻¹⁶.

## Reproduce the results

Upload `Cluster_RT1.sha256`, `RunTimeTest1.cpp`, `run.pbs` and `LICENSE` to a fresh submission directory. From there, submit `sbatch run.pbs` with a fresh `Results_RT1/` directory. The script builds one program for timing and CSV validation.

The [global monitor](../MUSTClusterREADME.md) counts a point after all 20 components have been timed. Follow the 1% thresholds in `TLI_RuntimeTest1.out`. Check `RuntimeSummary.csv` for `OK`, download `Results_RT1/` and save its log.

Place `RuntimeTest_LaplacePoisson_HeightPlus1km.csv` in `Results_RT1/`. Run `Analyze_RuntimeTest1` in MATLAB to regenerate the audit log, both statistics tables, the LaTeX file and the two 600 dpi figures. Use `Analyze_RuntimeTest1('audit')` or `Analyze_RuntimeTest1('plot')` for a single step. The CSV and LaTeX tables use seconds. The figures and the summary above use milliseconds. The maps use Lambert conformal conic projection and show the angular footprint of the tesseroid.
