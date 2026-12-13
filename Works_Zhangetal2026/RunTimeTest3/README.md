# Test No. 14 · Magnetic-shell runtime

[Measured times](Results_RT3/RuntimeSummary.csv) · [Trace analysis](magnetic_trace_analysis.md) · [Direct integration checks](Results_RT3/magnetic_direct_check.csv)

## Job 11824 · 13 December 2026

Both cases completed on 40 nodes with 45 MPI ranks per node. The
[run configuration](Results_RT3/RunConfig.txt) identifies the original package.
The [public manifest](Cluster_RT3.sha256) covers the submission-directory version.
The log records level 10 of the continuous weighted TLI model with AVX2/FMA,
all 1% progress thresholds and 1,800 returns from MPI_Finalize in each case.

| Mode | Output | Components | Program time (s) | Job step (s) |
| --- | --- | ---: | ---: | ---: |
| Work1 | Potential, field and gradient | 10 | 96.801185 | 101.598 |
| Work2 | Field vector | 3 | 44.778726 | 48.248 |

Computing the three axes together took 53.74% less program time than
computing all ten components (2.16× speedup). The largest absolute
differences between the two runs were 1.11×10⁻¹⁴, 5.55×10⁻¹⁵ and
5.55×10⁻¹⁵ nT for Bx, By and Bz. The seven unused columns in Work2
contain NaN at all 241,001 points.

The [absolute trace residual](Results_RT3/magnetic_trace_statistics.csv)
had a median of 1.09×10⁻¹⁴ and a maximum of 4.44×10⁻¹³ pT/m.
Independent direct integration at 284 sites gave maximum absolute
differences of 1.49×10⁻¹³ mT m for the potential, 2.46×10⁻¹¹ nT for the
field and 6.18×10⁻¹² pT/m for the gradient. These differences describe
the sample. The physical units depend on the input assumptions below.

## Model and parameter file

The [input record](Inputs.json) describes a 1440 × 720 global source
grid at 0.25° and 241,001 observation points at 6386.2 km. The points
span 130°–150° E and 10°–40° N at 0.05° spacing. Source columns are
upper radius, lower radius and the three magnetization components.
The [data inventory](../../docs/DATA_MANIFEST.csv) lists `MSIM.ForPar`,
`Results_RT3/ResultM.dat` and `Results_RT3/ResultVectorM.dat` separately
from the compact files in Git.

To generate a missing input, set `TLI_REFERENCE_ROOT` to the external
two-dimensional Tesseroid project containing
`Applications/Magnetic/7-VIMModel.dat`. In MATLAB run
`PlotRunTimeTest3Magnetic('prepare','MSIM.ForPar')` in this directory.
Verify the file against the manifest.

## Scalar sign and conditional unit conversion

For Cartesian magnetization components `Mⱼ`, let `I[Mⱼ]` be the integral
of `Mⱼ/distance` over the source. The raw scalar is
`q = Σⱼ ∂ⱼ I[Mⱼ]`, with `qᵢ = ∂ᵢ q` and `qᵢₖ = ∂ₖ∂ᵢ q`.
For `U = −μ₀/(4π) q` and `B = −grad U`, the plotting script uses
the following conversions with nominal `μ₀/(4π) = 10⁻⁷`.

| Raw quantity | Factor | Display unit |
|---|---:|---|
| scalar q | **-0.1** | mT m |
| field q_i | +100 | nT |
| gradient q_ik | +100 | pT/m |

These factors assume radii in km and **volume magnetization in A/m in the
source north/east/outward basis**. The adapter's source rotation has this
basis, including the outward radial third axis. Applying these factors does
not establish that the archived upstream source arrays satisfy those
assumptions.

## Reproduce the maps and audit

1. Place `ResultM.dat` and its matching `RunTimeRecord.m` under
   `Results_RT3/`. Set `TLI_GEOCONTOUR_DIR` to the directory containing
   the external map helpers, boundary data and MAT files used by
   [the MATLAB script](PlotRunTimeTest3Magnetic.m). Run
   `PlotRunTimeTest3Magnetic` to generate `Results_RT3/fig9.png`.
2. The optional [conversion audit](AuditMagneticConventions.py)
   requires NumPy, mpmath, Pillow, the plot, both binary outputs, the
   original model and the external two-dimensional project files.
   It verifies the local upload manifest against the job's `RunConfig.txt`.
   Use a matched run and package. A refreshed manifest cannot authenticate
   an earlier run.
3. The [component ranges](Results_RT3/magnetic_conversion_audit.csv)
   show the effect of the scalar sign convention. The
   [trace analysis](magnetic_trace_analysis.md) includes a separate
   componentwise comparison against direct integration.

## New cluster run

The prepared 0.25° grid uses the [continuous model](../../TLI_MMSI/README.md)
at the refined setting. AVX2/FMA and scalar builds both log
`[MMSI] continuous model | weighted TLI`. Unsupported inputs stop the run.
By default Work2 computes the three vector components together. Each magnetic axis
uses all three source magnetization components and the corresponding
second derivatives of the gravity kernel. No third derivatives are needed.
The raw output requires the conversion above.

Upload `Cluster_RT3.sha256` and the listed files to a fresh directory.
From there, submit `sbatch run.pbs` with a fresh `Results_RT3/` directory. The script
compiles `RunTimeTest3.cpp` once for `all10` and `vector`. The [global monitor](../MUSTClusterREADME.md)
reports 1% thresholds across 241,001 observations in `TLI_RuntimeTest3.out`
for each mode.

Check both rows of `RuntimeSummary.csv` for `OK`. Download `ResultM.dat`,
`ResultVectorM.dat`, `RuntimeSummary.csv`, `RunTimeRecord.m` and `RunConfig.txt`
into `Results_RT3/`. Keep the job log with this README.

For separate magnetic-axis timings, the same upload also supports the
following commands. The standard two-case run remains unchanged.

| Submission | Computation | Results |
| --- | --- | --- |
| `sbatch run.pbs axes` | Three independent runs in Vx, Vy, Vz order | `Results_RT3_axes/` |
| `sbatch run.pbs vx` | Vx | `Results_RT3_vx/` |
| `sbatch run.pbs vy` | Vy | `Results_RT3_vy/` |
| `sbatch run.pbs vz` | Vz | `Results_RT3_vz/` |

Each axis run logs `computing 1 of 10 components`. It writes one finite
field column in `Result_vx.dat`, `Result_vy.dat` or `Result_vz.dat` and NaN in
the other nine. Use the mode column in `RuntimeSummary.csv` to identify
each timing. The plot reads only the standard `Results_RT3/` directory.
