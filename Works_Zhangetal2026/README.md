# Manuscript experiments

These folders retain experiment sources and small summaries for the Zhang–Du tesseroid line-integration manuscript. Large numerical arrays are distributed in a separate data ZIP.

See [the reproduction guide](../docs/REPRODUCIBILITY.md) for dependencies, working directories, rebuild commands and the distinction between archived results and newly executed checks. See [the method guide](../docs/METHOD.md) for the current hybrid algorithm.

| Folder | Experiment |
| --- | --- |
| Test1_GaugeDimensionalReduction | Independent high-precision 3D / 2D / 1D comparisons for 20 components at two exterior points |
| Test2_SphericalShellValidation | Complete homogeneous shell, three radial regimes |
| Test3_PolarValidation | Four source geometries on the exact polar axis |
| Test4_LaplacePoissonValidation | Trace and differentiated trace residuals |
| RunTimeTest1 | Single-tesseroid MPI timing |
| RunTimeTest2 | Global topographic-shell timing |
| RunTimeTest3 | Global magnetization-shell timing |
| RTT4 | 20-component MPI smoke checks and terrain-shell scheduling comparisons |
| RTT5 | Communication-only MPI diagnostics |
| Analysis | Statistics recomputed from archived validation arrays |

The snapshot lacks an exact source-version link for some archived runs. Those arrays remain historical research data. Global source models, resampling provenance and several external plotting/reference dependencies are not contained in the original requested directory. The package does not claim all experiments are self-contained.

## Slurm runs

RunTimeTest1–3, Test2, RTT4 and RTT5 each have their own job script and source files. Upload the contents of the chosen directory to the working directory in its Slurm directives and run `sbatch run.pbs`. For packages with external model or observation inputs, use the exact filenames and SHA-256 values in that directory's `Cluster*.sha256`. Large model binaries are distributed separately. RTT5 requires only its own communication-test files. [Numerical verification](../Tests/numerical_stability.md)

The four production MPI experiments statically partition observations and report rank 0 local progress. See the [cluster operating notes](MUSTClusterREADME.md) for submission and completion checks.
