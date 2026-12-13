# Current source on main

Use the Git commit hash to identify the code used for a calculation. The [build guide](docs/BUILD.md) lists the available targets and the six local CTest checks.

## Numerical changes

- The homogeneous-tesseroid implementation evaluates the one-dimensional boundary formulation with stable distance expressions, shared near-field quadrature nodes and component selection. MATLAB and file drivers can request an individual component or the vector.
- For supported gridded shells, TLI-MMSI uses weighted boundary integration near the observation, radial moments in the transition band and local solid-harmonic expansions in the far field. The uniform-shell validation uses the constant-source specialization.
- Dedicated gravity Vz and magnetic vector or single-axis paths restrict the derivative calculations to the requested quantities. See [TLI-MMSI](TLI_MMSI/README.md) for the applicable geometries and input conventions.

## Experiments and data

[Works_Zhangetal2026](Works_Zhangetal2026/) contains local dimensional-reduction, polar and trace validations. Test2 and RunTimeTest1–3 each have a standalone C++ source, a checksum manifest and a Slurm script that runs from its upload directory. A separate monitor reports overall progress without MPI messages.

[ESM 1](supplementary/ESM_1.pdf) presents figures and statistical summaries. [ESM 2](supplementary/ESM_2.pdf) describes the derivations and numerical implementation. The repository includes code and compact experiment summaries. The [data manifest](docs/DATA_MANIFEST.csv) identifies separately stored inputs and raw results. Reproducing the full experiments requires those inputs or their documented generators.
