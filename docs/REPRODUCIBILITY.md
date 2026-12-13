# Reproducing the manuscript experiments

Start in a clean checkout of `main`. [Works_Zhangetal2026](../Works_Zhangetal2026/) contains the experiment programs, plotting scripts and small result tables. Use [ESM 1](../supplementary/ESM_1.pdf) for figures and distributions and [ESM 2](../supplementary/ESM_2.pdf) for the method. [Validation](VALIDATION.md) summarizes the recorded runs.

[DATA_MANIFEST.csv](DATA_MANIFEST.csv) lists repository-relative paths, byte counts and SHA-256 digests for large inputs and outputs omitted from Git. To reuse an available file, put it at the listed path and compare its hash. To regenerate results, use a separate working copy so that the analysis scripts can write new summaries. Record the commit, input hashes, compiler flags, MPI configuration and run logs. Timing, floating-point results and file hashes can vary across systems.

## Local experiments

Use the corresponding subdirectory of `Works_Zhangetal2026` for each test. The local C++ scripts target Windows x64 with Intel oneAPI and Visual Studio C++ tools. The analysis scripts were used with MATLAB R2025b.

**Test 1** — In [Test1_GaugeDimensionalReduction](../Works_Zhangetal2026/Test1_GaugeDimensionalReduction/), run these commands in the Intel x64 compiler environment.

```sh
python -m pip install -r requirements.txt
python -B test1.py --self-test
python -B test1.py --production
python -B test1.py
python -B test1.py --plot-only
```

The production step builds a binary64 driver with `icx-cl`. The default run computes all three reference routes at 28, 40 and 52 decimal digits for both heights. Use `--workers 4` to reduce the default 15 processes. The default output directory is `reproduction/`.

**Tests 2–5** — In [Test3_PolarValidation](../Works_Zhangetal2026/Test3_PolarValidation/), use `.\RunPolarValidation.ps1 -Smoke` for a 40-point C++ check. For all four profiles, run `.\RunPolarValidation.ps1 -AnalyticalFolder <folder>` with the external `Tesseroid_AnalyticalPolar_vpa.m` and its dependencies in that folder. This step requires Symbolic Math Toolbox. Override `-CompilerBin`, `-VcVars` and `-Matlab` as needed. With a matching `results/polar_validation.mat`, use `Test3_PolarValidation(PlotOnly=true)` in MATLAB to redraw the profiles.

**Tests 9–11** — In [Test4_LaplacePoissonValidation](../Works_Zhangetal2026/Test4_LaplacePoissonValidation/), restore the three `TFG_*.ForPar` files or create them in MATLAB.

```matlab
[lon,lat] = meshgrid(100.05:0.1:140.05,20.05:0.1:60.05);
n = numel(lon);
for h = [1 -31 -15]
    file = sprintf('TFG_%dkm.ForPar',h);
    assert(~isfile(file))
    fid = fopen(file,'w','ieee-le');
    fwrite(fid,[1e-16 1e-16],'double');
    fwrite(fid,1,'int32');
    fwrite(fid,[30 50 110 130 6341.2 6371.2 1],'double');
    fwrite(fid,n,'int32');
    fwrite(fid,[lon(:) lat(:) (6371.2+h)*ones(n,1)],'double');
    fclose(fid);
end
```

Run `.\RunTraceValidation.ps1 -MatlabExe <matlab.exe> -OutDir <new-directory>` in PowerShell. It compiles the driver, evaluates all three heights with 15 OpenMP threads and calls `AnalyzeLaplaceError`. Set `TLI_ONEAPI_ROOT` if the compiler installation uses a different location.

## Cluster experiments

Run `python sync_cluster.py --check-sources` from `Works_Zhangetal2026` to check the four standalone C++ programs and their manifests without the large arrays. Run `python sync_cluster.py --prepare-shell` there to create the three uniform-shell inputs from `Inputs.json`. Test 12 builds its grid internally.

Tests 13 and 14 need external source grids. Set `TLI_REFERENCE_ROOT` to the root of the companion two-dimensional integration project. Set `TLI_GEOCONTOUR_DIR` to the directory containing `SAGP_Contour.m` and the mapping resources used by the MATLAB plots. The mapping helpers, boundary data and upstream model grids are external dependencies.

- **Test 13.** The input generator reads `Works_Zhangetal2026/RunTimeTest2/ETOPO_<spacing>Degree.dat` under `TLI_REFERENCE_ROOT`. Each resampled table contains longitude and latitude in degrees and height in kilometres, with latitude varying fastest. In MATLAB, from `RunTimeTest2`, run the following loop.

```matlab
for h = [10 5 2 1 0.5 0.25 0.1 0.05]
    PlotRunTimeTest2Vz('prepare',h,sprintf('MSIG_%g.ForPar',h))
end
```

- **Test 14.** In `RunTimeTest3` run `PlotRunTimeTest3Magnetic('prepare','MSIM.ForPar')` in MATLAB. The source `Applications/Magnetic/7-VIMModel.dat` has 1,440 × 720 rows and nine columns. The writer selects columns 6, 5, 7, 8 and 9 for the upper radius, lower radius and magnetization components. The optional `AuditMagneticConventions.py` also reads upstream magnetization files and the original two-dimensional Test 14 inputs and output.

Compare the generated files with `Inputs.json`. With all inputs present, run `python sync_cluster.py --check` from `Works_Zhangetal2026`. A different resampling, input order or rounding can change the hashes. Treat such a model as a separate experiment.

For each experiment, upload its `Cluster_*.sha256` and all files listed in it to an empty Slurm working directory. Preserve file bytes and LF endings. From that directory run `sha256sum --check Cluster_*.sha256` and then `sbatch run.pbs`. The default allocation is 40 nodes × 45 ranks, with one thread per rank and Intel MPI via PMI-2. Use `sbatch` options to adapt the partition or allocation. The job builds the executable and runs all cases without Python on the cluster.

| Tests | Experiment | Result directory | Expected `OK` rows | MATLAB analysis |
| --- | --- | --- | ---: | --- |
| 6–8 | `Test2_SphericalShellValidation` | `Results_Shell` | 3 | `plot_shell_results` |
| 12 | `RunTimeTest1` | `Results_RT1` | 1 | `Analyze_RuntimeTest1` |
| 13 | `RunTimeTest2` | `Results_RT2` | 16 | `PlotRunTimeTest2Vz` |
| 14 | `RunTimeTest3` | `Results_RT3` | 2 | `PlotRunTimeTest3Magnetic` |

Check `RuntimeSummary.csv` for the expected cases and verify each output against its `sha256` column. Copy the results into the corresponding experiment directory, including `RunConfig.txt` and any `RunTimeRecord.m`, then run the listed MATLAB command. The source grids in Tests 13 and 14 are global. Their 241,001 observation points span 130°–150° E and 10°–40° N at 0.05° spacing and radius 6,386.2 km.

## Interpreting the records

The packaged `RunConfig.txt` files describe the measured jobs. The public scripts use portable working directories, so their manifest hashes differ from the submitted packages. Job 11822 also predates edits to polar evaluation and the scope of a C++ constant. Compare hashes within the same run.

Test 12 CSV times use seconds. Tables S12–S13 convert them to milliseconds. The Test 13 refinement metrics compare the stacked independent components of each order with the 0.05° output. In Test 14 sum the three raw diagonal terms before multiplying by 100 for pT/m. The ten map factors are −0.1 for the scalar and +100 for each vector and gradient entry. The [direct-check CSV](../Works_Zhangetal2026/RunTimeTest3/Results_RT3/magnetic_direct_check.csv) contains the reference values and signed differences at 284 sites. Those checks are separate from the two timed runs.
