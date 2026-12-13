# API, coordinates and units

## Single tesseroid

Include [`_TLI_estimate.h`](../C++Codes/_TLI_estimate.h) from `C++Codes/`.
This example uses radians, metres, kg/m³ and the default SI
`gravitational_constant = 6.67430e-11`.

```cpp
Tesseroid::Prism p{0.1, 0.11, 0.2, 0.21, 6341200., 6371200., 2670.};
Tesseroid::Point x{0.105, 0.205, 6400000.};
Tesseroid::EstimateOptions options;
auto all = Tesseroid::estimate_all(p, x, options);
Tesseroid::EstimateInfo info;
double vz = Tesseroid::estimate(Tesseroid::Component::Vz, p, x, options, &info);
```

- Supply finite `Prism{lat1,lat2,lon1,lon2,r1,r2,density}` and
  `Point{latitude,longitude,radius}`. Density can be signed.
- Use geocentric latitudes in [−π/2, π/2], increasing source bounds,
  `−π ≤ lon1 < lon2 ≤ π`, `−π ≤ longitude < π`, `0 < r1 < r2` and
  `radius > 0`. Split sources crossing the antimeridian.
- `estimate_all_degrees` accepts degrees and normalizes observation
  longitude. It retains the same gravitational constant as `estimate_all`.
- Check `EstimateInfo::converged` for each output. The other fields are
  `component`, `value`, `error` (estimated absolute quadrature error),
  `absolute` (absolute contribution scale), `integral_evaluations`,
  `intervals` and `milliseconds`. Joint calls share work across outputs.
  See [quadrature and boundary conventions](METHOD.md).

The fixed local Cartesian axes are x north, y east and z radially
outward. Use longitude zero for the reference meridian at an exact
pole. With positive Newtonian potential and gravity `grad(V)`, the
interior Hessian trace in homogeneous material is `−4πGρ`.

## Output order

Positions are one-based. Symmetry of mixed partials permits the aliases
shown below. Account for the column permutation when comparing arrays.

| Position | Canonical `estimate_all` | MATLAB / Work / public shell output |
| --- | --- | --- |
| 1 | V | V |
| 2 | Vx | Vx |
| 3 | Vy | Vy |
| 4 | Vz | Vz |
| 5 | Vxx | Vxx |
| 6 | Vxy | Vxy |
| 7 | Vxz | Vyy |
| 8 | Vyy | Vzx (= Vxz) |
| 9 | Vyz | Vzy (= Vyz) |
| 10 | Vzz | Vzz |
| 11 | Vxxx | Vxxx |
| 12 | Vxxy | Vxxy |
| 13 | Vxxz | Vxxz |
| 14 | Vxyy | Vxyz |
| 15 | Vxyz | Vyyx (= Vxyy) |
| 16 | Vxzz | Vyyy |
| 17 | Vyyy | Vyyz |
| 18 | Vyyz | Vzzx (= Vxzz) |
| 19 | Vyzz | Vzzy (= Vyzz) |
| 20 | Vzzz | Vzzz |

Magnetic output uses the first ten public column names. The entries are
the scalar contraction `S`, three vector entries `Fᵢ` and six independent
gradient entries `Hᵢₖ` in the same index order. Supply magnetization in
the source-centred north, east and up frame.

## Array, MATLAB and file interfaces

The ordinary C++ `Tesseroid_GravityEstimate` and
`Tesseroid_MagneticEstimate` functions and their `OpenMP` and `MPI`
variants compute the columns with non-null output pointers. For MPI,
supply input arrays on every rank. Rank 0 selects and receives the
output columns. The ordinary Work executables accept an optional
component name, `vector` or `all` (default).

MATLAB takes full real double matrices in degrees and one consistent
length unit. Both tolerances must be finite nonnegative double scalars.

| Argument | Shape | Columns |
| --- | --- | --- |
| Gravity model | N × 7 | lat1, lat2, lon1, lon2, r1, r2, density |
| Magnetic model | N × 9 | lat1, lat2, lon1, lon2, r1, r2, Mx, My, Mz |
| Observations | M × 3 | latitude, longitude, radius |

```matlab
vz = Tesseroid_GravityEstimate(gravity, points, AT, RT, 'Vz');
[fx,fy,fz] = Tesseroid_MagneticEstimateP(magnetic, points, AT, RT, 'vector');
```

Without a fifth argument, the number of left-hand outputs selects that
many leading public columns. A named component requires one output,
`'vector'` requires three and `'all'` requires 20 or 10. The `P`
wrappers request OpenMP. The MEX gateway checks requested derivatives,
raises an error on nonfinite estimates and warns on finite results that
miss tolerance. Ordinary Work files omit convergence diagnostics.

## Gridded shells

Include [`_tesseroid_MSI.h`](../TLI_MMSI/_tesseroid_MSI.h) in a
separate executable from ordinary TLI. Both header sets define
variants in the same namespace. The `Tesseroid::MassShellIntegration`
and `Tesseroid::MagnetizationShellIntegration` functions have serial,
`OpenMP` and `MPI` forms. Pass upper radii before lower radii. Grid
limits are cell centres. Latitude varies fastest, with C++ offset
`i_lon * NumLat + i_lat` and MATLAB shape `NumLat × NumLon`.

Use non-null output pointers for the complete field, gravity `Vz`,
the magnetic vector or one magnetic axis. In MPI, all ranks supply
matching grid metadata and counts. Rank 0 supplies the source and
observation arrays and selects the output columns. The shell Work1
drivers compute full fields. Work2 gravity computes `Vz`. Work2
magnetization accepts `vector` (default), `vx`, `vy` or `vz`.

The [shell guide](../TLI_MMSI/README.md) specifies continuous-model
geometry, kilometre radii and resolution settings. Other production
geometries use the general solver. Builds with `TLI_MMSI_REQUIRED`
reject unsupported geometry. Single-point shell calls use the general
solver. Neither shell interface returns per-component error estimates.

## Physical units

The ordinary array, MATLAB, Work and shell interfaces use **degrees
and G = 1**. For raw gravity output with density in kg/m³ and lengths
in km, multiply by `G_SI × 1000^(2−n)` for derivative order `n` to
obtain SI values. The direct C++ example above already returns SI units.

| Order | SI unit | Further conversion from SI |
| --- | --- | --- |
| 0 | m²/s² | — |
| 1 | m/s² | ×10⁵ for mGal |
| 2 | s⁻² | ×10⁹ for E |
| 3 | m⁻¹ s⁻² | ×10¹² for E/km or ×10¹⁵ for mE/km |

For magnetization component `Mⱼ`, let `I[Mⱼ]` be the volume integral of
`Mⱼ/distance`. Raw outputs are `S = Σⱼ ∂ⱼ I[Mⱼ]`, `Fᵢ = ∂ᵢ S` and
`Hᵢₖ = ∂ₖ Fᵢ`. For `C = μ₀/(4π)` in consistent SI units, magnetic
potential is `−C S`, field is `C Fᵢ` and field gradient is `C Hᵢₖ`.
With km lengths, magnetization in A/m and nominal `C = 10⁻⁷`, apply
these factors directly to the raw outputs once.

| Quantity | Factor | Display unit |
| --- | ---: | --- |
| Potential | −0.1 | mT m |
| Field | 100 | nT |
| Gradient | 100 | pT/m (equivalently nT/km) |

## Binary files

Counts are 32-bit integers. Other entries are doubles. Each column
is stored contiguously in native byte order. Binary observations are
**longitude, latitude, radius**. The C++ array and MATLAB argument
order is latitude, longitude, radius.

- Ordinary `TFG.ForPar` or `TFM.ForPar` contains `AT, RT`, model count,
  the seven or nine model columns above, observation count and three
  observation columns.
- Shell `MSIG.ForPar` or `MSIM.ForPar` contains
  `AT, RT, lon_first, lon_last, lat_first, lat_last, dlon, dlat`,
  `NumLon, NumLat`, then `R2, R1, rho` or `R2, R1, Mx, My, Mz`,
  observation count and three observation columns.
- Results (`Result_TFG.dat`, `Result_TFM.dat`, `ResultG.dat` or
  `ResultM.dat`) contain observation count, three observation columns
  and all 20 or 10 public columns. Selective runs fill unused columns
  with NaN.
