# TLI-MMSI

The array interfaces in `_tesseroid_MSI.h` select the solver once per
input. [Works](../Works_Zhangetal2026/README.md) requires the continuous
model for all MMSI experiments, including the scalar builds. Unsupported
input stops the run. Standalone production callers also have a general
solver for other geometries.

## Regional observations

Use a global, cell-centred grid with equal angular increments in longitude
and latitude. The longitude count is even, from 36 to 7,200, and the
latitude count is half as large. Radii satisfy
6276.2 km ≤ lower ≤ upper ≤ 6385.2 km.

- RunTimeTest2 uses unit density at 10°, 5°, 2°, 1°, 0.5°, 0.25°, 0.1°
  and 0.05°. RunTimeTest3 uses finite magnetization vectors at 0.25°.
- Observations form a rectangle at 6386.2 km within 130°–150° E and
  10°–40° N. Both coordinates increase in 0.05° steps, latitude first.
  Rectangular subsets and partial tiles are supported.

The source is bilinear in longitude and sine of latitude between samples.
The outer half-cell strips use nearest samples. Magnetization is rotated to
Cartesian coordinates before interpolation. All regions use the same
interfaces and material values. For coarse grids, the solver splits the
source integration panels into pieces at most 1° wide in both angles
before assigning the harmonic layers. Every piece retains the original
cell interpolant.

For each observation let N extend 1° on each side in both angles. U is
the smallest rectangle enclosing the near patches in its tile.

| Domain | Evaluation |
| --- | --- |
| N | Split at interpolation knots. Use slope and covariance corrections, weighted one-dimensional TLI boundary integrals and four-level extrapolation. |
| U minus N | Integrate the remaining band with shared radial moments and angular Gauss quadrature. |
| Shell outside U | Build four groups of local solid-harmonic coefficients and differentiate the expansion in Cartesian coordinates. The two outer groups share a centre across tiles. |

Gravity tiles contain up to 7×7 points and magnetic tiles up to 11×11.
Up to 3×3 tiles share a batch. MPI partitions tiles across ranks. A rank
builds the coefficients for each batch it touches and rank 0 restores the
input order. The full gravity run checks cancellation in third derivatives. A Vz run
checks cancellation in Vz alone. Both use a factor of 128 at level 10.
Steep interfaces also trigger extra subdivision for magnetic fields. The far coefficients
still require source quadrature.

## Uniform shell

Test2 uses the same partition for a 1° global source grid with constant
interfaces and unit density. All observations share one radius in
[6276.2, 6386.2) km away from both interfaces. The three Test2 cases
sample the exterior, cavity and shell material. Each cluster case
evaluates all 64,800 points numerically.

Only a uniform shell permits the following rotations. Near the seam
(|longitude| > 178.5°) the longitude is reduced by the nearest multiple
of 180°. At |latitude| > 45° the meridian frame is rotated by the nearest
multiple of 90° in latitude. These rotations preserve the local axes
relative to the observation. The output retains the original coordinates.

Each tile contains one point, so U = N and the band vanishes. The slopes
and covariance terms are zero. One adaptive constant-tesseroid TLI
evaluation covers N, including the interior term in the material. The
two inner harmonic expansions need only degree 3 for all outputs or degree 1 for Vz because derivatives are
evaluated at the expansion centre. Up to three consecutive points, 1°
apart on the same rotated meridian, share the two outer expansions.

## Harmonic layers and quadrature

The distance classifier uses chord lengths between the panel midpoint
projected to the observation sphere and the expansion centre. The two
outer layers start at 2,600 and 900 km from the group centre. The ring
starts at 400 km from the tile centre. The innermost layer excludes U.
Regional tiles use degrees 20 and 30 for the ring and innermost layer.
For the shared layers the degree is
$k+\lceil14\log(10)/\log(1/\gamma)\rceil$. Here $k$ is the highest
derivative order of the source potential required by the output. It is
3 for either full field, 1 for gravity Vz, and 2 for the magnetic vector
or a single magnetic axis. The ratio is
$\gamma=\max(10^{-4},b/d)$, where $b$ bounds the group radius in km and
$d$ is 2,400 or 700 km, respectively.

Each pair below gives the angular Gauss order per direction and the
radial order. The band column is the angular order for regional grids.

| Source spacing | Outer | Middle | Ring | Inner | Band |
| --- | ---: | ---: | ---: | ---: | ---: |
| Gravity > 0.5° | 5/4 | 7/5 | 8/6 | 15/9 | 15 |
| Gravity > 0.25° to 0.5° | 4/4 | 5/5 | 6/6 | 10/9 | 10 |
| Gravity > 0.1° to 0.25° | 3/3 | 4/4 | 5/6 | 7/9 | 7 |
| Gravity 0.05° to 0.1° | 3/3 | 3/4 | 4/6 | 5/9 | 5 |
| Magnetic 0.25° | 3/3 | 4/4 | 5/4 | 6/7 | 7 |

## General production inputs

Outside Works, unsupported grids and single-point API calls use adaptive
central-cell TLI, aggregated grid-line integrals in the remaining near
patch and radial reduction followed by adaptive surface quadrature in
four outer rectangles. Each rectangle allows up to 500 applications of
the embedded 14×14 rule. `AbsTol` and `RelTol` control adaptive quadrature
on this path.

## Build and output

On a homogeneous Linux allocation, `make` uses Intel MPI and selects
`-march=core-avx2` when the build CPU advertises AVX2 and FMA.
Use `make -B SIMD=` for a portable scalar build of the same solver.
The regional near-field default is
`TLI_MMSI_DIGITS=10` (refined). Use `make -B DIGITS=8` for the regular
setting. These are empirical resolution settings. Neither one guarantees
a pointwise error bound. See [the derivation, §7.3](../supplementary/ESM_2.pdf)
and [the reference checks](../docs/VALIDATION.md).

| File pair | Work1 | Work2 |
| --- | --- | --- |
| `MSIG.ForPar` → `ResultG.dat` | 20 gravity components | Vz |
| `MSIM.ForPar` → `ResultM.dat` | 10 magnetic quantities | Vector, Vx, Vy or Vz |

Work2 computes and collects only the requested outputs and writes NaN in
the other columns. Gravity Vz uses a radial first derivative. A magnetic
axis uses the corresponding row of the Hessian contracted with all three
source magnetization components. The vector uses all six independent
Hessian entries. Far-field coefficients are built from the same source
model. A local projection requires all three Cartesian gradient entries.

`Work2_MagnetizationShellIntegrationVectorMPI` accepts `vector` (default),
`vx`, `vy` or `vz`. For example, `WORK_SELECTION=4 sbatch run.pbs vz`
runs the radial magnetic component. The array interfaces select output
from the non-null pointers on rank 0. Supply the full set, gravity Vz,
the three magnetic vector entries or a single magnetic axis. All ranks
use the same selection.

Magnetic output contains raw contractions
q, qᵢ and qᵢⱼ. The plotting script applies the physical conversion once.
The maximum elapsed time across MPI ranks includes array broadcasts,
evaluation, collection and ordering. Input and output file I/O are excluded.

## Local regression checks

The numerical checks use subsets of the prepared inputs. They do not
establish an error bound for every observation or measure cluster time.

- For gravity, two points (130° E, 10° N and 140° E, 25° N) at each of
  eight spacings were compared with independent direct 3D quadrature.
  The largest of 320 absolute differences divided by the peak magnitude
  of the same computed component in its 7×7 tile was 7.72×10⁻¹¹.
- For the dedicated Vz kernel the largest relative difference from direct
  volume quadrature at those two sites across eight grids was 2.14 × 10⁻¹⁴.
  The two modes can refine different tiles. Over eight 7×7 samples the
  maximum absolute Vz difference from Work1 was 3.98 × 10⁻¹³.
- In four-rank MPI tests, magnetic vector and individual axis runs matched
  the corresponding Work1 columns bitwise at 156 points. A separate 33×33
  test gave a maximum absolute vector difference of 5.55 × 10⁻¹⁷ in raw
  output units with the derivative-dependent expansion degrees.
- The local shell test evaluated 539 points at each of three heights.
  The largest absolute Laplace or Poisson residual was 5.33×10⁻¹⁵
  for normalized Gρ = 1. Independent component checks against the
  analytical solution gave maximum absolute differences of 5.13×10⁻⁸
  in potential and 4.15×10⁻¹², 8.89×10⁻¹⁵ and 5.23×10⁻¹⁶ in derivatives
  of orders one, two and three, respectively.
