# Numerical method

## Homogeneous tesseroid

The positive Newtonian potential follows from a source field
`(y − x)/(2 |y − x|)` with divergence `1/|y − x|`. Adding a curl makes
the normal flux constant on each radial face. Integrating out source
radius on the other faces leaves two oriented pairs of line integrals.

```text
V = (G ρ / 2) [C₀ + I_latitude + I_longitude]
C₀ = [r₂² m(r₂) − r₁² m(r₁)] Δλ (sin φ₂ − sin φ₁)
m(a) = 1 − r²/(3a²)  for r < a
       2/3            for r = a
       2a/(3r)        for r > a
```

Here `r` is the observation radius. Cartesian Taylor coefficients
give derivatives through third order with the observation frame held
fixed. Half-angle distances, radial gaps, rationalized differences and
local series limit cancellation. The reduction is exact. The remaining
integrals are evaluated numerically.

### Quadrature and domain

- **Componentwise evaluation.** A geometric projection on the nearer
  edge of each pair supplies a split point. A cosine map clusters nodes
  there. Adaptive Gauss–Kronrod uses order 21 for narrow nearby kernels
  and 15 otherwise, with at most 10,000 evaluations and 500 intervals
  per transformed piece, subject to lower caller limits.
- **Joint near-field evaluation.** For eligible regular points, the
  array evaluator shares nodes across requested derivatives. It uses
  two-word arithmetic, a hyperbolic-sine map on narrow edges and
  Gauss–Legendre orders 24, 32, 40, 48 and 64 followed by bisection.
  Refinement stops after at most 64 updates or at the integration
  budget. The componentwise rule covers other regular geometries.
- **Separated poles.** Longitude moments are analytic. A
  double-exponential product rule integrates the radial and polar
  variables when the pole is separated from the source.
- **Material boundaries.** The open upper radial face uses an exterior
  one-sided Richardson limit. The lower face, lateral faces, edges and
  corners have no prescribed value and are rejected. Strict interior
  points include the Poisson contribution.

The default direct C++ requests are `atol = 1e-12` and `rtol = 1e-10`.
For a component estimate `I`, convergence requires the estimated error
to be at most `max(atol, max(rtol, 500 ε) |I|, 50 ε A)`, with binary64
machine epsilon `ε` and an absolute contribution scale `A`. Near a zero,
the absolute error can be more informative than the relative error.
See [API and units](API.md) for diagnostic fields.

## Continuous gridded-shell TLI-MMSI

The shell array API selects the solver once per input. The manuscript
shell experiments require a supported continuous grid. Source top
offset, thickness and material are bilinear in longitude and sine of
latitude between grid centres. The outer half-cell strips use the
nearest sample. Magnetization is first rotated to Earth-fixed Cartesian
coordinates. All three regions use this same interpolant.

For regional observations, let `Nᵢ` extend 1° on each side of point
`i` in both angles. Let `U` be the smallest rectangle enclosing the
near patches in its tile.

| Region | Evaluation |
| --- | --- |
| Near patch `Nᵢ` | Split at interpolation knots. Correct the mean interfaces and material using slopes, variances and covariances. Evaluate weighted line integrals and extrapolate four subdivision levels. |
| Band inside `U` outside `Nᵢ` | Use angular Gauss quadrature and shared radial moments on intervals with half-width at most one eighth of the midpoint distance. |
| Shell outside `U` | Integrate the coefficients of four local solid-harmonic expansions by source quadrature. Differentiate the regular harmonics in Cartesian coordinates. |

Gravity tiles hold up to 7 × 7 observations and magnetic tiles up to
11 × 11. Up to 3 × 3 tiles share the outer two expansions. Full runs
require source derivatives through order three. Gravity `Vz` needs
order one and magnetic vector or axis output needs order two.

At the default resolution, gravity repeats the near calculation on a
finer tile if a tested component's separate near or remaining peak
exceeds 128 times its combined peak. The full run checks the ten third
derivatives and the dedicated run checks `Vz`. These runs can refine
different tiles. Steep magnetic interfaces trigger extra subdivision.

For a **uniform 1° shell**, each tile has a single observation and the
band vanishes. One constant-tesseroid TLI calculation covers the near
patch, including the material term when appropriate. The two inner
expansions are centred at the observation and need only the requested
derivative order. Analytic shell values serve as independent checks.

### Scope and accuracy

Other production inputs and single-point shell calls use a general
solver with central-cell TLI, aggregated nearby grid lines and adaptive
surface quadrature in four outer rectangles. `AbsTol` and `RelTol`
control adaptive quadrature on this path. The regional continuous
solver uses resolution levels, quadrature orders and expansion degrees.
Neither the requested tolerances nor the level number bound the total
field error.

Source interpolation, panel approximation, quadrature, expansion
truncation and round-off can all affect a comparison. Harmonic errors
can pass every zero-trace check. Compare individual components against
independent integration of the same source model. The
[shell guide](../TLI_MMSI/README.md) lists supported grids, orders and
validation samples.
