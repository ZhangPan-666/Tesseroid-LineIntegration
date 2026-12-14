import TLI.Radial

/-! The endpoint-regular coefficient of the divergence-preserving correction. -/

noncomputable section

open Filter
open scoped Topology

namespace TLI

def gauge (r a c : ℝ) : ℝ :=
  let d := distance r a c
  if r < a then
    2 * a * r * (r ^ 2 - a ^ 2 + a * d) / (3 * ((a + d) ^ 2 - r ^ 2))
  else if a < r then
    2 * a ^ 2 * (r * d + 2 * (r ^ 2 - a ^ 2)) / (3 * ((r + d) ^ 2 - a ^ 2))
  else
    2 * a ^ 3 / (3 * (2 * a + d))

private theorem gaugeDenominator_pos {a r d : ℝ} (hr : 0 < r) (hra : r < a) (hd : 0 < d) :
    0 < 3 * ((a + d) ^ 2 - r ^ 2) := by
  have h := mul_pos (show 0 < a + d - r by linarith) (show 0 < a + d + r by linarith)
  nlinarith

theorem differentiableAt_gauge {r a c : ℝ} (hr : 0 < r) (ha : 0 < a)
    (h : 0 < distanceSquared r a c) : DifferentiableAt ℝ (gauge r a) c := by
  have hd := distance_pos h
  have hD := (hasDerivAt_distance_cosine h).differentiableAt
  unfold gauge
  split_ifs with hra har
  · have hn := (gaugeDenominator_pos hr hra hd).ne'
    exact DifferentiableAt.div (by fun_prop) (by fun_prop) hn
  · have hn := (gaugeDenominator_pos ha har hd).ne'
    exact DifferentiableAt.div (by fun_prop) (by fun_prop) hn
  · have hn : 3 * (2 * a + distance r a c) ≠ 0 := by positivity
    fun_prop (disch := exact hn)

/-- The cancelled rational branches equal the normalized angular primitive,
including at `c = ±1` whenever the distance is positive. -/
theorem gauge_weighted_eq {r a c : ℝ} (hr : 0 < r) (ha : 0 < a)
    (h : 0 < distanceSquared r a c) :
    (1 - c ^ 2) * gauge r a c =
      a ^ 2 * (angularPrimitive r a c - angularPrimitive r a (-1) - meanFlux r a * (c + 1)) := by
  have hd := distance_pos h
  have hs := distance_sq h.le
  unfold distanceSquared at hs
  unfold gauge angularPrimitive meanFlux
  rw [distance_at_neg_one hr ha]
  set d := distance r a c
  have hcoeff : (2 * a * r : ℝ) ≠ 0 := by positivity
  have hc : c = (a ^ 2 + r ^ 2 - d ^ 2) / (2 * a * r) := by
    apply (eq_div_iff hcoeff).2
    nlinarith only [hs]
  rw [hc]
  by_cases hra : r < a
  · simp only [if_pos hra]
    have hn := (gaugeDenominator_pos hr hra hd).ne'
    field_simp [hr.ne', ha.ne', hn]; ring
  · simp only [if_neg hra]
    by_cases har : a < r
    · simp only [if_pos har]
      have hn := (gaugeDenominator_pos ha har hd).ne'
      field_simp [hr.ne', ha.ne', hn]; ring
    · simp only [if_neg har]
      have he : r = a := le_antisymm (le_of_not_gt har) (le_of_not_gt hra)
      subst r
      have hn : 3 * (2 * a + d) ≠ 0 := by positivity
      field_simp [ha.ne', hn]; ring

/-- Spherical divergence of the tangential correction. Subtracting this
from the uncorrected radial flux leaves the constant angular mean. -/
theorem gauge_ode {r a c : ℝ} (hr : 0 < r) (ha : 0 < a)
    (h : 0 < distanceSquared r a c) :
    (1 - c ^ 2) * deriv (gauge r a) c - 2 * c * gauge r a c =
      a ^ 2 * (angularFlux r a c - meanFlux r a) := by
  have hPoly : HasDerivAt (fun t : ℝ => 1 - t ^ 2) (-2 * c) c := by
    simpa using (((hasDerivAt_id c).pow 2).const_sub 1)
  have hq := hPoly.mul (differentiableAt_gauge hr ha h).hasDerivAt
  have hRhs := (((hasDerivAt_angularPrimitive hr ha h).sub_const
      (angularPrimitive r a (-1))).sub (((hasDerivAt_id c).add_const 1).const_mul (meanFlux r a))).const_mul (a ^ 2)
  have hEq : (fun t => (1 - t ^ 2) * gauge r a t) =ᶠ[𝓝 c]
      fun t => a ^ 2 * (angularPrimitive r a t - angularPrimitive r a (-1) - meanFlux r a * (t + 1)) := by
    filter_upwards [continuousAt_const.eventually_lt
      (continuous_distanceSquared_cosine r a).continuousAt h] with t ht
    exact gauge_weighted_eq hr ha ht
  have hu := hq.unique (hRhs.congr_of_eventuallyEq hEq)
  simpa only [id_eq, mul_one, sub_eq_add_neg, add_comm, neg_mul] using hu

end TLI
