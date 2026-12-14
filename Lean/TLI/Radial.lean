import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FunProp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Radial reduction and spherical flux

The variables `r`, `a`, and `c` are the observation radius, source radius,
and cosine of their angular separation, respectively.
-/

noncomputable section

open Set Filter
open scoped Topology

namespace TLI

def distanceSquared (r a c : ℝ) : ℝ := (a - r) ^ 2 + 2 * a * r * (1 - c)

def distance (r a c : ℝ) : ℝ := Real.sqrt (distanceSquared r a c)

def projection (r a c : ℝ) : ℝ := a - r * c

theorem distance_pos {r a c : ℝ} (h : 0 < distanceSquared r a c) : 0 < distance r a c :=
  Real.sqrt_pos.2 h

theorem distance_sq {r a c : ℝ} (h : 0 ≤ distanceSquared r a c) :
    distance r a c ^ 2 = distanceSquared r a c := Real.sq_sqrt h

theorem distance_sq_sub_projection_sq {r a c : ℝ} (h : 0 ≤ distanceSquared r a c) :
    distance r a c ^ 2 - projection r a c ^ 2 = r ^ 2 * (1 - c ^ 2) := by
  rw [distance_sq h]
  unfold distanceSquared projection
  ring

theorem continuous_distance_radius (r c : ℝ) : Continuous (fun a => distance r a c) := by
  unfold distance distanceSquared
  fun_prop

theorem continuous_distance_cosine (r a : ℝ) : Continuous (distance r a) := by
  unfold distance distanceSquared
  fun_prop

theorem continuous_distanceSquared_cosine (r a : ℝ) : Continuous (distanceSquared r a) := by
  unfold distanceSquared
  fun_prop

theorem hasDerivAt_distance_radius {r a c : ℝ} (h : 0 < distanceSquared r a c) :
    HasDerivAt (fun x => distance r x c) (projection r a c / distance r a c) a := by
  have hbase : HasDerivAt (fun x => distanceSquared r x c) (2 * projection r a c) a := by
    unfold distanceSquared projection
    convert (((hasDerivAt_id a).sub_const r).pow 2).add
      (((hasDerivAt_id a).const_mul 2).mul_const (r * (1 - c))) using 1
    · funext x; simp only [id_eq]; ring
    · simp only [id_eq]; ring
  convert hbase.sqrt h.ne' using 1
  unfold distance
  have hd := distance_pos h
  unfold distance at hd
  field_simp; ring

theorem hasDerivAt_distance_cosine {r a c : ℝ} (h : 0 < distanceSquared r a c) :
    HasDerivAt (distance r a) (-a * r / distance r a c) c := by
  have hbase : HasDerivAt (distanceSquared r a) (-2 * a * r) c := by
    unfold distanceSquared
    convert (((hasDerivAt_id c).const_sub 1).const_mul (2 * a * r)).const_add
      ((a - r) ^ 2) using 1
    ring
  convert hbase.sqrt h.ne' using 1
  unfold distance
  have hd := distance_pos h
  unfold distance at hd
  field_simp; ring

def angularFlux (r a c : ℝ) : ℝ := projection r a c / distance r a c

def angularPrimitive (r a c : ℝ) : ℝ :=
  -((a ^ 2 - r ^ 2) * distance r a c + distance r a c ^ 3 / 3) / (2 * a ^ 2 * r)

def meanFlux (r a : ℝ) : ℝ := if r < a then 1 - r ^ 2 / (3 * a ^ 2) else 2 * a / (3 * r)

theorem hasDerivAt_angularPrimitive {r a c : ℝ} (hr : 0 < r) (ha : 0 < a)
    (h : 0 < distanceSquared r a c) :
    HasDerivAt (angularPrimitive r a) (angularFlux r a c) c := by
  have hd := distance_pos h
  have hsq := distance_sq h.le
  have hd' := hasDerivAt_distance_cosine h
  unfold angularPrimitive angularFlux
  convert (((hd'.const_mul (a ^ 2 - r ^ 2)).add ((hd'.pow 3).div_const 3)).neg.div_const
    (2 * a ^ 2 * r)) using 1
  unfold projection
  field_simp [hd.ne', hr.ne', ha.ne']
  unfold distanceSquared at hsq
  linear_combination (-3 * a * r * distance r a c ^ 2) * hsq

theorem distance_at_neg_one {r a : ℝ} (hr : 0 < r) (ha : 0 < a) :
    distance r a (-1) = a + r := by
  unfold distance distanceSquared
  rw [show (a - r) ^ 2 + 2 * a * r * (1 - (-1)) = (a + r) ^ 2 by ring,
    Real.sqrt_sq (by positivity)]

theorem distance_at_one (r a : ℝ) : distance r a 1 = |a - r| := by
  unfold distance distanceSquared
  simp only [sub_self, mul_zero, add_zero, Real.sqrt_sq_eq_abs]

theorem angularPrimitive_endpoints {r a : ℝ} (hr : 0 < r) (ha : 0 < a) :
    angularPrimitive r a 1 - angularPrimitive r a (-1) = 2 * meanFlux r a := by
  unfold angularPrimitive meanFlux
  rw [distance_at_one, distance_at_neg_one hr ha]
  by_cases h : r < a
  · rw [if_pos h, abs_of_nonneg (sub_nonneg.mpr h.le)]
    field_simp [hr.ne', ha.ne']; ring
  · rw [if_neg h, abs_of_nonpos (sub_nonpos.mpr (le_of_not_gt h))]
    field_simp [hr.ne', ha.ne']; ring

private theorem flux_equal_radius {r c : ℝ} (hr : 0 < r) (hc : c ≤ 1) :
    angularFlux r r c = distance r r c / (2 * r) := by
  have hsq := distance_sq (r := r) (a := r) (c := c) (by
    unfold distanceSquared
    exact add_nonneg (sq_nonneg _) (mul_nonneg (by positivity) (sub_nonneg.mpr hc)))
  by_cases h : distance r r c = 0
  · simp [angularFlux, h]
  · unfold angularFlux projection
    unfold distanceSquared at hsq
    field_simp [h, hr.ne']
    linear_combination -hsq

/-- The constant used for the corrected flux is the complete-sphere angular mean. -/
theorem integral_angularFlux {r a : ℝ} (hr : 0 < r) (ha : 0 < a) :
    (∫ c in (-1 : ℝ)..1, angularFlux r a c) = 2 * meanFlux r a := by
  have hcont : Continuous (angularPrimitive r a) := by
    unfold angularPrimitive
    have hd := continuous_distance_cosine r a
    fun_prop
  have hderiv (c : ℝ) (hc : c ∈ Ioo (-1 : ℝ) 1) :=
    hasDerivAt_angularPrimitive hr ha (c := c) (by
      unfold distanceSquared
      have hc' : 0 < 1 - c := sub_pos.mpr hc.2
      exact add_pos_of_nonneg_of_pos (sq_nonneg _) (by positivity : 0 < 2 * a * r * (1 - c)))
  have hle : (-1 : ℝ) ≤ 1 := by norm_num
  have hint : IntervalIntegrable (angularFlux r a) MeasureTheory.volume (-1) 1 := by
    apply ContinuousOn.intervalIntegrable
    rw [uIcc_of_le hle]
    by_cases h : r = a
    · subst a
      apply ((continuous_distance_cosine r r).div_const (2 * r)).continuousOn.congr
      intro c hc
      exact flux_equal_radius hr hc.2
    · apply (show Continuous (projection r a) by unfold projection; fun_prop).continuousOn.div
        (continuous_distance_cosine r a).continuousOn
      intro c hc
      exact (distance_pos (by
        unfold distanceSquared
        exact add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero (sub_ne_zero.mpr (Ne.symm h)))
          (mul_nonneg (by positivity) (sub_nonneg.mpr hc.2)))).ne'
  exact (intervalIntegral.integral_eq_sub_of_hasDerivAt_of_le hle hcont.continuousOn hderiv hint).trans
    (angularPrimitive_endpoints hr ha)

end TLI
