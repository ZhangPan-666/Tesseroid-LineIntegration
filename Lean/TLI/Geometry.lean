import TLI.Radial
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv

/-! Source-direction geometry in geocentric latitude and longitude. -/

noncomputable section

open Set

namespace TLI

abbrev Direction := Fin 3 → ℝ
abbrev Angles := ℝ × ℝ

def normSq (n : Direction) : ℝ := n 0 ^ 2 + n 1 ^ 2 + n 2 ^ 2

def directionOfAngles (φ Lon : ℝ) : Direction :=
  ![Real.cos φ * Real.cos Lon, Real.cos φ * Real.sin Lon, Real.sin φ]

theorem normSq_directionOfAngles (φ Lon : ℝ) : normSq (directionOfAngles φ Lon) = 1 := by
  simp [normSq, directionOfAngles]
  linear_combination Real.cos φ ^ 2 * Real.sin_sq_add_cos_sq Lon + Real.sin_sq_add_cos_sq φ

private def horizontal (n : Direction) (Lon : ℝ) : ℝ := n 0 * Real.cos Lon + n 1 * Real.sin Lon

def cosine (n : Direction) (z : Angles) : ℝ :=
  Real.cos z.1 * horizontal n z.2 + n 2 * Real.sin z.1

def latitudeProjection (n : Direction) (z : Angles) : ℝ :=
  -Real.sin z.1 * horizontal n z.2 + n 2 * Real.cos z.1

def longitudeProjection (n : Direction) (z : Angles) : ℝ :=
  -(n 0) * Real.sin z.2 + n 1 * Real.cos z.2

theorem cosine_ofAngles (φ Lon : ℝ) (z : Angles) :
    cosine (directionOfAngles φ Lon) z =
      Real.sin φ * Real.sin z.1 + Real.cos φ * Real.cos z.1 * Real.cos (z.2 - Lon) := by
  simp [cosine, horizontal, directionOfAngles, Real.cos_sub]
  ring

theorem normSq_displacement (n : Direction) (hn : normSq n = 1) (r a : ℝ) (z : Angles) :
    normSq (fun i => a * directionOfAngles z.1 z.2 i - r * n i) =
      distanceSquared r a (cosine n z) := by
  have hu := normSq_directionOfAngles z.1 z.2
  simp [normSq, directionOfAngles] at hu ⊢
  unfold normSq at hn
  unfold distanceSquared cosine horizontal
  linear_combination a ^ 2 * hu + r ^ 2 * hn

theorem projections_sq (n : Direction) (z : Angles) :
    cosine n z ^ 2 + latitudeProjection n z ^ 2 + longitudeProjection n z ^ 2 = normSq n := by
  unfold cosine latitudeProjection longitudeProjection normSq
  have h : horizontal n z.2 ^ 2 + (-(n 0) * Real.sin z.2 + n 1 * Real.cos z.2) ^ 2 =
      n 0 ^ 2 + n 1 ^ 2 := by
    unfold horizontal
    linear_combination (n 0 ^ 2 + n 1 ^ 2) * Real.sin_sq_add_cos_sq z.2
  linear_combination (horizontal n z.2 ^ 2 + n 2 ^ 2) * Real.sin_sq_add_cos_sq z.1 + h

theorem cosine_mem (n : Direction) (hn : normSq n = 1) (z : Angles) :
    cosine n z ∈ Icc (-1 : ℝ) 1 := by
  have h := projections_sq n z
  rw [hn] at h
  have hs : cosine n z ^ 2 ≤ 1 := by
    linarith [sq_nonneg (latitudeProjection n z), sq_nonneg (longitudeProjection n z)]
  exact abs_le.mp ((sq_le_one_iff_abs_le_one _).mp hs)

theorem continuous_cosine (n : Direction) : Continuous (cosine n) := by
  unfold cosine horizontal
  fun_prop

theorem continuous_latitudeProjection (n : Direction) : Continuous (latitudeProjection n) := by
  unfold latitudeProjection horizontal
  fun_prop

theorem continuous_longitudeProjection (n : Direction) : Continuous (longitudeProjection n) := by
  unfold longitudeProjection
  fun_prop

def latitudeFlux (n : Direction) (W : ℝ → ℝ) (z : Angles) : ℝ :=
  Real.cos z.1 * latitudeProjection n z * W (cosine n z)

def longitudeFlux (n : Direction) (W : ℝ → ℝ) (z : Angles) : ℝ :=
  longitudeProjection n z * W (cosine n z)

private theorem horizontal_eq (n : Direction) (z : Angles) :
    horizontal n z.2 = Real.cos z.1 * cosine n z - Real.sin z.1 * latitudeProjection n z := by
  unfold cosine latitudeProjection
  linear_combination -horizontal n z.2 * Real.sin_sq_add_cos_sq z.1

/-- Angular divergence in latitude–longitude coordinates, including the
solid-angle density `cos φ` and the metric factor on latitude edges. -/
theorem angularDivergence (n : Direction) (hn : normSq n = 1) (W : ℝ → ℝ) (z : Angles)
    (hW : DifferentiableAt ℝ W (cosine n z)) :
    DifferentiableAt ℝ (latitudeFlux n W) z ∧ DifferentiableAt ℝ (longitudeFlux n W) z ∧
    fderiv ℝ (latitudeFlux n W) z (1, 0) + fderiv ℝ (longitudeFlux n W) z (0, 1) =
      Real.cos z.1 * ((1 - cosine n z ^ 2) * deriv W (cosine n z) -
        2 * cosine n z * W (cosine n z)) := by
  have hφ : HasFDerivAt Prod.fst (ContinuousLinearMap.fst ℝ ℝ ℝ) z := hasFDerivAt_fst
  have hLon : HasFDerivAt Prod.snd (ContinuousLinearMap.snd ℝ ℝ ℝ) z := hasFDerivAt_snd
  have hφcos := (Real.hasDerivAt_cos z.1).comp_hasFDerivAt z hφ
  have hφsin := (Real.hasDerivAt_sin z.1).comp_hasFDerivAt z hφ
  have hLoncos := (Real.hasDerivAt_cos z.2).comp_hasFDerivAt z hLon
  have hLonsin := (Real.hasDerivAt_sin z.2).comp_hasFDerivAt z hLon
  have hH := (hLoncos.const_mul (n 0)).add (hLonsin.const_mul (n 1))
  have hC := (hφcos.mul hH).add (hφsin.const_mul (n 2))
  have hP := (hφsin.neg.mul hH).add (hφcos.const_mul (n 2))
  have hQ := (hLonsin.const_mul (-(n 0))).add (hLoncos.const_mul (n 1))
  have hK := hW.hasDerivAt.comp_hasFDerivAt z hC
  have hF := (hφcos.mul hP).mul hK
  have hG := hQ.mul hK
  refine ⟨hF.differentiableAt, hG.differentiableAt, ?_⟩
  have hleft : fderiv ℝ (latitudeFlux n W) z (1, 0) =
      (Real.cos z.1 * latitudeProjection n z ^ 2) * deriv W (cosine n z) -
        (Real.sin z.1 * latitudeProjection n z + Real.cos z.1 * cosine n z) * W (cosine n z) := by
    rw [show fderiv ℝ (latitudeFlux n W) z = _ from hF.fderiv]
    simp [cosine, latitudeProjection, horizontal, Function.comp_apply, smul_eq_mul]
    ring
  have hright : fderiv ℝ (longitudeFlux n W) z (0, 1) =
      (Real.cos z.1 * longitudeProjection n z ^ 2) * deriv W (cosine n z) -
        horizontal n z.2 * W (cosine n z) := by
    rw [show fderiv ℝ (longitudeFlux n W) z = _ from hG.fderiv]
    simp [horizontal, longitudeProjection, cosine, Function.comp_apply, smul_eq_mul]
    ring
  rw [hleft, hright, horizontal_eq]
  have hnorm := projections_sq n z
  rw [hn] at hnorm
  linear_combination Real.cos z.1 * deriv W (cosine n z) * hnorm

end TLI
