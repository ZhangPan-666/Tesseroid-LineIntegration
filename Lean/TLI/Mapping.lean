import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.MeasureTheory.Integral.IntervalIntegral.IntegrationByParts

/-! Exact change of variable used to resolve narrow peaks before quadrature. -/

noncomputable section

open Set

namespace TLI

def sinhAngle (center width t : ℝ) : ℝ := center + width * Real.sinh t

/-- The near-field change of variables, including its Jacobian. -/
theorem intervalIntegral_sinhAngle (f : ℝ → ℝ) (center width a b : ℝ)
    (h : ContinuousOn f (sinhAngle center width '' uIcc a b)) :
    (∫ t in a..b, f (sinhAngle center width t) * (width * Real.cosh t)) =
      ∫ u in sinhAngle center width a..sinhAngle center width b, f u := by
  exact intervalIntegral.integral_comp_mul_deriv'
    (fun t _ => ((Real.hasDerivAt_sinh t).const_mul width).const_add center)
    (continuous_const.mul Real.continuous_cosh).continuousOn h

end TLI
