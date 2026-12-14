import TLI.Interior
import Mathlib.Analysis.Calculus.ParametricIntegral
import Mathlib.Tactic.FinCases

/-!
# Cartesian differentiation on fixed edge intervals

The derivative directions are fixed. Choosing the local north, east, and
outward vectors at the evaluation point gives the production convention.
-/

noncomputable section

open Set MeasureTheory Metric Filter
open scoped Interval Topology

namespace TLI

def directional (e : Direction) (f : Direction → ℝ) (x : Direction) : ℝ := fderiv ℝ f x e

/-- The derivatives in a list are applied in the listed order. -/
def differentiate : List Direction → (Direction → ℝ) → Direction → ℝ
  | [], f => f
  | e :: es, f => differentiate es (directional e f)

def componentAxes : Fin 20 → List (Fin 3) :=
  ![[], [0], [1], [2], [0,0], [0,1], [0,2], [1,1], [1,2], [2,2],
    [0,0,0], [0,0,1], [0,0,2], [0,1,1], [0,1,2], [0,2,2], [1,1,1], [1,1,2],
    [1,2,2], [2,2,2] ]

private theorem differentiate_congr {U : Set Direction} (hU : IsOpen U) (es : List Direction)
    {f g : Direction → ℝ} (h : EqOn f g U) : EqOn (differentiate es f) (differentiate es g) U := by
  induction es generalizing f g with
  | nil => exact h
  | cons e es ih =>
    apply ih
    intro x hx
    exact congrArg (fun L : Direction →L[ℝ] ℝ => L e)
      (Filter.EventuallyEq.fderiv_eq (by filter_upwards [hU.mem_nhds hx] with y hy using h hy))

private def parameterDerivative (F : Direction × ℝ → ℝ) (z : Direction × ℝ) : Direction →L[ℝ] ℝ :=
  (fderiv ℝ F z).comp (ContinuousLinearMap.inl ℝ Direction ℝ)

private theorem hasFDerivAt_slice {F : Direction × ℝ → ℝ} {x : Direction} {t : ℝ}
    (h : DifferentiableAt ℝ F (x,t)) : HasFDerivAt (fun y => F (y,t)) (parameterDerivative F (x,t)) x := by
  have hPair : HasFDerivAt (fun y : Direction => (y,t)) (ContinuousLinearMap.inl ℝ Direction ℝ) x := by
    exact (hasFDerivAt_id x).prodMk (hasFDerivAt_const t x)
  exact h.hasFDerivAt.comp x hPair

set_option maxHeartbeats 1000000 in
private theorem hasFDerivAt_interval_of_smooth {F : Direction × ℝ → ℝ} {U : Set Direction}
    {J : Set ℝ} (hU : IsOpen U) (hJ : IsOpen J) {a b : ℝ} (hab : uIcc a b ⊆ J)
    {x : Direction} (hx : x ∈ U) (hF : ContDiffOn ℝ 1 F (U ×ˢ J)) :
    IntervalIntegrable (fun t => parameterDerivative F (x,t)) volume a b ∧
      HasFDerivAt (fun y => ∫ t in a..b, F (y,t))
        (∫ t in a..b, parameterDerivative F (x,t)) x := by
  have hOpen := hU.prod hJ
  have hDF : ContinuousOn (parameterDerivative F) (U ×ˢ J) := by
    exact ((hF.fderiv_of_isOpen hOpen (m := 0) (by norm_num)).clm_comp
      contDiffOn_const).continuousOn
  obtain ⟨ε, hε, hball⟩ := Metric.isOpen_iff.mp hU x hx
  have hε₂ : 0 < ε / 2 := by positivity
  have hK : closedBall x (ε / 2) ×ˢ uIcc a b ⊆ U ×ˢ J := by
    rintro ⟨y,t⟩ ⟨hy,ht⟩
    exact ⟨hball (mem_ball.mpr (lt_of_le_of_lt (mem_closedBall.mp hy) (by linarith))), hab ht⟩
  have hc : IsCompact (closedBall x (ε / 2) ×ˢ uIcc a b) :=
    (isCompact_closedBall x (ε / 2)).prod isCompact_uIcc
  obtain ⟨M, hM⟩ := hc.bddAbove_image (hDF.norm.mono hK)
  have hPair (y : Direction) : Continuous (fun t : ℝ => (y,t)) :=
    continuous_const.prodMk continuous_id
  have hY (y : Direction) (hy : y ∈ U) : IntervalIntegrable (fun t => F (y,t)) volume a b :=
    (hF.continuousOn.comp (hPair y).continuousOn
      (fun _ ht => ⟨hy, hab ht⟩)).intervalIntegrable
  have hDint : IntervalIntegrable (fun t => parameterDerivative F (x,t)) volume a b :=
    (hDF.comp (hPair x).continuousOn
      (fun _ ht => ⟨hx, hab ht⟩)).intervalIntegrable
  let μ := (volume : Measure ℝ).restrict (Ι a b)
  have hMeas : ∀ᶠ y in 𝓝 x, AEStronglyMeasurable (fun t => F (y,t)) μ := by
    filter_upwards [hU.mem_nhds hx] with y hy using (hY y hy).def'.aestronglyMeasurable
  have hBound : ∀ᵐ t ∂μ, ∀ y ∈ ball x (ε / 2), ‖parameterDerivative F (y,t)‖ ≤ M := by
    rw [show μ = _ from rfl, ae_restrict_iff' measurableSet_uIoc]
    exact Eventually.of_forall fun t ht y hy =>
      hM ⟨(y,t), ⟨ball_subset_closedBall hy, uIoc_subset_uIcc ht⟩, rfl⟩
  have hDiff : ∀ᵐ t ∂μ, ∀ y ∈ ball x (ε / 2),
      HasFDerivAt (fun q => F (q,t)) (parameterDerivative F (y,t)) y := by
    rw [show μ = _ from rfl, ae_restrict_iff' measurableSet_uIoc]
    refine Eventually.of_forall fun t ht y hy => hasFDerivAt_slice ?_
    apply (hF.differentiableOn (by norm_num)).differentiableAt (hOpen.mem_nhds ?_)
    exact hK ⟨ball_subset_closedBall hy, uIoc_subset_uIcc ht⟩
  exact ⟨hDint, hasFDerivAt_integral_of_dominated_of_fderiv_le''
    (μ := volume) (F := fun y t => F (y,t)) (F' := fun y t => parameterDerivative F (y,t))
    (bound := fun _ => M) hε₂ hMeas (hY x hx) hDint.def'.aestronglyMeasurable hBound
    intervalIntegrable_const hDiff⟩

def differentiateKernel (es : List Direction) (F : Direction × ℝ → ℝ) (z : Direction × ℝ) : ℝ :=
  differentiate es (fun y => F (y,z.2)) z.1

/-- Leibniz's rule can be iterated on both of the fixed intervals. The
smoothness assumptions concern the joint kernels on open product sets. -/
theorem differentiate_two_integrals (es : List Direction) (scale : ℝ) (C : Direction → ℝ)
    (F G : Direction × ℝ → ℝ) {U : Set Direction} {JF JG : Set ℝ}
    (hU : IsOpen U) (hJF : IsOpen JF) (hJG : IsOpen JG)
    {a b c d : ℝ} (hFInt : uIcc a b ⊆ JF) (hGInt : uIcc c d ⊆ JG)
    (hC : ContDiffOn ℝ (es.length : ℕ) C U)
    (hF : ContDiffOn ℝ (es.length : ℕ) F (U ×ˢ JF))
    (hG : ContDiffOn ℝ (es.length : ℕ) G (U ×ˢ JG)) :
    EqOn (differentiate es (fun x => scale * (C x + (∫ t in a..b, F (x,t)) + ∫ t in c..d, G (x,t))))
      (fun x => scale * (differentiate es C x + (∫ t in a..b, differentiateKernel es F (x,t)) +
        ∫ t in c..d, differentiateKernel es G (x,t))) U := by
  induction es generalizing C F G with
  | nil => exact fun _ _ => rfl
  | cons e es ih =>
    let Cₑ := directional e C
    let Fₑ := fun z => parameterDerivative F z e
    let Gₑ := fun z => parameterDerivative G z e
    have h1 : (1 : WithTop ℕ∞) ≤ ((e :: es).length : ℕ) := by simp
    have hstep : (es.length : WithTop ℕ∞) + 1 ≤ ((e :: es).length : ℕ) := by simp
    have hD₀ := hC.differentiableOn h1
    have hCₑ : ContDiffOn ℝ (es.length : ℕ) Cₑ U :=
      (hC.fderiv_of_isOpen hU hstep).clm_apply contDiffOn_const
    have hFₑ : ContDiffOn ℝ (es.length : ℕ) Fₑ (U ×ˢ JF) :=
      ((hF.fderiv_of_isOpen (hU.prod hJF) hstep).clm_comp contDiffOn_const).clm_apply contDiffOn_const
    have hGₑ : ContDiffOn ℝ (es.length : ℕ) Gₑ (U ×ˢ JG) :=
      ((hG.fderiv_of_isOpen (hU.prod hJG) hstep).clm_comp contDiffOn_const).clm_apply contDiffOn_const
    have hFirst : EqOn (directional e (fun x => scale * (C x + (∫ t in a..b, F (x,t)) +
        ∫ t in c..d, G (x,t))))
        (fun x => scale * (Cₑ x + (∫ t in a..b, Fₑ (x,t)) + ∫ t in c..d, Gₑ (x,t))) U := by
      intro x hx
      have hDS := (hD₀ x hx).differentiableAt (hU.mem_nhds hx) |>.hasFDerivAt
      obtain ⟨hFint, hDF⟩ := hasFDerivAt_interval_of_smooth hU hJF hFInt hx (hF.of_le h1)
      obtain ⟨hGint, hDG⟩ := hasFDerivAt_interval_of_smooth hU hJG hGInt hx (hG.of_le h1)
      unfold directional Cₑ Fₑ Gₑ
      rw [((hDS.add hDF).add hDG |>.const_mul scale).fderiv]
      simp only [directional, ContinuousLinearMap.smul_apply, ContinuousLinearMap.add_apply, smul_eq_mul,
        ContinuousLinearMap.intervalIntegral_apply hFint, ContinuousLinearMap.intervalIntegral_apply hGint]
    have hRepl (H : Direction × ℝ → ℝ) (J : Set ℝ) (hJ : IsOpen J)
        (hH : ContDiffOn ℝ ((e :: es).length : ℕ) H (U ×ˢ J)) {y : Direction} {t : ℝ}
        (hy : y ∈ U) (ht : t ∈ J) :
        differentiateKernel es (fun z => parameterDerivative H z e) (y,t) =
          differentiateKernel (e :: es) H (y,t) := by
      unfold differentiateKernel
      change differentiate es (fun x => parameterDerivative H (x,t) e) y =
        differentiate es (directional e (fun x => H (x,t))) y
      apply differentiate_congr hU es _ hy
      intro x hx
      have hAt := (hH.differentiableOn h1 (x,t) ⟨hx,ht⟩).differentiableAt
        ((hU.prod hJ).mem_nhds ⟨hx,ht⟩)
      exact congrArg (fun L : Direction →L[ℝ] ℝ => L e) (hasFDerivAt_slice hAt).fderiv.symm
    intro x hx
    change differentiate es (directional e (fun x => scale * (C x + (∫ t in a..b, F (x,t)) +
      ∫ t in c..d, G (x,t)))) x = _
    rw [differentiate_congr hU es hFirst hx, ih Cₑ Fₑ Gₑ hCₑ hFₑ hGₑ hx]
    have hFi := intervalIntegral.integral_congr (μ := volume) (fun t ht => hRepl F JF hJF hF hx (hFInt ht))
    have hGi := intervalIntegral.integral_congr (μ := volume) (fun t ht => hRepl G JG hJG hG hx (hGInt ht))
    dsimp only [Fₑ, Gₑ]
    rw [hFi, hGi]
    rfl

def observationRadius (x : Direction) : ℝ := Real.sqrt (normSq x)

def observationDirection (x : Direction) : Direction := fun i => x i / observationRadius x

theorem normSq_observationDirection {x : Direction} (h : 0 < observationRadius x) :
    normSq (observationDirection x) = 1 := by
  have hs : observationRadius x ^ 2 = normSq x := Real.sq_sqrt (by unfold normSq; positivity)
  unfold normSq at hs
  simp only [normSq, observationDirection, div_pow]
  rw [← add_div, ← add_div, ← hs, div_self (pow_ne_zero _ h.ne')]

def cartesianPotential (p : Tesseroid) (k : ℝ) (x : Direction) : ℝ :=
  potential p k (observationRadius x) (observationDirection x)

def Tesseroid.RegularObservation (p : Tesseroid) (x : Direction) : Prop :=
  let r := observationRadius x
  let n := observationDirection x
  0 < r ∧ (p.Separated r n ∨
    (p.r₁ < r ∧ r < p.r₂ ∧ Icc p.lat₁ p.lat₂ ⊆ Icc (-(Real.pi / 2)) (Real.pi / 2) ∧
      ∃ φ lon : ℝ, φ ∈ Ioo (-(Real.pi / 2)) (Real.pi / 2) ∧ n = directionOfAngles φ lon))

theorem cartesianPotential_eq_linePotential {p : Tesseroid} (hp : p.Valid) (k : ℝ)
    {x : Direction} (hx : p.RegularObservation x) :
    cartesianPotential p k x = linePotential p k (observationRadius x) (observationDirection x) := by
  rcases hx with ⟨hr, hGeo⟩
  rcases hGeo with hsep | ⟨h₁, h₂, hPatch, φ, lon, hφ, hn⟩
  · exact potential_eq_linePotential hp k hr (normSq_observationDirection hr) hsep
  · unfold cartesianPotential
    rw [hn]
    exact potential_eq_linePotential_interior hp k h₁ h₂ φ lon hφ hPatch

def latitudeKernel (p : Tesseroid) (z : Direction × ℝ) : ℝ :=
  let W := combinedKernel (observationRadius z.1) p.r₁ p.r₂
  latitudeFlux (observationDirection z.1) W (p.lat₂,z.2) -
    latitudeFlux (observationDirection z.1) W (p.lat₁,z.2)

def longitudeKernel (p : Tesseroid) (z : Direction × ℝ) : ℝ :=
  let W := combinedKernel (observationRadius z.1) p.r₁ p.r₂
  longitudeFlux (observationDirection z.1) W (z.2,p.lon₂) -
    longitudeFlux (observationDirection z.1) W (z.2,p.lon₁)

/-- Cartesian derivative formula for any of the 20 component indices
under local third-order smoothness of the combined edge kernels and `C₀`. -/
theorem potential_component_formula {p : Tesseroid} (hp : p.Valid) (k : ℝ)
    (basis : Fin 3 → Direction) (i : Fin 20) {U : Set Direction} {JF JG : Set ℝ}
    (hU : IsOpen U) (hJF : IsOpen JF) (hJG : IsOpen JG)
    (hFInt : uIcc p.lon₁ p.lon₂ ⊆ JF) (hGInt : uIcc p.lat₁ p.lat₂ ⊆ JG)
    (hGeom : ∀ x ∈ U, p.RegularObservation x)
    (hC : ContDiffOn ℝ 3 (fun x => sphericalTerm p (observationRadius x)) U)
    (hF : ContDiffOn ℝ 3 (latitudeKernel p) (U ×ˢ JF))
    (hG : ContDiffOn ℝ 3 (longitudeKernel p) (U ×ˢ JG)) {x : Direction} (hx : x ∈ U) :
    let es := (componentAxes i).map basis
    differentiate es (cartesianPotential p k) x = k / 2 *
      (differentiate es (fun y => sphericalTerm p (observationRadius y)) x +
        (∫ t in p.lon₁..p.lon₂, differentiateKernel es (latitudeKernel p) (x,t)) +
        ∫ t in p.lat₁..p.lat₂, differentiateKernel es (longitudeKernel p) (x,t)) := by
  let es := (componentAxes i).map basis
  have hlen : (es.length : WithTop ℕ∞) ≤ 3 := by
    unfold es
    rw [List.length_map]
    fin_cases i <;> decide
  let C := fun y => sphericalTerm p (observationRadius y)
  have hEq : EqOn (cartesianPotential p k)
      (fun y => k / 2 * (C y + (∫ t in p.lon₁..p.lon₂, latitudeKernel p (y,t)) +
        ∫ t in p.lat₁..p.lat₂, longitudeKernel p (y,t))) U := by
    intro y hy
    exact cartesianPotential_eq_linePotential hp k (hGeom y hy)
  dsimp only
  rw [differentiate_congr hU es hEq hx]
  exact differentiate_two_integrals es (k / 2) C (latitudeKernel p) (longitudeKernel p)
    hU hJF hJG hFInt hGInt (hC.of_le hlen) (hF.of_le hlen) (hG.of_le hlen) hx

end TLI
