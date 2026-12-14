import TLI.Primitive
import TLI.Geometry
import Mathlib.Analysis.SpecialFunctions.Integrals
import Mathlib.MeasureTheory.Integral.DivergenceTheorem

/-!
# Exact tesseroid line integration

First integrate the Newton kernel radially. The angular divergence identity
then transfers the mean-zero part to the four oriented edges of the chart.
-/

noncomputable section

open MeasureTheory Set

namespace TLI

local instance : NoAtoms (volume : Measure Angles) := by
  change NoAtoms ((volume : Measure ℝ).prod (volume : Measure ℝ))
  infer_instance

structure Tesseroid where
  r₁ : ℝ
  r₂ : ℝ
  lat₁ : ℝ
  lat₂ : ℝ
  lon₁ : ℝ
  lon₂ : ℝ

structure Tesseroid.Valid (p : Tesseroid) : Prop where
  radial_pos : 0 < p.r₁
  radial_order : p.r₁ ≤ p.r₂
  latitude_order : p.lat₁ ≤ p.lat₂
  longitude_order : p.lon₁ ≤ p.lon₂

def Tesseroid.patch (p : Tesseroid) : Set Angles := Icc (p.lat₁, p.lon₁) (p.lat₂, p.lon₂)

def Tesseroid.Separated (p : Tesseroid) (r : ℝ) (n : Direction) : Prop :=
  ∀ z ∈ p.patch, ∀ a ∈ Icc p.r₁ p.r₂, 0 < distanceSquared r a (cosine n z)

theorem separated_of_radial_gap {p : Tesseroid} (hp : p.Valid) {r : ℝ} (hr : 0 < r)
    {n : Direction} (hn : normSq n = 1) (hgap : r < p.r₁ ∨ p.r₂ < r) : p.Separated r n := by
  intro z _ a ha
  have ha' := hp.radial_pos.trans_le ha.1
  have hc := (cosine_mem n hn z).2
  have hne : a ≠ r := by
    rcases hgap with h | h
    · exact (h.trans_le ha.1).ne'
    · exact (ha.2.trans_lt h).ne
  unfold distanceSquared
  exact add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero (sub_ne_zero.mpr hne))
    (mul_nonneg (by positivity) (sub_nonneg.mpr hc))

theorem separated_of_angular_gap {p : Tesseroid} (hp : p.Valid) {r : ℝ} (hr : 0 < r)
    {n : Direction} (hgap : ∀ z ∈ p.patch, cosine n z < 1) : p.Separated r n := by
  intro z hz a ha
  have ha' := hp.radial_pos.trans_le ha.1
  have hc := sub_pos.mpr (hgap z hz)
  unfold distanceSquared
  exact add_pos_of_nonneg_of_pos (sq_nonneg _) (by positivity)

/-- Newton potential in the spherical box, with Jacobian `a² cos φ`.
`k` is the physical factor `G * ρ`. -/
def potential (p : Tesseroid) (k r : ℝ) (n : Direction) : ℝ :=
  k * ∫ z in p.patch, Real.cos z.1 * (∫ a in p.r₁..p.r₂, a ^ 2 / distance r a (cosine n z))

def meanJump (p : Tesseroid) (r : ℝ) : ℝ :=
  p.r₂ ^ 2 * meanFlux r p.r₂ - p.r₁ ^ 2 * meanFlux r p.r₁

def sphericalTerm (p : Tesseroid) (r : ℝ) : ℝ :=
  meanJump p r * (p.lon₂ - p.lon₁) * (Real.sin p.lat₂ - Real.sin p.lat₁)

def latitudeIntegral (p : Tesseroid) (n : Direction) (W : ℝ → ℝ) : ℝ :=
  ∫ t in p.lon₁..p.lon₂, latitudeFlux n W (p.lat₂, t) - latitudeFlux n W (p.lat₁, t)

def longitudeIntegral (p : Tesseroid) (n : Direction) (W : ℝ → ℝ) : ℝ :=
  ∫ t in p.lat₁..p.lat₂, longitudeFlux n W (t, p.lon₂) - longitudeFlux n W (t, p.lon₁)

def linePotential (p : Tesseroid) (k r : ℝ) (n : Direction) : ℝ :=
  let W := combinedKernel r p.r₁ p.r₂
  k / 2 * (sphericalTerm p r + latitudeIntegral p n W + longitudeIntegral p n W)

private theorem integral_mean (p : Tesseroid) (hp : p.Valid) (r : ℝ) :
    (∫ z in p.patch, Real.cos z.1 * meanJump p r) = sphericalTerm p r := by
  have hInt : IntegrableOn (fun z : Angles => Real.cos z.1 * meanJump p r) p.patch := by
    apply ContinuousOn.integrableOn_compact (by exact isCompact_Icc)
    exact (show Continuous (fun z : Angles => Real.cos z.1 * meanJump p r) by fun_prop).continuousOn
  unfold Tesseroid.patch at hInt ⊢
  rw [← Icc_prod_Icc] at hInt ⊢
  change (∫ z in Icc p.lat₁ p.lat₂ ×ˢ Icc p.lon₁ p.lon₂,
    Real.cos z.1 * meanJump p r ∂(volume : Measure ℝ).prod (volume : Measure ℝ)) = _
  rw [setIntegral_prod _ hInt]
  simp only [← setIntegral_congr_set (Ioc_ae_eq_Icc (α := ℝ) (μ := volume)),
    ← intervalIntegral.integral_of_le hp.latitude_order,
    ← intervalIntegral.integral_of_le hp.longitude_order, intervalIntegral.integral_const, smul_eq_mul]
  rw [intervalIntegral.integral_const_mul, intervalIntegral.integral_mul_const, integral_cos]
  unfold sphericalTerm
  ring

private theorem integrate_angularDivergence (p : Tesseroid) (hp : p.Valid) (n : Direction)
    (W : ℝ → ℝ) (R : Angles → ℝ)
    (hF : ContinuousOn (latitudeFlux n W) p.patch) (hG : ContinuousOn (longitudeFlux n W) p.patch)
    (s : Set Angles) (hs : s.Countable)
    (hDeriv : ∀ z ∈ p.patch \ s,
      DifferentiableAt ℝ (latitudeFlux n W) z ∧ DifferentiableAt ℝ (longitudeFlux n W) z ∧
      fderiv ℝ (latitudeFlux n W) z (1, 0) + fderiv ℝ (longitudeFlux n W) z (0, 1) = R z)
    (hR : IntegrableOn R p.patch) :
    (∫ z in p.patch, R z) = latitudeIntegral p n W + longitudeIntegral p n W := by
  let F := latitudeFlux n W
  let G := longitudeFlux n W
  let D := fun z => fderiv ℝ F z (1, 0) + fderiv ℝ G z (0, 1)
  have hAE : ∀ᵐ z ∂volume.restrict p.patch, R z = D z := by
    rw [ae_restrict_iff' (show MeasurableSet p.patch from measurableSet_Icc)]
    filter_upwards [hs.ae_not_mem (volume : Measure Angles)] with z hz hz'
    exact (hDeriv z ⟨hz', hz⟩).2.2.symm
  have hDI : IntegrableOn D p.patch := hR.congr hAE
  have hSubset : Ioo p.lat₁ p.lat₂ ×ˢ Ioo p.lon₁ p.lon₂ \ s ⊆ p.patch \ s := by
    rintro z ⟨⟨hLat, hLon⟩, hn⟩
    exact ⟨⟨⟨hLat.1.le, hLon.1.le⟩, ⟨hLat.2.le, hLon.2.le⟩⟩, hn⟩
  have h := integral_divergence_prod_Icc_of_hasFDerivWithinAt_off_countable_of_le
    F G (fderiv ℝ F) (fderiv ℝ G) (p.lat₁, p.lon₁) (p.lat₂, p.lon₂)
    ⟨hp.latitude_order, hp.longitude_order⟩ s hs hF hG
    (fun z hz => (hDeriv z (hSubset hz)).1.hasFDerivAt)
    (fun z hz => (hDeriv z (hSubset hz)).2.1.hasFDerivAt) hDI
  have hPhi (lat : ℝ) (hLat : lat ∈ Icc p.lat₁ p.lat₂) :
      IntervalIntegrable (fun t => F (lat, t)) volume p.lon₁ p.lon₂ := by
    apply ContinuousOn.intervalIntegrable
    rw [uIcc_of_le hp.longitude_order]
    exact hF.comp (show Continuous (fun t : ℝ => (lat, t)) by fun_prop).continuousOn
      (fun t ht => ⟨⟨hLat.1, ht.1⟩, ⟨hLat.2, ht.2⟩⟩)
  have hLon (lon : ℝ) (hLon : lon ∈ Icc p.lon₁ p.lon₂) :
      IntervalIntegrable (fun t => G (t, lon)) volume p.lat₁ p.lat₂ := by
    apply ContinuousOn.intervalIntegrable
    rw [uIcc_of_le hp.latitude_order]
    exact hG.comp (show Continuous (fun t : ℝ => (t, lon)) by fun_prop).continuousOn
      (fun t ht => ⟨⟨ht.1, hLon.1⟩, ⟨ht.2, hLon.2⟩⟩)
  rw [integral_congr_ae hAE]
  change (∫ z in p.patch, D z) = _
  rw [show (∫ z in p.patch, D z) = _ from h]
  unfold latitudeIntegral longitudeIntegral
  rw [intervalIntegral.integral_sub (hPhi _ ⟨hp.latitude_order, le_rfl⟩) (hPhi _ ⟨le_rfl, hp.latitude_order⟩),
    intervalIntegral.integral_sub (hLon _ ⟨hp.longitude_order, le_rfl⟩) (hLon _ ⟨le_rfl, hp.longitude_order⟩)]
  unfold F G
  ring

/-- Reduction with countably many exceptional angular rays. The exceptional
rays require continuous angular fluxes and an integrable radial volume jump. -/
theorem potential_eq_linePotential_off_countable {p : Tesseroid} (hp : p.Valid) (k : ℝ)
    {r : ℝ} (hr : 0 < r) {n : Direction} (hn : normSq n = 1) {s : Set Angles} (hs : s.Countable)
    (hsep : ∀ z ∈ p.patch \ s, ∀ a ∈ Icc p.r₁ p.r₂, 0 < distanceSquared r a (cosine n z))
    (hF : ContinuousOn (latitudeFlux n (combinedKernel r p.r₁ p.r₂)) p.patch)
    (hG : ContinuousOn (longitudeFlux n (combinedKernel r p.r₁ p.r₂)) p.patch)
    (hAI : IntegrableOn (fun z => Real.cos z.1 * radialVolume r p.r₁ p.r₂ (cosine n z)) p.patch) :
    potential p k r n = linePotential p k r n := by
  let W := combinedKernel r p.r₁ p.r₂
  let A := fun z : Angles => Real.cos z.1 * radialVolume r p.r₁ p.r₂ (cosine n z)
  let M := fun z : Angles => Real.cos z.1 * meanJump p r
  have hcontM : Continuous M := by unfold M; fun_prop
  have hMI : IntegrableOn M p.patch := hcontM.continuousOn.integrableOn_compact isCompact_Icc
  have hW (z : Angles) (hz : z ∈ p.patch \ s) :=
    combinedKernel_balance hr hp.radial_pos hp.radial_order (cosine_mem n hn z) (hsep z hz)
  have hAng (z : Angles) (hz : z ∈ p.patch \ s) := angularDivergence n hn W z (hW z hz).1
  have hb := integrate_angularDivergence p hp n W (A - M) hF hG s hs (by
      intro z hz
      refine ⟨(hAng z hz).1, (hAng z hz).2.1, ?_⟩
      rw [(hAng z hz).2.2]
      change _ = A z - M z
      unfold A M meanJump
      rw [(hW z hz).2]
      unfold W
      ring) (hAI.sub hMI)
  have hA : (∫ z in p.patch, A z) = sphericalTerm p r + latitudeIntegral p n W + longitudeIntegral p n W := by
    change (∫ z in p.patch, A z - M z) = _ at hb
    rw [integral_sub hAI hMI, integral_mean p hp r] at hb
    linarith only [hb]
  have hRad : ∀ᵐ z ∂(volume : Measure Angles).restrict p.patch,
      Real.cos z.1 * (∫ a in p.r₁..p.r₂, a ^ 2 / distance r a (cosine n z)) = (1 / 2 : ℝ) * A z := by
    rw [ae_restrict_iff' (show MeasurableSet p.patch from measurableSet_Icc)]
    filter_upwards [hs.ae_not_mem (volume : Measure Angles)] with z hzs hzp
    have hz : z ∈ p.patch \ s := ⟨hzp, hzs⟩
    have h := integral_radialVolume hr hp.radial_pos hp.radial_order (cosine_mem n hn z) (hsep z hz)
    rw [show (fun a : ℝ => 2 * a ^ 2 / distance r a (cosine n z)) =
      (fun a => 2 * (a ^ 2 / distance r a (cosine n z))) by funext a; ring,
      intervalIntegral.integral_const_mul] at h
    dsimp only [A]
    rw [← h]
    ring
  rw [potential, integral_congr_ae hRad, integral_const_mul, hA]
  unfold linePotential W
  ring

/-- The volume-to-line identity on any source box with positive Newton
distance, including collinear separated rays and angularly separated
equal-radius observations. -/
theorem potential_eq_linePotential {p : Tesseroid} (hp : p.Valid) (k : ℝ) {r : ℝ} (hr : 0 < r)
    {n : Direction} (hn : normSq n = 1) (hsep : p.Separated r n) :
    potential p k r n = linePotential p k r n := by
  let W := combinedKernel r p.r₁ p.r₂
  have hAng (z : Angles) (hz : z ∈ p.patch) := angularDivergence n hn W z
    (combinedKernel_balance hr hp.radial_pos hp.radial_order (cosine_mem n hn z) (hsep z hz)).1
  refine potential_eq_linePotential_off_countable hp k hr hn (s := ∅) countable_empty
    (fun z hz => hsep z hz.1) (fun z hz => (hAng z hz).1.continuousAt.continuousWithinAt)
    (fun z hz => (hAng z hz).2.1.continuousAt.continuousWithinAt) ?_
  apply ContinuousOn.integrableOn_compact (show IsCompact p.patch from isCompact_Icc)
  intro z hz
  apply ContinuousAt.continuousWithinAt
  apply Real.continuous_cos.continuousAt.comp continuous_fst.continuousAt |>.mul
  exact (radialVolume_continuousAt hr hp.radial_pos hp.radial_order (cosine_mem n hn z)
    (hsep z hz)).comp (continuous_cosine n).continuousAt

end TLI
