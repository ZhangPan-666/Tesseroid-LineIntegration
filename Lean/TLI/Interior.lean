import TLI.Reduction
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.MeasureTheory.Function.LocallyIntegrable

/-!
# The integrable angular singularity

For an observation between the source radii, radial integration exposes one
logarithm of `1 - c`. Its product with each tangential projection extends
continuously, and the logarithm is integrable in a nonpolar latitude chart.
-/

noncomputable section

open Set MeasureTheory Filter
open scoped Topology Interval

namespace TLI

private def interiorLogFactor (r lo hi c : ℝ) : ℝ :=
  2 * lo * r / (distance r lo c + (r - lo)) + 2 * hi * r / (distance r hi c + (hi - r))

private def regularLog (r lo hi c : ℝ) : ℝ :=
  Real.log (distance r lo c + distance r hi c + (hi - lo)) - Real.log (interiorLogFactor r lo hi c)

private theorem interiorLogFactor_pos {r lo hi : ℝ} (hlo : 0 < lo) (hr₁ : lo < r) (hr₂ : r < hi)
    (c : ℝ) : 0 < interiorLogFactor r lo hi c := by
  have hr := hlo.trans hr₁
  have hhi := hr.trans hr₂
  have hd₁ : 0 ≤ distance r lo c := Real.sqrt_nonneg _
  have hd₂ : 0 ≤ distance r hi c := Real.sqrt_nonneg _
  have he₁ := sub_pos.mpr hr₁
  have he₂ := sub_pos.mpr hr₂
  unfold interiorLogFactor
  positivity

private theorem continuous_regularLog {r lo hi : ℝ} (hlo : 0 < lo) (hr₁ : lo < r) (hr₂ : r < hi) :
    Continuous (regularLog r lo hi) := by
  have h₁ := continuous_distance_cosine r lo
  have h₂ := continuous_distance_cosine r hi
  have he₁ := sub_pos.mpr hr₁
  have he₂ := sub_pos.mpr hr₂
  have he := sub_pos.mpr (hr₁.trans hr₂)
  have hd₁ (c : ℝ) : 0 ≤ distance r lo c := Real.sqrt_nonneg _
  have hd₂ (c : ℝ) : 0 ≤ distance r hi c := Real.sqrt_nonneg _
  have hpos₁ (c : ℝ) : 0 < distance r lo c + (r - lo) := add_pos_of_nonneg_of_pos (hd₁ c) he₁
  have hpos₂ (c : ℝ) : 0 < distance r hi c + (hi - r) := add_pos_of_nonneg_of_pos (hd₂ c) he₂
  have hpos (c : ℝ) : 0 < distance r lo c + distance r hi c + (hi - lo) :=
    add_pos_of_nonneg_of_pos (add_nonneg (hd₁ c) (hd₂ c)) he
  have hf : Continuous (interiorLogFactor r lo hi) := by
    unfold interiorLogFactor
    exact (continuous_const.div (h₁.add continuous_const) (fun c => (hpos₁ c).ne')).add
      (continuous_const.div (h₂.add continuous_const) (fun c => (hpos₂ c).ne'))
  unfold regularLog
  exact (((h₁.add h₂).add continuous_const).log (fun c => (hpos c).ne')).sub
    (hf.log (fun c => (interiorLogFactor_pos hlo hr₁ hr₂ c).ne'))

private theorem logJump_inside {r lo hi c : ℝ} (hlo : 0 < lo) (hr₁ : lo < r) (hr₂ : r < hi)
    (hc : c < 1) : logJump r lo hi c = regularLog r lo hi c - Real.log (1 - c) := by
  have hr := hlo.trans hr₁
  have hhi := hr.trans hr₂
  have ht := sub_pos.mpr hc
  have he₁ := sub_pos.mpr hr₁
  have he₂ := sub_pos.mpr hr₂
  have he := sub_pos.mpr (hr₁.trans hr₂)
  have hd₁ : 0 ≤ distance r lo c := Real.sqrt_nonneg _
  have hd₂ : 0 ≤ distance r hi c := Real.sqrt_nonneg _
  have hsq₁ := distance_sq (r := r) (a := lo) (c := c) (by unfold distanceSquared; positivity)
  have hsq₂ := distance_sq (r := r) (a := hi) (c := c) (by unfold distanceSquared; positivity)
  unfold distanceSquared at hsq₁ hsq₂
  have h₁ : distance r lo c - (r - lo) = 2 * lo * r * (1 - c) / (distance r lo c + (r - lo)) := by
    apply (eq_div_iff (by positivity)).2
    linear_combination hsq₁
  have h₂ : distance r hi c - (hi - r) = 2 * hi * r * (1 - c) / (distance r hi c + (hi - r)) := by
    apply (eq_div_iff (by positivity)).2
    linear_combination hsq₂
  have hden : distance r lo c + distance r hi c - (hi - lo) = interiorLogFactor r lo hi c * (1 - c) := by
    calc
      _ = (distance r lo c - (r - lo)) + (distance r hi c - (hi - r)) := by ring
      _ = _ := by rw [h₁, h₂]; unfold interiorLogFactor; ring
  have hpos : 0 < distance r lo c + distance r hi c + (hi - lo) := by positivity
  have hfac := interiorLogFactor_pos hlo hr₁ hr₂ c
  unfold logJump regularLog
  dsimp only
  rw [hden, Real.log_div hpos.ne' (mul_pos hfac ht).ne', Real.log_mul hfac.ne' ht.ne']
  ring

private theorem distanceSquared_pos_lt_one {r a c : ℝ} (hr : 0 < r) (ha : 0 < a) (hc : c < 1) :
    0 < distanceSquared r a c := by
  have ht := sub_pos.mpr hc
  unfold distanceSquared
  positivity

private theorem distanceSquared_pos_radial {r a c : ℝ} (hr : 0 < r) (ha : 0 < a)
    (hc : c ≤ 1) (hne : a ≠ r) : 0 < distanceSquared r a c := by
  unfold distanceSquared
  exact add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero (sub_ne_zero.mpr hne))
    (mul_nonneg (by positivity) (sub_nonneg.mpr hc))

private theorem continuous_projection_log (n : Direction) (hn : normSq n = 1) (P : Angles → ℝ)
    (hP : Continuous P) (hSq : ∀ z, P z ^ 2 ≤ 1 - cosine n z ^ 2) :
    Continuous (fun z => P z * Real.log (1 - cosine n z)) := by
  have hT : Continuous (fun z => 1 - cosine n z) := continuous_const.sub (continuous_cosine n)
  have hpos (z : Angles) : 0 ≤ 1 - cosine n z := sub_nonneg.mpr (cosine_mem n hn z).2
  apply continuous_iff_continuousAt.mpr
  intro z
  by_cases hz : cosine n z = 1
  · have h0 : ContinuousWithinAt (fun t : ℝ => Real.sqrt t * Real.log t) (Ici 0) 0 := by
      rw [← continuousWithinAt_Ioi_iff_Ici]
      simpa [ContinuousWithinAt, Real.sqrt_eq_rpow, mul_comm] using
        (tendsto_log_mul_rpow_nhdsGT_zero (r := (1 / 2 : ℝ)) (by norm_num))
    have harg : Tendsto (fun y => 1 - cosine n y) (𝓝 z) (𝓝[Ici 0] (0 : ℝ)) := by
      apply tendsto_nhdsWithin_iff.mpr
      refine ⟨?_, Eventually.of_forall hpos⟩
      have hNear := hT.continuousAt (x := z)
      change Tendsto _ (𝓝 z) (𝓝 (1 - cosine n z)) at hNear
      simpa only [hz, sub_self] using hNear
    have hm : Tendsto (fun y => Real.sqrt (1 - cosine n y) * Real.log (1 - cosine n y))
        (𝓝 z) (𝓝 0) := by
      change Tendsto _ (𝓝[Ici 0] (0 : ℝ)) (𝓝 (Real.sqrt 0 * Real.log 0)) at h0
      simpa [Function.comp_def] using h0.comp harg
    change Tendsto _ (𝓝 z) (𝓝 (P z * Real.log (1 - cosine n z)))
    simp only [hz, sub_self, Real.log_zero, mul_zero]
    have hDom (y : Angles) : ‖P y * Real.log (1 - cosine n y)‖ ≤
        2 * ‖Real.sqrt (1 - cosine n y) * Real.log (1 - cosine n y)‖ := by
      have hbound : |P y| ≤ 2 * Real.sqrt (1 - cosine n y) := by
        have hp := hSq y
        have hs := Real.sq_sqrt (hpos y)
        apply (sq_le_sq₀ (abs_nonneg _) (by positivity)).1
        rw [sq_abs, mul_pow, hs]
        nlinarith [sq_nonneg (1 - cosine n y), hpos y]
      simpa [Real.norm_eq_abs, abs_mul, abs_of_nonneg (Real.sqrt_nonneg (1 - cosine n y)), mul_assoc]
        using mul_le_mul_of_nonneg_right hbound (abs_nonneg (Real.log (1 - cosine n y)))
    exact squeeze_zero_norm hDom (by simpa using (tendsto_const_nhds (x := (2 : ℝ))).mul hm.norm)
  · exact hP.continuousAt.mul (hT.continuousAt.log (sub_ne_zero.mpr (Ne.symm hz)))

private theorem continuous_interior_fluxes {p : Tesseroid} (hp : p.Valid) {r : ℝ}
    (hr₁ : p.r₁ < r) (hr₂ : r < p.r₂) (n : Direction) (hn : normSq n = 1) :
    Continuous (latitudeFlux n (combinedKernel r p.r₁ p.r₂)) ∧
    Continuous (longitudeFlux n (combinedKernel r p.r₁ p.r₂)) := by
  let K : ℝ → ℝ := fun c => gauge r p.r₂ c - gauge r p.r₁ c -
    (r * (distance r p.r₂ c - distance r p.r₁ c) + r ^ 2 * c * regularLog r p.r₁ p.r₂ c)
  have hr := hp.radial_pos.trans hr₁
  have hb : 0 < p.r₂ := hr.trans hr₂
  have hc := continuous_cosine n
  have hK : Continuous (fun z => K (cosine n z)) := by
    apply continuous_iff_continuousAt.mpr
    intro z
    have hC := (cosine_mem n hn z).2
    have hg₁ := (differentiableAt_gauge hr hp.radial_pos
      (distanceSquared_pos_radial hr hp.radial_pos hC hr₁.ne)).continuousAt.comp hc.continuousAt
    have hg₂ := (differentiableAt_gauge hr hb
      (distanceSquared_pos_radial hr hb hC hr₂.ne')).continuousAt.comp hc.continuousAt
    have hd₁ := (continuous_distance_cosine r p.r₁).continuousAt.comp (hc.continuousAt (x := z))
    have hd₂ := (continuous_distance_cosine r p.r₂).continuousAt.comp (hc.continuousAt (x := z))
    have hl := (continuous_regularLog hp.radial_pos hr₁ hr₂).continuousAt.comp (hc.continuousAt (x := z))
    unfold K
    fun_prop
  have hAny (P : Angles → ℝ) (hP : Continuous P) (hSq : ∀ z, P z ^ 2 ≤ 1 - cosine n z ^ 2) :
      Continuous (fun z => P z * combinedKernel r p.r₁ p.r₂ (cosine n z)) := by
    have hL := continuous_projection_log n hn P hP hSq
    have hCont : Continuous (fun z => P z * K (cosine n z) +
        (r ^ 2 * cosine n z) * (P z * Real.log (1 - cosine n z))) :=
      (hP.mul hK).add ((continuous_const.mul hc).mul hL)
    convert hCont using 1
    funext z
    by_cases hz : cosine n z = 1
    · have hPz : P z = 0 := by
        have h := hSq z
        rw [hz] at h
        nlinarith [sq_nonneg (P z)]
      simp [hPz]
    · have ht := lt_of_le_of_ne (cosine_mem n hn z).2 hz
      unfold combinedKernel radialSide K
      rw [logJump_inside hp.radial_pos hr₁ hr₂ ht]
      ring
  have hLat := hAny (latitudeProjection n) (continuous_latitudeProjection n) (by
    intro z
    have h := projections_sq n z
    rw [hn] at h
    linarith [sq_nonneg (longitudeProjection n z)])
  have hLon := hAny (longitudeProjection n) (continuous_longitudeProjection n) (by
    intro z
    have h := projections_sq n z
    rw [hn] at h
    linarith [sq_nonneg (latitudeProjection n z)])
  refine ⟨?_, hLon⟩
  convert (Real.continuous_cos.comp continuous_fst).mul hLat using 1
  funext z
  unfold latitudeFlux
  simp only [Function.comp_apply]
  ring

private theorem angle_log_bound (φ t lon v : ℝ) (hφ : φ ∈ Icc (-(Real.pi / 2)) (Real.pi / 2))
    (ht : t ∈ Icc (-(Real.pi / 2)) (Real.pi / 2)) :
    (2 / Real.pi ^ 2) * (t - φ) ^ 2 ≤ 1 - cosine (directionOfAngles φ lon) (t,v) := by
  have hφc := Real.cos_nonneg_of_mem_Icc hφ
  have htc := Real.cos_nonneg_of_mem_Icc ht
  have hcos := mul_le_mul_of_nonneg_left (Real.cos_le_one (v - lon)) (mul_nonneg hφc htc)
  have hangle : cosine (directionOfAngles φ lon) (t,v) ≤ Real.cos (t - φ) := by
    rw [cosine_ofAngles, Real.cos_sub t φ]
    simp only [Prod.fst, Prod.snd] at *
    linarith only [hcos]
  have hπ := Real.pi_pos
  have hAbs : |t - φ| ≤ Real.pi := abs_le.mpr ⟨by linarith [ht.1,hφ.2], by linarith [ht.2,hφ.1]⟩
  let u := |t - φ| / 2
  have hS := Real.mul_le_sin (x := u) (by dsimp [u]; positivity) (by dsimp [u]; linarith)
  have hSpos : 0 ≤ (2 / Real.pi) * u := by dsimp [u]; positivity
  have hs := (sq_le_sq₀ hSpos (hSpos.trans hS)).2 hS
  have hEq : Real.cos (t - φ) = 1 - 2 * Real.sin u ^ 2 := by
    rw [← Real.cos_abs, show |t - φ| = 2 * u by dsimp [u]; ring, Real.cos_two_mul]
    nlinarith [Real.sin_sq_add_cos_sq u]
  have hU : (2 / Real.pi * u) ^ 2 = (t - φ) ^ 2 / Real.pi ^ 2 := by
    dsimp [u]
    rw [mul_pow, div_pow, div_pow, sq_abs]
    ring
  rw [hU] at hs
  rw [div_mul_eq_mul_div, mul_div_assoc]
  linarith

private theorem angular_log_integrable (p : Tesseroid) (hp : p.Valid) (φ lon : ℝ)
    (hφ : φ ∈ Icc (-(Real.pi / 2)) (Real.pi / 2))
    (hPatch : Icc p.lat₁ p.lat₂ ⊆ Icc (-(Real.pi / 2)) (Real.pi / 2)) :
    IntegrableOn (fun z => Real.log (1 - cosine (directionOfAngles φ lon) z)) p.patch := by
  let M := Real.log 2 + |Real.log (2 / Real.pi ^ 2)|
  have hL : IntervalIntegrable (fun x => Real.log (x - φ)) volume p.lat₁ p.lat₂ := by
    simpa only [sub_eq_add_neg, add_neg_cancel_right] using
      (intervalIntegral.intervalIntegrable_log' (a := p.lat₁ - φ) (b := p.lat₂ - φ)).comp_add_right (-φ)
  have hLat : IntegrableOn (fun x => M + 2 * |Real.log (x - φ)|) (Icc p.lat₁ p.lat₂) := by
    rw [← intervalIntegrable_iff_integrableOn_Icc_of_le hp.latitude_order]
    exact intervalIntegrable_const.add (hL.abs.const_mul 2)
  have hLon : IntegrableOn (fun _ : ℝ => (1 : ℝ)) (Icc p.lon₁ p.lon₂) :=
    (continuous_const.continuousOn : ContinuousOn (fun _ : ℝ => (1 : ℝ)) _).integrableOn_compact isCompact_Icc
  have hMajor : IntegrableOn (fun z : Angles => M + 2 * |Real.log (z.1 - φ)|) p.patch := by
    have h := hLat.mul_prod hLon
    rw [Measure.prod_restrict, Icc_prod_Icc] at h
    simpa [Tesseroid.patch, mul_one, Function.uncurry] using h
  have hNull : (volume : Measure Angles) ({φ} ×ˢ (univ : Set ℝ)) = 0 := by
    change (volume : Measure ℝ).prod (volume : Measure ℝ) _ = _
    rw [Measure.prod_prod]
    simp
  have hAE : ∀ᵐ z ∂(volume : Measure Angles), z.1 ≠ φ := by
    rw [ae_iff]
    rw [show {z : Angles | ¬z.1 ≠ φ} = {φ} ×ˢ (univ : Set ℝ) by ext z; simp]
    exact hNull
  have hMeas : Measurable (fun z => Real.log (1 - cosine (directionOfAngles φ lon) z)) :=
    Real.measurable_log.comp (measurable_const.sub (continuous_cosine _).measurable)
  refine hMajor.mono' hMeas.aestronglyMeasurable ?_
  rw [ae_restrict_iff' (show MeasurableSet p.patch from measurableSet_Icc)]
  filter_upwards [hAE] with z hz hzp
  have hκ : 0 < 2 / Real.pi ^ 2 := by positivity
  have hδ := angle_log_bound φ z.1 lon z.2 hφ (hPatch ⟨hzp.1.1,hzp.2.1⟩)
  have hφsq := sq_pos_of_ne_zero (sub_ne_zero.mpr hz)
  have hδpos := (mul_pos hκ hφsq).trans_le hδ
  have hLower := Real.log_le_log (mul_pos hκ hφsq) hδ
  rw [Real.log_mul hκ.ne' hφsq.ne', Real.log_pow] at hLower
  have hUpper := Real.log_le_log hδpos (show 1 - cosine (directionOfAngles φ lon) z ≤ 2 by
    linarith [(cosine_mem _ (normSq_directionOfAngles φ lon) z).1])
  rw [Real.norm_eq_abs]
  apply abs_le.mpr
  unfold M
  constructor <;> linarith [le_abs_self (Real.log (z.1 - φ)), neg_le_abs (Real.log (z.1 - φ)),
    neg_le_abs (Real.log (2 / Real.pi ^ 2)), abs_nonneg (Real.log (2 / Real.pi ^ 2)),
    abs_nonneg (Real.log (z.1 - φ)), Real.log_nonneg (by norm_num : (1 : ℝ) ≤ 2)]

private theorem coincide_in_periodic_rays (φ lon : ℝ) (hφ : φ ∈ Ioo (-(Real.pi / 2)) (Real.pi / 2))
    (z : Angles) (hz : z.1 ∈ Icc (-(Real.pi / 2)) (Real.pi / 2))
    (hc : cosine (directionOfAngles φ lon) z = 1) :
    z ∈ range (fun i : ℤ => (φ, lon + (i : ℝ) * (2 * Real.pi))) := by
  obtain ⟨t,v⟩ := z
  have hl := angle_log_bound φ t lon v ⟨hφ.1.le,hφ.2.le⟩ hz
  rw [hc, sub_self] at hl
  have hκ : 0 < 2 / Real.pi ^ 2 := by positivity
  have ht : t = φ := by
    by_contra h
    exact (not_lt_of_ge hl) (mul_pos hκ (sq_pos_of_ne_zero (sub_ne_zero.mpr h)))
  subst t
  rw [cosine_ofAngles] at hc
  simp only [Prod.fst, Prod.snd] at hc
  have hTrig := Real.sin_sq_add_cos_sq φ
  have hpos := Real.cos_pos_of_mem_Ioo hφ
  have hEq : Real.cos (v - lon) = 1 := by
    have hh : Real.cos φ ^ 2 * (Real.cos (v - lon) - 1) = 0 := by linear_combination hc - hTrig
    exact sub_eq_zero.mp ((mul_eq_zero.mp hh).resolve_left (pow_ne_zero _ hpos.ne'))
  obtain ⟨i, hi⟩ := (Real.cos_eq_one_iff _).mp hEq
  refine ⟨i, Prod.ext rfl ?_⟩
  simp only [Prod.snd]
  linarith

/-- Exact Newton potential for a radius strictly inside the source band,
in a latitude chart with nonpolar observation direction. -/
theorem potential_eq_linePotential_interior {p : Tesseroid} (hp : p.Valid) (k : ℝ)
    {r : ℝ} (hr₁ : p.r₁ < r) (hr₂ : r < p.r₂) (φ lon : ℝ)
    (hφ : φ ∈ Ioo (-(Real.pi / 2)) (Real.pi / 2))
    (hPatch : Icc p.lat₁ p.lat₂ ⊆ Icc (-(Real.pi / 2)) (Real.pi / 2)) :
    potential p k r (directionOfAngles φ lon) = linePotential p k r (directionOfAngles φ lon) := by
  let n := directionOfAngles φ lon
  let s := range (fun i : ℤ => (φ, lon + (i : ℝ) * (2 * Real.pi)))
  have hs : s.Countable := countable_range _
  have hn := normSq_directionOfAngles φ lon
  have hr := hp.radial_pos.trans hr₁
  have hSep (z : Angles) (hz : z ∈ p.patch \ s) : cosine n z < 1 := by
    apply lt_of_le_of_ne (cosine_mem n hn z).2
    intro h
    exact hz.2 (coincide_in_periodic_rays φ lon hφ z (hPatch ⟨hz.1.1.1,hz.1.2.1⟩) h)
  have hf := continuous_interior_fluxes hp hr₁ hr₂ n hn
  apply potential_eq_linePotential_off_countable hp k hr hn hs
    (fun z hz a ha => distanceSquared_pos_lt_one hr (hp.radial_pos.trans_le ha.1) (hSep z hz))
    hf.1.continuousOn hf.2.continuousOn
  let B : Angles → ℝ := fun z => r ^ 2 * (3 * cosine n z ^ 2 - 1)
  let A : Angles → ℝ := fun z => Real.cos z.1 * (
    (p.r₂ + 3 * r * cosine n z) * distance r p.r₂ (cosine n z) -
    (p.r₁ + 3 * r * cosine n z) * distance r p.r₁ (cosine n z) +
      B z * regularLog r p.r₁ p.r₂ (cosine n z))
  have hc := continuous_cosine n
  have h₁ := (continuous_distance_cosine r p.r₁).comp hc
  have h₂ := (continuous_distance_cosine r p.r₂).comp hc
  have hL := (continuous_regularLog hp.radial_pos hr₁ hr₂).comp hc
  have hA : Continuous A := by unfold A B; fun_prop
  have hB : Continuous (fun z => Real.cos z.1 * B z) := by unfold B; fun_prop
  have hLog := angular_log_integrable p hp φ lon ⟨hφ.1.le, hφ.2.le⟩ hPatch
  have hAI : IntegrableOn A p.patch := hA.continuousOn.integrableOn_compact isCompact_Icc
  have hBI : IntegrableOn ((fun z => Real.cos z.1 * B z) * (fun z => Real.log (1 - cosine n z))) p.patch :=
    hLog.continuousOn_mul hB.continuousOn isCompact_Icc
  apply (hAI.sub hBI).congr
  haveI : NoAtoms (volume : Measure Angles) := by
    change NoAtoms ((volume : Measure ℝ).prod (volume : Measure ℝ))
    infer_instance
  change ∀ᵐ z ∂(volume : Measure Angles).restrict p.patch,
    A z - (Real.cos z.1 * B z) * Real.log (1 - cosine n z) = _
  rw [ae_restrict_iff' (show MeasurableSet p.patch from measurableSet_Icc)]
  filter_upwards [hs.ae_not_mem (volume : Measure Angles)] with z hzs hzp
  unfold A B radialVolume
  rw [logJump_inside hp.radial_pos hr₁ hr₂ (hSep z ⟨hzp,hzs⟩)]
  ring

end TLI
