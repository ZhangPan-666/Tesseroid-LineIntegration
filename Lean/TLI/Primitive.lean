import TLI.Gauge

/-! Radial primitives, the logarithm of the endpoint ratio, and the combined kernel. -/

noncomputable section

open Set Filter
open scoped Topology

namespace TLI

private def logArg (r a c s : ℝ) : ℝ := distance r a c + s * projection r a c

private def signedLog (r a c s : ℝ) : ℝ := s * Real.log (logArg r a c s)

private theorem hasDerivAt_signedLog_radius {r a c s : ℝ} (hs : s = 1 ∨ s = -1)
    (hd : 0 < distanceSquared r a c) (hlog : 0 < logArg r a c s) :
    HasDerivAt (fun t => signedLog r t c s) (1 / distance r a c) a := by
  have hp : HasDerivAt (fun t => projection r t c) 1 a := (hasDerivAt_id a).sub_const _
  have harg := (hasDerivAt_distance_radius hd).add (hp.const_mul s)
  convert ((harg.log hlog.ne').const_mul s) using 1
  unfold logArg at hlog
  rcases hs with rfl | rfl <;> simp only [one_mul, mul_one, neg_one_mul] at hlog ⊢
  all_goals field_simp [(distance_pos hd).ne', hlog.ne']
  all_goals ring

private theorem hasDerivAt_projection_cosine (r a c : ℝ) :
    HasDerivAt (projection r a) (-r) c := by
  unfold projection
  simpa using (((hasDerivAt_id c).const_mul r).const_sub a)

private theorem hasDerivAt_signedLog_cosine {r a c s : ℝ} (hs : s = 1 ∨ s = -1)
    (hd : 0 < distanceSquared r a c) (hlog : 0 < logArg r a c s) :
    HasDerivAt (fun t => signedLog r a t s)
      (-r * (s * a + distance r a c) / (distance r a c * logArg r a c s)) c := by
  have harg := (hasDerivAt_distance_cosine hd).add
    ((hasDerivAt_projection_cosine r a c).const_mul s)
  convert ((harg.log hlog.ne').const_mul s) using 1
  unfold logArg at hlog ⊢
  rcases hs with rfl | rfl <;> field_simp [(distance_pos hd).ne', hlog.ne'] <;> ring

private def sidePrimitive (r a c s : ℝ) : ℝ :=
  r * distance r a c + r ^ 2 * c * signedLog r a c s

private def volumePrimitive (r a c s : ℝ) : ℝ :=
  (a + 3 * r * c) * distance r a c + r ^ 2 * (3 * c ^ 2 - 1) * signedLog r a c s

private theorem hasDerivAt_sidePrimitive_radius {r a c s : ℝ} (hs : s = 1 ∨ s = -1)
    (hd : 0 < distanceSquared r a c) (hlog : 0 < logArg r a c s) :
    HasDerivAt (fun t => sidePrimitive r t c s) (r * a / distance r a c) a := by
  convert ((hasDerivAt_distance_radius hd).const_mul r).add
    ((hasDerivAt_signedLog_radius hs hd hlog).const_mul (r ^ 2 * c)) using 1
  unfold projection
  field_simp [(distance_pos hd).ne']; ring

private theorem hasDerivAt_volumePrimitive_radius {r a c s : ℝ} (hs : s = 1 ∨ s = -1)
    (hd : 0 < distanceSquared r a c) (hlog : 0 < logArg r a c s) :
    HasDerivAt (fun t => volumePrimitive r t c s) (2 * a ^ 2 / distance r a c) a := by
  convert (((hasDerivAt_id a).add_const (3 * r * c)).mul (hasDerivAt_distance_radius hd)).add
    ((hasDerivAt_signedLog_radius hs hd hlog).const_mul (r ^ 2 * (3 * c ^ 2 - 1))) using 1
  have hsq := distance_sq hd.le
  unfold distanceSquared at hsq
  simp only [id_eq, one_mul, projection]
  field_simp [(distance_pos hd).ne']
  linear_combination -hsq

/-- One choice of regular logarithm works throughout a separated source ray. -/
private theorem exists_logSign {r lo hi c : ℝ} (hr : 0 < r) (hlo : 0 < lo)
    (hc : c ∈ Icc (-1 : ℝ) 1)
    (hsep : ∀ a ∈ Icc lo hi, 0 < distanceSquared r a c) :
    ∃ s : ℝ, (s = 1 ∨ s = -1) ∧ ∀ a ∈ Icc lo hi, 0 < logArg r a c s := by
  by_cases h₁ : c = 1
  · subst c
    have hnr : r ∉ Icc lo hi := by
      intro h
      simpa [distanceSquared] using hsep r h
    by_cases h : r < lo
    · refine ⟨1, Or.inl rfl, ?_⟩
      intro a ha
      have ha' : r < a := h.trans_le ha.1
      simp only [logArg, projection, mul_one, one_mul, distance_at_one, abs_of_pos (sub_pos.mpr ha')]
      linarith
    · have h' : hi < r := lt_of_not_ge fun hle => hnr ⟨le_of_not_gt h, hle⟩
      refine ⟨-1, Or.inr rfl, ?_⟩
      intro a ha
      have ha' : a < r := ha.2.trans_lt h'
      simp only [logArg, projection, mul_one, neg_one_mul, distance_at_one, abs_of_neg (sub_neg.mpr ha')]
      linarith
  · refine ⟨1, Or.inl rfl, ?_⟩
    intro a ha
    have ha' := hlo.trans_le ha.1
    have hd := distance_pos (hsep a ha)
    by_cases h₂ : c = -1
    · rw [h₂]
      unfold logArg projection
      rw [distance_at_neg_one hr ha']
      nlinarith
    · have hs : 0 < 1 - c ^ 2 := by
        have ht := mul_pos (show 0 < 1 - c by linarith [lt_of_le_of_ne hc.2 h₁])
          (show 0 < 1 + c by linarith [lt_of_le_of_ne hc.1 (Ne.symm h₂)])
        nlinarith
      have hpos := mul_pos (sq_pos_of_pos hr) hs
      have hsq := distance_sq_sub_projection_sq (hsep a ha).le
      unfold logArg
      rw [one_mul]
      by_contra! hn
      have hh := mul_nonpos_of_nonneg_of_nonpos
        (show 0 ≤ distance r a c - projection r a c by linarith) hn
      nlinarith only [hh, hsq, hpos]

def logJump (r lo hi c : ℝ) : ℝ :=
  let d := distance r lo c + distance r hi c
  Real.log ((d + (hi - lo)) / (d - (hi - lo)))

private theorem logJump_eq {r lo hi c s : ℝ} (hle : lo ≤ hi) (hs : s = 1 ∨ s = -1)
    (hlo : 0 < distanceSquared r lo c) (hhi : 0 < distanceSquared r hi c)
    (ha : 0 < logArg r lo c s) (hb : 0 < logArg r hi c s) :
    logJump r lo hi c = signedLog r hi c s - signedLog r lo c s := by
  set d₁ := distance r lo c
  set d₂ := distance r hi c
  set z₁ := projection r lo c
  set z₂ := projection r hi c
  have hdiff : d₂ ^ 2 - d₁ ^ 2 = (hi - lo) * (z₂ + z₁) := by
    unfold d₁ d₂ z₁ z₂
    rw [distance_sq hlo.le, distance_sq hhi.le]
    unfold distanceSquared projection
    ring
  have hz : z₂ - z₁ = hi - lo := by unfold z₁ z₂ projection; ring
  have hsum : 0 < d₁ + d₂ + (hi - lo) := by
    have h₁ := distance_pos hlo
    have h₂ := distance_pos hhi
    linarith
  have hcross : (d₁ + d₂ - s * (hi - lo)) * (d₂ + s * z₂) =
      (d₁ + d₂ + s * (hi - lo)) * (d₁ + s * z₁) := by
    rcases hs with rfl | rfl
    · linear_combination hdiff + (d₁ + d₂) * hz
    · linear_combination hdiff - (d₁ + d₂) * hz
  change 0 < d₁ + s * z₁ at ha
  change 0 < d₂ + s * z₂ at hb
  unfold logJump signedLog logArg
  change Real.log ((d₁ + d₂ + (hi - lo)) / (d₁ + d₂ - (hi - lo))) =
    s * Real.log (d₂ + s * z₂) - s * Real.log (d₁ + s * z₁)
  rcases hs with rfl | rfl
  · simp only [one_mul] at hcross ha hb ⊢
    have hsub : 0 < d₁ + d₂ - (hi - lo) := by
      by_contra hn
      have hp := mul_pos hsum ha
      rw [← hcross] at hp
      exact (not_lt_of_ge (mul_nonpos_of_nonpos_of_nonneg (le_of_not_gt hn) hb.le)) hp
    rw [← Real.log_div hb.ne' ha.ne']
    congr 1
    exact (div_eq_div_iff hsub.ne' ha.ne').2 (by linarith only [hcross])
  · simp only [neg_one_mul, sub_neg_eq_add, ← sub_eq_add_neg] at hcross ha hb ⊢
    have hsub : 0 < d₁ + d₂ - (hi - lo) := by
      by_contra hn
      have hp := mul_pos hsum hb
      rw [hcross] at hp
      exact (not_lt_of_ge (mul_nonpos_of_nonpos_of_nonneg (le_of_not_gt hn) ha.le)) hp
    rw [show -Real.log (d₂ - z₂) + Real.log (d₁ - z₁) =
      Real.log (d₁ - z₁) - Real.log (d₂ - z₂) by ring, ← Real.log_div ha.ne' hb.ne']
    congr 1
    exact (div_eq_div_iff hsub.ne' hb.ne').2 (by linarith only [hcross])

def radialSide (r lo hi c : ℝ) : ℝ :=
  r * (distance r hi c - distance r lo c) + r ^ 2 * c * logJump r lo hi c

def radialVolume (r lo hi c : ℝ) : ℝ :=
  (hi + 3 * r * c) * distance r hi c - (lo + 3 * r * c) * distance r lo c +
    r ^ 2 * (3 * c ^ 2 - 1) * logJump r lo hi c

private theorem radialSide_eq {r lo hi c s : ℝ} (hl : lo ≤ hi) (hs : s = 1 ∨ s = -1)
    (hd₁ : 0 < distanceSquared r lo c) (hd₂ : 0 < distanceSquared r hi c)
    (ha : 0 < logArg r lo c s) (hb : 0 < logArg r hi c s) :
    radialSide r lo hi c = sidePrimitive r hi c s - sidePrimitive r lo c s := by
  rw [radialSide, logJump_eq hl hs hd₁ hd₂ ha hb]
  unfold sidePrimitive
  ring

private theorem radialVolume_eq {r lo hi c s : ℝ} (hl : lo ≤ hi) (hs : s = 1 ∨ s = -1)
    (hd₁ : 0 < distanceSquared r lo c) (hd₂ : 0 < distanceSquared r hi c)
    (ha : 0 < logArg r lo c s) (hb : 0 < logArg r hi c s) :
    radialVolume r lo hi c = volumePrimitive r hi c s - volumePrimitive r lo c s := by
  rw [radialVolume, logJump_eq hl hs hd₁ hd₂ ha hb]
  unfold volumePrimitive
  ring

theorem integral_radialSide {r lo hi c : ℝ} (hr : 0 < r) (hlo : 0 < lo) (hle : lo ≤ hi)
    (hc : c ∈ Icc (-1 : ℝ) 1) (hsep : ∀ a ∈ Icc lo hi, 0 < distanceSquared r a c) :
    (∫ a in lo..hi, r * a / distance r a c) = radialSide r lo hi c := by
  obtain ⟨s, hs, harg⟩ := exists_logSign hr hlo hc hsep
  have hAt (a : ℝ) (ha : a ∈ uIcc lo hi) := by
    rw [uIcc_of_le hle] at ha
    exact hasDerivAt_sidePrimitive_radius hs (hsep a ha) (harg a ha)
  have hinter : IntervalIntegrable (fun a => r * a / distance r a c) MeasureTheory.volume lo hi := by
    refine ContinuousOn.intervalIntegrable ((continuous_const.mul continuous_id).continuousOn.div
      (continuous_distance_radius r c).continuousOn ?_)
    rw [uIcc_of_le hle]
    exact fun a ha => (distance_pos (hsep a ha)).ne'
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hAt hinter]
  exact (radialSide_eq hle hs (hsep lo ⟨le_rfl, hle⟩) (hsep hi ⟨hle, le_rfl⟩)
    (harg lo ⟨le_rfl, hle⟩) (harg hi ⟨hle, le_rfl⟩)).symm

/-- `radialVolume` is twice the radial integral of the Newton kernel with its radial Jacobian. -/
theorem integral_radialVolume {r lo hi c : ℝ} (hr : 0 < r) (hlo : 0 < lo) (hle : lo ≤ hi)
    (hc : c ∈ Icc (-1 : ℝ) 1) (hsep : ∀ a ∈ Icc lo hi, 0 < distanceSquared r a c) :
    (∫ a in lo..hi, 2 * a ^ 2 / distance r a c) = radialVolume r lo hi c := by
  obtain ⟨s, hs, harg⟩ := exists_logSign hr hlo hc hsep
  have hAt (a : ℝ) (ha : a ∈ uIcc lo hi) := by
    rw [uIcc_of_le hle] at ha
    exact hasDerivAt_volumePrimitive_radius hs (hsep a ha) (harg a ha)
  have hinter : IntervalIntegrable (fun a => 2 * a ^ 2 / distance r a c) MeasureTheory.volume lo hi := by
    refine ContinuousOn.intervalIntegrable ((continuous_const.mul (continuous_id.pow 2)).continuousOn.div
      (continuous_distance_radius r c).continuousOn ?_)
    rw [uIcc_of_le hle]
    exact fun a ha => (distance_pos (hsep a ha)).ne'
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hAt hinter]
  exact (radialVolume_eq hle hs (hsep lo ⟨le_rfl, hle⟩) (hsep hi ⟨hle, le_rfl⟩)
    (harg lo ⟨le_rfl, hle⟩) (harg hi ⟨hle, le_rfl⟩)).symm

private theorem logJump_eventuallyEq {r lo hi c s : ℝ} (hle : lo ≤ hi) (hs : s = 1 ∨ s = -1)
    (hd₁ : 0 < distanceSquared r lo c) (hd₂ : 0 < distanceSquared r hi c)
    (ha : 0 < logArg r lo c s) (hb : 0 < logArg r hi c s) :
    logJump r lo hi =ᶠ[𝓝 c] fun t => signedLog r hi t s - signedLog r lo t s := by
  have hcont (a : ℝ) : Continuous (fun t => logArg r a t s) := by
    unfold logArg projection
    have hd := continuous_distance_cosine r a
    fun_prop
  filter_upwards [continuousAt_const.eventually_lt (continuous_distanceSquared_cosine r lo).continuousAt hd₁,
    continuousAt_const.eventually_lt (continuous_distanceSquared_cosine r hi).continuousAt hd₂,
    continuousAt_const.eventually_lt (hcont lo).continuousAt ha,
    continuousAt_const.eventually_lt (hcont hi).continuousAt hb] with t ht₁ ht₂ ht₃ ht₄
  exact logJump_eq hle hs ht₁ ht₂ ht₃ ht₄

theorem radialVolume_continuousAt {r lo hi c : ℝ} (hr : 0 < r) (hlo : 0 < lo) (hle : lo ≤ hi)
    (hc : c ∈ Icc (-1 : ℝ) 1) (hsep : ∀ a ∈ Icc lo hi, 0 < distanceSquared r a c) :
    ContinuousAt (radialVolume r lo hi) c := by
  obtain ⟨s, hs, harg⟩ := exists_logSign hr hlo hc hsep
  have ha : lo ∈ Icc lo hi := ⟨le_rfl, hle⟩
  have hb : hi ∈ Icc lo hi := ⟨hle, le_rfl⟩
  have hlog := ((hasDerivAt_signedLog_cosine hs (hsep hi hb) (harg hi hb)).sub
    (hasDerivAt_signedLog_cosine hs (hsep lo ha) (harg lo ha))).continuousAt.congr
      (logJump_eventuallyEq hle hs (hsep lo ha) (hsep hi hb) (harg lo ha) (harg hi hb)).symm
  have h₁ := (continuous_distance_cosine r lo).continuousAt (x := c)
  have h₂ := (continuous_distance_cosine r hi).continuousAt (x := c)
  unfold radialVolume
  fun_prop

private def sideCosineDeriv (r a c s : ℝ) : ℝ :=
  -(r ^ 2) * a / distance r a c + r ^ 2 * signedLog r a c s -
    r ^ 3 * c * (s * a + distance r a c) / (distance r a c * logArg r a c s)

private theorem hasDerivAt_sidePrimitive_cosine {r a c s : ℝ} (hs : s = 1 ∨ s = -1)
    (hd : 0 < distanceSquared r a c) (hlog : 0 < logArg r a c s) :
    HasDerivAt (fun t => sidePrimitive r a t s) (sideCosineDeriv r a c s) c := by
  convert ((hasDerivAt_distance_cosine hd).const_mul r).add
    (((hasDerivAt_id c).const_mul (r ^ 2)).mul (hasDerivAt_signedLog_cosine hs hd hlog)) using 1
  simp only [sideCosineDeriv, id_eq, mul_one]
  ring

private theorem primitive_balance {r a c s : ℝ} (hs : s = 1 ∨ s = -1)
    (hd : 0 < distanceSquared r a c) (hlog : 0 < logArg r a c s) :
    a ^ 2 * angularFlux r a c - ((1 - c ^ 2) * sideCosineDeriv r a c s -
      2 * c * sidePrimitive r a c s) = volumePrimitive r a c s + s * r ^ 2 * c ^ 2 := by
  have hq := (distance_sq_sub_projection_sq hd.le).symm
  rw [mul_comm] at hq
  unfold logArg at hlog
  unfold sideCosineDeriv sidePrimitive volumePrimitive angularFlux logArg
  set d := distance r a c
  set z := projection r a c
  set l := signedLog r a c s
  have hn : d ≠ 0 := (distance_pos hd).ne'
  have hp : (1 - c ^ 2) * r ^ 2 = (d - s * z) * (d + s * z) := by
    rw [hq]
    rcases hs with rfl | rfl <;> ring
  have hcancel : (1 - c ^ 2) * (r ^ 3 * c * (s * a + d) / (d * (d + s * z))) =
      r * c * (d - s * z) * (s * a + d) / d := by
    calc
      _ = ((1 - c ^ 2) * r ^ 2) * (r * c * (s * a + d)) / (d * (d + s * z)) := by ring
      _ = _ := by
        rw [hp]
        field_simp [hn, hlog.ne']; ring
  calc
    _ = (a ^ 2 * z + ((1 - c ^ 2) * r ^ 2) * a) / d +
        (1 - c ^ 2) * (r ^ 3 * c * (s * a + d) / (d * (d + s * z))) +
          2 * r * c * d + r ^ 2 * (3 * c ^ 2 - 1) * l := by ring
    _ = _ := by
      rw [hcancel, hq]
      unfold z projection
      rcases hs with rfl | rfl <;> field_simp [hn] <;> ring

def combinedKernel (r lo hi c : ℝ) : ℝ := gauge r hi c - gauge r lo c - radialSide r lo hi c

/-- The doubled, radially integrated Newton kernel is the sum of the mean
face flux jump and the angular divergence of the combined tangential kernel. -/
theorem combinedKernel_balance {r lo hi c : ℝ} (hr : 0 < r) (hlo : 0 < lo) (hle : lo ≤ hi)
    (hc : c ∈ Icc (-1 : ℝ) 1) (hsep : ∀ a ∈ Icc lo hi, 0 < distanceSquared r a c) :
    DifferentiableAt ℝ (combinedKernel r lo hi) c ∧
    radialVolume r lo hi c = hi ^ 2 * meanFlux r hi - lo ^ 2 * meanFlux r lo +
      ((1 - c ^ 2) * deriv (combinedKernel r lo hi) c - 2 * c * combinedKernel r lo hi c) := by
  obtain ⟨s, hs, harg⟩ := exists_logSign hr hlo hc hsep
  have ha : lo ∈ Icc lo hi := ⟨le_rfl, hle⟩
  have hb : hi ∈ Icc lo hi := ⟨hle, le_rfl⟩
  have d₁ := hsep lo ha
  have d₂ := hsep hi hb
  have a₁ := harg lo ha
  have a₂ := harg hi hb
  have hlog := logJump_eventuallyEq hle hs d₁ d₂ a₁ a₂
  have hSide : (radialSide r lo hi) =ᶠ[𝓝 c]
      fun t => sidePrimitive r hi t s - sidePrimitive r lo t s := by
    filter_upwards [hlog] with t ht
    rw [radialSide, ht]
    unfold sidePrimitive
    ring
  have hSide' := ((hasDerivAt_sidePrimitive_cosine hs d₂ a₂).sub
    (hasDerivAt_sidePrimitive_cosine hs d₁ a₁)).congr_of_eventuallyEq hSide
  have hhi := hlo.trans_le hle
  have hDeriv := (((differentiableAt_gauge hr hhi d₂).hasDerivAt.sub
    (differentiableAt_gauge hr hlo d₁).hasDerivAt).sub hSide')
  have hDeriv' : HasDerivAt (combinedKernel r lo hi)
      (deriv (gauge r hi) c - deriv (gauge r lo) c -
        (sideCosineDeriv r hi c s - sideCosineDeriv r lo c s)) c := hDeriv
  refine ⟨hDeriv'.differentiableAt, ?_⟩
  rw [hDeriv'.deriv, combinedKernel, radialSide_eq hle hs d₁ d₂ a₁ a₂,
    radialVolume_eq hle hs d₁ d₂ a₁ a₂]
  have hQ₁ := gauge_ode hr hlo d₁
  have hQ₂ := gauge_ode hr hhi d₂
  have hP₁ := primitive_balance hs d₁ a₁
  have hP₂ := primitive_balance hs d₂ a₂
  linear_combination hQ₁ - hQ₂ + hP₁ - hP₂

end TLI
