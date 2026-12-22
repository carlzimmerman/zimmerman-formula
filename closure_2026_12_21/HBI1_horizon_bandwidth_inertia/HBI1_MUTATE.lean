import Mathlib

/-!
# HBI1, wrong twins: the true file, the proofs that the twins are false, then one altered copy of each main theorem with the same proof.
Every copy named `_WRONG` must fail, and nothing else may. The last section lets Lean check that each refutation refutes exactly its twin.

Lean certifies that the conclusions follow from the premises. It does not certify the premises.

* **B1** (postulate): Newtonian pull = `μ g`, with `μ` the share of the noise power that survives averaging over the body's memory (`kept`).
  Power rather than rms size, and which pull `g` is, are part of the postulate.
* **B2** (postulate): the memory fades by the Doppler factor, at rate `g / c`.
* **B3**: the noise is what a resting clock in its ground state absorbs from a free, massless, conformally coupled field in de Sitter space, read through
  the field itself (scalar, spinor), the field strength (light) or the tidal field (gravitational waves). Which field, and counting only the absorbed
  half, are choices.
  The three spectra below enter as definitions; that they are the right ones is textbook physics, not proved here.
* **B4**: Friedmann's equation with vacuum energy alone.

Result (`kappa_general`, `kappa_values`): `a₀ = κ c √(G ρ)` with `κ = 0.4824` (scalar), `0.5306` (light), `0.5484` (gravitational waves).
Every conformal field with `D ≥ 1`, and every mixture, lands between `0.482` and `0.5866` (`kappa_every_field`, `mixture`).
Any mixture of light and gravitational waves, the two fields thought to be exactly massless, lands between `0.5305` and `0.5485` (`light_and_waves`).
**One half** is not among the named values (`half_between`); no rational multiple of `c H` and no whole-number mixture of the three fields gives it
(`rational_never_half`, `whole_numbers_never_half`). One tuned number does: a mixing weight (`tuned_mixture`), the fading rate (`rate_for_half`) or a
field of made-up dimension. Another memory gives another number: the scale depends on the memory through one integral (`any_memory`).
**The mechanism has had no time to act** (`age_floor`, `too_young`): any memory no longer than `1 / H` keeps more than 93 per cent of the noise,
so in a universe as young as ours there is no low-acceleration law from this route. So this file certifies an implication, not a derivation of one half.
-/

open MeasureTheory Filter Real Set Topology

namespace HBI1

/-! ## 1. The memory -/

/-- Doppler factor between two rest frames whose rapidities differ by `r`. -/
noncomputable def doppler (r : ℝ) : ℝ := cosh r - sinh r

/-- The Doppler factor multiplies over successive changes of frame and starts to fall at unit rate. -/
theorem doppler_rule : (∀ r s, doppler (r + s) = doppler r * doppler s) ∧ HasDerivAt doppler (-1) 0 := by
  have e : doppler = fun r => exp (-r) := by funext r; exact cosh_sub_sinh r
  refine ⟨fun r s => ?_, ?_⟩
  · simp only [e]; rw [← exp_add]; ring_nf
  · rw [e]; simpa using (hasDerivAt_neg (0:ℝ)).exp

/-- **Form and rate of the memory are fixed.** Fading that multiplies over successive times and starts at rate `k`
is, once normalised, the weight `k exp (-k x)`. -/
theorem memory_fixed {f : ℝ → ℝ} {k : ℝ} (hk : 0 < k) (hf : ∀ s t, f (s + t) = f s * f t)
    (hd : HasDerivAt f (-k) 0) (x : ℝ) : f x / ∫ t in Ioi 0, f t = k * exp (-(k * x)) := by
  have f0 : f 0 = 1 := by
    have h1 := hf 0 0
    rw [add_zero] at h1
    rcases eq_or_ne (f 0) 0 with h | h
    · exfalso
      have h2 : f = fun _ => 0 := by
        funext t; have := hf t 0; rw [add_zero, h, mul_zero] at this; exact this
      rw [h2] at hd
      have := hd.unique (hasDerivAt_const (0:ℝ) (0:ℝ))
      linarith
    · exact mul_left_cancel₀ h (by rw [← h1, mul_one])
  have hder : ∀ t, HasDerivAt f (-k * f t) t := by
    intro t
    have h1 : HasDerivAt (fun s => f t * f (s - t)) (f t * (-k)) t := by
      refine HasDerivAt.const_mul _ ?_
      have h3 : HasDerivAt f (-k) (t - t) := by rw [sub_self]; exact hd
      exact HasDerivAt.comp_sub_const t t h3
    have h2 : (fun s => f t * f (s - t)) = f := by funext s; rw [← hf]; congr 1; ring
    rw [h2] at h1; convert h1 using 1; ring
  have hconst : ∀ t, f t * exp (k * t) = 1 := by
    have hd2 : ∀ t, HasDerivAt (fun s => f s * exp (k * s)) 0 t := by
      intro t
      have h1 : HasDerivAt (fun s : ℝ => exp (k * s)) (exp (k * t) * k) t := by
        simpa using ((hasDerivAt_id t).const_mul k).exp
      have h2 := (hder t).mul h1
      have e : -k * f t * exp (k * t) + f t * (exp (k * t) * k) = 0 := by ring
      rw [e] at h2; exact h2
    intro t
    have := is_const_of_deriv_eq_zero (fun s => (hd2 s).differentiableAt) (fun s => (hd2 s).deriv) t 0
    simpa [f0] using this
  have hfe : f = fun t => exp (-k * t) := by
    funext t
    have h1 := hconst t
    have h2 : exp (-k * t) * exp (k * t) = 1 := by rw [← exp_add]; simp
    exact mul_right_cancel₀ (exp_pos (k * t)).ne' (h1.trans h2.symm)
  have hint : ∫ t in Ioi 0, f t = 1 / k := by
    rw [hfe, integral_exp_mul_Ioi (by linarith) 0]; simp
  rw [hint, hfe]; field_simp

/-- **Power gain of the memory.** Averaging a wave of frequency `w` over the memory `k exp (-k x)` keeps the share
`k² / (w² + k²)` of its power. -/
theorem memory_gain {k : ℝ} (hk : 0 < k) (w : ℝ) :
    ‖∫ x in Ioi (0:ℝ), ((k * exp (-(k * x)) : ℝ) : ℂ) * Complex.exp (Complex.I * w * x)‖ ^ 2 = k ^ 2 / (w ^ 2 + k ^ 2) := by
  have h1 : ∀ x : ℝ, ((k * exp (-(k * x)) : ℝ) : ℂ) * Complex.exp (Complex.I * w * x)
      = (k : ℂ) * Complex.exp ((-(k:ℂ) + Complex.I * w) * x) := by
    intro x; push_cast; rw [mul_assoc, ← Complex.exp_add]; congr 2; ring
  simp only [h1]
  have hre : (-(k:ℂ) + Complex.I * w).re < 0 := by simp [hk]
  rw [integral_const_mul, integral_exp_mul_complex_Ioi hre 0]
  have h2 : ‖(-(k:ℂ) + Complex.I * w)‖ ^ 2 = w ^ 2 + k ^ 2 := by
    rw [Complex.sq_norm, Complex.normSq_apply]; simp; ring
  simp only [Complex.ofReal_zero, mul_zero, Complex.exp_zero, norm_mul, norm_div, norm_neg, norm_one, mul_pow, div_pow, h2,
    Complex.norm_real, Real.norm_eq_abs, sq_abs, one_pow]
  ring

/-! ## 2. The law, for any noise spectrum -/

/-- What is asked of a noise spectrum `S` on positive frequencies; `S₀` is its value at zero frequency. -/
structure IsSpectrum (S : ℝ → ℝ) (S₀ : ℝ) : Prop where
  pos : ∀ t, 0 < t → 0 < S t
  cont : ContinuousOn S (Ioi 0)
  int0 : IntegrableOn S (Ioi 0)
  int2 : IntegrableOn (fun t => t ^ 2 * S t) (Ioi 0)
  bdd : ∃ C, ∀ t, 0 < t → S t ≤ C
  zero_pos : 0 < S₀
  zero : Tendsto S (𝓝[>] 0) (𝓝 S₀)

/-- Total noise power. -/
noncomputable def area (S : ℝ → ℝ) : ℝ := ∫ t in Ioi 0, S t

/-- The share `μ` of the noise power that a body with `y = g / (c H)` can follow; frequencies in units of `H`. -/
noncomputable def share (S : ℝ → ℝ) (y : ℝ) : ℝ :=
  (∫ t in Ioi 0, S t * (y ^ 2 / (t ^ 2 + y ^ 2))) / area S

/-- The acceleration scale of the law, `a₀ / (c H)`. -/
noncomputable def scale (S : ℝ → ℝ) (S₀ : ℝ) : ℝ := area S / (π / 2 * S₀)

/-- Mean square frequency of the noise, in units of `H ^ 2`. -/
noncomputable def meanSq (S : ℝ → ℝ) : ℝ := (∫ t in Ioi 0, t ^ 2 * S t) / area S

variable {S : ℝ → ℝ} {S₀ : ℝ}

lemma pos_int {f : ℝ → ℝ} (hf : ∀ t, 0 < t → 0 < f t) (hi : IntegrableOn f (Ioi 0)) :
    0 < ∫ t in Ioi 0, f t := by
  rw [setIntegral_pos_iff_support_of_nonneg_ae
    (ae_restrict_of_forall_mem measurableSet_Ioi fun t ht => (hf t ht).le) hi]
  have : Function.support f ∩ Ioi 0 = Ioi 0 := by
    ext t; exact ⟨fun h => h.2, fun h => ⟨(hf t h).ne', h⟩⟩
  rw [this]; simp

lemma lt_int {f g : ℝ → ℝ} (h : ∀ t, 0 < t → f t < g t) (hf : IntegrableOn f (Ioi 0))
    (hg : IntegrableOn g (Ioi 0)) : ∫ t in Ioi 0, f t < ∫ t in Ioi 0, g t := by
  have := pos_int (f := fun t => g t - f t) (fun t ht => sub_pos.2 (h t ht)) (hg.sub hf)
  rw [integral_sub hg hf] at this; linarith

lemma area_pos (h : IsSpectrum S S₀) : 0 < area S := pos_int h.pos h.int0

lemma scale_pos (h : IsSpectrum S S₀) : 0 < scale S S₀ := by
  have h1 := area_pos h
  have h2 := h.zero_pos
  unfold scale; positivity

lemma gain_int (h : IsSpectrum S S₀) {y : ℝ} (hy : 0 < y) :
    IntegrableOn (fun t => S t * (y ^ 2 / (t ^ 2 + y ^ 2))) (Ioi 0) := by
  refine h.int0.mono' ?_ ?_
  · refine (h.cont.mul ?_).aestronglyMeasurable measurableSet_Ioi
    refine Continuous.continuousOn (Continuous.div (by fun_prop) (by fun_prop) fun t => ?_)
    positivity
  · refine ae_restrict_of_forall_mem measurableSet_Ioi fun t ht => ?_
    have h1 := h.pos t ht
    have h2 : y ^ 2 / (t ^ 2 + y ^ 2) ≤ 1 := by
      rw [div_le_one (by positivity)]; nlinarith [sq_nonneg t]
    rw [Real.norm_of_nonneg (by positivity)]
    exact mul_le_of_le_one_right h1.le h2

/-- The share is a proper fraction. -/
theorem share_bounds (h : IsSpectrum S S₀) {y : ℝ} (hy : 0 < y) : 0 < share S y ∧ share S y < 1 := by
  have hA := area_pos h
  refine ⟨div_pos (pos_int (fun t ht => ?_) (gain_int h hy)) hA,
    (div_lt_one hA).2 (lt_int (fun t ht => ?_) (gain_int h hy) h.int0)⟩
  · have := h.pos t ht
    positivity
  · have h1 := h.pos t ht
    have h2 : y ^ 2 / (t ^ 2 + y ^ 2) < 1 := by
      rw [div_lt_one (by positivity)]; nlinarith [pow_pos ht 2]
    exact mul_lt_of_lt_one_right h1 h2

/-- A stronger pull always follows more of the noise. -/
theorem share_strictMono (h : IsSpectrum S S₀) : StrictMonoOn (share S) (Ioi 0) := by
  intro x hx y hy hxy
  have hx' : 0 < x := hx
  have hy' : 0 < y := hy
  refine div_lt_div_of_pos_right (lt_int (fun t ht => ?_) (gain_int h hx) (gain_int h hy)) (area_pos h)
  refine mul_lt_mul_of_pos_left ?_ (h.pos t ht)
  rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  have h1 : x ^ 2 < y ^ 2 := by nlinarith
  have h2 : 0 < t ^ 2 := pow_pos ht 2
  nlinarith

/-- **Any memory.** Let the memory of a body with pull `y` keep the share `K (t / y)` of the power at frequency `t`. The
low-acceleration law is then the same, and its scale depends on the memory through the one number `∫ K`. -/
theorem any_memory (h : IsSpectrum S S₀) {K : ℝ → ℝ} (hc : ContinuousOn K (Ioi 0)) (hi : IntegrableOn K (Ioi 0)) :
    Tendsto (fun y => (∫ t in Ioi 0, S t * K (t / y)) / area S / y) (𝓝[>] 0)
      (𝓝 (S₀ * (∫ s in Ioi 0, K s) / area S)) := by
  obtain ⟨C, hC⟩ := h.bdd
  have key : Tendsto (fun y => ∫ s in Ioi 0, S (y * s) * K s) (𝓝[>] 0) (𝓝 (∫ s in Ioi 0, S₀ * K s)) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun s => C * ‖K s‖) ?_ ?_ ?_ ?_
    · filter_upwards [self_mem_nhdsWithin] with y hy
      exact ContinuousOn.aestronglyMeasurable (ContinuousOn.mul (h.cont.comp (by fun_prop) fun s hs =>
        mem_Ioi.2 (mul_pos (mem_Ioi.1 hy) (mem_Ioi.1 hs))) hc) measurableSet_Ioi
    · filter_upwards [self_mem_nhdsWithin] with y hy
      refine ae_restrict_of_forall_mem measurableSet_Ioi fun s hs => ?_
      have h1 := mul_pos (mem_Ioi.1 hy) (mem_Ioi.1 hs)
      rw [norm_mul, Real.norm_of_nonneg (h.pos _ h1).le]
      exact mul_le_mul_of_nonneg_right (hC _ h1) (norm_nonneg _)
    · exact hi.norm.const_mul C
    · refine ae_restrict_of_forall_mem measurableSet_Ioi fun s hs => ?_
      refine Tendsto.mul_const _ (h.zero.comp (tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩))
      · have : Tendsto (fun y : ℝ => y * s) (𝓝 0) (𝓝 (0 * s)) :=
          (continuous_id.mul continuous_const).tendsto 0
        rw [zero_mul] at this; exact this.mono_left nhdsWithin_le_nhds
      · filter_upwards [self_mem_nhdsWithin] with y hy using mem_Ioi.2 (mul_pos (mem_Ioi.1 hy) (mem_Ioi.1 hs))
  rw [integral_const_mul] at key
  refine (key.div_const _).congr' ?_
  filter_upwards [self_mem_nhdsWithin] with y hy
  have hy' : (0:ℝ) < y := hy
  have h2 := integral_comp_mul_left_Ioi (fun t => S t * K (t / y)) 0 hy'
  rw [mul_zero] at h2
  have e : ∀ s : ℝ, S (y * s) * K (y * s / y) = S (y * s) * K s := by
    intro s; rw [mul_div_cancel_left₀ _ hy'.ne']
  simp only [e, smul_eq_mul] at h2
  rw [h2]; ring

/-- **The low-acceleration law and its scale.** `μ → g / a₀` with `a₀ = c H · scale`. -/
theorem share_small (h : IsSpectrum S S₀) :
    Tendsto (fun y => share S y / y) (𝓝[>] 0) (𝓝 (1 / scale S S₀)) := by
  have h1 := any_memory h (K := fun s => (1 + s ^ 2)⁻¹)
    (Continuous.continuousOn (Continuous.inv₀ (by fun_prop) fun s => by positivity)) integrable_inv_one_add_sq.integrableOn
  have e : S₀ * (∫ s in Ioi (0:ℝ), (1 + s ^ 2)⁻¹) / area S = 1 / scale S S₀ := by
    rw [integral_Ioi_inv_one_add_sq, arctan_zero, sub_zero]
    have h1 := area_pos h
    have h2 := h.zero_pos
    unfold scale; field_simp
  rw [e] at h1
  refine h1.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with y hy
  have hy' : (0:ℝ) < y := hy
  have e2 : ∀ t : ℝ, (1 + (t / y) ^ 2)⁻¹ = y ^ 2 / (t ^ 2 + y ^ 2) := by
    intro t
    have : t ^ 2 + y ^ 2 ≠ 0 := by positivity
    have : 1 + (t / y) ^ 2 = (t ^ 2 + y ^ 2) / y ^ 2 := by field_simp; ring
    rw [this, inv_div]
  simp only [e2, share]

/-- **The high-acceleration limit.** What is lost falls at least as fast as `1 / g ^ 2`. -/
theorem share_large (h : IsSpectrum S S₀) {y : ℝ} (hy : 0 < y) : 1 - share S y ≤ meanSq S / y ^ 2 := by
  have hA := area_pos h
  have h1 : area S - ∫ t in Ioi 0, S t * (y ^ 2 / (t ^ 2 + y ^ 2)) ≤ (∫ t in Ioi 0, t ^ 2 * S t) / y ^ 2 := by
    rw [area, ← integral_sub h.int0 (gain_int h hy), ← integral_div]
    refine setIntegral_mono_on (h.int0.sub (gain_int h hy)) (h.int2.div_const _) measurableSet_Ioi
      fun t ht => ?_
    have h1 := h.pos t ht
    have h3 : t ^ 2 + y ^ 2 ≠ 0 := by positivity
    have e : S t - S t * (y ^ 2 / (t ^ 2 + y ^ 2)) = t ^ 2 * S t / (t ^ 2 + y ^ 2) := by
      field_simp; ring
    rw [e]
    exact div_le_div_of_nonneg_left (by positivity) (by positivity) (by nlinarith [sq_nonneg t])
  have e2 : 1 - share S y = (area S - ∫ t in Ioi 0, S t * (y ^ 2 / (t ^ 2 + y ^ 2))) / area S := by
    unfold share; rw [sub_div, div_self hA.ne']
  rw [e2, meanSq, div_div, mul_comm (area S), ← div_div]
  exact div_le_div_of_nonneg_right h1 hA.le

lemma share_cont (h : IsSpectrum S S₀) : ContinuousOn (share S) (Ioi 0) := by
  refine ContinuousOn.div_const ?_ _
  refine continuousOn_of_dominated (bound := S) ?_ ?_ h.int0 ?_
  · intro y hy; exact (gain_int h hy).aestronglyMeasurable
  · intro y hy
    refine ae_restrict_of_forall_mem measurableSet_Ioi fun t ht => ?_
    have h1 := h.pos t ht
    have h0 : 0 < t ^ 2 := pow_pos ht 2
    have h2 : y ^ 2 / (t ^ 2 + y ^ 2) ≤ 1 := by
      rw [div_le_one (by positivity)]; nlinarith
    rw [Real.norm_of_nonneg (by positivity)]
    exact mul_le_of_le_one_right h1.le h2
  · refine ae_restrict_of_forall_mem measurableSet_Ioi fun t ht => ?_
    have h0 : 0 < t ^ 2 := pow_pos ht 2
    refine Continuous.continuousOn (continuous_const.mul (Continuous.div (by fun_prop) (by fun_prop) fun y => ?_))
    positivity

/-- Premise B1: Newton's pull `g_N = μ g` that goes with the pull `g`; `h` stands for `c H`. -/
noncomputable def newton (S : ℝ → ℝ) (h g : ℝ) : ℝ := g * share S (g / h)

lemma newton_strictMono (hS : IsSpectrum S S₀) {h : ℝ} (hh : 0 < h) : StrictMonoOn (newton S h) (Ioi 0) := by
  intro x hx y hy hxy
  have hx' : 0 < x := hx
  have hy' : 0 < y := hy
  have h1 := share_strictMono hS (show x / h ∈ Ioi 0 from div_pos hx' hh) (show y / h ∈ Ioi 0 from div_pos hy' hh)
    (div_lt_div_of_pos_right hxy hh)
  exact mul_lt_mul hxy h1.le (share_bounds hS (div_pos hx' hh)).1 hy'.le

lemma meanSq_nonneg (hS : IsSpectrum S S₀) : 0 ≤ meanSq S := by
  refine div_nonneg (setIntegral_nonneg measurableSet_Ioi fun t ht => ?_) (area_pos hS).le
  have := hS.pos t ht
  positivity

lemma newton_large (hS : IsSpectrum S S₀) {h : ℝ} (hh : 0 < h) : Tendsto (newton S h) atTop atTop := by
  have h0 : Tendsto (fun g : ℝ => g + -(meanSq S * h ^ 2)) atTop atTop :=
    tendsto_atTop_add_const_right _ _ tendsto_id
  refine tendsto_atTop_mono' _ ?_ h0
  filter_upwards [eventually_ge_atTop 1] with g hg
  have hg0 : 0 < g := by linarith
  have h1 := share_large hS (div_pos hg0 hh)
  have h2 := meanSq_nonneg hS
  have h3 : meanSq S / (g / h) ^ 2 = meanSq S * h ^ 2 / g ^ 2 := by field_simp
  rw [h3] at h1
  have h4 : g * (meanSq S * h ^ 2 / g ^ 2) ≤ meanSq S * h ^ 2 := by
    have : g * (meanSq S * h ^ 2 / g ^ 2) = meanSq S * h ^ 2 / g := by field_simp
    rw [this]; exact div_le_self (by positivity) hg
  unfold newton
  nlinarith

/-- For every Newtonian pull there is exactly one pull. -/
theorem one_pull (hS : IsSpectrum S S₀) {h : ℝ} (hh : 0 < h) {n : ℝ} (hn : 0 < n) :
    ∃! g, 0 < g ∧ newton S h g = n := by
  have lo : newton S h n < n := mul_lt_of_lt_one_right hn (share_bounds hS (div_pos hn hh)).2
  obtain ⟨u, hu1, hu2⟩ :=
    (((newton_large hS hh).eventually_ge_atTop n).and (eventually_ge_atTop n)).exists
  have hc : ContinuousOn (newton S h) (Icc n u) :=
    ContinuousOn.mul continuousOn_id ((share_cont hS).comp (Continuous.continuousOn (by fun_prop))
      fun x hx => div_pos (hn.trans_le hx.1) hh)
  obtain ⟨g, hg, e⟩ := intermediate_value_Icc hu2 hc ⟨lo.le, hu1⟩
  have hg0 : 0 < g := hn.trans_le hg.1
  refine ⟨g, ⟨hg0, e⟩, fun g' h' => ?_⟩
  exact (newton_strictMono hS hh).injOn h'.1 hg0 (h'.2.trans e.symm)

/-- **Flat rotation curves.** `K = G M`; on a circle `v ^ 2 = r g`, so `v ^ 4 → G M a₀`. -/
theorem flat_curve (hS : IsSpectrum S S₀) {h K : ℝ} (hh : 0 < h) (hK : 0 < K) {g : ℝ → ℝ}
    (hg : ∀ r, 0 < r → 0 < g r ∧ newton S h (g r) = K / r ^ 2) :
    Tendsto (fun r => (r * g r) ^ 2) atTop (𝓝 (K * (scale S S₀ * h))) := by
  have hK0 : Tendsto (fun r : ℝ => K / r ^ 2) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (tendsto_pow_atTop two_ne_zero)
  have g0 : Tendsto g atTop (𝓝 0) := by
    refine tendsto_order.2 ⟨fun a ha => ?_, fun ε hε => ?_⟩
    · filter_upwards [eventually_gt_atTop 0] with r hr using ha.trans (hg r hr).1
    · have h0 : 0 < newton S h ε := mul_pos hε (share_bounds hS (div_pos hε hh)).1
      filter_upwards [eventually_gt_atTop 0, hK0.eventually_lt_const h0] with r hr h1
      obtain ⟨h2, h3⟩ := hg r hr
      by_contra h4
      have := (newton_strictMono hS hh).monotoneOn hε h2 (not_lt.1 h4)
      linarith
  have gh : Tendsto (fun r => g r / h) atTop (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨by simpa using g0.div_const h, ?_⟩
    filter_upwards [eventually_gt_atTop 0] with r hr using div_pos (hg r hr).1 hh
  have hs := scale_pos hS
  have l := ((share_small hS).comp gh).inv₀ (by positivity)
  have e : K * h * (1 / scale S S₀)⁻¹ = K * (scale S S₀ * h) := by rw [one_div, inv_inv]; ring
  rw [← e]
  refine (l.const_mul (K * h)).congr' ?_
  filter_upwards [eventually_gt_atTop 0] with r hr
  obtain ⟨h1, h2⟩ := hg r hr
  have h3 := (share_bounds hS (div_pos h1 hh)).1
  have h4 : r ^ 2 * (g r * share S (g r / h)) = K := by
    rw [newton] at h2; rw [h2]; field_simp
  simp only [Function.comp]
  rw [← h4]; field_simp

/-! ## 3. Thermal integrals -/

/-- `t / (e^(2πt) - 1)`, the thermal factor at the de Sitter temperature. -/
noncomputable def bose (t : ℝ) : ℝ := t / (exp (2 * π * t) - 1)

lemma den_pos {t : ℝ} (ht : 0 < t) : 0 < exp (2 * π * t) - 1 := by
  have : 0 < 2 * π * t := by positivity
  linarith [Real.add_one_lt_exp this.ne']

lemma bose_pos {t : ℝ} (ht : 0 < t) : 0 < bose t := div_pos ht (den_pos ht)

lemma bose_le {t : ℝ} (ht : 0 < t) : bose t ≤ exp (-(π * t)) / (2 * π) := by
  have hx : 0 < π * t := by positivity
  have h3 : exp (2 * π * t) = exp (π * t) * exp (π * t) := by rw [← exp_add]; ring_nf
  have h4 : exp (-(π * t)) * exp (π * t) = 1 := by rw [← exp_add]; simp
  have h2 := Real.self_le_sinh_iff.2 hx.le
  rw [Real.sinh_eq] at h2
  rw [bose, div_le_div_iff₀ (den_pos ht) (by positivity), h3]
  have h5 : exp (-(π * t)) * (exp (π * t) * exp (π * t) - 1) = exp (π * t) - exp (-(π * t)) := by
    rw [mul_sub, ← mul_assoc, h4]; ring
  rw [h5]; linarith

lemma bose_cont : ContinuousOn bose (Ioi 0) := by
  refine ContinuousOn.div continuousOn_id (Continuous.continuousOn (by fun_prop)) fun t ht => (den_pos ht).ne'

lemma bose_zero : Tendsto bose (𝓝[>] 0) (𝓝 (1 / (2 * π))) := by
  have h1 : HasDerivAt (fun t : ℝ => exp (2 * π * t)) (2 * π) 0 := by
    simpa using ((hasDerivAt_id (0:ℝ)).const_mul (2 * π)).exp
  have h2 := hasDerivAt_iff_tendsto_slope_zero.1 h1
  have h3 := (h2.mono_left (nhdsWithin_mono 0 fun t (ht : 0 < t) => ht.ne')).inv₀ (by positivity)
  rw [one_div]
  refine h3.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with t ht
  have ht' : (0:ℝ) < t := ht
  have := den_pos ht'
  simp only [zero_add, mul_zero, exp_zero, smul_eq_mul, bose]
  field_simp

lemma moment_int (k : ℕ) : IntegrableOn (fun t => t ^ k * bose t) (Ioi 0) := by
  have h1 : IntegrableOn (fun t : ℝ => t ^ k * exp (-(π * t)) / (2 * π)) (Ioi 0) := by
    have := integrableOn_rpow_mul_exp_neg_mul_rpow (p := 1) (s := k) (b := π) (by linarith [(Nat.cast_nonneg k : (0:ℝ) ≤ k)]) one_pos pi_pos
    simp only [rpow_natCast, rpow_one, neg_mul] at this
    exact this.div_const _
  refine h1.mono' ?_ ?_
  · exact (ContinuousOn.mul (Continuous.continuousOn (by fun_prop)) bose_cont).aestronglyMeasurable measurableSet_Ioi
  · refine ae_restrict_of_forall_mem measurableSet_Ioi fun t ht => ?_
    have ht' : (0:ℝ) < t := ht
    have h2 := bose_pos ht'
    rw [Real.norm_of_nonneg (by positivity), mul_div_assoc]
    exact mul_le_mul_of_nonneg_left (bose_le ht') (by positivity)

lemma moment_bdd (k : ℕ) : ∃ C, 0 ≤ C ∧ ∀ t, 0 < t → t ^ k * bose t ≤ C := by
  refine ⟨(k.factorial : ℝ) / π ^ k / (2 * π), by positivity, fun t ht => ?_⟩
  have h1 := Real.pow_div_factorial_le_exp (x := π * t) (by positivity) k
  have h4 : exp (-(π * t)) * exp (π * t) = 1 := by rw [← exp_add]; simp
  have h2 : t ^ k * exp (-(π * t)) ≤ k.factorial / π ^ k := by
    rw [le_div_iff₀ (by positivity)]
    rw [div_le_iff₀ (by positivity)] at h1
    calc t ^ k * exp (-(π * t)) * π ^ k = exp (-(π * t)) * (π * t) ^ k := by rw [mul_pow]; ring
      _ ≤ exp (-(π * t)) * (exp (π * t) * k.factorial) := mul_le_mul_of_nonneg_left h1 (exp_pos _).le
      _ = k.factorial := by rw [← mul_assoc, h4, one_mul]
  calc t ^ k * bose t ≤ t ^ k * (exp (-(π * t)) / (2 * π)) := mul_le_mul_of_nonneg_left (bose_le ht) (by positivity)
    _ = t ^ k * exp (-(π * t)) / (2 * π) := by ring
    _ ≤ _ := div_le_div_of_nonneg_right h2 (by positivity)

/-- Every moment of the thermal factor is a sum over inverse powers. -/
lemma moment_sum (k : ℕ) :
    HasSum (fun n : ℕ => ((k + 1).factorial : ℝ) / (2 * π * (n + 1)) ^ (k + 2)) (∫ t in Ioi 0, t ^ k * bose t) := by
  set F : ℕ → ℝ → ℝ := fun n t => t ^ (k + 1) * exp (-(2 * π * (n + 1) * t)) with hF
  have hr : ∀ n : ℕ, 0 < 2 * π * ((n:ℝ) + 1) := fun n => by positivity
  have hval : ∀ n : ℕ, ∫ t in Ioi 0, F n t = ((k + 1).factorial : ℝ) / (2 * π * (n + 1)) ^ (k + 2) := by
    intro n
    have h1 := Real.integral_rpow_mul_exp_neg_mul_Ioi (a := (k:ℝ) + 2) (by positivity) (hr n)
    have h2 : Gamma ((k:ℝ) + 2) = (k + 1).factorial := by
      have := Real.Gamma_nat_eq_factorial (k + 1)
      push_cast at this; rw [← this]; congr 1; ring
    have h3 : (1 / (2 * π * ((n:ℝ) + 1))) ^ ((k:ℝ) + 2) = 1 / (2 * π * (n + 1)) ^ (k + 2) := by
      have : ((k:ℝ) + 2) = ((k + 2 : ℕ) : ℝ) := by push_cast; ring
      rw [this, rpow_natCast, one_div_pow]
    rw [h2, h3] at h1
    rw [div_eq_mul_one_div, mul_comm ((k + 1).factorial : ℝ), ← h1]
    refine setIntegral_congr_fun measurableSet_Ioi fun t ht => ?_
    have : ((k:ℝ) + 2 - 1) = ((k + 1 : ℕ) : ℝ) := by push_cast; ring
    simp only [hF]; rw [this, rpow_natCast]
  have hint : ∀ n, IntegrableOn (F n) (Ioi 0) := by
    intro n
    have := integrableOn_rpow_mul_exp_neg_mul_rpow (p := 1) (s := ((k + 1 : ℕ) : ℝ)) (b := 2 * π * ((n:ℝ) + 1))
      (by linarith [(Nat.cast_nonneg (k + 1) : (0:ℝ) ≤ ((k + 1 : ℕ) : ℝ))]) one_pos (hr n)
    simp only [rpow_natCast, rpow_one, neg_mul] at this
    exact this
  have hnorm : ∀ n, ∫ t in Ioi 0, ‖F n t‖ = ((k + 1).factorial : ℝ) / (2 * π * (n + 1)) ^ (k + 2) := by
    intro n
    rw [← hval n]
    refine setIntegral_congr_fun measurableSet_Ioi fun t ht => ?_
    have ht' : (0:ℝ) < t := ht
    exact Real.norm_of_nonneg (by simp only [hF]; positivity)
  have hsum : Summable fun n : ℕ => ((k + 1).factorial : ℝ) / (2 * π * (n + 1)) ^ (k + 2) := by
    have h1 : Summable fun n : ℕ => 1 / ((n:ℝ) + 1) ^ (k + 2) := by
      have := (summable_nat_add_iff 1).2 (Real.summable_one_div_nat_pow.2 (by omega : 1 < k + 2))
      simpa using this
    refine (h1.mul_left (((k + 1).factorial : ℝ) / (2 * π) ^ (k + 2))).congr fun n => ?_
    rw [mul_pow (2 * π)]; field_simp
  have key := hasSum_integral_of_summable_integral_norm (μ := volume.restrict (Ioi 0)) hint (by simpa only [hnorm] using hsum)
  simp only [hval] at key
  have point : ∀ t : ℝ, 0 < t → t ^ k * bose t = ∑' n, F n t := by
    intro t ht'
    have hq : exp (-(2 * π * t)) < 1 := by rw [exp_lt_one_iff]; have := pi_pos; nlinarith [mul_pos this ht']
    have hg := (hasSum_geometric_of_lt_one (exp_pos _).le hq).mul_left (t ^ (k + 1) * exp (-(2 * π * t)))
    have he : ∀ n : ℕ, t ^ (k + 1) * exp (-(2 * π * t)) * exp (-(2 * π * t)) ^ n = F n t := by
      intro n
      simp only [hF]; rw [← exp_nat_mul, mul_assoc, ← exp_add]; congr 2; ring
    simp only [he] at hg
    rw [hg.tsum_eq]
    have h4 : exp (-(2 * π * t)) * exp (2 * π * t) = 1 := by rw [← exp_add]; simp
    have h5 := den_pos ht'
    have h6 : 1 - exp (-(2 * π * t)) ≠ 0 := by linarith
    simp only [bose]
    rw [← div_eq_mul_inv, ← mul_div_assoc, div_eq_div_iff h5.ne' h6, pow_succ]
    linear_combination (-(t ^ k * t)) * h4
  have goal_eq : ∫ t in Ioi (0:ℝ), t ^ k * bose t = ∫ t in Ioi (0:ℝ), ∑' n, F n t := by
    refine setIntegral_congr_fun (measurableSet_Ioi : MeasurableSet (Ioi (0:ℝ))) fun t ht => ?_
    exact point t ht
  rw [goal_eq]; exact key

lemma shift {p : ℕ} (hp : p ≠ 0) {s : ℝ} (h : HasSum (fun n : ℕ => (1:ℝ) / (n:ℝ) ^ p) s) :
    HasSum (fun n : ℕ => (1:ℝ) / ((n:ℝ) + 1) ^ p) s := by
  have := (hasSum_nat_add_iff' (f := fun n : ℕ => (1:ℝ) / (n:ℝ) ^ p) 1).2 h
  simpa [hp] using this

lemma moment_val {k : ℕ} {s : ℝ} (h : HasSum (fun n : ℕ => (1:ℝ) / (n:ℝ) ^ (k + 2)) s) :
    ∫ t in Ioi 0, t ^ k * bose t = (k + 1).factorial / (2 * π) ^ (k + 2) * s := by
  refine (moment_sum k).unique ?_
  have e : (fun n : ℕ => ((k + 1).factorial : ℝ) / (2 * π) ^ (k + 2) * (1 / ((n:ℝ) + 1) ^ (k + 2)))
      = fun n : ℕ => ((k + 1).factorial : ℝ) / (2 * π * (n + 1)) ^ (k + 2) := by
    funext n; rw [mul_pow (2 * π)]; field_simp
  rw [← e]
  exact (shift (by omega) h).mul_left _

lemma zeta_six : HasSum (fun n : ℕ => (1:ℝ) / (n:ℝ) ^ 6) (π ^ 6 / 945) := by
  have b5 : bernoulli' 5 = 0 := bernoulli'_eq_zero_of_odd (by decide) (by norm_num)
  have b6 : bernoulli' 6 = 1 / 42 := by
    have h1 : Nat.choose 6 2 = 15 := by decide
    have h2 : Nat.choose 6 3 = 20 := by decide
    have h3 : Nat.choose 6 4 = 15 := by decide
    rw [bernoulli'_def]
    norm_num [Finset.sum_range_succ, Finset.sum_range_zero, h1, h2, h3, b5]
  convert hasSum_zeta_nat three_ne_zero using 1
  simp only [Nat.reduceAdd, Nat.reduceMul, Nat.add_one_sub_one]
  rw [bernoulli_eq_bernoulli'_of_ne_one (by decide), b6]
  norm_num [Nat.factorial]; ring

lemma moment_zero : ∫ t in Ioi 0, t ^ 0 * bose t = 1 / 24 := by
  rw [moment_val (k := 0) hasSum_zeta_two]
  have := pi_pos
  norm_num [Nat.factorial]; field_simp; norm_num

lemma moment_two : ∫ t in Ioi 0, t ^ 2 * bose t = 1 / 240 := by
  rw [moment_val (k := 2) hasSum_zeta_four]
  have := pi_pos
  norm_num [Nat.factorial]; field_simp; norm_num

lemma moment_four : ∫ t in Ioi 0, t ^ 4 * bose t = 1 / 504 := by
  rw [moment_val (k := 4) zeta_six]
  have := pi_pos
  norm_num [Nat.factorial]; field_simp; norm_num

/-! ## 4. Spectra of the massless fields -/

/-- `(A + B t² + C t⁴) t / (e^(2πt) - 1)`: every massless field of whole-number spin has this shape. -/
noncomputable def spec (A B C t : ℝ) : ℝ := (A + B * t ^ 2 + C * t ^ 4) * bose t

variable {A B C : ℝ}

lemma spec_split (A B C : ℝ) : spec A B C = fun t => A * (t ^ 0 * bose t) + B * (t ^ 2 * bose t) + C * (t ^ 4 * bose t) := by
  funext t; unfold spec; ring

lemma spec_isSpectrum (hA : 0 < A) (hB : 0 ≤ B) (hC : 0 ≤ C) : IsSpectrum (spec A B C) (A / (2 * π)) where
  pos t ht := by have := bose_pos ht; unfold spec; positivity
  cont := ContinuousOn.mul (Continuous.continuousOn (by fun_prop)) bose_cont
  int0 := by
    rw [spec_split]
    exact (((moment_int 0).const_mul A).add ((moment_int 2).const_mul B)).add ((moment_int 4).const_mul C)
  int2 := by
    have e : (fun t => t ^ 2 * spec A B C t) = fun t => A * (t ^ 2 * bose t) + B * (t ^ 4 * bose t) + C * (t ^ 6 * bose t) := by
      funext t; unfold spec; ring
    rw [e]
    exact (((moment_int 2).const_mul A).add ((moment_int 4).const_mul B)).add ((moment_int 6).const_mul C)
  bdd := by
    obtain ⟨c0, _, h0⟩ := moment_bdd 0
    obtain ⟨c2, _, h2⟩ := moment_bdd 2
    obtain ⟨c4, _, h4⟩ := moment_bdd 4
    refine ⟨A * c0 + B * c2 + C * c4, fun t ht => ?_⟩
    rw [spec_split]
    exact add_le_add (add_le_add (mul_le_mul_of_nonneg_left (h0 t ht) hA.le) (mul_le_mul_of_nonneg_left (h2 t ht) hB))
      (mul_le_mul_of_nonneg_left (h4 t ht) hC)
  zero_pos := by positivity
  zero := by
    have h1 : Tendsto (fun t : ℝ => A + B * t ^ 2 + C * t ^ 4) (𝓝[>] 0) (𝓝 (A + B * 0 ^ 2 + C * 0 ^ 4)) :=
      ((by fun_prop : Continuous fun t : ℝ => A + B * t ^ 2 + C * t ^ 4).tendsto 0).mono_left nhdsWithin_le_nhds
    have h2 := h1.mul bose_zero
    have e : (A + B * 0 ^ 2 + C * 0 ^ 4) * (1 / (2 * π)) = A / (2 * π) := by ring
    rw [e] at h2; exact h2

lemma spec_area (A B C : ℝ) : area (spec A B C) = A / 24 + B / 240 + C / 504 := by
  have h0 := (moment_int 0).const_mul A
  have h2 := (moment_int 2).const_mul B
  have h4 := (moment_int 4).const_mul C
  have e1 : ∫ t in Ioi (0:ℝ), (A * (t ^ 0 * bose t) + B * (t ^ 2 * bose t) + C * (t ^ 4 * bose t)) =
      (∫ t in Ioi (0:ℝ), (A * (t ^ 0 * bose t) + B * (t ^ 2 * bose t))) + ∫ t in Ioi (0:ℝ), C * (t ^ 4 * bose t) :=
    integral_add (h0.add h2) h4
  have e2 : ∫ t in Ioi (0:ℝ), (A * (t ^ 0 * bose t) + B * (t ^ 2 * bose t)) =
      (∫ t in Ioi (0:ℝ), A * (t ^ 0 * bose t)) + ∫ t in Ioi (0:ℝ), B * (t ^ 2 * bose t) := integral_add h0 h2
  unfold area
  rw [spec_split]
  simp only []
  rw [e1, e2, integral_const_mul, integral_const_mul, integral_const_mul, moment_zero, moment_two, moment_four]
  ring

lemma spec_scale (hA : 0 < A) (B C : ℝ) :
    scale (spec A B C) (A / (2 * π)) = 4 * (A / 24 + B / 240 + C / 504) / A := by
  have := pi_pos
  unfold scale; rw [spec_area]; field_simp; ring

/-- Massless scalar field. -/
noncomputable def scalarS (t : ℝ) : ℝ := t / (exp (2 * π * t) - 1)
/-- Light. -/
noncomputable def lightS (t : ℝ) : ℝ := t * (t ^ 2 + 1) / (exp (2 * π * t) - 1)
/-- Gravitational waves. -/
noncomputable def waveS (t : ℝ) : ℝ := t * (t ^ 2 + 1) * (t ^ 2 + 4) / (exp (2 * π * t) - 1)

lemma scalar_eq : scalarS = spec 1 0 0 := by funext t; unfold scalarS spec bose; ring
lemma light_eq : lightS = spec 1 1 0 := by funext t; unfold lightS spec bose; ring
lemma wave_eq : waveS = spec 4 5 1 := by funext t; unfold waveS spec bose; ring

theorem scalar_isSpectrum : IsSpectrum scalarS (1 / (2 * π)) := by
  rw [scalar_eq]; exact spec_isSpectrum one_pos le_rfl le_rfl
theorem light_isSpectrum : IsSpectrum lightS (1 / (2 * π)) := by
  rw [light_eq]; exact spec_isSpectrum one_pos zero_le_one le_rfl
theorem wave_isSpectrum : IsSpectrum waveS (4 / (2 * π)) := by
  rw [wave_eq]; exact spec_isSpectrum (by norm_num) (by norm_num) (by norm_num)

/-- The three thermal integrals. -/
theorem thermal_one : ∫ t in Ioi (0:ℝ), t / (exp (2 * π * t) - 1) = 1 / 24 := by
  rw [← moment_zero]; congr 1; funext t; unfold bose; ring
theorem thermal_three : ∫ t in Ioi (0:ℝ), t ^ 3 / (exp (2 * π * t) - 1) = 1 / 240 := by
  rw [← moment_two]; congr 1; funext t; unfold bose; ring
theorem thermal_five : ∫ t in Ioi (0:ℝ), t ^ 5 / (exp (2 * π * t) - 1) = 1 / 504 := by
  rw [← moment_four]; congr 1; funext t; unfold bose; ring

/-- `a₀ = c H / 6` for the scalar, `11/60` for light, `191/1008` for gravitational waves. -/
theorem scalar_scale : scale scalarS (1 / (2 * π)) = 1 / 6 := by rw [scalar_eq, spec_scale one_pos]; norm_num
theorem light_scale : scale lightS (1 / (2 * π)) = 11 / 60 := by rw [light_eq, spec_scale one_pos]; norm_num
theorem wave_scale : scale waveS (4 / (2 * π)) = 191 / 1008 := by rw [wave_eq, spec_scale (by norm_num)]; norm_num

/-! ## 5. The number -/

/-- Share of the noise power that survives averaging over a memory weight `w` (premise B1). That averaging multiplies the spectrum by the
squared transform of the weight is part of this definition, not proved; so is the choice of power rather than rms size. -/
noncomputable def kept (S w : ℝ → ℝ) : ℝ :=
  (∫ t in Ioi 0, S t * ‖∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (Complex.I * t * x)‖ ^ 2) / area S

/-- With the Doppler memory of premise B2 the kept share is `share`. -/
theorem kept_doppler (S : ℝ → ℝ) {y : ℝ} (hy : 0 < y) :
    kept S (fun x => doppler (y * x) / ∫ u in Ioi 0, doppler (y * u)) = share S y := by
  have hf : ∀ x, doppler (y * x) / ∫ u in Ioi 0, doppler (y * u) = y * exp (-(y * x)) := by
    refine memory_fixed (f := fun x => doppler (y * x)) hy (fun s t => ?_) ?_
    · simp only [mul_add]; exact doppler_rule.1 _ _
    · have h1 : HasDerivAt (fun x : ℝ => y * x) y 0 := by simpa using (hasDerivAt_id (0:ℝ)).const_mul y
      have h2 : HasDerivAt doppler (-1) (y * 0) := by rw [mul_zero]; exact doppler_rule.2
      have h3 := HasDerivAt.comp (0:ℝ) h2 h1
      have e : -1 * y = -y := by ring
      rw [e] at h3; exact h3
  unfold kept share
  congr 1
  refine setIntegral_congr_fun measurableSet_Ioi fun t _ => ?_
  simp only [hf, memory_gain hy t]

/-- All premises. `h_law` is B1 with the memory B2: the pull `g` of a body goes with the Newtonian pull `gN g`. -/
structure Premises (S : ℝ → ℝ) (S₀ c G ρ H : ℝ) (gN : ℝ → ℝ) : Prop where
  spectrum : IsSpectrum S S₀
  c_pos : 0 < c
  G_pos : 0 < G
  rho_pos : 0 < ρ
  H_pos : 0 < H
  friedmann : H ^ 2 = 8 * π * G * ρ / 3
  law : ∀ g, 0 < g → gN g = g * kept S (fun x => doppler (g / (c * H) * x) / ∫ u in Ioi 0, doppler (g / (c * H) * u))

variable {gN : ℝ → ℝ} {c G ρ H a0 : ℝ}

lemma law_eq (P : Premises S S₀ c G ρ H gN) {g : ℝ} (hg : 0 < g) : gN g = newton S (c * H) g := by
  have := P.c_pos
  have := P.H_pos
  rw [P.law g hg, kept_doppler S (by positivity), newton]

lemma cH_eq (P : Premises S S₀ c G ρ H gN) : c * H = √(8 * π / 3) * (c * √(G * ρ)) := by
  have h1 := P.G_pos
  have h2 := P.rho_pos
  have h3 : H = √(8 * π / 3) * √(G * ρ) := by
    rw [← Real.sqrt_mul (by positivity), ← Real.sqrt_sq P.H_pos.le, P.friedmann]; congr 1; ring
  rw [h3]; ring

/-- **The scale of the law from the premises.** `gN = g² / a₀` at small `g`, exactly when
`a₀ = scale · √(8π/3) · c √(G ρ)`. -/
theorem kappa_general (P : Premises S S₀ c G ρ H gN) :
    Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = scale S S₀ * √(8 * π / 3) * (c * √(G * ρ)) := by
  have hc := P.c_pos
  have hH := P.H_pos
  have hs := scale_pos P.spectrum
  have hh : 0 < c * H := by positivity
  have hto : Tendsto (fun g => g / (c * H)) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun g : ℝ => g / (c * H)) (𝓝 0) (𝓝 (0 / (c * H))) := (continuous_id.div_const _).tendsto 0
      rw [zero_div] at this; exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with g hg using mem_Ioi.2 (div_pos (mem_Ioi.1 hg) hh)
  have l : Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / (scale S S₀ * (c * H)))) := by
    have h1 := ((share_small P.spectrum).comp hto).mul_const (1 / (c * H))
    have e : 1 / scale S S₀ * (1 / (c * H)) = 1 / (scale S S₀ * (c * H)) := by rw [one_div_mul_one_div]
    rw [e] at h1
    refine h1.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with g hg
    have hg' : (0:ℝ) < g := hg
    rw [law_eq P hg', newton]; simp only [Function.comp]; field_simp
  have e2 : scale S S₀ * √(8 * π / 3) * (c * √(G * ρ)) = scale S S₀ * (c * H) := by rw [cH_eq P]; ring
  rw [e2]
  constructor
  · intro h
    have := tendsto_nhds_unique h l
    rw [one_div, one_div] at this
    exact inv_injective this
  · intro h; rw [h]; exact l

/-- Scalar field: `κ = √(2π/27)`. -/
theorem kappa_scalar (P : Premises scalarS (1 / (2 * π)) c G ρ H gN) :
    Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = √(2 * π / 27) * (c * √(G * ρ)) := by
  have e : (1:ℝ) / 6 * √(8 * π / 3) = √(2 * π / 27) := by
    rw [show (1:ℝ) / 6 = √((1 / 6) ^ 2) by rw [Real.sqrt_sq (by norm_num)], ← Real.sqrt_mul (by positivity)]
    congr 1; ring
  rw [kappa_general P, scalar_scale, e]

/-- Light: `κ = (11/60) √(8π/3)`. -/
theorem kappa_light (P : Premises lightS (1 / (2 * π)) c G ρ H gN) :
    Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = 11 / 60 * √(8 * π / 3) * (c * √(G * ρ)) := by
  rw [kappa_general P, light_scale]

/-- Gravitational waves: `κ = (191/1008) √(8π/3)`. -/
theorem kappa_waves (P : Premises waveS (4 / (2 * π)) c G ρ H gN) :
    Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = 191 / 1008 * √(8 * π / 3) * (c * √(G * ρ)) := by
  rw [kappa_general P, wave_scale]

/-- The three numbers, to four figures. -/
theorem kappa_values : (0.48235 < √(2 * π / 27) ∧ √(2 * π / 27) < 0.48245) ∧
    (0.53055 < 11 / 60 * √(8 * π / 3) ∧ 11 / 60 * √(8 * π / 3) < 0.53070) ∧
    (0.54835 < 191 / 1008 * √(8 * π / 3) ∧ 191 / 1008 * √(8 * π / 3) < 0.54850) := by
  have h1 := Real.pi_gt_d6
  have h2 := Real.pi_lt_d4
  have a1 : 2.8944 < √(8 * π / 3) := Real.lt_sqrt_of_sq_lt (by norm_num at h1 ⊢; linarith)
  have a2 : √(8 * π / 3) < 2.8945 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num at h2 ⊢; linarith
  refine ⟨⟨Real.lt_sqrt_of_sq_lt (by norm_num at h1 ⊢; linarith), ?_⟩, ⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩
  rw [Real.sqrt_lt' (by norm_num)]; norm_num at h2 ⊢; linarith

/-- One half lies between the scalar and the light value and is neither. -/
theorem half_between : √(2 * π / 27) < 1 / 2 ∧ 1 / 2 < 11 / 60 * √(8 * π / 3) := by
  obtain ⟨⟨_, h1⟩, ⟨h2, _⟩, _⟩ := kappa_values
  exact ⟨by linarith, by linarith⟩

/-- **No rational multiple of `c H` gives one half**, because `π` is irrational. -/
theorem rational_never_half (q : ℚ) : (q:ℝ) * √(8 * π / 3) ≠ 1 / 2 := by
  intro h
  have h1 : (q:ℝ) ^ 2 * (8 * π / 3) = 1 / 4 := by
    have := congrArg (· ^ 2) h
    simp only [mul_pow] at this
    rw [Real.sq_sqrt (by positivity)] at this; rw [this]; norm_num
  have hq : (q:ℝ) ≠ 0 := by rintro h0; rw [h0] at h1; norm_num at h1
  refine irrational_pi ⟨3 / (32 * q ^ 2), ?_⟩
  push_cast; field_simp; linarith

/-- **What one half would cost.** If the memory fades `l` times as fast as the Doppler factor, the scale is divided by `l`;
one half is then the choice `l = 2 κ`, no more and no less. -/
theorem rate_for_half (hS : IsSpectrum S S₀) {l : ℝ} (hl : 0 < l) :
    Tendsto (fun y => share S (l * y) / y) (𝓝[>] 0) (𝓝 (1 / (scale S S₀ / l))) ∧
      (scale S S₀ / l * √(8 * π / 3) = 1 / 2 ↔ l = 2 * (scale S S₀ * √(8 * π / 3))) := by
  have hs := scale_pos hS
  have hto : Tendsto (fun y => l * y) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun y : ℝ => l * y) (𝓝 0) (𝓝 (l * 0)) := (continuous_const.mul continuous_id).tendsto 0
      rw [mul_zero] at this; exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with y hy using mem_Ioi.2 (mul_pos hl (mem_Ioi.1 hy))
  refine ⟨?_, ?_⟩
  · have h1 := ((share_small hS).comp hto).const_mul l
    have e : l * (1 / scale S S₀) = 1 / (scale S S₀ / l) := by field_simp
    rw [e] at h1
    refine h1.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with y hy
    have hy' : (0:ℝ) < y := hy
    simp only [Function.comp]; field_simp
  · constructor
    · intro h; field_simp at h ⊢; linarith
    · intro h; field_simp; linarith

/-- The premises can all hold at once, for every spectrum and every positive density. By construction: the Newtonian pull is defined by the law. -/
theorem premises_exist (hS : IsSpectrum S S₀) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) : ∃ H gN, Premises S S₀ c G ρ H gN :=
  ⟨√(8 * π * G * ρ / 3), _, hS, hc, hG, hρ, by positivity, Real.sq_sqrt (by positivity), fun _ _ => rfl⟩

/-! ## 6. Every conformal field, and every mixture of them -/

/-- `|Γ(D + i t)| / Γ(D)`. -/
noncomputable def gam (D t : ℝ) : ℝ := ‖Complex.Gamma (D + t * Complex.I)‖ / Real.Gamma D

/-- What a resting clock in de Sitter space absorbs from a conformal field of dimension `D`, scaled to 1 at zero frequency. -/
noncomputable def fieldS (D t : ℝ) : ℝ := exp (-(π * t)) * gam D t ^ 2

lemma gam_lim {D : ℝ} (hD : 0 < D) (t : ℝ) :
    Tendsto (fun n : ℕ => ∏ j ∈ Finset.range (n + 1), (D + (j:ℝ)) / √((D + (j:ℝ)) ^ 2 + t ^ 2)) atTop (𝓝 (gam D t)) := by
  have h3 := (Complex.GammaSeq_tendsto_Gamma (D + t * Complex.I)).norm.div (Real.GammaSeq_tendsto_Gamma D) (Real.Gamma_pos_of_pos hD).ne'
  refine h3.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with n hn
  change ‖Complex.GammaSeq (D + t * Complex.I) n‖ / Real.GammaSeq D n = _
  have hn' : (0:ℝ) < n := by exact_mod_cast hn
  have e1 : ‖(n:ℂ) ^ ((D:ℂ) + t * Complex.I)‖ = (n:ℝ) ^ D := by
    rw [Complex.norm_natCast_cpow_of_pos hn]; simp
  have e2 : ∀ j : ℕ, ‖(D:ℂ) + t * Complex.I + j‖ = √((D + (j:ℝ)) ^ 2 + t ^ 2) := by
    intro j
    rw [Complex.norm_def, Complex.normSq_apply]; congr 1; simp; ring
  have hn0 : 0 < (n:ℝ) ^ D := by positivity
  rw [Complex.GammaSeq, Real.GammaSeq, norm_div, norm_mul, e1, norm_prod, Finset.prod_div_distrib]
  simp only [e2, Complex.norm_natCast]
  have p1 : 0 < ∏ j ∈ Finset.range (n + 1), (D + (j:ℝ)) := Finset.prod_pos fun j _ => by positivity
  have p2 : 0 < ∏ j ∈ Finset.range (n + 1), √((D + (j:ℝ)) ^ 2 + t ^ 2) := Finset.prod_pos fun j _ => by positivity
  have p3 : (0:ℝ) < n.factorial := by positivity
  field_simp

lemma gam_mono {D E : ℝ} (hD : 0 < D) (h : D ≤ E) (t : ℝ) : gam D t ≤ gam E t := by
  refine le_of_tendsto_of_tendsto' (gam_lim hD t) (gam_lim (hD.trans_le h) t) fun n => ?_
  refine Finset.prod_le_prod (fun j _ => by positivity) fun j _ => ?_
  have h1 : 0 < D + (j:ℝ) := by positivity
  have h2 : 0 < E + (j:ℝ) := by linarith
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  refine (pow_le_pow_iff_left₀ (by positivity) (by positivity) two_ne_zero).1 ?_
  rw [mul_pow, mul_pow, Real.sq_sqrt (by positivity), Real.sq_sqrt (by positivity)]
  have h3 : (D + (j:ℝ)) ^ 2 ≤ (E + (j:ℝ)) ^ 2 := pow_le_pow_left₀ h1.le (by linarith) 2
  nlinarith [mul_le_mul_of_nonneg_right h3 (sq_nonneg t)]

lemma gam_le_one {D : ℝ} (hD : 0 < D) (t : ℝ) : gam D t ≤ 1 := by
  refine le_of_tendsto' (gam_lim hD t) fun n => Finset.prod_le_one (fun j _ => by positivity) fun j _ => ?_
  have h1 : 0 < D + (j:ℝ) := by positivity
  rw [div_le_one (by positivity)]
  exact Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg t])

lemma gam_pos {D : ℝ} (hD : 0 < D) (t : ℝ) : 0 < gam D t :=
  div_pos (norm_pos_iff.2 (Complex.Gamma_ne_zero_of_re_pos (by simpa using hD))) (Real.Gamma_pos_of_pos hD)

lemma gam_zero {D : ℝ} (hD : 0 < D) : gam D 0 = 1 := by
  have h := Real.Gamma_pos_of_pos hD
  unfold gam
  rw [Complex.ofReal_zero, zero_mul, add_zero, Complex.Gamma_ofReal, Complex.norm_real, Real.norm_of_nonneg h.le,
    div_self h.ne']

lemma gam_cont {D : ℝ} (hD : 0 < D) : Continuous (gam D) := by
  refine Continuous.div_const (Continuous.norm ?_) _
  refine continuous_iff_continuousAt.2 fun t => ?_
  have h1 : ContinuousAt Complex.Gamma ((D:ℂ) + t * Complex.I) :=
    (Complex.differentiableAt_Gamma _ fun m hm => by
      have := congrArg Complex.re hm
      simp at this; linarith [(Nat.cast_nonneg m : (0:ℝ) ≤ m)]).continuousAt
  exact ContinuousAt.comp (f := fun t : ℝ => (D:ℂ) + t * Complex.I) h1 (by fun_prop)

lemma gam_succ {D : ℝ} (hD : 0 < D) (t : ℝ) : gam (D + 1) t ^ 2 = (D ^ 2 + t ^ 2) / D ^ 2 * gam D t ^ 2 := by
  have hne : (D:ℂ) + t * Complex.I ≠ 0 := by
    intro h; have := congrArg Complex.re h; simp at this; linarith
  have h1 : Complex.Gamma (((D + 1 : ℝ) : ℂ) + t * Complex.I) = ((D:ℂ) + t * Complex.I) * Complex.Gamma ((D:ℂ) + t * Complex.I) := by
    rw [← Complex.Gamma_add_one _ hne]; congr 1; push_cast; ring
  have h2 : ‖(D:ℂ) + t * Complex.I‖ ^ 2 = D ^ 2 + t ^ 2 := by
    rw [Complex.sq_norm, Complex.normSq_apply]; simp; ring
  have h3 := Real.Gamma_pos_of_pos hD
  unfold gam
  rw [h1, norm_mul, Real.Gamma_add_one hD.ne', div_pow, mul_pow, h2, div_pow]
  field_simp

lemma gam_one {t : ℝ} (ht : 0 < t) : gam 1 t ^ 2 = π * t / sinh (π * t) := by
  have hs : 0 < sinh (π * t) := Real.sinh_pos_iff.2 (by positivity)
  have hs' : Complex.sinh ((π:ℂ) * t) ≠ 0 := by
    rw [← Complex.ofReal_mul, ← Complex.ofReal_sinh]; exact_mod_cast hs.ne'
  have hne : (t:ℂ) * Complex.I ≠ 0 := by simp [ht.ne']
  have h0 : Complex.Gamma (1 + t * Complex.I) * Complex.Gamma (1 - t * Complex.I) = (π:ℂ) * t / Complex.sinh ((π:ℂ) * t) := by
    rw [add_comm, Complex.Gamma_add_one _ hne, mul_assoc, Complex.Gamma_mul_Gamma_one_sub, ← mul_assoc (π:ℂ), Complex.sin_mul_I]
    have := Complex.I_ne_zero
    field_simp
  have hc : Complex.Gamma (1 - t * Complex.I) = (starRingEnd ℂ) (Complex.Gamma (1 + t * Complex.I)) := by
    rw [← Complex.Gamma_conj]; congr 1; simp [sub_eq_add_neg]
  rw [hc, Complex.mul_conj, Complex.normSq_eq_norm_sq, ← Complex.ofReal_mul, ← Complex.ofReal_sinh, ← Complex.ofReal_div] at h0
  have h1 := Complex.ofReal_injective h0
  unfold gam
  rw [Real.Gamma_one, div_one, Complex.ofReal_one]; exact h1

/-- The general spectrum is the scalar one at `D = 1`, light at `D = 2` and gravitational waves at `D = 3`. -/
theorem field_links {t : ℝ} (ht : 0 < t) :
    fieldS 1 t = 2 * π * scalarS t ∧ fieldS 2 t = 2 * π * lightS t ∧ fieldS 3 t = π / 2 * waveS t := by
  have h0 : exp (-(π * t)) * (π * t / sinh (π * t)) = 2 * π * t / (exp (2 * π * t) - 1) := by
    have h4 : exp (-(π * t)) * exp (π * t) = 1 := by rw [← exp_add]; simp
    have h5 : exp (2 * π * t) = exp (π * t) * exp (π * t) := by rw [← exp_add]; ring_nf
    have h6 := den_pos ht
    have hs : 0 < sinh (π * t) := Real.sinh_pos_iff.2 (by positivity)
    rw [← mul_div_assoc, div_eq_div_iff hs.ne' h6.ne', Real.sinh_eq, h5]
    linear_combination (π * t * exp (π * t)) * h4
  have h1 : fieldS 1 t = 2 * π * scalarS t := by
    unfold fieldS scalarS; rw [gam_one ht, h0]; ring
  have h2 : fieldS 2 t = (1 + t ^ 2) * fieldS 1 t := by
    unfold fieldS; rw [show (2:ℝ) = 1 + 1 by norm_num, gam_succ one_pos]; ring
  have h3 : fieldS 3 t = (4 + t ^ 2) / 4 * fieldS 2 t := by
    unfold fieldS; rw [show (3:ℝ) = 2 + 1 by norm_num, gam_succ two_pos]; ring
  refine ⟨h1, ?_, ?_⟩
  · rw [h2, h1]; unfold scalarS lightS; ring
  · rw [h3, h2, h1]; unfold scalarS waveS; ring

lemma exp_int (k : ℕ) : IntegrableOn (fun t : ℝ => t ^ k * exp (-(π * t))) (Ioi 0) := by
  have := integrableOn_rpow_mul_exp_neg_mul_rpow (p := 1) (s := k) (b := π)
    (by linarith [(Nat.cast_nonneg k : (0:ℝ) ≤ k)]) one_pos pi_pos
  simp only [rpow_natCast, rpow_one, neg_mul] at this
  exact this

lemma fieldS_cont {D : ℝ} (hD : 0 < D) : Continuous (fieldS D) :=
  Continuous.mul (by fun_prop) ((gam_cont hD).pow 2)

lemma fieldS_le {D : ℝ} (hD : 0 < D) (t : ℝ) : fieldS D t ≤ exp (-(π * t)) := by
  have h1 := gam_pos hD t
  have h2 := gam_le_one hD t
  exact mul_le_of_le_one_right (exp_pos _).le (pow_le_one₀ h1.le h2)

theorem fieldS_isSpectrum {D : ℝ} (hD : 0 < D) : IsSpectrum (fieldS D) 1 := by
  have hpos : ∀ t, 0 < fieldS D t := fun t => by have := gam_pos hD t; unfold fieldS; positivity
  refine ⟨fun t _ => hpos t, (fieldS_cont hD).continuousOn, ?_, ?_, ⟨1, fun t ht => ?_⟩, one_pos, ?_⟩
  · refine (exp_int 0).mono' (fieldS_cont hD).aestronglyMeasurable (ae_of_all _ fun t => ?_)
    rw [Real.norm_of_nonneg (hpos t).le, pow_zero, one_mul]; exact fieldS_le hD t
  · refine (exp_int 2).mono' (Continuous.mul (by fun_prop) (fieldS_cont hD)).aestronglyMeasurable (ae_of_all _ fun t => ?_)
    have := hpos t
    rw [Real.norm_of_nonneg (by positivity)]
    exact mul_le_mul_of_nonneg_left (fieldS_le hD t) (sq_nonneg t)
  · refine (fieldS_le hD t).trans (exp_le_one_iff.2 ?_)
    have := mul_pos pi_pos ht
    linarith
  · have h1 := (fieldS_cont hD).tendsto 0
    have h2 : fieldS D 0 = 1 := by unfold fieldS; rw [gam_zero hD]; simp
    rw [h2] at h1; exact h1.mono_left nhdsWithin_le_nhds

/-- **The field hardly matters.** Every conformal field of dimension `D ≥ 1` (the unitarity bound) gives a scale between
`1/6` and `2/π²`. -/
theorem every_field {D : ℝ} (hD : 1 ≤ D) : 1 / 6 ≤ scale (fieldS D) 1 ∧ scale (fieldS D) 1 ≤ 2 / π ^ 2 := by
  have hD0 : 0 < D := by linarith
  have hp := pi_pos
  have a1 : area (fieldS 1) = π / 12 := by
    have h1 : area (fieldS 1) = ∫ t in Ioi (0:ℝ), 2 * π * scalarS t :=
      setIntegral_congr_fun measurableSet_Ioi fun t ht => (field_links ht).1
    have h2 : area scalarS = 1 / 24 := by rw [scalar_eq, spec_area]; norm_num
    rw [h1, integral_const_mul]; change 2 * π * area scalarS = _; rw [h2]; ring
  have lo : area (fieldS 1) ≤ area (fieldS D) := by
    refine setIntegral_mono_on (fieldS_isSpectrum one_pos).int0 (fieldS_isSpectrum hD0).int0 measurableSet_Ioi fun t _ => ?_
    have h1 := gam_mono one_pos hD t
    have h2 := gam_pos one_pos t
    exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ h2.le h1 2) (exp_pos _).le
  have hi : area (fieldS D) ≤ 1 / π := by
    have h1 : ∫ t in Ioi (0:ℝ), exp (-(π * t)) = 1 / π := by
      have := integral_exp_mul_Ioi (a := -π) (by linarith) 0
      simp only [neg_mul, mul_zero, exp_zero] at this
      rw [this]; field_simp
    rw [← h1]
    have h2 : IntegrableOn (fun t : ℝ => exp (-(π * t))) (Ioi 0) := by simpa using exp_int 0
    exact setIntegral_mono_on (fieldS_isSpectrum hD0).int0 h2 measurableSet_Ioi fun t _ => fieldS_le hD0 t
  unfold scale
  constructor
  · rw [le_div_iff₀ (by positivity)]; rw [a1] at lo; linarith
  · rw [div_le_iff₀ (by positivity)]
    have : 2 / π ^ 2 * (π / 2 * 1) = 1 / π := by field_simp
    rw [this]; exact hi

/-- The same for `κ`: whatever the field, `0.482 < κ < 0.5866`. -/
theorem kappa_every_field {D : ℝ} (hD : 1 ≤ D) (P : Premises (fieldS D) 1 c G ρ H gN) :
    ∃ κ, (∀ a0, Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = κ * (c * √(G * ρ))) ∧
      √(2 * π / 27) ≤ κ ∧ κ < 0.5866 := by
  refine ⟨scale (fieldS D) 1 * √(8 * π / 3), fun a0 => kappa_general P, ?_, ?_⟩
  · have e : √(2 * π / 27) = (1:ℝ) / 6 * √(8 * π / 3) := by
      rw [show (1:ℝ) / 6 = √((1 / 6) ^ 2) by rw [Real.sqrt_sq (by norm_num)], ← Real.sqrt_mul (by positivity)]
      congr 1; ring
    rw [e]; exact mul_le_mul_of_nonneg_right (every_field hD).1 (Real.sqrt_nonneg _)
  · have h1 := Real.pi_gt_d6
    have h2 := Real.pi_lt_d4
    have a2 : √(8 * π / 3) < 2.8945 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num at h2 ⊢; linarith
    have h3 : 2 / π ^ 2 ≤ 0.20265 := by
      rw [div_le_iff₀ (by positivity)]
      norm_num at h1 ⊢; nlinarith
    calc scale (fieldS D) 1 * √(8 * π / 3) ≤ 0.20265 * √(8 * π / 3) :=
          mul_le_mul_of_nonneg_right ((every_field hD).2.trans h3) (Real.sqrt_nonneg _)
      _ < 0.5866 := by norm_num at a2 ⊢; linarith

/-- A mixture of fields stays between its members. -/
theorem mixture {T : ℝ → ℝ} {T₀ a b l u : ℝ} (hS : IsSpectrum S S₀) (hT : IsSpectrum T T₀) (ha : 0 < a) (hb : 0 < b)
    (h1 : l ≤ scale S S₀ ∧ scale S S₀ ≤ u) (h2 : l ≤ scale T T₀ ∧ scale T T₀ ≤ u) :
    IsSpectrum (fun t => a * S t + b * T t) (a * S₀ + b * T₀) ∧ l ≤ scale (fun t => a * S t + b * T t) (a * S₀ + b * T₀) ∧
      scale (fun t => a * S t + b * T t) (a * S₀ + b * T₀) ≤ u := by
  have s0 := hS.zero_pos
  have t0 := hT.zero_pos
  have hp := pi_pos
  have hi : area (fun t => a * S t + b * T t) = a * area S + b * area T := by
    unfold area
    have e : ∫ t in Ioi (0:ℝ), (a * S t + b * T t) = (∫ t in Ioi (0:ℝ), a * S t) + ∫ t in Ioi (0:ℝ), b * T t :=
      integral_add (hS.int0.const_mul a) (hT.int0.const_mul b)
    rw [e, integral_const_mul, integral_const_mul]
  refine ⟨⟨fun t ht => ?_, ?_, (hS.int0.const_mul a).add (hT.int0.const_mul b), ?_, ?_, by positivity,
    (hS.zero.const_mul a).add (hT.zero.const_mul b)⟩, ?_, ?_⟩
  · have := hS.pos t ht
    have := hT.pos t ht
    positivity
  · exact (continuousOn_const.mul hS.cont).add (continuousOn_const.mul hT.cont)
  · have e : (fun t => t ^ 2 * (a * S t + b * T t)) = fun t => a * (t ^ 2 * S t) + b * (t ^ 2 * T t) := by funext t; ring
    rw [e]; exact (hS.int2.const_mul a).add (hT.int2.const_mul b)
  · obtain ⟨A, hA⟩ := hS.bdd
    obtain ⟨B, hB⟩ := hT.bdd
    exact ⟨a * A + b * B, fun t ht => add_le_add (mul_le_mul_of_nonneg_left (hA t ht) ha.le) (mul_le_mul_of_nonneg_left (hB t ht) hb.le)⟩
  · have g1 := h1.1
    have g2 := h2.1
    unfold scale at g1 g2 ⊢
    rw [le_div_iff₀ (by positivity)] at g1 g2 ⊢
    rw [hi]; nlinarith [mul_le_mul_of_nonneg_left g1 ha.le, mul_le_mul_of_nonneg_left g2 hb.le]
  · have g1 := h1.2
    have g2 := h2.2
    unfold scale at g1 g2 ⊢
    rw [div_le_iff₀ (by positivity)] at g1 g2 ⊢
    rw [hi]; nlinarith [mul_le_mul_of_nonneg_left g1 ha.le, mul_le_mul_of_nonneg_left g2 hb.le]

/-- **Light and gravity**, the two fields thought to be exactly massless (the lightest neutrino could be a third).
Whatever the mixture of the two, `0.5305 < κ < 0.5485`, so `κ` is not `1/2`. -/
theorem light_and_waves {a b : ℝ} (ha : 0 < a) (hb : 0 < b)
    (P : Premises (fun t => a * lightS t + b * waveS t) (a * (1 / (2 * π)) + b * (4 / (2 * π))) c G ρ H gN) :
    ∃ κ, (∀ a0, Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = κ * (c * √(G * ρ))) ∧
      0.5305 < κ ∧ κ < 0.5485 := by
  have e1 := light_scale
  have e2 := wave_scale
  obtain ⟨_, h1, h2⟩ := mixture light_isSpectrum wave_isSpectrum ha hb (l := 11 / 60) (u := 191 / 1008)
    ⟨e1.ge, by rw [e1]; norm_num⟩ ⟨by rw [e2]; norm_num, e2.le⟩
  have h3 := kappa_values.2.1.1
  have h4 := kappa_values.2.2.2
  have h5 := Real.sqrt_nonneg (8 * π / 3)
  refine ⟨_, fun a0 => kappa_general P, ?_, ?_⟩
  · have := mul_le_mul_of_nonneg_right h1 h5
    norm_num at h3 this ⊢; linarith
  · have := mul_le_mul_of_nonneg_right h2 h5
    norm_num at h4 this ⊢; linarith

/-- **Counting fields never gives one half.** Take any whole numbers of scalar, light and gravitational-wave fields. -/
theorem whole_numbers_never_half (n₁ n₂ n₃ : ℕ) :
    scale (fun t => n₁ * scalarS t + n₂ * lightS t + n₃ * waveS t)
      (n₁ * (1 / (2 * π)) + n₂ * (1 / (2 * π)) + n₃ * (4 / (2 * π))) * √(8 * π / 3) ≠ 1 / 2 := by
  have hp := pi_pos
  have a1 : area scalarS = 1 / 24 := by
    have := scalar_scale; unfold scale at this; rw [div_eq_iff (by positivity)] at this; rw [this]; field_simp; norm_num
  have a2 : area lightS = 11 / 240 := by
    have := light_scale; unfold scale at this; rw [div_eq_iff (by positivity)] at this; rw [this]; field_simp; norm_num
  have a3 : area waveS = 191 / 1008 := by
    have := wave_scale; unfold scale at this; rw [div_eq_iff (by positivity)] at this; rw [this]; field_simp; norm_num
  have hi : area (fun t => n₁ * scalarS t + n₂ * lightS t + n₃ * waveS t) = n₁ * (1 / 24) + n₂ * (11 / 240) + n₃ * (191 / 1008) := by
    have i1 := scalar_isSpectrum.int0.const_mul (n₁:ℝ)
    have i2 := light_isSpectrum.int0.const_mul (n₂:ℝ)
    have i3 := wave_isSpectrum.int0.const_mul (n₃:ℝ)
    rw [← a1, ← a2, ← a3]; unfold area
    have e1 : ∫ t in Ioi (0:ℝ), (n₁ * scalarS t + n₂ * lightS t + n₃ * waveS t)
        = (∫ t in Ioi (0:ℝ), (n₁ * scalarS t + n₂ * lightS t)) + ∫ t in Ioi (0:ℝ), n₃ * waveS t := integral_add (i1.add i2) i3
    have e2 : ∫ t in Ioi (0:ℝ), (n₁ * scalarS t + n₂ * lightS t)
        = (∫ t in Ioi (0:ℝ), n₁ * scalarS t) + ∫ t in Ioi (0:ℝ), n₂ * lightS t := integral_add i1 i2
    rw [e1, e2, integral_const_mul, integral_const_mul, integral_const_mul]
  have hs : scale (fun t => n₁ * scalarS t + n₂ * lightS t + n₃ * waveS t)
      (n₁ * (1 / (2 * π)) + n₂ * (1 / (2 * π)) + n₃ * (4 / (2 * π)))
      = (((n₁ * (1 / 24) + n₂ * (11 / 240) + n₃ * (191 / 1008)) * 4 / (n₁ + n₂ + 4 * n₃) : ℚ) : ℝ) := by
    unfold scale; rw [hi]; push_cast
    have e : π / 2 * (n₁ * (1 / (2 * π)) + n₂ * (1 / (2 * π)) + n₃ * (4 / (2 * π))) = ((n₁:ℝ) + n₂ + 4 * n₃) / 4 := by field_simp; ring
    rw [e, div_div_eq_mul_div]
  rw [hs]; exact rational_never_half _

/-- **A tuned mixture does.** One real mixing weight, chosen for the purpose, makes scalar plus light give exactly one half. -/
theorem tuned_mixture : ∃ a b : ℝ, 0 < a ∧ 0 < b ∧ IsSpectrum (fun t => a * scalarS t + b * lightS t) (a * (1 / (2 * π)) + b * (1 / (2 * π))) ∧
    scale (fun t => a * scalarS t + b * lightS t) (a * (1 / (2 * π)) + b * (1 / (2 * π))) * √(8 * π / 3) = 1 / 2 := by
  have hp := pi_pos
  have hr : 0 < √(8 * π / 3) := by positivity
  obtain ⟨⟨_, h1⟩, ⟨h2, _⟩, _⟩ := kappa_values
  have e0 : √(2 * π / 27) = (1:ℝ) / 6 * √(8 * π / 3) := by
    rw [show (1:ℝ) / 6 = √((1 / 6) ^ 2) by rw [Real.sqrt_sq (by norm_num)], ← Real.sqrt_mul (by positivity)]
    congr 1; ring
  rw [e0] at h1
  set r := √(8 * π / 3) with hrd
  have ha : 0 < 11 / 60 * r - 1 / 2 := by linarith
  have hb : 0 < 1 / 2 - 1 / 6 * r := by linarith
  have a1 : area scalarS = 1 / 24 := by
    have := scalar_scale; unfold scale at this; rw [div_eq_iff (by positivity)] at this; rw [this]; field_simp; norm_num
  have a2 : area lightS = 11 / 240 := by
    have := light_scale; unfold scale at this; rw [div_eq_iff (by positivity)] at this; rw [this]; field_simp; norm_num
  have hsp := mixture scalar_isSpectrum light_isSpectrum ha hb (l := 0) (u := 1)
    ⟨by rw [scalar_scale]; norm_num, by rw [scalar_scale]; norm_num⟩ ⟨by rw [light_scale]; norm_num, by rw [light_scale]; norm_num⟩
  refine ⟨_, _, ha, hb, hsp.1, ?_⟩
  have hi : area (fun t => (11 / 60 * r - 1 / 2) * scalarS t + (1 / 2 - 1 / 6 * r) * lightS t)
      = (11 / 60 * r - 1 / 2) * (1 / 24) + (1 / 2 - 1 / 6 * r) * (11 / 240) := by
    rw [← a1, ← a2]; unfold area
    have e : ∫ t in Ioi (0:ℝ), ((11 / 60 * r - 1 / 2) * scalarS t + (1 / 2 - 1 / 6 * r) * lightS t)
        = (∫ t in Ioi (0:ℝ), (11 / 60 * r - 1 / 2) * scalarS t) + ∫ t in Ioi (0:ℝ), (1 / 2 - 1 / 6 * r) * lightS t :=
      integral_add (scalar_isSpectrum.int0.const_mul _) (light_isSpectrum.int0.const_mul _)
    rw [e, integral_const_mul, integral_const_mul]
  unfold scale; rw [hi]
  have e1 : π / 2 * ((11 / 60 * r - 1 / 2) * (1 / (2 * π)) + (1 / 2 - 1 / 6 * r) * (1 / (2 * π))) = r / 240 := by field_simp; ring
  rw [e1]; field_simp; ring

/-! ## 7. The mechanism has had no time to act -/

/-- A memory no longer than `X`: a weight on past times that is non-negative, adds up to one and vanishes beyond `X`. -/
structure IsMemory (w : ℝ → ℝ) (X : ℝ) : Prop where
  nonneg : ∀ x, 0 ≤ w x
  int : IntegrableOn w (Ioi 0)
  unit : ∫ x in Ioi 0, w x = 1
  cut : ∀ x, X < x → w x = 0

lemma wave_int {w : ℝ → ℝ} (hw : IntegrableOn w (Ioi 0)) (t s : ℝ) :
    Integrable (fun x : ℝ => ((w x : ℝ) : ℂ) * Complex.exp (((t * (x - s) : ℝ) : ℂ) * Complex.I)) (volume.restrict (Ioi 0)) := by
  refine Integrable.mono' hw.norm ?_ (ae_of_all _ fun x => ?_)
  · exact (Complex.continuous_ofReal.comp_aestronglyMeasurable hw.1).mul (Continuous.aestronglyMeasurable (by fun_prop))
  · rw [norm_mul, Complex.norm_exp_ofReal_mul_I, mul_one, Complex.norm_real]

/-- What a memory no longer than `X` leaves of a wave of frequency `t`. -/
lemma wave_floor {w : ℝ → ℝ} {X : ℝ} (hw : IsMemory w X) (t : ℝ) :
    1 - t ^ 2 * X ^ 2 / 4 ≤ ‖∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (Complex.I * t * x)‖ ^ 2 := by
  have hshift : (∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (((t * (x - X / 2) : ℝ) : ℂ) * Complex.I))
      = Complex.exp (((-(t * (X / 2)) : ℝ) : ℂ) * Complex.I) * ∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (Complex.I * t * x) := by
    rw [← integral_const_mul]
    congr 1; funext x
    rw [mul_left_comm, ← Complex.exp_add]; congr 2; push_cast; ring
  have hn : ‖∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (Complex.I * t * x)‖
      = ‖∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (((t * (x - X / 2) : ℝ) : ℂ) * Complex.I)‖ := by
    rw [hshift, norm_mul, Complex.norm_exp_ofReal_mul_I, one_mul]
  have hre : 1 - t ^ 2 * X ^ 2 / 8 ≤ (∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (((t * (x - X / 2) : ℝ) : ℂ) * Complex.I)).re := by
    have h1 : (∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (((t * (x - X / 2) : ℝ) : ℂ) * Complex.I)).re
        = ∫ x in Ioi (0:ℝ), (((w x : ℝ) : ℂ) * Complex.exp (((t * (x - X / 2) : ℝ) : ℂ) * Complex.I)).re :=
      (Complex.reCLM.integral_comp_comm (wave_int hw.int t (X / 2))).symm
    have h2 : (1 - t ^ 2 * X ^ 2 / 8) = ∫ x in Ioi (0:ℝ), w x * (1 - t ^ 2 * X ^ 2 / 8) := by
      rw [integral_mul_const, hw.unit, one_mul]
    rw [h1, h2]
    refine setIntegral_mono_on (hw.int.mul_const _) (wave_int hw.int t (X / 2)).re measurableSet_Ioi fun x hx => ?_
    have hx' : (0:ℝ) < x := hx
    rw [Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re]
    rcases le_or_gt x X with h | h
    · refine mul_le_mul_of_nonneg_left ?_ (hw.nonneg x)
      have h3 := Real.one_sub_sq_div_two_le_cos (x := t * (x - X / 2))
      have h4 : (x - X / 2) ^ 2 ≤ X ^ 2 / 4 := by nlinarith
      have h5 : (t * (x - X / 2)) ^ 2 ≤ t ^ 2 * (X ^ 2 / 4) := by
        rw [mul_pow]; exact mul_le_mul_of_nonneg_left h4 (sq_nonneg t)
      linarith
    · rw [hw.cut x h]; simp
  rw [hn]
  have h6 := hre.trans (Complex.re_le_norm _)
  set N := ‖∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (((t * (x - X / 2) : ℝ) : ℂ) * Complex.I)‖ with hN
  have h7 : 0 ≤ N := norm_nonneg _
  rcases le_or_gt 0 (1 - t ^ 2 * X ^ 2 / 8) with h | h
  · have h8 := pow_le_pow_left₀ h h6 2
    nlinarith [sq_nonneg (t ^ 2 * X ^ 2 / 8)]
  · nlinarith [sq_nonneg N]

lemma wave_le_one {w : ℝ → ℝ} {X : ℝ} (hw : IsMemory w X) (t : ℝ) :
    ‖∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (Complex.I * t * x)‖ ≤ 1 := by
  refine (norm_integral_le_integral_norm _).trans ?_
  rw [← hw.unit]
  refine le_of_eq ?_
  congr 1; funext x
  have : Complex.I * t * x = ((t * x : ℝ) : ℂ) * Complex.I := by push_cast; ring
  rw [norm_mul, this, Complex.norm_exp_ofReal_mul_I, mul_one, Complex.norm_real, Real.norm_of_nonneg (hw.nonneg x)]

lemma wave_cont {w : ℝ → ℝ} (hw : IntegrableOn w (Ioi 0)) :
    Continuous fun t : ℝ => ∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (Complex.I * t * x) := by
  refine continuous_of_dominated (bound := fun x => ‖w x‖) (fun t => ?_) (fun t => ae_of_all _ fun x => ?_) hw.norm
    (ae_of_all _ fun x => by fun_prop)
  · exact (Complex.continuous_ofReal.comp_aestronglyMeasurable hw.1).mul (Continuous.aestronglyMeasurable (by fun_prop))
  · have : Complex.I * t * x = ((t * x : ℝ) : ℂ) * Complex.I := by push_cast; ring
    rw [norm_mul, this, Complex.norm_exp_ofReal_mul_I, mul_one, Complex.norm_real]

/-- **No time to forget.** Whatever its form, a memory no longer than `X` leaves at least the share `1 - ⟨t²⟩ X² / 4` of the
noise power. Times are in units of `1 / H`. -/
theorem age_floor (hS : IsSpectrum S S₀) {w : ℝ → ℝ} {X : ℝ} (hw : IsMemory w X) :
    1 - meanSq S * X ^ 2 / 4 ≤ kept S w := by
  have hA := area_pos hS
  have hi : IntegrableOn (fun t : ℝ => S t * ‖∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (Complex.I * t * x)‖ ^ 2) (Ioi 0) := by
    refine hS.int0.mono' ?_ ?_
    · exact (hS.cont.mul ((wave_cont hw.int).norm.pow 2).continuousOn).aestronglyMeasurable measurableSet_Ioi
    · refine ae_restrict_of_forall_mem measurableSet_Ioi fun t ht => ?_
      have h1 := hS.pos t ht
      rw [Real.norm_of_nonneg (by positivity)]
      exact mul_le_of_le_one_right h1.le (pow_le_one₀ (norm_nonneg _) (wave_le_one hw t))
  have h1 : area S - (∫ t in Ioi 0, t ^ 2 * S t) * (X ^ 2 / 4) ≤
      ∫ t in Ioi (0:ℝ), S t * ‖∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (Complex.I * t * x)‖ ^ 2 := by
    rw [area, ← integral_mul_const, ← integral_sub hS.int0 (hS.int2.mul_const _)]
    refine setIntegral_mono_on (hS.int0.sub (hS.int2.mul_const _)) hi measurableSet_Ioi fun t ht => ?_
    have h2 := mul_le_mul_of_nonneg_left (wave_floor hw t) (hS.pos t ht).le
    calc S t - t ^ 2 * S t * (X ^ 2 / 4) = S t * (1 - t ^ 2 * X ^ 2 / 4) := by ring
      _ ≤ _ := h2
  unfold kept meanSq
  rw [le_div_iff₀ hA]
  have h3 : (1 - (∫ t in Ioi 0, t ^ 2 * S t) / area S * X ^ 2 / 4) * area S = area S - (∫ t in Ioi 0, t ^ 2 * S t) * (X ^ 2 / 4) := by
    field_simp
  rw [h3]; exact h1

lemma fieldS_meanSq {D : ℝ} (hD : 1 ≤ D) : meanSq (fieldS D) ≤ 24 / π ^ 4 := by
  have hD0 : 0 < D := by linarith
  have hp := pi_pos
  have hA := area_pos (fieldS_isSpectrum hD0)
  have h1 : ∫ t in Ioi (0:ℝ), t ^ 2 * exp (-(π * t)) = 2 / π ^ 3 := by
    have h2 := Real.integral_rpow_mul_exp_neg_mul_Ioi (a := 3) (r := π) (by norm_num) hp
    have h3 : Gamma (3:ℝ) = 2 := by
      have h := Real.Gamma_nat_eq_factorial 2
      rw [show ((2:ℕ):ℝ) + 1 = 3 by norm_num] at h
      rw [h]; norm_num [Nat.factorial]
    have h4 : (1 / π) ^ (3:ℝ) = 1 / π ^ 3 := by
      rw [show (3:ℝ) = ((3:ℕ):ℝ) by norm_num, rpow_natCast, one_div_pow]
    rw [h3, h4] at h2
    calc ∫ t in Ioi (0:ℝ), t ^ 2 * exp (-(π * t)) = ∫ t in Ioi (0:ℝ), t ^ ((3:ℝ) - 1) * exp (-(π * t)) := by
          refine setIntegral_congr_fun measurableSet_Ioi fun t _ => ?_
          have : ((3:ℝ) - 1) = ((2:ℕ):ℝ) := by norm_num
          simp only [this, rpow_natCast]
      _ = 1 / π ^ 3 * 2 := h2
      _ = 2 / π ^ 3 := by ring
  have h5 : ∫ t in Ioi (0:ℝ), t ^ 2 * fieldS D t ≤ 2 / π ^ 3 := by
    rw [← h1]
    exact setIntegral_mono_on (fieldS_isSpectrum hD0).int2 (exp_int 2) measurableSet_Ioi
      fun t _ => mul_le_mul_of_nonneg_left (fieldS_le hD0 t) (sq_nonneg t)
  have h6 : π / 12 ≤ area (fieldS D) := by
    have := (every_field hD).1
    unfold scale at this
    rw [le_div_iff₀ (by positivity)] at this; linarith
  unfold meanSq
  rw [div_le_iff₀ hA]
  have h7 : 24 / π ^ 4 * (π / 12) = 2 / π ^ 3 := by field_simp; norm_num
  calc ∫ t in Ioi (0:ℝ), t ^ 2 * fieldS D t ≤ 24 / π ^ 4 * (π / 12) := by rw [h7]; exact h5
    _ ≤ 24 / π ^ 4 * area (fieldS D) := mul_le_mul_of_nonneg_left h6 (by positivity)

/-- **Our universe is too young for this mechanism.** With any conformal field of dimension `D ≥ 1` and any memory no longer
than `1 / H`, at least 93 per cent of the noise survives, however weak the pull. -/
theorem too_young {D : ℝ} (hD : 1 ≤ D) {w : ℝ → ℝ} {X : ℝ} (hw : IsMemory w X) (h0 : 0 ≤ X) (h1 : X ≤ 1) :
    0.93 < kept (fieldS D) w := by
  have h2 := age_floor (fieldS_isSpectrum (by linarith : 0 < D)) hw
  have h3 := fieldS_meanSq hD
  have h4 := Real.pi_gt_d2
  have h5 : 24 / π ^ 4 ≤ 0.25 := by
    rw [div_le_iff₀ (by positivity)]
    have h6 : (3.14:ℝ) ^ 4 ≤ π ^ 4 := pow_le_pow_left₀ (by norm_num) h4.le 4
    norm_num at h6 ⊢; linarith
  have h7 : X ^ 2 ≤ 1 := by nlinarith
  have h8 : meanSq (fieldS D) * X ^ 2 ≤ 0.25 * 1 :=
    mul_le_mul (h3.trans h5) h7 (sq_nonneg X) (by norm_num)
  norm_num at h8 ⊢; linarith

lemma kept_le_one (hS : IsSpectrum S S₀) {w : ℝ → ℝ} {X : ℝ} (hw : IsMemory w X) : kept S w ≤ 1 := by
  unfold kept
  rw [div_le_one (area_pos hS), area]
  have hi : IntegrableOn (fun t : ℝ => S t * ‖∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (Complex.I * t * x)‖ ^ 2) (Ioi 0) := by
    refine hS.int0.mono' ?_ ?_
    · exact (hS.cont.mul ((wave_cont hw.int).norm.pow 2).continuousOn).aestronglyMeasurable measurableSet_Ioi
    · refine ae_restrict_of_forall_mem measurableSet_Ioi fun t ht => ?_
      have h1 := hS.pos t ht
      rw [Real.norm_of_nonneg (by positivity)]
      exact mul_le_of_le_one_right h1.le (pow_le_one₀ (norm_nonneg _) (wave_le_one hw t))
  exact setIntegral_mono_on hi hS.int0 measurableSet_Ioi fun t ht =>
    mul_le_of_le_one_right (hS.pos t ht).le (pow_le_one₀ (norm_nonneg _) (wave_le_one hw t))

/-- The Doppler memory of premise B2, cut at the age `X` and normalised again, is a memory no longer than `X`. -/
theorem doppler_cut (y : ℝ) {X : ℝ} (hX : 0 < X) :
    IsMemory (fun x => if x ≤ X then doppler (y * x) / ∫ u in Ioc 0 X, doppler (y * u) else 0) X := by
  have e : ∀ r, doppler r = exp (-r) := cosh_sub_sinh
  have hc : Continuous fun u : ℝ => doppler (y * u) := by simp only [e]; fun_prop
  have hZ : 0 < ∫ u in Ioc 0 X, doppler (y * u) := by
    rw [← intervalIntegral.integral_of_le hX.le]
    exact intervalIntegral.intervalIntegral_pos_of_pos (hc.intervalIntegrable 0 X) (fun u => by rw [e]; exact exp_pos _) hX
  set Z := ∫ u in Ioc 0 X, doppler (y * u) with hZd
  have i1 : IntegrableOn (fun x => doppler (y * x) / Z) (Ioc 0 X) := (hc.integrableOn_Ioc).div_const Z
  have c1 : EqOn (fun x => doppler (y * x) / Z) (fun x => if x ≤ X then doppler (y * x) / Z else 0) (Ioc 0 X) :=
    fun x hx => (ite_eq_left hx.2).symm
  have c2 : EqOn (fun _ => (0:ℝ)) (fun x => if x ≤ X then doppler (y * x) / Z else 0) (Ioi X) :=
    fun x hx => (ite_eq_right (not_le.2 hx)).symm
  have j1 : IntegrableOn (fun x => if x ≤ X then doppler (y * x) / Z else 0) (Ioc 0 X) := i1.congr_fun c1 measurableSet_Ioc
  have j2 : IntegrableOn (fun x => if x ≤ X then doppler (y * x) / Z else 0) (Ioi X) :=
    integrableOn_zero.congr_fun c2 measurableSet_Ioi
  refine ⟨fun x => ?_, ?_, ?_, fun x hx => ite_eq_right (not_le.2 hx)⟩
  · by_cases h : x ≤ X
    · simp only [ite_eq_left h]; rw [e]; positivity
    · simp only [ite_eq_right h]; exact le_rfl
  · rw [← Ioc_union_Ioi_eq_Ioi hX.le]; exact j1.union j2
  · rw [← Ioc_union_Ioi_eq_Ioi hX.le, setIntegral_union Ioc_disjoint_Ioi_same measurableSet_Ioi j1 j2,
      ← setIntegral_congr_fun measurableSet_Ioc c1, ← setIntegral_congr_fun measurableSet_Ioi c2, integral_div, ← hZd]
    simp [hZ.ne']

/-! ## Every wrong twin is false -/

lemma area_scalar : area scalarS = 1 / 24 := by rw [scalar_eq, spec_area]; norm_num

lemma meanSq_scalar : meanSq scalarS = 1 / 10 := by
  have e : (fun t : ℝ => t ^ 2 * scalarS t) = fun t => t ^ 2 * bose t := by funext t; unfold scalarS bose; ring
  unfold meanSq; rw [area_scalar, e, moment_two]; norm_num

lemma share_one : 9 / 10 ≤ share scalarS 1 := by
  have := share_large scalar_isSpectrum one_pos
  rw [meanSq_scalar] at this; norm_num at this; linarith

theorem doppler_rule_false : ¬ ((∀ r s, doppler (r + s) = doppler r * doppler s) ∧ HasDerivAt doppler (-2) 0) := fun h => by
  have := h.2.unique doppler_rule.2
  norm_num at this

theorem memory_fixed_false : ¬ ∀ {f : ℝ → ℝ} {k : ℝ} (_ : 0 < k) (_ : ∀ s t, f (s + t) = f s * f t)
    (_ : HasDerivAt f (-k) 0) (x : ℝ), f x / ∫ t in Ioi 0, f t = 2 * k * exp (-(k * x)) := fun h => by
  have h1 := h one_pos doppler_rule.1 doppler_rule.2 0
  rw [memory_fixed one_pos doppler_rule.1 doppler_rule.2 0] at h1
  norm_num at h1

theorem memory_gain_false : ¬ ∀ {k : ℝ} (_ : 0 < k) (w : ℝ),
    ‖∫ x in Ioi (0:ℝ), ((k * exp (-(k * x)) : ℝ) : ℂ) * Complex.exp (Complex.I * w * x)‖ ^ 2 = k ^ 2 / (w ^ 2 + 2 * k ^ 2) := fun h => by
  have h1 := h one_pos 0
  rw [memory_gain one_pos 0] at h1
  norm_num at h1

theorem kept_doppler_false : ¬ ∀ (S : ℝ → ℝ) {y : ℝ} (_ : 0 < y),
    kept S (fun x => doppler (y * x) / ∫ u in Ioi 0, doppler (y * u)) = share S (2 * y) := fun h => by
  have h1 := h scalarS one_pos
  rw [kept_doppler scalarS one_pos] at h1
  have := share_strictMono scalar_isSpectrum (show (1:ℝ) ∈ Ioi 0 from mem_Ioi.2 one_pos)
    (show (2 * 1:ℝ) ∈ Ioi 0 from mem_Ioi.2 (by norm_num)) (by norm_num)
  linarith

theorem share_bounds_false : ¬ ∀ {S : ℝ → ℝ} {S₀ : ℝ} (_ : IsSpectrum S S₀) {y : ℝ} (_ : 0 < y),
    0 < share S y ∧ share S y < 1 / 2 := fun h => by
  have := (h scalar_isSpectrum one_pos).2
  linarith [share_one]

theorem share_strictMono_false : ¬ ∀ {S : ℝ → ℝ} {S₀ : ℝ} (_ : IsSpectrum S S₀), StrictAntiOn (share S) (Ioi 0) := fun h => by
  have h1 := h scalar_isSpectrum (mem_Ioi.2 one_pos : (1:ℝ) ∈ Ioi 0) (mem_Ioi.2 two_pos : (2:ℝ) ∈ Ioi 0) one_lt_two
  have h2 := share_strictMono scalar_isSpectrum (mem_Ioi.2 one_pos : (1:ℝ) ∈ Ioi 0) (mem_Ioi.2 two_pos : (2:ℝ) ∈ Ioi 0) one_lt_two
  exact lt_asymm h1 h2

theorem any_memory_false : ¬ ∀ {S : ℝ → ℝ} {S₀ : ℝ} (_ : IsSpectrum S S₀) {K : ℝ → ℝ} (_ : ContinuousOn K (Ioi 0))
    (_ : IntegrableOn K (Ioi 0)), Tendsto (fun y => (∫ t in Ioi 0, S t * K (t / y)) / area S / y) (𝓝[>] 0)
      (𝓝 (2 * S₀ * (∫ s in Ioi 0, K s) / area S)) := fun h => by
  have c1 : ContinuousOn (fun s : ℝ => (1 + s ^ 2)⁻¹) (Ioi 0) :=
    Continuous.continuousOn (Continuous.inv₀ (by fun_prop) fun s => by positivity)
  have i1 : IntegrableOn (fun s : ℝ => (1 + s ^ 2)⁻¹) (Ioi 0) := integrable_inv_one_add_sq.integrableOn
  have h1 := tendsto_nhds_unique (h scalar_isSpectrum c1 i1) (any_memory scalar_isSpectrum c1 i1)
  rw [integral_Ioi_inv_one_add_sq, arctan_zero, sub_zero, area_scalar] at h1
  have h2 := pi_pos
  have e1 : 2 * (1 / (2 * π)) * (π / 2) / (1 / 24) = 12 := by field_simp; norm_num
  have e2 : 1 / (2 * π) * (π / 2) / (1 / 24) = 6 := by field_simp; norm_num
  rw [e1, e2] at h1; norm_num at h1

theorem share_small_false : ¬ ∀ {S : ℝ → ℝ} {S₀ : ℝ} (_ : IsSpectrum S S₀),
    Tendsto (fun y => share S y / y) (𝓝[>] 0) (𝓝 (2 / scale S S₀)) := fun h => by
  have := tendsto_nhds_unique (h scalar_isSpectrum) (share_small scalar_isSpectrum)
  rw [scalar_scale] at this; norm_num at this

theorem share_large_false : ¬ ∀ {S : ℝ → ℝ} {S₀ : ℝ} (_ : IsSpectrum S S₀) {y : ℝ} (_ : 0 < y),
    meanSq S / y ^ 2 ≤ 1 - share S y := fun h => by
  have h1 := h scalar_isSpectrum (y := 1 / 10) (by norm_num)
  have h2 := (share_bounds scalar_isSpectrum (y := 1 / 10) (by norm_num)).1
  rw [meanSq_scalar] at h1
  have e : (1:ℝ) / 10 / (1 / 10) ^ 2 = 10 := by norm_num
  rw [e] at h1; linarith

theorem one_pull_false : ¬ ∀ {S : ℝ → ℝ} {S₀ : ℝ} (_ : IsSpectrum S S₀) {h : ℝ} (_ : 0 < h) {n : ℝ} (_ : 0 < n),
    ∃! g, (0 < g ∧ g ≤ n) ∧ newton S h g = n := fun H => by
  obtain ⟨g, ⟨⟨h1, h2⟩, h3⟩, _⟩ := H scalar_isSpectrum one_pos one_pos
  have : newton scalarS 1 g < g := mul_lt_of_lt_one_right h1 (share_bounds scalar_isSpectrum (div_pos h1 one_pos)).2
  linarith

theorem flat_curve_false : ¬ ∀ {S : ℝ → ℝ} {S₀ : ℝ} (_ : IsSpectrum S S₀) {h K : ℝ} (_ : 0 < h) (_ : 0 < K) {g : ℝ → ℝ}
    (_ : ∀ r, 0 < r → 0 < g r ∧ newton S h (g r) = K / r ^ 2),
    Tendsto (fun r => (r * g r) ^ 2) atTop (𝓝 (2 * K * (scale S S₀ * h))) := fun H => by
  have ex : ∀ r : ℝ, ∃ g : ℝ, 0 < r → 0 < g ∧ newton scalarS 1 g = 1 / r ^ 2 := by
    intro r
    by_cases hr : 0 < r
    · obtain ⟨g, hg, _⟩ := one_pull scalar_isSpectrum one_pos (show (0:ℝ) < 1 / r ^ 2 by positivity)
      exact ⟨g, fun _ => hg⟩
    · exact ⟨0, fun h => absurd h hr⟩
  choose g hg using ex
  have := tendsto_nhds_unique (H scalar_isSpectrum one_pos one_pos hg) (flat_curve scalar_isSpectrum one_pos one_pos hg)
  rw [scalar_scale] at this; norm_num at this

theorem scalar_isSpectrum_false : ¬ IsSpectrum scalarS (1 / π) := fun h => by
  have h1 := tendsto_nhds_unique h.zero scalar_isSpectrum.zero
  rw [div_eq_div_iff (by positivity) (by positivity)] at h1; linarith [pi_pos]
theorem light_isSpectrum_false : ¬ IsSpectrum lightS (1 / π) := fun h => by
  have h1 := tendsto_nhds_unique h.zero light_isSpectrum.zero
  rw [div_eq_div_iff (by positivity) (by positivity)] at h1; linarith [pi_pos]
theorem wave_isSpectrum_false : ¬ IsSpectrum waveS (1 / (2 * π)) := fun h => by
  have h1 := tendsto_nhds_unique h.zero wave_isSpectrum.zero
  rw [div_eq_div_iff (by positivity) (by positivity)] at h1; linarith [pi_pos]

theorem thermal_one_false : ¬ ∫ t in Ioi (0:ℝ), t / (exp (2 * π * t) - 1) = 1 / 12 := by rw [thermal_one]; norm_num
theorem thermal_three_false : ¬ ∫ t in Ioi (0:ℝ), t ^ 3 / (exp (2 * π * t) - 1) = 1 / 120 := by rw [thermal_three]; norm_num
theorem thermal_five_false : ¬ ∫ t in Ioi (0:ℝ), t ^ 5 / (exp (2 * π * t) - 1) = 1 / 252 := by rw [thermal_five]; norm_num
theorem scalar_scale_false : ¬ scale scalarS (1 / (2 * π)) = 1 / 3 := by rw [scalar_scale]; norm_num
theorem light_scale_false : ¬ scale lightS (1 / (2 * π)) = 11 / 30 := by rw [light_scale]; norm_num
theorem wave_scale_false : ¬ scale waveS (4 / (2 * π)) = 191 / 504 := by rw [wave_scale]; norm_num

theorem kappa_general_false : ¬ ∀ {S : ℝ → ℝ} {S₀ : ℝ} {gN : ℝ → ℝ} {c G ρ H a0 : ℝ} (_ : Premises S S₀ c G ρ H gN),
    Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = 2 * scale S S₀ * √(8 * π / 3) * (c * √(G * ρ)) := fun h => by
  obtain ⟨H, gN, P⟩ := premises_exist scalar_isSpectrum (one_pos : (0:ℝ) < 1) (one_pos : (0:ℝ) < 1) (one_pos : (0:ℝ) < 1)
  have h1 := (h P).1 ((kappa_general P).2 rfl)
  rw [scalar_scale] at h1
  have : 0 < √(8 * π / 3) := by positivity
  simp only [mul_one, Real.sqrt_one] at h1; linarith

theorem kappa_scalar_false : ¬ ∀ {gN : ℝ → ℝ} {c G ρ H a0 : ℝ} (_ : Premises scalarS (1 / (2 * π)) c G ρ H gN),
    Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = 1 / 2 * (c * √(G * ρ)) := fun h => by
  obtain ⟨H, gN, P⟩ := premises_exist scalar_isSpectrum (one_pos : (0:ℝ) < 1) (one_pos : (0:ℝ) < 1) (one_pos : (0:ℝ) < 1)
  have h1 := (h P).1 ((kappa_scalar P).2 rfl)
  simp only [mul_one, Real.sqrt_one] at h1; linarith [half_between.1]

theorem kappa_light_false : ¬ ∀ {gN : ℝ → ℝ} {c G ρ H a0 : ℝ} (_ : Premises lightS (1 / (2 * π)) c G ρ H gN),
    Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = 1 / 2 * (c * √(G * ρ)) := fun h => by
  obtain ⟨H, gN, P⟩ := premises_exist light_isSpectrum (one_pos : (0:ℝ) < 1) (one_pos : (0:ℝ) < 1) (one_pos : (0:ℝ) < 1)
  have h1 := (h P).1 ((kappa_light P).2 rfl)
  simp only [mul_one, Real.sqrt_one] at h1; linarith [half_between.2]

theorem kappa_waves_false : ¬ ∀ {gN : ℝ → ℝ} {c G ρ H a0 : ℝ} (_ : Premises waveS (4 / (2 * π)) c G ρ H gN),
    Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = 1 / 2 * (c * √(G * ρ)) := fun h => by
  obtain ⟨H, gN, P⟩ := premises_exist wave_isSpectrum (one_pos : (0:ℝ) < 1) (one_pos : (0:ℝ) < 1) (one_pos : (0:ℝ) < 1)
  have h1 := (h P).1 ((kappa_waves P).2 rfl)
  simp only [mul_one, Real.sqrt_one] at h1; linarith [kappa_values.2.2.1]

theorem kappa_values_false : ¬ ((0.4825 < √(2 * π / 27) ∧ √(2 * π / 27) < 0.48245) ∧
    (0.53055 < 11 / 60 * √(8 * π / 3) ∧ 11 / 60 * √(8 * π / 3) < 0.53070) ∧
    (0.54835 < 191 / 1008 * √(8 * π / 3) ∧ 191 / 1008 * √(8 * π / 3) < 0.54850)) := fun h => by
  linarith [h.1.1, kappa_values.1.2]

theorem half_between_false : ¬ (1 / 2 < √(2 * π / 27) ∧ 1 / 2 < 11 / 60 * √(8 * π / 3)) := fun h => by
  linarith [h.1, half_between.1]

theorem rational_never_half_false : ¬ ∀ q : ℝ, (q:ℝ) * √(8 * π / 3) ≠ 1 / 2 := fun h => by
  have : 0 < √(8 * π / 3) := by positivity
  exact h (1 / (2 * √(8 * π / 3))) (by field_simp)

theorem rate_for_half_false : ¬ ∀ {S : ℝ → ℝ} {S₀ : ℝ} (_ : IsSpectrum S S₀) {l : ℝ} (_ : 0 < l),
    Tendsto (fun y => share S (l * y) / y) (𝓝[>] 0) (𝓝 (1 / (scale S S₀ / l))) ∧
      (scale S S₀ / l * √(8 * π / 3) = 1 / 2 ↔ l = scale S S₀ * √(8 * π / 3)) := fun h => by
  have h0 := scale_pos scalar_isSpectrum
  have h1 : 0 < 2 * (scale scalarS (1 / (2 * π)) * √(8 * π / 3)) := by positivity
  have h2 := (h scalar_isSpectrum h1).2.1 ((rate_for_half scalar_isSpectrum h1).2.2 rfl)
  linarith

theorem premises_exist_false : ¬ ∀ {S : ℝ → ℝ} {S₀ : ℝ} {c G ρ : ℝ} (_ : IsSpectrum S S₀) (_ : 0 < c) (_ : 0 < G) (_ : ρ < 0),
    ∃ H gN, Premises S S₀ c G ρ H gN := fun h => by
  obtain ⟨H, gN, P⟩ := h scalar_isSpectrum (one_pos : (0:ℝ) < 1) (one_pos : (0:ℝ) < 1) (by norm_num : (-1:ℝ) < 0)
  linarith [P.rho_pos]

theorem field_links_false : ¬ ∀ {t : ℝ} (_ : 0 < t),
    fieldS 1 t = 2 * π * scalarS t ∧ fieldS 2 t = π * lightS t ∧ fieldS 3 t = π / 2 * waveS t := fun h => by
  have h1 := (h one_pos).2.1
  rw [(field_links one_pos).2.1] at h1
  have h2 : 0 < π * lightS 1 := mul_pos pi_pos (light_isSpectrum.pos 1 one_pos)
  linarith

theorem fieldS_isSpectrum_false : ¬ ∀ {D : ℝ} (_ : 0 < D), IsSpectrum (fieldS D) 2 := fun h => by
  have := tendsto_nhds_unique (h one_pos).zero (fieldS_isSpectrum one_pos).zero
  norm_num at this

lemma scale_one : scale (fieldS 1) 1 = 1 / 6 := by
  have h1 : area (fieldS 1) = ∫ t in Ioi (0:ℝ), 2 * π * scalarS t :=
    setIntegral_congr_fun measurableSet_Ioi fun t ht => (field_links ht).1
  have := pi_pos
  unfold scale
  rw [h1, integral_const_mul]
  change 2 * π * area scalarS / _ = _
  rw [area_scalar]; field_simp; norm_num

theorem every_field_false : ¬ ∀ {D : ℝ} (_ : 1 ≤ D), 1 / 5 ≤ scale (fieldS D) 1 ∧ scale (fieldS D) 1 ≤ 2 / π ^ 2 := fun h => by
  have := (h le_rfl).1
  rw [scale_one] at this; norm_num at this

theorem kappa_every_field_false : ¬ ∀ {gN : ℝ → ℝ} {c G ρ H : ℝ} {D : ℝ} (_ : 1 ≤ D) (_ : Premises (fieldS D) 1 c G ρ H gN),
    ∃ κ, (∀ a0, Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = κ * (c * √(G * ρ))) ∧
      1 / 2 ≤ κ ∧ κ < 0.5866 := fun h => by
  obtain ⟨H, gN, P⟩ := premises_exist (fieldS_isSpectrum one_pos) (one_pos : (0:ℝ) < 1) (one_pos : (0:ℝ) < 1) (one_pos : (0:ℝ) < 1)
  obtain ⟨κ, h1, h2, _⟩ := h le_rfl P
  have h3 := (h1 _).1 ((kappa_general P).2 rfl)
  rw [scale_one] at h3
  simp only [mul_one, Real.sqrt_one] at h3
  have h4 : √(8 * π / 3) < 5789 / 2000 := by
    have := Real.pi_lt_d4
    rw [Real.sqrt_lt' (by norm_num)]; norm_num at this ⊢; linarith
  linarith

theorem mixture_false : ¬ ∀ {S : ℝ → ℝ} {S₀ : ℝ} {T : ℝ → ℝ} {T₀ a b l u : ℝ} (_ : IsSpectrum S S₀) (_ : IsSpectrum T T₀) (_ : 0 < a) (_ : 0 < b)
    (_ : l ≤ scale S S₀ ∧ scale S S₀ ≤ u) (_ : l ≤ scale T T₀ ∧ scale T T₀ ≤ u),
    IsSpectrum (fun t => a * S t + b * T t) (a * S₀ + b * T₀) ∧ u ≤ scale (fun t => a * S t + b * T t) (a * S₀ + b * T₀) ∧
      scale (fun t => a * S t + b * T t) (a * S₀ + b * T₀) ≤ u := fun h => by
  have e : scale scalarS (1 / (2 * π)) = 1 / 6 := scalar_scale
  have h1 := (h scalar_isSpectrum scalar_isSpectrum one_pos one_pos (l := 1 / 6) (u := 1) ⟨e.ge, by rw [e]; norm_num⟩ ⟨e.ge, by rw [e]; norm_num⟩).2.1
  have h2 := (mixture scalar_isSpectrum scalar_isSpectrum one_pos one_pos (l := 1 / 6) (u := 1 / 6) ⟨e.ge, e.le⟩ ⟨e.ge, e.le⟩).2.2
  linarith

theorem light_and_waves_false : ¬ ∀ {gN : ℝ → ℝ} {c G ρ H : ℝ} {a b : ℝ} (_ : 0 < a) (_ : 0 < b)
    (_ : Premises (fun t => a * lightS t + b * waveS t) (a * (1 / (2 * π)) + b * (4 / (2 * π))) c G ρ H gN),
    ∃ κ, (∀ a0, Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = κ * (c * √(G * ρ))) ∧
      κ ≤ 1 / 2 ∧ κ < 0.5485 := fun h => by
  have e1 := light_scale
  have e2 := wave_scale
  have hs := (mixture light_isSpectrum wave_isSpectrum one_pos one_pos (l := 11 / 60) (u := 191 / 1008)
    ⟨e1.ge, by rw [e1]; norm_num⟩ ⟨by rw [e2]; norm_num, e2.le⟩).1
  obtain ⟨H, gN, P⟩ := premises_exist hs (one_pos : (0:ℝ) < 1) (one_pos : (0:ℝ) < 1) (one_pos : (0:ℝ) < 1)
  obtain ⟨κ, h1, h2, _⟩ := h one_pos one_pos P
  obtain ⟨κ', h1', h2', _⟩ := light_and_waves one_pos one_pos P
  have h3 := (h1 _).1 ((h1' _).2 rfl)
  simp only [mul_one, Real.sqrt_one] at h3
  norm_num at h2'; linarith

theorem whole_numbers_never_half_false : ¬ ∀ n₁ n₂ n₃ : ℝ,
    scale (fun t => n₁ * scalarS t + n₂ * lightS t + n₃ * waveS t)
      (n₁ * (1 / (2 * π)) + n₂ * (1 / (2 * π)) + n₃ * (4 / (2 * π))) * √(8 * π / 3) ≠ 1 / 2 := fun h => by
  obtain ⟨a, b, _, _, _, h1⟩ := tuned_mixture
  refine h a b 0 ?_
  simpa using h1

theorem tuned_mixture_false : ¬ ∃ a b : ℝ, 0 < a ∧ 0 < b ∧ IsSpectrum (fun t => a * scalarS t + b * lightS t) (a * (1 / (2 * π)) + b * (1 / (2 * π))) ∧
    scale (fun t => a * scalarS t + b * lightS t) (a * (1 / (2 * π)) + b * (1 / (2 * π))) * √(8 * π / 3) = 3 / 5 := by
  rintro ⟨a, b, ha, hb, _, h⟩
  have h1 := (mixture scalar_isSpectrum light_isSpectrum ha hb (l := 0) (u := 11 / 60)
    ⟨by rw [scalar_scale]; norm_num, by rw [scalar_scale]; norm_num⟩ ⟨by rw [light_scale]; norm_num, light_scale.le⟩).2.2
  have h2 := mul_le_mul_of_nonneg_right h1 (Real.sqrt_nonneg (8 * π / 3))
  have h3 := kappa_values.2.1.2
  rw [h] at h2; norm_num at h2 h3; linarith

theorem age_floor_false : ¬ ∀ {S : ℝ → ℝ} {S₀ : ℝ} (_ : IsSpectrum S S₀) {w : ℝ → ℝ} {X : ℝ} (_ : IsMemory w X),
    1 + meanSq S * X ^ 2 / 4 ≤ kept S w := fun h => by
  have h1 := h scalar_isSpectrum (doppler_cut 1 one_pos)
  have h2 := kept_le_one scalar_isSpectrum (doppler_cut 1 one_pos)
  rw [meanSq_scalar] at h1; norm_num at h1 h2; linarith

theorem too_young_false : ¬ ∀ {D : ℝ} (_ : 1 ≤ D) {w : ℝ → ℝ} {X : ℝ} (_ : IsMemory w X) (_ : 0 ≤ X) (_ : X ≤ 1),
    kept (fieldS D) w < 0.93 := fun h => by
  have h1 := h le_rfl (doppler_cut 1 one_pos) zero_le_one le_rfl
  have h2 := too_young le_rfl (doppler_cut 1 one_pos) zero_le_one le_rfl
  exact lt_asymm h1 h2

theorem doppler_cut_false : ¬ ∀ (y : ℝ) {X : ℝ} (_ : 0 < X),
    IsMemory (fun x => if x ≤ X then doppler (y * x) / ∫ u in Ioc 0 X, doppler (y * u) else 0) (X / 2) := fun h => by
  have e : ∀ r, doppler r = exp (-r) := cosh_sub_sinh
  have h1 := (h 0 one_pos).cut (3 / 4) (by norm_num)
  have h2 : (∫ u in Ioc (0:ℝ) 1, doppler (0 * u)) = 1 := by simp [e]
  rw [h2, ite_eq_left (by norm_num), e] at h1
  norm_num at h1

/-! ## Wrong twins -/

theorem doppler_rule_WRONG : (∀ r s, doppler (r + s) = doppler r * doppler s) ∧ HasDerivAt doppler (-2) 0 := by
  have e : doppler = fun r => exp (-r) := by funext r; exact cosh_sub_sinh r
  refine ⟨fun r s => ?_, ?_⟩
  · simp only [e]; rw [← exp_add]; ring_nf
  · rw [e]; simpa using (hasDerivAt_neg (0:ℝ)).exp

theorem memory_fixed_WRONG {f : ℝ → ℝ} {k : ℝ} (hk : 0 < k) (hf : ∀ s t, f (s + t) = f s * f t)
    (hd : HasDerivAt f (-k) 0) (x : ℝ) : f x / ∫ t in Ioi 0, f t = 2 * k * exp (-(k * x)) := by
  have f0 : f 0 = 1 := by
    have h1 := hf 0 0
    rw [add_zero] at h1
    rcases eq_or_ne (f 0) 0 with h | h
    · exfalso
      have h2 : f = fun _ => 0 := by
        funext t; have := hf t 0; rw [add_zero, h, mul_zero] at this; exact this
      rw [h2] at hd
      have := hd.unique (hasDerivAt_const (0:ℝ) (0:ℝ))
      linarith
    · exact mul_left_cancel₀ h (by rw [← h1, mul_one])
  have hder : ∀ t, HasDerivAt f (-k * f t) t := by
    intro t
    have h1 : HasDerivAt (fun s => f t * f (s - t)) (f t * (-k)) t := by
      refine HasDerivAt.const_mul _ ?_
      have h3 : HasDerivAt f (-k) (t - t) := by rw [sub_self]; exact hd
      exact HasDerivAt.comp_sub_const t t h3
    have h2 : (fun s => f t * f (s - t)) = f := by funext s; rw [← hf]; congr 1; ring
    rw [h2] at h1; convert h1 using 1; ring
  have hconst : ∀ t, f t * exp (k * t) = 1 := by
    have hd2 : ∀ t, HasDerivAt (fun s => f s * exp (k * s)) 0 t := by
      intro t
      have h1 : HasDerivAt (fun s : ℝ => exp (k * s)) (exp (k * t) * k) t := by
        simpa using ((hasDerivAt_id t).const_mul k).exp
      have h2 := (hder t).mul h1
      have e : -k * f t * exp (k * t) + f t * (exp (k * t) * k) = 0 := by ring
      rw [e] at h2; exact h2
    intro t
    have := is_const_of_deriv_eq_zero (fun s => (hd2 s).differentiableAt) (fun s => (hd2 s).deriv) t 0
    simpa [f0] using this
  have hfe : f = fun t => exp (-k * t) := by
    funext t
    have h1 := hconst t
    have h2 : exp (-k * t) * exp (k * t) = 1 := by rw [← exp_add]; simp
    exact mul_right_cancel₀ (exp_pos (k * t)).ne' (h1.trans h2.symm)
  have hint : ∫ t in Ioi 0, f t = 1 / k := by
    rw [hfe, integral_exp_mul_Ioi (by linarith) 0]; simp
  rw [hint, hfe]; field_simp

theorem memory_gain_WRONG {k : ℝ} (hk : 0 < k) (w : ℝ) :
    ‖∫ x in Ioi (0:ℝ), ((k * exp (-(k * x)) : ℝ) : ℂ) * Complex.exp (Complex.I * w * x)‖ ^ 2 = k ^ 2 / (w ^ 2 + 2 * k ^ 2) := by
  have h1 : ∀ x : ℝ, ((k * exp (-(k * x)) : ℝ) : ℂ) * Complex.exp (Complex.I * w * x)
      = (k : ℂ) * Complex.exp ((-(k:ℂ) + Complex.I * w) * x) := by
    intro x; push_cast; rw [mul_assoc, ← Complex.exp_add]; congr 2; ring
  simp only [h1]
  have hre : (-(k:ℂ) + Complex.I * w).re < 0 := by simp [hk]
  rw [integral_const_mul, integral_exp_mul_complex_Ioi hre 0]
  have h2 : ‖(-(k:ℂ) + Complex.I * w)‖ ^ 2 = w ^ 2 + k ^ 2 := by
    rw [Complex.sq_norm, Complex.normSq_apply]; simp; ring
  simp only [Complex.ofReal_zero, mul_zero, Complex.exp_zero, norm_mul, norm_div, norm_neg, norm_one, mul_pow, div_pow, h2,
    Complex.norm_real, Real.norm_eq_abs, sq_abs, one_pow]
  ring

theorem share_bounds_WRONG (h : IsSpectrum S S₀) {y : ℝ} (hy : 0 < y) : 0 < share S y ∧ share S y < 1 / 2 := by
  have hA := area_pos h
  refine ⟨div_pos (pos_int (fun t ht => ?_) (gain_int h hy)) hA,
    (div_lt_one hA).2 (lt_int (fun t ht => ?_) (gain_int h hy) h.int0)⟩
  · have := h.pos t ht
    positivity
  · have h1 := h.pos t ht
    have h2 : y ^ 2 / (t ^ 2 + y ^ 2) < 1 := by
      rw [div_lt_one (by positivity)]; nlinarith [pow_pos ht 2]
    exact mul_lt_of_lt_one_right h1 h2

theorem share_strictMono_WRONG (h : IsSpectrum S S₀) : StrictAntiOn (share S) (Ioi 0) := by
  intro x hx y hy hxy
  have hx' : 0 < x := hx
  have hy' : 0 < y := hy
  refine div_lt_div_of_pos_right (lt_int (fun t ht => ?_) (gain_int h hx) (gain_int h hy)) (area_pos h)
  refine mul_lt_mul_of_pos_left ?_ (h.pos t ht)
  rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  have h1 : x ^ 2 < y ^ 2 := by nlinarith
  have h2 : 0 < t ^ 2 := pow_pos ht 2
  nlinarith

theorem any_memory_WRONG (h : IsSpectrum S S₀) {K : ℝ → ℝ} (hc : ContinuousOn K (Ioi 0)) (hi : IntegrableOn K (Ioi 0)) :
    Tendsto (fun y => (∫ t in Ioi 0, S t * K (t / y)) / area S / y) (𝓝[>] 0)
      (𝓝 (2 * S₀ * (∫ s in Ioi 0, K s) / area S)) := by
  obtain ⟨C, hC⟩ := h.bdd
  have key : Tendsto (fun y => ∫ s in Ioi 0, S (y * s) * K s) (𝓝[>] 0) (𝓝 (∫ s in Ioi 0, S₀ * K s)) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun s => C * ‖K s‖) ?_ ?_ ?_ ?_
    · filter_upwards [self_mem_nhdsWithin] with y hy
      exact ContinuousOn.aestronglyMeasurable (ContinuousOn.mul (h.cont.comp (by fun_prop) fun s hs =>
        mem_Ioi.2 (mul_pos (mem_Ioi.1 hy) (mem_Ioi.1 hs))) hc) measurableSet_Ioi
    · filter_upwards [self_mem_nhdsWithin] with y hy
      refine ae_restrict_of_forall_mem measurableSet_Ioi fun s hs => ?_
      have h1 := mul_pos (mem_Ioi.1 hy) (mem_Ioi.1 hs)
      rw [norm_mul, Real.norm_of_nonneg (h.pos _ h1).le]
      exact mul_le_mul_of_nonneg_right (hC _ h1) (norm_nonneg _)
    · exact hi.norm.const_mul C
    · refine ae_restrict_of_forall_mem measurableSet_Ioi fun s hs => ?_
      refine Tendsto.mul_const _ (h.zero.comp (tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩))
      · have : Tendsto (fun y : ℝ => y * s) (𝓝 0) (𝓝 (0 * s)) :=
          (continuous_id.mul continuous_const).tendsto 0
        rw [zero_mul] at this; exact this.mono_left nhdsWithin_le_nhds
      · filter_upwards [self_mem_nhdsWithin] with y hy using mem_Ioi.2 (mul_pos (mem_Ioi.1 hy) (mem_Ioi.1 hs))
  rw [integral_const_mul] at key
  refine (key.div_const _).congr' ?_
  filter_upwards [self_mem_nhdsWithin] with y hy
  have hy' : (0:ℝ) < y := hy
  have h2 := integral_comp_mul_left_Ioi (fun t => S t * K (t / y)) 0 hy'
  rw [mul_zero] at h2
  have e : ∀ s : ℝ, S (y * s) * K (y * s / y) = S (y * s) * K s := by
    intro s; rw [mul_div_cancel_left₀ _ hy'.ne']
  simp only [e, smul_eq_mul] at h2
  rw [h2]; ring

theorem share_small_WRONG (h : IsSpectrum S S₀) :
    Tendsto (fun y => share S y / y) (𝓝[>] 0) (𝓝 (2 / scale S S₀)) := by
  have h1 := any_memory h (K := fun s => (1 + s ^ 2)⁻¹)
    (Continuous.continuousOn (Continuous.inv₀ (by fun_prop) fun s => by positivity)) integrable_inv_one_add_sq.integrableOn
  have e : S₀ * (∫ s in Ioi (0:ℝ), (1 + s ^ 2)⁻¹) / area S = 1 / scale S S₀ := by
    rw [integral_Ioi_inv_one_add_sq, arctan_zero, sub_zero]
    have h1 := area_pos h
    have h2 := h.zero_pos
    unfold scale; field_simp
  rw [e] at h1
  refine h1.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with y hy
  have hy' : (0:ℝ) < y := hy
  have e2 : ∀ t : ℝ, (1 + (t / y) ^ 2)⁻¹ = y ^ 2 / (t ^ 2 + y ^ 2) := by
    intro t
    have : t ^ 2 + y ^ 2 ≠ 0 := by positivity
    have : 1 + (t / y) ^ 2 = (t ^ 2 + y ^ 2) / y ^ 2 := by field_simp; ring
    rw [this, inv_div]
  simp only [e2, share]

theorem share_large_WRONG (h : IsSpectrum S S₀) {y : ℝ} (hy : 0 < y) : meanSq S / y ^ 2 ≤ 1 - share S y := by
  have hA := area_pos h
  have h1 : area S - ∫ t in Ioi 0, S t * (y ^ 2 / (t ^ 2 + y ^ 2)) ≤ (∫ t in Ioi 0, t ^ 2 * S t) / y ^ 2 := by
    rw [area, ← integral_sub h.int0 (gain_int h hy), ← integral_div]
    refine setIntegral_mono_on (h.int0.sub (gain_int h hy)) (h.int2.div_const _) measurableSet_Ioi
      fun t ht => ?_
    have h1 := h.pos t ht
    have h3 : t ^ 2 + y ^ 2 ≠ 0 := by positivity
    have e : S t - S t * (y ^ 2 / (t ^ 2 + y ^ 2)) = t ^ 2 * S t / (t ^ 2 + y ^ 2) := by
      field_simp; ring
    rw [e]
    exact div_le_div_of_nonneg_left (by positivity) (by positivity) (by nlinarith [sq_nonneg t])
  have e2 : 1 - share S y = (area S - ∫ t in Ioi 0, S t * (y ^ 2 / (t ^ 2 + y ^ 2))) / area S := by
    unfold share; rw [sub_div, div_self hA.ne']
  rw [e2, meanSq, div_div, mul_comm (area S), ← div_div]
  exact div_le_div_of_nonneg_right h1 hA.le

theorem one_pull_WRONG (hS : IsSpectrum S S₀) {h : ℝ} (hh : 0 < h) {n : ℝ} (hn : 0 < n) :
    ∃! g, (0 < g ∧ g ≤ n) ∧ newton S h g = n := by
  have lo : newton S h n < n := mul_lt_of_lt_one_right hn (share_bounds hS (div_pos hn hh)).2
  obtain ⟨u, hu1, hu2⟩ :=
    (((newton_large hS hh).eventually_ge_atTop n).and (eventually_ge_atTop n)).exists
  have hc : ContinuousOn (newton S h) (Icc n u) :=
    ContinuousOn.mul continuousOn_id ((share_cont hS).comp (Continuous.continuousOn (by fun_prop))
      fun x hx => div_pos (hn.trans_le hx.1) hh)
  obtain ⟨g, hg, e⟩ := intermediate_value_Icc hu2 hc ⟨lo.le, hu1⟩
  have hg0 : 0 < g := hn.trans_le hg.1
  refine ⟨g, ⟨hg0, e⟩, fun g' h' => ?_⟩
  exact (newton_strictMono hS hh).injOn h'.1 hg0 (h'.2.trans e.symm)

theorem flat_curve_WRONG (hS : IsSpectrum S S₀) {h K : ℝ} (hh : 0 < h) (hK : 0 < K) {g : ℝ → ℝ}
    (hg : ∀ r, 0 < r → 0 < g r ∧ newton S h (g r) = K / r ^ 2) :
    Tendsto (fun r => (r * g r) ^ 2) atTop (𝓝 (2 * K * (scale S S₀ * h))) := by
  have hK0 : Tendsto (fun r : ℝ => K / r ^ 2) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (tendsto_pow_atTop two_ne_zero)
  have g0 : Tendsto g atTop (𝓝 0) := by
    refine tendsto_order.2 ⟨fun a ha => ?_, fun ε hε => ?_⟩
    · filter_upwards [eventually_gt_atTop 0] with r hr using ha.trans (hg r hr).1
    · have h0 : 0 < newton S h ε := mul_pos hε (share_bounds hS (div_pos hε hh)).1
      filter_upwards [eventually_gt_atTop 0, hK0.eventually_lt_const h0] with r hr h1
      obtain ⟨h2, h3⟩ := hg r hr
      by_contra h4
      have := (newton_strictMono hS hh).monotoneOn hε h2 (not_lt.1 h4)
      linarith
  have gh : Tendsto (fun r => g r / h) atTop (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨by simpa using g0.div_const h, ?_⟩
    filter_upwards [eventually_gt_atTop 0] with r hr using div_pos (hg r hr).1 hh
  have hs := scale_pos hS
  have l := ((share_small hS).comp gh).inv₀ (by positivity)
  have e : K * h * (1 / scale S S₀)⁻¹ = K * (scale S S₀ * h) := by rw [one_div, inv_inv]; ring
  rw [← e]
  refine (l.const_mul (K * h)).congr' ?_
  filter_upwards [eventually_gt_atTop 0] with r hr
  obtain ⟨h1, h2⟩ := hg r hr
  have h3 := (share_bounds hS (div_pos h1 hh)).1
  have h4 : r ^ 2 * (g r * share S (g r / h)) = K := by
    rw [newton] at h2; rw [h2]; field_simp
  simp only [Function.comp]
  rw [← h4]; field_simp

theorem thermal_one_WRONG : ∫ t in Ioi (0:ℝ), t / (exp (2 * π * t) - 1) = 1 / 12 := by
  rw [← moment_zero]; congr 1; funext t; unfold bose; ring

theorem thermal_three_WRONG : ∫ t in Ioi (0:ℝ), t ^ 3 / (exp (2 * π * t) - 1) = 1 / 120 := by
  rw [← moment_two]; congr 1; funext t; unfold bose; ring

theorem thermal_five_WRONG : ∫ t in Ioi (0:ℝ), t ^ 5 / (exp (2 * π * t) - 1) = 1 / 252 := by
  rw [← moment_four]; congr 1; funext t; unfold bose; ring

theorem scalar_isSpectrum_WRONG : IsSpectrum scalarS (1 / π) := by
  rw [scalar_eq]; exact spec_isSpectrum one_pos le_rfl le_rfl

theorem light_isSpectrum_WRONG : IsSpectrum lightS (1 / π) := by
  rw [light_eq]; exact spec_isSpectrum one_pos zero_le_one le_rfl

theorem wave_isSpectrum_WRONG : IsSpectrum waveS (1 / (2 * π)) := by
  rw [wave_eq]; exact spec_isSpectrum (by norm_num) (by norm_num) (by norm_num)

theorem scalar_scale_WRONG : scale scalarS (1 / (2 * π)) = 1 / 3 := by rw [scalar_eq, spec_scale one_pos]; norm_num

theorem light_scale_WRONG : scale lightS (1 / (2 * π)) = 11 / 30 := by rw [light_eq, spec_scale one_pos]; norm_num

theorem wave_scale_WRONG : scale waveS (4 / (2 * π)) = 191 / 504 := by rw [wave_eq, spec_scale (by norm_num)]; norm_num

theorem kept_doppler_WRONG (S : ℝ → ℝ) {y : ℝ} (hy : 0 < y) :
    kept S (fun x => doppler (y * x) / ∫ u in Ioi 0, doppler (y * u)) = share S (2 * y) := by
  have hf : ∀ x, doppler (y * x) / ∫ u in Ioi 0, doppler (y * u) = y * exp (-(y * x)) := by
    refine memory_fixed (f := fun x => doppler (y * x)) hy (fun s t => ?_) ?_
    · simp only [mul_add]; exact doppler_rule.1 _ _
    · have h1 : HasDerivAt (fun x : ℝ => y * x) y 0 := by simpa using (hasDerivAt_id (0:ℝ)).const_mul y
      have h2 : HasDerivAt doppler (-1) (y * 0) := by rw [mul_zero]; exact doppler_rule.2
      have h3 := HasDerivAt.comp (0:ℝ) h2 h1
      have e : -1 * y = -y := by ring
      rw [e] at h3; exact h3
  unfold kept share
  congr 1
  refine setIntegral_congr_fun measurableSet_Ioi fun t _ => ?_
  simp only [hf, memory_gain hy t]

theorem kappa_general_WRONG (P : Premises S S₀ c G ρ H gN) :
    Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = 2 * scale S S₀ * √(8 * π / 3) * (c * √(G * ρ)) := by
  have hc := P.c_pos
  have hH := P.H_pos
  have hs := scale_pos P.spectrum
  have hh : 0 < c * H := by positivity
  have hto : Tendsto (fun g => g / (c * H)) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun g : ℝ => g / (c * H)) (𝓝 0) (𝓝 (0 / (c * H))) := (continuous_id.div_const _).tendsto 0
      rw [zero_div] at this; exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with g hg using mem_Ioi.2 (div_pos (mem_Ioi.1 hg) hh)
  have l : Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / (scale S S₀ * (c * H)))) := by
    have h1 := ((share_small P.spectrum).comp hto).mul_const (1 / (c * H))
    have e : 1 / scale S S₀ * (1 / (c * H)) = 1 / (scale S S₀ * (c * H)) := by rw [one_div_mul_one_div]
    rw [e] at h1
    refine h1.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with g hg
    have hg' : (0:ℝ) < g := hg
    rw [law_eq P hg', newton]; simp only [Function.comp]; field_simp
  have e2 : scale S S₀ * √(8 * π / 3) * (c * √(G * ρ)) = scale S S₀ * (c * H) := by rw [cH_eq P]; ring
  rw [e2]
  constructor
  · intro h
    have := tendsto_nhds_unique h l
    rw [one_div, one_div] at this
    exact inv_injective this
  · intro h; rw [h]; exact l

theorem kappa_scalar_WRONG (P : Premises scalarS (1 / (2 * π)) c G ρ H gN) :
    Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = 1 / 2 * (c * √(G * ρ)) := by
  have e : (1:ℝ) / 6 * √(8 * π / 3) = √(2 * π / 27) := by
    rw [show (1:ℝ) / 6 = √((1 / 6) ^ 2) by rw [Real.sqrt_sq (by norm_num)], ← Real.sqrt_mul (by positivity)]
    congr 1; ring
  rw [kappa_general P, scalar_scale, e]

theorem kappa_light_WRONG (P : Premises lightS (1 / (2 * π)) c G ρ H gN) :
    Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = 1 / 2 * (c * √(G * ρ)) := by
  rw [kappa_general P, light_scale]

theorem kappa_waves_WRONG (P : Premises waveS (4 / (2 * π)) c G ρ H gN) :
    Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = 1 / 2 * (c * √(G * ρ)) := by
  rw [kappa_general P, wave_scale]

theorem kappa_values_WRONG : (0.4825 < √(2 * π / 27) ∧ √(2 * π / 27) < 0.48245) ∧
    (0.53055 < 11 / 60 * √(8 * π / 3) ∧ 11 / 60 * √(8 * π / 3) < 0.53070) ∧
    (0.54835 < 191 / 1008 * √(8 * π / 3) ∧ 191 / 1008 * √(8 * π / 3) < 0.54850) := by
  have h1 := Real.pi_gt_d6
  have h2 := Real.pi_lt_d4
  have a1 : 2.8944 < √(8 * π / 3) := Real.lt_sqrt_of_sq_lt (by norm_num at h1 ⊢; linarith)
  have a2 : √(8 * π / 3) < 2.8945 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num at h2 ⊢; linarith
  refine ⟨⟨Real.lt_sqrt_of_sq_lt (by norm_num at h1 ⊢; linarith), ?_⟩, ⟨by linarith, by linarith⟩, ⟨by linarith, by linarith⟩⟩
  rw [Real.sqrt_lt' (by norm_num)]; norm_num at h2 ⊢; linarith

theorem half_between_WRONG : 1 / 2 < √(2 * π / 27) ∧ 1 / 2 < 11 / 60 * √(8 * π / 3) := by
  obtain ⟨⟨_, h1⟩, ⟨h2, _⟩, _⟩ := kappa_values
  exact ⟨by linarith, by linarith⟩

theorem rational_never_half_WRONG (q : ℝ) : (q:ℝ) * √(8 * π / 3) ≠ 1 / 2 := by
  intro h
  have h1 : (q:ℝ) ^ 2 * (8 * π / 3) = 1 / 4 := by
    have := congrArg (· ^ 2) h
    simp only [mul_pow] at this
    rw [Real.sq_sqrt (by positivity)] at this; rw [this]; norm_num
  have hq : (q:ℝ) ≠ 0 := by rintro h0; rw [h0] at h1; norm_num at h1
  refine irrational_pi ⟨3 / (32 * q ^ 2), ?_⟩
  push_cast; field_simp; linarith

theorem rate_for_half_WRONG (hS : IsSpectrum S S₀) {l : ℝ} (hl : 0 < l) :
    Tendsto (fun y => share S (l * y) / y) (𝓝[>] 0) (𝓝 (1 / (scale S S₀ / l))) ∧
      (scale S S₀ / l * √(8 * π / 3) = 1 / 2 ↔ l = scale S S₀ * √(8 * π / 3)) := by
  have hs := scale_pos hS
  have hto : Tendsto (fun y => l * y) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Tendsto (fun y : ℝ => l * y) (𝓝 0) (𝓝 (l * 0)) := (continuous_const.mul continuous_id).tendsto 0
      rw [mul_zero] at this; exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with y hy using mem_Ioi.2 (mul_pos hl (mem_Ioi.1 hy))
  refine ⟨?_, ?_⟩
  · have h1 := ((share_small hS).comp hto).const_mul l
    have e : l * (1 / scale S S₀) = 1 / (scale S S₀ / l) := by field_simp
    rw [e] at h1
    refine h1.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with y hy
    have hy' : (0:ℝ) < y := hy
    simp only [Function.comp]; field_simp
  · constructor
    · intro h; field_simp at h ⊢; linarith
    · intro h; field_simp; linarith

theorem premises_exist_WRONG (hS : IsSpectrum S S₀) (hc : 0 < c) (hG : 0 < G) (hρ : ρ < 0) : ∃ H gN, Premises S S₀ c G ρ H gN :=
  ⟨√(8 * π * G * ρ / 3), _, hS, hc, hG, hρ, by positivity, Real.sq_sqrt (by positivity), fun _ _ => rfl⟩

theorem field_links_WRONG {t : ℝ} (ht : 0 < t) :
    fieldS 1 t = 2 * π * scalarS t ∧ fieldS 2 t = π * lightS t ∧ fieldS 3 t = π / 2 * waveS t := by
  have h0 : exp (-(π * t)) * (π * t / sinh (π * t)) = 2 * π * t / (exp (2 * π * t) - 1) := by
    have h4 : exp (-(π * t)) * exp (π * t) = 1 := by rw [← exp_add]; simp
    have h5 : exp (2 * π * t) = exp (π * t) * exp (π * t) := by rw [← exp_add]; ring_nf
    have h6 := den_pos ht
    have hs : 0 < sinh (π * t) := Real.sinh_pos_iff.2 (by positivity)
    rw [← mul_div_assoc, div_eq_div_iff hs.ne' h6.ne', Real.sinh_eq, h5]
    linear_combination (π * t * exp (π * t)) * h4
  have h1 : fieldS 1 t = 2 * π * scalarS t := by
    unfold fieldS scalarS; rw [gam_one ht, h0]; ring
  have h2 : fieldS 2 t = (1 + t ^ 2) * fieldS 1 t := by
    unfold fieldS; rw [show (2:ℝ) = 1 + 1 by norm_num, gam_succ one_pos]; ring
  have h3 : fieldS 3 t = (4 + t ^ 2) / 4 * fieldS 2 t := by
    unfold fieldS; rw [show (3:ℝ) = 2 + 1 by norm_num, gam_succ two_pos]; ring
  refine ⟨h1, ?_, ?_⟩
  · rw [h2, h1]; unfold scalarS lightS; ring
  · rw [h3, h2, h1]; unfold scalarS waveS; ring

theorem fieldS_isSpectrum_WRONG {D : ℝ} (hD : 0 < D) : IsSpectrum (fieldS D) 2 := by
  have hpos : ∀ t, 0 < fieldS D t := fun t => by have := gam_pos hD t; unfold fieldS; positivity
  refine ⟨fun t _ => hpos t, (fieldS_cont hD).continuousOn, ?_, ?_, ⟨1, fun t ht => ?_⟩, one_pos, ?_⟩
  · refine (exp_int 0).mono' (fieldS_cont hD).aestronglyMeasurable (ae_of_all _ fun t => ?_)
    rw [Real.norm_of_nonneg (hpos t).le, pow_zero, one_mul]; exact fieldS_le hD t
  · refine (exp_int 2).mono' (Continuous.mul (by fun_prop) (fieldS_cont hD)).aestronglyMeasurable (ae_of_all _ fun t => ?_)
    have := hpos t
    rw [Real.norm_of_nonneg (by positivity)]
    exact mul_le_mul_of_nonneg_left (fieldS_le hD t) (sq_nonneg t)
  · refine (fieldS_le hD t).trans (exp_le_one_iff.2 ?_)
    have := mul_pos pi_pos ht
    linarith
  · have h1 := (fieldS_cont hD).tendsto 0
    have h2 : fieldS D 0 = 1 := by unfold fieldS; rw [gam_zero hD]; simp
    rw [h2] at h1; exact h1.mono_left nhdsWithin_le_nhds

theorem every_field_WRONG {D : ℝ} (hD : 1 ≤ D) : 1 / 5 ≤ scale (fieldS D) 1 ∧ scale (fieldS D) 1 ≤ 2 / π ^ 2 := by
  have hD0 : 0 < D := by linarith
  have hp := pi_pos
  have a1 : area (fieldS 1) = π / 12 := by
    have h1 : area (fieldS 1) = ∫ t in Ioi (0:ℝ), 2 * π * scalarS t :=
      setIntegral_congr_fun measurableSet_Ioi fun t ht => (field_links ht).1
    have h2 : area scalarS = 1 / 24 := by rw [scalar_eq, spec_area]; norm_num
    rw [h1, integral_const_mul]; change 2 * π * area scalarS = _; rw [h2]; ring
  have lo : area (fieldS 1) ≤ area (fieldS D) := by
    refine setIntegral_mono_on (fieldS_isSpectrum one_pos).int0 (fieldS_isSpectrum hD0).int0 measurableSet_Ioi fun t _ => ?_
    have h1 := gam_mono one_pos hD t
    have h2 := gam_pos one_pos t
    exact mul_le_mul_of_nonneg_left (pow_le_pow_left₀ h2.le h1 2) (exp_pos _).le
  have hi : area (fieldS D) ≤ 1 / π := by
    have h1 : ∫ t in Ioi (0:ℝ), exp (-(π * t)) = 1 / π := by
      have := integral_exp_mul_Ioi (a := -π) (by linarith) 0
      simp only [neg_mul, mul_zero, exp_zero] at this
      rw [this]; field_simp
    rw [← h1]
    have h2 : IntegrableOn (fun t : ℝ => exp (-(π * t))) (Ioi 0) := by simpa using exp_int 0
    exact setIntegral_mono_on (fieldS_isSpectrum hD0).int0 h2 measurableSet_Ioi fun t _ => fieldS_le hD0 t
  unfold scale
  constructor
  · rw [le_div_iff₀ (by positivity)]; rw [a1] at lo; linarith
  · rw [div_le_iff₀ (by positivity)]
    have : 2 / π ^ 2 * (π / 2 * 1) = 1 / π := by field_simp
    rw [this]; exact hi

theorem kappa_every_field_WRONG {D : ℝ} (hD : 1 ≤ D) (P : Premises (fieldS D) 1 c G ρ H gN) :
    ∃ κ, (∀ a0, Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = κ * (c * √(G * ρ))) ∧
      1 / 2 ≤ κ ∧ κ < 0.5866 := by
  refine ⟨scale (fieldS D) 1 * √(8 * π / 3), fun a0 => kappa_general P, ?_, ?_⟩
  · have e : √(2 * π / 27) = (1:ℝ) / 6 * √(8 * π / 3) := by
      rw [show (1:ℝ) / 6 = √((1 / 6) ^ 2) by rw [Real.sqrt_sq (by norm_num)], ← Real.sqrt_mul (by positivity)]
      congr 1; ring
    rw [e]; exact mul_le_mul_of_nonneg_right (every_field hD).1 (Real.sqrt_nonneg _)
  · have h1 := Real.pi_gt_d6
    have h2 := Real.pi_lt_d4
    have a2 : √(8 * π / 3) < 2.8945 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num at h2 ⊢; linarith
    have h3 : 2 / π ^ 2 ≤ 0.20265 := by
      rw [div_le_iff₀ (by positivity)]
      norm_num at h1 ⊢; nlinarith
    calc scale (fieldS D) 1 * √(8 * π / 3) ≤ 0.20265 * √(8 * π / 3) :=
          mul_le_mul_of_nonneg_right ((every_field hD).2.trans h3) (Real.sqrt_nonneg _)
      _ < 0.5866 := by norm_num at a2 ⊢; linarith

theorem mixture_WRONG {T : ℝ → ℝ} {T₀ a b l u : ℝ} (hS : IsSpectrum S S₀) (hT : IsSpectrum T T₀) (ha : 0 < a) (hb : 0 < b)
    (h1 : l ≤ scale S S₀ ∧ scale S S₀ ≤ u) (h2 : l ≤ scale T T₀ ∧ scale T T₀ ≤ u) :
    IsSpectrum (fun t => a * S t + b * T t) (a * S₀ + b * T₀) ∧ u ≤ scale (fun t => a * S t + b * T t) (a * S₀ + b * T₀) ∧
      scale (fun t => a * S t + b * T t) (a * S₀ + b * T₀) ≤ u := by
  have s0 := hS.zero_pos
  have t0 := hT.zero_pos
  have hp := pi_pos
  have hi : area (fun t => a * S t + b * T t) = a * area S + b * area T := by
    unfold area
    have e : ∫ t in Ioi (0:ℝ), (a * S t + b * T t) = (∫ t in Ioi (0:ℝ), a * S t) + ∫ t in Ioi (0:ℝ), b * T t :=
      integral_add (hS.int0.const_mul a) (hT.int0.const_mul b)
    rw [e, integral_const_mul, integral_const_mul]
  refine ⟨⟨fun t ht => ?_, ?_, (hS.int0.const_mul a).add (hT.int0.const_mul b), ?_, ?_, by positivity,
    (hS.zero.const_mul a).add (hT.zero.const_mul b)⟩, ?_, ?_⟩
  · have := hS.pos t ht
    have := hT.pos t ht
    positivity
  · exact (continuousOn_const.mul hS.cont).add (continuousOn_const.mul hT.cont)
  · have e : (fun t => t ^ 2 * (a * S t + b * T t)) = fun t => a * (t ^ 2 * S t) + b * (t ^ 2 * T t) := by funext t; ring
    rw [e]; exact (hS.int2.const_mul a).add (hT.int2.const_mul b)
  · obtain ⟨A, hA⟩ := hS.bdd
    obtain ⟨B, hB⟩ := hT.bdd
    exact ⟨a * A + b * B, fun t ht => add_le_add (mul_le_mul_of_nonneg_left (hA t ht) ha.le) (mul_le_mul_of_nonneg_left (hB t ht) hb.le)⟩
  · have g1 := h1.1
    have g2 := h2.1
    unfold scale at g1 g2 ⊢
    rw [le_div_iff₀ (by positivity)] at g1 g2 ⊢
    rw [hi]; nlinarith [mul_le_mul_of_nonneg_left g1 ha.le, mul_le_mul_of_nonneg_left g2 hb.le]
  · have g1 := h1.2
    have g2 := h2.2
    unfold scale at g1 g2 ⊢
    rw [div_le_iff₀ (by positivity)] at g1 g2 ⊢
    rw [hi]; nlinarith [mul_le_mul_of_nonneg_left g1 ha.le, mul_le_mul_of_nonneg_left g2 hb.le]

theorem light_and_waves_WRONG {a b : ℝ} (ha : 0 < a) (hb : 0 < b)
    (P : Premises (fun t => a * lightS t + b * waveS t) (a * (1 / (2 * π)) + b * (4 / (2 * π))) c G ρ H gN) :
    ∃ κ, (∀ a0, Tendsto (fun g => gN g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / a0)) ↔ a0 = κ * (c * √(G * ρ))) ∧
      κ ≤ 1 / 2 ∧ κ < 0.5485 := by
  have e1 := light_scale
  have e2 := wave_scale
  obtain ⟨_, h1, h2⟩ := mixture light_isSpectrum wave_isSpectrum ha hb (l := 11 / 60) (u := 191 / 1008)
    ⟨e1.ge, by rw [e1]; norm_num⟩ ⟨by rw [e2]; norm_num, e2.le⟩
  have h3 := kappa_values.2.1.1
  have h4 := kappa_values.2.2.2
  have h5 := Real.sqrt_nonneg (8 * π / 3)
  refine ⟨_, fun a0 => kappa_general P, ?_, ?_⟩
  · have := mul_le_mul_of_nonneg_right h1 h5
    norm_num at h3 this ⊢; linarith
  · have := mul_le_mul_of_nonneg_right h2 h5
    norm_num at h4 this ⊢; linarith

theorem whole_numbers_never_half_WRONG (n₁ n₂ n₃ : ℝ) :
    scale (fun t => n₁ * scalarS t + n₂ * lightS t + n₃ * waveS t)
      (n₁ * (1 / (2 * π)) + n₂ * (1 / (2 * π)) + n₃ * (4 / (2 * π))) * √(8 * π / 3) ≠ 1 / 2 := by
  have hp := pi_pos
  have a1 : area scalarS = 1 / 24 := by
    have := scalar_scale; unfold scale at this; rw [div_eq_iff (by positivity)] at this; rw [this]; field_simp; norm_num
  have a2 : area lightS = 11 / 240 := by
    have := light_scale; unfold scale at this; rw [div_eq_iff (by positivity)] at this; rw [this]; field_simp; norm_num
  have a3 : area waveS = 191 / 1008 := by
    have := wave_scale; unfold scale at this; rw [div_eq_iff (by positivity)] at this; rw [this]; field_simp; norm_num
  have hi : area (fun t => n₁ * scalarS t + n₂ * lightS t + n₃ * waveS t) = n₁ * (1 / 24) + n₂ * (11 / 240) + n₃ * (191 / 1008) := by
    have i1 := scalar_isSpectrum.int0.const_mul (n₁:ℝ)
    have i2 := light_isSpectrum.int0.const_mul (n₂:ℝ)
    have i3 := wave_isSpectrum.int0.const_mul (n₃:ℝ)
    rw [← a1, ← a2, ← a3]; unfold area
    have e1 : ∫ t in Ioi (0:ℝ), (n₁ * scalarS t + n₂ * lightS t + n₃ * waveS t)
        = (∫ t in Ioi (0:ℝ), (n₁ * scalarS t + n₂ * lightS t)) + ∫ t in Ioi (0:ℝ), n₃ * waveS t := integral_add (i1.add i2) i3
    have e2 : ∫ t in Ioi (0:ℝ), (n₁ * scalarS t + n₂ * lightS t)
        = (∫ t in Ioi (0:ℝ), n₁ * scalarS t) + ∫ t in Ioi (0:ℝ), n₂ * lightS t := integral_add i1 i2
    rw [e1, e2, integral_const_mul, integral_const_mul, integral_const_mul]
  have hs : scale (fun t => n₁ * scalarS t + n₂ * lightS t + n₃ * waveS t)
      (n₁ * (1 / (2 * π)) + n₂ * (1 / (2 * π)) + n₃ * (4 / (2 * π)))
      = (((n₁ * (1 / 24) + n₂ * (11 / 240) + n₃ * (191 / 1008)) * 4 / (n₁ + n₂ + 4 * n₃) : ℚ) : ℝ) := by
    unfold scale; rw [hi]; push_cast
    have e : π / 2 * (n₁ * (1 / (2 * π)) + n₂ * (1 / (2 * π)) + n₃ * (4 / (2 * π))) = ((n₁:ℝ) + n₂ + 4 * n₃) / 4 := by field_simp; ring
    rw [e, div_div_eq_mul_div]
  rw [hs]; exact rational_never_half _

theorem tuned_mixture_WRONG : ∃ a b : ℝ, 0 < a ∧ 0 < b ∧ IsSpectrum (fun t => a * scalarS t + b * lightS t) (a * (1 / (2 * π)) + b * (1 / (2 * π))) ∧
    scale (fun t => a * scalarS t + b * lightS t) (a * (1 / (2 * π)) + b * (1 / (2 * π))) * √(8 * π / 3) = 3 / 5 := by
  have hp := pi_pos
  have hr : 0 < √(8 * π / 3) := by positivity
  obtain ⟨⟨_, h1⟩, ⟨h2, _⟩, _⟩ := kappa_values
  have e0 : √(2 * π / 27) = (1:ℝ) / 6 * √(8 * π / 3) := by
    rw [show (1:ℝ) / 6 = √((1 / 6) ^ 2) by rw [Real.sqrt_sq (by norm_num)], ← Real.sqrt_mul (by positivity)]
    congr 1; ring
  rw [e0] at h1
  set r := √(8 * π / 3) with hrd
  have ha : 0 < 11 / 60 * r - 1 / 2 := by linarith
  have hb : 0 < 1 / 2 - 1 / 6 * r := by linarith
  have a1 : area scalarS = 1 / 24 := by
    have := scalar_scale; unfold scale at this; rw [div_eq_iff (by positivity)] at this; rw [this]; field_simp; norm_num
  have a2 : area lightS = 11 / 240 := by
    have := light_scale; unfold scale at this; rw [div_eq_iff (by positivity)] at this; rw [this]; field_simp; norm_num
  have hsp := mixture scalar_isSpectrum light_isSpectrum ha hb (l := 0) (u := 1)
    ⟨by rw [scalar_scale]; norm_num, by rw [scalar_scale]; norm_num⟩ ⟨by rw [light_scale]; norm_num, by rw [light_scale]; norm_num⟩
  refine ⟨_, _, ha, hb, hsp.1, ?_⟩
  have hi : area (fun t => (11 / 60 * r - 1 / 2) * scalarS t + (1 / 2 - 1 / 6 * r) * lightS t)
      = (11 / 60 * r - 1 / 2) * (1 / 24) + (1 / 2 - 1 / 6 * r) * (11 / 240) := by
    rw [← a1, ← a2]; unfold area
    have e : ∫ t in Ioi (0:ℝ), ((11 / 60 * r - 1 / 2) * scalarS t + (1 / 2 - 1 / 6 * r) * lightS t)
        = (∫ t in Ioi (0:ℝ), (11 / 60 * r - 1 / 2) * scalarS t) + ∫ t in Ioi (0:ℝ), (1 / 2 - 1 / 6 * r) * lightS t :=
      integral_add (scalar_isSpectrum.int0.const_mul _) (light_isSpectrum.int0.const_mul _)
    rw [e, integral_const_mul, integral_const_mul]
  unfold scale; rw [hi]
  have e1 : π / 2 * ((11 / 60 * r - 1 / 2) * (1 / (2 * π)) + (1 / 2 - 1 / 6 * r) * (1 / (2 * π))) = r / 240 := by field_simp; ring
  rw [e1]; field_simp; ring

theorem age_floor_WRONG (hS : IsSpectrum S S₀) {w : ℝ → ℝ} {X : ℝ} (hw : IsMemory w X) :
    1 + meanSq S * X ^ 2 / 4 ≤ kept S w := by
  have hA := area_pos hS
  have hi : IntegrableOn (fun t : ℝ => S t * ‖∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (Complex.I * t * x)‖ ^ 2) (Ioi 0) := by
    refine hS.int0.mono' ?_ ?_
    · exact (hS.cont.mul ((wave_cont hw.int).norm.pow 2).continuousOn).aestronglyMeasurable measurableSet_Ioi
    · refine ae_restrict_of_forall_mem measurableSet_Ioi fun t ht => ?_
      have h1 := hS.pos t ht
      rw [Real.norm_of_nonneg (by positivity)]
      exact mul_le_of_le_one_right h1.le (pow_le_one₀ (norm_nonneg _) (wave_le_one hw t))
  have h1 : area S - (∫ t in Ioi 0, t ^ 2 * S t) * (X ^ 2 / 4) ≤
      ∫ t in Ioi (0:ℝ), S t * ‖∫ x in Ioi (0:ℝ), ((w x : ℝ) : ℂ) * Complex.exp (Complex.I * t * x)‖ ^ 2 := by
    rw [area, ← integral_mul_const, ← integral_sub hS.int0 (hS.int2.mul_const _)]
    refine setIntegral_mono_on (hS.int0.sub (hS.int2.mul_const _)) hi measurableSet_Ioi fun t ht => ?_
    have h2 := mul_le_mul_of_nonneg_left (wave_floor hw t) (hS.pos t ht).le
    calc S t - t ^ 2 * S t * (X ^ 2 / 4) = S t * (1 - t ^ 2 * X ^ 2 / 4) := by ring
      _ ≤ _ := h2
  unfold kept meanSq
  rw [le_div_iff₀ hA]
  have h3 : (1 - (∫ t in Ioi 0, t ^ 2 * S t) / area S * X ^ 2 / 4) * area S = area S - (∫ t in Ioi 0, t ^ 2 * S t) * (X ^ 2 / 4) := by
    field_simp
  rw [h3]; exact h1

theorem too_young_WRONG {D : ℝ} (hD : 1 ≤ D) {w : ℝ → ℝ} {X : ℝ} (hw : IsMemory w X) (h0 : 0 ≤ X) (h1 : X ≤ 1) :
    kept (fieldS D) w < 0.93 := by
  have h2 := age_floor (fieldS_isSpectrum (by linarith : 0 < D)) hw
  have h3 := fieldS_meanSq hD
  have h4 := Real.pi_gt_d2
  have h5 : 24 / π ^ 4 ≤ 0.25 := by
    rw [div_le_iff₀ (by positivity)]
    have h6 : (3.14:ℝ) ^ 4 ≤ π ^ 4 := pow_le_pow_left₀ (by norm_num) h4.le 4
    norm_num at h6 ⊢; linarith
  have h7 : X ^ 2 ≤ 1 := by nlinarith
  have h8 : meanSq (fieldS D) * X ^ 2 ≤ 0.25 * 1 :=
    mul_le_mul (h3.trans h5) h7 (sq_nonneg X) (by norm_num)
  norm_num at h8 ⊢; linarith

theorem doppler_cut_WRONG (y : ℝ) {X : ℝ} (hX : 0 < X) :
    IsMemory (fun x => if x ≤ X then doppler (y * x) / ∫ u in Ioc 0 X, doppler (y * u) else 0) (X / 2) := by
  have e : ∀ r, doppler r = exp (-r) := cosh_sub_sinh
  have hc : Continuous fun u : ℝ => doppler (y * u) := by simp only [e]; fun_prop
  have hZ : 0 < ∫ u in Ioc 0 X, doppler (y * u) := by
    rw [← intervalIntegral.integral_of_le hX.le]
    exact intervalIntegral.intervalIntegral_pos_of_pos (hc.intervalIntegrable 0 X) (fun u => by rw [e]; exact exp_pos _) hX
  set Z := ∫ u in Ioc 0 X, doppler (y * u) with hZd
  have i1 : IntegrableOn (fun x => doppler (y * x) / Z) (Ioc 0 X) := (hc.integrableOn_Ioc).div_const Z
  have c1 : EqOn (fun x => doppler (y * x) / Z) (fun x => if x ≤ X then doppler (y * x) / Z else 0) (Ioc 0 X) :=
    fun x hx => (ite_eq_left hx.2).symm
  have c2 : EqOn (fun _ => (0:ℝ)) (fun x => if x ≤ X then doppler (y * x) / Z else 0) (Ioi X) :=
    fun x hx => (ite_eq_right (not_le.2 hx)).symm
  have j1 : IntegrableOn (fun x => if x ≤ X then doppler (y * x) / Z else 0) (Ioc 0 X) := i1.congr_fun c1 measurableSet_Ioc
  have j2 : IntegrableOn (fun x => if x ≤ X then doppler (y * x) / Z else 0) (Ioi X) :=
    integrableOn_zero.congr_fun c2 measurableSet_Ioi
  refine ⟨fun x => ?_, ?_, ?_, fun x hx => ite_eq_right (not_le.2 hx)⟩
  · by_cases h : x ≤ X
    · simp only [ite_eq_left h]; rw [e]; positivity
    · simp only [ite_eq_right h]; exact le_rfl
  · rw [← Ioc_union_Ioi_eq_Ioi hX.le]; exact j1.union j2
  · rw [← Ioc_union_Ioi_eq_Ioi hX.le, setIntegral_union Ioc_disjoint_Ioi_same measurableSet_Ioi j1 j2,
      ← setIntegral_congr_fun measurableSet_Ioc c1, ← setIntegral_congr_fun measurableSet_Ioi c2, integral_div, ← hZd]
    simp [hZ.ne']


/-! ## Each refutation refutes exactly its twin -/

example : ¬ type_of% @doppler_rule_WRONG := doppler_rule_false
example : ¬ type_of% @memory_fixed_WRONG := memory_fixed_false
example : ¬ type_of% @memory_gain_WRONG := memory_gain_false
example : ¬ type_of% @share_bounds_WRONG := share_bounds_false
example : ¬ type_of% @share_strictMono_WRONG := share_strictMono_false
example : ¬ type_of% @any_memory_WRONG := any_memory_false
example : ¬ type_of% @share_small_WRONG := share_small_false
example : ¬ type_of% @share_large_WRONG := share_large_false
example : ¬ type_of% @one_pull_WRONG := one_pull_false
example : ¬ type_of% @flat_curve_WRONG := flat_curve_false
example : ¬ type_of% @thermal_one_WRONG := thermal_one_false
example : ¬ type_of% @thermal_three_WRONG := thermal_three_false
example : ¬ type_of% @thermal_five_WRONG := thermal_five_false
example : ¬ type_of% @scalar_isSpectrum_WRONG := scalar_isSpectrum_false
example : ¬ type_of% @light_isSpectrum_WRONG := light_isSpectrum_false
example : ¬ type_of% @wave_isSpectrum_WRONG := wave_isSpectrum_false
example : ¬ type_of% @scalar_scale_WRONG := scalar_scale_false
example : ¬ type_of% @light_scale_WRONG := light_scale_false
example : ¬ type_of% @wave_scale_WRONG := wave_scale_false
example : ¬ type_of% @kept_doppler_WRONG := kept_doppler_false
example : ¬ type_of% @kappa_general_WRONG := kappa_general_false
example : ¬ type_of% @kappa_scalar_WRONG := kappa_scalar_false
example : ¬ type_of% @kappa_light_WRONG := kappa_light_false
example : ¬ type_of% @kappa_waves_WRONG := kappa_waves_false
example : ¬ type_of% @kappa_values_WRONG := kappa_values_false
example : ¬ type_of% @half_between_WRONG := half_between_false
example : ¬ type_of% @rational_never_half_WRONG := rational_never_half_false
example : ¬ type_of% @rate_for_half_WRONG := rate_for_half_false
example : ¬ type_of% @premises_exist_WRONG := premises_exist_false
example : ¬ type_of% @field_links_WRONG := field_links_false
example : ¬ type_of% @fieldS_isSpectrum_WRONG := fieldS_isSpectrum_false
example : ¬ type_of% @every_field_WRONG := every_field_false
example : ¬ type_of% @kappa_every_field_WRONG := kappa_every_field_false
example : ¬ type_of% @mixture_WRONG := mixture_false
example : ¬ type_of% @light_and_waves_WRONG := light_and_waves_false
example : ¬ type_of% @whole_numbers_never_half_WRONG := whole_numbers_never_half_false
example : ¬ type_of% @tuned_mixture_WRONG := tuned_mixture_false
example : ¬ type_of% @age_floor_WRONG := age_floor_false
example : ¬ type_of% @too_young_WRONG := too_young_false
example : ¬ type_of% @doppler_cut_WRONG := doppler_cut_false

end HBI1
