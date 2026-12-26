import OWH15_Deep
import OWH16_Statement
/-! OWH16, proofs, part 1: numbers and the law of the push. Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH16
open OWH15

/-! ### exponentials -/

/-- the misfit of e^(4u) from its tangent -/
noncomputable def psi (u : ℝ) : ℝ := Real.exp (4 * u) - 1 - 4 * u

lemma psi_nonneg (u : ℝ) : 0 ≤ psi u := by have := Real.add_one_le_exp (4 * u); rw [psi]; linarith

lemma psi_zero {u : ℝ} (h : psi u = 0) : u = 0 := by
  by_contra c
  have := Real.add_one_lt_exp (show 4 * u ≠ 0 by simpa using c); rw [psi] at h; linarith

/-- the volume's misfit outweighs it -/
lemma psi_six (u : ℝ) : 3 / 2 * psi u ≤ Real.exp (6 * u) - 1 - 6 * u := by
  have h4 : Real.exp (4 * u) = Real.exp (2 * u) ^ 2 := by rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
  have h6 : Real.exp (6 * u) = Real.exp (2 * u) ^ 3 := by rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
  have t := Real.exp_pos (2 * u)
  rw [psi, h4, h6]
  nlinarith [mul_nonneg (sq_nonneg (Real.exp (2 * u) - 1)) (show 0 ≤ 2 * Real.exp (2 * u) + 1 by linarith)]

lemma low_eight (u : ℝ) : 1 - Real.exp (-(8 * u)) - 8 * u ≤ 0 := by have := Real.add_one_le_exp (-(8 * u)); linarith

/-- (e^s - 1)^2 against e^s - 1 - s, for s below 0 -/
lemma sq_low {s : ℝ} (h : s ≤ 0) : (Real.exp s - 1) ^ 2 ≤ 2 * (Real.exp s - 1 - s) := by
  let f : ℝ → ℝ := fun s => 4 * Real.exp s - 3 - 2 * s - Real.exp s ^ 2
  have d : ∀ s, HasDerivAt f (4 * Real.exp s - 2 - 2 * Real.exp s * Real.exp s) s := fun s => by
    have e := Real.hasDerivAt_exp s
    have := (((e.const_mul 4).sub_const 3).sub ((hasDerivAt_id s).const_mul 2)).sub (e.pow 2)
    refine this.congr_deriv ?_
    simp only [Nat.cast_ofNat, Nat.add_one_sub_one, pow_one]; ring
  have a : Antitone f := antitone_of_deriv_nonpos (fun s => (d s).differentiableAt) fun s => by rw [(d s).deriv]; nlinarith [sq_nonneg (Real.exp s - 1)]
  have := a h
  simp only [f, Real.exp_zero] at this
  nlinarith

lemma sq_high {s : ℝ} (h : 0 ≤ s) : (Real.exp s - 1) ^ 2 ≤ 2 * Real.exp s * (Real.exp s - 1 - s) := by
  have a : s ≤ Real.sinh s := Real.self_le_sinh_iff.2 h
  rw [Real.sinh_eq] at a
  have p := Real.exp_pos s
  have q : Real.exp s * Real.exp (-s) = 1 := by rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
  nlinarith [mul_le_mul_of_nonneg_left a p.le]

lemma sq_psi {u q : ℝ} (h1 : 1 ≤ q ^ 2) (h : Real.exp (4 * u) ≤ q ^ 2) : (Real.exp (4 * u) - 1) ^ 2 ≤ 2 * q ^ 2 * psi u := by
  have p := psi_nonneg u
  rcases le_total (4 * u) 0 with c | c
  · refine (sq_low c).trans ?_; rw [psi] at *; nlinarith
  · refine (sq_high c).trans ?_; rw [psi] at *; nlinarith

/-! ### matter's energy lies above its tangent -/

lemma tangent {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (u : ℝ) :
    √(a + b) - Real.exp (-(2 * u)) * √(a + b * Real.exp (-(4 * u))) ≤ 2 * (√(a + b) + b / √(a + b)) * u := by
  rcases eq_or_lt_of_le (add_nonneg ha hb) with z | z
  · have a0 : a = 0 := by linarith
    have b0 : b = 0 := by linarith
    simp [a0, b0]
  · set R := √(a + b)
    have R0 : 0 < R := Real.sqrt_pos.2 z
    have R2 : R ^ 2 = a + b := Real.sq_sqrt z.le
    -- the tangent of the square root's square
    have e4 : Real.exp (-(4 * u)) = Real.exp (-(2 * u)) ^ 2 := by rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
    set t := Real.exp (-(2 * u)) with ht
    have t0 : 0 < t := Real.exp_pos _
    have key : R * (1 - 2 * (1 + b / R ^ 2) * u) ≤ t * √(a + b * t ^ 2) := by
      -- weights a/(a+b), b/(a+b): e^(-4u) and e^(-8u)
      have w1 : 0 ≤ a / R ^ 2 := by positivity
      have w2 : 0 ≤ b / R ^ 2 := by positivity
      have ws : a / R ^ 2 + b / R ^ 2 = 1 := by rw [← add_div, ← R2, div_self (by positivity)]
      have cv := convexOn_exp.2 (mem_univ (-(4 * u))) (mem_univ (-(8 * u))) w1 w2 ws
      simp only [smul_eq_mul] at cv
      set v := a / R ^ 2 * -(4 * u) + b / R ^ 2 * -(8 * u) with hv
      have v' : v / 2 = -(2 * (1 + b / R ^ 2) * u) := by
        have : a / R ^ 2 = 1 - b / R ^ 2 := by linarith
        rw [hv, this]; ring
      have half : Real.exp v = Real.exp (v / 2) ^ 2 := by rw [← Real.exp_nat_mul]; congr 1; push_cast; ring
      have e8 : Real.exp (-(8 * u)) = t ^ 4 := by rw [ht, ← Real.exp_nat_mul]; congr 1; push_cast; ring
      have up : (R * Real.exp (v / 2)) ^ 2 ≤ (t * √(a + b * t ^ 2)) ^ 2 := by
        rw [mul_pow, mul_pow, ← half, Real.sq_sqrt (show 0 ≤ a + b * t ^ 2 by positivity)]
        calc R ^ 2 * Real.exp v ≤ R ^ 2 * (a / R ^ 2 * Real.exp (-(4 * u)) + b / R ^ 2 * Real.exp (-(8 * u))) := mul_le_mul_of_nonneg_left cv (sq_nonneg _)
          _ = t ^ 2 * (a + b * t ^ 2) := by rw [e4, e8]; field_simp
      have up' := (le_abs_self _).trans (abs_le_of_sq_le_sq up (by positivity))
      have low := Real.add_one_le_exp (v / 2)
      calc R * (1 - 2 * (1 + b / R ^ 2) * u) = R * (v / 2 + 1) := by rw [v']; ring
        _ ≤ R * Real.exp (v / 2) := mul_le_mul_of_nonneg_left low R0.le
        _ ≤ _ := up'
    rw [e4]
    have : R * (1 - 2 * (1 + b / R ^ 2) * u) = R - 2 * (R + b / R) * u := by field_simp
    linarith

/-! ### the law -/

variable {L : Law} {F P : Vec}

lemma fit_sq (h : L.Fits F P) : ‖P‖ ^ 2 ≤ L.D0 ^ 2 + 4 * (‖F‖ * ‖P‖) := by
  have e0 := norm_nonneg F
  have a := h.norm
  have s1 : L.stp ‖F‖ ≤ L.D0 + ‖F‖ := max_le (by linarith) ((div_le_self e0 (by linarith)).trans (by linarith [L.hD]))
  have s2 : L.eps * ‖F‖ ≤ ‖F‖ := by nlinarith [L.h1]
  rw [disp_eq] at a
  have b : ‖P‖ ≤ L.D0 + 2 * ‖F‖ := by linarith
  nlinarith [norm_nonneg P, mul_le_mul_of_nonneg_right b (norm_nonneg P), sq_nonneg (‖P‖ - L.D0)]

/-- push and flux lie along one line -/
lemma fit_inner (h : L.Fits F P) : ⟪F, P⟫ = ‖F‖ * ‖P‖ := by
  rw [real_inner_comm]
  rcases h with ⟨z, _⟩ | ⟨z, h'⟩
  · simp [z]
  · have n0 : ‖F‖ ≠ 0 := norm_ne_zero_iff.2 z
    rw [Law.Fits.inner (Or.inr ⟨z, h'⟩)]
    congr 1
    rw [h', norm_smul, Real.norm_eq_abs, abs_of_nonneg (div_nonneg (disp_pos L (norm_nonneg F)).le (norm_nonneg F))]; field_simp

lemma stp_cont (L : Law) : ContinuousOn L.stp (Ici 0) := by
  have : L.stp = fun e => L.disp e - L.eps * e := by funext e; rw [disp_eq]; ring
  rw [this]; exact (disp_cont L).sub (by fun_prop)
lemma stp_int (L : Law) {e f : ℝ} (he : 0 ≤ e) (hf : 0 ≤ f) : IntervalIntegrable L.stp volume e f :=
  ((stp_cont L).mono fun x hx => by rw [mem_uIcc] at hx; rcases hx with h | h <;> exact le_trans (by assumption) h.1).intervalIntegrable

/-- the weight: the step's part and eps e^2/2 -/
lemma wt_split (L : Law) {e : ℝ} (he : 0 ≤ e) : L.wt e = (∫ t in (0 : ℝ)..e, L.stp t) + L.eps * e ^ 2 / 2 := by
  have : L.wt e = ∫ t in (0 : ℝ)..e, (L.stp t + L.eps * t) := rfl
  rw [this, intervalIntegral.integral_add (stp_int L le_rfl he) (by apply Continuous.intervalIntegrable; fun_prop), intervalIntegral.integral_const_mul, integral_id]; ring

lemma stp_line (L : Law) {e f : ℝ} (he : 0 ≤ e) (hf : 0 ≤ f) : L.stp f * (e - f) ≤ (∫ t in (0 : ℝ)..e, L.stp t) - ∫ t in (0 : ℝ)..f, L.stp t := by
  rw [intervalIntegral.integral_interval_sub_left (stp_int L le_rfl he) (stp_int L le_rfl hf)]
  rcases le_total f e with h | h
  · calc L.stp f * (e - f) = ∫ _ in f..e, L.stp f := by simp [mul_comm]
      _ ≤ _ := intervalIntegral.integral_mono_on h (by simp) (stp_int L hf he) fun x hx => stp_mono L hf hx.1
  · rw [intervalIntegral.integral_symm]
    have : ∫ t in e..f, L.stp t ≤ ∫ _ in e..f, L.stp f := intervalIntegral.integral_mono_on h (stp_int L he hf) (by simp) fun x hx => stp_mono L (he.trans hx.1) hx.2
    rw [intervalIntegral.integral_const, smul_eq_mul] at this; linarith

/-- STEEP ENERGY: the energy of push F' and flux P' against any other push F -/
lemma young {F F' P' : Vec} (h : L.Fits F' P') : ⟪F, P'⟫ - L.wt ‖F‖ + L.eps / 2 * ‖F - F'‖ ^ 2 ≤ ‖P'‖ * ‖F'‖ - L.wt ‖F'‖ := by
  have f0 := norm_nonneg F
  have g0 := norm_nonneg F'
  have a := stp_line L f0 g0
  have i := fit_inner h
  have key : ⟪F, P' - L.eps • F'⟫ ≤ ‖F‖ * L.stp ‖F'‖ := by
    refine (real_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_left ?_ f0)
    rcases h with ⟨z, h'⟩ | ⟨z, h'⟩
    · rw [z, smul_zero, sub_zero, norm_zero, stp_zero]; exact h'
    · have n0 : ‖F'‖ ≠ 0 := norm_ne_zero_iff.2 z
      have : P' - L.eps • F' = (L.stp ‖F'‖ / ‖F'‖) • F' := by rw [h', ← sub_smul, disp_eq]; congr 1; field_simp; ring
      rw [this, norm_smul, Real.norm_eq_abs, abs_of_nonneg (div_nonneg (L.hD.le.trans (D0_le_stp L _)) g0)]; field_simp; exact le_rfl
  have e : ‖F'‖ * ‖P'‖ = ‖F'‖ * L.stp ‖F'‖ + L.eps * ‖F'‖ ^ 2 := by
    rcases eq_or_ne F' 0 with z | z
    · simp [z]
    · rw [← i, real_inner_comm, h.inner, disp_eq]; ring
  rw [inner_sub_right, real_inner_smul_right] at key
  rw [wt_split L f0, wt_split L g0, norm_sub_sq_real]
  nlinarith

/-- wt is never below eps e^2/2 -/
lemma wt_eps (L : Law) {e : ℝ} (he : 0 ≤ e) : L.eps * e ^ 2 / 2 ≤ L.wt e := by
  have := stp_line L he le_rfl
  rw [stp_zero, intervalIntegral.integral_same, sub_zero, sub_zero] at this
  rw [wt_split L he]; have := mul_nonneg L.hD.le he; linarith

lemma wt_le (h : L.Fits F P) : L.wt ‖F‖ ≤ ‖F‖ * ‖P‖ := by
  have := young (F := 0) h
  simp only [inner_zero_left, norm_zero, zero_sub, norm_neg] at this
  have z : L.wt 0 = 0 := by simp [Law.wt]
  have := mul_nonneg L.he.le (sq_nonneg ‖F‖)
  nlinarith

/-- THE THRESHOLD'S CHANGE: how much more a push weighs when the mean charge is higher -/
lemma heavier {r : Rule} {tau μ μ' : ℝ} (hs : r.Slow tau) (h0 : 0 ≤ μ) (h : μ ≤ μ') (hf : (r.law μ).Fits F P) :
    ((r.law μ').wt ‖F‖ - (r.law μ).wt ‖F‖) * μ ≤ tau * (μ' - μ) * (‖F‖ * ‖P‖) := by
  have he := norm_nonneg F
  have h0' : 0 ≤ μ' := h0.trans h
  have e1 : (r.law μ).D0 = r.thr μ := by show r.thr (max μ 0) = _; rw [max_eq_left h0]
  have e2 : (r.law μ').D0 = r.thr μ' := by show r.thr (max μ' 0) = _; rw [max_eq_left h0']
  set D := r.thr μ
  set D' := r.thr μ' with hD'
  have t0 : 0 ≤ tau * (μ' - μ) := mul_nonneg hs.1 (sub_nonneg.2 h)
  have fp : 0 ≤ ‖F‖ * ‖P‖ := mul_nonneg he (norm_nonneg P)
  have part : (r.law μ').wt ‖F‖ - (r.law μ).wt ‖F‖ ≤ ‖F‖ * max (D' - D) 0 := by
    rw [wt_split _ he, wt_split _ he]
    have same : (r.law μ').eps = (r.law μ).eps := rfl
    rw [same, add_sub_add_right_eq_sub, ← intervalIntegral.integral_sub (stp_int _ le_rfl he) (stp_int _ le_rfl he)]
    calc _ ≤ ∫ _ in (0 : ℝ)..‖F‖, max (D' - D) 0 := intervalIntegral.integral_mono_on he ((stp_int _ le_rfl he).sub (stp_int _ le_rfl he)) (by simp) fun t _ => by
          show max (r.law μ').D0 (t / (1 + t)) - max (r.law μ).D0 (t / (1 + t)) ≤ _
          rw [e1, e2]
          rcases le_total D' (t / (1 + t)) with c | c
          · rw [max_eq_right c]; have := le_max_right D (t / (1 + t)); have := le_max_right (D' - D) 0; linarith
          · rw [max_eq_left c]; have := le_max_left D (t / (1 + t)); have := le_max_left (D' - D) 0; linarith
      _ = _ := by simp
  have big : ‖F‖ * D ≤ ‖F‖ * ‖P‖ := by
    rcases eq_or_ne F 0 with z | z
    · simp [z]
    · have := Law.Fits.norm_eq hf z
      have := D0_le_disp (r.law μ) he
      refine mul_le_mul_of_nonneg_left ?_ he
      rw [← e1]; linarith
  have sl := hs.2 μ μ' h0 h
  calc _ ≤ ‖F‖ * max (D' - D) 0 * μ := mul_le_mul_of_nonneg_right part h0
    _ ≤ ‖F‖ * (tau * (μ' - μ) * D) := by
        rw [mul_assoc]; refine mul_le_mul_of_nonneg_left ?_ he
        rcases le_total (D' - D) 0 with c | c
        · rw [max_eq_right c, zero_mul]; exact mul_nonneg t0 (r.ht μ h0).le
        · rw [max_eq_left c]; exact sl
    _ = tau * (μ' - μ) * (‖F‖ * D) := by ring
    _ ≤ _ := mul_le_mul_of_nonneg_left big t0

end OWH16
