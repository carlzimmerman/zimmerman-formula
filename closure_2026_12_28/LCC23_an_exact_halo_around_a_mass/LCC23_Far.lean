import LCC22_Far
import LCC23_Prof
/-! BEYOND THE PUSH'S END the profile is Schwarzschild's, and the distance fits its usual even coordinate. The constant in the distance is chosen for that. LCC22's proof, with the slope and the end of the push left free. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC3 LCC22
open LCC2 hiding far
/-- S the slope, j = (1/S - 1)/t, A twice the mass in units of size, T where the push ends -/
structure Beyond (S j : ℝ → ℝ) (A T lam : ℝ) : Prop where
  A0 : 0 < A
  AT : A < T
  l0 : 0 < lam
  S0 : ∀ t, 0 ≤ t → 0 < S t
  cj : Continuous j
  je : ∀ t, 0 < t → j t * (t * S t) = 1 - S t
  fa : ∀ t, T ≤ t → S t = √(1 - A / t)
/-- the distance of the push's end -/
noncomputable def rT (A T lam : ℝ) : ℝ := (T - A / 2 + √(T ^ 2 - A * T)) / (2 * lam)
noncomputable def CT (j : ℝ → ℝ) (A T lam : ℝ) : ℝ := rT A T lam / (T * Real.exp (Jt j T))
section
variable {S j : ℝ → ℝ} {A T lam : ℝ} (b : Beyond S j A T lam)
include b
lemma T0 : 0 < T := b.A0.trans b.AT
lemma discT : 0 < T ^ 2 - A * T := by have := mul_pos (T0 b) (sub_pos.2 (b.AT)); linarith [this, sq (T)]
/-- the edge lies outside the place where Schwarzschild's clock stands still -/
lemma rT_gt : A / (2 * lam) / 2 < rT A T lam := by
  have a := b.AT; have q0 := Real.sqrt_pos.2 (discT b); have l0 := b.l0
  unfold rT; rw [div_div, div_lt_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_pos b.l0 q0, mul_pos b.l0 (sub_pos.2 a)]
lemma mT_pos : 0 < A / (2 * lam) := div_pos b.A0 (mul_pos two_pos b.l0)
lemma rT_pos : 0 < rT A T lam := (by have := mT_pos b; positivity : 0 < A / (2 * lam) / 2).trans (rT_gt b)
lemma tS_T : tS lam (A / (2 * lam)) (rT A T lam) = T := by
  have r0 := (rT_pos b).ne'; have l := b.l0.ne'
  have D := Real.sq_sqrt (discT b).le
  have q : 2 * lam * rT A T lam = T - A / 2 + √(T ^ 2 - A * T) := by unfold rT; field_simp
  have s : (2 * lam * rT A T lam - (T - A / 2)) ^ 2 = T ^ 2 - A * T := by rw [q]; linear_combination D
  unfold tS
  generalize rT A T lam = r at *
  have g : tS lam (A / (2 * lam)) r * (4 * lam * r) = (2 * lam * r + A / 2) ^ 2 := by unfold tS; field_simp; ring
  refine mul_right_cancel₀ (mul_ne_zero (mul_ne_zero four_ne_zero l) r0) ?_
  refine g.trans ?_
  linear_combination s
lemma tS_up {r : ℝ} (h : rT A T lam ≤ r) : T ≤ tS lam (A / (2 * lam)) r := by
  have a := rT_gt b; have m := mT_pos b; have p := rT_pos b
  rw [← tS_T b]
  generalize A / (2 * lam) = q at *; generalize rT A T lam = p0 at *
  have r0 := p.trans_le h
  have x : tS lam q r - tS lam q p0 = lam * (r - p0) * (1 - q ^ 2 / (4 * r * p0)) := by unfold tS; field_simp; ring
  have y : q ^ 2 / (4 * r * p0) ≤ 1 := by
    rw [div_le_one (by positivity)]; nlinarith [mul_self_le_mul_self (by positivity : (0 : ℝ) ≤ q / 2) a.le, mul_le_mul_of_nonneg_left h p.le]
  have := mul_nonneg (mul_nonneg b.l0.le (sub_nonneg.2 h)) (sub_nonneg.2 y); linarith
/-- the slope of the distance there is Schwarzschild's -/
lemma S_out {r : ℝ} (h : rT A T lam ≤ r) : S (tS lam (A / (2 * lam)) r) = (1 - A / (2 * lam) / (2 * r)) / (1 + A / (2 * lam) / (2 * r)) := by
  have g := tS_up b h
  have a := rT_gt b; have m := mT_pos b; have r0 := (rT_pos b).trans_le h
  have l0 := b.l0.ne'
  have A0 : A = 2 * lam * (A / (2 * lam)) := by field_simp
  rw [b.fa _ g]
  nth_rw 1 [A0]
  generalize A / (2 * lam) = q at *
  have q1 : q / (2 * r) < 1 := by rw [div_lt_one (by positivity)]; linarith
  have q0 : 0 < q / (2 * r) := by positivity
  have e1 : 1 - 2 * lam * q / tS lam q r = ((1 - q / (2 * r)) / (1 + q / (2 * r))) ^ 2 := by
    unfold tS; have := b.l0.ne'; field_simp; ring
  rw [e1, Real.sqrt_sq (div_nonneg (by linarith) (by linarith))]
lemma CT_pos : 0 < CT j A T lam := div_pos (rT_pos b) (mul_pos (T0 b) (Real.exp_pos _))
lemma rho_T : rho j (CT j A T lam) (T) = rT A T lam := by
  have a := (T0 b).ne'; have q := (Real.exp_pos (Jt j T)).ne'
  unfold rho CT; field_simp
lemma rho_DT {t : ℝ} (h : 0 < t) : HasDerivAt (rho j (CT j A T lam)) (rho j (CT j A T lam) t / (t * S t)) t := by
  have a := ((hasDerivAt_id t).const_mul (CT j A T lam)).fun_mul (Jt_D (b.cj) h).exp
  refine HasDerivAt.congr_deriv (f := rho j (CT j A T lam)) a ?_
  have hS := (b.S0 t h.le).ne'; have t0 := h.ne'; have jj := b.je t h
  rw [eq_div_iff (by positivity)]
  unfold rho; simp only [id_eq, mul_one]
  linear_combination (CT j A T lam * t * Real.exp (Jt j t)) * jj
/-- the distance fits -/
lemma rho_out {r : ℝ} (h : rT A T lam ≤ r) : rho j (CT j A T lam) (tS lam (A / (2 * lam)) r) = r := by
  have p := rT_pos b
  have D : ∀ x, rT A T lam ≤ x → HasDerivAt (fun x => rho j (CT j A T lam) (tS lam (A / (2 * lam)) x) / x) 0 x := fun x hx => by
    have x0 := p.trans_le hx
    have t0 := (T0 b).trans_le (tS_up b hx)
    have m := mT_pos b
    have s := S_out b hx
    have hS := (b.S0 _ t0.le)
    have b1 : HasDerivAt (tS lam (A / (2 * lam))) (tS lam (A / (2 * lam)) x * S (tS lam (A / (2 * lam)) x) / x) x := by
      have := ((hasDerivAt_id x).const_mul lam).fun_mul ((((hasDerivAt_const x (A / (2 * lam))).fun_div ((hasDerivAt_id x).const_mul 2) (by simp only [id_eq]; positivity)).const_add 1).fun_pow 2)
      refine HasDerivAt.congr_deriv (f := tS lam (A / (2 * lam))) this ?_
      rw [s]; unfold tS; generalize A / (2 * lam) = q at *
      simp only [id_eq]; push_cast; field_simp; ring
    have c := (HasDerivAt.comp (h₂ := rho j (CT j A T lam)) x (rho_DT b t0) b1).fun_div (hasDerivAt_id x) x0.ne'
    refine c.congr_deriv ?_
    simp only [Function.comp_apply, id_eq]
    have := hS.ne'; have := t0.ne'
    field_simp; ring
  have k := constant_of_has_deriv_right_zero (a := rT A T lam) (b := r) (f := fun x => rho j (CT j A T lam) (tS lam (A / (2 * lam)) x) / x)
    (fun x hx => (D x hx.1).continuousAt.continuousWithinAt) (fun x hx => (D x hx.1).hasDerivWithinAt) r ⟨h, le_refl r⟩
  rw [tS_T b, rho_T b, div_self p.ne', div_eq_one_iff_eq (p.trans_le h).ne'] at k
  exact k
end
end LCC23
