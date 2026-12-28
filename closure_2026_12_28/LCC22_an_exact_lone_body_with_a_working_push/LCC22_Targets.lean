import LCC22_Lone
/-! THE TARGETS: W1 and W2 proved, F1 and F2 proved false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC22
open LCC1 LCC2 LCC3
open LCC19 (Acts)
theorem w1_holds : W1 := fun w mu0 del h0 ht d0 d1 e1 hD => by
  have n : Num w.c.eps del := ⟨w.c.he, e1, d0, d1⟩
  obtain ⟨τ, H⟩ := fit_ex n h0 ht hD
  exact ⟨_, _, _, _, lone n H d0⟩
/-- the record's own kind of rule for the threshold -/
noncomputable def lawn (c : Par) (p q : ℝ) : Law where
  c := c
  thr := fun x => if 0 < p + q * x then √(p + q * x) else 1
  pos := fun x => by split_ifs with h; exacts [Real.sqrt_pos.2 h, one_pos]
  lam := 0
  Lam := 0
theorem w2_holds : W2 := fun c p q mu0 del he _ _ _ hm d0 d1 => by
  have m0 : 0 < p + q * mu0 := by rw [hm]; positivity
  have t0 : (lawn c p q).thr mu0 = 741 / 10000 := by
    show (if 0 < p + q * mu0 then √(p + q * mu0) else 1) = _
    rw [ite_eq_left m0, hm]; exact Real.sqrt_sq (by norm_num)
  have ht : ContDiffAt ℝ 1 (lawn c p q).thr mu0 := by
    have a : ContDiffAt ℝ 1 (fun x => √(p + q * x)) mu0 := ContDiffAt.sqrt (by fun_prop) m0.ne'
    refine a.congr_of_eventuallyEq ?_
    have o : ∀ᶠ x in 𝓝 mu0, 0 < p + q * x := (by fun_prop : Continuous fun x => p + q * x).continuousAt.eventually_const_lt m0
    filter_upwards [o] with x hx
    exact ite_eq_left hx
  have hc : (lawn c p q).c.eps = 3 / 1000 := he
  obtain ⟨b, R, R2, mass, L⟩ := w1_holds (lawn c p q) mu0 del rfl ht d0 (by linarith) (by rw [hc]; norm_num) (by rw [hc, t0]; linarith)
  refine ⟨lawn c p q, b, R, R2, mass, rfl, rfl, fun x _ hx => ?_, t0, L⟩
  show (if 0 < p + q * x then √(p + q * x) else 1) ^ 2 = _
  rw [ite_eq_left hx]; exact Real.sq_sqrt hx.le
/-- there is a place at every distance -/
lemma at_r {r : ℝ} (h : 0 ≤ r) : far ![0, r, 0, 0] = r := by
  rw [far_eq]; simp [Real.sqrt_sq h]
theorem f1_false : ¬ F1 := fun h => by
  obtain ⟨w, b, R, R2, mass, -, l, -, -, L⟩ := w2_holds ⟨1, 1, 1, 3 / 1000, one_pos, one_pos, one_pos, by norm_num⟩ ((741 / 10000) ^ 2) 0 0 (1 / 100) rfl (by positivity) le_rfl le_rfl (by ring) (by norm_num) (by norm_num)
  have e := at_r L.edges.1.le
  exact h w b l.ge L.allowed ![0, R, 0, 0] ((L.acts _).2 (by rw [e]; exact ⟨L.edges.1, L.edges.2.1⟩))
theorem f2_false : ¬ F2 := by
  rintro ⟨w, mu0, del, b, R, R2, mass, t1, d0, hD, L, r, r0, rR, h⟩
  have s := (L.strong r r0 rR).2.2
  have e0 := w.c.he; have T0 := w.pos mu0
  have q0 : 0 < w.c.a0 * w.thr mu0 := mul_pos w.c.ha T0
  have e1 : 0 < 1 - w.c.eps := by linarith
  have T1 : 0 < 1 - w.thr mu0 := by linarith
  have a := (mul_le_mul_of_nonneg_left h (sq_nonneg (1 - del))).trans s
  rw [← mul_div_assoc, div_le_div_iff₀ T1 e1] at a
  have b : (1 - del) ^ 2 * (1 - w.c.eps) ≤ 1 - w.thr mu0 := by
    refine le_of_mul_le_mul_left ?_ q0; linarith
  nlinarith [mul_pos d0 e0, mul_pos d0 d0, mul_pos (mul_pos d0 d0) e1]
end LCC22
