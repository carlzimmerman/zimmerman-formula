import LCC21_World2
import LCC21_Allow
/-! THE WORLD, written out: its size, the matter in it, its threshold rule, and the vectors that keep the even numbers even; and that it closes up around the box. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21.World
open LCC1 LCC3
open Real (sin cos exp)
variable (c : Par) (om : ℝ)

/-- the length by which all four coordinates are scaled -/
noncomputable def Ln : ℝ := dl c om / (c.a0 * c.D0)
noncomputable def UU : ℝ := Ln c om / (8 * Real.pi * c.G)
/-- the mean charge, even everywhere -/
noncomputable def m1 : ℝ := 1 / (8 * Real.pi * c.G * r0 c * Ln c om ^ 2)

/-! ### the matter -/
noncomputable def py (x : ℝ) : ℝ := (w0 om x ^ 2 * ph om x / NN om x + w1 om x * ph om x + w0 om x * ph1 om x - w0 om x * ph om x * E1 c om x / (2 * EE c om x) + qh om x ^ 2 - EE c om x * (2 * dl c om * TT x * jj c om x + c.eps * jj c om x ^ 2 - w0 om x ^ 2 / NN om x)) / EE c om x
noncomputable def rh (x : ℝ) : ℝ := 1 - 2 * (qh1 om x / EE c om x - qh om x * E1 c om x / (2 * EE c om x ^ 2)) - 3 * qh om x ^ 2 / EE c om x - c.eps * jj c om x ^ 2
noncomputable def Ms (x : ℝ) : ℝ := 2 * UU c om * ll c om x * NN om x * py c om x * √(NN om x ^ 2 - bb om x ^ 2 / 4)
noncomputable def ms (x : ℝ) : ℝ := 2 * UU c om * ll c om x * NN om x * py c om x * (NN om x + bb om x ^ 2 * (1 / NN om x - ph om x) / 4) / (r0 c * (1 + 2 * w1 om x))
noncomputable def M0 (x : ℝ) : ℝ := UU c om * (ll c om x * bb om x ^ 2 * rh c om x - 8 * ll c om x * NN om x ^ 2 * py c om x)
noncomputable def m0 (x : ℝ) : ℝ := UU c om * (ll c om x * bb om x ^ 2 / r0 c + 2 * J1 c om x) - 4 * ms c om x

/-! ### sums over the box -/
noncomputable def I0 : ℝ := ∫ x in (0 : ℝ)..(2 * Real.pi), ll c om x * bb om x ^ 2
noncomputable def I1 : ℝ := ∫ x in (0 : ℝ)..(2 * Real.pi), bb om x ^ 2 * |R1 c om x|
noncomputable def Y0 : ℝ := (∫ x in (0 : ℝ)..(2 * Real.pi), ll c om x * bb om x ^ 2 * RR c om x) / I0 c om
/-- how steeply the threshold rises with the mean charge -/
noncomputable def tau : ℝ := kk c * Ln c om * (r0 c + Y0 c om) * I0 c om / I1 c om
/-- THE THRESHOLD'S RULE: an exponential of the mean charge -/
noncomputable def law : Law where
  c := c
  thr := fun m => c.D0 * exp (tau c om * (m - m1 c om) / c.D0)
  pos := fun m => mul_pos c.h0 (Real.exp_pos _)
  lam := 0
  Lam := -1 / Ln c om ^ 2
noncomputable def gz (x : ℝ) : ℝ := ll c om x * bb om x ^ 2 * (Y0 c om - RR c om x)
noncomputable def gx (x : ℝ) : ℝ := bb om x ^ 2 * |R1 c om x| * (tau c om / (kk c * Ln c om)) - ll c om x * bb om x ^ 2 * (r0 c + Y0 c om)

/-- THE SHEETS -/
noncomputable def sheet : Sheet where
  n x := Ln c om * NN om x
  X x := Ln c om ^ 2 * EE c om x
  Z x := Ln c om ^ 2 * bb om x ^ 2
  y x := (Y0 c om - RR c om x) / NN om x
  κ x := -(r0 c + Y0 c om) / NN om x
  P x := -(kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x))
  Q x := -(kf c om x / (4 * Real.pi * c.G * Ln c om ^ 2 * ll c om x))
  ζ x := (∫ t in (0 : ℝ)..x, gz c om t) / (NN om x * ll c om x * bb om x ^ 2)
  ξ x := (∫ t in (0 : ℝ)..x, gx c om t) / (NN om x * ll c om x * bb om x ^ 2)
  ν := m1 c om
  μ := m1 c om

section
variable {c om} (h0 : 0 < om) (h1 : om ≤ 1 / 1000)
include h0
lemma dl_pos : 0 < dl c om := by have := (r0_bd c).1; unfold dl; positivity
lemma Ln_pos : 0 < Ln c om := div_pos (dl_pos h0) (mul_pos c.ha c.h0)
lemma Ln_eq : c.a0 * c.D0 * Ln c om = dl c om := by unfold Ln; have := c.ha.ne'; have := c.h0.ne'; field_simp
lemma UU_pos : 0 < UU c om := div_pos (Ln_pos h0) (mul_pos (mul_pos (by norm_num) Real.pi_pos) c.hG)
lemma m1_pos : 0 < m1 c om := by have := Ln_pos (c := c) h0; have := (r0_bd c).1; have := c.hG; have := Real.pi_pos; unfold m1; positivity
lemma bb_pos (x : ℝ) : 0 < bb om x := div_pos (Real.exp_pos _) (NN_pos h0 x)
include h1
/-- lengths along the sheets differ from L by at most a thousandth -/
lemma bb_bd (x : ℝ) : 1 - om ≤ bb om x ∧ bb om x ≤ 1 + om := by
  obtain ⟨n1, n2⟩ := NN_bd h0 x
  have q := qp x 5
  have P0 : 0 ≤ Ph om x := by unfold Ph; exact mul_nonneg (by positivity) q.1
  have P1 : Ph om x ≤ om / 2 := by unfold Ph; nlinarith [mul_nonneg (sq_nonneg om) q.1]
  have e1 : 1 ≤ exp (Ph om x) := Real.one_le_exp P0
  have e2 : exp (Ph om x) ≤ 1 + om := by
    have a := Real.add_one_le_exp (-Ph om x)
    have b : exp (Ph om x) * exp (-Ph om x) = 1 := by rw [← Real.exp_add]; simp
    have p := Real.exp_pos (Ph om x)
    have : exp (Ph om x) * (1 - om / 2) ≤ 1 := by nlinarith
    nlinarith
  have n0 := NN_pos h0 x
  unfold bb; constructor
  · rw [le_div_iff₀ n0]; nlinarith
  · rw [div_le_iff₀ n0]; nlinarith
lemma root_pos (x : ℝ) : 0 < NN om x ^ 2 - bb om x ^ 2 / 4 := by
  have := (NN_bd h0 x).1; have := (bb_bd h0 h1 x).2; have := bb_pos h0 x; nlinarith
lemma g0_pos (x : ℝ) : 0 < ll c om x * bb om x ^ 2 := mul_pos (ll_pos c h0 h1 x) (pow_pos (bb_pos h0 x) 2)

/-! ### continuity -/
lemma k_ll : Continuous (ll c om) := (cll c h0 h1).continuous
lemma k_bb : Continuous (bb om) := (cbb h0 h1).continuous
omit h0 h1 in
lemma k_RR : Continuous (RR c om) := (cRR c).continuous
omit h0 h1 in
lemma k_w : Continuous (w0 om) ∧ Continuous (w1 om) ∧ Continuous (w2 om) := ⟨(cw0 om).continuous, (cw1 om).continuous, cw2 om⟩
omit h0 h1 in
lemma k_R1 : Continuous (R1 c om) := by obtain ⟨a, b, _⟩ := k_w (om := om); unfold R1; fun_prop
omit h0 h1 in
lemma k_NN : Continuous (NN om) := (cNN om).continuous
lemma k_gz : Continuous (gz c om) := by have := k_ll (c := c) h0 h1; have := k_bb h0 h1; have := k_RR (c := c) (om := om); unfold gz; fun_prop
lemma k_gx : Continuous (gx c om) := by have := k_ll (c := c) h0 h1; have := k_bb h0 h1; have := (k_R1 (c := c) (om := om)).abs; unfold gx; fun_prop

/-! ### period 2 pi -/
omit h0 h1 in
lemma per_all (x : ℝ) : qq (x + 2 * Real.pi) = qq x ∧ BB (x + 2 * Real.pi) = BB x ∧ w0 om (x + 2 * Real.pi) = w0 om x ∧ w1 om (x + 2 * Real.pi) = w1 om x ∧ w2 om (x + 2 * Real.pi) = w2 om x ∧ HH om (x + 2 * Real.pi) = HH om x ∧ NN om (x + 2 * Real.pi) = NN om x ∧
    ph om (x + 2 * Real.pi) = ph om x ∧ ph1 om (x + 2 * Real.pi) = ph1 om x ∧ bb om (x + 2 * Real.pi) = bb om x ∧ TT (x + 2 * Real.pi) = TT x ∧ T1 (x + 2 * Real.pi) = T1 x := by
  have a : qq (x + 2 * Real.pi) = qq x := by unfold qq; rw [Real.cos_add_two_pi]
  have b : BB (x + 2 * Real.pi) = BB x := by unfold BB; rw [Real.cos_add_two_pi]
  have d : NN om (x + 2 * Real.pi) = NN om x := by unfold NN HH; rw [Real.cos_add_two_pi]
  refine ⟨a, b, ?_, ?_, ?_, ?_, d, ?_, ?_, ?_, ?_, ?_⟩
  · unfold w0; rw [a, Real.sin_add_two_pi]
  · unfold w1; rw [a, Real.sin_add_two_pi, Real.cos_add_two_pi]
  · unfold w2; rw [a, Real.sin_add_two_pi, Real.cos_add_two_pi]
  · unfold HH; rw [Real.cos_add_two_pi]
  · unfold ph; rw [Real.cos_add_two_pi]
  · unfold ph1; rw [Real.sin_add_two_pi]
  · unfold bb Ph; rw [a, d]
  · unfold TT FF; rw [b, Real.sin_add_two_pi]
  · unfold T1 FF; rw [b, Real.sin_add_two_pi, Real.cos_add_two_pi]
omit h0 h1 in
lemma per_c (x : ℝ) : EE c om (x + 2 * Real.pi) = EE c om x ∧ E1 c om (x + 2 * Real.pi) = E1 c om x ∧ ll c om (x + 2 * Real.pi) = ll c om x ∧ RR c om (x + 2 * Real.pi) = RR c om x ∧ R1 c om (x + 2 * Real.pi) = R1 c om x ∧ jj c om (x + 2 * Real.pi) = jj c om x ∧ j1 c om (x + 2 * Real.pi) = j1 c om x ∧
    kf c om (x + 2 * Real.pi) = kf c om x ∧ J1 c om (x + 2 * Real.pi) = J1 c om x := by
  obtain ⟨_, _, p0, p1, p2, pH, pN, pp, pq, pb, pT, pU⟩ := per_all (om := om) x
  have e : EE c om (x + 2 * Real.pi) = EE c om x := by unfold EE; rw [p1, pN, pp]
  have e1 : E1 c om (x + 2 * Real.pi) = E1 c om x := by unfold E1; rw [p0, p1, p2, pN, pp, pq, e]
  have l : ll c om (x + 2 * Real.pi) = ll c om x := by unfold ll; rw [e]
  have r : R1 c om (x + 2 * Real.pi) = R1 c om x := by unfold R1; rw [p0, p1]
  have j : jj c om (x + 2 * Real.pi) = jj c om x := by unfold jj; rw [r, l, pN]
  have jp : j1 c om (x + 2 * Real.pi) = j1 c om x := by unfold j1; rw [p0, p1, p2, pN, e, e1, l, j]
  have k : kf c om (x + 2 * Real.pi) = kf c om x := by unfold kf; rw [pT, j]
  refine ⟨e, e1, l, ?_, r, j, jp, k, ?_⟩
  · unfold RR; rw [p0, pH]
  · unfold J1 qh; rw [pb, p0, pp, pN, pU, jp, k]

/-! ### the sums close up -/
lemma I0_pos : 0 < I0 c om := intervalIntegral.integral_pos (by have := Real.pi_pos; linarith) ((k_ll h0 h1).mul ((k_bb h0 h1).pow 2)).continuousOn (fun x _ => (g0_pos h0 h1 x).le) ⟨0, ⟨le_refl _, by have := Real.pi_pos; linarith⟩, g0_pos h0 h1 0⟩
lemma I1_pos : 0 < I1 c om := by
  refine intervalIntegral.integral_pos (by have := Real.pi_pos; linarith) (((k_bb h0 h1).pow 2).mul (k_R1).abs).continuousOn (fun x _ => by positivity) ⟨Real.pi / 2, ⟨by have := Real.pi_pos; linarith, by have := Real.pi_pos; linarith⟩, ?_⟩
  have q : qq (Real.pi / 2) = 1 := by unfold qq; simp
  have w : w0 om (Real.pi / 2) = om := by unfold w0; simp [q]
  have s := (s1_bd h0 h1 (Real.pi / 2)).1
  have r := (r0_bd c).1
  have : 0 < R1 c om (Real.pi / 2) := by unfold R1; rw [w]; exact mul_pos (mul_pos r h0) (by linarith)
  exact mul_pos (pow_pos (bb_pos h0 _) 2) (abs_pos.2 this.ne')
lemma sum_gz : ∫ x in (0 : ℝ)..(2 * Real.pi), gz c om x = 0 := by
  have a := k_ll (c := c) h0 h1; have b := k_bb h0 h1; have r := k_RR (c := c) (om := om)
  have e : gz c om = fun x => ll c om x * bb om x ^ 2 * Y0 c om - ll c om x * bb om x ^ 2 * RR c om x := funext fun x => by unfold gz; ring
  rw [e, intervalIntegral.integral_sub (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _), intervalIntegral.integral_mul_const]
  have : I0 c om ≠ 0 := (I0_pos h0 h1).ne'
  show I0 c om * Y0 c om - _ = 0
  unfold Y0; field_simp; simp
lemma sum_gx : ∫ x in (0 : ℝ)..(2 * Real.pi), gx c om x = 0 := by
  have a := k_ll (c := c) h0 h1; have b := k_bb h0 h1; have r := (k_R1 (c := c) (om := om)).abs
  unfold gx
  rw [intervalIntegral.integral_sub (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _), intervalIntegral.integral_mul_const, intervalIntegral.integral_mul_const]
  show I1 c om * _ - I0 c om * _ = 0
  have := (I1_pos (c := c) h0 h1).ne'; have := (kk_pos c).ne'; have := (Ln_pos (c := c) h0).ne'
  unfold tau; field_simp; ring
omit h0 h1 in
lemma int_per {f : ℝ → ℝ} (cf : Continuous f) (pf : ∀ x, f (x + 2 * Real.pi) = f x) (s : ∫ x in (0 : ℝ)..(2 * Real.pi), f x = 0) (x : ℝ) : ∫ t in (0 : ℝ)..(x + 2 * Real.pi), f t = ∫ t in (0 : ℝ)..x, f t := by
  rw [← intervalIntegral.integral_add_adjacent_intervals (cf.intervalIntegrable 0 x) (cf.intervalIntegrable x _)]
  have := (show Function.Periodic f (2 * Real.pi) from pf).intervalIntegral_add_eq x 0
  rw [this, zero_add, s, add_zero]
end
end LCC21.World
