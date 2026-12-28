import LCC21_World10
import LCC21_Statement
/-! W1: THE EXACT WORLD WITH A WORKING PUSH has every property claimed of it. -/
set_option linter.unusedSectionVars false
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21.World
open LCC1 LCC2 LCC3 LCC13 LCC19
open Real (sin cos exp)

/-- a sheet that the action allows is a motion in LCC13's narrower class -/
lemma sheet_motion {s : Sheet} {r A : ℝ} (g : Good s r A) {w : Law} (hw : ContDiff ℝ 1 w.thr) {K : Fin 5 → Kind} {J : Set ℝ} (ob : LCC12.Steady w K J (s.story r).F (s.story r).l) : LCC13.Motion w K J A (s.story r) := by
  have F := sheet_fits g w hw J
  exact ⟨F.told, ⟨fun e _ => (high_cd g.n2).contDiffAt, F.N.2⟩, F.h, fun e _ => contDiffAt_const, F.y, F.P, F.even, F.keep, F.v, F.slow, F.glued, F.thr, ob⟩
lemma sheet_rests (s : Sheet) (r : ℝ) : Rests (s.story r) (run r) := by
  refine ⟨fun e e' h => ⟨?_, ?_, ?_, ?_, rfl, ?_, rfl, ?_, ?_, ?_⟩, fun e i j h => ?_, fun e => rfl, fun j e => ⟨rfl, run_flat r j⟩⟩
  · show s.n (e 1) = s.n (e' 1); rw [h]
  · show (fun i j => if i = j then ![s.X (e 1), s.Z (e 1), s.Z (e 1)] i else 0) = fun i j => if i = j then ![s.X (e' 1), s.Z (e' 1), s.Z (e' 1)] i else 0; rw [h]
  · show s.y (e 1) = s.y (e' 1); rw [h]
  · show up1 (s.P (e 1)) = up1 (s.P (e' 1)); rw [h]
  · show s.κ (e 1) = s.κ (e' 1); rw [h]
  · show up1 (s.Q (e 1)) = up1 (s.Q (e' 1)); rw [h]
  · show up1 (s.ζ (e 1)) = up1 (s.ζ (e' 1)); rw [h]
  · show up1 (s.ξ (e 1)) = up1 (s.ξ (e' 1)); rw [h]
  · exact ite_eq_right h
lemma sheet_len (s : Sheet) (r : ℝ) (e : Event) : len ((s.story r).F.g e) ((s.story r).F.P e) = s.pp (e 1) := by
  have : (∑ i : Fin 3, ∑ j : Fin 3, (s.story r).F.g e i.succ j.succ * (s.story r).F.P e i * (s.story r).F.P e j) = s.X (e 1) * s.P (e 1) ^ 2 := by
    show (∑ i : Fin 3, ∑ j : Fin 3, sg (s.n (e 1)) (s.X (e 1)) (s.Z (e 1)) i.succ j.succ * up1 (s.P (e 1)) i * up1 (s.P (e 1)) j) = _
    simp only [sg_apply, up1, Fin.sum_univ_three]; simp; ring
  unfold len Sheet.pp; rw [this, Real.sqrt_mul' _ (sq_nonneg _), Real.sqrt_sq_eq_abs]

section
variable {c : Par} {om : ℝ} (h0 : 0 < om) (h1 : om ≤ 1 / 1000)
include h0 h1
lemma q_iff (x : ℝ) : 0 < qq x ↔ 4 * cos x ^ 2 < 1 := by unfold qq; rw [lt_max_iff]; constructor <;> intro h; · rcases h with h | h <;> linarith
                                                         · left; linarith
/-- gravity pulls in the layers -/
lemma w0_ne {x : ℝ} (h : 0 < qq x) : w0 om x ≠ 0 := by
  have := (q_iff h0 h1 x).1 h
  have s : sin x ≠ 0 := fun s => by have := Real.sin_sq_add_cos_sq x; rw [s] at this; linarith
  unfold w0; exact mul_ne_zero (mul_ne_zero h0.ne' s) (pow_ne_zero 4 h.ne')
/-- THE PUSH ACTS in the layers, and nowhere else -/
lemma acts (e : Event) : Acts (law c om) ((world c om).story 1) e ↔ 4 * cos (e 1) ^ 2 < 1 := by
  have L : 0 < c.a0 * Ln c om := mul_pos c.ha (Ln_pos h0)
  have k : LCC9.door ((law c om).par (((world c om).story 1).F.mu e)) = c.D0 / kk c := by
    show c.a0 * (law c om).thr (m1 c om) / (4 * Real.pi * c.G) = _
    rw [thr_m1 h0 h1]; unfold kk; have := c.hG.ne'; have := c.ha.ne'; have := Real.pi_ne_zero; field_simp
  unfold Acts; rw [sheet_len, k, div_lt_iff₀ (kk_pos c), mul_comm, ← q_iff h0 h1]
  have m := r_max (c := c) h0 h1 (e 1)
  change c.D0 < kk c * (sheet c om).pp (e 1) ↔ _
  constructor
  · intro h
    rw [max_eq_left (by linarith)] at m
    by_contra q
    have j : jj c om (e 1) = 0 := by unfold jj R1 w0; rw [le_antisymm (not_lt.1 q) (qq_nn _)]; ring
    rw [j] at m; simp at m; linarith
  · intro h
    have j : jj c om (e 1) ≠ 0 := div_ne_zero (mul_ne_zero (mul_ne_zero (r0_bd c).1.ne' (w0_ne h0 h1 h)) (by have := (s1_bd h0 h1 (e 1)).1; exact (by linarith : (0 : ℝ) < 1 + 2 * w1 om (e 1)).ne')) (mul_ne_zero (ll_pos c h0 h1 _).ne' (NN_pos h0 _).ne')
    have p : 0 < c.eps * |jj c om (e 1)| / (c.a0 * Ln c om) := div_pos (mul_pos c.he (abs_pos.2 j)) L
    rw [← m] at p
    rcases lt_max_iff.1 p with h | h
    · linarith
    · exact absurd h (lt_irrefl _)
lemma d_N (e : Event) : D 1 ((world c om).story 1).N e = 2 * (Ln c om * w0 om (e 1)) := by rw [show ((world c om).story 1).N = fun z : Event => (fun x => 2 * (sheet c om).n x) (z 1) from rfl, high_D ((v_n h0 h1 (e 1)).const_mul 2)]; simp
lemma d_Y (e : Event) : D 1 ((world c om).story 1).Y e = -(2 * Ln c om * R1 c om (e 1)) := by
  have f : ((world c om).story 1).Y = fun z : Event => (fun x => 2 * Ln c om * (Y0 c om - RR c om x)) (z 1) := by
    funext z; show 2 * (Ln c om * NN om (z 1)) * ((Y0 c om - RR c om (z 1)) / NN om (z 1)) = _
    have := (NN_pos h0 (z 1)).ne'; field_simp
  rw [f, high_D (((dRR c (e 1)).const_sub (Y0 c om)).const_mul (2 * Ln c om))]; simp
lemma N_ends : NN om 0 = 1 ∧ NN om Real.pi = 1 + 128 / 315 * om := by
  unfold NN HH; rw [Real.cos_zero, Real.cos_pi, bump_all, intervalIntegral.integral_same]; constructor <;> ring
/-- the threshold rises at least 1/om^2 times as steeply as in proportion -/
lemma steep : c.D0 / om ^ 2 ≤ m1 c om * tau c om := by
  have L := Ln_pos (c := c) h0; obtain ⟨r1, r2, _, _⟩ := r0_bd c; have i1 := I1_pos (c := c) h0 h1; have i0 := I0_pos (c := c) h0 h1
  have a := c.ha; have G := c.hG; have p := Real.pi_pos
  have kl := k_ll (c := c) h0 h1; have kb := k_bb h0 h1; have kr := k_RR (c := c) (om := om); have k1 := (k_R1 (c := c) (om := om)).abs
  have y : 0 ≤ Y0 c om := div_nonneg (intervalIntegral.integral_nonneg (by linarith) fun x _ => mul_nonneg (g0_pos h0 h1 x).le (mul_nonneg r1.le (add_nonneg (HH_bd h0.le x).1 (sq_nonneg _)))) i0.le
  have I : I1 c om ≤ 2 * (r0 c * om) * I0 c om := by
    unfold I1 I0; rw [← intervalIntegral.integral_const_mul]
    refine intervalIntegral.integral_mono_on (by linarith) (Continuous.intervalIntegrable (by fun_prop) _ _) (Continuous.intervalIntegrable (by fun_prop) _ _) fun x _ => ?_
    have b : |R1 c om x| ≤ r0 c * om * (533 / 500) := by unfold R1; exact m2 (m2 (ab r1.le le_rfl) (w0_o h0 x)) (s_o h0 h1 x)
    have l := (ll_bd c h0 h1 x).1; have q := mul_pos r1 h0
    have t : |R1 c om x| ≤ 2 * (r0 c * om) * ll c om x := by nlinarith
    calc bb om x ^ 2 * |R1 c om x| ≤ bb om x ^ 2 * (2 * (r0 c * om) * ll c om x) := mul_le_mul_of_nonneg_left t (sq_nonneg _)
      _ = _ := by ring
  have e : m1 c om * tau c om = (r0 c + Y0 c om) * I0 c om / (2 * c.a0 * r0 c * Ln c om * I1 c om) := by unfold m1 tau kk; field_simp; ring
  have d : c.D0 = 2 * r0 c * om / (c.a0 * Ln c om) := D0_eq h0 h1
  rw [e, d, div_div, div_le_div_iff₀ (by positivity) (by positivity)]
  have s : 4 * r0 c ^ 2 * I1 c om ≤ om * ((r0 c + Y0 c om) * I0 c om) := by
    have r3 : 8 * r0 c ^ 2 ≤ 1 := by nlinarith
    have s1 : 4 * r0 c ^ 2 * I1 c om ≤ 4 * r0 c ^ 2 * (2 * (r0 c * om) * I0 c om) := mul_le_mul_of_nonneg_left I (by positivity)
    have s2 : 8 * r0 c ^ 2 * (r0 c * om * I0 c om) ≤ 1 * (r0 c * om * I0 c om) := mul_le_mul_of_nonneg_right r3 (by positivity)
    have s3 : 0 ≤ om * (Y0 c om * I0 c om) := by positivity
    nlinarith
  have : 0 ≤ c.a0 * Ln c om * om := by positivity
  nlinarith [mul_le_mul_of_nonneg_left s this]
theorem motion : LCC13.Motion (law c om) (heap (M0 c om) (m0 c om) (Ms c om) (ms c om)) univ (2 * Real.pi) ((world c om).story 1) := sheet_motion (w_good h0 h1) law_smooth (allows h0 h1 univ)

/-- EVERY PROPERTY CLAIMED -/
theorem held : Held c om (law c om) (heap (M0 c om) (m0 c om) (Ms c om) (ms c om)) ((world c om).story 1) (run 1) where
  law := ⟨rfl, rfl⟩
  stuff := heap_stuff (hp h0 h1)
  motion := motion h0 h1
  rests := sheet_rests _ _
  acts := acts h0 h1
  body := ⟨rfl, rfl, fun x => ⟨M0_pos h0 h1 (x 0), m0_pos h0 h1 (x 0)⟩⟩
  pulls e h := by rw [d_N h0 h1]; exact mul_ne_zero two_ne_zero (mul_ne_zero (Ln_pos h0).ne' (w0_ne h0 h1 ((q_iff h0 h1 _).2 ((acts h0 h1 e).1 h))))
  holds e := by
    rw [d_N h0 h1, d_Y h0 h1]; show M0 c om (e 1) * _ + m0 c om (e 1) * _ = 0
    linear_combination (2 * Ln c om) * rest_eq (c := c) h0 h1 (e 1)
  even e e' := by
    have t : ∀ x, 2 * (Ln c om * NN om x) * (-(r0 c + Y0 c om) / NN om x) = -(2 * Ln c om * (r0 c + Y0 c om)) := fun x => by have := (NN_pos h0 x).ne'; field_simp
    show 2 * (Ln c om * NN om (e 1)) * (-(r0 c + Y0 c om) / NN om (e 1)) = 2 * (Ln c om * NN om (e' 1)) * (-(r0 c + Y0 c om) / NN om (e' 1)); rw [t, t]
  ways := ⟨1, one_pos, by show (1 : ℝ) • _ = (1 : ℕ) • _; rw [one_smul, one_smul], rfl, by show (1 : ℝ) • _ = (1 : ℕ) • _; rw [one_smul, one_smul], rfl⟩
  streams j x := by
    show Ms c om (x 0) ≤ om * M0 c om (x 0) ∧ ms c om (x 0) ≤ om * m0 c om (x 0) ∧ (4 * cos (x 0) ^ 2 < 1 → 0 < Ms c om (x 0)) ∧ (1 ≤ 4 * cos (x 0) ^ 2 → Ms c om (x 0) = 0 ∧ ms c om (x 0) = 0)
    have U := UU_pos (c := c) h0; have r := (r0_bd c).1; have a := Ms_bd (c := c) h0 h1 (x 0); have b := ms_bd (c := c) h0 h1 (x 0)
    refine ⟨?_, ?_, fun h => a.2.2.1 ((q_iff h0 h1 _).2 h), fun h => a.2.2.2 (le_antisymm (not_lt.1 fun q => absurd ((q_iff h0 h1 _).1 q) (not_lt.2 h)) (qq_nn _))⟩
    · refine a.2.1.trans (le_trans ?_ (mul_le_mul_of_nonneg_left (M0_ge h0 h1 (x 0)) h0.le))
      have := mul_pos U h0; nlinarith
    · refine b.2.trans (le_trans ?_ (mul_le_mul_of_nonneg_left (m0_ge h0 h1 (x 0)) h0.le))
      have := div_pos (mul_pos U h0) r
      rw [show UU c om * (40 * om ^ 2 / r0 c) = UU c om * om / r0 c * (40 * om) by ring, show om * (UU c om * (7 / 10 / r0 c)) = UU c om * om / r0 c * (7 / 10) by ring]
      exact mul_le_mul_of_nonneg_left (by linarith) this.le
  depth := ⟨2 * Ln c om, mul_pos two_pos (Ln_pos h0), fun e => by
    have n := NN_bd h0 (e 1); have L := Ln_pos (c := c) h0
    show 2 * Ln c om ≤ 2 * (Ln c om * NN om (e 1)) ∧ 2 * (Ln c om * NN om (e 1)) ≤ (1 + om) * (2 * Ln c om)
    constructor <;> nlinarith [n.1, n.2]⟩
  deep := ⟨0, Real.pi • (Pi.single 1 1 : Event), by
    show (1 + om / 3) * (2 * (Ln c om * NN om ((0 : Event) 1))) ≤ 2 * (Ln c om * NN om ((Real.pi • (Pi.single 1 1 : Event)) 1))
    have L := Ln_pos (c := c) h0
    rw [show (0 : Event) 1 = 0 from rfl, show (Real.pi • (Pi.single 1 1 : Event)) 1 = Real.pi by simp, (N_ends h0 h1).1, (N_ends h0 h1).2]
    nlinarith⟩
  reads e := ⟨thr_m1 h0 h1, mu_num isOpen_univ (by have := Real.pi_pos; linarith) (heap_stuff (hp h0 h1)) (motion h0 h1) (mem_univ _) rfl⟩
  below := div_neg_of_neg_of_pos (by norm_num) (pow_pos (Ln_pos h0) 2)
  steep e := by
    show (law c om).thr (m1 c om) / om ^ 2 ≤ m1 c om * deriv (law c om).thr (m1 c om)
    have t := (eqs (c := c) h0 h1).thr.deriv
    rw [show deriv (law c om).thr (m1 c om) = tau c om from t, thr_m1 h0 h1]; exact steep h0 h1
end
end LCC21.World
namespace LCC21
/-- W1 HOLDS -/
theorem w1 : W1 := fun _ _ h0 h1 => ⟨_, _, _, _, World.held h0 h1⟩
end LCC21
#print axioms LCC21.w1
