import LCC23_World
import LCC22_Targets
/-! THE TARGETS: W1 and W2 proved, F1 and F2 proved false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC23
open LCC1 LCC3 LCC21 LCC22
open LCC2 hiding far
open LCC13 hiding far
theorem w1_holds : W1 := fun w mu0 c1 c3 h0 ht d1 ed c0 h1 h2 h3 => by
  have n : Nums w.c.eps (w.thr mu0) := ⟨w.c.he, w.pos mu0, d1, ed⟩
  obtain ⟨Zc, Zh, t2, h⟩ := parts_ex n c0 h1 h2 h3
  obtain ⟨τ, H⟩ := fit_ex n h h0 ht
  exact ⟨_, _, _, _, _, _, _, galaxy n h H⟩
/-! ### the record's own kind of rule for the threshold -/
lemma lawn_thr (c : Par) {p q mu0 : ℝ} (hm : p + q * mu0 = (741 / 10000) ^ 2) : (lawn c p q).thr mu0 = 741 / 10000 := by
  have m0 : 0 < p + q * mu0 := by rw [hm]; positivity
  show (if 0 < p + q * mu0 then √(p + q * mu0) else 1) = _
  rw [ite_eq_left m0, hm]; exact Real.sqrt_sq (by norm_num)
lemma lawn_cd (c : Par) {p q mu0 : ℝ} (hm : p + q * mu0 = (741 / 10000) ^ 2) : ContDiffAt ℝ 1 (lawn c p q).thr mu0 := by
  have m0 : 0 < p + q * mu0 := by rw [hm]; positivity
  have a : ContDiffAt ℝ 1 (fun x => √(p + q * x)) mu0 := ContDiffAt.sqrt (by fun_prop) m0.ne'
  refine a.congr_of_eventuallyEq ?_
  have o : ∀ᶠ x in 𝓝 mu0, 0 < p + q * x := (by fun_prop : Continuous fun x => p + q * x).continuousAt.eventually_const_lt m0
  filter_upwards [o] with x hx
  exact ite_eq_left hx
/-- circling bodies at any two places of the halo have speeds within three tenths of each other -/
lemma speeds {w : Law} {mu0 c1 c3 : ℝ} {b : Body} {R1 R2 R3 R4 Mc mass : ℝ} (L : Galaxy w mu0 c1 c3 b R1 R2 R3 R4 Mc mass) {r s : ℝ} (h1 : R2 ≤ r) (h2 : r ≤ R3) (h3 : R2 ≤ s) (h4 : s ≤ R3) : circ b r ≤ 13 / 10 * circ b s := by
  have a := (L.flat r h1 h2).2; have c := (L.flat s h3 h4).1; have g := L.start.2 r h1 h2
  have a0 := w.c.ha
  have m : 0 ≤ w.c.G * Mc := nonneg_of_mul_nonneg_right ((by positivity : 0 ≤ 7 / 10 * c1 ^ 2).trans L.much.1) a0
  have k := mul_le_mul_of_nonneg_left g m
  have P0 : 0 ≤ w.c.G * Mc * w.c.a0 := mul_nonneg m a0.le
  have e1 : w.c.G * Mc * (w.c.a0 + b.pull r) = w.c.G * Mc * w.c.a0 + w.c.G * Mc * b.pull r := by ring
  have e2 : w.c.G * Mc * (11 / 10 * w.c.a0) = 11 / 10 * (w.c.G * Mc * w.c.a0) := by ring
  refine (pow_le_pow_iff_left₀ (Real.sqrt_nonneg _) (mul_nonneg (by norm_num) (Real.sqrt_nonneg _)) four_ne_zero).1 ?_
  show circ b r ^ 4 ≤ (13 / 10 * circ b s) ^ 4
  rw [mul_pow]; rw [e1] at a; rw [e2] at k
  linarith
theorem w2_holds : W2 := fun c p q mu0 c1 c3 he _ _ _ hm c0 h1 h2 h3 => by
  have t0 := lawn_thr c hm
  have hc : (lawn c p q).c.eps = 3 / 1000 := he
  obtain ⟨b, R1, R2, R3, R4, Mc, mass, L⟩ := w1_holds (lawn c p q) mu0 c1 c3 rfl (lawn_cd c hm) (by rw [t0]; norm_num) (by rw [hc, t0]; norm_num) c0 (by linarith) (by rw [t0]; linarith) (by rw [t0]; linarith)
  refine ⟨lawn c p q, b, R1, R2, R3, R4, Mc, mass, rfl, rfl, fun x _ hx => ?_, t0, L, fun r s a1 a2 a3 a4 => speeds L a1 a2 a3 a4⟩
  show (if 0 < p + q * x then √(p + q * x) else 1) ^ 2 = _
  rw [ite_eq_left hx]; exact Real.sq_sqrt hx.le
theorem f1_false : ¬ F1 := fun h => by
  obtain ⟨w, b, R1, R2, R3, R4, Mc, mass, -, -, -, t0, L, -⟩ := w2_holds ⟨1, 1, 1, 3 / 1000, one_pos, one_pos, one_pos, by norm_num⟩ ((741 / 10000) ^ 2) 0 0 (1 / 100000) (2 / 100000)
    rfl (by positivity) le_rfl le_rfl (by ring) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  have t1 : w.thr b.mu = 741 / 10000 := by rw [L.reads]; exact t0
  have q := h w b (by rw [t1]; norm_num) L.allowed R1 L.edges.1
  have s := L.strong.2 R1 L.edges.1 le_rfl
  have a0 := w.c.ha
  rw [t1, le_div_iff₀ (by norm_num)] at q
  linarith
/-! ### the law of galaxies leaves a trace -/
lemma sg_D (e L : ℝ) {Z : ℝ} (h : 0 ≤ Z) : HasDerivAt (sg e L) (sl e L Z) Z := ((hasDerivAt_id Z).div_const L).fun_sub ((Op_D e h).const_mul L)
section
variable {d e c1 c3 : ℝ} {Zc Zh : ℝ → ℝ} {t2 : ℝ} (n : Nums e d)
include n
/-- the store grows at least as fast as the push at its lower end -/
lemma st_ge {x0 x : ℝ} (h0 : 0 ≤ x0) (h : x0 ≤ x) : (x - x0) * push d e x0 ≤ st d e x := by
  have a := intervalIntegral.integral_add_adjacent_intervals (μ := volume) ((pushc n).intervalIntegrable 0 x0) ((pushc n).intervalIntegrable x0 x)
  have b : ∫ _ in x0..x, push d e x0 ≤ ∫ s in x0..x, push d e s := intervalIntegral.integral_mono_on h (Continuous.intervalIntegrable (μ := volume) (show Continuous fun _ : ℝ => push d e x0 from continuous_const) x0 x) ((pushc n).intervalIntegrable _ _) fun s hs => push_mono n hs.1
  rw [intervalIntegral.integral_const, smul_eq_mul] at b
  have c := st_nn n h0
  unfold st at *; linarith
variable (h : Parts d e c1 c3 Zc Zh t2)
include h
/-- where the halo starts, the stress along the radius is below the stress across it, by the store of the push -/
lemma J_neg : Jz d e 1 (Zh t2) < 0 := by
  obtain ⟨-, m2, m3, m4⟩ := meet n h.E h.c12 h.t25 h.meets
  rw [← h.Zh2] at m2 m3 m4
  have t0 := t20 h; have tq := pow_pos t0 2; have c0 := h.E.c0; have c8 := h.E.c8; have o1 := (O_bd n h.E).1; have t5 := h.t25
  have O4 : 479 / 1000 ≤ Op e (Zh t2) := by
    rw [← m3, le_div_iff₀ tq]
    have : t2 ^ 2 ≤ (5 / 4 * c1) ^ 2 := pow_le_pow_left₀ t0.le t5 2
    have := mul_le_mul_of_nonneg_left o1 (pow_pos c0 2).le
    nlinarith
  have eq : c1 ^ 2 * Op e (Zc c1) = t2 ^ 2 * Op e (Zh t2) := by rw [← m3]; field_simp
  rw [eq] at m4
  have w1 : 2 * Op e (Zh t2) - Zh t2 ≤ 2 * t2 := by
    refine le_of_mul_le_mul_left ?_ tq
    have := (abs_le.1 m4).1; linarith
  have e1 := e_small n
  have p : 1 / 2 ≤ push d e (2 / 5) := by
    have a : push d e (Op e (1 / 2)) = 1 / 2 := push_law n (by norm_num) (by linarith [n.d1])
    have b : Op e (1 / 2) ≤ 2 / 5 := by unfold Op; norm_num; linarith
    exact a.symm.le.trans (push_mono n b)
  have W := st_ge n (x0 := 2 / 5) (x := Op e (Zh t2)) (by norm_num) (by linarith)
  have W2 : 79 / 1000 * (1 / 2) ≤ Wz d e (Zh t2) := (mul_le_mul (by linarith) p (by norm_num) (by linarith)).trans W
  have Z0 := (Fh2 h).Z0
  have z := mul_le_mul_of_nonneg_left w1 Z0.le
  have z2 : Zh t2 * (2 * t2) ≤ 107 / 100 * (2 * t2) := mul_le_mul_of_nonneg_right m2 (by linarith)
  unfold Jz; rw [div_one]
  have : 2 * Zh t2 * Op e (Zh t2) - 2 * Wz d e (Zh t2) - Zh t2 ^ 2 = Zh t2 * (2 * Op e (Zh t2) - Zh t2) - 2 * Wz d e (Zh t2) := by ring
  rw [this]; linarith
/-- somewhere in the halo the law of galaxies is not met exactly -/
theorem not_exact : ∃ t ∈ Ioo t2 c3, t ^ 2 * sg e 1 (Zh t) ≠ Pa e c1 Zc := by
  by_contra q
  have q : ∀ t ∈ Ioo t2 c3, t ^ 2 * sg e 1 (Zh t) = Pa e c1 Zc := fun t ht => by by_contra b; exact q ⟨t, ht, b⟩
  have J0 : ∀ t ∈ Ioo t2 c3, Jz d e 1 (Zh t) = 0 := fun t ht => by
    obtain ⟨z', D, e1⟩ := h.Dh t ht
    have t0 := (t20 h).trans ht.1
    have f := h.Fh t; rw [kept_id ⟨ht.1.le, ht.2.le⟩] at f
    have d1 := ((hasDerivAt_id t).fun_pow 2).fun_mul (HasDerivAt.comp (h₂ := sg e 1) t (sg_D e 1 f.Z0.le) D)
    have d2 : HasDerivAt (fun t => id t ^ 2 * (sg e 1 ∘ Zh) t) 0 t := (hasDerivAt_const t (Pa e c1 Zc)).congr_of_eventuallyEq (by filter_upwards [Ioo_mem_nhds ht.1 ht.2] with v hv using q v hv)
    have u := d1.unique d2
    rw [e1] at u
    have s0 : Sz d e 1 t (Zh t) ≠ 0 := by have := (S_bd n f).1; intro z; rw [z] at this; norm_num at this
    simp only [id_eq, Function.comp_apply] at u
    generalize Jz d e 1 (Zh t) = J at *; generalize Sz d e 1 t (Zh t) = S at *; generalize sg e 1 (Zh t) = g at *
    have v : t ^ 2 * (J / S) = 0 := by
      have := t0.ne'
      rw [← u]; push_cast; field_simp; ring
    exact (div_eq_zero_iff.1 ((mul_eq_zero.1 v).resolve_left (pow_pos t0 2).ne')).resolve_right s0
  have cO := Oz_c h.cZh h.Fh
  have c : Continuous fun t => Jz d e 1 (Zh t) := ((((continuous_const.mul h.cZh).mul cO).sub (continuous_const.mul ((st_c n).comp cO))).sub ((h.cZh.div_const 1).pow 2))
  have o : ∀ᶠ t in 𝓝[>] t2, Jz d e 1 (Zh t) < 0 := nhdsWithin_le_nhds (c.continuousAt.eventually_lt_const (J_neg n h))
  obtain ⟨t, a, b⟩ := (o.and (Ioo_mem_nhdsGT h.t23)).exists
  exact absurd (J0 t b) a.ne
end
theorem f2_false : ¬ F2 := fun h => by
  obtain ⟨c, hc⟩ : ∃ c : Par, c.eps = 3 / 1000 := ⟨⟨1, 1, 1, 3 / 1000, one_pos, one_pos, one_pos, by norm_num⟩, rfl⟩
  have m0 : (741 / 10000 : ℝ) ^ 2 + 0 * 0 = (741 / 10000) ^ 2 := by ring
  have t0 := lawn_thr c m0; have ht := lawn_cd c m0
  have ec : (lawn c ((741 / 10000) ^ 2) 0).c.eps = 3 / 1000 := hc
  have l0 : (lawn c ((741 / 10000) ^ 2) 0).Lam = 0 := rfl
  generalize lawn c ((741 / 10000) ^ 2) 0 = w at t0 ht ec l0
  have n : Nums w.c.eps (w.thr 0) := ⟨w.c.he, w.pos 0, by rw [t0]; norm_num, by rw [t0, ec]; norm_num⟩
  obtain ⟨Zc, Zh, t2, P⟩ := parts_ex n (c1 := 1 / 100000) (c3 := 2 / 100000) (by norm_num) (by norm_num) (by rw [t0]; norm_num) (by rw [t0]; norm_num)
  obtain ⟨τ, H⟩ := fit_ex n P l0 ht
  obtain ⟨t, ht2, ne⟩ := not_exact n P
  have h2 := (ge_R H (t := t2) (r := Dat.R (wd4 (w.thr 0) w.c.eps (1 / 100000) (2 / 100000) Zc Zh t2 w.c.a0 τ) t)).2 (by rw [at_R H]; exact ht2.1.le)
  have h3 := (le_R H (t := 2 / 100000) (r := Dat.R (wd4 (w.thr 0) w.c.eps (1 / 100000) (2 / 100000) Zc Zh t2 w.c.a0 τ) t)).2 (by rw [at_R H]; exact ht2.2.le)
  have q := h _ _ _ _ _ _ _ _ _ _ _ (galaxy n P H) _ h2 h3
  have e := law_e n P H h2 h3
  rw [at_R H, sub_eq_zero.2 q] at e
  have s := (mul_eq_zero.1 e.symm).resolve_left w.c.ha.ne'
  have tp := ((t20 P).trans ht2.1).ne'
  refine ne ?_
  rw [sub_eq_zero.1 s]; field_simp
end LCC23
