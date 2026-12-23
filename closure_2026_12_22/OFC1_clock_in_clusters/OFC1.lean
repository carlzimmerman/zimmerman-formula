import Mathlib
/-! # OFC1: a standing clock as the cold halo of a cluster. What is proved (T1 to T4 of `PROOF.md`)
`psi r` is the depth of the potential below the halo's edge, `-dpsi r` the pull, `m r` the integral of `psi t^2` from 0 to `r`,
`mu^2 m r / G` the cold mass of a clock with a quadratic pressure, `R` the radius out to which that clock is the halo.
1. `edge`: if the pull is at least `mu^2 m / r^2` (the law never weakens gravity, ordinary matter is not negative), then `mu R <= pi`.
2. `core`: if `psi` falls outward, `m r <= psi 0 r^3 / 3`. `falls_outward`: the hypotheses of `edge` already make `psi` fall outward.
3. `squeeze`: `3 G Mc(r1) r2^2 <= pi^2 psi(0) r1^3` for any two radii inside the halo; no `mu` is left.
4. `law_strengthens`, `law_strengthens_theta`: form B's law, and the family with `0 <= th <= 1`, never weaken gravity.
   `law_gives_pull`: with form B's law and ordinary mass `>= 0` the hypothesis of `edge` on the pull holds.
5. `one_function`: if the cold density is one rising function of the clock's rate, `g / |d ln rho / dr|` is the same wherever the density is the same.
6. `deeper_holds_more`: only the statement of T4: a density that does not fall with depth at fixed pull is not smaller in the deeper body.
7. `sharp`: for every `mu > 0`, `psi = sinc (mu r)` meets every hypothesis of `edge` with `mu R = pi`: not empty, and `pi` cannot be lowered.
8. `edge_three_false`, `edge_no_pull_false`, `law_reversed_false`: the altered statements of `OFC1_TWINS_FALSE.lean` are false, not only unproved.
Not proved: that a real cluster meets the hypotheses, anything about data, anything about a clock whose pressure also depends on the pull. -/
open Real Set Filter Topology
namespace OFC1

/-- `x cos x <= sin x` on `[0, pi]` -/
theorem A_nonneg {x : ℝ} (h0 : 0 ≤ x) (h1 : x ≤ π) : 0 ≤ sin x - x * cos x := by
  have hd : ∀ y : ℝ, HasDerivAt (fun y => sin y - y * cos y) (y * sin y) y := fun y =>
    ((hasDerivAt_sin y).sub ((hasDerivAt_id y).mul (hasDerivAt_cos y))).congr_deriv (by simp only [id]; ring)
  have hm : MonotoneOn (fun y => sin y - y * cos y) (Icc 0 π) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc 0 π) (by fun_prop) (fun y _ => (hd y).differentiableAt.differentiableWithinAt) fun y hy => ?_
    rw [interior_Icc] at hy; rw [(hd y).deriv]
    exact mul_nonneg hy.1.le (sin_pos_of_pos_of_lt_pi hy.1 hy.2).le
  simpa using hm (left_mem_Icc.2 pi_pos.le) ⟨h0, h1⟩ h0

/-- mean value: `m r / r = psi c * c^2` for some `c` below `r` -/
theorem mass_slope {R : ℝ} {psi m : ℝ → ℝ} (hm : ContinuousOn m (Icc 0 R))
    (dm : ∀ r ∈ Ioo 0 R, HasDerivAt m (psi r * r ^ 2) r) (m0 : m 0 = 0) {r : ℝ} (hr : 0 < r) (hrR : r ≤ R) :
    ∃ c ∈ Ioo 0 r, m r / r = psi c * c ^ 2 := by
  obtain ⟨c, hc, e⟩ := exists_hasDerivAt_eq_slope m (fun r => psi r * r ^ 2) hr
    (hm.mono (Icc_subset_Icc_right hrR)) (fun x hx => dm x ⟨hx.1, hx.2.trans_le hrR⟩)
  exact ⟨c, hc, by rw [e, m0, sub_zero, sub_zero]⟩

/-- T1: a standing clock's halo ends at `pi / mu` or before -/
theorem edge {mu R : ℝ} {psi dpsi m : ℝ → ℝ} (hmu : 0 < mu) (hR : 0 < R)
    (cpsi : ContinuousOn psi (Icc 0 R)) (cm : ContinuousOn m (Icc 0 R))
    (dψ : ∀ r ∈ Ioo 0 R, HasDerivAt psi (dpsi r) r)
    (dm : ∀ r ∈ Ioo 0 R, HasDerivAt m (psi r * r ^ 2) r)
    (pull : ∀ r ∈ Ioo 0 R, dpsi r ≤ -(mu ^ 2 * m r / r ^ 2))
    (pos : ∀ r ∈ Ioo 0 R, 0 < psi r) (m0 : m 0 = 0) (hend : 0 ≤ psi R) : mu * R ≤ π := by
  by_contra hcon
  have hlt : π < mu * R := not_le.1 hcon
  obtain ⟨k, hk⟩ : ∃ k, k = π / R := ⟨_, rfl⟩
  have hk0 : 0 < k := by rw [hk]; exact div_pos pi_pos hR
  have hkR : k * R = π := by rw [hk]; field_simp
  have hkmu : k < mu := by rw [hk, div_lt_iff₀ hR]; exact hlt
  obtain ⟨B, hB⟩ := isCompact_Icc.exists_bound_of_continuousOn cpsi
  have cq : ContinuousOn (fun r => m r / r) (Icc 0 R) := by
    intro r hr
    rcases hr.1.eq_or_lt with h | h
    · subst h
      have hb : ∀ r ∈ Icc 0 R, ‖m r / r‖ ≤ B * r ^ 2 := by
        intro r hr
        have hB0 : 0 ≤ B := (norm_nonneg _).trans (hB r hr)
        rcases hr.1.eq_or_lt with h | h
        · subst h; simp
        · obtain ⟨c, hc, e⟩ := mass_slope cm dm m0 h hr.2
          have h1 := hB c ⟨hc.1.le, hc.2.le.trans hr.2⟩
          rw [e, norm_mul, norm_of_nonneg (sq_nonneg c)]
          exact mul_le_mul h1 (pow_le_pow_left₀ hc.1.le hc.2.le 2) (sq_nonneg c) hB0
      have hl : Tendsto (fun r : ℝ => B * r ^ 2) (𝓝[Icc 0 R] 0) (𝓝 0) := by
        have : Continuous fun r : ℝ => B * r ^ 2 := by fun_prop
        simpa using (this.tendsto 0).mono_left nhdsWithin_le_nhds
      have := squeeze_zero_norm' (eventually_mem_nhdsWithin.mono hb) hl
      simpa [ContinuousWithinAt] using this
    · exact (cm r hr).div continuousWithinAt_id h.ne'
  have cH : ContinuousOn (fun r => psi r * (sin (k * r) - k * r * cos (k * r)) - mu ^ 2 * (m r / r) * sin (k * r)) (Icc 0 R) :=
    (cpsi.mul (by fun_prop)).sub ((continuousOn_const.mul cq).mul (by fun_prop))
  have anti : StrictAntiOn (fun r => psi r * (sin (k * r) - k * r * cos (k * r)) - mu ^ 2 * (m r / r) * sin (k * r)) (Icc 0 R) := by
    refine strictAntiOn_of_deriv_neg (convex_Icc 0 R) cH fun r hr => ?_
    rw [interior_Icc] at hr
    have r0 : r ≠ 0 := hr.1.ne'
    have hkr0 : 0 < k * r := mul_pos hk0 hr.1
    have hkr1 : k * r < π := by rw [← hkR]; exact mul_lt_mul_of_pos_left hr.2 hk0
    have dk : HasDerivAt (fun r => k * r) k r := by simpa using (hasDerivAt_id r).const_mul k
    have hA : HasDerivAt (fun r => sin (k * r) - k * r * cos (k * r)) (k ^ 2 * r * sin (k * r)) r :=
      (dk.sin.sub (dk.mul dk.cos)).congr_deriv (by ring)
    have hq : HasDerivAt (fun r => m r / r) (psi r * r - m r / r ^ 2) r :=
      ((dm r hr).div (hasDerivAt_id r) r0).congr_deriv (by simp only [id]; field_simp)
    have hH := ((dψ r hr).mul hA).sub ((hq.const_mul (mu ^ 2)).mul dk.sin)
    have e : deriv (fun r => psi r * (sin (k * r) - k * r * cos (k * r)) - mu ^ 2 * (m r / r) * sin (k * r)) r
        = (dpsi r + mu ^ 2 * m r / r ^ 2) * (sin (k * r) - k * r * cos (k * r)) + (k ^ 2 - mu ^ 2) * (psi r * r * sin (k * r)) := by
      refine hH.deriv.trans ?_
      field_simp; ring
    rw [e]
    have p1 : (dpsi r + mu ^ 2 * m r / r ^ 2) * (sin (k * r) - k * r * cos (k * r)) ≤ 0 :=
      mul_nonpos_of_nonpos_of_nonneg (by linarith [pull r hr]) (A_nonneg hkr0.le hkr1.le)
    have p2 : (k ^ 2 - mu ^ 2) * (psi r * r * sin (k * r)) < 0 :=
      mul_neg_of_neg_of_pos (by nlinarith) (mul_pos (mul_pos (pos r hr) hr.1) (sin_pos_of_pos_of_lt_pi hkr0 hkr1))
    linarith
  have h := anti (left_mem_Icc.2 hR.le) (right_mem_Icc.2 hR.le) hR
  simp only [hkR, mul_zero, sin_zero, sin_pi, cos_pi, zero_mul, sub_zero] at h
  nlinarith [mul_nonneg hend pi_pos.le]

/-- T2: the core cannot hold more than a ball of the central density -/
theorem core {R : ℝ} {psi m : ℝ → ℝ} (cm : ContinuousOn m (Icc 0 R))
    (dm : ∀ r ∈ Ioo 0 R, HasDerivAt m (psi r * r ^ 2) r) (m0 : m 0 = 0) (anti : AntitoneOn psi (Icc 0 R)) :
    ∀ r ∈ Icc 0 R, m r ≤ psi 0 * r ^ 3 / 3 := by
  intro r hr
  have hR : 0 ≤ R := hr.1.trans hr.2
  have hd : ∀ x ∈ Ioo 0 R, HasDerivAt (fun x => psi 0 * x ^ 3 / 3 - m x) ((psi 0 - psi x) * x ^ 2) x := fun x hx =>
    ((((hasDerivAt_pow 3 x).const_mul (psi 0)).div_const 3).sub (dm x hx)).congr_deriv (by norm_num; ring)
  have hm : MonotoneOn (fun x => psi 0 * x ^ 3 / 3 - m x) (Icc 0 R) := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc 0 R) (ContinuousOn.sub (by fun_prop) cm) (fun x hx => ?_) fun x hx => ?_
    all_goals rw [interior_Icc] at hx
    · exact (hd x hx).differentiableAt.differentiableWithinAt
    · rw [(hd x hx).deriv]
      exact mul_nonneg (sub_nonneg.2 (anti (left_mem_Icc.2 hR) (Ioo_subset_Icc_self hx) hx.1.le)) (sq_nonneg x)
  have := hm (left_mem_Icc.2 hR) hr hr.1
  simp only [m0] at this; norm_num at this; linarith

/-- the hypotheses of `edge` already make the depth fall outward -/
theorem falls_outward {mu R : ℝ} {psi dpsi m : ℝ → ℝ}
    (cpsi : ContinuousOn psi (Icc 0 R)) (cm : ContinuousOn m (Icc 0 R))
    (dψ : ∀ r ∈ Ioo 0 R, HasDerivAt psi (dpsi r) r)
    (dm : ∀ r ∈ Ioo 0 R, HasDerivAt m (psi r * r ^ 2) r)
    (pull : ∀ r ∈ Ioo 0 R, dpsi r ≤ -(mu ^ 2 * m r / r ^ 2))
    (pos : ∀ r ∈ Ioo 0 R, 0 < psi r) (m0 : m 0 = 0) : AntitoneOn psi (Icc 0 R) := by
  refine antitoneOn_of_deriv_nonpos (convex_Icc 0 R) cpsi (fun x hx => ?_) fun x hx => ?_
  all_goals rw [interior_Icc] at hx
  · exact (dψ x hx).differentiableAt.differentiableWithinAt
  · rw [(dψ x hx).deriv]
    obtain ⟨c, hc, e⟩ := mass_slope cm dm m0 hx.1 hx.2.le
    have h1 : 0 ≤ m x / x := by rw [e]; exact mul_nonneg (pos c ⟨hc.1, hc.2.trans hx.2⟩).le (sq_nonneg c)
    have h2 : 0 ≤ m x := by have := mul_nonneg h1 hx.1.le; rwa [div_mul_cancel₀ _ hx.1.ne'] at this
    have h3 : 0 ≤ mu ^ 2 * m x / x ^ 2 := by positivity
    linarith [pull x hx]

/-- T1 and T2 together: `mu` drops out -/
theorem squeeze {mu R G r1 r2 : ℝ} {psi dpsi m Mc : ℝ → ℝ} (hmu : 0 < mu) (hR : 0 < R)
    (cpsi : ContinuousOn psi (Icc 0 R)) (cm : ContinuousOn m (Icc 0 R))
    (dψ : ∀ r ∈ Ioo 0 R, HasDerivAt psi (dpsi r) r)
    (dm : ∀ r ∈ Ioo 0 R, HasDerivAt m (psi r * r ^ 2) r)
    (pull : ∀ r ∈ Ioo 0 R, dpsi r ≤ -(mu ^ 2 * m r / r ^ 2))
    (pos : ∀ r ∈ Ioo 0 R, 0 < psi r) (m0 : m 0 = 0) (hend : 0 ≤ psi R) (anti : AntitoneOn psi (Icc 0 R))
    (hG : 0 < G) (hMc : ∀ r, Mc r = mu ^ 2 * m r / G)
    (h1 : 0 < r1) (h1R : r1 ≤ R) (h2 : 0 < r2) (h2R : r2 ≤ R) :
    3 * G * Mc r1 * r2 ^ 2 ≤ π ^ 2 * psi 0 * r1 ^ 3 := by
  have hE := edge hmu hR cpsi cm dψ dm pull pos m0 hend
  have hC := core cm dm m0 anti r1 ⟨h1.le, h1R⟩
  have p0 : 0 ≤ psi 0 := hend.trans (anti (left_mem_Icc.2 hR.le) (right_mem_Icc.2 hR.le) hR.le)
  have hs : (mu * r2) ^ 2 ≤ π ^ 2 :=
    pow_le_pow_left₀ (by positivity) ((mul_le_mul_of_nonneg_left h2R hmu.le).trans hE) 2
  calc 3 * G * Mc r1 * r2 ^ 2 = 3 * (mu * r2) ^ 2 * m r1 := by rw [hMc]; field_simp
    _ ≤ 3 * (mu * r2) ^ 2 * (psi 0 * r1 ^ 3 / 3) := mul_le_mul_of_nonneg_left hC (by positivity)
    _ = (mu * r2) ^ 2 * (psi 0 * r1 ^ 3) := by ring
    _ ≤ π ^ 2 * (psi 0 * r1 ^ 3) := mul_le_mul_of_nonneg_right hs (by positivity)
    _ = π ^ 2 * psi 0 * r1 ^ 3 := by ring

/-- form B's law never weakens gravity -/
theorem law_strengthens {g a0 gN : ℝ} (hg : 0 < g) (ha : 0 < a0) (law : g ^ 2 / (a0 + g) = gN) : gN ≤ g := by
  rw [← law, div_le_iff₀ (by positivity)]; nlinarith [mul_pos hg ha]

/-- nor does the family with `0 <= th <= 1` -/
theorem law_strengthens_theta {g a0 th gN : ℝ} (hg : 0 < g) (ha : 0 < a0) (_h0 : 0 ≤ th) (h1 : th ≤ 1)
    (law : g * (g + th * a0) / (a0 + g) = gN) : gN ≤ g := by
  rw [← law, div_le_iff₀ (by positivity)]
  nlinarith [mul_nonneg (mul_pos hg ha).le (sub_nonneg.2 h1)]

/-- how the law and ordinary mass `Mo >= 0` give the hypothesis of `edge` on the pull -/
theorem law_gives_pull {g a0 G Mc Mo mu mr r dp : ℝ} (hg : 0 < g) (ha : 0 < a0) (hG : 0 < G) (hr : 0 < r) (hMo : 0 ≤ Mo)
    (hMc : Mc = mu ^ 2 * mr / G) (hdp : dp = -g) (law : g ^ 2 / (a0 + g) = G * (Mc + Mo) / r ^ 2) :
    dp ≤ -(mu ^ 2 * mr / r ^ 2) := by
  have h := law_strengthens hg ha law
  have e : G * (Mc + Mo) / r ^ 2 = mu ^ 2 * mr / r ^ 2 + G * Mo / r ^ 2 := by rw [hMc]; field_simp
  have : 0 ≤ G * Mo / r ^ 2 := by positivity
  rw [hdp]; linarith

/-- T3: one rising function of the clock's rate means one value of `g / |d ln rho / dr|` at one density, whatever the body.
`drho1`, `drho2` are the slopes of the two densities; `c1`, `c2` are free. -/
theorem one_function {f f' psi1 psi2 rho1 rho2 : ℝ → ℝ} {c1 c2 r1 r2 g1 g2 drho1 drho2 : ℝ}
    (hf : StrictMono f) (df : ∀ x, HasDerivAt f (f' x) x)
    (e1 : ∀ r, rho1 r = f (psi1 r + c1)) (e2 : ∀ r, rho2 r = f (psi2 r + c2))
    (d1 : HasDerivAt psi1 (-g1) r1) (d2 : HasDerivAt psi2 (-g2) r2) (hg1 : 0 < g1) (hg2 : 0 < g2)
    (hf' : 0 < f' (psi1 r1 + c1)) (s1 : HasDerivAt rho1 drho1 r1) (s2 : HasDerivAt rho2 drho2 r2)
    (same : rho1 r1 = rho2 r2) :
    g1 / (-drho1 / rho1 r1) = g2 / (-drho2 / rho2 r2) := by
  have hx : psi1 r1 + c1 = psi2 r2 + c2 := hf.injective (by rw [← e1, ← e2, same])
  have t1 : drho1 = f' (psi1 r1 + c1) * -g1 := by
    rw [funext e1] at s1; exact s1.unique ((df _).comp r1 (d1.add_const c1))
  have t2 : drho2 = f' (psi1 r1 + c1) * -g2 := by
    rw [funext e2] at s2; rw [hx]; exact s2.unique ((df _).comp r2 (d2.add_const c2))
  have n1 := hg1.ne'; have n2 := hg2.ne'; have n3 := hf'.ne'
  rw [t1, t2, same, div_div_eq_mul_div, div_div_eq_mul_div]
  field_simp

/-- T4, the statement only: `N psi g` not falling in `psi` at fixed pull is the hypothesis -/
theorem deeper_holds_more {N : ℝ → ℝ → ℝ} (hN : ∀ g, Monotone fun p => N p g) {p1 p2 g1 g2 : ℝ}
    (hp : p1 ≤ p2) (hg : g1 = g2) : N p1 g1 ≤ N p2 g2 := by subst hg; exact hN g1 hp

/-- `sinc (mu r)` meets every hypothesis of `edge` with `mu R = pi`; its pull is exactly `mu^2 m / r^2` -/
theorem sharp {mu : ℝ} (hmu : 0 < mu) : ∃ (R : ℝ) (psi dpsi m : ℝ → ℝ), 0 < R ∧ mu * R = π ∧
    ContinuousOn psi (Icc 0 R) ∧ ContinuousOn m (Icc 0 R) ∧
    (∀ r ∈ Ioo 0 R, HasDerivAt psi (dpsi r) r) ∧ (∀ r ∈ Ioo 0 R, HasDerivAt m (psi r * r ^ 2) r) ∧
    (∀ r ∈ Ioo 0 R, dpsi r ≤ -(mu ^ 2 * m r / r ^ 2)) ∧ (∀ r ∈ Ioo 0 R, 0 < psi r) ∧ m 0 = 0 ∧ 0 ≤ psi R := by
  have hn := hmu.ne'
  have hR : mu * (π / mu) = π := by field_simp
  have cs : Continuous fun r => sinc (mu * r) := continuous_sinc.comp (by fun_prop)
  have dk : ∀ r, HasDerivAt (fun r => mu * r) mu r := fun r => by simpa using (hasDerivAt_id r).const_mul mu
  refine ⟨π / mu, fun r => sinc (mu * r), fun r => -(mu ^ 2 * ((sin (mu * r) - mu * r * cos (mu * r)) / mu ^ 3) / r ^ 2),
    fun r => (sin (mu * r) - mu * r * cos (mu * r)) / mu ^ 3, div_pos pi_pos hmu, hR, cs.continuousOn, by fun_prop,
    fun r hr => ?_, fun r hr => ?_, fun r _ => le_rfl, fun r hr => ?_, by simp, ?_⟩
  · have r0 := hr.1.ne'
    have h := ((dk r).sin.div (dk r) (mul_ne_zero hn r0)).congr_deriv
      (g' := -(mu ^ 2 * ((sin (mu * r) - mu * r * cos (mu * r)) / mu ^ 3) / r ^ 2)) (by field_simp; ring)
    refine h.congr_of_eventuallyEq ?_
    filter_upwards [eventually_ne_nhds r0] with x hx
    simp [sinc_of_ne_zero (mul_ne_zero hn hx)]
  · have r0 := hr.1.ne'
    refine (((dk r).sin.sub ((dk r).mul (dk r).cos)).div_const (mu ^ 3)).congr_deriv ?_
    simp only [sinc_of_ne_zero (mul_ne_zero hn r0)]; field_simp; ring
  · have h0 : 0 < mu * r := mul_pos hmu hr.1
    have h1 : mu * r < π := by rw [← hR]; exact mul_lt_mul_of_pos_left hr.2 hmu
    simp only [sinc_of_ne_zero h0.ne']; exact div_pos (sin_pos_of_pos_of_lt_pi h0 h1) h0
  · simp only [hR, sinc_of_ne_zero pi_ne_zero, sin_pi, zero_div, le_refl]

/-- altered statement (i) is false: 3 in place of pi -/
theorem edge_three_false : ¬ ∀ (mu R : ℝ) (psi dpsi m : ℝ → ℝ), 0 < mu → 0 < R →
    ContinuousOn psi (Icc 0 R) → ContinuousOn m (Icc 0 R) →
    (∀ r ∈ Ioo 0 R, HasDerivAt psi (dpsi r) r) → (∀ r ∈ Ioo 0 R, HasDerivAt m (psi r * r ^ 2) r) →
    (∀ r ∈ Ioo 0 R, dpsi r ≤ -(mu ^ 2 * m r / r ^ 2)) → (∀ r ∈ Ioo 0 R, 0 < psi r) → m 0 = 0 → 0 ≤ psi R → mu * R ≤ 3 := by
  intro h
  obtain ⟨R, psi, dpsi, m, a, b, c1, c2, c3, c4, c5, c6, c7, c8⟩ := sharp one_pos
  have := h 1 R psi dpsi m one_pos a c1 c2 c3 c4 c5 c6 c7 c8
  linarith [pi_gt_three]

/-- altered statement (ii) is false: without the hypothesis on the pull -/
theorem edge_no_pull_false : ¬ ∀ (mu R : ℝ) (psi dpsi m : ℝ → ℝ), 0 < mu → 0 < R →
    ContinuousOn psi (Icc 0 R) → ContinuousOn m (Icc 0 R) →
    (∀ r ∈ Ioo 0 R, HasDerivAt psi (dpsi r) r) → (∀ r ∈ Ioo 0 R, HasDerivAt m (psi r * r ^ 2) r) →
    (∀ r ∈ Ioo 0 R, 0 < psi r) → m 0 = 0 → 0 ≤ psi R → mu * R ≤ π := by
  intro h
  have := h 4 1 (fun _ => 1) (fun _ => 0) (fun r => r ^ 3 / 3) (by norm_num) one_pos (by fun_prop) (by fun_prop)
    (fun r _ => hasDerivAt_const r 1) (fun r _ => ((hasDerivAt_pow 3 r).div_const 3).congr_deriv (by norm_num))
    (fun _ _ => one_pos) (by norm_num) zero_le_one
  linarith [pi_lt_four]

/-- altered statement (iii) is false: the law does not weaken gravity -/
theorem law_reversed_false : ¬ ∀ g a0 gN : ℝ, 0 < g → 0 < a0 → g ^ 2 / (a0 + g) = gN → g ≤ gN := by
  intro h; have := h 1 1 (1 / 2) one_pos one_pos (by norm_num); norm_num at this

end OFC1

#print axioms OFC1.A_nonneg
#print axioms OFC1.mass_slope
#print axioms OFC1.edge
#print axioms OFC1.core
#print axioms OFC1.falls_outward
#print axioms OFC1.squeeze
#print axioms OFC1.law_strengthens
#print axioms OFC1.law_strengthens_theta
#print axioms OFC1.law_gives_pull
#print axioms OFC1.one_function
#print axioms OFC1.deeper_holds_more
#print axioms OFC1.sharp
#print axioms OFC1.edge_three_false
#print axioms OFC1.edge_no_pull_false
#print axioms OFC1.law_reversed_false
