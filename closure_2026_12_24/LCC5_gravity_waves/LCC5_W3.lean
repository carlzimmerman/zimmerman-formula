import LCC5_Shut
import LCC5_W1
/-! W3. Never faster than light, in every universe of the theory and for every shape. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

/-- what is zero all over a ball at one time has no slope in space there -/
lemma flat_slope {u : Event → ℝ} {t0 R : ℝ} {x0 : Space} (z0 : ∀ e : Event, e 0 = t0 → ‖place e - x0‖ < R → u e = 0) {e : Event} (h : e 0 = t0) (h' : ‖place e - x0‖ < R) (d : DifferentiableAt ℝ u e) (i : Fin 3) : D i.succ u e = 0 := by
  have l : HasDerivAt (fun s : ℝ => e + s • (Pi.single i.succ 1 : Event)) (Pi.single i.succ 1) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single i.succ (1 : ℝ) : Event)).const_add e
  have k := HasFDerivAt.comp_hasDerivAt (f := fun s : ℝ => e + s • (Pi.single i.succ 1 : Event)) (0 : ℝ) (by simp only [zero_smul, add_zero]; exact d.hasFDerivAt) l
  have c : Continuous fun s : ℝ => ‖place (e + s • (Pi.single i.succ 1 : Event)) - x0‖ := by
    have : Continuous place := (PiLp.continuous_toLp 2 _).comp (by fun_prop)
    exact ((this.comp (by fun_prop)).sub continuous_const).norm
  have near : ∀ᶠ s : ℝ in 𝓝 0, ‖place (e + s • (Pi.single i.succ 1 : Event)) - x0‖ < R := c.continuousAt.eventually_lt continuousAt_const (by simpa using h')
  have z : (u ∘ fun s : ℝ => e + s • (Pi.single i.succ 1 : Event)) =ᶠ[𝓝 0] fun _ => 0 := near.mono fun s hs => z0 _ (by simp [h, (Fin.succ_ne_zero i).symm]) hs
  exact k.unique ((hasDerivAt_const (0 : ℝ) (0 : ℝ)).congr_of_eventuallyEq z)

lemma en_zero {a : ℝ → ℝ} {u : Event → ℝ} {e : Event} (p : 0 < a (e 0)) (z : en a u e = 0) : D 0 u e = 0 := by
  have s : 0 ≤ ∑ i : Fin 3, D i.succ u e ^ 2 := Finset.sum_nonneg fun i _ => sq_nonneg _
  have q : a (e 0) ^ 3 * D 0 u e ^ 2 = 0 := by
    have h1 : 0 ≤ a (e 0) ^ 3 * D 0 u e ^ 2 := by positivity
    have h2 : 0 ≤ a (e 0) * ∑ i : Fin 3, D i.succ u e ^ 2 := mul_nonneg p.le s
    unfold en at z; linarith
  exact pow_eq_zero_iff (two_ne_zero) |>.1 ((mul_eq_zero.1 q).resolve_left (pow_pos p 3).ne')

lemma shut {T : Set ℝ} {a : ℝ → ℝ} {u : Event → ℝ} (hO : IsOpen T) (ca' : ∀ t ∈ T, ContDiffAt ℝ ∞ a t) (pa' : ∀ t ∈ T, 0 < a t) (cu' : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ ∞ u e)
    (W' : ∀ e : Event, e 0 ∈ T → D 0 (D 0 u) e + 3 * hub a (e 0) * D 0 u e = lap u e / a (e 0) ^ 2) {t0 t1 R : ℝ} {x0 : Space} (h01 : t0 ≤ t1) (hI : Icc t0 t1 ⊆ T)
    (z0 : ∀ e : Event, e 0 = t0 → ‖place e - x0‖ < R → u e = 0 ∧ D 0 u e = 0) : ∀ e : Event, e 0 = t1 → ‖place e - x0‖ < R - reach a t0 t1 → u e = 0 := by
  intro e he hx
  rcases h01.eq_or_lt with q | lt
  · subst q; exact (z0 e he (by simpa [reach] using hx)).1
  obtain ⟨p, q, hp, hq, hpq⟩ := room hO h01 hI
  have ca := fun t (ht : t ∈ Ioo p q) => ca' t (hpq ht)
  have pa := fun t (ht : t ∈ Ioo p q) => pa' t (hpq ht)
  have cu := fun (e : Event) (h : e 0 ∈ Ioo p q) => cu' e (hpq h)
  have W := fun (e : Event) (h : e 0 ∈ Ioo p q) => W' e (hpq h)
  have h0 : t0 ∈ Ioo p q := ⟨hp, lt.trans hq⟩
  have ii : ∀ t ∈ Icc t0 t1, t ∈ Ioo p q := fun t ht => ⟨hp.trans_le ht.1, ht.2.trans_lt hq⟩
  have rd := reach_deriv ca pa h0
  have mono : MonotoneOn (reach a t0) (Icc t0 t1) := monotoneOn_of_deriv_nonneg (convex_Icc _ _) (fun t ht => (rd t (ii t ht)).continuousAt.continuousWithinAt)
    (fun t ht => (rd t (ii t (interior_subset ht))).differentiableAt.differentiableWithinAt) fun t ht => by rw [(rd t (ii t (interior_subset ht))).deriv]; exact (inv_pos.2 (pa t (ii t (interior_subset ht)))).le
  have r0 : reach a t0 t0 = 0 := by simp [reach]
  have m0 : t0 ∈ Icc t0 t1 := ⟨le_rfl, h01⟩
  have m1 : t1 ∈ Icc t0 t1 := ⟨h01, le_rfl⟩
  have rpos : ∀ t ∈ Icc t0 t1, 0 ≤ reach a t0 t := fun t ht => by rw [← r0]; exact mono m0 ht ht.1
  have rlow : ∀ t ∈ Icc t0 t1, ‖place e - x0‖ < R - reach a t0 t := fun t ht => by linarith [mono ht m1 ht.2]
  have Lpos : ∀ t ∈ Icc t0 t1, 0 < R - reach a t0 t := fun t ht => (norm_nonneg _).trans_lt (rlow t ht)
  have Rpos : 0 < R := by have := Lpos t0 m0; rwa [r0, sub_zero] at this
  -- a bound on the rate
  obtain ⟨C, hC⟩ := isCompact_Icc.exists_bound_of_continuousOn (s := Icc t0 t1) (f := fun t => 3 * deriv a t / a t) fun t ht =>
    ((continuousAt_const.mul (cd_deriv ((ca t (ii t ht)).of_le (by simp))).continuousAt).div (ca t (ii t ht)).continuousAt (pa t (ii t ht)).ne').continuousWithinAt
  have hC' : ∀ t ∈ Icc t0 t1, 3 * |deriv a t| ≤ C * a t := fun t ht => by
    have := hC t ht
    rw [Real.norm_eq_abs, abs_div, abs_mul, abs_of_pos (pa t (ii t ht)), div_le_iff₀ (pa t (ii t ht))] at this
    simpa using this
  -- the box
  let lo : Event := Fin.cons t0 fun i : Fin 3 => x0 i - (R + 1)
  let hi : Event := Fin.cons t1 fun i : Fin 3 => x0 i + (R + 1)
  have mem : ∀ e : Event, e ∈ Icc lo hi → e 0 ∈ Icc t0 t1 := fun e h => ⟨h.1 0, h.2 0⟩
  have hle : lo ≤ hi := Fin.cons_le_cons.2 ⟨h01, fun i => by linarith⟩
  have key := leak (U := {e : Event | e 0 ∈ Ioo p q}) hle (fun e h => ii _ (mem e h)) (W := flow a u t0 t1 R C x0) (fun c e h => flow_cd ca pa h0 cu c e h) (fun c e h => ?_)
    (q := fun e => Real.exp (-(C * e 0)) * (expNegInvGlue (left a t0 R x0 e) * en a u e)) (fun e h => ?_) (fun e h => flow_net ca pa h0 cu W (ii _ (mem e h)) (mem e h).2 (Lpos _ (mem e h)) (hC' _ (mem e h)))
  rotate_left
  · -- nothing passes the faces
    have hm := mem e h
    refine Fin.cases ?_ (fun i => ?_) c
    · rintro (l | l)
      · change e 0 = t0 at l
        change wt t1 C (e 0) * (expNegInvGlue (left a t0 R x0 e) * en a u e) = 0
        by_cases s : left a t0 R x0 e ≤ 0
        · rw [expNegInvGlue.zero_of_nonpos s]; ring
        · have b : ‖place e - x0‖ < R := by
            unfold left at s; rw [l, r0, sub_zero, far_norm] at s
            exact lt_of_pow_lt_pow_left₀ 2 Rpos.le (by linarith)
          have d := (cu e (ii _ hm)).differentiableAt (by simp)
          have : en a u e = 0 := by
            unfold en; rw [(z0 e l b).2]; simp [flat_slope (fun e h h' => (z0 e h h').1) l b d]
          rw [this]; ring
      · change e 0 = t1 at l
        change wt t1 C (e 0) * _ = 0
        rw [l]; simp [wt]
    · intro l
      have d : (e i.succ - x0 i) ^ 2 = (R + 1) ^ 2 := by
        rcases l with l | l
        · change e i.succ = x0 i - (R + 1) at l; rw [l]; ring
        · change e i.succ = x0 i + (R + 1) at l; rw [l]; ring
      have f : (R + 1) ^ 2 ≤ far x0 e := by rw [← d]; exact Finset.single_le_sum (f := fun i : Fin 3 => (e i.succ - x0 i) ^ 2) (fun _ _ => sq_nonneg _) (Finset.mem_univ i)
      have s : left a t0 R x0 e ≤ 0 := by
        have b1 := Lpos _ hm; have b2 := rpos _ hm
        unfold left; nlinarith
      change wt t1 C (e 0) * (expNegInvGlue (left a t0 R x0 e) * _) = 0
      rw [expNegInvGlue.zero_of_nonpos s]; ring
  · have p1 := pa _ (ii _ (mem e h))
    exact mul_nonneg (Real.exp_pos _).le (mul_nonneg (expNegInvGlue.nonneg _) (by unfold en; positivity))
  -- along the line of e through time
  let g : ℝ → ℝ := fun s => u (Function.update e 0 s)
  have pl : ∀ s, place (Function.update e 0 s) = place e := fun s => by unfold place; congr 1
  have gd : ∀ s ∈ Icc t0 t1, HasDerivAt g (D 0 u (Function.update e 0 s)) s := fun s hs =>
    ((cu (Function.update e 0 s) (by simpa using ii s hs)).differentiableAt (by simp)).hasFDerivAt.comp_hasDerivAt s (hasDerivAt_update e 0 s)
  obtain ⟨c, hc, sl⟩ := exists_deriv_eq_slope g lt (fun s hs => (gd s hs).continuousAt.continuousWithinAt) fun s hs => (gd s ⟨hs.1.le, hs.2.le⟩).differentiableAt.differentiableWithinAt
  have hc' : c ∈ Icc t0 t1 := ⟨hc.1.le, hc.2.le⟩
  have z1 : D 0 u (Function.update e 0 c) = 0 := by
    have pos : 0 < left a t0 R x0 (Function.update e 0 c) := by
      unfold left; rw [far_norm, pl]; simp only [Function.update_self]
      have := rlow c hc'; nlinarith [norm_nonneg (place e - x0)]
    have k := key (Function.update e 0 c) (Fin.cases (by simpa [lo, hi] using hc) fun i => by
      have n : |e i.succ - x0 i| ≤ ‖place e - x0‖ := PiLp.norm_apply_le (place e - x0) i
      have n' := (abs_lt.1 (n.trans_lt ((rlow t0 m0).trans_le (by rw [r0, sub_zero]))))
      constructor <;> simp [lo, hi] <;> linarith [n'.1, n'.2])
    have := (mul_eq_zero.1 ((mul_eq_zero.1 k).resolve_left (Real.exp_pos _).ne')).resolve_left (expNegInvGlue.pos_of_pos pos).ne'
    exact en_zero (by simpa using pa c (ii c hc')) this
  rw [(gd c hc').deriv, z1] at sl
  have g0 : g t0 = 0 := (z0 _ (by simp) (by rw [pl]; have := rlow t0 m0; rwa [r0, sub_zero] at this)).1
  have g1 : g t1 = u e := by simp only [g, ← he, Function.update_eq_self]
  rw [g0, g1, sub_zero, eq_comm, div_eq_zero_iff] at sl
  exact sl.resolve_right (by linarith)

theorem w3 : W3 := by
  constructor
  · intro T a t0 x0 n hO ca pa hn t hI
    have tT : t ∈ T := hI right_mem_uIcc
    have c : ContinuousOn (fun s => (a s)⁻¹) T := fun t ht => ((ca t ht).continuousAt.inv₀ (pa t ht).ne').continuousWithinAt
    have r : HasDerivAt (reach a t0) (a t)⁻¹ t := intervalIntegral.integral_hasDerivAt_right ((c.mono hI).intervalIntegrable) (c.stronglyMeasurableAtFilter hO t tT) (c.continuousAt (hO.mem_nhds tT))
    have d : deriv (fun s => x0 + reach a t0 s • n) t = (a t)⁻¹ • n := ((r.smul_const n).const_add x0).deriv
    have p := pa t tT
    have s : n 0 ^ 2 + n 1 ^ 2 + n 2 ^ 2 = 1 := by
      have := EuclideanSpace.real_norm_sq_eq n
      rw [hn, Fin.sum_univ_three] at this; linarith
    have e1 : ∀ i : Fin 3, step (fun s => x0 + reach a t0 s • n) t i.succ = (a t)⁻¹ * n i := fun i => by
      change deriv (fun s => x0 + reach a t0 s • n) t i = _; rw [d]; simp
    have e0 : step (fun s => x0 + reach a t0 s • n) t 0 = 1 := rfl
    simp only [LCC2.pair, ev_apply, ite_mul, zero_mul, Finset.sum_ite_eq, Finset.mem_univ, ite_true]
    rw [Fin.sum_univ_succ, Fin.sum_univ_three]
    simp only [e0, e1]
    have : (![-1 ^ 2, a t ^ 2, a t ^ 2, a t ^ 2] : Fin 4 → ℝ) 0 = -1 := by simp
    have i1 : ∀ i : Fin 3, (![-1 ^ 2, a t ^ 2, a t ^ 2, a t ^ 2] : Fin 4 → ℝ) i.succ = a t ^ 2 := fun i => by fin_cases i <;> rfl
    rw [this]; simp only [i1]; field_simp; linarith
  · intro k w M m f T a nu mu G γ H hG hγ R A t0 t1 R0 x0 h01 hI z0 e he hx i j
    have W := ((w1 k w M m f T a nu mu G γ H hG hγ).1 R).1 A
    exact shut H.op H.smooth H.pos (hγ.smooth i j) (fun e he => W e he i j) h01 hI (fun e h h' => z0 e h h' i j) e he hx
end LCC5
