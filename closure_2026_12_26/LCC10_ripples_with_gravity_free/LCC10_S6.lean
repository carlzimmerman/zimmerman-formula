import LCC10_S5
/-! S6: waves of every kind are there; and the altered statements F1 to F5 are false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near D_comm)
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine pars carry_pos nb stiff_pos ratio inner_b dir_norm dir_self dir_smul big big_pos cw sw cw_t cw_x sw_t sw_x cw_lap cw_lap3 find sumsq tone tone_cd tone_d tone_dd tone_le)

section
variable {k : ℕ} {c : Par} {lam : ℝ} {b : Space} {m : Fin k → ℝ}

/-! ### building one wave -/
/-- how the shape of the slices goes with the clock's rate -/
noncomputable def lay (cc : ℝ) (q : Space) : Shape := fun i j => q i * q j - one i j (cc * ‖q‖ ^ 2)
/-- the wave with the heights A, X, g, h -/
noncomputable def wv (k : ℕ) (cc : ℝ) (q : Space) (d : ℝ) (A X g : ℝ → ℝ) (h : ℝ → Space) : Rip k where
  a := cw q d A
  b := fun _ => 0
  s := fun e => (2 * cw q d X e) • lay cc q
  u := sw q d g
  p := fun e => Real.cos (phase q e + d) • h (e 0)
  x := fun _ _ => 0

variable {cc : ℝ} {q : Space} {d : ℝ} {A X g : ℝ → ℝ} {h : ℝ → Space}
lemma sm_d {φ : ℝ → ℝ} (h : ContDiff ℝ ∞ φ) (t : ℝ) : HasDerivAt φ (deriv φ t) t := (h.differentiable (by simp) t).hasDerivAt
lemma sm' {φ : ℝ → ℝ} (h : ContDiff ℝ ∞ φ) : ContDiff ℝ ∞ (deriv φ) := (contDiff_infty_iff_deriv.1 h).2

lemma wv_smooth (hA : ContDiff ℝ ∞ A) (hX : ContDiff ℝ ∞ X) (hg : ContDiff ℝ ∞ g) (hh : ContDiff ℝ ∞ h) : Smooth univ (wv k cc q d A X g h) := by
  have M := LCC9.mk_smooth (q := q) (d := d) hA hg hh
  have MX := LCC9.mk_smooth (q := q) (d := d) hX hg hh
  exact { a := fun e _ => M.T.contDiffAt
          b := fun e _ => contDiffAt_const
          s := fun e _ => ContDiffAt.fun_smul (f := fun e => 2 * cw q d X e) (g := fun _ => lay cc q) (contDiffAt_const.mul MX.T.contDiffAt) contDiffAt_const
          u := fun e _ => M.Y.contDiffAt
          p := fun e _ => M.P.contDiffAt
          x := fun j e _ => contDiffAt_const
          sym := fun e i j => by
            have : lay cc q i j = lay cc q j i := by unfold lay one; rw [mul_comm]; simp only [eq_comm]
            show _ * lay cc q i j = _ * lay cc q j i; rw [this]
          near := fun j t t' _ => ⟨0, fun e _ => by simp [wv]⟩ }

lemma wv_wave (J : Set ℝ) : Wave J q d A h (wv k cc q d A X g h) := ⟨fun _ _ => rfl, fun _ _ => rfl⟩

lemma wv_rate (hX : ContDiff ℝ ∞ X) (e : Event) (i j : Fin 3) : rate (wv k cc q d A X g h) e i j = lay cc q i j * cw q d (deriv X) e := by
  have a : D 0 (fun z => (wv k cc q d A X g h).s z i j) e = (2 * lay cc q i j) * cw q d (deriv X) e := by
    have : (fun z => (wv k cc q d A X g h).s z i j) = fun z => (2 * lay cc q i j) * cw q d X z := by funext z; show 2 * cw q d X z * lay cc q i j = _; ring
    rw [this]; exact ((cw_t (sm_d hX _)).cmul _).v
  have b : ∀ (l : Fin 4) (n : Fin 3), D l (fun z => (wv k cc q d A X g h).b z n) e = 0 := fun l n => (HasD.const 0).v
  unfold rate; rw [a, b, b]; ring
lemma tr_lay : ∑ i, lay cc q i i = ‖q‖ ^ 2 * (1 - 3 * cc) := by
  rw [← sumsq]; simp only [lay, one, ite_true, Fin.sum_univ_three, ← sumsq q]; ring
lemma wv_bnd (hc : cc * (2 + 3 * lam) = lam) (hX : ContDiff ℝ ∞ X) (e : Event) (i j : Fin 3) :
    rate (wv k cc q d A X g h) e i j - one i j ((1 + lam) * swell (wv k cc q d A X g h) e) = (q i * q j - one i j (‖q‖ ^ 2)) * cw q d (deriv X) e := by
  have s : swell (wv k cc q d A X g h) e = ‖q‖ ^ 2 * (1 - 3 * cc) * cw q d (deriv X) e := by unfold swell; simp only [wv_rate hX, ← Finset.sum_mul, tr_lay]
  rw [s, wv_rate hX]; unfold lay one; split_ifs
  · linear_combination (exp := 1) ‖q‖ ^ 2 * cw q d (deriv X) e * hc
  · ring
lemma wv_drift (hc : cc * (2 + 3 * lam) = lam) (hX : ContDiff ℝ ∞ X) (e : Event) (j : Fin 3) :
    ∑ i : Fin 3, D i.succ (fun z => rate (wv k cc q d A X g h) z i j - one i j ((1 + lam) * swell (wv k cc q d A X g h) z)) e = 0 := by
  have p : ∀ i : Fin 3, D i.succ (fun z => rate (wv k cc q d A X g h) z i j - one i j ((1 + lam) * swell (wv k cc q d A X g h) z)) e = (q i * q j - one i j (‖q‖ ^ 2)) * (-(q i) * sw q d (deriv X) e) := fun i => by
    rw [show (fun z => rate (wv k cc q d A X g h) z i j - one i j ((1 + lam) * swell (wv k cc q d A X g h) z)) = fun z => (q i * q j - one i j (‖q‖ ^ 2)) * cw q d (deriv X) z from funext fun z => wv_bnd hc hX z i j]
    exact ((cw_x ((sm' hX).differentiable (by simp) _) i).cmul _).v
  simp only [p, ← sumsq q]
  fin_cases j <;> simp [Fin.sum_univ_three, one] <;> ring
lemma wv_shape (hc : cc * (2 + 3 * lam) = lam) (hA : ContDiff ℝ ∞ A) (hX : ContDiff ℝ ∞ X) (H : ∀ t, deriv (deriv X) t = -A t) (e : Event) (i j : Fin 3) :
    D 0 (fun z => rate (wv k cc q d A X g h) z i j - one i j ((1 + lam) * swell (wv k cc q d A X g h) z)) e = D i.succ (D j.succ (wv k cc q d A X g h).a) e - one i j (lap (wv k cc q d A X g h).a e) := by
  rw [show (fun z => rate (wv k cc q d A X g h) z i j - one i j ((1 + lam) * swell (wv k cc q d A X g h) z)) = fun z => (q i * q j - one i j (‖q‖ ^ 2)) * cw q d (deriv X) z from funext fun z => wv_bnd hc hX z i j]
  have dA : ∀ t ∈ (univ : Set ℝ), DifferentiableAt ℝ A t := fun t _ => hA.differentiable (by simp) t
  have hF : ∀ e : Event, e 0 ∈ (univ : Set ℝ) → (wv k cc q d A X g h).a e = cw q d A e := fun _ _ => rfl
  rw [((cw_t (sm_d (sm' hX) _)).cmul _).v, cw_lap isOpen_univ dA hF i j e trivial, cw_lap3 isOpen_univ dA hF e trivial]
  unfold LCC9.cw one; rw [H]; split_ifs <;> ring
lemma wv_bent (hX : ContDiff ℝ ∞ X) (e : Event) : bent (wv k cc q d A X g h) e = -(4 * cc * ‖q‖ ^ 4) * cw q d X e := by
  have dX : ∀ n : ℝ, ∀ t ∈ (univ : Set ℝ), DifferentiableAt ℝ (fun t => n * X t) t := fun n t _ => (hX.differentiable (by simp) t).const_mul n
  have p : ∀ i j a l : Fin 3, D a.succ (D l.succ fun z => (wv k cc q d A X g h).s z i j) e = -(q a * q l) * (2 * lay cc q i j * cw q d X e) := fun i j a l => by
    rw [cw_lap isOpen_univ (φ := fun t => 2 * lay cc q i j * X t) (dX _) (fun z _ => by show 2 * cw q d X z * lay cc q i j = _; unfold LCC9.cw; ring) a l e trivial]; unfold LCC9.cw; ring
  unfold bent; simp only [p]
  have q4 : ‖q‖ ^ 4 = (∑ i : Fin 3, q i * q i) ^ 2 := by rw [sumsq, ← pow_mul]
  rw [q4]; simp [Fin.sum_univ_three, lay, one, ← sumsq q]; ring

lemma wv_obeys (hc : cc * (2 + 3 * lam) = lam) (hA : ContDiff ℝ ∞ A) (hX : ContDiff ℝ ∞ X) (hg : ContDiff ℝ ∞ g) (hh : ContDiff ℝ ∞ h) (H : ∀ t, deriv (deriv X) t = -A t)
    (h1 : ∀ t, ⟪q, h t⟫ = 0) (h2 : ∀ t, g t • q = A t • b + (stiff c ‖b‖ * ⟪h t, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (h t - ⟪h t, dir b⟫ • dir b))
    (h3 : ∀ t, -(4 * cc * ‖q‖ ^ 4) * X t = 16 * Real.pi * c.G * ⟪h t, b⟫) : Obeys c lam b m univ (wv k cc q d A X g h) where
  clock e _ := by
    rw [wv_bent hX]; show _ = 16 * Real.pi * c.G * ⟪Real.cos (phase q e + d) • h (e 0), b⟫
    rw [real_inner_smul_left]; unfold LCC9.cw; linear_combination (exp := 1) Real.cos (phase q e + d) * h3 (e 0)
  drift e _ j := wv_drift hc hX e j
  shape e _ i j := wv_shape hc hA hX H e i j
  charge e _ := by
    have := LCC9.mk_spread (q := q) (d := d) (u := A) (v := g) hh e
    show spread (LCC9.mk q d A g h).P e = 0
    rw [this, h1]; ring
  push e _ := by
    have := LCC9.mk_Y (q := q) (d := d) (u := A) (h := h) hg e
    show grad (LCC9.mk q d A g h).Y e = cw q d A e • b + (stiff c ‖b‖ * ⟪Real.cos (phase q e + d) • h (e 0), dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (Real.cos (phase q e + d) • h (e 0) - ⟪Real.cos (phase q e + d) • h (e 0), dir b⟫ • dir b)
    rw [this, mul_comm, ← smul_smul, h2, real_inner_smul_left]; unfold LCC9.cw; module
  matter e _ j i := by
    have z : (fun z : Event => (wv k cc q d A X g h).x j z i) = fun _ => 0 := rfl
    have z' : (D 0 fun _ : Event => (0 : ℝ)) = fun _ => 0 := funext fun _ => (HasD.const 0).v
    rw [z, z', z', mul_zero]

/-! ### the wave that goes with a height A of the clock's rate -/
noncomputable def half (lam : ℝ) : ℝ := lam / (2 + 3 * lam)
/-- the wave -/
noncomputable def go (k : ℕ) (c : Par) (lam : ℝ) (b q : Space) (d : ℝ) (A : ℝ → ℝ) : Rip k :=
  wv k (half lam) q d A (fun t => (om c lam b q)⁻¹ * A t) (fun t => ‖b‖ / carry c ‖b‖ * (‖b‖ * ⟪q, dir b⟫ / big c b q) * A t) fun t => A t • ln c b q

lemma ln_n (hb : b ≠ 0) : ⟪ln c b q, dir b⟫ = -(‖b‖ * side b q) / big c b q := by unfold ln; simp only [real_inner_smul_left, inner_add_left, inner_sub_left, dir_self hb]; ring
lemma ln_q : ⟪q, ln c b q⟫ = 0 := by
  unfold ln; simp only [real_inner_smul_right, inner_add_right, inner_sub_right, real_inner_self_eq_norm_sq]; unfold LCC9.side; ring

lemma go_smooth (hA : ContDiff ℝ ∞ A) : Smooth univ (go k c lam b q d A) := wv_smooth hA (contDiff_const.mul hA) (contDiff_const.mul hA) (hA.smul contDiff_const)
/-- every height with A'' = -om A makes a wave, whatever the sign of lam -/
lemma go_obeys (hl : 2 + 3 * lam ≠ 0) (hb : b ≠ 0) (hs : 0 < side b q) (w0 : om c lam b q ≠ 0) (hA : ContDiff ℝ ∞ A) (H : ∀ t, deriv (deriv A) t = -(om c lam b q * A t)) : Obeys c lam b m univ (go k c lam b q d A) := by
  have B := (big_pos (c := c) hb hs).ne'
  have s0 := (nb hb).ne'; have p0 := (carry_pos c (nb hb)).ne'
  have hG := c.hG.ne'; have hpi := Real.pi_pos.ne'; have ss := hs.ne'
  refine wv_obeys (div_mul_cancel₀ _ hl) hA (contDiff_const.mul hA) (contDiff_const.mul hA) (hA.smul contDiff_const) (fun t => ?_) (fun t => ?_) (fun t => ?_) fun t => ?_
  · have d1 : deriv (fun t => (om c lam b q)⁻¹ * A t) = fun t => (om c lam b q)⁻¹ * deriv A t := funext fun t => ((sm_d hA t).const_mul _).deriv
    rw [d1, ((sm_d (sm' hA) t).const_mul _).deriv, H]; field_simp
  · rw [real_inner_smul_right, ln_q, mul_zero]
  · rw [real_inner_smul_left, ln_n hb]
    have e0 : A t • b = (‖b‖ * A t) • dir b := by conv_lhs => rw [← dir_smul hb, smul_smul, mul_comm]
    have e1 : ‖b‖ * A t + stiff c ‖b‖ * (A t * (-(‖b‖ * side b q) / big c b q)) = ‖b‖ / carry c ‖b‖ * (‖b‖ * ⟪q, dir b⟫ / big c b q) * A t * ⟪q, dir b⟫ := by
      field_simp; unfold LCC9.big; field_simp; ring
    have e2 : A t • ln c b q - (A t * (-(‖b‖ * side b q) / big c b q)) • dir b = (A t * (‖b‖ * ⟪q, dir b⟫ / big c b q)) • (q - ⟪q, dir b⟫ • dir b) := by unfold ln; module
    rw [e2, e0, ← add_smul, e1]; module
  · rw [real_inner_smul_left, real_inner_comm, inner_b hb, ln_n hb]
    have k : om c lam b q * (16 * Real.pi * c.G * (‖b‖ * (‖b‖ * side b q) / big c b q)) = 4 * half lam * ‖q‖ ^ 4 := by
      have hw : weak lam = 2 * half lam := by
        have : 1 + 3 * lam / 2 = (2 + 3 * lam) / 2 := by ring
        unfold weak half; rw [this]; field_simp
      rw [om_eq hb hs, hw]; field_simp; ring
    rw [← k]; field_simp

end

/-! ### sums of ripples -/
section
variable {k : ℕ} {c : Par} {lam : ℝ} {b : Space} {m : Fin k → ℝ}
variable {n : ℕ} {G : Fin n → Rip k}
noncomputable def heap (G : Fin n → Rip k) : Rip k where
  a e := ∑ j, (G j).a e
  b e := ∑ j, (G j).b e
  s e := ∑ j, (G j).s e
  u e := ∑ j, (G j).u e
  p e := ∑ j, (G j).p e
  x i e := ∑ j, (G j).x i e

lemma DS {F : Fin n → Event → ℝ} (h : ∀ j e, ContDiffAt ℝ ∞ (F j) e) (l : Fin 4) : (D l fun z => ∑ j, F j z) = fun e => ∑ j, D l (F j) e := funext fun e => (HasD.sum Finset.univ fun j => HasD.of (h j e)).v
lemma heap_smooth (h : ∀ j, Smooth univ (G j)) : Smooth univ (heap G) where
  a e _ := ContDiffAt.sum (s := Finset.univ) fun j _ => (h j).a e trivial
  b e _ := ContDiffAt.sum (s := Finset.univ) fun j _ => (h j).b e trivial
  s e _ := ContDiffAt.sum (s := Finset.univ) fun j _ => (h j).s e trivial
  u e _ := ContDiffAt.sum (s := Finset.univ) fun j _ => (h j).u e trivial
  p e _ := ContDiffAt.sum (s := Finset.univ) fun j _ => (h j).p e trivial
  x i e _ := ContDiffAt.sum (s := Finset.univ) fun j _ => (h j).x i e trivial
  sym e i j := by simp only [heap, Finset.sum_apply]; exact Finset.sum_congr rfl fun l _ => (h l).sym e i j
  near i t t' ht := by
    choose B hB using fun j => (h j).near i t t' ht
    exact ⟨∑ j, B j, fun e he => (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => hB j e he)⟩

lemma one_sum (i j : Fin 3) (v : Fin n → ℝ) : one i j (∑ l, v l) = ∑ l, one i j (v l) := by unfold one; split_ifs <;> simp
section
variable (h : ∀ j, Smooth univ (G j))
include h
lemma heap_rate (e : Event) (i j : Fin 3) : rate (heap G) e i j = ∑ l, rate (G l) e i j := by
  have a : D 0 (fun z => (heap G).s z i j) e = ∑ l, D 0 (fun z => (G l).s z i j) e := by
    rw [show (fun z => (heap G).s z i j) = fun z => ∑ l, (G l).s z i j by funext z; simp only [heap, Finset.sum_apply]]
    exact congrFun (DS (fun l e => cS (h l) trivial i j) 0) e
  have b : ∀ i j : Fin 3, D i.succ (fun z => (heap G).b z j) e = ∑ l, D i.succ (fun z => (G l).b z j) e := fun i j => by
    rw [show (fun z => (heap G).b z j) = fun z => ∑ l, (G l).b z j by funext z; simp [heap]]
    exact congrFun (DS (fun l e => cB (h l) trivial j) i.succ) e
  unfold rate; rw [a, b, b, ← Finset.sum_div, Finset.sum_sub_distrib, Finset.sum_sub_distrib]
lemma heap_swell (e : Event) : swell (heap G) e = ∑ l, swell (G l) e := by unfold swell; simp only [heap_rate h]; exact Finset.sum_comm
lemma heap_bnd (i j : Fin 3) : (fun z => rate (heap G) z i j - one i j ((1 + lam) * swell (heap G) z)) = fun z => ∑ l, (rate (G l) z i j - one i j ((1 + lam) * swell (G l) z)) := by
  funext z; rw [heap_rate h, heap_swell h, Finset.mul_sum, one_sum, Finset.sum_sub_distrib]
lemma cb' (i j : Fin 3) (l : Fin n) (e : Event) : ContDiffAt ℝ ∞ (fun z => rate (G l) z i j - one i j ((1 + lam) * swell (G l) z)) e := cbn (lam := lam) (h l) trivial i j
lemma heap_bent (e : Event) : bent (heap G) e = ∑ l, bent (G l) e := by
  have a : ∀ i j a l : Fin 3, D a.succ (D l.succ fun z => (heap G).s z i j) e = ∑ n, D a.succ (D l.succ fun z => (G n).s z i j) e := fun i j a l => by
    rw [show (fun z => (heap G).s z i j) = fun z => ∑ l, (G l).s z i j by funext z; simp only [heap, Finset.sum_apply], DS (fun l e => cS (h l) trivial i j)]
    exact congrFun (DS (fun n e => D_cd' (cS (h n) trivial i j) l.succ (by simp)) a.succ) e
  unfold bent; simp only [a, ← Finset.sum_sub_distrib]
  rw [Finset.sum_comm' (s := Finset.univ) (t := fun _ => Finset.univ) (t' := Finset.univ) (s' := fun _ => Finset.univ) (by simp)]
  rw [Finset.sum_comm]
  exact (Finset.sum_congr rfl fun i _ => Finset.sum_comm).trans Finset.sum_comm
lemma heap_obeys (O : ∀ j, Obeys c lam b m univ (G j)) : Obeys c lam b m univ (heap G) where
  clock e _ := by
    rw [heap_bent h, Finset.sum_congr rfl fun l _ => (O l).clock e trivial, ← Finset.mul_sum]; simp only [heap, sum_inner]
  drift e _ j := by
    simp only [heap_bnd h, DS (cb' h _ j)]; rw [Finset.sum_comm]; exact Finset.sum_eq_zero fun l _ => (O l).drift e trivial j
  shape e _ i j := by
    have a1 : D i.succ (D j.succ (heap G).a) e = ∑ l, D i.succ (D j.succ (G l).a) e := by
      show D i.succ (D j.succ fun z => ∑ l, (G l).a z) e = _
      rw [DS fun l e => (h l).a e trivial]; exact congrFun (DS (fun l e => D_cd' ((h l).a e trivial) j.succ (by simp)) i.succ) e
    have a2 : lap (heap G).a e = ∑ l, lap (G l).a e := by
      unfold LCC9.lap
      have : ∀ i : Fin 3, D i.succ (D i.succ (heap G).a) e = ∑ l, D i.succ (D i.succ (G l).a) e := fun i => by
        show D i.succ (D i.succ fun z => ∑ l, (G l).a z) e = _
        rw [DS fun l e => (h l).a e trivial]; exact congrFun (DS (fun l e => D_cd' ((h l).a e trivial) i.succ (by simp)) i.succ) e
      simp only [this]; exact Finset.sum_comm
    rw [heap_bnd h, DS (cb' h i j), a1, a2, one_sum, ← Finset.sum_sub_distrib]
    exact Finset.sum_congr rfl fun l _ => (O l).shape e trivial i j
  charge e _ := by
    have p : ∀ i : Fin 3, D i.succ (fun z => (heap G).p z i) e = ∑ j, D i.succ (fun z => (G j).p z i) e := fun i => by
      rw [show (fun z => (heap G).p z i) = fun z => ∑ j, (G j).p z i by funext z; simp [heap]]
      exact congrFun (DS (fun j e => cP (h j) trivial i) i.succ) e
    unfold LCC9.spread; simp only [p]; rw [Finset.sum_comm]; exact Finset.sum_eq_zero fun j _ => (O j).charge e trivial
  push e _ := by
    have g : grad (heap G).u e = ∑ j, grad (G j).u e := by
      ext i; simp only [LCC9.grad, WithLp.ofLp_sum, Finset.sum_apply]
      exact congrFun (DS (fun j e => (h j).u e trivial) i.succ) e
    rw [g, Finset.sum_congr rfl fun j _ => (O j).push e trivial]
    simp only [heap, sum_inner, Finset.sum_add_distrib, ← Finset.sum_smul, ← Finset.smul_sum, Finset.sum_sub_distrib, Finset.mul_sum]
  matter e _ j i := by
    have s : D 0 (D 0 fun z => (heap G).x j z i) e = ∑ l, D 0 (D 0 fun z => (G l).x j z i) e := by
      rw [show (fun z => (heap G).x j z i) = fun z => ∑ l, (G l).x j z i by funext z; simp [heap], DS fun l e => cX (h l) trivial j i]
      exact congrFun (DS (fun l e => D_cd' (cX (h l) trivial j i) 0 (by simp)) 0) e
    rw [s, Finset.mul_sum]; exact Finset.sum_eq_zero fun l _ => (O l).matter e trivial j i
end

end

section
variable {k : ℕ} {c : Par} {lam : ℝ} {b q : Space} {d : ℝ} {A : ℝ → ℝ}
/-- all its fields are bounded -/
lemma go_bound {T : ℝ} (hT : ∀ t, |A t| ≤ T) : ∃ M : ℝ, ∀ e, ‖(go k c lam b q d A).b e‖ ≤ M ∧ ‖(go k c lam b q d A).s e‖ ≤ M ∧ |(go k c lam b q d A).u e| ≤ M ∧ ‖(go k c lam b q d A).p e‖ ≤ M ∧ ∀ j, ‖(go k c lam b q d A).x j e‖ ≤ M := by
  have T0 : 0 ≤ T := (abs_nonneg _).trans (hT 0)
  set w := |(om c lam b q)⁻¹|; set r := |‖b‖ / carry c ‖b‖ * (‖b‖ * ⟪q, dir b⟫ / big c b q)|
  have w0 : 0 ≤ w := abs_nonneg _; have r0 : 0 ≤ r := abs_nonneg _
  refine ⟨2 * (w * T) * ‖lay (half lam) q‖ + r * T + T * ‖ln c b q‖, fun e => ?_⟩
  have p1 : 0 ≤ 2 * (w * T) * ‖lay (half lam) q‖ := by positivity
  have p2 : 0 ≤ r * T := by positivity
  have p3 : 0 ≤ T * ‖ln c b q‖ := by positivity
  have c1 := Real.abs_cos_le_one (phase q e + d); have s1 := Real.abs_sin_le_one (phase q e + d)
  refine ⟨?_, ?_, ?_, ?_, fun j => ?_⟩
  · show ‖(0 : Space)‖ ≤ _; rw [norm_zero]; positivity
  · show ‖(2 * ((om c lam b q)⁻¹ * A (e 0) * Real.cos (phase q e + d))) • lay (half lam) q‖ ≤ _
    rw [norm_smul, Real.norm_eq_abs, abs_mul, abs_mul, abs_mul, abs_two]
    have : w * |A (e 0)| * |Real.cos (phase q e + d)| ≤ w * T := by
      have := mul_le_mul_of_nonneg_left (hT (e 0)) w0
      exact (mul_le_of_le_one_right (by positivity) c1).trans this
    have := mul_le_mul_of_nonneg_right this (norm_nonneg (lay (half lam) q)); linarith
  · show |‖b‖ / carry c ‖b‖ * (‖b‖ * ⟪q, dir b⟫ / big c b q) * A (e 0) * Real.sin (phase q e + d)| ≤ _
    rw [abs_mul, abs_mul]
    have := (mul_le_of_le_one_right (by positivity) s1).trans (mul_le_mul_of_nonneg_left (hT (e 0)) r0); linarith
  · show ‖Real.cos (phase q e + d) • (A (e 0) • ln c b q)‖ ≤ _
    rw [norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs]
    have := (mul_le_of_le_one_left (by positivity) c1).trans (mul_le_mul_of_nonneg_right (hT (e 0)) (norm_nonneg (ln c b q))); linarith
  · show ‖(0 : Space)‖ ≤ _; rw [norm_zero]; positivity

lemma heap_bound {n : ℕ} {G : Fin n → Rip k} {M : Fin n → ℝ} (h : ∀ j, ∀ e, ‖(G j).b e‖ ≤ M j ∧ ‖(G j).s e‖ ≤ M j ∧ |(G j).u e| ≤ M j ∧ ‖(G j).p e‖ ≤ M j ∧ ∀ i, ‖(G j).x i e‖ ≤ M j) :
    ∀ e, ‖(heap G).b e‖ ≤ ∑ j, M j ∧ ‖(heap G).s e‖ ≤ ∑ j, M j ∧ |(heap G).u e| ≤ ∑ j, M j ∧ ‖(heap G).p e‖ ≤ ∑ j, M j ∧ ∀ i, ‖(heap G).x i e‖ ≤ ∑ j, M j := fun e => by
  refine ⟨?_, ?_, ?_, ?_, fun i => ?_⟩
  · show ‖∑ j, (G j).b e‖ ≤ _
    exact (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => (h j e).1)
  · show ‖∑ j, (G j).s e‖ ≤ _
    exact (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => (h j e).2.1)
  · show |∑ j, (G j).u e| ≤ _
    exact (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => (h j e).2.2.1)
  · show ‖∑ j, (G j).p e‖ ≤ _
    exact (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => (h j e).2.2.2.1)
  · show ‖∑ j, (G j).x i e‖ ≤ _
    exact (norm_sum_le _ _).trans (Finset.sum_le_sum fun j _ => (h j e).2.2.2.2 i)

theorem s6 : S6 := fun k c lam b m n q d A B _ hl hb hs => by
  let w : Fin n → ℝ := fun j => √(om c lam b (q j))
  have o0 := fun j => om_pos (c := c) hl hb (hs j)
  have w0 : ∀ j, 0 < w j := fun j => Real.sqrt_pos.2 (o0 j)
  have w2 : ∀ j, w j ^ 2 = om c lam b (q j) := fun j => Real.sq_sqrt (o0 j).le
  let u : Fin n → ℝ → ℝ := fun j => tone (w j) (A j) (B j)
  let G : Fin n → Rip k := fun j => go k c lam b (q j) (d j) (u j)
  have uT : ∀ j t, |u j t| ≤ √(A j ^ 2 + B j ^ 2 / om c lam b (q j)) := fun j t => by have := tone_le (w j) (A j) (B j) t; rwa [div_pow, w2] at this
  have s : ∀ j, Smooth univ (G j) := fun j => go_smooth (tone_cd _ _ _)
  have O : ∀ j, Obeys c lam b m univ (G j) := fun j => go_obeys (by positivity) hb (hs j) (o0 j).ne' (tone_cd _ _ _) fun t => by rw [tone_dd (w0 j).ne', w2]
  refine ⟨heap G, heap_smooth s, heap_obeys s O, fun e e0 => ⟨?_, ?_⟩, fun e => ?_, ?_⟩
  · show ∑ j, cw (q j) (d j) (u j) e = _
    exact Finset.sum_congr rfl fun j _ => by simp [LCC9.cw, u, tone, e0]
  · have : D 0 (heap G).a e = ∑ j, D 0 (G j).a e := congrFun (DS (fun j e => (s j).a e trivial) 0) e
    rw [this]
    refine Finset.sum_congr rfl fun j _ => ?_
    have t : HasDerivAt (u j) (deriv (u j) (e 0)) (e 0) := sm_d (tone_cd _ _ _) _
    have ga : (G j).a = cw (q j) (d j) (u j) := rfl
    have : D 0 (G j).a e = cw (q j) (d j) (deriv (u j)) e := by rw [ga]; generalize u j = U at t ⊢; exact (cw_t (q := q j) (d := d j) (φ := U) (φ' := deriv U) t).v
    have t0 : deriv (u j) 0 = B j := by show deriv (tone (w j) (A j) (B j)) 0 = B j; rw [tone_d (w0 j).ne']; simp [tone]
    rw [this, LCC9.cw, e0, t0]
  · show |∑ j, cw (q j) (d j) (u j) e| ≤ _
    refine (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun j _ => ?_)
    rw [LCC9.cw, abs_mul]
    exact (mul_le_of_le_one_right (abs_nonneg _) (Real.abs_cos_le_one _)).trans (uT j _)
  · choose M hM using fun j => go_bound (k := k) (c := c) (lam := lam) (b := b) (q := q j) (d := d j) (uT j)
    exact ⟨∑ j, M j, heap_bound hM⟩
end
end LCC10
