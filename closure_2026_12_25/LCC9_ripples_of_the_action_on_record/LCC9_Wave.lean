import LCC9_Law
import LCC4_Cos
/-! Waves: Q7 with a potential that is smooth in time, the frozen Q7 false in a corner, Q8, F2 to F5. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC9
open LCC1 LCC2 LCC3
open LCC4 (HasD phL ph_cd qs qs0 qsi)

/-! ### slopes of waves -/
section
variable {q : Space} {d : ℝ} {φ φ' : ℝ → ℝ} {e : Event}

lemma cw_D (c : Fin 4) (e : Event) : HasD c (fun z => Real.cos (phase q z + d)) (-(qs q c * Real.sin (phase q e + d))) e := by
  obtain ⟨h, h'⟩ : HasFDerivAt (phase q) (phL q) e ∧ phL q (Pi.single c 1) = qs q c := LCC4.ph_D c e
  have k := (h.add_const d).cos
  refine ⟨k.differentiableAt, ?_⟩
  unfold D; erw [k.fderiv]; simp [h']; ring
lemma sw_D (c : Fin 4) (e : Event) : HasD c (fun z => Real.sin (phase q z + d)) (qs q c * Real.cos (phase q e + d)) e := by
  obtain ⟨h, h'⟩ : HasFDerivAt (phase q) (phL q) e ∧ phL q (Pi.single c 1) = qs q c := LCC4.ph_D c e
  have k := (h.add_const d).sin
  refine ⟨k.differentiableAt, ?_⟩
  unfold D; erw [k.fderiv]; simp [h']; ring

/-- height in time, cosine or sine in space -/
noncomputable def cw (q : Space) (d : ℝ) (φ : ℝ → ℝ) (e : Event) : ℝ := φ (e 0) * Real.cos (phase q e + d)
noncomputable def sw (q : Space) (d : ℝ) (φ : ℝ → ℝ) (e : Event) : ℝ := φ (e 0) * Real.sin (phase q e + d)

lemma cw_t (h : HasDerivAt φ (φ' (e 0)) (e 0)) : HasD 0 (cw q d φ) (cw q d φ' e) e := by
  have k := HasD.tm h (cw_D (q := q) (d := d) 0 e)
  refine ⟨k.d, k.v.trans ?_⟩; simp [cw, qs0]
lemma cw_x (h : DifferentiableAt ℝ φ (e 0)) (i : Fin 3) : HasD i.succ (cw q d φ) (-(q i) * sw q d φ e) e := by
  have k := HasD.tm h.hasDerivAt (cw_D (q := q) (d := d) i.succ e)
  refine ⟨k.d, k.v.trans ?_⟩; simp [sw, qsi, Fin.succ_ne_zero]; ring
lemma sw_t (h : HasDerivAt φ (φ' (e 0)) (e 0)) : HasD 0 (sw q d φ) (sw q d φ' e) e := by
  have k := HasD.tm h (sw_D (q := q) (d := d) 0 e)
  refine ⟨k.d, k.v.trans ?_⟩; simp [sw, qs0]
lemma sw_x (h : DifferentiableAt ℝ φ (e 0)) (i : Fin 3) : HasD i.succ (sw q d φ) (q i * cw q d φ e) e := by
  have k := HasD.tm h.hasDerivAt (sw_D (q := q) (d := d) i.succ e)
  refine ⟨k.d, k.v.trans ?_⟩; simp [cw, qsi, Fin.succ_ne_zero]; ring
end

/-- what holds at the times of an open J holds near by -/
lemma near {J : Set ℝ} (hJ : IsOpen J) {F F' : Event → ℝ} (h : ∀ e, e 0 ∈ J → F e = F' e) {e : Event} (he : e 0 ∈ J) (c : Fin 4) : D c F e = D c F' e := by
  have : F =ᶠ[𝓝 e] F' := by filter_upwards [(LCC3.slab hJ).mem_nhds he] with z hz using h z hz
  unfold D; rw [this.fderiv_eq]

lemma cw_lap {J : Set ℝ} (hJ : IsOpen J) {q : Space} {d : ℝ} {φ : ℝ → ℝ} (h : ∀ t ∈ J, DifferentiableAt ℝ φ t) {F : Event → ℝ} (hF : ∀ e, e 0 ∈ J → F e = cw q d φ e) (i j : Fin 3) :
    ∀ e, e 0 ∈ J → D i.succ (D j.succ F) e = -(q i * q j) * cw q d φ e := fun e he => by
  have a : ∀ e, e 0 ∈ J → D j.succ F e = -(q j) * sw q d φ e := fun e he => by rw [near hJ hF he, (cw_x (h _ he) j).v]
  rw [near hJ a he, ((sw_x (h _ he) i).cmul (-(q j))).v]; ring

lemma sumsq (q : Space) : ∑ i : Fin 3, q i * q i = ‖q‖ ^ 2 := by rw [EuclideanSpace.norm_sq_eq]; exact Finset.sum_congr rfl fun i _ => by rw [Real.norm_eq_abs, sq_abs, sq]
lemma dot (x y : Space) : ⟪x, y⟫ = ∑ i : Fin 3, x i * y i := by simp [PiLp.inner_apply, mul_comm]

section
variable {J : Set ℝ} (hJ : IsOpen J) {q : Space} {d : ℝ} {φ : ℝ → ℝ} (h : ∀ t ∈ J, DifferentiableAt ℝ φ t) {F : Event → ℝ} (hF : ∀ e, e 0 ∈ J → F e = cw q d φ e)
include hJ h hF
lemma cw_lap3 : ∀ e, e 0 ∈ J → lap F e = -(‖q‖ ^ 2) * cw q d φ e := fun e he => by
  unfold lap; simp only [cw_lap hJ h hF _ _ e he, ← Finset.sum_mul, Finset.sum_neg_distrib, sumsq]
lemma cw_lapB (b : Space) : ∀ e, e 0 ∈ J → lapB b F e = -(⟪q, dir b⟫ ^ 2) * cw q d φ e := fun e he => by
  unfold lapB; simp only [cw_lap hJ h hF _ _ e he, dot, Fin.sum_univ_three]; ring
lemma cw_lap6 : ∀ e, e 0 ∈ J → lap (lap F) e = ‖q‖ ^ 4 * cw q d φ e := fun e he => by
  have k : ∀ e, e 0 ∈ J → lap F e = cw q d (fun t => -(‖q‖ ^ 2) * φ t) e := fun e he => by rw [cw_lap3 hJ h hF e he]; unfold cw; ring
  rw [cw_lap3 hJ (fun t ht => (h t ht).const_mul _) k e he]; unfold cw; ring
end

/-- an event at the time t with a given phase -/
lemma find {q : Space} (hq : q ≠ 0) (d θ t : ℝ) : ∃ e : Event, e 0 = t ∧ phase q e + d = θ :=
  ⟨LCC4.pt q (θ - d) t, rfl, by have := LCC4.pt_ph hq (θ - d) t; unfold LCC4.phase at this; unfold phase; rw [this]; ring⟩

/-! ### what the equations say of a wave -/
section
variable (c : Par) (lam : ℝ) (b q : Space)
/-- lam/(8 pi G) -/
noncomputable def kk : ℝ := lam / (8 * Real.pi * c.G)
/-- the sum that sets the height of the flux along the push -/
noncomputable def big : ℝ := stiff c ‖b‖ * side b q + ‖b‖ / carry c ‖b‖ * ⟪q, dir b⟫ ^ 2

variable {c lam b q}
lemma big_pos (hb : b ≠ 0) (hs : 0 < side b q) : 0 < big c b q := by
  have := div_pos (nb hb) (carry_pos c (nb hb)); have := stiff_pos c ‖b‖; unfold big; positivity
lemma om2_eq (hb : b ≠ 0) (hs : 0 < side b q) :
    om2 c lam b q = big c b q * (carry c ‖b‖ * ‖b‖ * side b q + kk c lam * ‖q‖ ^ 4) / (‖b‖ ^ 2 * side b q) := by
  have h1 := nb hb; have h2 := carry_pos c (nb hb); have h3 := stiff_pos c ‖b‖; obtain ⟨_, _, _, _, _⟩ := pars c
  unfold om2 big kk; field_simp; ring
lemma om2_pos (hl : 0 ≤ lam) (hb : b ≠ 0) (hs : 0 < side b q) : 0 < om2 c lam b q := by
  have h1 := nb hb; have h2 := carry_pos c (nb hb); have h3 := stiff_pos c ‖b‖; obtain ⟨_, _, _, _, _⟩ := pars c
  unfold om2; positivity
lemma side_ne (hs : 0 < side b q) : q ≠ 0 := fun h => by simp [side, h] at hs

variable {J : Set ℝ} {d : ℝ} {u v : ℝ → ℝ} {h : ℝ → Space} {G : Rip}

lemma h_i {J : Set ℝ} {h : ℝ → Space} (hh : ∀ t ∈ J, ContDiffAt ℝ ∞ h t) (i : Fin 3) : ∀ t ∈ J, DifferentiableAt ℝ (fun t => h t i) t := fun t ht =>
  (EuclideanSpace.proj i : Space →L[ℝ] ℝ).differentiableAt.comp t ((hh t ht).differentiableAt (by simp))
lemma h_n {J : Set ℝ} {h : ℝ → Space} (hh : ∀ t ∈ J, ContDiffAt ℝ ∞ h t) (n : Space) : ∀ t ∈ J, DifferentiableAt ℝ (fun t => ⟪h t, n⟫) t := fun t ht =>
  ((hh t ht).differentiableAt (by simp)).inner ℝ (differentiableAt_const n)

lemma charge_wave (hJ : IsOpen J) (hq : q ≠ 0) (W : Wave J q d u v h G) (H : ∀ e, e 0 ∈ J → spread G.P e = 0) : ∀ t ∈ J, ⟪q, h t⟫ = 0 := fun t ht => by
  obtain ⟨e, e0, ph⟩ := find hq d (Real.pi / 2) t
  have he : e 0 ∈ J := e0 ▸ ht
  have k := H e he
  have p : ∀ i : Fin 3, D i.succ (fun z => G.P z i) e = -(q i) * h t i := fun i => by
    rw [near hJ (F' := cw q d fun t => h t i) (fun z hz => by rw [W.P z hz]; simp [cw]; ring) he, (cw_x (h_i W.h2 i _ he) i).v, sw, ph, e0, Real.sin_pi_div_two, mul_one]
  unfold spread at k; simp only [p, neg_mul, Finset.sum_neg_distrib, neg_eq_zero] at k
  rw [dot]; exact k

/-- the slope of the potential: along q, whatever the potential does in time -/
lemma pot_wave (hJ : IsOpen J) (W : Wave J q d u v h G) {e : Event} (he : e 0 ∈ J) (ph : phase q e + d = 0) :
    ∃ γ : ℝ, (DifferentiableAt ℝ v (e 0) → γ = v (e 0)) ∧ grad G.Y e = γ • q := by
  have en : ∀ i : Fin 3, D i.succ G.Y e = D i.succ (sw q d v) e := fun i => near hJ (fun z hz => W.Y z hz) he i.succ
  by_cases hd : DifferentiableAt ℝ (sw q d v) e
  · refine ⟨v (e 0), fun _ => rfl, ?_⟩
    ext i
    have l : HasDerivAt (fun s : ℝ => sw q d v (e + s • Pi.single i.succ 1)) (D i.succ (sw q d v) e) 0 := by
      have a : HasDerivAt (fun s : ℝ => e + s • (Pi.single i.succ 1 : Event)) (Pi.single i.succ 1) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single i.succ 1 : Event)).const_add e
      have b : HasFDerivAt (sw q d v) (fderiv ℝ (sw q d v) e) (e + (0 : ℝ) • (Pi.single i.succ 1 : Event)) := by simpa using hd.hasFDerivAt
      exact b.comp_hasDerivAt (0 : ℝ) a
    have pl : ∀ s : ℝ, phase q (e + s • Pi.single i.succ 1) = phase q e + s * q i := fun s => by
      simp only [phase, Pi.add_apply, Pi.smul_apply, smul_eq_mul, Pi.single_apply, Fin.succ_inj, mul_add, Finset.sum_add_distrib]; simp; ring
    have r : HasDerivAt (fun s : ℝ => sw q d v (e + s • Pi.single i.succ 1)) (v (e 0) * q i) 0 := by
      have e1 : (fun s : ℝ => sw q d v (e + s • Pi.single i.succ 1)) = fun s => v (e 0) * Real.sin (s * q i) := by
        funext s; unfold sw; rw [pl, add_right_comm, ph, zero_add]; simp [(Fin.succ_ne_zero _).symm]
      rw [e1]
      have := (((hasDerivAt_id (0 : ℝ)).mul_const (q i)).sin).const_mul (v (e 0))
      simpa using this
    simp only [grad, PiLp.smul_apply, smul_eq_mul]; rw [en, l.unique r]
  · refine ⟨0, fun hv => absurd ?_ hd, ?_⟩
    · exact (sw_t (q := q) (d := d) (φ' := deriv v) hv.hasDerivAt).d
    · ext i; simp only [grad, zero_smul, PiLp.zero_apply]; rw [en]; unfold D; rw [fderiv_zero_of_not_differentiableAt hd]; rfl

lemma push_wave (hJ : IsOpen J) (hq : q ≠ 0) (W : Wave J q d u v h G) (O : Obeys c lam b J G) : ∀ t ∈ J, ∃ γ : ℝ, (DifferentiableAt ℝ v t → γ = v t) ∧
    γ • q = (‖b‖ * deriv u t + stiff c ‖b‖ * ⟪h t, dir b⟫) • dir b + (‖b‖ / carry c ‖b‖) • (h t - ⟪h t, dir b⟫ • dir b) := fun t ht => by
  obtain ⟨e, e0, ph⟩ := find hq d 0 t
  have he : e 0 ∈ J := e0 ▸ ht
  obtain ⟨γ, g1, g2⟩ := pot_wave hJ W he ph
  refine ⟨γ, e0 ▸ g1, ?_⟩
  have T0 : D 0 G.T e = deriv u t := by
    rw [near hJ W.T he]
    have := (cw_t (q := q) (d := d) (φ' := deriv u) ((W.u2 _ he).differentiableAt (by simp)).hasDerivAt).v
    unfold cw at this; rw [this, ph, e0, Real.cos_zero, mul_one]
  have P0 : G.P e = h t := by rw [W.P e he, ph, e0, Real.cos_zero, one_smul]
  rw [← g2, O.push e he, T0, P0]

lemma clock_wave (hJ : IsOpen J) (hq : q ≠ 0) (W : Wave J q d u v h G) (O : Obeys c lam b J G) : ∀ t ∈ J,
    ‖b‖ * deriv (fun t => ⟪h t, dir b⟫) t = (carry c ‖b‖ * ‖b‖ * side b q + kk c lam * ‖q‖ ^ 4) * u t := fun t ht => by
  obtain ⟨e, e0, ph⟩ := find hq d 0 t
  have he : e 0 ∈ J := e0 ▸ ht
  have du : ∀ t ∈ J, DifferentiableAt ℝ u t := fun t ht => (W.u2 t ht).differentiableAt (by simp)
  have k := O.clock e he
  have a : D 0 (fun z => ⟪G.P z, dir b⟫) e = deriv (fun t => ⟪h t, dir b⟫) t := by
    rw [near hJ (F' := cw q d fun t => ⟪h t, dir b⟫) (fun z hz => by rw [W.P z hz, real_inner_smul_left]; unfold cw; ring) he,
      (cw_t (φ' := deriv fun t => ⟪h t, dir b⟫) (h_n W.h2 (dir b) _ he).hasDerivAt).v, cw, ph, e0, Real.cos_zero, mul_one]
  have hT : ∀ e, e 0 ∈ J → G.T e = cw q d u e := W.T
  have cu : cw q d u e = u t := by unfold cw; rw [ph, e0, Real.cos_zero, mul_one]
  rw [a, cw_lap3 hJ du hT e he, cw_lapB hJ du hT b e he, cw_lap6 hJ du hT e he, cu] at k
  unfold side kk; linarith

/-- height of the flux along the push, from the clock's rate -/
lemma height (hJ : IsOpen J) (hb : b ≠ 0) (hq : q ≠ 0) (W : Wave J q d u v h G) (O : Obeys c lam b J G) : ∀ t ∈ J, big c b q * ⟪h t, dir b⟫ = -(‖b‖ * side b q) * deriv u t := fun t ht => by
  obtain ⟨γ, _, g⟩ := push_wave hJ hq W O t ht
  have ch := charge_wave hJ hq W O.charge t ht
  have a := congrArg (fun x : Space => ⟪x, dir b⟫) g
  have b' := congrArg (fun x : Space => ⟪q, x⟫) g
  simp only [inner_add_left, inner_sub_left, inner_add_right, inner_sub_right, real_inner_smul_left, real_inner_smul_right, ch, real_inner_self_eq_norm_sq, dir_norm hb, one_pow, mul_one] at a b'
  unfold big side
  generalize ⟪q, dir b⟫ = k at *; generalize ⟪h t, dir b⟫ = x at *; generalize ‖b‖ / carry c ‖b‖ = r at *; generalize stiff c ‖b‖ = K at *
  have a' : γ * k = ‖b‖ * deriv u t + K * x := by linarith
  have e : γ * ‖q‖ ^ 2 = γ * k * k - r * (x * k) := by rw [b', a']; ring
  linear_combination k * e - (‖q‖ ^ 2 - k ^ 2) * a'

end
end LCC9
