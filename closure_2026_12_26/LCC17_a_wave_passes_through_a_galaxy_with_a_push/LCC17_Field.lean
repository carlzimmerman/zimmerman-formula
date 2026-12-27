import LCC17_Tame
/-! A wave in space and time: a swing for every w, all added up, times a function of the distance squared, times a power of the place. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near)
open LCC10 (hmul)
/-- the edges, and the middle -/
def N0 : Set ℝ := insert 0 Zs
def Z0 : Set Space := Sh N0
lemma N0_co : N0.Countable := Zs_co.insert 0
lemma N0_cl : IsClosed N0 := by unfold N0; rw [Set.insert_eq]; exact isClosed_singleton.union Zs_cl
lemma Z0_cl : IsClosed Z0 := N0_cl.preimage (by fun_prop)
lemma Z0_null : volume Z0 = 0 := rnd_null N0_co
lemma gz_Z0 : gz ⊆ Z0 := fun _ h => Or.inr h
section
variable {e : Event}
lemma off_U : place e ∉ Z0 ↔ far2 e ∈ Uo := by
  constructor
  · intro h; exact ⟨lt_of_le_of_ne (sq_nonneg _) fun k => h (Or.inl k.symm), fun k => h (Or.inr k)⟩
  · rintro ⟨a, b⟩ (h | h)
    · exact absurd h (ne_of_gt a)
    · exact b h
lemma off_0 (h : place e ∉ Z0) : place e ≠ 0 := fun k => h (Or.inl (by simp [k]))
lemma far0 (h : place e ≠ 0) : 0 < far2 e := by have := norm_pos_iff.2 h; unfold far2; positivity
lemma far_n (e : Event) : ‖place e‖ ^ 2 = far2 e := rfl
lemma pl_ct : Continuous place := place_cd.continuous
lemma far_ct : Continuous far2 := far2_cd.continuous
end
/-! ### powers of the place -/
/-- no more than a number times the distance to the power d; its slopes one power less -/
structure Pol (d : ℕ) (P : Event → ℝ) : Prop where
  cd : ∀ e, place e ≠ 0 → ContDiffAt ℝ ∞ P e
  st : ∀ e e', place e = place e' → P e = P e'
  bd : ∃ C, 0 ≤ C ∧ (∀ e, |P e| ≤ C * ‖place e‖ ^ d) ∧ ∀ e, place e ≠ 0 → ∀ c, |D c P e| * ‖place e‖ ≤ C * ‖place e‖ ^ d
namespace Pol
variable {d d' : ℕ} {P Q : Event → ℝ}
lemma df (h : Pol d P) {e : Event} (he : place e ≠ 0) (c : Fin 4) : HasD c P (D c P e) e := ⟨(h.cd e he).differentiableAt (by simp), rfl⟩
lemma congr (h : Pol d P) (k : ∀ e, Q e = P e) : Pol d Q := by rwa [show Q = P from funext k]
lemma add (h : Pol d P) (h' : Pol d Q) : Pol d fun e => P e + Q e := by
  obtain ⟨C, C0, a, b⟩ := h.bd; obtain ⟨C', C0', a', b'⟩ := h'.bd
  refine ⟨fun e he => (h.cd e he).add (h'.cd e he), fun e e' k => by rw [h.st e e' k, h'.st e e' k], C + C', by positivity, fun e => ?_, fun e he c => ?_⟩
  · refine (abs_add_le _ _).trans ?_; have := a e; have := a' e; linarith
  · rw [((h.df he c).add (h'.df he c)).v]
    have := mul_le_mul_of_nonneg_right (abs_add_le (D c P e) (D c Q e)) (norm_nonneg (place e)); have := b e he c; have := b' e he c; linarith
lemma cmul (q : ℝ) (h : Pol d P) : Pol d fun e => q * P e := by
  obtain ⟨C, C0, a, b⟩ := h.bd
  refine ⟨fun e he => contDiffAt_const.mul (h.cd e he), fun e e' k => by rw [h.st e e' k], |q| * C, by positivity, fun e => ?_, fun e he c => ?_⟩
  · rw [abs_mul, mul_assoc]; exact mul_le_mul_of_nonneg_left (a e) (abs_nonneg _)
  · rw [((h.df he c).cmul q).v, abs_mul, mul_assoc, mul_assoc]; exact mul_le_mul_of_nonneg_left (b e he c) (abs_nonneg _)
lemma mul (h : Pol d P) (h' : Pol d' Q) : Pol (d + d') fun e => P e * Q e := by
  obtain ⟨C, C0, a, b⟩ := h.bd; obtain ⟨C', C0', a', b'⟩ := h'.bd
  refine ⟨fun e he => (h.cd e he).mul (h'.cd e he), fun e e' k => by rw [h.st e e' k, h'.st e e' k], 2 * (C * C'), by positivity, fun e => ?_, fun e he c => ?_⟩
  · rw [abs_mul, pow_add]
    have := mul_le_mul (a e) (a' e) (abs_nonneg _) (by positivity)
    have : 0 ≤ C * C' * (‖place e‖ ^ d * ‖place e‖ ^ d') := by positivity
    linarith
  · rw [(hmul (h.df he c) (h'.df he c)).v, pow_add]
    have k1 := mul_le_mul (b e he c) (a' e) (abs_nonneg _) (by positivity)
    have k2 := mul_le_mul (a e) (b' e he c) (by positivity) (by positivity)
    have k3 := mul_le_mul_of_nonneg_right (abs_add_le (P e * D c Q e) (D c P e * Q e)) (norm_nonneg (place e))
    rw [abs_mul, abs_mul] at k3
    generalize ‖place e‖ ^ d = s at *; generalize ‖place e‖ ^ d' = s' at *
    linarith
lemma const (q : ℝ) : Pol 0 fun _ => q := ⟨fun _ _ => contDiffAt_const, fun _ _ _ => rfl, |q|, abs_nonneg _, fun e => by simp, fun e _ c => by rw [(HasD.const q).v]; simp⟩
lemma of_x (l : Fin 3) : Pol 1 fun e => place e l := by
  refine ⟨fun e _ => (show ContDiff ℝ ∞ fun e : Event => e l.succ by fun_prop).contDiffAt, fun e e' k => by rw [k], 1, zero_le_one, fun e => ?_, fun e _ c => ?_⟩
  · have := EuclideanSpace.norm_eq (place e); have k : |place e l| ≤ ‖place e‖ := PiLp.norm_apply_le (place e) l; simpa using k
  · change |D c (fun z : Event => z l.succ) e| * _ ≤ _; rw [(co c l.succ e).v]; split_ifs <;> simp
/-- over the distance squared -/
lemma quo (h : Pol (d + 2) P) : Pol d fun e => P e / far2 e := by
  obtain ⟨C, C0, a, b⟩ := h.bd
  refine ⟨fun e he => (h.cd e he).div far2_cd.contDiffAt (far0 he).ne', fun e e' k => by rw [h.st e e' k]; unfold far2; rw [k], 3 * C, by positivity, fun e => ?_, fun e he c => ?_⟩
  · rcases eq_or_ne (place e) 0 with k | k
    · have : far2 e = 0 := by unfold far2; simp [k]
      rw [this, div_zero, abs_zero]; positivity
    · rw [abs_div, abs_of_pos (far0 k), div_le_iff₀ (far0 k)]
      have := a e; have : 0 ≤ C * ‖place e‖ ^ (d + 2) := by positivity
      calc _ ≤ 3 * (C * ‖place e‖ ^ (d + 2)) := by linarith
        _ = _ := by rw [pow_add, far_n]; ring
  · set r := ‖place e‖ with hr
    have r0 : 0 < r := norm_pos_iff.2 he
    have F : HasD c far2 (D c far2 e) e := .of far2_cd.contDiffAt
    have Fb : |D c far2 e| ≤ 2 * r := by
      refine Fin.cases ?_ (fun i => ?_) c
      · rw [(far2_D0 e).v, abs_zero]; positivity
      · rw [(far2_D i e).v, abs_mul, abs_two]; have k : |place e i| ≤ ‖place e‖ := PiLp.norm_apply_le (place e) i; linarith
    have I := HasD.fn F (hasDerivAt_inv (far0 he).ne')
    have K := hmul (h.df he c) I
    have e1 : D c (fun e => P e / far2 e) e = D c P e * (far2 e)⁻¹ + P e * (-(far2 e ^ 2)⁻¹ * D c far2 e) := by simp only [div_eq_mul_inv]; rw [K.v]; ring
    rw [e1, show far2 e = r ^ 2 from rfl]
    have x1 := b e he c; have x2 := a e
    rw [show D c P e * (r ^ 2)⁻¹ + P e * (-((r ^ 2) ^ 2)⁻¹ * D c far2 e) = (D c P e * r ^ 2 - P e * D c far2 e) / r ^ 4 by field_simp; ring, abs_div, abs_of_pos (by positivity : 0 < r ^ 4), div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
    have t : |D c P e * r ^ 2 - P e * D c far2 e| ≤ |D c P e| * r ^ 2 + |P e| * (2 * r) := by
      refine (abs_sub _ _).trans (add_le_add (by rw [abs_mul, abs_of_pos (by positivity : 0 < r ^ 2)]) ?_)
      rw [abs_mul]; exact mul_le_mul_of_nonneg_left Fb (abs_nonneg _)
    have x3 := mul_le_mul_of_nonneg_right x1 (by positivity : 0 ≤ r ^ 2); have x4 := mul_le_mul_of_nonneg_right x2 (by positivity : 0 ≤ 2 * r ^ 2)
    calc _ ≤ (|D c P e| * r ^ 2 + |P e| * (2 * r)) * r := mul_le_mul_of_nonneg_right t r0.le
      _ = |D c P e| * r * r ^ 2 + |P e| * (2 * r ^ 2) := by ring
      _ ≤ C * r ^ (d + 2) * r ^ 2 + C * r ^ (d + 2) * (2 * r ^ 2) := by linarith
      _ = _ := by ring
end Pol
/-! ### the wave -/
/-- the swings times V, added up, times P -/
noncomputable def Wv (V : ℝ → Al) (P : Event → ℝ) (n : ℕ) (e : Event) : ℝ := sw (Tn n (e 0) * V (far2 e)) * P e
section
variable {V : ℝ → Al} {P : Event → ℝ} {d : ℕ} {e : Event} {n : ℕ}
lemma t0 (e : Event) : HasFDerivAt (fun e : Event => e 0) (ContinuousLinearMap.proj 0 : Event →L[ℝ] ℝ) e := (ContinuousLinearMap.proj 0 : Event →L[ℝ] ℝ).hasFDerivAt
lemma sw_b (n : ℕ) (t : ℝ) (g : Al) : |sw (Tn n t * g)| ≤ 2 ^ n * ‖g‖ := (sw_le _).trans ((norm_mul_le _ _).trans (mul_le_mul_of_nonneg_right (Tn_n n t) (norm_nonneg _)))
lemma qw_cd (n : ℕ) (hV : ContDiffAt ℝ ∞ V (far2 e)) : ContDiffAt ℝ ∞ (fun e => sw (Tn n (e 0) * V (far2 e))) e := by
  have a : ContDiffAt ℝ ∞ (fun e : Event => Tn n (e 0)) e := (Tn_cd n).contDiffAt.comp (g := Tn n) (f := fun e : Event => e 0) e (show ContDiff ℝ ∞ fun e : Event => e 0 by fun_prop).contDiffAt
  have b : ContDiffAt ℝ ∞ (fun e : Event => V (far2 e)) e := ContDiffAt.comp (g := V) (f := far2) e hV far2_cd.contDiffAt
  exact sw.contDiff.contDiffAt.comp e (a.mul b)
/-- how a sum of swings changes in time and in place -/
lemma qw_D (n : ℕ) {V' : Al} (hV : HasDerivAt V V' (far2 e)) (c : Fin 4) : HasD c (fun e => sw (Tn n (e 0) * V (far2 e))) (Fin.cases (sw (Tn (n + 1) (e 0) * V (far2 e))) (fun i => 2 * place e i * sw (Tn n (e 0) * V')) c) e := by
  have a : HasFDerivAt (fun e : Event => Tn n (e 0)) ((ContinuousLinearMap.proj 0 : Event →L[ℝ] ℝ).smulRight (Tn (n + 1) (e 0))) e := (HasFDerivAt.comp (g := Tn n) (f := fun e : Event => e 0) e (Tn_d n (e 0)).hasFDerivAt (t0 e)).congr_fderiv (ContinuousLinearMap.ext fun v => rfl)
  have b : HasFDerivAt (fun e : Event => V (far2 e)) ((fderiv ℝ far2 e).smulRight V') e := (HasFDerivAt.comp (g := V) (f := far2) e hV.hasFDerivAt (far2_cd.differentiable (by simp) e).hasFDerivAt).congr_fderiv (ContinuousLinearMap.ext fun v => rfl)
  have k := sw.hasFDerivAt.comp e (a.mul' b)
  refine ⟨k.differentiableAt, ?_⟩
  unfold LCC2.D; erw [k.fderiv]
  change sw (Tn n (e 0) * (fderiv ℝ far2 e (Pi.single c 1) • V') + ((Pi.single c 1 : Event) 0 • Tn (n + 1) (e 0)) * V (far2 e)) = _
  refine Fin.cases ?_ (fun i => ?_) c
  · have := (far2_D0 e).v; unfold LCC2.D at this; rw [this]; simp
  · have := (far2_D i e).v; unfold LCC2.D at this; rw [this, Pi.single_eq_of_ne (Fin.succ_ne_zero i).symm, zero_smul, zero_mul, add_zero, mul_smul_comm, map_smul]; rfl
lemma Wv_cd (n : ℕ) (hV : Tame V) (hP : Pol d P) (h : place e ∉ Z0) : ContDiffAt ℝ ∞ (Wv V P n) e := (qw_cd n (hV.cd _ (off_U.1 h))).mul (hP.cd e (off_0 h))
lemma Wv_b (n : ℕ) (hV : Bn V) (hP : Pol (d + 1) P) (R : ℝ) : ∃ C, 0 ≤ C ∧ ∀ e, ‖place e‖ ≤ R → |Wv V P n e| ≤ C * ‖place e‖ := by
  obtain ⟨C, C0, hC⟩ := hV (R ^ 2); obtain ⟨C', C0', hP', -⟩ := hP.bd
  refine ⟨2 ^ n * C * (C' * |R| ^ d), by positivity, fun e he => ?_⟩
  have r := norm_nonneg (place e)
  rcases eq_or_ne (place e) 0 with k | k
  · have : P e = 0 := abs_nonpos_iff.1 ((hP' e).trans (by simp [k]))
    unfold Wv; rw [this, mul_zero, abs_zero]; positivity
  · unfold Wv; rw [abs_mul]
    have a := (sw_b n (e 0) (V (far2 e))).trans (mul_le_mul_of_nonneg_left (hC _ (far0 k) (pow_le_pow_left₀ r he 2)) (by positivity))
    have b := hP' e
    have c : ‖place e‖ ^ d ≤ |R| ^ d := pow_le_pow_left₀ r (he.trans (le_abs_self _)) d
    calc _ ≤ 2 ^ n * C * (C' * ‖place e‖ ^ (d + 1)) := mul_le_mul a b (abs_nonneg _) (by positivity)
      _ = 2 ^ n * C * (C' * ‖place e‖ ^ d) * ‖place e‖ := by ring
      _ ≤ _ := by gcongr
lemma Wv_ct (n : ℕ) (hV : Tame V) (hP : Pol (d + 1) P) : Continuous (Wv V P n) := continuous_iff_continuousAt.2 fun e => by
  rcases eq_or_ne (place e) 0 with k | k
  · obtain ⟨C, C0, hC⟩ := Wv_b n hV.b0 hP 1
    have z : Wv V P n e = 0 := abs_nonpos_iff.1 ((hC e (by simp [k])).trans (by simp [k]))
    unfold ContinuousAt; rw [z]
    refine squeeze_zero_norm' (a := fun e => C * ‖place e‖) ?_ ?_
    · have : ∀ᶠ y in 𝓝 e, ‖place y‖ < 1 := pl_ct.norm.continuousAt.eventually (gt_mem_nhds (by simp [k]))
      filter_upwards [this] with y hy; exact hC y hy.le
    · have : Tendsto (fun e => C * ‖place e‖) (𝓝 e) (𝓝 (C * ‖place e‖)) := (continuous_const.mul pl_ct.norm).tendsto e
      simpa [k] using this
  · have a : ContinuousAt (fun e : Event => V (far2 e)) e := ContinuousAt.comp (g := V) (f := far2) (x := e) (hV.ct.continuousAt (Ioi_mem_nhds (far0 k))) far_ct.continuousAt
    have b : ContinuousAt (fun e : Event => Tn n (e 0)) e := ((Tn_ct n).comp (continuous_apply 0)).continuousAt
    exact (sw.continuous.continuousAt.comp (b.mul a)).mul (hP.cd e k).continuousAt
/-- its slopes, off the edges -/
lemma Wv_D (n : ℕ) {V' : Al} (hV : HasDerivAt V V' (far2 e)) (hP : Pol d P) (h : place e ≠ 0) (c : Fin 4) :
    HasD c (Wv V P n) (Fin.cases (Wv V P (n + 1) e) (fun i => sw (Tn n (e 0) * V (far2 e)) * D i.succ P e + sw (Tn n (e 0) * V') * (2 * place e i * P e)) c) e := by
  have k := hmul (qw_D n hV c) (hP.df h c)
  refine ⟨k.d, k.v.trans ?_⟩
  refine Fin.cases ?_ (fun i => ?_) c
  · have z : D 0 P e = 0 := by
      have a := (hP.df h 0).d.hasFDerivAt
      have l : HasDerivAt (fun s : ℝ => e + s • (Pi.single 0 1 : Event)) (Pi.single 0 1) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single 0 1 : Event)).const_add e
      have b := HasFDerivAt.comp_hasDerivAt (l := P) (f := fun s : ℝ => e + s • (Pi.single 0 1 : Event)) (0 : ℝ) (by simpa using a) l
      have q : (P ∘ fun s : ℝ => e + s • (Pi.single 0 1 : Event)) = fun _ => P e := funext fun s => hP.st _ _ (by ext i; change e i.succ + s * (Pi.single 0 1 : Event) i.succ = e i.succ; simp)
      rw [q] at b; exact b.unique (hasDerivAt_const _ _)
    simp only [Fin.cases_zero]; rw [z]; unfold Wv; ring
  · simp only [Fin.cases_succ]; ring
lemma Wv_sb (n : ℕ) (hV : Tame V) (hP : Pol (d + 1) P) (e0 : Event) : ∃ B, ∀ᶠ e in 𝓝 e0, place e ∉ Z0 → ∀ c, |D c (Wv V P n) e| ≤ B := by
  set R := ‖place e0‖ + 1
  obtain ⟨T, bT, dT⟩ := hV.b1
  obtain ⟨C1, c1, h1⟩ := Wv_b (n + 1) hV.b0 hP R
  obtain ⟨C2, c2, h2⟩ := hV.b0 (R ^ 2); obtain ⟨C3, c3, h3⟩ := bT (R ^ 2); obtain ⟨C4, c4, h4, h5⟩ := hP.bd
  have R0 : 0 ≤ R := by positivity
  refine ⟨C1 * R + 2 ^ n * C2 * (C4 * R ^ d) + 2 ^ n * C3 * (2 * C4 * R ^ d), ?_⟩
  have o : ∀ᶠ e in 𝓝 e0, ‖place e‖ < R := pl_ct.norm.continuousAt.eventually (gt_mem_nhds (lt_add_one _))
  filter_upwards [o] with e he hz
  have hU := off_U.1 hz; have h0 := off_0 hz
  have r0 : 0 < ‖place e‖ := norm_pos_iff.2 h0
  have hR : far2 e ≤ R ^ 2 := pow_le_pow_left₀ r0.le he.le 2
  have hd : ‖place e‖ ^ d ≤ R ^ d := pow_le_pow_left₀ r0.le he.le d
  have p1 : 0 ≤ C1 * R := by positivity
  have p2 : 0 ≤ 2 ^ n * C2 * (C4 * R ^ d) := by positivity
  have p3 : 0 ≤ 2 ^ n * C3 * (2 * C4 * R ^ d) := by positivity
  intro c; rw [(Wv_D n (dT _ hU) hP h0 c).v]
  refine Fin.cases ?_ (fun i => ?_) c
  · refine (h1 e he.le).trans ((mul_le_mul_of_nonneg_left he.le c1).trans ?_); linarith
  · have a1 : |D i.succ P e| ≤ C4 * R ^ d := by
      have := h5 e h0 i.succ; rw [pow_succ, ← mul_assoc] at this
      exact (le_of_mul_le_mul_right this r0).trans (mul_le_mul_of_nonneg_left hd c4)
    have a2 := (sw_b n (e 0) (V (far2 e))).trans (mul_le_mul_of_nonneg_left (h2 _ hU.1 hR) (by positivity))
    have a3 : |sw (Tn n (e 0) * ((far2 e)⁻¹ • T (far2 e))) * (2 * place e i * P e)| ≤ 2 ^ n * C3 * (2 * C4 * R ^ d) := by
      rw [mul_smul_comm, map_smul, smul_eq_mul, abs_mul, abs_mul, abs_inv, abs_of_pos hU.1, abs_mul, abs_mul, abs_two]
      have x1 := (sw_b n (e 0) (T (far2 e))).trans (mul_le_mul_of_nonneg_left (h3 _ hU.1 hR) (by positivity))
      have x2 : |place e i| ≤ ‖place e‖ := PiLp.norm_apply_le (place e) i
      have x3 := h4 e
      rw [mul_assoc, inv_mul_le_iff₀ hU.1]
      calc _ ≤ 2 ^ n * C3 * (2 * ‖place e‖ * (C4 * ‖place e‖ ^ (d + 1))) := by gcongr
        _ = far2 e * (2 ^ n * C3 * (2 * C4 * ‖place e‖ ^ d)) := by rw [← far_n]; ring
        _ ≤ _ := by have : 0 ≤ far2 e := sq_nonneg _; gcongr
    refine (abs_add_le _ _).trans ?_
    have a4 : |sw (Tn n (e 0) * V (far2 e)) * D i.succ P e| ≤ 2 ^ n * C2 * (C4 * R ^ d) := by rw [abs_mul]; exact mul_le_mul a2 a1 (abs_nonneg _) (by positivity)
    simp only [Fin.cases_succ] at *; linarith
end
/-- SOFT: a state function whose slope times u is one too, times a power of the place of two or more -/
theorem Wv_soft {V V' : ℝ → Al} {P : Event → ℝ} {dP : Fin 3 → Event → ℝ} {d : ℕ} (n : ℕ) (hV : Tame V) (hV' : Tame V') (dV : ∀ u ∈ Uo, HasDerivAt V (u⁻¹ • V' u) u)
    (hP : Pol (d + 2) P) (hdP : ∀ m, Pol (d + 1) (dP m)) (eP : ∀ m e, D m.succ P e = dP m e) :
    Soft Z0 univ (Wv V P n) ∧ (∀ e, HasD 0 (Wv V P n) (Wv V P (n + 1) e) e) ∧ ∀ m e, HasD m.succ (Wv V P n) (Wv V (dP m) n e + Wv V' (fun e => 2 * (place e m * P e) / far2 e) n e) e := by
  have pm : ∀ m : Fin 3, Pol (d + 1) fun e => 2 * (place e m * P e) / far2 e := fun m => by
    have := ((Pol.of_x m).mul hP).cmul 2; rw [show 1 + (d + 2) = d + 1 + 2 by ring] at this; exact this.quo
  let g : Fin 4 → Event → ℝ := Fin.cases (Wv V P (n + 1)) fun m e => Wv V (dP m) n e + Wv V' (fun e => 2 * (place e m * P e) / far2 e) n e
  have k := soft_of N0_co (F := Wv V P n) (g := g) (Wv_ct (d := d + 1) n hV hP) (fun e he => Wv_cd n hV hP he) (fun e he c => by
      have := Wv_D n (dV _ (off_U.1 he)) hP (off_0 he) c
      refine ⟨this.d, this.v.trans ?_⟩
      refine Fin.cases rfl (fun m => ?_) c
      change _ = sw (Tn n (e 0) * V (far2 e)) * dP m e + sw (Tn n (e 0) * V' (far2 e)) * (2 * (place e m * P e) / far2 e)
      simp only [Fin.cases_succ]; rw [eP, mul_smul_comm, map_smul, smul_eq_mul]; ring)
    (fun c => by
      refine Fin.cases (Wv_ct (d := d + 1) (n + 1) hV hP) (fun m => ?_) c
      exact (Wv_ct n hV (hdP m)).add (Wv_ct n hV' (pm m)))
    (fun c e he => by
      refine Fin.cases ((Wv_cd (n + 1) hV hP he).differentiableAt (by simp)) (fun m => ?_) c
      exact ((Wv_cd n hV (hdP m) he).add (Wv_cd n hV' (pm m) he)).differentiableAt (by simp))
    (fun c e0 => by
      refine Fin.cases (Wv_sb (d := d + 1) (n + 1) hV hP e0) (fun m => ?_) c
      obtain ⟨B, h⟩ := Wv_sb n hV (hdP m) e0; obtain ⟨B', h'⟩ := Wv_sb n hV' (pm m) e0
      refine ⟨B + B', ?_⟩
      filter_upwards [h, h'] with e a b hz c'
      have x := (HasD.of (c := c') (Wv_cd n hV (hdP m) hz)).add (.of (Wv_cd n hV' (pm m) hz))
      change |D c' (fun e => Wv V (dP m) n e + Wv V' (fun e => 2 * (place e m * P e) / far2 e) n e) e| ≤ _
      rw [x.v]; exact (abs_add_le _ _).trans (add_le_add (a hz c') (b hz c')))
  exact ⟨k.1, fun e => k.2 0 e, fun m e => k.2 m.succ e⟩
end LCC17
