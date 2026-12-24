import LCC4_R2
/-! A wave whose heights obey the equations of time alone obeys the equations of small ripples; and the ripple itself, with every field written down. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

section
variable {k : ℕ} {T : Set ℝ} {q : Space} {a al be ga nu mu : ℝ → ℝ} {h : Fin k → ℝ → ℝ} {w : Law} {M m f : Fin k → ℝ}

/-- div P for a wave -/
noncomputable def pf (r : Fin k → ℝ) (a n0 ga : ℝ → ℝ) (h : Fin k → ℝ → ℝ) (t : ℝ) : ℝ := 3 * n0 t * ga t - (∑ j, r j * h j t) / a t ^ 3

/-- the ripple of a wave: nothing is pushed, the fluxes carry what the bits and the stretched space ask -/
noncomputable def song (m f : Fin k → ℝ) (q : Space) (a nu mu al be ga : ℝ → ℝ) (h : Fin k → ℝ → ℝ) : Ripple k where
  A e := al (e 0) * Real.cos (phase q e)
  B e := be (e 0) * Real.cos (phase q e)
  C e := ga (e 0) * Real.cos (phase q e)
  y _ := 0
  nu _ := 0
  kap _ := 0
  mu _ := 0
  P e := (pf (fun j => m j * f j) a nu ga h (e 0) * Real.sin (phase q e) / ‖q‖ ^ 2) • q
  Q e := (pf m a mu ga h (e 0) * Real.sin (phase q e) / ‖q‖ ^ 2) • q
  Z _ := 0
  Xi _ := 0
  v j e := -(h j (e 0) * Real.sin (phase q e) / ‖q‖ ^ 2) • q

lemma song_wave : Wave T q al be ga h (song m f q a nu mu al be ga h) := ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ _ => rfl⟩

lemma si_cd {φ : ℝ → ℝ} (c : Cn T φ) {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (fun e : Event => φ (e 0) * Real.sin (phase q e)) e := (time_cd (c _ he)).mul (ph_cd q).sin.contDiffAt
lemma co_cd {φ : ℝ → ℝ} (c : Cn T φ) {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (fun e : Event => φ (e 0) * Real.cos (phase q e)) e := (time_cd (c _ he)).mul (ph_cd q).cos.contDiffAt

lemma div0 (e : Event) : div (fun _ => (0 : Space)) e = 0 := by simp [div, D]
lemma div_along (hO : IsOpen T) (hq : q ≠ 0) {φ : ℝ → ℝ} (c : Cn T φ) {e : Event} (he : e 0 ∈ T) : div (fun e => (φ (e 0) * Real.sin (phase q e) / ‖q‖ ^ 2) • q) e = φ (e 0) * Real.cos (phase q e) := by
  have n : ‖q‖ ≠ 0 := norm_ne_zero_iff.2 hq
  have s : ∀ i : Fin 3, Si T q (fun t => q i / ‖q‖ ^ 2 * φ t) (fun z => ((φ (z 0) * Real.sin (phase q z) / ‖q‖ ^ 2) • q) i) := fun i e _ => by simp; ring
  unfold div
  simp only [(s _).x hO (c.sl.mul _) _ e he]
  have : ∀ i : Fin 3, q i * (q i / ‖q‖ ^ 2 * φ (e 0)) * Real.cos (phase q e) = q i * q i * (φ (e 0) * Real.cos (phase q e) / ‖q‖ ^ 2) := fun i => by ring
  simp only [this]; rw [← Finset.sum_mul, qq]; field_simp

/-- the equations of time alone -/
structure Tones (w : Law) (M : Fin k → ℝ) (T : Set ℝ) (q : Space) (a al be ga : ℝ → ℝ) (h : Fin k → ℝ → ℝ) : Prop where
  clock : ∀ t ∈ T, (1 + 3 * w.lam / 2) * hub a t * (3 * (deriv ga t - hub a t * al t) + ‖q‖ ^ 2 * be t / a t ^ 2) + ‖q‖ ^ 2 * ga t / a t ^ 2 = 4 * Real.pi * w.c.G * ((∑ j, M j * h j t) - (∑ j, M j) * (3 * ga t)) / a t ^ 3
  shift : ∀ t ∈ T, theta w.lam q a al be ga t = 8 * Real.pi * w.c.G * (∑ j, M j * flo q a be (h j) t) / a t ^ 3
  slip : ∀ t ∈ T, sig a al be ga t = 0
  bits : ∀ t ∈ T, ∀ j, deriv (flo q a be (h j)) t = -al t

lemma theta_d (H : Wv T q a al be ga h (song m f q a nu mu al be ga h)) (X : Tones w M T q a al be ga h) {t : ℝ} (ht : t ∈ T) :
    deriv (theta w.lam q a al be ga) t + 3 * hub a t * theta w.lam q a al be ga t + 8 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3 * al t) = 0 := by
  have p := H.pa t ht
  have e : theta w.lam q a al be ga =ᶠ[𝓝 t] fun t => 8 * Real.pi * w.c.G * (∑ j, M j * flo q a be (h j) t) / a t ^ 3 := by filter_upwards [H.op.mem_nhds ht] with s hs using X.shift s hs
  have d := ((HasDerivAt.fun_sum (u := Finset.univ) fun j _ => (((H.cF j).sl t ht).const_mul (M j))).const_mul (8 * Real.pi * w.c.G)).fun_div ((H.ca.sl t ht).fun_pow 3) (pow_pos p 3).ne'
  rw [e.deriv_eq, d.deriv, X.shift t ht]
  simp only [X.bits t ht, mul_neg, Finset.sum_neg_distrib, ← Finset.sum_mul]
  unfold hub; push_cast; field_simp; ring

lemma sings (H : Wv T q a al be ga h (song m f q a nu mu al be ga h)) (X : Tones w M T q a al be ga h) (cn : Cn T nu) (cm : Cn T mu) : Obeys w M m f T a nu mu (song m f q a nu mu al be ga h) := by
  have cP : ∀ (r : Fin k → ℝ) {n0 : ℝ → ℝ}, Cn T n0 → Cn T (pf r a n0 ga h) := fun r n0 c t ht =>
    ((contDiffAt_const.mul (c t ht)).mul (H.cC t ht)).sub ((ContDiffAt.sum fun j _ => contDiffAt_const.mul (H.ch j t ht)).div ((H.ca t ht).pow 3) (pow_pos (H.pa t ht) 3).ne')
  have z : ∀ (c : Fin 4) (e : Event), D c (fun _ : Event => (0 : ℝ)) e = 0 := fun c e => by simp [D]
  have dv : ∀ e : Event, e 0 ∈ T → ∀ r : Fin k → ℝ, ∑ j, r j * div ((song m f q a nu mu al be ga h).v j) e = -(∑ j, r j * h j (e 0)) * Real.cos (phase q e) := fun e he r => by
    rw [← Finset.sum_neg_distrib, Finset.sum_mul]; exact Finset.sum_congr rfl fun j _ => by rw [H.dv j e he]; ring
  constructor
  · intro e he
    have x := tone_clock (w := w) (M := M) H he
    rw [show ∀ X Y Z : ℝ, X + Y - Z = (X + Y) - Z from fun _ _ _ => rfl, X.clock _ he, sub_self, zero_mul] at x
    linarith
  · intro e he i
    have x := tone_shift (w := w) (M := M) H he i
    rw [X.shift _ he, sub_self, mul_zero, zero_mul] at x
    linarith
  · intro e he i j
    rw [H.sl.xx H.op H.cS.sl i j e he, H.sl.lap H.op H.cS.sl e he]
    simp only [X.slip _ he, mul_zero, neg_zero, zero_mul, zero_div, ite_self]
  · intro e he
    rw [H.sl.lap H.op H.cS.sl e he, H.tu.t H.op H.cT.sl e he, H.tu e he, H.wA e he]
    simp only [X.slip _ he, mul_zero, neg_zero, zero_mul, zero_div]
    show _ + _ + 8 * Real.pi * w.c.G * (_ + nu (e 0) * 0 + mu (e 0) * 0) = 0
    linear_combination Real.cos (phase q e) * theta_d H X he
  · intro e he j i
    have x := tone_bits H he j i
    rw [X.bits _ he j, neg_add_cancel, mul_zero, zero_mul] at x
    linarith
  · exact fun e _ i => ⟨z _ e, z _ e⟩
  · exact fun e _ i => ⟨z _ e, z _ e⟩
  · exact fun e _ => ⟨(div0 e).symm, (div0 e).symm⟩
  · intro e he
    rw [dv e he fun j => m j * f j]
    refine (div_along H.op H.q0 (cP (fun j => m j * f j) cn) he).trans ?_
    rw [H.wC e he]
    show _ = 0 + _ + _
    unfold pf; ring
  · intro e he
    rw [dv e he m]
    refine (div_along H.op H.q0 (cP m cm) he).trans ?_
    rw [H.wC e he]
    show _ = 0 + _ + _
    unfold pf; ring

lemma song_smooth (hq : q ≠ 0) (ca : Cn T a) (pa : ∀ t ∈ T, 0 < a t) (cA : Cn T al) (cB : Cn T be) (cC : Cn T ga) (ch : ∀ j, Cn T (h j)) (cn : Cn T nu) (cm : Cn T mu) : Smooth T (song m f q a nu mu al be ga h) := by
  have cP : ∀ (r : Fin k → ℝ) {n0 : ℝ → ℝ}, Cn T n0 → Cn T (pf r a n0 ga h) := fun r n0 c t ht =>
    ((contDiffAt_const.mul (c t ht)).mul (cC t ht)).sub ((ContDiffAt.sum fun j _ => contDiffAt_const.mul (ch j t ht)).div ((ca t ht).pow 3) (pow_pos (pa t ht) 3).ne')
  exact { A := fun e he => co_cd cA he, B := fun e he => co_cd cB he, C := fun e he => co_cd cC he, y := fun _ _ => contDiffAt_const, nu := fun _ _ => contDiffAt_const, kap := fun _ _ => contDiffAt_const, mu := fun _ _ => contDiffAt_const
          P := fun e he => ((si_cd (cP _ cn) he).div_const _).smul contDiffAt_const, Q := fun e he => ((si_cd (cP _ cm) he).div_const _).smul contDiffAt_const, Z := fun _ _ => contDiffAt_const, Xi := fun _ _ => contDiffAt_const
          v := fun j e he => ((si_cd (ch j) he).div_const _).neg.smul contDiffAt_const
          bound := fun I hI cI => by
            have np : 0 < ‖q‖ := norm_pos_iff.2 hq
            choose C hC using fun j => cI.exists_bound_of_continuousOn (f := h j) fun t ht => ((ch j t (hI ht)).continuousAt).continuousWithinAt
            refine ⟨∑ j, |C j| / ‖q‖, fun j e he => ?_⟩
            have b : ‖(song m f q a nu mu al be ga h).v j e‖ ≤ |C j| / ‖q‖ := by
              show ‖-(h j (e 0) * Real.sin (phase q e) / ‖q‖ ^ 2) • q‖ ≤ _
              rw [norm_smul, norm_neg, norm_div, norm_mul, Real.norm_eq_abs (‖q‖ ^ 2), abs_of_pos (pow_pos np 2)]
              have h1 : ‖h j (e 0)‖ * ‖Real.sin (phase q e)‖ ≤ |C j| * 1 := mul_le_mul ((hC j _ he).trans (le_abs_self _)) (Real.abs_sin_le_one _) (norm_nonneg _) (abs_nonneg _)
              rw [div_mul_eq_mul_div, div_le_div_iff₀ (pow_pos np 2) np]
              nlinarith [mul_le_mul_of_nonneg_right h1 (pow_pos np 2).le]
            exact b.trans (Finset.single_le_sum (f := fun j => |C j| / ‖q‖) (fun j _ => by positivity) (Finset.mem_univ j)) }
end
end LCC4
