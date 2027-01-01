import LCC30_Law
/-! LCC30, T6: the altered statements F1 to F7 are false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC30
open LCC1

/-! ### fields that change along one direction only, on a box of side one -/
noncomputable def e1 : Space := EuclideanSpace.single 0 1
lemma lift {g : ℝ → ℝ} (hg : ContDiff ℝ ∞ g) (p : ∀ t, g (t + 1) = g t) : Field 1 fun x => g (x 0) := ⟨hg.comp (contDiff_apply ℝ ℝ 0), fun x i => by
  by_cases h : i = 0
  · subst h; simp [p]
  · simp [Ne.symm h]⟩
lemma lift_d {g : ℝ → ℝ} {a : ℝ} {x : Pt} (d : HasDerivAt g a (x 0)) : HasFDerivAt (fun x : Pt => g (x 0)) (a • (ContinuousLinearMap.proj 0 : Pt →L[ℝ] ℝ)) x := d.comp_hasFDerivAt x (hasFDerivAt_apply 0 x)
lemma slope_lift {g g' : ℝ → ℝ} (d : ∀ t, HasDerivAt g (g' t) t) (x : Pt) : slope (fun x => g (x 0)) x = g' (x 0) • e1 := by
  ext i
  rw [slope_i, (lift_d (d (x 0))).fderiv]
  by_cases h : i = 0
  · subst h; simp [e1]
  · simp [e1, h, Ne.symm h]
lemma inner_e1 (a : ℝ) (p : Space) : ⟪a • e1, p⟫ = a * p 0 := by rw [real_inner_smul_left]; simp [e1, EuclideanSpace.inner_single_left]
lemma by_parts {G G' : ℝ → ℝ} (F : Field 1 fun x => G (x 0)) (d : ∀ t, HasDerivAt G (G' t) t) {f : Pt → ℝ} (hf : Field 1 f) : ∫ x in box 1, (G (x 0) * slope f x 0 + G' (x 0) * f x) = 0 := by
  rw [← flow' one_pos (F.mul hf) (Pi.single 0 1)]
  refine integral_congr_ae (ae_of_all _ fun x => ?_)
  beta_reduce
  rw [fderiv_fun_mul (F.d x) (hf.d x), (lift_d (d (x 0))).fderiv, slope_i]; simp; ring

/-- two waves that stand -/
noncomputable def wav (a b t : ℝ) : ℝ := a * Real.cos (2 * Real.pi * t) + b * Real.cos (4 * Real.pi * t)
noncomputable def wav' (a b t : ℝ) : ℝ := -(2 * Real.pi * a) * Real.sin (2 * Real.pi * t) - 4 * Real.pi * b * Real.sin (4 * Real.pi * t)
noncomputable def wav'' (a b t : ℝ) : ℝ := -((2 * Real.pi) ^ 2 * a) * Real.cos (2 * Real.pi * t) - (4 * Real.pi) ^ 2 * b * Real.cos (4 * Real.pi * t)
lemma dcos (k t : ℝ) : HasDerivAt (fun t => Real.cos (k * t)) (-(k * Real.sin (k * t))) t := by
  have := ((hasDerivAt_id t).const_mul k).cos; simp only [id, mul_one] at this; exact this.congr_deriv (by ring)
lemma dsin (k t : ℝ) : HasDerivAt (fun t => Real.sin (k * t)) (k * Real.cos (k * t)) t := by
  have := ((hasDerivAt_id t).const_mul k).sin; simp only [id, mul_one] at this; exact this.congr_deriv (by ring)
lemma wav_d (a b t : ℝ) : HasDerivAt (wav a b) (wav' a b t) t := (((dcos _ t).const_mul a).add ((dcos _ t).const_mul b)).congr_deriv (by unfold wav'; ring)
lemma wav_d' (a b t : ℝ) : HasDerivAt (wav' a b) (wav'' a b t) t := (((dsin _ t).const_mul _).sub ((dsin _ t).const_mul _)).congr_deriv (by unfold wav''; ring)
lemma c1' (t : ℝ) : Real.cos (2 * Real.pi * (t + 1)) = Real.cos (2 * Real.pi * t) := by rw [mul_add, mul_one, Real.cos_add_two_pi]
lemma s1' (t : ℝ) : Real.sin (2 * Real.pi * (t + 1)) = Real.sin (2 * Real.pi * t) := by rw [mul_add, mul_one, Real.sin_add_two_pi]
lemma c2' (t : ℝ) : Real.cos (4 * Real.pi * (t + 1)) = Real.cos (4 * Real.pi * t) := by
  rw [show 4 * Real.pi * (t + 1) = 4 * Real.pi * t + 2 * Real.pi + 2 * Real.pi by ring, Real.cos_add_two_pi, Real.cos_add_two_pi]
lemma s2' (t : ℝ) : Real.sin (4 * Real.pi * (t + 1)) = Real.sin (4 * Real.pi * t) := by
  rw [show 4 * Real.pi * (t + 1) = 4 * Real.pi * t + 2 * Real.pi + 2 * Real.pi by ring, Real.sin_add_two_pi, Real.sin_add_two_pi]
lemma cd (k : ℝ) : ContDiff ℝ ∞ fun t : ℝ => Real.cos (k * t) := Real.contDiff_cos.comp (contDiff_const.mul contDiff_id)
lemma sd (k : ℝ) : ContDiff ℝ ∞ fun t : ℝ => Real.sin (k * t) := Real.contDiff_sin.comp (contDiff_const.mul contDiff_id)
lemma wav_f (a b : ℝ) : Field 1 fun x => wav a b (x 0) := lift ((contDiff_const.mul (cd _)).add (contDiff_const.mul (cd _))) fun t => by simp only [wav, c1', c2']
lemma wav_f' (a b : ℝ) : Field 1 fun x => wav' a b (x 0) := lift ((contDiff_const.mul (sd _)).sub (contDiff_const.mul (sd _))) fun t => by simp only [wav', s1', s2']
lemma wav_f'' (a b : ℝ) : Field 1 fun x => wav'' a b (x 0) := lift ((contDiff_const.mul (cd _)).sub (contDiff_const.mul (cd _))) fun t => by simp only [wav'', c1', c2']
/-- the charge n - g'' has the pull of g -/
lemma Src.wav (a b n : ℝ) : Src 1 (fun x => n - wav'' a b (x 0)) (fun x => wav a b (x 0)) n :=
  ⟨continuous_const.sub (wav_f'' a b).c, wav_f a b, fun f hf => by
    refine Eq.trans (integral_congr_ae (ae_of_all _ fun x => ?_)) (by_parts (wav_f' a b) (wav_d' a b) hf)
    beta_reduce
    rw [slope_lift (wav_d a b), inner_e1]; ring⟩
/-- a place where the two waves differ -/
noncomputable def at8 : Pt := fun _ => 1 / 8
lemma at8_s : Real.sin (4 * Real.pi * (at8 0)) = 1 := by rw [show 4 * Real.pi * (at8 0) = Real.pi / 2 by simp only [at8]; ring, Real.sin_pi_div_two]
lemma wav_ne {a b b' : ℝ} (h : b ≠ b') : slope (fun x => wav a b (x 0)) at8 ≠ slope (fun x => wav a b' (x 0)) at8 := fun e => by
  rw [slope_lift (wav_d a b), slope_lift (wav_d a b')] at e
  have := congrArg (fun p : Space => p 0) e
  simp only [wav', at8_s, e1, PiLp.smul_apply, PiLp.single_apply, ite_true, smul_eq_mul, mul_one] at this
  exact h (mul_left_cancel₀ (by positivity : 4 * Real.pi ≠ 0) (by linarith))

/-- the equation for the pulls of one kind -/
lemma one_kind {L : ℝ} {N : Pt → ℝ} {W : Pt → (Unit → Space) → ℝ} {rho chi y : Unit → Pt → ℝ} {nu : Unit → ℝ} (hN : Rate L N) (hW : Local W) (S : Src L (rho ()) (chi ()) (nu ())) (hy : ∀ i, Field L (y i)) : StillY L flat N W rho chi y nu :=
  (stillY_iff (flat_shape L) hN hW (fun _ => S.ec) (fun _ => S.bf) hy).2 fun F hF => by
    simp only [weak_flat, Finset.univ_unique, Finset.sum_singleton]; exact S.eq _ (hF _)
lemma none_local : Local fun (_ : Pt) (_ : Unit → Space) => (0 : ℝ) := local_of contDiff_const

theorem f1 : ¬F1 := fun h => by
  have hy : ∀ i : Unit, Field 1 ((fun _ _ => 0 : Unit → Pt → ℝ) i) := fun _ => Field.const 0
  have k := h 1 (fun _ _ => 0) (fun _ _ => 0) (fun _ _ => e1) (fun _ _ => 0) (fun _ => 0) (fun _ => 0) one_pos (fun _ => continuous_const) (fun _ _ => ⟨Field.const _, Field.const _⟩) hy
    ((still_iff (flat_shape 1) (alike_rate 1) (fun _ => continuous_const) (fun _ => continuous_const) continuous_const hy).2 fun F hF => by simp [weak_flat])
    ((still_iff (flat_shape 1) (alike_rate 1) (fun _ => continuous_const) (fun _ => continuous_const) continuous_const hy).2 fun F hF => by
      refine Eq.trans (integral_congr_ae (ae_of_all _ fun x => ?_)) (flow' one_pos (hF ()) (Pi.single 0 1))
      have := inner_e1 1 (slope (F ()) x); rw [one_smul, one_mul] at this
      simp only [weak_flat, Finset.univ_unique, Finset.sum_singleton, zero_mul, add_zero, sub_zero]
      exact this)
  have := congrArg (fun p : Space => p 0) (congrFun (congrFun k ()) 0)
  simp [e1] at this

/-- the action without y a_m changes by this much -/
lemma bare_still {N : Pt → ℝ} (hN : Rate 1 N) {r g f0 : Pt → ℝ} {n : ℝ} (hr : Continuous r) (hg : Field 1 g) (h0 : Field 1 f0) (S : ∀ f, Field 1 f → ∫ x in box 1, (N x * (⟪slope g x, slope f x⟫ + n * f x) - r x * (N x * f x)) = 0) :
    ∀ f : Unit → Pt → ℝ, (∀ i, Field 1 (f i)) → HasDerivAt (fun s => bare 1 N (fun _ => r) (fun _ => g) (plus (fun _ => f0) f s) fun _ => n) 0 0 := fun f hf => by
  have c : ∀ {u}, Field 1 u → Continuous fun x => N x * (⟪slope g x, slope u x⟫ + n * u x) - r x * (N x * u x) := fun {u} hu =>
    (hN.field.c.mul ((hg.sc.inner hu.sc).add (continuous_const.mul hu.c))).sub (hr.mul (hN.field.c.mul hu.c))
  have e : (fun s => bare 1 N (fun _ => r) (fun _ => g) (plus (fun _ => f0) f s) fun _ => n) = fun _ => ∫ x in box 1, (N x * (⟪slope g x, slope f0 x⟫ + n * f0 x) - r x * (N x * f0 x)) := by
    funext s
    have c2 : Continuous fun x => s * (N x * (⟪slope g x, slope (f ()) x⟫ + n * f () x) - r x * (N x * f () x)) := continuous_const.mul (c (hf ()))
    have z := int_add (L := 1) (c h0) c2
    rw [integral_const_mul, S _ (hf ()), mul_zero, add_zero] at z
    rw [← z]; refine integral_congr_ae (ae_of_all _ fun x => ?_)
    have q : slope (plus (fun _ => f0) f s ()) x = slope f0 x + s • slope (f ()) x := (slope_add (h0.d x) (((hf ()).cmul s).d x)).trans (by rw [slope_cmul s ((hf ()).d x)])
    simp only [Finset.univ_unique, Finset.sum_singleton]
    change N x * (⟪slope g x, slope (plus (fun _ => f0) f s ()) x⟫ + n * (f0 x + s * f () x)) - r x * (N x * (f0 x + s * f () x)) = _
    rw [q, inner_add_right, real_inner_smul_right]; ring
  rw [e]; exact hasDerivAt_const _ _

/-- a clock that runs unevenly: 1 + cos/2 -/
noncomputable def half (x : Pt) : ℝ := 1 + 1 / 2 * Real.cos (2 * Real.pi * x 0)
lemma half_rate : Rate 1 half := by
  have F : Field 1 half := (Field.const 1).add ((lift (cd (2 * Real.pi)) c1').cmul (1 / 2))
  exact ⟨F.smooth, F.glued, fun x => by unfold half; linarith [Real.neg_one_le_cos (2 * Real.pi * x 0)]⟩

lemma cos4 (t : ℝ) : Real.cos (4 * Real.pi * t) = 2 * Real.cos (2 * Real.pi * t) ^ 2 - 1 := by rw [show 4 * Real.pi * t = 2 * (2 * Real.pi * t) by ring, Real.cos_two_mul]
lemma sin4 (t : ℝ) : Real.sin (4 * Real.pi * t) = 2 * Real.sin (2 * Real.pi * t) * Real.cos (2 * Real.pi * t) := by rw [show 4 * Real.pi * t = 2 * (2 * Real.pi * t) by ring, Real.sin_two_mul]

theorem f2 : ¬F2 := fun h => by
  have pi0 := Real.pi_pos
  let r : ℝ → ℝ := fun t => 2 * Real.pi - 2 * Real.pi * Real.cos (2 * Real.pi * t) - 3 * Real.pi * Real.cos (2 * Real.pi * t) ^ 2
  have rc : Continuous fun x : Pt => r (x 0) := by simp only [r]; fun_prop
  have k := h 1 (fun _ x => r (x 0)) alike half (fun _ x => wav (-1 / (2 * Real.pi)) (-3 / (32 * Real.pi)) (x 0)) (fun _ x => wav (-1 / (2 * Real.pi)) (-1 / (16 * Real.pi)) (x 0)) (fun _ _ => 0) (fun _ => Real.pi / 2) (fun _ => 0)
    one_pos (fun _ => rc) (alike_rate 1) half_rate (fun _ => ⟨wav_f _ _, wav_f _ _, Field.const 0⟩)
    (bare_still (alike_rate 1) rc (wav_f _ _) (Field.const 0) fun f hf => by
      refine Eq.trans (integral_congr_ae (ae_of_all _ fun x => ?_)) (by_parts (wav_f' (-1 / (2 * Real.pi)) (-3 / (32 * Real.pi))) (wav_d' _ _) hf)
      beta_reduce
      rw [slope_lift (wav_d _ _), inner_e1]
      have : wav'' (-1 / (2 * Real.pi)) (-3 / (32 * Real.pi)) (x 0) = Real.pi / 2 - r (x 0) := by simp only [wav'', r, cos4]; field_simp; ring
      rw [this]; simp only [alike]; ring)
    (bare_still half_rate rc (wav_f _ _) (Field.const 0) fun f hf => by
      have F := half_rate.field.mul (wav_f' (-1 / (2 * Real.pi)) (-1 / (16 * Real.pi)))
      have d : ∀ t, HasDerivAt (fun t => (1 + 1 / 2 * Real.cos (2 * Real.pi * t)) * wav' (-1 / (2 * Real.pi)) (-1 / (16 * Real.pi)) t) (-(1 + 1 / 2 * Real.cos (2 * Real.pi * t)) * r t) t := fun t => by
        refine ((((dcos (2 * Real.pi) t).const_mul (1 / 2)).const_add 1).mul (wav_d' _ _ t)).congr_deriv ?_
        have s2 : Real.sin (2 * Real.pi * t) ^ 2 = 1 - Real.cos (2 * Real.pi * t) ^ 2 := Real.sin_sq _
        simp only [wav', wav'', r, cos4, sin4]
        generalize Real.cos (2 * Real.pi * t) = C at *; generalize Real.sin (2 * Real.pi * t) = Y at *
        field_simp; ring_nf; rw [s2]; ring
      refine Eq.trans (integral_congr_ae (ae_of_all _ fun x => ?_)) (by_parts (G := fun t => (1 + 1 / 2 * Real.cos (2 * Real.pi * t)) * wav' (-1 / (2 * Real.pi)) (-1 / (16 * Real.pi)) t) F d hf)
      beta_reduce
      rw [slope_lift (wav_d _ _), inner_e1]; simp only [half]; ring)
  refine wav_ne ?_ (k () at8)
  intro e; field_simp at e; norm_num at e

theorem f3 : ¬F3 := fun h => by
  have d : ∀ t, HasDerivAt (fun t : ℝ => t) ((fun _ => 1 : ℝ → ℝ) t) t := fun t => hasDerivAt_id t
  have s : ∀ x : Pt, slope (fun x => x 0) x = e1 := fun x => by rw [slope_lift d, one_smul]
  have hy : ∀ i : Unit, Field 1 ((fun _ _ => 0 : Unit → Pt → ℝ) i) := fun _ => Field.const 0
  have k := h 1 (fun _ _ => 0) (fun _ _ => 0) (fun _ x => x 0) (fun _ _ => 0) (fun _ => 0) one_pos (fun _ => continuous_const) (fun _ => ⟨contDiff_const, contDiff_apply ℝ ℝ 0, Field.const 0⟩)
    (one_kind (alike_rate 1) none_local (Src.nil 1) hy)
    ((still_iff (flat_shape 1) (alike_rate 1) (fun _ => continuous_const) (fun _ => by simp only [funext s]; exact continuous_const) continuous_const hy).2 fun F hF => by
      refine Eq.trans (integral_congr_ae (ae_of_all _ fun x => ?_)) (flow' one_pos (hF ()) (Pi.single 0 1))
      have := inner_e1 1 (slope (F ()) x); rw [one_smul, one_mul] at this
      simp only [weak_flat, Finset.univ_unique, Finset.sum_singleton, zero_mul, add_zero, sub_zero, s]
      exact this)
  have := congrArg (fun p : Space => p 0) (k () 0)
  rw [s, slope_const] at this
  simp [e1] at this

theorem f4 : ¬F4 := fun h => by
  obtain ⟨chi, hc, S⟩ := h 1 (fun _ _ => 1) (fun _ _ => 0) one_pos (fun _ => Field.const 1) fun _ => Field.const 0
  have m := mean (flat_shape 1) (fun _ => continuous_const) (fun i => (hc i).sc) ((stillY_iff (flat_shape 1) (alike_rate 1) none_local (fun _ => continuous_const) hc fun _ => Field.const 0).1 S) ()
  have v := vol_pos one_pos (flat_shape 1)
  simp only [flat_root] at m v; linarith

theorem f5 : ¬F5 := fun h => by
  have k := h 1 (fun _ _ => 0) alike alike (fun _ _ => 1) (fun _ _ => 0) (fun _ _ => 0) (fun _ => 0) one_pos (fun _ => continuous_const) (alike_rate 1) (alike_rate 1) (local_of contDiff_const) (fun _ => ⟨Field.const 0, Field.const 0⟩)
    (one_kind (alike_rate 1) (local_of contDiff_const) (Src.nil 1) fun _ => Field.const 0)
  have v := vol_pos one_pos (flat_shape 1)
  simp only [flat_root] at v
  simp only [dens, slope_const, dot_zero_l, mul_zero, add_zero, Finset.sum_const_zero, sub_zero, zero_sub, integral_neg] at k
  linarith

/-- a law as simple as can be: half the square of the pull -/
noncomputable def W2 (_ : Pt) (p : Unit → Space) : ℝ := 1 / 2 * ‖p ()‖ ^ 2
lemma W2_local : Local W2 := local_of (contDiff_const.mul ((contDiff_apply ℝ Space ()).norm_sq ℝ))
lemma W2_d (x : Pt) (p q : Unit → Space) : fderiv ℝ (W2 x) p q = ⟪p (), q ()⟫ := by
  have a : HasFDerivAt (fun p : Unit → Space => p ()) (ContinuousLinearMap.proj () : (Unit → Space) →L[ℝ] Space) p := (ContinuousLinearMap.proj () : (Unit → Space) →L[ℝ] Space).hasFDerivAt
  have := ((hasStrictFDerivAt_norm_sq (p ())).hasFDerivAt.comp p a).const_mul (1 / 2 : ℝ)
  rw [show W2 x = fun p => 1 / 2 * ‖p ()‖ ^ 2 from rfl]
  refine (congrArg (fun l => l q) this.fderiv).trans ?_
  simp
lemma stillC_one {N : Pt → ℝ} {rho chi y : Unit → Pt → ℝ} {nu : Unit → ℝ} (hN : Rate 1 N) (hr : ∀ i, Continuous (rho i)) (hc : ∀ i, Field 1 (chi i)) (hy : ∀ i, Field 1 (y i)) (e : ∀ x, slope (fun z => N z * y () z) x = N x • slope (chi ()) x) : StillC 1 flat N W2 rho chi y nu :=
  (stillC_iff (flat_shape 1) hN W2_local hr hc hy).2 fun f hf => by
    simp only [Finset.univ_unique, Finset.sum_singleton, flat_root, flat_dot, one_mul, W2_d]
    rw [← integral_zero (Pt) ℝ (μ := volume.restrict (box 1))]
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    change ⟪slope (f ()) x, slope (fun z => N z * y () z) x⟫ - N x * ⟪slope (chi ()) x, slope (f ()) x⟫ = 0
    rw [e, real_inner_smul_right, real_inner_comm]; ring

theorem f6 : ¬F6 := fun h => by
  have pi0 := Real.pi_pos
  have s : Src 1 (fun x => 0 - wav'' (-1 / (2 * Real.pi)) 0 (x 0)) (fun x => wav (-1 / (2 * Real.pi)) 0 (x 0)) 0 := Src.wav _ _ _
  have hy' : Field 1 fun x => wav (-1 / (2 * Real.pi)) (-1 / (16 * Real.pi)) (x 0) / half x := (wav_f _ _).over half_rate
  have e : (fun z => half z * (wav (-1 / (2 * Real.pi)) (-1 / (16 * Real.pi)) (z 0) / half z)) = fun z => wav (-1 / (2 * Real.pi)) (-1 / (16 * Real.pi)) (z 0) := funext fun z => mul_div_cancel₀ _ (half_rate.pos z).ne'
  have e' : ∀ y : Pt → ℝ, (fun z => alike z * y z) = y := fun y => by funext z; simp [alike]
  have k := h 1 (fun _ x => 0 - wav'' (-1 / (2 * Real.pi)) 0 (x 0)) alike half W2 (fun _ x => wav (-1 / (2 * Real.pi)) 0 (x 0)) (fun _ x => wav (-1 / (2 * Real.pi)) 0 (x 0)) (fun _ x => wav (-1 / (2 * Real.pi)) (-1 / (16 * Real.pi)) (x 0) / half x) (fun _ => 0)
    one_pos (fun _ => s.ec) (alike_rate 1) half_rate W2_local (fun _ => ⟨s.bf, s.bf, hy'⟩) (one_kind (alike_rate 1) W2_local s fun _ => s.bf) (stillC_one (alike_rate 1) (fun _ => s.ec) (fun _ => s.bf) (fun _ => s.bf) fun x => by rw [e']; simp [alike])
    (one_kind half_rate W2_local s fun _ => hy') (stillC_one half_rate (fun _ => s.ec) (fun _ => s.bf) (fun _ => hy') fun x => by
      rw [e, slope_lift (wav_d _ _), slope_lift (wav_d _ _), smul_smul]
      congr 1; simp only [wav', half, sin4]; field_simp; ring) () at8
  rw [e, e'] at k
  refine wav_ne ?_ k
  intro e; field_simp at e; norm_num at e

/-- the law has no slope where there is no pull -/
lemma law_rest (c : Par) (b : ℝ) (κ : Type) [Fintype κ] (q : Option κ → Space) : fderiv ℝ (lawR c b κ) 0 q = 0 := by
  have even : ∀ p, lawR c b κ (-p) = lawR c b κ p := fun p => by unfold lawR; simp only [Pi.neg_apply, norm_neg, ← neg_add]
  have d := ((lawR_cd c b κ).differentiable (by simp) 0).hasFDerivAt
  have n : HasFDerivAt (fun p : Option κ → Space => -p) (-ContinuousLinearMap.id ℝ (Option κ → Space)) 0 := (hasFDerivAt_id 0).neg
  have d2 := HasFDerivAt.comp (0 : Option κ → Space) (by rw [neg_zero]; exact d) n
  rw [show (lawR c b κ ∘ fun p => -p) = lawR c b κ from funext even] at d2
  have := congrArg (fun l => l q) (d.unique d2)
  simp at this; linarith

theorem f7 : ¬F7 := fun h => by
  have pi0 := Real.pi_pos
  let c : Par := ⟨1, 1, 1 / 2, 1 / 10, one_pos, one_pos, by norm_num, by norm_num⟩
  let a : ℝ := 1 / (2 * Real.pi) ^ 2
  -- a lump that is one on the mean, and its pull
  have B := Src.wav a 0 1
  have hW : Local fun _ : Pt => lawR c 0 Unit := t5a c 0 Unit
  let sg : Option Unit → ℝ := fun l => if l = some () then 1 else -1
  have ms : ∀ (s : ℝ) l, Src 1 (fun x => s * ((if l = some () then 1 - wav'' a 0 (x 0) else 0) - if l = none then 1 - wav'' a 0 (x 0) else 0)) (fun x => s * sg l * wav a 0 (x 0)) (s * sg l) := fun s l => by
    have := B.comb (Src.nil 1) (s * sg l) 0
    rcases l with _ | l
    · convert this using 1
      · funext x; simp [sg]; ring
      · simp [sg]
      · simp [sg]
    · convert this using 1
      · funext x; simp [sg]
      · simp [sg]
      · simp [sg]
  have k := h c 0 1 1 (fun _ _ => 0) (fun _ _ => 0) (fun l _ => if l = some () then 1 else 0) (fun _ => 0) (fun x => 1 - wav'' a 0 (x 0)) (fun x => wav a 0 (x 0)) (fun s l x => s * sg l * wav a 0 (x 0)) (fun s l => s * sg l)
    one_pos (fun _ => continuous_const) (fun _ => ⟨Field.const 0, Field.const _⟩)
    ((stillY_iff (flat_shape 1) (alike_rate 1) hW (fun _ => continuous_const) (fun _ => Field.const 0) fun _ => Field.const _).2 fun F hF => by simp [weak_flat, slope_const])
    ((stillC_iff (flat_shape 1) (alike_rate 1) hW (fun _ => continuous_const) (fun _ => Field.const 0) fun _ => Field.const _).2 fun f hf => by
      have z : ∀ q : Option Unit → Space, fderiv ℝ (lawR c 0 Unit) (fun _ => 0) q = 0 := law_rest c 0 Unit
      simp only [alike, slope_const, dot_zero_r, mul_zero, one_mul, Finset.sum_const_zero, z, sub_self, integral_zero])
    ⟨(Field.const 1).sub (wav_f'' a 0), B.bf, B.eq⟩
    fun s => ⟨fun l => (ms s l).bf, (stillY_iff (flat_shape 1) (alike_rate 1) hW (fun l => by simpa using (ms s l).ec) (fun l => (ms s l).bf) fun _ => Field.const _).2 fun F hF => by
      simp only [weak_flat, zero_add]
      rw [int_sum Finset.univ fun l => (ms s l).ok (hF l)]
      exact Finset.sum_eq_zero fun l _ => (ms s l).eq _ (hF l)⟩
  have e : (fun s => energy 1 alike (fun _ => lawR c 0 Unit) fun l x => s * sg l * wav a 0 (x 0)) = fun s => ∫ x in box 1, 1 * lawR c 0 Unit fun l => (0 : Space) + s • (sg l • slope (fun x => wav a 0 (x 0)) x) := by
    funext s; unfold energy
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    simp only [alike, zero_add, smul_smul]; congr 2; funext l; exact slope_cmul _ ((wav_f a 0).d x)
  have d := W_slope (L := 1) (g := fun _ => 1) hW continuous_const (p := fun _ _ => (0 : Space)) (q := fun l x => sg l • slope (fun x => wav a 0 (x 0)) x) (fun _ => continuous_const) fun l => (wav_f a 0).sc.const_smul (sg l)
  rw [e] at k
  have u := k.unique d
  have z : ∀ q : Option Unit → Space, fderiv ℝ (lawR c 0 Unit) (fun _ => 0) q = 0 := law_rest c 0 Unit
  simp only [z, mul_zero, integral_zero, ite_true, reduceCtorEq, ite_false, sub_zero, mul_one] at u
  have w := B.eq (fun _ => 1) (Field.const 1)
  have v := vol_pos one_pos (flat_shape 1)
  simp only [flat_root] at v
  simp only [slope_const, inner_zero_right, zero_add, mul_one] at w
  rw [int_sub continuous_const B.ec, u] at w; linarith
end LCC30
