import LCC14_Mul
/-! The laws of a ripple around a weak galaxy, slice by slice: no cut far away is needed any more. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G Φ : Rip k} {e : Event} {t : ℝ} {m : ℕ} {Θ : Event → ℝ}

/-! ### a ripple that fades is read as fading -/
section
variable {F : Event → ℝ}
lemma Fades.v (h : Fades J F) (s : ∀ e, e 0 ∈ J → place e ∉ Z → ContDiffAt ℝ ∞ F e) : De Z J 1 F :=
  .of (fun e he hz => (s e he hz).continuousAt) fun t t' ht => by
    obtain ⟨B, b⟩ := h t t' ht
    exact ⟨|B|, abs_nonneg _, fun e he _ => (b e he).1.trans (by have := one_far (place e); rw [pow_one]; gcongr; exact le_abs_self B)⟩
lemma Fades.s (h : Fades J F) (s : ∀ e, e 0 ∈ J → place e ∉ Z → ContDiffAt ℝ ∞ F e) (i : Fin 3) : De Z J 2 (D i.succ F) :=
  .of (fun e he hz => (LCC10.D_cd' (n := 0) (s e he hz) _ (by simp)).continuousAt) fun t t' ht => by
    obtain ⟨B, b⟩ := h t t' ht
    exact ⟨|B|, abs_nonneg _, fun e he _ => ((vabs (grad F e) i).trans (b e he).2).trans (by have := one_far (place e); gcongr; exact le_abs_self B)⟩
lemma Drops.v (h : Drops J F) (s : ∀ e, e 0 ∈ J → place e ∉ Z → ContinuousAt F e) : De Z J 2 F :=
  .of s fun t t' ht => by
    obtain ⟨B, b⟩ := h t t' ht
    exact ⟨|B|, abs_nonneg _, fun e he _ => (b e he).trans (by have := one_far (place e); gcongr; exact le_abs_self B)⟩
end
section
variable (hS : Home c K S Z) (oJ : IsOpen J) (h : Fair Z J Φ) (f : Far J Φ)
include hS oJ h f
theorem jt_Fad : Fad Z J (jt Φ) := by
  have sm := fun e he hz => sm_all (e := e) hS oJ h he hz
  exact {
    a := f.a.v h.a.1
    d := f.d.v h.d.1
    s := fun i l => (f.s i l).v fun e he hz => (sm e he hz).2.2.1 i l
    b := fun i => (f.b i).v fun e he hz => (sm e he hz).2.2.2.1 i
    p := fun i => (f.p i).v fun e he hz => (h.p.i i).1 e he hz |>.continuousAt
    x := fun R m j i => ((h.x j).i i).cut R m
    da := f.a.s h.a.1
    dd := f.d.s h.d.1
    du := f.u.s h.u.1
    st := fun i l => (f.s' i l).v fun e he hz => (LCC10.D_cd' (n := 0) ((sm e he hz).2.2.1 i l) _ (by simp)).continuousAt
    ds := fun m i l => (f.s i l).s (fun e he hz => (sm e he hz).2.2.1 i l) m
    db := fun i l => (f.b l).s (fun e he hz => (sm e he hz).2.2.2.1 l) i
    v := fun R m j i => ((h.v j).i i).cut R m }
/-- it fades as it should, off Z -/
structure Fd (Z : Set Space) (J : Set ℝ) (Φ : Rip k) : Prop where
  j : Fad Z J (jt Φ)
  u : De Z J 1 Φ.u
theorem fd_far : Fd Z J Φ := ⟨jt_Fad hS oJ h f, f.u.v h.u.1⟩
end
section
variable (hS : Home c K S Z) (oJ : IsOpen J) (h : Fair Z J Φ) (f : Fd Z J Φ)
include hS oJ h f
lemma sl0_Fad (hs : ∀ i l, De Z J 2 fun e => Φ.s e i l) : Fad Z J (sl0 Φ) where
  a := .zero
  d := .zero
  s _ _ := .zero
  b _ := .zero
  p _ := .zero
  x _ _ _ _ := De.zero.congr fun _ _ _ => mul_zero _
  da _ := .zero
  dd _ := .zero
  du _ := .zero
  st := hs
  ds _ _ _ := .zero
  db _ _ := .zero
  v R m j i := ((h.x j).i i).cut R m
lemma wt_De : De Z J 1 fun e => (1 + ‖place e‖)⁻¹ := De.plc (F := fun x => (1 + ‖x‖)⁻¹) (by fun_prop) (B := 1) fun x _ => by
  have := one_far x; rw [abs_of_pos (by positivity), pow_one, one_div]
lemma sli_Fad (i : Fin 3) : Fad Z J fun e => (1 + ‖place e‖)⁻¹ • sli i Φ e := by
  have F := f.j
  have w := wt_De hS oJ h f
  have o : ∀ {F : Event → ℝ} (l : Fin 3), De Z J 1 F → De Z J 2 fun e => (1 + ‖place e‖)⁻¹ * (Pi.single i (F e) : Fin 3 → ℝ) l := fun {F} l hF => by
    by_cases q : l = i
    · subst q; simp only [Pi.single_eq_same]; exact w.mul hF
    · simp only [Pi.single_eq_of_ne q, mul_zero]; exact .zero
  exact {
    a := De.zero.congr fun _ _ _ => mul_zero _
    d := De.zero.congr fun _ _ _ => mul_zero _
    s := fun _ _ => De.zero.congr fun _ _ _ => mul_zero _
    b := fun _ => De.zero.congr fun _ _ _ => mul_zero _
    p := fun _ => De.zero.congr fun _ _ _ => mul_zero _
    x := fun _ _ _ _ => De.zero.congr fun e _ _ => by change _ * (_ * (0 : ℝ)) = 0; ring
    da := fun l => o l F.a
    dd := fun l => o l F.d
    du := fun l => o l f.u
    st := fun _ _ => De.zero.congr fun _ _ _ => mul_zero _
    ds := fun m p q => by
      by_cases r : m = i
      · subst r; exact (w.mul (F.s p q)).congr fun e _ _ => by change _ * (Pi.single m (Φ.s e) : Fin 3 → Shape) m p q = _; rw [Pi.single_eq_same]; rfl
      · exact De.zero.congr fun e _ _ => by change _ * (Pi.single i (Φ.s e) : Fin 3 → Shape) m p q = _; rw [Pi.single_eq_of_ne r]; exact mul_zero _
    db := fun m l => by
      by_cases r : m = i
      · exact (w.mul (F.b l)).congr fun e _ _ => by change _ * (if m = i then Φ.b e l else 0) = _; rw [ite_eq_left r]; rfl
      · exact De.zero.congr fun e _ _ => by change _ * (if m = i then Φ.b e l else 0) = _; rw [ite_eq_right r]; exact mul_zero _
    v := fun _ _ _ _ => De.zero.congr fun e _ _ => by change _ * (_ * (0 : ℝ)) = 0; ring }
end

/-- G is a ripple that the action allows, and G' is how fast it changes; all that is asked of them off Z. So the difference of two such is one too -/
structure Mo (c : Par) (K : Fin k → Kind) (S : Rest) (Z : Set Space) (J : Set ℝ) (G G' : Rip k) : Prop where
  law : ∀ X, Bump Z J X → Integrable (two c K S G X) ∧ ∫ e, two c K S G X e = 0
  fair : Fair Z J G
  fair' : Fair Z J G'
  fd : Fd Z J G
  fd' : Fd Z J G'
  grow : ∀ e, e 0 ∈ J → place e ∉ Z → swell S G e = 0
  across : ∀ e, e 0 ∈ J → place e ∉ Z → ∀ j, ∑ i : Fin 3, D i.succ (fun z => G.s z i j) e = 0
  ra : ∀ e, e 0 ∈ J → place e ∉ Z → G'.a e = D 0 G.a e ∧ G'.d e = D 0 G.d e ∧ G'.u e = D 0 G.u e
  rs : ∀ e, e 0 ∈ J → place e ∉ Z → ∀ i j, G'.s e i j = D 0 (fun z => G.s z i j) e
  rb : ∀ e, e 0 ∈ J → place e ∉ Z → ∀ i, G'.b e i = D 0 (fun z => G.b z i) e ∧ G'.p e i = D 0 (fun z => G.p z i) e
  rx : ∀ e, e 0 ∈ J → place e ∉ Z → ∀ j i, G'.x j e i = D 0 (fun z => G.x j z i) e

theorem Around.mo (hL : w.Lam = 0) (E : Env (w.par S.mu) K S Z) (oJ : IsOpen J) (oc : J.OrdConnected) (A : Around w K S Z J G) : Mo (w.par S.mu) K S Z J G (rate G) where
  law X bX := first hL E.home oJ A.fair A.allowed bX
  fair := A.fair
  fair' := A.fair'
  fd := fd_far E.home oJ A.fair A.far
  fd' := fd_far E.home oJ A.fair' A.far'
  grow _ he hz := swell_zero hL E oJ oc A he hz
  across e he _ := A.across e he
  ra e he hz := ⟨ebb_eq ((A.fair.a.1 e he hz).differentiableAt (by simp)), ebb_eq ((A.fair.d.1 e he hz).differentiableAt (by simp)), ebb_eq ((A.fair.u.1 e he hz).differentiableAt (by simp))⟩
  rs _ _ _ _ _ := rfl
  rb _ _ _ _ := ⟨rfl, rfl⟩
  rx _ _ _ _ _ := rfl

section
variable {G' : Rip k} (E : Env c K S Z) (oJ : IsOpen J) (oc : J.OrdConnected) (A : Mo c K S Z J G G')
include E oJ oc A
/-- THE LAW: for every ripple Φ that fades and every function of time -/
theorem law (hΦ : Fair Z J Φ) (fΦ : Fd Z J Φ) (sΦ : ∀ i l, De Z J 2 fun e => Φ.s e i l) {T : ℝ → ℝ} (cT : ContDiff ℝ ∞ T) (kT : HasCompactSupport T) (sT : tsupport T ⊆ J) :
    ∫ t, T t * ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (jt Φ (pt t x)) = -∫ t, deriv T t * ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (sl0 Φ (pt t x)) := by
  have hS := E.home; have hG := A.fair
  have FG := A.fd.j
  have P := E.pol_De FG fΦ.j; have P0 := E.pol_De FG (sl0_Fad hS oJ hΦ fΦ sΦ)
  have Pi := fun i => E.pol_De FG (sli_Fad hS oJ hΦ fΦ i)
  have cT' : Continuous (deriv T) := (contDiff_infty_iff_deriv.1 cT).2.continuous
  have kT' : HasCompactSupport (deriv T) := kT.deriv
  have sT' : tsupport (deriv T) ⊆ J := (tsupport_deriv_subset (f := T)).trans sT
  have b := P.fub hS.closed oJ hS.thin le_rfl cT.continuous kT sT oc
  have b0 := P0.fub hS.closed oJ hS.thin le_rfl cT' kT' sT' oc
  have bi := fun i => (Pi i).fub hS.closed oJ hS.thin le_rfl cT.continuous kT sT oc
  simp only [place_pt] at b b0 bi
  rw [← b.2, ← b0.2, eq_neg_iff_add_eq_zero, ← integral_add b.1 b0.1]
  have null : ∀ᵐ e : Event, place e ∉ Z := by have := place_null (Z := Z) hS.thin; rw [ae_iff]; simpa using this
  set Θ : ℝ → Event → ℝ := fun R e => T (e 0) * cut R (place e) with hΘ
  have cΘ : ∀ R, ContDiff ℝ ∞ (Θ R) := fun R => (cT.comp (by fun_prop : ContDiff ℝ ∞ fun e : Event => e 0)).mul ((cut_cd R).comp place_cd)
  -- the change: Φ, times T, cut at R
  have bX : ∀ R, 1 ≤ R → Bump Z J (mulr (Θ R) Φ) := fun R hR => by
    have R0 : 0 < R := by linarith
    refine ⟨hΦ.mulr hS.thin oJ (cΘ R), (fun q : ℝ × Space => pt q.1 q.2) '' (tsupport T ×ˢ tsupport (cut R)), (kT.isCompact.prod (cut_cs R0).isCompact).image pt_cd.continuous, by rintro _ ⟨⟨s, x⟩, ⟨hs, _⟩, rfl⟩; exact (sT hs : s ∈ J), fun e he => ?_⟩
    have : Θ R e = 0 := by
      by_cases h1 : e 0 ∈ tsupport T
      · simp only [hΘ]; rw [image_eq_zero_of_notMem_tsupport (f := cut R) (x := place e) fun h2 => he ⟨(e 0, place e), ⟨h1, h2⟩, pt_place e⟩, mul_zero]
      · simp only [hΘ]; rw [image_eq_zero_of_notMem_tsupport h1, zero_mul]
    simp only [mulr, this, zero_smul, implies_true, and_self]
  have key : ∀ R, 1 ≤ R → ∫ e, two c K S G (mulr (Θ R) Φ) e = 0 := fun R hR => (A.law _ (bX R hR)).2
  have form : ∀ R, ∀ e, place e ∉ Z → two c K S G (mulr (Θ R) Φ) e = cut R (place e) * (T (e 0) * pol (QQ c K S (place e)) (jt G e) (jt Φ e) + deriv T (e 0) * pol (QQ c K S (place e)) (jt G e) (sl0 Φ e))
      + ∑ i : Fin 3, sl (cut R) (place e) i * (1 + ‖place e‖) * (T (e 0) * pol (QQ c K S (place e)) (jt G e) ((1 + ‖place e‖)⁻¹ • sli i Φ e)) := fun R e hz => by
    by_cases he : e 0 ∈ J
    · have q := quad_at hS oJ hG he hz
      have dc : ∀ i : Fin 3, D i.succ (fun e => cut R (place e)) e = sl (cut R) (place e) i := fun i => D_place ((cut_cd R).differentiable (by simp) _) i
      have d0 : D 0 (Θ R) e = deriv T (e 0) * cut R (place e) := by
        have := HasD.tm (c := 0) (cT.differentiable (by simp) (e 0)).hasDerivAt (HasD.of (c := 0) ((cut_cd R).comp place_cd).contDiffAt (e := e))
        have z : D 0 (cut R ∘ place) e = 0 := D_place0 ((cut_cd R).differentiable (by simp) _)
        rw [z] at this; simpa using this.v
      have di : ∀ i : Fin 3, D i.succ (Θ R) e = T (e 0) * sl (cut R) (place e) i := fun i => by
        have := HasD.tm (c := i.succ) (cT.differentiable (by simp) (e 0)).hasDerivAt (HasD.of (c := i.succ) ((cut_cd R).comp place_cd).contDiffAt (e := e))
        have z : D i.succ (cut R ∘ place) e = sl (cut R) (place e) i := dc i
        rw [z] at this; simp only [Fin.succ_ne_zero, ite_false, zero_mul, zero_add] at this; exact this.v
      unfold two; rw [A.grow e he hz, jt_mulr hS oJ hΦ (cΘ R) he hz, q.pol_add, q.pol_add, q.pol_smul, q.pol_smul, q.pol_sum, d0]
      simp only [q.pol_smul, di, zero_mul, mul_zero, zero_div, sub_zero]
      have p := (one_far (place e)).ne'
      have s : ∀ i : Fin 3, T (e 0) * sl (cut R) (place e) i * pol (QQ c K S (place e)) (jt G e) (sli i Φ e) = sl (cut R) (place e) i * (1 + ‖place e‖) * (T (e 0) * ((1 + ‖place e‖)⁻¹ * pol (QQ c K S (place e)) (jt G e) (sli i Φ e))) := fun i => by field_simp
      rw [Finset.sum_congr rfl fun i _ => s i]; simp only [hΘ]; ring
    · have t0 : T (e 0) = 0 := image_eq_zero_of_notMem_tsupport fun k => he (sT k)
      have t1 : deriv T (e 0) = 0 := image_eq_zero_of_notMem_tsupport fun k => he (sT' k)
      rw [t0, t1]; simp only [zero_mul, mul_zero, add_zero, Finset.sum_const_zero]
      -- the change is zero near e
      have o : ∀ᶠ z in 𝓝 e, Θ R z = 0 := by
        have c0 : ContinuousAt (fun z : Event => z 0) e := (continuous_apply 0).continuousAt
        filter_upwards [c0.eventually ((isClosed_tsupport T).isOpen_compl.mem_nhds fun k => he (sT k))] with z hz; simp only [hΘ]; rw [image_eq_zero_of_notMem_tsupport hz, zero_mul]
      have D0 : ∀ (F : Event → ℝ) c, D c (fun z => Θ R z * F z) e = 0 := fun F c => by rw [D_near (F := fun _ => 0) (o.mono fun z hz => by simp only [hz, zero_mul]) c]; exact (HasD.const 0).v
      have j0 : jt (mulr (Θ R) Φ) e = 0 := by
        have z := o.self_of_nhds
        refine Prod.ext ?_ (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
        · simp only [jt, mulr, z, zero_smul]; rfl
        · funext i; exact D0 _ _
        · funext i; exact D0 _ _
        · funext i; exact D0 _ _
        · funext i j; exact D0 (fun z => Φ.s z i j) _
        · funext m i j; exact D0 (fun z => Φ.s z i j) _
        · funext i j; exact D0 (fun z => Φ.b z j) _
        · funext j; ext i; exact D0 (fun z => Φ.x j z i) _
      have sw : swell S (mulr (Θ R) Φ) e = 0 := by
        have sb : spread (mulr (Θ R) Φ).b e = 0 := Finset.sum_eq_zero fun i _ => D0 (fun z => Φ.b z i) _
        have sl' : spread (mulr (Θ R) Φ).l e = 0 := Finset.sum_eq_zero fun i _ => D0 (fun z => Φ.l z i) _
        have dd : D 0 (mulr (Θ R) Φ).d e = 0 := D0 _ _
        have bb : (mulr (Θ R) Φ).b e = 0 := by change Θ R e • _ = _; rw [o.self_of_nhds, zero_smul]
        unfold swell; rw [sb, sl', dd, bb, inner_zero_left]; simp
      have t := two_diff hS hz
      unfold two; rw [j0, sw, (QQ_quad c K S t.1 t.2).pol_zero]; ring
  obtain ⟨M, M0, hM⟩ := cut_slope
  have lim : Tendsto (fun R => ∫ e, two c K S G (mulr (Θ R) Φ) e) atTop (𝓝 (∫ e, (T (e 0) * pol (QQ c K S (place e)) (jt G e) (jt Φ e) + deriv T (e 0) * pol (QQ c K S (place e)) (jt G e) (sl0 Φ e)))) := by
    refine tendsto_integral_filter_of_dominated_convergence (fun e => ‖T (e 0) * pol (QQ c K S (place e)) (jt G e) (jt Φ e) + deriv T (e 0) * pol (QQ c K S (place e)) (jt G e) (sl0 Φ e)‖ + ∑ i : Fin 3, M * ‖T (e 0) * pol (QQ c K S (place e)) (jt G e) ((1 + ‖place e‖)⁻¹ • sli i Φ e)‖) ?_ ?_ ?_ ?_
    · filter_upwards [eventually_ge_atTop 1] with R hR; exact (A.law _ (bX R hR)).1.aestronglyMeasurable
    · filter_upwards [eventually_ge_atTop 1] with R hR
      refine null.mono fun e hz => ?_
      rw [form R e hz]
      refine (norm_add_le _ _).trans (add_le_add ?_ ((norm_sum_le _ _).trans (Finset.sum_le_sum fun i _ => ?_)))
      · rw [norm_mul, Real.norm_of_nonneg (cut_01 R _).1]; exact mul_le_of_le_one_left (norm_nonneg _) (cut_01 R _).2
      · rw [norm_mul]; refine mul_le_mul_of_nonneg_right ?_ (norm_nonneg _)
        have p := one_far (place e)
        rw [norm_mul, Real.norm_of_nonneg p.le, ← le_div_iff₀ p]
        have := (sl_le (cut R) (place e) i).trans ((grad_norm _ _).le.trans (hM R hR (place e))); exact this
    · exact (b.1.add b0.1).norm.add (integrable_finsetSum _ fun i _ => (bi i).1.norm.const_mul M)
    · refine null.mono fun e hz => tendsto_const_nhds.congr' ?_
      filter_upwards [cut_one (place e)] with R hR
      rw [form R e hz, hR.self_of_nhds]
      have : ∀ i, sl (cut R) (place e) i = 0 := fun i => by unfold sl; rw [hR.fderiv_eq]; simp
      simp only [this, zero_mul, Finset.sum_const_zero, add_zero, one_mul]
  exact tendsto_nhds_unique lim (tendsto_const_nhds.congr' ((eventually_ge_atTop 1).mono fun R hR => (key R hR).symm))

/-- slice by slice, for changes that neither shape the slices nor move matter -/
theorem law_slice (hΦ : Fair Z J Φ) (fΦ : Fd Z J Φ) (s0 : ∀ e, Φ.s e = 0) (x0 : ∀ j e, Φ.x j e = 0) (ht : t ∈ J) : ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (jt Φ (pt t x)) = 0 := by
  have hS := E.home
  have P := E.pol_De A.fd.j fΦ.j
  have cP := P.cont hS.closed oJ hS.thin le_rfl; simp only [place_pt] at cP
  refine still0 oJ (g := fun t => ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (jt Φ (pt t x))) cP (fun T cT kT sT => ?_) t ht
  rw [law E oJ oc A hΦ fΦ (fun i l => De.zero.congr fun e _ _ => by rw [s0]; rfl) cT kT sT, neg_eq_zero]
  refine (integral_congr_ae (.of_forall fun t => ?_)).trans (integral_zero _ _)
  have nz : ∀ᵐ x : Space, x ∉ Z := by rw [ae_iff]; simpa using hS.thin
  have : ∫ x : Space, pol (QQ c K S x) (jt G (pt t x)) (sl0 Φ (pt t x)) = 0 := by
    refine (integral_congr_ae (nz.mono fun x hx => ?_)).trans (integral_zero _ _)
    have z : sl0 Φ (pt t x) = 0 := by unfold sl0; rw [s0]; simp only [x0]; rfl
    have t := two_diff hS hx
    simp only [z]; exact (QQ_quad c K S t.1 t.2).pol_zero _
  simp only [this, mul_zero]
end
end LCC14
