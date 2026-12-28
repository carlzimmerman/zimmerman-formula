import LCC20_First
import LCC19_p13KindD
import LCC19_p13Two2
import LCC19_p15Drift4
/-! WHAT A RATE OF CHANGE IS PAIRED WITH. If the metric begins to change at an event at the rate X, the action's density changes by a number times X: by how the slice bends (k_ij, the helper's part taken off) for the lengths, by the slopes of sqrt(h)/N for the drift, by nothing for the clock's rate. No other field's slope in time stands in the action, but for the speeds of matter, whose pair is the momentum. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC20
open LCC1 LCC2 LCC3 LCC13
open LCC19.Whole
open LCC4 (HasD D_near)
open LCC9 (spread Glued)
open LCC10 (Shape Real3 mix qi up sD hof hmul)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k}

/-- the pair of a rate of change X of all fields but the places -/
noncomputable def cov (w : Law) (S : Story k) (X : Chg) (e : Event) : ℝ := fderiv ℝ (Den w) (big S.F S.l e) (see ((0 : Chg), (Pi.single 0 X : Fin 4 → Chg)))
lemma Ba_cov (f : Event → Chg) (e : Event) : Ba w S f e = cov w S (f e) e := rfl
/-- only the metric's part of X is read -/
lemma see_first (X : Chg) : see ((0 : Chg), (Pi.single 0 X : Fin 4 → Chg)) = ((0, fun c => if c = 0 then X.1 else 0), 0, 0, 0) := by
  rw [see_eq]
  refine Prod.ext (Prod.ext rfl (funext fun c => ?_)) (Prod.ext ?_ (Prod.ext rfl ?_))
  · show ((Pi.single 0 X : Fin 4 → Chg) c).1 = _
    by_cases h : c = 0
    · subst h; simp
    · simp [h]
  · refine Prod.ext (Prod.ext rfl (funext fun i => ?_)) (Prod.ext (Prod.ext rfl (funext fun i => ?_)) (Prod.ext (Prod.ext rfl (funext fun i => ?_)) (Prod.ext rfl (funext fun i => ?_)))) <;>
      · show _ = (0 : ℝ); simp
  · show ∑ i : Fin 3, ((Pi.single 0 X : Fin 4 → Chg) i.succ).2.2.2 i = 0
    exact Finset.sum_eq_zero fun i _ => by rw [Pi.single_eq_of_ne (Fin.succ_ne_zero i)]; rfl
lemma cov_metric (X : Chg) (e : Event) : cov w S X e = cov w S (X.1, 0, 0, 0) e := by unfold cov; rw [see_first, see_first]
lemma cov_add (X Y : Chg) (e : Event) : cov w S (X + Y) e = cov w S X e + cov w S Y e := by
  unfold cov
  rw [show ((0 : Chg), (Pi.single 0 (X + Y) : Fin 4 → Chg)) = ((0 : Chg), (Pi.single 0 X : Fin 4 → Chg)) + ((0 : Chg), (Pi.single 0 Y : Fin 4 → Chg)) from Prod.ext (add_zero _).symm (Pi.single_add _ _ _), map_add, map_add]
lemma cov_smul (r : ℝ) (X : Chg) (e : Event) : cov w S (r • X) e = r * cov w S X e := by
  unfold cov
  rw [show ((0 : Chg), (Pi.single 0 (r • X) : Fin 4 → Chg)) = r • ((0 : Chg), (Pi.single 0 X : Fin 4 → Chg)) from Prod.ext (smul_zero _).symm (Pi.single_smul _ _ _), map_smul, map_smul]; rfl

lemma line_has {Q : Type*} [NormedAddCommGroup Q] [NormedSpace ℝ Q] {Φ : Q → ℝ} {x : Q} (δ : Q) (h : DifferentiableAt ℝ Φ x) : HasDerivAt (fun r : ℝ => Φ (x + r • δ)) (fderiv ℝ Φ x δ) 0 := by
  have L : HasDerivAt (fun r : ℝ => x + r • δ) δ 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const δ).const_add x
  have h' : HasFDerivAt Φ (fderiv ℝ Φ x) (x + (0 : ℝ) • δ) := by rw [zero_smul, add_zero]; exact h.hasFDerivAt
  exact h'.comp_hasDerivAt (0 : ℝ) L

section at_e
variable (oJ : IsOpen J) (M : LCC19.Motion w K J A S) {e : Event} (he : e 0 ∈ J)

/-- the metric that begins to change at e at the rate r X -/
noncomputable def tilt (S : Story k) (e : Event) (X : Tab) (r : ℝ) : World k := { S.F with g := fun z => S.F.g z + (r * (z 0 - e 0)) • X }
lemma time_has (e : Event) (c : Fin 4) (r : ℝ) (x : ℝ) : HasD c (fun z : Event => r * (z 0 - e 0) * x) (if c = 0 then r * x else 0) e := by
  have h : HasFDerivAt (fun z : Event => r * (z 0 - e 0) * x) ((r * x) • (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0)) e := by
    have a : HasFDerivAt (fun z : Event => z 0) (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0) e := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).hasFDerivAt
    refine ((a.sub_const (e 0)).const_mul r |>.mul_const x).congr_fderiv ?_
    ext v; simp; ring
  have d : HasD c (fun z : Event => r * (z 0 - e 0) * x) (D c (fun z : Event => r * (z 0 - e 0) * x) e) e := hof h.differentiableAt
  have v : D c (fun z : Event => r * (z 0 - e 0) * x) e = if c = 0 then r * x else 0 := by
    unfold LCC2.D; rw [h.fderiv]
    by_cases hc : c = 0
    · subst hc; simp
    · simp [hc]
  rwa [v] at d
include M he
lemma tilt_big (X : Tab) (r : ℝ) : big (tilt S e X r) S.l e = big S.F S.l e + r • see ((0 : Chg), (Pi.single 0 ((fun a b => X a b, 0, 0, 0) : Chg) : Fin 4 → Chg)) := by
  rw [see_first]
  refine Prod.ext (Prod.ext ?_ (funext fun c => funext fun a => funext fun b => ?_)) (Prod.ext ?_ (Prod.ext ?_ ?_))
  · funext a b; show S.F.g e a b + (r * (e 0 - e 0)) * X a b = S.F.g e a b + r * 0; ring
  · show D c (fun z => S.F.g z a b + (r * (z 0 - e 0)) * X a b) e = D c (fun z => S.F.g z a b) e + r * (if c = 0 then (fun a b => X a b : TT) else 0) a b
    rw [((hof (c := c) ((g1 M.toFits he a b).differentiableAt (by simp))).add (time_has e c r (X a b))).v]
    by_cases hc : c = 0
    · simp [hc]
    · simp [hc]
  · show _ = _ + r • (0 : Nb × Nb × Nb × Nb); rw [smul_zero, add_zero]; rfl
  · show _ = _ + r • (0 : Space × Space × Space × Space); rw [smul_zero, add_zero]; rfl
  · show _ = _ + r * (0 : ℝ); rw [mul_zero, add_zero]; rfl
omit M he in
lemma tilt_spot (X : Tab) (r : ℝ) (v : Event → Space) : (tilt S e X r).g (spot v e) = S.F.g (spot v e) := by
  show S.F.g (spot v e) + (r * (spot v e 0 - e 0)) • X = _; rw [spot_time, sub_self, mul_zero, zero_smul, add_zero]
/-- the density where the metric begins to change -/
lemma tilt_dens (X : Tab) (r : ℝ) : LCC11.dens w K (tilt S e X r) S.l e = Den w (big S.F S.l e + r • see ((0 : Chg), (Pi.single 0 ((fun a b => X a b, 0, 0, 0) : Chg) : Fin 4 → Chg))) - ∑ j, Mat (K j).f (((K j).M (place e), (K j).m (place e), dash (S.F.v j) e), there S.F (spot (S.F.v j) e)) := by
  have g0 : (tilt S e X r).g e = S.F.g e := by show S.F.g e + (r * (e 0 - e 0)) • X = _; rw [sub_self, mul_zero, zero_smul, add_zero]
  rw [dens_big w K (tilt S e X r) S.l (fun a b => ?_) (by rw [g0]; exact runs M.toFits he), tilt_big M he]
  · congr 1
    refine Finset.sum_congr rfl fun j _ => ?_
    refine congrArg (Mat (K j).f) (Prod.ext rfl (Prod.ext ?_ rfl))
    funext a b
    show (tilt S e X r).g (spot (S.F.v j) e) a b = _; rw [tilt_spot]; rfl
  · show ContDiffAt ℝ 1 (fun z => S.F.g z a b + (r * (z 0 - e 0)) * X a b) e
    exact (g1 M.toFits he a b).add (by fun_prop)
/-- the pair of X is how the density starts to change with r -/
lemma cov_of (X : Tab) {v : ℝ} (h : HasDerivAt (fun r : ℝ => LCC11.dens w K (tilt S e X r) S.l e) v 0) : cov w S (fun a b => X a b, 0, 0, 0) e = v := by
  have a := (line_has (see ((0 : Chg), (Pi.single 0 ((fun a b => X a b, 0, 0, 0) : Chg) : Fin 4 → Chg))) ((den_cd M.toFits he).differentiableAt (by simp))).sub_const (∑ j, Mat (K j).f (((K j).M (place e), (K j).m (place e), dash (S.F.v j) e), there S.F (spot (S.F.v j) e)))
  refine a.unique (h.congr_of_eventuallyEq (Eventually.of_forall fun r => ?_))
  exact (tilt_dens M he X r).symm

/-! ### the lengths -/
omit M he in
lemma det_near {h' : Event → Shape} (c : ContinuousAt h' e) (d : 0 < (Matrix.of (h' e)).det) : ∀ᶠ z in 𝓝 e, 0 < (Matrix.of (h' z)).det := by
  have c' : Continuous fun h : Shape => (Matrix.of h : Matrix (Fin 3) (Fin 3) ℝ).det := by
    have : Continuous fun h : Shape => (Matrix.of h : Matrix (Fin 3) (Fin 3) ℝ) := continuous_id
    exact this.matrix_det
  exact (c'.continuousAt.comp c).eventually (lt_mem_nhds d)
include oJ in
/-- for the lengths: how the slice bends -/
theorem cov_shape {X : Shape} (sX : ∀ i j, X i j = X j i) :
    cov w S (fun a b => mix 0 0 X a b, 0, 0, 0) e = S.root e * (∑ i, ∑ j, S.mb e i j * up (S.q e) X j i - S.grow e * ∑ i, up (S.q e) X i i) / (16 * Real.pi * w.c.G) := by
  let δ : Jets := ((0, fun _ => 0), (0, fun c => if c = 0 then X else 0), 0, ((0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0), (0, fun _ => 0)), (0, 0, 0, 0))
  refine cov_of M he _ ?_
  rw [← LCC19.Gd_rate M he X]
  have G := LCC19.Gd_has M he δ
  refine (G.sub_const (∑ j, Lump ((K j).M (place e)) ((K j).m (place e)) (K j).f (S.N (spot (S.F.v j) e)) (S.h (spot (S.F.v j) e)) (S.N (spot (S.F.v j) e) * S.F.y (spot (S.F.v j) e)) (S.N (spot (S.F.v j) e) * S.F.kap (spot (S.F.v j) e)) (dash (S.F.v j) e))).congr_of_eventuallyEq (Eventually.of_forall fun r => ?_)
  -- the shape that begins to change
  let h' : Event → Shape := fun z i j => S.h z i j + r * (z 0 - e 0) * X i j
  have nJ : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ J := (oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he
  have h0 : ∀ z : Event, z 0 = e 0 → h' z = S.h z := fun z hz => by funext i j; show S.h z i j + r * (z 0 - e 0) * X i j = _; rw [hz]; ring
  have dh : ∀ i j, DifferentiableAt ℝ (fun z => h' z i j) e := fun i j => ((M.h2 he i j).differentiableAt (by simp)).add (by fun_prop)
  have ch : ContinuousAt h' e := continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => (dh i j).continuousAt
  have mx : ∀ z, (tilt S e (mix 0 0 X) r).g z = mix (S.N z) 0 (h' z) := fun z => by
    show S.F.g z + (r * (z 0 - e 0)) • mix 0 0 X = _
    rw [M.told]; ext a b
    refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
    · simp
    · simp
    · simp
    · simp [h']
  have t := dens_told w K (F := tilt S e (mix 0 0 X) r) (N := S.N) (h := h') S.l (e := e)
    (by filter_upwards [nJ, det_near ch (by rw [h0 e rfl]; exact M.det he)] with z hz d
        exact ⟨mx z, M.N.2 z hz, d, fun i j => by show S.h z i j + _ = S.h z j i + _; rw [M.symm hz i j, sX i j]⟩)
    ((M.n1 he).differentiableAt (by simp)) dh
    (fun j => ⟨mx _, M.N.2 (spot (S.F.v j) e) he, by rw [h0 _ (spot_time _ _)]; exact M.det (e := spot (S.F.v j) e) he⟩)
  show LCC11.dens w K (tilt S e (mix 0 0 X) r) S.l e = _
  rw [t]
  have hs : ∀ j, h' (spot (S.F.v j) e) = S.h (spot (S.F.v j) e) := fun j => h0 _ (spot_time _ _)
  congr 1
  · refine congrArg (Act w) (Prod.ext (Prod.ext ?_ ?_) (Prod.ext (Prod.ext ?_ ?_) (Prod.ext ?_ (Prod.ext ?_ ?_))))
    · show S.N e = S.N e + r * 0; ring
    · funext i; show D i.succ S.N e = D i.succ S.N e + r * 0; ring
    · show h' e = S.h e + r • (0 : Shape); rw [h0 e rfl, smul_zero, add_zero]
    · funext c i j
      show D c (fun z => S.h z i j + r * (z 0 - e 0) * X i j) e = D c (fun z => S.h z i j) e + r * (if c = 0 then X else 0) i j
      rw [((hof (c := c) ((M.h2 he i j).differentiableAt (by simp))).add (time_has e c r (X i j))).v]
      by_cases hc : c = 0
      · simp [hc]
      · simp [hc]
    · show spread S.l e = spread S.l e + r * 0; ring
    · refine Prod.ext (Prod.ext ?_ (funext fun i => ?_)) (Prod.ext (Prod.ext ?_ (funext fun i => ?_)) (Prod.ext (Prod.ext ?_ (funext fun i => ?_)) (Prod.ext ?_ (funext fun i => ?_)))) <;> exact (by simp : ∀ x : ℝ, x = x + r * 0) _
    · show _ = _ + r • (0 : Space × Space × Space × Space); rw [smul_zero, add_zero]; rfl
  · exact Finset.sum_congr rfl fun j _ => by
      show Lump ((K j).M (place e)) ((K j).m (place e)) (K j).f (S.N (spot (S.F.v j) e)) (h' (spot (S.F.v j) e)) (S.N (spot (S.F.v j) e) * S.F.y (spot (S.F.v j) e)) (S.N (spot (S.F.v j) e) * S.F.kap (spot (S.F.v j) e)) (dash (S.F.v j) e) = _
      rw [hs j]

/-! ### the clock's rate -/
include oJ in
/-- for the clock's rate: nothing -/
theorem cov_clock (x : ℝ) : cov w S (fun a b => (Matrix.single (0 : Fin 4) (0 : Fin 4) x : Tab) a b, 0, 0, 0) e = 0 := by
  refine cov_of M he _ ((hasDerivAt_const (0 : ℝ) (LCC11.dens w K S.F S.l e)).congr_of_eventuallyEq (Eventually.of_forall fun r => ?_))
  let N' : Event → ℝ := fun z => √(S.N z ^ 2 - r * (z 0 - e 0) * x)
  have nJ : ∀ᶠ z : Event in 𝓝 e, z 0 ∈ J := (oJ.preimage (continuous_apply (0 : Fin 4))).mem_nhds he
  have n := M.N.2 e he
  have cN : ContDiffAt ℝ 1 (fun z => S.N z ^ 2 - r * (z 0 - e 0) * x) e := ((M.n1 he).pow 2).sub (by fun_prop)
  have p0 : 0 < S.N e ^ 2 - r * (e 0 - e 0) * x := by rw [sub_self, mul_zero, zero_mul, sub_zero]; positivity
  have np : ∀ᶠ z in 𝓝 e, 0 < S.N z ^ 2 - r * (z 0 - e 0) * x := cN.continuousAt.eventually (lt_mem_nhds p0)
  have N0 : ∀ z : Event, z 0 = e 0 → N' z = S.N z := fun z hz => by
    have : 0 < S.N z := M.N.2 z (by rw [hz]; exact he)
    show √(S.N z ^ 2 - r * (z 0 - e 0) * x) = _; rw [hz, sub_self, mul_zero, zero_mul, sub_zero, Real.sqrt_sq this.le]
  have dN : DifferentiableAt ℝ N' e := (cN.sqrt p0.ne').differentiableAt (by simp)
  have DN : ∀ i : Fin 3, D i.succ N' e = D i.succ S.N e := fun i => by
    have a := (hof (c := i.succ) ((M.n1 he).differentiableAt (by simp)))
    have b : HasD i.succ (fun z => S.N z ^ 2 - r * (z 0 - e 0) * x) (2 * S.N e * D i.succ S.N e - 0) e := by
      have q : (fun z => S.N z ^ 2 - r * (z 0 - e 0) * x) = fun z => S.N z * S.N z - r * (z 0 - e 0) * x := funext fun z => by ring
      rw [q]; have t := time_has e i.succ r x; rw [ite_eq_right (Fin.succ_ne_zero i)] at t
      have m := (hmul a a).sub t
      have q2 : D i.succ S.N e * S.N e + D i.succ S.N e * S.N e - 0 = 2 * S.N e * D i.succ S.N e - 0 := by ring
      first | exact q2 ▸ m | (convert m using 1; ring)
    have s := (Real.hasDerivAt_sqrt p0.ne').comp_hasFDerivAt e (cN.differentiableAt (by simp)).hasFDerivAt
    have v : D i.succ N' e = 1 / (2 * √(S.N e ^ 2 - r * (e 0 - e 0) * x)) * D i.succ (fun z => S.N z ^ 2 - r * (z 0 - e 0) * x) e := by
      show fderiv ℝ ((fun x => √x) ∘ fun z => S.N z ^ 2 - r * (z 0 - e 0) * x) e _ = _
      rw [s.fderiv]; rfl
    rw [v, b.v, show √(S.N e ^ 2 - r * (e 0 - e 0) * x) = S.N e from N0 e rfl]; field_simp; ring
  have mx : ∀ z, 0 < S.N z ^ 2 - r * (z 0 - e 0) * x → (tilt S e (Matrix.single 0 0 x) r).g z = mix (N' z) 0 (S.h z) := fun z hz => by
    show S.F.g z + (r * (z 0 - e 0)) • Matrix.single 0 0 x = _
    rw [M.told]; ext a b
    refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
    · have : N' z ^ 2 = S.N z ^ 2 - r * (z 0 - e 0) * x := Real.sq_sqrt hz.le
      simp only [Matrix.add_apply, Matrix.smul_apply, Matrix.single_apply_same, smul_eq_mul]
      simp; rw [this]; ring
    · simp [Matrix.single, (Fin.succ_ne_zero _).symm]
    · simp [Matrix.single, (Fin.succ_ne_zero _).symm]
    · simp [Matrix.single, (Fin.succ_ne_zero _).symm]
  have sp : ∀ j, N' (spot (S.F.v j) e) = S.N (spot (S.F.v j) e) := fun j => N0 _ (spot_time _ _)
  have pp : ∀ j, 0 < S.N (spot (S.F.v j) e) ^ 2 - r * (spot (S.F.v j) e 0 - e 0) * x := fun j => by
    have := M.N.2 (spot (S.F.v j) e) he
    rw [spot_time, sub_self, mul_zero, zero_mul, sub_zero]; positivity
  have t := dens_told w K (F := tilt S e (Matrix.single 0 0 x) r) (N := N') (h := S.h) S.l (e := e)
    (by filter_upwards [nJ, np] with z hz d using ⟨mx z d, Real.sqrt_pos.2 d, M.det hz, M.symm hz⟩)
    dN (fun i j => (M.h2 he i j).differentiableAt (by simp))
    (fun j => ⟨mx _ (pp j), Real.sqrt_pos.2 (pp j), M.det (e := spot (S.F.v j) e) he⟩)
  have t0 := dens_told w K (F := S.F) (N := S.N) (h := S.h) S.l (e := e)
    (nJ.mono fun z hz => ⟨M.told z, M.N.2 z hz, M.det hz, M.symm hz⟩) ((M.n1 he).differentiableAt (by simp)) (fun i j => (M.h2 he i j).differentiableAt (by simp))
    (fun j => ⟨M.told _, M.N.2 (spot (S.F.v j) e) he, M.det (e := spot (S.F.v j) e) he⟩)
  show LCC11.dens w K (tilt S e (Matrix.single 0 0 x) r) S.l e = LCC11.dens w K S.F S.l e
  rw [t, t0]
  congr 1
  · refine congrArg (Act w) ?_
    unfold jets; simp only [DN, N0 e rfl]; rfl
  · exact Finset.sum_congr rfl fun j _ => by
      show Lump ((K j).M (place e)) ((K j).m (place e)) (K j).f (N' (spot (S.F.v j) e)) (S.h (spot (S.F.v j) e)) (N' (spot (S.F.v j) e) * S.F.y (spot (S.F.v j) e)) (N' (spot (S.F.v j) e) * S.F.kap (spot (S.F.v j) e)) (dash (S.F.v j) e) = _
      rw [sp j]

/-! ### the drift -/
open LCC15.Drift (cross) in
open LCC19.Drift in
include oJ in
/-- for the drift: the slopes of sqrt(h)/N -/
theorem cov_drift (η : Fin 3 → ℝ) : cov w S (fun a b => LCC15.Drift.cross η a b, 0, 0, 0) e = LCC15.Drift.kap0 w * ∑ i : Fin 3, D i.succ (LCC15.Drift.fo S) e * ∑ j, S.q e i j * η j := by
  refine cov_of M he _ ?_
  let η' : Event → Fin 3 → ℝ := fun z j => (z 0 - e 0) * η j
  have e1 : ∀ z, ContDiffAt ℝ 1 η' z := fun z => contDiffAt_pi.2 fun j => by show ContDiffAt ℝ 1 (fun z : Event => (z 0 - e 0) * η j) z; fun_prop
  have x0 : ∀ i, ∀ z : Event, z 0 = e 0 → LCC15.Drift.xi S η' i z = 0 := fun i z hz => Finset.sum_eq_zero fun j _ => by show S.q z i j * ((z 0 - e 0) * η j) = 0; rw [hz]; ring
  have Dx : ∀ (i : Fin 3) (c : Fin 4), D c (LCC15.Drift.xi S η' i) e = if c = 0 then ∑ j, S.q e i j * η j else 0 := fun i c => by
    have a : ∀ j, HasD c (fun z => S.q z i j * ((z 0 - e 0) * η j)) (S.q e i j * (if c = 0 then η j else 0)) e := fun j => by
      have q := hof (c := c) ((LCC19.q_c2 M he i j).differentiableAt (by simp))
      have t := time_has e c 1 (η j)
      have t' : HasD c (fun z : Event => (z 0 - e 0) * η j) (if c = 0 then η j else 0) e := by simpa only [one_mul] using t
      have m := hmul q t'
      have v : D c (fun z => S.q z i j * ((z 0 - e 0) * η j)) e = S.q e i j * (if c = 0 then η j else 0) := by rw [m.v]; ring
      have d : DifferentiableAt ℝ (fun z : Event => S.q z i j * ((z 0 - e 0) * η j)) e := ((LCC19.q_c2 M he i j).differentiableAt (by simp)).mul (by fun_prop)
      rw [← v]; exact hof d
    have s : D c (LCC15.Drift.xi S η' i) e = ∑ j, S.q e i j * (if c = 0 then η j else 0) := by
      have : LCC15.Drift.xi S η' i = fun z => ∑ j, S.q z i j * ((z 0 - e 0) * η j) := rfl
      rw [this]; simp only [Fin.sum_univ_three]; exact (((a 0).add (a 1)).add (a 2)).v
    rw [s]; by_cases hc : c = 0
    · simp [hc]
    · simp [hc]
  have st := LCC19.Drift.start_is M oJ (LCC15.Drift.xi S η') he
  have val : LCC15.Drift.start w S (LCC15.Drift.xi S η') e = LCC15.Drift.kap0 w * ∑ i : Fin 3, D i.succ (LCC15.Drift.fo S) e * ∑ j, S.q e i j * η j := by
    unfold LCC15.Drift.start LCC15.Drift.lie LCC15.Drift.dv
    simp only [Dx, x0 _ e rfl, Fin.succ_ne_zero, ite_true, ite_false]
    simp
  rw [val] at st
  refine (st.sub_const (∑ j, LCC15.Drift.Gm1 (0, LCC15.Drift.dam K S (LCC15.Drift.xi S η') j e))).congr_of_eventuallyEq (Eventually.of_forall fun r => ?_)
  have g : tilt S e (LCC15.Drift.cross η) r = { S.F with g := fun z => S.F.g z + r • LCC15.Drift.cross (η' z) } := by
    refine world_ext (funext fun z => ?_) rfl rfl rfl rfl rfl rfl rfl rfl rfl
    show S.F.g z + (r * (z 0 - e 0)) • LCC15.Drift.cross η = S.F.g z + r • LCC15.Drift.cross (η' z)
    congr 1
    ext a b
    refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
    · show (r * (z 0 - e 0)) * 0 = r * 0; ring
    · show (r * (z 0 - e 0)) * η j = r * ((z 0 - e 0) * η j); ring
    · show (r * (z 0 - e 0)) * η i = r * ((z 0 - e 0) * η i); ring
    · show (r * (z 0 - e 0)) * 0 = r * 0; ring
  show LCC11.dens w K (tilt S e (LCC15.Drift.cross η) r) S.l e = _
  rw [g, LCC19.Drift.dens_cross M oJ e1 he r]
  congr 1
  refine Finset.sum_congr rfl fun j _ => ?_
  have xs : ∀ i, LCC15.Drift.xi S η' i (spot (S.F.v j) e) = 0 := fun i => x0 i _ (spot_time _ _)
  unfold LCC15.Drift.dam LCC15.Drift.uu LCC15.Drift.Gm1
  simp [xs]
end at_e

/-- ALL TEN PARTS of the metric -/
theorem cov_sym (oJ : IsOpen J) (M : LCC19.Motion w K J A S) {e : Event} (he : e 0 ∈ J) (X : Chg) (sX : ∀ a b, X.1 a b = X.1 b a) :
    cov w S X e = S.root e * (∑ i, ∑ j, S.mb e i j * up (S.q e) (fun i j => X.1 i.succ j.succ) j i - S.grow e * ∑ i, up (S.q e) (fun i j => X.1 i.succ j.succ) i i) / (16 * Real.pi * w.c.G)
      + LCC15.Drift.kap0 w * ∑ i : Fin 3, D i.succ (LCC15.Drift.fo S) e * ∑ j, S.q e i j * X.1 0 j.succ := by
  have sp : ((X.1, 0, 0, 0) : Chg) = ((fun a b => mix 0 0 (fun i j => X.1 i.succ j.succ) a b, 0, 0, 0) + (fun a b => (Matrix.single (0 : Fin 4) (0 : Fin 4) (X.1 0 0) : Tab) a b, 0, 0, 0)) + (fun a b => LCC15.Drift.cross (fun j => X.1 0 j.succ) a b, 0, 0, 0) := by
    refine Prod.ext ?_ (Prod.ext (by simp) (Prod.ext (by simp) (by simp)))
    funext a b
    show X.1 a b = mix 0 0 (fun i j => X.1 i.succ j.succ) a b + (Matrix.single (0 : Fin 4) (0 : Fin 4) (X.1 0 0) : Tab) a b + LCC15.Drift.cross (fun j => X.1 0 j.succ) a b
    refine Fin.cases (Fin.cases ?_ (fun j => ?_) b) (fun i => Fin.cases ?_ (fun j => ?_) b) a
    · simp [LCC15.Drift.cross]
    · simp [LCC15.Drift.cross, Matrix.single, (Fin.succ_ne_zero _).symm]
    · simp [LCC15.Drift.cross, Matrix.single, (Fin.succ_ne_zero _).symm, sX i.succ 0]
    · simp [LCC15.Drift.cross, Matrix.single, (Fin.succ_ne_zero _).symm]
  rw [cov_metric, sp, cov_add, cov_add, cov_shape oJ M he fun i j => sX _ _, cov_clock oJ M he, cov_drift oJ M he, add_zero]
end LCC20
