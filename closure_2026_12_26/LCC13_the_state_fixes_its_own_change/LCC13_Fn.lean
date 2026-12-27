import LCC13_Sums
/-! What may be summed over a slice; tests that do not change in time; how a sum changes in time. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near)
open LCC9 (Glued cube cube_compact)
open LCC10 hiding Same Bump

/-- may be summed over the slice: no jumps there, fits the box -/
structure Fn (A t : ℝ) (f : Event → ℝ) : Prop where
  c : Cs t f
  g : Glued A f
section fn
variable {A t : ℝ} {f g : Event → ℝ}
lemma Fn.const (a : ℝ) : Fn A t fun _ => a := ⟨fun _ _ => continuousAt_const, fun _ _ => rfl⟩
lemma Fn.add (h : Fn A t f) (h' : Fn A t g) : Fn A t fun e => f e + g e := ⟨fun e he => (h.c e he).add (h'.c e he), fun e i => by simp only [h.g e i, h'.g e i]⟩
lemma Fn.sub (h : Fn A t f) (h' : Fn A t g) : Fn A t fun e => f e - g e := ⟨fun e he => (h.c e he).sub (h'.c e he), fun e i => by simp only [h.g e i, h'.g e i]⟩
lemma Fn.mul (h : Fn A t f) (h' : Fn A t g) : Fn A t fun e => f e * g e := ⟨fun e he => (h.c e he).mul (h'.c e he), fun e i => by simp only [h.g e i, h'.g e i]⟩
lemma Fn.neg (h : Fn A t f) : Fn A t fun e => -f e := ⟨fun e he => (h.c e he).neg, fun e i => by simp only [h.g e i]⟩
lemma Fn.pow (h : Fn A t f) (n : ℕ) : Fn A t fun e => f e ^ n := ⟨fun e he => (h.c e he).pow n, fun e i => by simp only [h.g e i]⟩
lemma Fn.abs (h : Fn A t f) : Fn A t fun e => |f e| := ⟨fun e he => (h.c e he).abs, fun e i => by simp only [h.g e i]⟩
lemma Fn.sqrt (h : Fn A t f) : Fn A t fun e => √(f e) := ⟨fun e he => (h.c e he).sqrt, fun e i => by simp only [h.g e i]⟩
lemma Fn.div (h : Fn A t f) (h' : Fn A t g) (n : ∀ e, e 0 = t → g e ≠ 0) : Fn A t fun e => f e / g e := ⟨fun e he => (h.c e he).div (h'.c e he) (n e he), fun e i => by simp only [h.g e i, h'.g e i]⟩
lemma Fn.fin {ι : Type*} {s : Finset ι} {f : ι → Event → ℝ} (h : ∀ i, Fn A t (f i)) : Fn A t fun e => ∑ i ∈ s, f i e :=
  ⟨fun e he => tendsto_finsetSum _ fun i _ => (h i).c e he, fun e i => by simp only [fun j => (h j).g e i]⟩
lemma Test.fn (h : Test A t f) : Fn A t f := ⟨h.cs, h.glue⟩
lemma Test.dfn (h : Test A t f) (c : Fin 4) : Fn A t (D c f) := ⟨h.ds c, h.glue.D c⟩
lemma Test.const (a : ℝ) : Test A t fun _ => a := ⟨fun _ _ => contDiffAt_const, fun _ _ => rfl⟩
lemma Test.add (h : Test A t f) (h' : Test A t g) : Test A t fun e => f e + g e := ⟨fun e he => (h.c1 e he).add (h'.c1 e he), fun e i => by simp only [h.glue e i, h'.glue e i]⟩
lemma Test.sub (h : Test A t f) (h' : Test A t g) : Test A t fun e => f e - g e := ⟨fun e he => (h.c1 e he).sub (h'.c1 e he), fun e i => by simp only [h.glue e i, h'.glue e i]⟩
lemma Test.mul (h : Test A t f) (h' : Test A t g) : Test A t fun e => f e * g e := ⟨fun e he => (h.c1 e he).mul (h'.c1 e he), fun e i => by simp only [h.glue e i, h'.glue e i]⟩
lemma Test.div (h : Test A t f) (h' : Test A t g) (n : ∀ e, e 0 = t → g e ≠ 0) : Test A t fun e => f e / g e := ⟨fun e he => (h.c1 e he).div (h'.c1 e he) (n e he), fun e i => by simp only [h.glue e i, h'.glue e i]⟩
lemma Test.ofs (h : ContDiff ℝ ∞ f) (h' : Glued A f) : Test A t f := ⟨fun _ _ => h.contDiffAt.of_le (by simp), h'⟩
lemma Fn.spot {v : Event → Space} (hv : ∀ e, e 0 = t → ContinuousAt (LCC3.spot v) e) (gv : Glued A v) (h : Fn A t f) : Fn A t fun e => f (LCC3.spot v e) :=
  ⟨fun e he => ContinuousAt.comp (g := f) (h.c _ he) (hv e he), Glued_spot gv h.g⟩
lemma SFadd (h : Fn A t f) (h' : Fn A t g) : Sum A t (fun e => f e + g e) = Sum A t f + Sum A t g := Sum_add h.c h'.c
lemma SFsub (h : Fn A t f) (h' : Fn A t g) : Sum A t (fun e => f e - g e) = Sum A t f - Sum A t g := Sum_sub h.c h'.c
lemma SFle (h : Fn A t f) (h' : Fn A t g) (l : ∀ e, e 0 = t → f e ≤ g e) : Sum A t f ≤ Sum A t g := Sum_le h.c h'.c l
/-- slopes of sums and products, on the slice -/
lemma Test.D_add (h : Test A t f) (h' : Test A t g) (c : Fin 4) {e : Event} (he : e 0 = t) : D c (fun e => f e + g e) e = D c f e + D c g e := by
  unfold LCC2.D; rw [fderiv_fun_add (h.d he) (h'.d he)]; rfl
lemma Test.D_sub (h : Test A t f) (h' : Test A t g) (c : Fin 4) {e : Event} (he : e 0 = t) : D c (fun e => f e - g e) e = D c f e - D c g e := by
  unfold LCC2.D; rw [fderiv_fun_sub (h.d he) (h'.d he)]; rfl
lemma Test.D_mul (h : Test A t f) (h' : Test A t g) (c : Fin 4) {e : Event} (he : e 0 = t) : D c (fun e => f e * g e) e = D c f e * g e + f e * D c g e := by
  unfold LCC2.D; rw [fderiv_fun_mul (h.d he) (h'.d he)]; simp only [add_apply, smul_apply, smul_eq_mul]; ring
lemma D_num (a : ℝ) (c : Fin 4) (e : Event) : D c (fun _ => a) e = 0 := by unfold LCC2.D; rw [fderiv_const_apply]; rfl
/-- Cauchy and Schwarz for sums over the slice -/
lemma Sum_cs {r : Event → ℝ} (hr : Fn A t r) (r0 : ∀ e, e 0 = t → 0 ≤ r e) (h : Fn A t f) (h' : Fn A t g) :
    Sum A t (fun e => r e * (f e * g e)) ^ 2 ≤ Sum A t (fun e => r e * f e ^ 2) * Sum A t (fun e => r e * g e ^ 2) := by
  have k : ∀ x : ℝ, 0 ≤ Sum A t (fun e => r e * f e ^ 2) * (x * x) + 2 * Sum A t (fun e => r e * (f e * g e)) * x + Sum A t (fun e => r e * g e ^ 2) := fun x => by
    have a := Sum_nonneg (A := A) (f := fun e => r e * (x * f e + g e) ^ 2) fun e he => mul_nonneg (r0 e he) (sq_nonneg _)
    have b : Sum A t (fun e => r e * (x * f e + g e) ^ 2) = Sum A t (fun e => (x * x) * (r e * f e ^ 2) + (2 * x) * (r e * (f e * g e)) + r e * g e ^ 2) := Sum_congr fun e _ => by ring
    rw [b, SFadd (((Fn.const _).mul (hr.mul (h.pow 2))).add ((Fn.const _).mul (hr.mul (h.mul h')))) (hr.mul (h'.pow 2)), SFadd ((Fn.const _).mul (hr.mul (h.pow 2))) ((Fn.const _).mul (hr.mul (h.mul h'))), Sum_mul, Sum_mul] at a
    linarith
  have := discrim_le_zero k
  unfold discrim at this; nlinarith
end fn

/-- closes "may be summed" from what is at hand -/
macro "fn" : tactic => `(tactic| repeat' first | assumption | exact Fn.const _ | with_reducible apply Fn.add | with_reducible apply Fn.sub | with_reducible apply Fn.mul | with_reducible apply Fn.neg | with_reducible apply Fn.pow | with_reducible apply Fn.abs | (with_reducible apply Fn.fin; intro _) | with_reducible apply_assumption)


/-! ### along a line -/
lemma D_line {f : Event → ℝ} {e : Event} (h : DifferentiableAt ℝ f e) (c : Fin 4) : HasDerivAt (fun r : ℝ => f (e + r • (Pi.single c 1 : Event))) (D c f e) 0 := by
  have L : HasDerivAt (fun r : ℝ => e + r • (Pi.single c 1 : Event)) (Pi.single c 1 : Event) 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const (Pi.single c 1 : Event)).const_add e
  have h' : HasFDerivAt f (fderiv ℝ f e) (e + (0 : ℝ) • (Pi.single c 1 : Event)) := by rw [zero_smul, add_zero]; exact h.hasFDerivAt
  exact h'.comp_hasDerivAt (0 : ℝ) L

/-! ### a test told at one moment, the same at all moments -/
noncomputable def still (t : ℝ) (φ : Event → ℝ) (e : Event) : ℝ := φ (Fin.cons t fun i => e i.succ)
noncomputable def flat : Event →L[ℝ] Event := ContinuousLinearMap.pi (Fin.cons 0 fun i => ContinuousLinearMap.proj i.succ)
lemma flat_eq (t : ℝ) (e : Event) : (Fin.cons t fun i => e i.succ : Event) = Pi.single 0 t + flat e := by
  funext c; refine Fin.cases ?_ (fun i => ?_) c
  · simp [flat]
  · simp [flat]
section still
variable {A t : ℝ} {φ : Event → ℝ}
lemma still_eq (t : ℝ) (φ : Event → ℝ) : still t φ = fun e => φ (Pi.single 0 t + flat e) := funext fun e => by unfold still; rw [flat_eq]
lemma still_on {e : Event} (he : e 0 = t) : still t φ e = φ e := by unfold still; rw [cons_tail e he]
lemma still_c1 (h : Test A t φ) (e : Event) : ContDiffAt ℝ 1 (still t φ) e := by
  rw [still_eq]
  have a : ContDiffAt ℝ 1 φ (Pi.single 0 t + flat e) := h.c1 _ (by rw [← flat_eq]; rfl)
  exact ContDiffAt.comp (g := φ) (f := fun e => Pi.single 0 t + flat e) e a (contDiffAt_const.add flat.contDiff.contDiffAt)
lemma still_glue (h : Glued A φ) : Glued A (still t φ) := fun e i => by
  have : (Fin.cons t fun m => (e + A • (Pi.single i.succ 1 : Event)) m.succ : Event) = (Fin.cons t fun m => e m.succ : Event) + A • Pi.single i.succ 1 := by
    funext c; refine Fin.cases ?_ (fun m => ?_) c
    · simp
    · simp
  unfold still; rw [this, h]
lemma still_D (h : Test A t φ) {e : Event} (he : e 0 = t) (i : Fin 3) : D i.succ (still t φ) e = D i.succ φ e :=
  D_slice (fun e _ => (still_c1 h e).differentiableAt (by simp)) (fun _ he => h.d he) (fun _ he => still_on he) i he
lemma still_rate (h : Test A t φ) (e : Event) : D 0 (still t φ) e = 0 := by
  have a := D_line ((still_c1 h e).differentiableAt (by simp)) 0
  have b : (fun r : ℝ => still t φ (e + r • (Pi.single 0 1 : Event))) = fun _ => still t φ e := funext fun r => by unfold still; congr 2; funext i; simp
  rw [b] at a; exact a.unique (hasDerivAt_const _ _)
lemma still_test (h : Test A t φ) (s : ℝ) : Test A s (still t φ) := ⟨fun e _ => still_c1 h e, still_glue h.glue⟩
end still

/-! ### how a sum changes in time -/
theorem Sum_ddt {J : Set ℝ} (oJ : IsOpen J) {A : ℝ} (hA : 0 < A) {t : ℝ} (ht : t ∈ J) {f : Event → ℝ} (hf : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 f e) (gf : Glued A f) :
    HasDerivAt (fun s => Sum A s f) (Sum A t (D 0 f)) t := by
  obtain ⟨δ, δ0, hδ⟩ := Metric.isOpen_iff.1 oJ t ht
  have sub : Icc (t - δ / 2) (t + δ / 2) ⊆ J := fun s hs => hδ (by rw [Metric.mem_ball, Real.dist_eq, abs_lt]; constructor <;> linarith [hs.1, hs.2])
  obtain ⟨B, -, hB⟩ := glued_bdd hA (isCompact_Icc (a := t - δ / 2) (b := t + δ / 2)) sub (f := D 0 f) (fun e he => D_ca (hf e he) 0) (gf.D 0)
  have nb : Icc (t - δ / 2) (t + δ / 2) ∈ 𝓝 t := Icc_mem_nhds (by linarith) (by linarith)
  have cs : ∀ s ∈ J, Cs s f := fun s hs e he => (hf e (by rwa [he])).continuousAt
  refine (hasDerivAt_integral_of_dominated_loc_of_deriv_le (μ := volume.restrict (cube A)) (F := fun s x => f (Fin.cons s x)) (F' := fun s x => D 0 f (Fin.cons s x)) (x₀ := t) (bound := fun _ => B) nb ?_ ?_ ?_ ?_ ?_ ?_).2
  · filter_upwards [oJ.mem_nhds ht] with s hs using (cs s hs).cont.aestronglyMeasurable
  · exact (cs t ht).int
  · have : Cs t (D 0 f) := fun e he => D_ca (hf e (by rwa [he])) 0
    exact this.cont.aestronglyMeasurable
  · exact Eventually.of_forall fun x s hs => hB _ hs
  · exact integrableOn_const (cube_compact A).measure_lt_top.ne
  · refine Eventually.of_forall fun x s hs => ?_
    have a := D_line ((hf (Fin.cons s x) (sub hs)).differentiableAt (by simp)) 0
    have b : (fun r : ℝ => f (Fin.cons s x + r • (Pi.single 0 1 : Event))) = fun r => f (Fin.cons (s + r) x) := funext fun r => by
      congr 1; funext c; refine Fin.cases ?_ (fun m => ?_) c <;> simp
    rw [b] at a
    have c := HasDerivAt.comp_sub_const (x := s) (a := s) (f := fun r => f (Fin.cons (s + r) x)) (by rw [sub_self]; exact a)
    refine c.congr_of_eventuallyEq (Eventually.of_forall fun r => ?_)
    show _ = f (Fin.cons (s + (r - s)) x); rw [add_sub_cancel]
end LCC13
