import LCC13_Slip
import LCC13_Weak
/-! The first change of the action on a slice, for changes told by N, h, N y, nu, N kap, mu, P, Q, Z, Xi and the helper. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued cube slab)
open LCC10 hiding Same Bump

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}

lemma look_add (a b : Fld × (Fin 4 → Fld)) : look (a + b) = look a + look b := ContinuousLinearMap.map_add look a b
lemma look_sum {ι : Type*} (s : Finset ι) (a : ι → Fld × (Fin 4 → Fld)) : look (∑ i ∈ s, a i) = ∑ i ∈ s, look (a i) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp only [Finset.sum_empty]; exact look_zero
  | insert i s h ih => rw [Finset.sum_insert h, Finset.sum_insert h, look_add, ih]
/-- from space-time to the slice t: the raw form -/
theorem law_raw (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (ht : t ∈ J) {f : Event → Fld} (hf : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 f e) (gf : Glued A f) :
    HasDerivAt (fun t => ∫ x in cube A, Fd w S (Fin.cons t x) (look (0, Pi.single 0 (f (Fin.cons t x)))))
      ((∫ x in cube A, Fd w S (Fin.cons t x) (look (f (Fin.cons t x), slop f (Fin.cons t x)))) - ∑ j, ∫ x in cube A, Fd1 K S j (Fin.cons t x) (look1 (f (spot (S.F.v j) (Fin.cons t x))))) t := by
  have sum : ∀ (e : Event) (x : Fld) (d : Fin 4 → Fld), Fd w S e (look (x, 0)) + ∑ i, Fd w S e (look (0, Pi.single i (d i))) = Fd w S e (look (x, d)) := fun e x d => by
    have q : look (x, 0) + ∑ i, look (0, Pi.single i (d i)) = look (x, d) := by
      rw [← look_sum, ← look_add]; congr 1
      refine Prod.ext ?_ ?_
      · rw [Prod.fst_add, Prod.fst_sum]; simp
      · rw [Prod.snd_add, Prod.snd_sum]; simp only [zero_add]; exact Finset.univ_sum_single d
    rw [← map_sum, ← map_add, q]
  have s := slices oJ hA (E := Fld) (a := fun e => Fd w S e ∘L look ∘L ContinuousLinearMap.inl ℝ Fld (Fin 4 → Fld)) (b := fun i e => Fd w S e ∘L look ∘L ContinuousLinearMap.inr ℝ Fld (Fin 4 → Fld) ∘L ContinuousLinearMap.single ℝ (fun _ : Fin 4 => Fld) i)
    (c := fun j e => Fd1 K S j e ∘L look1) (v := S.F.v) (fun e he => (Fd_ca M he).clm_comp continuousAt_const) (fun i e he => (Fd_ca M he).clm_comp continuousAt_const) (fun j e he => (Fd1_ca hK M he j).clm_comp continuousAt_const) (fun j e he => M.vc he j)
    ((Fd_glue M).map fun L => L ∘L _) (fun i => (Fd_glue M).map fun L => L ∘L _) (fun j => (Fd1_glue hK M j).map fun L => L ∘L _) (fun j => M.glue_v j) (fun f hf => by
      have h := first hA hK M hf oJ
      unfold Form at h
      rw [← h]; congr 1
      refine integral_congr_ae (ae_of_all _ fun e => ?_)
      exact sum e (f e) (slop f e)) hf gf ht
  refine s.congr_deriv ?_
  congr 1
  refine integral_congr_ae (ae_of_all _ fun x => ?_)
  exact sum _ _ (slop f _)

/-! ### the change told by N, h, N y, ... -/
/-- a change of N, h, N y, nu, N kap, mu, P, Q, Z, Xi and the helper, as a change of the fields that stand in the action -/
noncomputable def bare (S : Story k) (g : Event → Fld) (e : Event) : Fld :=
  ((2 * S.N e * (g e).1.1, (g e).1.2), (((g e).2.1.1 - S.F.y e * (g e).1.1) / S.N e, (g e).2.1.2.1, ((g e).2.1.2.2.1 - S.F.kap e * (g e).1.1) / S.N e, (g e).2.1.2.2.2), (g e).2.2.1, (g e).2.2.2)
/-- the jets of a motion, and the action's first change by them -/
noncomputable def Jt (S : Story k) (e : Event) : Jets := jets S.N S.h S.l S.F e
noncomputable def Gd (w : Law) (S : Story k) (e : Event) : Jets →L[ℝ] ℝ := fderiv ℝ (Act w) (Jt S e)

instance jets_smul : ContinuousSMul ℝ Jets := @IsBoundedSMul.continuousSMul ℝ Jets _ _ _ _ _ _
/-- `hat` along a line -/
lemma hat_line {x : Jets} (h : 0 < x.1.1) (δ : Jets) : HasDerivAt (fun r : ℝ => hat (x + r • δ))
    ((δ.1.1 / (2 * √x.1.1), fun i => δ.1.2 i / (2 * √x.1.1) - x.1.2 i * (δ.1.1 / (2 * √x.1.1)) / (2 * √x.1.1 ^ 2)), δ.2.1, δ.2.2.1,
      ((δ.1.1 / (2 * √x.1.1) * x.2.2.2.1.1.1 + √x.1.1 * δ.2.2.2.1.1.1, fun i => δ.1.1 / (2 * √x.1.1) * x.2.2.2.1.1.2 i + √x.1.1 * δ.2.2.2.1.1.2 i + (δ.2.2.2.1.1.1 * (x.1.2 i / (2 * √x.1.1)) + x.2.2.2.1.1.1 * (δ.1.2 i / (2 * √x.1.1) - x.1.2 i * (δ.1.1 / (2 * √x.1.1)) / (2 * √x.1.1 ^ 2)))), δ.2.2.2.1.2.1,
        (δ.1.1 / (2 * √x.1.1) * x.2.2.2.1.2.2.1.1 + √x.1.1 * δ.2.2.2.1.2.2.1.1, fun i => δ.1.1 / (2 * √x.1.1) * x.2.2.2.1.2.2.1.2 i + √x.1.1 * δ.2.2.2.1.2.2.1.2 i + (δ.2.2.2.1.2.2.1.1 * (x.1.2 i / (2 * √x.1.1)) + x.2.2.2.1.2.2.1.1 * (δ.1.2 i / (2 * √x.1.1) - x.1.2 i * (δ.1.1 / (2 * √x.1.1)) / (2 * √x.1.1 ^ 2)))), δ.2.2.2.1.2.2.2), δ.2.2.2.2) 0 := by
  have ln : ∀ a b : ℝ, HasDerivAt (fun r : ℝ => a + r * b) b 0 := fun a b => by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const b).const_add a
  have lin : ∀ {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] (a b : E), HasDerivAt (fun r : ℝ => a + r • b) b 0 := fun a b => by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const b).const_add a
  have s0 := (Real.sqrt_pos.2 h)
  have rt : HasDerivAt (fun r : ℝ => √(x.1.1 + r * δ.1.1)) (δ.1.1 / (2 * √x.1.1)) 0 := by
    have := (ln x.1.1 δ.1.1).sqrt (by simpa using h.ne'); simpa using this
  have m : ∀ i, HasDerivAt (fun r : ℝ => (x.1.2 i + r * δ.1.2 i) / (2 * √(x.1.1 + r * δ.1.1))) (δ.1.2 i / (2 * √x.1.1) - x.1.2 i * (δ.1.1 / (2 * √x.1.1)) / (2 * √x.1.1 ^ 2)) 0 := fun i => by
    have := (ln (x.1.2 i) (δ.1.2 i)).div (rt.const_mul 2) (by simpa using s0.ne')
    refine this.congr_deriv ?_
    simp only [zero_mul, add_zero]; field_simp
  have two : ∀ (a a' : ℝ) (b b' : Fin 3 → ℝ), HasDerivAt (fun r : ℝ => (√(x.1.1 + r * δ.1.1) * (a + r * a'), fun i => √(x.1.1 + r * δ.1.1) * (b i + r * b' i) + (a + r * a') * ((x.1.2 i + r * δ.1.2 i) / (2 * √(x.1.1 + r * δ.1.1)))))
      (δ.1.1 / (2 * √x.1.1) * a + √x.1.1 * a', fun i => δ.1.1 / (2 * √x.1.1) * b i + √x.1.1 * b' i + (a' * (x.1.2 i / (2 * √x.1.1)) + a * (δ.1.2 i / (2 * √x.1.1) - x.1.2 i * (δ.1.1 / (2 * √x.1.1)) / (2 * √x.1.1 ^ 2)))) 0 := fun a a' b b' => by
    refine HasDerivAt.prodMk ((rt.mul (ln a a')).congr_deriv (by simp)) (hasDerivAt_pi.2 fun i => ?_)
    exact ((rt.mul (ln (b i) (b' i))).add ((ln a a').mul (m i))).congr_deriv (by simp)
  exact (rt.prodMk (hasDerivAt_pi.2 m)).prodMk ((lin x.2.1 δ.2.1).prodMk ((lin x.2.2.1 δ.2.2.1).prodMk (((two _ _ _ _).prodMk ((lin x.2.2.2.1.2.1 δ.2.2.2.1.2.1).prodMk ((two _ _ _ _).prodMk (lin x.2.2.2.1.2.2.2 δ.2.2.2.1.2.2.2)))).prodMk (lin x.2.2.2.2 δ.2.2.2.2))))

section one
variable (M : Motion w K J A S)
include M
lemma n1 {e : Event} (he : e 0 ∈ J) : ContDiffAt ℝ 1 S.N e := (M.n2 he).of_le (by norm_num)
lemma bare_c1 {g : Event → Fld} {e : Event} (he : e 0 ∈ J) (hg : ContDiffAt ℝ 1 g e) : ContDiffAt ℝ 1 (bare S g) e := by
  have n := n1 M he; have n0 := (M.N.2 e he).ne'; have y := M.y e he; have kp := M.even.2.1 e he
  have a : ContDiffAt ℝ 1 (fun e => 2 * S.N e * (g e).1.1) e := (contDiffAt_const.mul n).mul hg.fst.fst
  have b : ContDiffAt ℝ 1 (fun e => ((g e).2.1.1 - S.F.y e * (g e).1.1) / S.N e) e := (hg.snd.fst.fst.sub (y.mul hg.fst.fst)).div n n0
  have c : ContDiffAt ℝ 1 (fun e => ((g e).2.1.2.2.1 - S.F.kap e * (g e).1.1) / S.N e) e := (hg.snd.fst.snd.snd.fst.sub (kp.mul hg.fst.fst)).div n n0
  exact (a.prodMk hg.fst.snd).prodMk ((b.prodMk (hg.snd.fst.snd.fst.prodMk (c.prodMk hg.snd.fst.snd.snd.snd))).prodMk (hg.snd.snd.fst.prodMk hg.snd.snd.snd))
lemma bare_glue {g : Event → Fld} (hg : Glued A g) : Glued A (bare S g) := fun e i => by unfold bare; rw [hg e i, M.glued.1 e i, M.glued.2.2.2.1 e i, M.glued.2.2.2.2.2.2.1 e i]
end one
end LCC13
