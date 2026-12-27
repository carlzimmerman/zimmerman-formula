import LCC13_Two5
import LCC19_Statement
import LCC19_p13Place2
/-! For the wider class of motions: what LCC13_Two5 proves of a motion, word for word. Two motions in one state: the changes of matter's momentum and energy. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC2 hiding still
open LCC1 LCC3
open LCC4 (HasD D_near spot_emb emb emb_zero emb_succ)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump place_cont still
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ}
section two
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (M' : Motion w K J A S') (ht : t ∈ J) (s : Same t S S') (T : Told w t S S')
include M ht s T in
lemma dash_same (j : Fin k) {e : Event} (he : e 0 = t) : dash (S'.F.v j) e = dash (S.F.v j) e := by
  have a := s_spot s j he
  have n : S'.N (spot (S.F.v j) e) = S.N (spot (S.F.v j) e) := T.clock _ he
  ext i
  have q := congrFun (s.speed j e he) i
  unfold Story.speed at q; rw [a, n] at q
  have n0 := (M.N.2 (spot (S.F.v j) e) (show (spot (S.F.v j) e) 0 ∈ J by rw [show (spot (S.F.v j) e) 0 = t from he]; exact ht)).ne'
  exact (div_left_inj' n0).1 q
include M M' ht s T in
/-- what a bit feels where it stands is told by the state -/
lemma feel_same (j : Fin k) {e : Event} (he : e 0 = t) (u : Space) : fderiv ℝ (Bit S' (K j).f) (qv K S' j e) ((0, 0, 0), emb u) = fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, 0), emb u) := by
  have he' : e 0 ∈ J := by rwa [he]
  refine ((Bit_line M' he' j _).congr_of_eventuallyEq (Eventually.of_forall fun r => ?_)).unique (Bit_line M he' j _)
  have a : (spot (S.F.v j) e + r • emb u) 0 = t := by
    show e 0 + r * emb u 0 = t; rw [emb_zero, mul_zero, add_zero, he]
  show Lump _ _ _ (S.N (spot (S.F.v j) e + r • emb u)) (S.h (spot (S.F.v j) e + r • emb u)) (S.N (spot (S.F.v j) e + r • emb u) * S.F.y (spot (S.F.v j) e + r • emb u)) (S.N (spot (S.F.v j) e + r • emb u) * S.F.kap (spot (S.F.v j) e + r • emb u)) (dash (S.F.v j) e + r • (0 : Space))
    = Lump _ _ _ (S'.N (spot (S'.F.v j) e + r • emb u)) (S'.h (spot (S'.F.v j) e + r • emb u)) (S'.N (spot (S'.F.v j) e + r • emb u) * S'.F.y (spot (S'.F.v j) e + r • emb u)) (S'.N (spot (S'.F.v j) e + r • emb u) * S'.F.kap (spot (S'.F.v j) e + r • emb u)) (dash (S'.F.v j) e + r • (0 : Space))
  rw [s_spot s j he, dash_same M ht s T j he, T.clock _ a, s.shape _ a, T.push _ a, (T.even _ a).2.1]; rfl
include oJ hA hK M M' ht s T
theorem mom_change {e : Event} (he : e 0 = t) (j : Fin k) (i : Fin 3) : (K j).M (place e) * (D 0 (fun z => S'.mom j z i) e - D 0 (fun z => S.mom j z i) e) = 0 := by
  have J' : ∀ {z : Event}, z 0 = t → z 0 ∈ J := fun h => by rwa [h]
  have cM : Continuous fun e : Event => (K j).M (place e) := (hK.smooth j).1.comp place_cont
  have fM : Fn A t fun e => (K j).M (place e) := ⟨fun _ _ => cM.continuousAt, (hK.glued j).1⟩
  have f1 : ∀ {S : Story k}, Motion w K J A S → Fn A t (D 0 fun z => S.mom j z i) := fun {S} M => ⟨fun e he => D_ca (mom_c1 M (J' he) j i) 0, ((glue_mom M j).map fun m => m i).D 0⟩
  have g1 := f1 M; have g2 := f1 M'
  have f : Fn A t fun e => (K j).M (place e) * (D 0 (fun z => S'.mom j z i) e - D 0 (fun z => S.mom j z i) e) := by fn
  refine quiet hA f.c f.g (fun φ hφ gφ => ?_) e he
  have t1 : Test A t φ := .ofs hφ gφ
  have fφ := t1.fn
  have c := still_c1 t1
  have gψ : Glued A (still t φ) := still_glue gφ
  -- a change of the places along one side, the same at all times
  let ζ : Event → Space := fun e => still t φ e • EuclideanSpace.single i 1
  have cζ : ∀ e, ContDiffAt ℝ 1 ζ e := fun e => (c e).smul contDiffAt_const
  have gζ : Glued A ζ := gψ.map fun x => x • EuclideanSpace.single i 1
  have dζ : ∀ e, fderiv ℝ ζ e (Pi.single 0 1) = 0 := fun e => by
    have h := ((c e).differentiableAt (by simp)).hasFDerivAt.smul_const (EuclideanSpace.single i (1 : ℝ))
    rw [h.fderiv]
    show (fderiv ℝ (still t φ) e (Pi.single 0 1)) • EuclideanSpace.single i (1 : ℝ) = 0
    rw [show fderiv ℝ (still t φ) e (Pi.single 0 1) = 0 from still_rate t1 e, zero_smul]
  have law : ∀ {S : Story k} (M : Motion w K J A S), Sum A t (fun e => (K j).M (place e) * (D 0 (fun z => S.mom j z i) e * φ e)) = -Sum A t fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, 0), emb (ζ e)) := fun {S} M => by
    have a := place_law oJ hA hK M ht j (fun e _ => cζ e) gζ
    simp only [dζ] at a
    have b := (Sum_ddt' oJ hA ht (hK.smooth j).1 (hK.glued j).1 (f := fun e => S.mom j e i * still t φ e) (fun e he => (mom_c1 M he j i).mul (c e)) (fun e m => by
      have x := congrFun (glue_mom M j e m) i; have y := gψ e m; simp only at x y ⊢; rw [x, y])).neg
    have q : (-fun s => Sum A s fun e => (K j).M (place e) * (S.mom j e i * still t φ e)) = fun s => Sum A s fun e => -((K j).M (place e) * ∑ m, S.mom j e m * ζ e m) := by
      funext s; show -Sum A s _ = _
      rw [← Sum_neg]; refine Sum_congr fun e _ => ?_
      congr 2
      have : ∀ m, ζ e m = if m = i then still t φ e else 0 := fun m => by
        show still t φ e * (EuclideanSpace.single i (1 : ℝ) : Space) m = _; rw [PiLp.single_apply]; simp
      simp [this]
    rw [q] at b
    have u := b.unique a
    rw [← u, neg_neg]
    refine Sum_congr fun e he => ?_
    have d1 : DifferentiableAt ℝ (fun z => S.mom j z i) e := (mom_c1 M (J' he) j i).differentiableAt (by simp)
    have d2 : DifferentiableAt ℝ (still t φ) e := (c e).differentiableAt (by simp)
    rw [D_mul d1 d2, still_rate t1, still_on he]; ring
  have a := law M; have a' := law M'
  have same : Sum A t (fun e => fderiv ℝ (Bit S' (K j).f) (qv K S' j e) ((0, 0, 0), emb (ζ e))) = Sum A t fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, 0), emb (ζ e)) := Sum_congr fun e he => feel_same M M' ht s T j he _
  rw [same, ← a] at a'
  have x : Sum A t (fun e => (K j).M (place e) * (D 0 (fun z => S'.mom j z i) e - D 0 (fun z => S.mom j z i) e) * φ e)
      = Sum A t (fun e => (K j).M (place e) * (D 0 (fun z => S'.mom j z i) e * φ e)) - Sum A t (fun e => (K j).M (place e) * (D 0 (fun z => S.mom j z i) e * φ e)) := by
    rw [← SFsub (by fn) (by fn)]; exact Sum_congr fun e _ => by ring
  rw [x, a', sub_self]
end two
end LCC19
