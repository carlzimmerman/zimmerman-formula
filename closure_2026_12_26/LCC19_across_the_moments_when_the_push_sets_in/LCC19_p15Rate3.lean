import LCC15_Rate3
import LCC19_Statement
import LCC19_p13Seen
import LCC19_p15Rate1
/-! For the wider class of motions: what LCC15_Rate3 proves of a motion, word for word. Matter in a world made of flat sheets: how fast its places and its momentum change. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC15
open LCC1 LCC2 LCC3
open LCC13
open LCC4 (emb emb_zero emb_succ)
open LCC9 (Glued cube)
open LCC15.Rate hiding a0 a_c2 a_d a_sq hpos mom_law
open LCC19.Rate
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S : Story k}
/-- MATTER'S OWN EQUATION AT A PLACE: the momentum changes as the action does when the bit is put elsewhere -/
theorem Rate.mom_law (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (ht : t ∈ J) {e : Event} (he : e 0 = t) (j : Fin k) (i : Fin 3) :
    (K j).M (place e) * D 0 (fun z => S.mom j z i) e = -fderiv ℝ (Bit S (K j).f) (qv K S j e) (go i) := by
  have J' : ∀ {z : Event}, z 0 = t → z 0 ∈ J := fun h => by rwa [h]
  have cM : Continuous fun e : Event => (K j).M (place e) := (hK.smooth j).1.comp place_cont
  have fM : Fn A t fun e => (K j).M (place e) := ⟨fun _ _ => cM.continuousAt, (hK.glued j).1⟩
  have g1 : Fn A t (D 0 fun z => S.mom j z i) := ⟨fun e he => D_ca (mom_c1 M (J' he) j i) 0, ((glue_mom M j).map fun m => m i).D 0⟩
  have g2 : Fn A t fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) (go i) := ⟨fun e he =>
    (ContinuousAt.comp (g := fderiv ℝ (Bit S (K j).f)) (f := qv K S j) (((Bit_at M (J' he) j).fderiv_right (m := 0) (by simp)).continuousAt) ((par1_ca hK M (J' he) j).prodMk (M.spot_ca (J' he) j))).clm_apply continuousAt_const,
    (Bit_glue hK M j).map fun L => L (go i)⟩
  have f : Fn A t fun e => (K j).M (place e) * D 0 (fun z => S.mom j z i) e + fderiv ℝ (Bit S (K j).f) (qv K S j e) (go i) := by fn
  suffices h : ∀ e, e 0 = t → (K j).M (place e) * D 0 (fun z => S.mom j z i) e + fderiv ℝ (Bit S (K j).f) (qv K S j e) (go i) = 0 from by linarith [h e he]
  refine quiet hA f.c f.g fun φ hφ gφ => ?_
  have t1 : Test A t φ := .ofs hφ gφ
  have fφ := t1.fn
  have c := still_c1 t1
  have gψ : Glued A (still t φ) := still_glue gφ
  let ζ : Event → Space := fun e => still t φ e • EuclideanSpace.single i 1
  have cζ : ∀ e, ContDiffAt ℝ 1 ζ e := fun e => (c e).smul contDiffAt_const
  have gζ : Glued A ζ := gψ.map fun x => x • EuclideanSpace.single i 1
  have dζ : ∀ e, fderiv ℝ ζ e (Pi.single 0 1) = 0 := fun e => by
    have h := ((c e).differentiableAt (by simp)).hasFDerivAt.smul_const (EuclideanSpace.single i (1 : ℝ))
    rw [h.fderiv]
    show (fderiv ℝ (still t φ) e (Pi.single 0 1)) • EuclideanSpace.single i (1 : ℝ) = 0
    rw [show fderiv ℝ (still t φ) e (Pi.single 0 1) = 0 from still_rate t1 e, zero_smul]
  have law : LCC13.Sum A t (fun e => (K j).M (place e) * (D 0 (fun z => S.mom j z i) e * φ e)) = -LCC13.Sum A t fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, 0), emb (ζ e)) := by
    have a := place_law oJ hA hK M ht j (fun e _ => cζ e) gζ
    simp only [dζ] at a
    have b := (Sum_ddt' oJ hA ht (hK.smooth j).1 (hK.glued j).1 (f := fun e => S.mom j e i * still t φ e) (fun e he => (mom_c1 M he j i).mul (c e)) (fun e m => by
      have x := congrFun (glue_mom M j e m) i; have y := gψ e m; simp only at x y ⊢; rw [x, y])).neg
    have q : (-fun s => LCC13.Sum A s fun e => (K j).M (place e) * (S.mom j e i * still t φ e)) = fun s => LCC13.Sum A s fun e => -((K j).M (place e) * ∑ m, S.mom j e m * ζ e m) := by
      funext s; show -LCC13.Sum A s _ = _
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
  have lin : LCC13.Sum A t (fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) ((0, 0, 0), emb (ζ e))) = LCC13.Sum A t fun e => fderiv ℝ (Bit S (K j).f) (qv K S j e) (go i) * φ e := Sum_congr fun e he => by
    have : (((0, 0, 0), emb (ζ e)) : (ℝ × ℝ × Space) × Event) = φ e • go i := by
      show _ = ((φ e • (0, 0, 0) : ℝ × ℝ × Space), φ e • emb (EuclideanSpace.single i 1))
      rw [← map_smul, ← still_on he (φ := φ)]; congr 1; simp
    rw [this, map_smul, smul_eq_mul, mul_comm]
  rw [lin] at law
  rw [Sum_congr (g := fun e => (K j).M (place e) * (D 0 (fun z => S.mom j z i) e * φ e) + fderiv ℝ (Bit S (K j).f) (qv K S j e) (go i) * φ e) fun e _ => by ring, SFadd (by fn) (by fn), law]; ring
end LCC19
