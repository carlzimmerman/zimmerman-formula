import LCC18_Later4
import LCC18_Still
/-! WHAT RUNS, FOR TWO WORLDS: the differences of the beat and of psi's slope feed each other as in one world, and all else in their equations is at most a fixed number times the largest difference of the moving data. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
set_option linter.unusedSectionVars false
namespace LCC18.Later
open LCC1 LCC2 LCC3 LCC13 LCC15 LCC18 LCC18.Fm
open LCC15.Rate (d_t d_x aa a0 a_c2)
open LCC15.NearF (bdd_ev)
open LCC18.Rate
open LCC18.NearF (rr zz uf lb lb_c1 r_pos r_c1 b_c1 z_c1 u_c1 g_b g_r g_z g_u dB dN dz)

/-! ### in the names of the families -/
section names
variable {ι : Type*} {k : ℕ} (F : Fm ι k) (g z : ι → ℝ → ℝ)
/-- what stands before the other's slope -/
noncomputable def Al (i : ι) (x : ℝ) : ℝ := F.N i x * F.b i x / F.r i x
noncomputable def Gm (i : ι) (x : ℝ) : ℝ := F.N i x / (F.b i x ^ 3 * F.r i x)
/-- and the rest, without slopes of the two -/
noncomputable def Zl (i : ι) (x : ℝ) : ℝ := (F.N' i x + F.N i x * F.B' i x) * F.b i x / F.r i x * F.U i x - 3 * F.N i x * (g i x / F.b i x ^ 3) * z i x
noncomputable def Ul (i : ι) (x : ℝ) : ℝ := (F.N' i x - 3 * F.N i x * F.B' i x) / (F.b i x ^ 3 * F.r i x) * z i x - 3 * F.N i x * (g i x / F.b i x ^ 3) * F.U i x
end names
section two
variable {ι : Type*} {k : ℕ} {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k} (D : Duo A c m h l e o F1 F2) (H : Cl c l e F1 F2) {g1 g2 z1 z2 : ι → ℝ → ℝ} (tq : Tw l e g2 g1) (tz : Tw l e z2 z1)
include D H
lemma tAl : Tw l e (Al F2) (Al F1) := by
  have := tN D H; have := tb D H; have := D.twr; have := D.lr; have := D.lr2
  show Tw l e (fun i x => F2.N i x * F2.b i x / F2.r i x) fun i x => F1.N i x * F1.b i x / F1.r i x
  sz
lemma tGm : Tw l e (Gm F2) (Gm F1) := by
  have := tN D H; have := tb D H; have := D.twr; have := D.lr; have := D.lr2; have := D.lb; have := D.lb2
  show Tw l e (fun i x => F2.N i x / (F2.b i x ^ 3 * F2.r i x)) fun i x => F1.N i x / (F1.b i x ^ 3 * F1.r i x)
  sz
include tq tz
lemma tZl : Tw l e (Zl F2 g2 z2) (Zl F1 g1 z1) := by
  have := tN D H; have := tb D H; have := D.twr; have := D.lr; have := D.lr2; have := D.lb; have := D.lb2; have := tN' D H; have := tB' D H; have := D.twU
  unfold Zl; sz
lemma tUl : Tw l e (Ul F2 g2 z2) (Ul F1 g1 z1) := by
  have := tN D H; have := tb D H; have := D.twr; have := D.lr; have := D.lr2; have := D.lb; have := D.lb2; have := tN' D H; have := tB' D H; have := D.twU
  unfold Ul; sz
/-- the first, less what runs -/
lemma dZ {Ux : ι → ℝ → ℝ} (bU : Bd l Ux) : Od l e fun i x => (Al F2 i x - Al F1 i x) * Ux i x + (Zl F2 g2 z2 i x - Zl F1 g1 z1 i x) := ((tAl D H).d.mul_bd bU).add (tZl D H tq tz).d
/-- the second, less what runs -/
lemma dU {Zx : ι → ℝ → ℝ} (bZ : Bd l Zx) : Od l e fun i x => F2.b i x ^ 2 * ((Gm F2 i x - Gm F1 i x) * Zx i x + (Ul F2 g2 z2 i x - Ul F1 g1 z1 i x)) :=
  Od.bd_mul ((tb D H).bl.pow 2) (((tGm D H).d.mul_bd bZ).add (tUl D H tq tz).d)
end two

/-! ### one motion in these names -/
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t : ℝ} {S S' : Story k}
section one
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S) (F : Sheets K J S)
include M in
/-- slopes along the height of the clock's rate times b and over b^3 -/
lemma sl_nb {s : ℝ} (hs : s ∈ J) (x : ℝ) : D 1 (fun z => S.N z * bb S z) (pt s x) = (D 1 S.N (pt s x) + S.N (pt s x) * D 1 (lb S) (pt s x)) * bb S (pt s x) ∧
    D 1 (fun z => S.N z / bb S z ^ 3) (pt s x) = (D 1 S.N (pt s x) - 3 * S.N (pt s x) * D 1 (lb S) (pt s x)) / bb S (pt s x) ^ 3 := by
  have he : (pt s x) 0 ∈ J := hs
  have b := (b0 M he).ne'
  have n := d_x (f := S.N) ((n1 M he).differentiableAt (by simp))
  have db := d_x (f := bb S) ((b_c1 M he).differentiableAt (by simp))
  have l : D 1 (lb S) (pt s x) = D 1 (bb S) (pt s x) / bb S (pt s x) := (d_x (f := lb S) ((lb_c1 M he).differentiableAt (by simp))).unique (db.log b)
  have u := (d_x (f := fun z => S.N z * bb S z) ((Still.nb_c1 M he).differentiableAt (by simp))).unique (n.mul db)
  have v := (d_x (f := fun z => S.N z / bb S z ^ 3) ((Still.nd_c1 M he).differentiableAt (by simp))).unique (n.div (db.pow 3) (pow_ne_zero 3 b))
  rw [u, v, l]
  constructor
  · field_simp
  · field_simp; ring
include oJ hA hK M F
lemma U_is (i : J) (x : ℝ) : (G w J S).U i x = uf S (pt i x) := by show LU S i x = _; unfold LU uf; rw [dz M i.2 oJ]; rfl
/-- the beat's rate -/
lemma zz_fam (i : J) (x : ℝ) : D 0 (zz S) (pt i x) = Al (G w J S) i x * D 1 (uf S) (pt i x) + Zl (G w J S) (Gq J S) (Gz J S) i x := by
  have he : (pt (i : ℝ) x) 0 ∈ J := i.2
  have r0 := (r_pos M he).ne'; have b0' := (b0 M he).ne'
  have a := Still.beat oJ hA hK M F he
  unfold Still.k1 Still.k2 at a
  rw [(sl_nb M i.2 x).1, ← LQ_ss M i x i.2] at a
  unfold Al Zl
  rw [U_is oJ hA hK M F, b_is oJ hA hK M F]
  show _ = LN S i x * Lb S i x / Lr S i x * _ + ((deriv (LN S i) x + LN S i x * deriv (LB S i) x) * Lb S i x / Lr S i x * _ - 3 * LN S i x * (LQ S i x / Lb S i x ^ 3) * LZ S i x)
  rw [dN M i.2, dB M i.2]
  have e1 : Lb S i x = bb S (pt i x) := rfl
  have e2 : Lr S i x = rr S (pt i x) := rfl
  have e3 : LN S i x = S.N (pt i x) := rfl
  have e4 : LZ S i x = zz S (pt i x) := rfl
  rw [e1] at a
  rw [e1, e2, e3, e4]
  rw [sub_eq_iff_eq_add] at a
  rw [a]; field_simp; ring
/-- the rate of psi's slope over r -/
lemma uf_fam (i : J) (x : ℝ) : D 0 (uf S) (pt i x) = Gm (G w J S) i x * D 1 (zz S) (pt i x) + Ul (G w J S) (Gq J S) (Gz J S) i x := by
  have he : (pt (i : ℝ) x) 0 ∈ J := i.2
  have r0 := (r_pos M he).ne'; have b0' := (b0 M he).ne'
  have a := Still.slope oJ M F he
  unfold Still.k3 Still.k2 at a
  rw [(sl_nb M i.2 x).2, ← LQ_ss M i x i.2] at a
  unfold Gm Ul
  rw [U_is oJ hA hK M F, b_is oJ hA hK M F]
  show _ = LN S i x / (Lb S i x ^ 3 * Lr S i x) * _ + ((deriv (LN S i) x - 3 * LN S i x * deriv (LB S i) x) / (Lb S i x ^ 3 * Lr S i x) * LZ S i x - 3 * LN S i x * (LQ S i x / Lb S i x ^ 3) * _)
  rw [dN M i.2, dB M i.2]
  have e1 : Lb S i x = bb S (pt i x) := rfl
  have e2 : Lr S i x = rr S (pt i x) := rfl
  have e3 : LN S i x = S.N (pt i x) := rfl
  have e4 : LZ S i x = zz S (pt i x) := rfl
  rw [e1] at a
  rw [e1, e2, e3, e4]
  rw [sub_eq_iff_eq_add] at a
  have q : bb S (pt i x) ^ 2 ≠ 0 := pow_ne_zero 2 b0'
  refine mul_left_cancel₀ q (a.trans ?_)
  field_simp; ring
end one
end LCC18.Later
