import LCC17_Key
/-! THE SUMS: over a slice the arrows in space collect nothing, what turns collects nothing, and the arrow in time ends as it began. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC16
open LCC14 hiding sl rate
open LCC4 (HasD D_near D_comm)
open LCC9 (grad spread dir)
open LCC10 (hmul Shape)
lemma lf {a : ℝ → ℝ} (m : Mild a) (e : Event) : Lat (fun e => a (far2 e)) e := (m.lat _ (sq_nonneg _)).pre (φ := far2) (.of (far2_cd.contDiffAt.of_le (by simp)))
lemma mild_e1 : Mild e1 := by
  have := (Mild.const (-(1 / 2))).mul (mild_ps.mul mild_ph)
  rwa [show (fun u => -(1 / 2) * (psi u * phi u)) = e1 from funext fun u => by unfold e1; ring] at this
lemma mild_eu : Mild eu := mild_n.mul mild_f
lemma tame_N : Tame Nv := (Tame.smul mild_e1 tame_T).sub ((tame_v 4).csmul _)
lemma Wv_lat {V : ℝ → Al} {P : Event → ℝ} {d : ℕ} (n : ℕ) (hV : Tame V) (hP : Pol (d + 1) P) (e : Event) : Lat (Wv V P n) e :=
  lat_of N0_co (Wv_ct n hV hP) (fun e he => (Wv_cd n hV hP he).differentiableAt (by simp)) (Wv_sb n hV hP e)
lemma pl_lat (i : Fin 3) (e : Event) : Lat (fun e => place e i) e := .of (((at3 i).contDiff.comp place_cd).contDiffAt.of_le (by simp))
lemma tw_lat (i l : Fin 3) (e : Event) : Lat (fun e => twist (rip 0) e i l) e := by
  have o := isOpen_univ (X := ℝ); have F := rip_fair 0
  have b := fun i l : Fin 3 => ((F.b.i o l).D o i.succ).lat o (e := e) trivial
  have sp : Lat (fun e => ∑ m : Fin 3, D m.succ (fun z => (rip 0).b z m) e) e := .sum _ fun m => b m m
  have on : Lat (fun e => LCC10.one i l (spread (rip 0).b e)) e := by
    unfold LCC10.one; split_ifs
    · exact sp
    · exact .const 0
  exact ((((F.s.ij o i l).D o 0).lat o (e := e) trivial).sub (b i l) |>.sub (b l i)).add ((Lat.const (2 / 3)).mul on)
section
variable {X : Rip 2} (hX : Change Z0 univ X)
include hX
/-! ### smooth off Z, no jumps on it -/
lemma Vg_cd (i : Fin 3) {e : Event} (h : place e ∉ Z0) : ContDiffAt ℝ ∞ (Vg X i) e := by
  have sx := sm_all (e := e) home0 isOpen_univ hX.fair trivial h
  have s := fun i l => s_cd h i l
  have ds := fun (c : Fin 4) i l => LCC10.D_cd' (n := ∞) (s i l) c (by simp)
  have q := off_U.1 h
  have ff := far2_cd.contDiffAt (x := e)
  have eu' : ContDiffAt ℝ ∞ (fun e => eu (far2 e)) e := (mild_eu.cd _ q).comp e ff
  have em : ∀ m, ContDiffAt ℝ ∞ (Em m) e := fun m => (contDiffAt_const.mul ((mild_e1.cd _ q).comp e ff)).mul ((at3 m).contDiff.comp place_cd).contDiffAt
  have nv := fun l => Wv_cd 0 tame_N (p_zA l) h
  have S := sx.2.2.1
  refine (contDiffAt_const.mul (ContDiffAt.sum fun l _ => ((Hh_cd h).mul (tw_cd h 0 i l)).mul (sx.2.2.2.1 l))).add (contDiffAt_const.mul ?_)
  refine (((ContDiffAt.sum fun m _ => ContDiffAt.sum fun l _ => (eu'.mul ((contDiffAt_const.mul (ds i.succ m l)).add (ds m.succ i l))).mul (S m l)).add (ContDiffAt.sum fun m _ => ContDiffAt.sum fun l _ => (em m).mul ((s i l).mul (S m l)))).sub
    (ContDiffAt.sum fun m _ => ContDiffAt.sum fun l _ => (em i).mul ((s m l).mul (S m l)))).add (ContDiffAt.sum fun l _ => contDiffAt_const.mul ((nv l).mul (S i l)))
lemma Vg_lat (i : Fin 3) (e : Event) : Lat (Vg X i) e := by
  have o := isOpen_univ (X := ℝ); have F := rip_fair 0; have G := hX.fair
  have s := fun i l => (F.s.ij o i l).lat o (e := e) trivial
  have ds := fun (c : Fin 4) i l => ((F.s.ij o i l).D o c).lat o (e := e) trivial
  have S := fun i l => (G.s.ij o i l).lat o (e := e) trivial
  have b := fun l => (G.b.i o l).lat o (e := e) trivial
  have H : Lat Hh e := ((lf mild_q e).mul (.const (1 / 8))).congr (.of_forall fun z => by rw [Hh_e]; ring)
  have em : ∀ m, Lat (Em m) e := fun m => ((Lat.const 2).mul (lf mild_e1 e)).mul (pl_lat m e)
  have nv := fun l => Wv_lat 0 tame_N (p_zA l) e
  refine ((Lat.const (-2)).mul (.sum _ fun l => (H.mul (tw_lat i l e)).mul (b l))).add ((Lat.const _).mul ?_)
  exact (((Lat.sum _ fun m => .sum _ fun l => ((lf mild_eu e).mul (((Lat.const _).mul (ds i.succ m l)).add (ds m.succ i l))).mul (S m l)).add (.sum _ fun m => .sum _ fun l => (em m).mul ((s i l).mul (S m l)))).sub
    (.sum _ fun m => .sum _ fun l => (em i).mul ((s m l).mul (S m l)))).add (.sum _ fun l => (Lat.const 2).mul ((nv l).mul (S i l)))
lemma Vg_kink (i : Fin 3) : Kink Z0 univ (Vg X i) := .of isOpen_univ (fun _ _ h => Vg_cd hX i h) fun e _ => Vg_lat hX i e
end
end LCC17
