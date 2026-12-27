import LCC13_Eqs3
import LCC19_Statement
import LCC19_Grow
import LCC19_p13Eqs2
import LCC19_p13KindD
/-! For the wider class of motions: what LCC13_Eqs3 proves of a motion, changed in 7 places where the wider class asks for it. The clock's rate: all lengths of the slice changed by one factor that may differ from place to place. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19
open LCC13
open LCC2 hiding still
open LCC1 LCC3
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (Glued cube slab door)
open LCC10 hiding Same Bump Gd place_cont still
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S : Story k} {t : ℝ}
section one
variable (M : Motion w K J A S) {e : Event} (he : e 0 ∈ J)
include M he
/-- the shape along the time line of a place -/
lemma h_line (i j : Fin 3) : HasDerivAt (fun r : ℝ => S.h (e + r • (Pi.single 0 1 : Event)) i j) (sD S.h e 0 i j) 0 := D_line ((M.h2 he i j).differentiableAt (by simp)) 0
/-- the slice's volume grows as its shape does -/
lemma root_rate : D 0 S.root e = S.root e * S.θ e := by
  have a := D_line ((root_c2 M he).differentiableAt (by simp)) 0
  have b := root_turn (H := fun r : ℝ => S.h (e + r • (Pi.single 0 1 : Event))) (X := sD S.h e 0) (h := S.h e) (h_line M he) (by simp) (M.det he)
  refine (a.unique b).trans ?_
  unfold Story.θ Story.U up Story.root Story.q; simp only [Fin.sum_univ_three]; ring
lemma q_rate (i j : Fin 3) : D 0 (fun z => S.q z i j) e = -∑ a, ∑ b, S.q e i a * sD S.h e 0 a b * S.q e b j := by
  have a := D_line ((q_c2 M he i j).differentiableAt (by simp)) 0
  have b := qi_turn (H := fun r : ℝ => S.h (e + r • (Pi.single 0 1 : Event))) (X := sD S.h e 0) (h := S.h e) (h_line M he) (by simp) (M.det he) i j
  exact a.unique b
/-- sums of h^ij over psi h_ij -/
lemma up_one (ψ : ℝ) (i j : Fin 3) : up (S.q e) (fun i j => ψ * S.h e i j) i j = ψ * if i = j then 1 else 0 := by
  rw [← qh M he i j]; unfold up; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun l _ => by ring
end one
section eqs
variable (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (M : Motion w K J A S)
include oJ hA hK M
/-- k's rate of change is the same all over a slice -/
lemma grow_rate {e : Event} (he : e 0 ∈ J) : D 0 S.grow e = D 0 S.grow (Fin.cons (e 0) 0) := by
  have a : ∀ z : Event, z 0 ∈ J → S.grow z = S.grow (Fin.cons (z 0) 0) := fun z hz => one_place (t := z 0) (fun y hy => (grow_c1 M (by rwa [hy]) oJ hA hK).differentiableAt (by simp)) (fun y hy i => grow_even oJ hA hK M (by rwa [hy]) i) rfl
  rw [close oJ a he 0]
  have l1 := D_line (f := S.grow) (e := Fin.cons (e 0) 0) ((grow_c1 M (e := Fin.cons (e 0) 0) he oJ hA hK).differentiableAt (by simp)) 0
  have d : DifferentiableAt ℝ (fun z : Event => S.grow (Fin.cons (z 0) 0)) e := by
    have c : ContDiffAt ℝ 1 (fun z : Event => (Fin.cons (z 0) 0 : Event)) e := contDiffAt_pi.2 fun c => by refine Fin.cases ?_ (fun i => ?_) c <;> simp <;> fun_prop
    exact ((grow_c1 M (e := Fin.cons (e 0) 0) he oJ hA hK).comp e c).differentiableAt (by simp)
  have l2 := D_line d 0
  refine l2.unique (l1.congr_of_eventuallyEq (Eventually.of_forall fun r => ?_))
  show S.grow _ = S.grow _; congr 1; funext c; refine Fin.cases ?_ (fun i => ?_) c <;> simp
/-- the clock's rate -/
theorem clock_eq (ht : t ∈ J) {ψ : Event → ℝ} (hψ : Test A t ψ) :
    S.c1 w t * Sum A t (fun e => S.root e * ψ e) - 2 * Sum A t (fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ ψ e)
      - 2 * Sum A t (fun e => S.root e * S.N e * ψ e * (S.kk e - w.Lam))
      - 8 * Real.pi * w.c.G * ∑ j, Sum A t (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * ψ (spot (S.F.v j) e)))
      - 24 * Real.pi * w.c.G * Sum A t (fun e => S.root e * S.F.nu e * S.Y e * ψ e)
      = 16 * Real.pi * w.c.G * Sum A t fun e => S.root e * S.N e * S.H w e * ψ e := by
  have G := w.c.hG.ne'; have pi := Real.pi_ne_zero
  have J' : ∀ {z : Event}, z 0 = t → z 0 ∈ J := fun h => by rwa [h]
  have c := still_c1 hψ
  have gφ : Glued A (still t ψ) := still_glue hψ.glue
  have son : ∀ e, e 0 = t → still t ψ e = ψ e := fun e he => still_on he
  have sdi : ∀ (i : Fin 3) (e : Event), e 0 = t → D i.succ (still t ψ) e = D i.succ ψ e := fun i e he => still_D hψ he i
  have srt : ∀ e, D 0 (still t ψ) e = 0 := still_rate hψ
  set φ := still t ψ with hφ
  -- the change of all lengths by one factor
  set g : Event → Fld := cH fun z i j => φ z * S.h z i j with hg
  have g1 : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 g e := fun e he => (contDiffAt_const.prodMk (contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => (c e).mul ((M.h2 he i j).of_le (by norm_num)))).prodMk contDiffAt_const
  have gg : Glued A g := fun e m => by
    have : (fun i j => φ (e + A • Pi.single m.succ 1) * S.h (e + A • Pi.single m.succ 1) i j) = fun i j => φ e * S.h e i j := by rw [gφ e m, glue_h M e m]
    show ((0, fun i j => φ (e + A • Pi.single m.succ 1) * S.h (e + A • Pi.single m.succ 1) i j), 0, 0, 0) = _; rw [this]; rfl
  have law := law_told oJ hA hK M ht g1 gg
  -- its part in time
  set R : Event → ℝ := fun e => -(2 / (16 * Real.pi * w.c.G)) * (S.root e * (φ e * S.grow e)) with hR
  have rate : ∀ s ∈ J, (Sum A s fun e => Gd w S e (look (0, Pi.single 0 (g e)))) = Sum A s R := fun s hs => Sum_congr fun e he => by
    have he' : e 0 ∈ J := by rwa [he]
    have hf : half (g e).1.2 = fun i j => φ e * S.h e i j := by funext i j; show (φ e * S.h e i j + φ e * S.h e j i) / 2 = _; rw [M.symm he' j i]; ring
    rw [look_rate, hf, Gd_rate M he']
    simp only [up_one M he']
    have : S.grow e = S.mb e 0 0 + S.mb e 1 1 + S.mb e 2 2 := by rw [grow_sum, Fin.sum_univ_three]
    simp only [hR, Fin.sum_univ_three]; rw [this]; simp; ring
  have R1 : ∀ e, e 0 ∈ J → ContDiffAt ℝ 1 R e := fun e he => contDiffAt_const.mul (((root_c2 M he).of_le (by norm_num)).mul ((c e).mul (grow_c1 M he oJ hA hK)))
  have gR : Glued A R := fun e m => by simp only [hR]; rw [glue_root M e m, gφ e m, glue_grow M e m]
  have dR := Sum_ddt oJ hA ht R1 gR
  have eq1 : Sum A t (D 0 R) = Sum A t (fun e => Gd w S e (look (g e, slop g e))) - ∑ j, Sum A t (Mt K S j g) :=
    dR.unique (law.congr_of_eventuallyEq (by filter_upwards [oJ.mem_nhds ht] with s hs using (rate s hs).symm))
  -- what may be summed
  have fr : Fn A t S.root := ⟨fun e he => (root_c2 M (J' he)).continuousAt, glue_root M⟩
  have fψ := hψ.fn
  have tN' : Test A t S.N := ⟨fun e he => n1 M (J' he), M.glued.1⟩
  have fN := tN'.fn
  have fq : ∀ i j, Fn A t fun e => S.q e i j := fun i j => ⟨fun e he => (q_c2 M (J' he) i j).continuousAt, (glue_q M).map fun h => h i j⟩
  have fL : Fn A t fun e => L3 (S.q e) (sD S.h e) := ⟨fun e he => (L3_c1 M (J' he)).continuousAt, glue_L3 M⟩
  have fF : ∀ i : Fin 3, Fn A t fun e => Fl (S.q e) (sD S.h e) i := fun i => ⟨fun e he => (Fl_c1 M (J' he) i).continuousAt, glue_Fl M i⟩
  have fD : ∀ i : Fin 3, Fn A t (D i.succ ψ) := fun i => hψ.dfn _
  have fDN : ∀ i : Fin 3, Fn A t (D i.succ S.N) := fun i => tN'.dfn _
  have fk : Fn A t S.kk := ⟨fun e he => (kk_c1 M (J' he) oJ hA hK).continuousAt, glue_kk M⟩
  have fg : Fn A t S.grow := ⟨fun e he => (grow_c1 M (J' he) oJ hA hK).continuousAt, glue_grow M⟩
  have fW : Fn A t (S.W w) := ⟨fun e he => W_ca M (J' he), glue_W M⟩
  have fpl : Fn A t (S.pull w) := ⟨fun e he => pull_ca M (J' he), glue_pull M⟩
  have fp : Fn A t S.p := ⟨fun e he => p_ca M (J' he), glue_p M⟩
  have fH : Fn A t (S.H w) := (fpl.mul fp).sub fW
  have fY : Fn A t S.Y := ⟨fun e he => (Y_c1 M (J' he)).continuousAt, glue_Y M⟩
  have fnu : Fn A t S.F.nu := ⟨fun e he => (M.even.1 e (J' he)).continuousAt, glue_nu M⟩
  -- energy, with N psi for the change
  have en := energy_eq oJ hA hK M ht (tN'.mul hψ)
  -- matter
  have mt : ∀ j, Sum A t (Mt K S j g) = -(1 / 2) * Sum A t (fun e => (K j).M (place e) * (S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * ψ (spot (S.F.v j) e))) := fun j => by
    rw [← Sum_mul]; refine Sum_congr fun e he => ?_
    have o := own_pos M (J' he) j
    have n : 0 < S.N (spot (S.F.v j) e) := M.N.2 (spot (S.F.v j) e) (J' he)
    have s : φ (spot (S.F.v j) e) = ψ (spot (S.F.v j) e) := still_on he
    have o2 : S.own j e ^ 2 = S.N (spot (S.F.v j) e) ^ 2 - sq (S.h (spot (S.F.v j) e)) (dash (S.F.v j) e) := Real.sq_sqrt (Real.sqrt_pos.1 o).le
    have x : sq (fun a b => φ (spot (S.F.v j) e) * S.h (spot (S.F.v j) e) a b) (dash (S.F.v j) e) = ψ (spot (S.F.v j) e) * (S.N (spot (S.F.v j) e) ^ 2 - S.own j e ^ 2) := by
      rw [o2, s]; unfold sq; rw [sub_sub_cancel, Finset.mul_sum]; refine Finset.sum_congr rfl fun a _ => ?_; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun b _ => by ring
    unfold Mt Story.gam
    show (K j).M (place e) * ((S.N (spot (S.F.v j) e) * 0 - sq (fun a b => φ (spot (S.F.v j) e) * S.h (spot (S.F.v j) e) a b) (dash (S.F.v j) e) / 2) / S.own j e) + (K j).m (place e) * ((K j).f * 0 + 0) = _
    rw [x]; field_simp; ring
  rw [Finset.sum_congr rfl fun j _ => mt j, ← Finset.mul_sum] at eq1
  -- the slice's part: at every event
  have ev := fun {e : Event} (he : e 0 = t) => And.intro (nu_even oJ hA hK M (J' he)) (And.intro (kp_even oJ hA hK M (J' he)) (mu_even oJ hA hK M (J' he)))
  have b1 : ∀ e, e 0 = t → Gd w S e (look (g e, slop g e)) - D 0 R e =
      (1 / (16 * Real.pi * w.c.G)) * (2 * (S.root e * S.N e * ψ e * (S.kk e - w.Lam)) - S.root e * (S.N e * ψ e) * (1 / 2) * (S.kk e - S.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e)
        + 1 / 2 * (S.root e * ((S.N e * ψ e) * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ (fun z => S.N z * ψ z) e * Fl (S.q e) (sD S.h e) i)) + 2 * (S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ ψ e)
        + 2 * D 0 S.grow (Fin.cons t 0) * (S.root e * ψ e))
      + S.root e * S.N e * S.H w e * ψ e + 3 / 2 * (S.root e * S.F.nu e * S.Y e * ψ e) + 3 / 2 * (S.kp (Fin.cons t 0) * S.F.mu (Fin.cons t 0)) * (S.root e * ψ e) := fun e he => by
    have he' := J' he
    have n := (M.N.2 e he').ne'; have r := (root0 M he').ne'
    have dψ := (c e).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
    have d0 : D 0 R e = -(2 / (16 * Real.pi * w.c.G)) * (ψ e * (S.root e * D 0 S.grow (Fin.cons t 0) + S.root e * S.θ e * S.grow e)) := by
      have x1 : DifferentiableAt ℝ S.root e := (root_c2 M he').differentiableAt (by simp)
      have x2 : DifferentiableAt ℝ S.grow e := (grow_c1 M he' oJ hA hK).differentiableAt (by simp)
      have x3 : DifferentiableAt ℝ (fun z => φ z * S.grow z) e := dψ.fun_mul x2
      have x4 : D 0 R e = -(2 / (16 * Real.pi * w.c.G)) * D 0 (fun z => S.root z * (φ z * S.grow z)) e := by unfold LCC2.D; rw [hR, fderiv_const_mul (x1.fun_mul x3)]; rfl
      rw [x4, D_mul x1 x3, D_mul dψ x2, root_rate M he', grow_rate oJ hA hK M he', srt, he, son e he]; ring
    rw [look_oneway M he' oJ dψ, Gd_oneway M he' oJ (ev he) (push_eq oJ hA hK M he'), d0, srt, son e he]
    simp only [sdi _ e he]
    have dN : ∀ i : Fin 3, D i.succ (fun z => S.N z * ψ z) e = S.N e * D i.succ ψ e + D i.succ S.N e * ψ e := fun i => D_mul ((n1 M he').differentiableAt (by simp)) (hψ.d he) _
    simp only [dN]
    have k1 := grow_eq M he'; have k2 := kk_eq M he'
    have k4 : S.θ e = S.N e * S.grow e + 3 * S.sig e := by linarith
    have k5 : S.EE e = S.N e ^ 2 * S.kk e + 2 * S.sig e * S.θ e - 3 * S.sig e ^ 2 := by linarith
    have e1 : S.kp e = S.kp (Fin.cons t 0) := one_place (fun z hz => (kp_c1 M (J' hz)).differentiableAt (by simp)) (fun z hz i => kp_even oJ hA hK M (J' hz) i) he
    have e2 : S.F.mu e = S.F.mu (Fin.cons t 0) := one_place (fun z hz => (M.even.2.2 z (J' hz)).differentiableAt (by simp)) (fun z hz i => mu_even oJ hA hK M (J' hz) i) he
    rw [k5, k4, e1, e2]
    generalize D 0 S.grow (Fin.cons t 0) = g0
    generalize L3 (S.q e) (sD S.h e) = l3
    generalize S.kp (Fin.cons t 0) = kk0; generalize S.F.mu (Fin.cons t 0) = mu0
    simp only [Fin.sum_univ_three]
    field_simp
    ring
  -- and summed
  have fM' : ∀ j, Fn A t fun e => (K j).M (place e) := fun j => ⟨fun _ _ => ((hK.smooth j).1.comp place_cont).continuousAt, (hK.glued j).1⟩
  have fgm : ∀ j, Fn A t (S.gam j) := fun j => ⟨fun _ he => (gam_c1 M (J' he) j).continuousAt, glue_gam M j⟩
  have fig : ∀ j, Fn A t fun e => 1 / S.gam j e := fun j => (Fn.const 1).div (fgm j) fun e he => (div_pos (M.N.2 (spot (S.F.v j) e) (J' he)) (own_pos M (J' he) j)).ne'
  have fsp : ∀ j, Fn A t fun e => S.N (spot (S.F.v j) e) * ψ (spot (S.F.v j) e) := fun j => (fN.mul fψ).spot (fun _ he => M.spot_ca (J' he) j) (M.glue_v j)
  have m3 : ∑ j, Sum A t (fun e => (K j).M (place e) * (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * ψ (spot (S.F.v j) e)))
      = ∑ j, Sum A t (fun e => (K j).M (place e) * (S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * ψ (spot (S.F.v j) e))) + ∑ j, Sum A t (fun e => (K j).M (place e) * S.gam j e * (S.N (spot (S.F.v j) e) * ψ (spot (S.F.v j) e))) := by
    rw [← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
    have a1 := fM' j; have a2 := fgm j; have a3 := fig j; have a4 := fsp j
    rw [← SFadd (by fn) (by fn)]; exact Sum_congr fun e _ => by ring
  set f1 : Event → ℝ := fun e => S.root e * S.N e * ψ e * (S.kk e - w.Lam) with hf1
  set f2 : Event → ℝ := fun e => S.root e * (S.N e * ψ e) * (S.kk e - S.grow e ^ 2 + 2 * w.Lam + 16 * Real.pi * w.c.G * S.W w e) with hf2
  set f3 : Event → ℝ := fun e => S.root e * ((S.N e * ψ e) * L3 (S.q e) (sD S.h e) - ∑ i : Fin 3, D i.succ (fun z => S.N z * ψ z) e * Fl (S.q e) (sD S.h e) i) with hf3
  set f4 : Event → ℝ := fun e => S.root e * ∑ i : Fin 3, ∑ j : Fin 3, S.q e i j * D i.succ S.N e * D j.succ ψ e with hf4
  set f5 : Event → ℝ := fun e => S.root e * ψ e with hf5
  set f6 : Event → ℝ := fun e => S.root e * S.N e * S.H w e * ψ e with hf6
  set f7 : Event → ℝ := fun e => S.root e * S.F.nu e * S.Y e * ψ e with hf7
  have fDNψ : ∀ i : Fin 3, Fn A t (D i.succ fun z => S.N z * ψ z) := fun i => (tN'.mul hψ).dfn _
  have g1' : Fn A t f1 := by rw [hf1]; fn
  have g2' : Fn A t f2 := by rw [hf2]; fn
  have g3' : Fn A t f3 := by rw [hf3]; fn
  have g4' : Fn A t f4 := by rw [hf4]; fn
  have g5' : Fn A t f5 := by rw [hf5]; fn
  have g6' : Fn A t f6 := by rw [hf6]; fn
  have g7' : Fn A t f7 := by rw [hf7]; fn
  have gR' : Fn A t (D 0 R) := ⟨fun e he => D_ca (R1 e (J' he)) 0, gR.D 0⟩
  set k1 := D 0 S.grow (Fin.cons t 0)
  set k2 := S.kp (Fin.cons t 0) * S.F.mu (Fin.cons t 0) with hk2
  have tot : Sum A t (fun e => Gd w S e (look (g e, slop g e))) = Sum A t (D 0 R) + (1 / (16 * Real.pi * w.c.G)) * (2 * Sum A t f1 - 1 / 2 * Sum A t f2 + 1 / 2 * Sum A t f3 + 2 * Sum A t f4 + 2 * k1 * Sum A t f5) + Sum A t f6 + 3 / 2 * Sum A t f7 + 3 / 2 * k2 * Sum A t f5 := by
    have x : ∀ e, e 0 = t → Gd w S e (look (g e, slop g e)) = (D 0 R e + (1 / (16 * Real.pi * w.c.G)) * (2 * f1 e - 1 / 2 * f2 e + 1 / 2 * f3 e + 2 * f4 e + 2 * k1 * f5 e)) + f6 e + 3 / 2 * f7 e + 3 / 2 * k2 * f5 e := fun e he => by
      have := b1 e he; simp only [hf1, hf2, hf3, hf4, hf5, hf6, hf7]; linear_combination this
    rw [Sum_congr x, SFadd (by fn) (by fn), SFadd (by fn) (by fn), SFadd (by fn) (by fn), SFadd (by fn) (by fn), Sum_mul, Sum_mul, Sum_mul, SFadd (by fn) (by fn), SFadd (by fn) (by fn), SFadd (by fn) (by fn), SFsub (by fn) (by fn), Sum_mul, Sum_mul, Sum_mul, Sum_mul, Sum_mul]
  rw [m3]
  have en' : Sum A t f3 = Sum A t f2 + 16 * Real.pi * w.c.G * ∑ j, Sum A t fun e => (K j).M (place e) * S.gam j e * (S.N (spot (S.F.v j) e) * ψ (spot (S.F.v j) e)) := en
  have c1 : S.c1 w t = -2 * k1 - 24 * Real.pi * w.c.G * k2 := by rw [hk2]; unfold Story.c1; ring
  rw [en'] at tot; rw [tot] at eq1
  rw [c1]
  have key : (1 / (16 * Real.pi * w.c.G)) * (16 * Real.pi * w.c.G) = 1 := by field_simp
  generalize 1 / (16 * Real.pi * w.c.G) = iG at eq1 key
  linear_combination (16 * Real.pi * w.c.G) * eq1 + (2 * Sum A t f1 + 1 / 2 * (16 * Real.pi * w.c.G * ∑ j, Sum A t fun e => (K j).M (place e) * S.gam j e * (S.N (spot (S.F.v j) e) * ψ (spot (S.F.v j) e))) + 2 * Sum A t f4 + 2 * k1 * Sum A t f5) * key
end eqs
end LCC19
