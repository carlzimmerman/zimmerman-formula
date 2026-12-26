import LCC14_Empty
import LCC14_Weight
/-! With no galaxy: nothing but gravity's waves. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {c : Par} {K : Fin 0 → Kind} {J : Set ℝ} {G G' : Rip 0} {t mu : ℝ} {e : Event}

lemma cross_sq (s b : Fin 3 → Fin 3 → ℝ) (sy : ∀ i l, s i l = s l i) (tr : ∑ i, s i i = 0) :
    ∑ i, ∑ l, (s i l - b i l - b l i + 2 / 3 * LCC10.one i l (∑ m, b m m)) * ((s i l - b i l - b l i + 2 / 3 * LCC10.one i l (∑ m, b m m)) - s i l)
      = ∑ i, ∑ l, (s i l - b i l - b l i + 2 / 3 * LCC10.one i l (∑ m, b m m)) * (s i l - b i l - b l i + 2 / 3 * LCC10.one i l (∑ m, b m m)) - ∑ i, ∑ l, s i l * s i l + 2 * ∑ i, ∑ l, s i l * b i l := by
  have h1 := sy 1 0; have h2 := sy 2 0; have h3 := sy 2 1
  have h4 : s 2 2 = -s 0 0 - s 1 1 := by rw [Fin.sum_univ_three] at tr; linarith
  simp only [Fin.sum_univ_three, LCC10.one]; simp only [Fin.isValue, ite_true, show (0 : Fin 3) ≠ 1 by decide, show (0 : Fin 3) ≠ 2 by decide, show (1 : Fin 3) ≠ 0 by decide, show (1 : Fin 3) ≠ 2 by decide, show (2 : Fin 3) ≠ 0 by decide, show (2 : Fin 3) ≠ 1 by decide, ite_false]
  rw [h1, h2, h3, h4]; ring
/-- no slopes, and it fades: it is not there -/
lemma gone (oJ : IsOpen J) {F : Event → ℝ} (kF : Kink ∅ J F) (h1 : De ∅ J 1 F) (h2 : ∀ i : Fin 3, De ∅ J 2 (D i.succ F)) (ht : t ∈ J) (z : ∫ x : Space, ∑ i : Fin 3, D i.succ F (pt t x) * D i.succ F (pt t x) ≤ 0) (x : Space) : F (pt t x) = 0 := by
  have H := Holds.slice isClosed_empty oJ measure_empty (s2a 0 one_pos) kF h1 h2 ht
  have a := ae0 ⟨H.1, rfl⟩ (.of_forall fun x => mul_nonneg (sq_nonneg _) (mul_self_nonneg _)) (by linarith [H.2])
  refine all0 (kF.slice oJ ht).continuous (a.mono fun x q => ?_) x
  exact mul_self_eq_zero.1 ((mul_eq_zero.1 q).resolve_left (pow_pos ((s2a 0 one_pos).2.1 x) 2).ne')

section
variable (E : Env c K (empty mu) ∅) (oJ : IsOpen J) (oc : J.OrdConnected) (A : Mo c K (empty mu) ∅ J G G')
include E oJ oc A
theorem quiet : ∀ e, e 0 ∈ J → G.a e = 0 ∧ G.d e = 0 ∧ G.b e = 0 ∧ spread G.l e = 0 ∧ grad G.u e = 0 := by
  have f := A.fd.j
  have k0 := kpi_pos c
  have n1 : ∀ x, (empty mu).n x = 1 := fun _ => rfl
  have f1 : ∀ x, (empty mu).f x = 1 := fun _ => rfl
  have no : ∀ e : Event, place e ∉ (∅ : Set Space) := fun _ => notMem_empty _
  have dv0 : ∀ e, e 0 ∈ J → ∀ m, dv (jt G e) m = 0 := fun e he m => A.across e he (no e) m
  have pe : ∀ e : Event, pt (e 0) (place e) = e := pt_place
  have o : ∀ {F : Event → ℝ}, (∀ e, e 0 ∈ J → F e = 0) → ∀ e, e 0 ∈ J → ∀ c, D c F e = 0 := fun {F} h e he c => by
    rw [D_near (F := fun _ => 0) (show ∀ᶠ z in 𝓝 e, F z = 0 by filter_upwards [(isOpen_time oJ).mem_nhds he] with z hz; exact h z hz) c]; exact (HasD.const 0).v
  have dd : ∀ e, e 0 ∈ J → G.d e = 0 := fun e he => by
    have L := (law_a E oJ A oc A.fair.d f.d f.dd he).2
    have q : ∀ x : Space, La c K (empty mu) x (jt G (pt (e 0) x)) (G.d (pt (e 0) x)) (fun i => D i.succ G.d (pt (e 0) x)) = 8 / kpi c * ∑ i : Fin 3, D i.succ G.d (pt (e 0) x) * D i.succ G.d (pt (e 0) x) := fun x => by
      unfold La; simp only [dv0 (pt (e 0) x) he, e_f, e_load, e_W, c.slope_zero, Finset.univ_eq_empty, Finset.sum_empty, mul_zero, zero_mul, zero_div, Finset.sum_const_zero, add_zero, sub_zero]; rfl
    rw [integral_congr_ae (.of_forall q), integral_const_mul] at L
    have := gone oJ A.fair.d f.d f.dd he (le_of_eq ((mul_eq_zero.1 L).resolve_left (by positivity))) (place e); rwa [pe] at this
  have aa : ∀ e, e 0 ∈ J → G.a e = 0 := fun e he => by
    have L := (law_d E oJ A oc A.fair.a f.a f.da he).2
    have q : ∀ x : Space, Ld c K (empty mu) x (jt G (pt (e 0) x)) (G.a (pt (e 0) x)) (fun i => D i.succ G.a (pt (e 0) x)) = 8 / kpi c * ∑ i : Fin 3, D i.succ G.a (pt (e 0) x) * D i.succ G.a (pt (e 0) x) := fun x => by
      unfold Ld; simp only [dv0 (pt (e 0) x) he, e_n, e_f, e_load, e_W, e_rise, c.slope_zero, Finset.univ_eq_empty, Finset.sum_empty, mul_zero, zero_mul, zero_div, Finset.sum_const_zero, add_zero, sub_zero]; rfl
    rw [integral_congr_ae (.of_forall q), integral_const_mul] at L
    have := gone oJ A.fair.a f.a f.da he (le_of_eq ((mul_eq_zero.1 L).resolve_left (by positivity))) (place e); rwa [pe] at this
  have uu : ∀ e, e 0 ∈ J → grad G.u e = 0 := fun e he => by
    have jg : Jump ∅ J (grad G.u) := Jump.toLp fun i => D_jump A.fair.u oJ _
    have L := law_slice (Φ := Pp (grad G.u)) E oJ oc A (fPp oJ jg) (dPp fun i => f.du i) (fun _ => rfl) (fun _ _ => rfl) he
    have q : ∀ x : Space, pol (QQ c K (empty mu) x) (jt G (pt (e 0) x)) (jt (Pp (grad G.u)) (pt (e 0) x)) = ∑ i : Fin 3, D i.succ G.u (pt (e 0) x) * D i.succ G.u (pt (e 0) x) := fun x => by
      rw [jt_p, pol_p]; unfold Lp; simp only [e_load, e_rise, c.slope_zero, mul_zero, zero_mul, zero_div, add_zero, sub_zero]; rfl
    rw [integral_congr_ae (.of_forall q)] at L
    have I := sint E oJ (q := fun _ j => ∑ i, Jdu j i * Jdu j i) (De.sum (m := 4) Finset.univ fun i => (f.du i).mul (f.du i)) he
    have z := ae0 ⟨I, rfl⟩ (.of_forall fun x => Finset.sum_nonneg fun i _ => mul_self_nonneg _) (le_of_eq L)
    ext i
    have cu : Continuous fun x : Space => D i.succ G.u (pt (e 0) x) := continuous_iff_continuousAt.2 fun x => by
      have a := (LCC10.D_cd' (n := 0) (A.fair.u.1 (pt (e 0) x) he (no _)) i.succ (by simp)).continuousAt
      exact a.comp (f := fun x : Space => pt (e 0) x) (by have := (pt_lip (e 0) x).cont; exact this)
    have := all0 cu (z.mono fun x q => mul_self_eq_zero.1 ((Finset.sum_eq_zero_iff_of_nonneg fun l _ => mul_self_nonneg (Jdu (jt G (pt (e 0) x)) l)).1 q i (Finset.mem_univ i))) (place e)
    rw [pe] at this; exact this
  have bb : ∀ e, e 0 ∈ J → G.b e = 0 := fun e he => by
    have L := law_slice (Φ := Pb G.b) E oJ oc A (fPb oJ A.fair.b) (dPb f.b f.db) (fun _ => rfl) (fun _ _ => rfl) he
    have W := drift_two E oJ A he
    have q : ∀ x : Space, pol (QQ c K (empty mu) x) (jt G (pt (e 0) x)) (jt (Pb G.b) (pt (e 0) x)) = (2 * kpi c)⁻¹ * (mT (jt G (pt (e 0) x)) - ∑ i, ∑ l, Jst (jt G (pt (e 0) x)) i l * Jst (jt G (pt (e 0) x)) i l + 2 * ∑ i, ∑ l, Jst (jt G (pt (e 0) x)) i l * Jdb (jt G (pt (e 0) x)) i l) := fun x => by
      have he' : pt (e 0) x 0 ∈ J := he
      rw [flat_pol (fun g => g.elim0) (jt G (pt (e 0) x)) (jt (Pb G.b) (pt (e 0) x)) (aa _ he') (dd _ he') (fun i => o aa _ he' _) (fun i => o dd _ he' _) (fun i => congrArg (fun v : Space => v i) (uu _ he')) (dv0 _ he')]
      have s1 := st_sym E oJ A (e := pt (e 0) x) he (no _)
      have j1 : ∀ i l, jtw (jt (Pb (k := 0) G.b) (pt (e 0) x)) i l = jtw (jt G (pt (e 0) x)) i l - Jst (jt G (pt (e 0) x)) i l := fun i l => by
        rw [jt_b]; change (0 : ℝ) - Jdb (jt G (pt (e 0) x)) i l - Jdb (jt G (pt (e 0) x)) l i + 2 / 3 * LCC10.one i l (∑ m, Jdb (jt G (pt (e 0) x)) m m) = _; unfold jtw; ring
      have j2 : ∀ m i l, Jds (jt (Pb (k := 0) G.b) (pt (e 0) x)) m i l = 0 := fun m i l => by rw [jt_b]; rfl
      have j3 : ∀ i, Jdu (jt (Pb (k := 0) G.b) (pt (e 0) x)) i = 0 := fun i => by rw [jt_b]; rfl
      simp only [j1, j2, j3, Finset.univ_eq_empty, Finset.sum_empty, mul_zero, Finset.sum_const_zero, add_zero, sub_zero]
      congr 1
      have key := cross_sq (Jst (jt G (pt (e 0) x))) (Jdb (jt G (pt (e 0) x))) s1.1 s1.2
      exact key
    rw [integral_congr_ae (.of_forall q), integral_const_mul] at L
    have L := (mul_eq_zero.1 L).resolve_left (by positivity)
    have i0 := sint E oJ (q := fun _ => mT) (mT_De f) he
    have i1 := sint E oJ (q := fun _ j => ∑ i, ∑ l, Jst j i l * Jdb j i l) (De.sum (m := 4) Finset.univ fun i => De.sum (m := 4) Finset.univ fun l => (f.st i l).mul (f.db i l)) he
    have i3 := sint E oJ (q := fun _ j => ∑ i, ∑ l, Jst j i l * Jst j i l) (De.sum (m := 4) Finset.univ fun i => De.sum (m := 4) Finset.univ fun l => (f.st i l).mul (f.st i l)) he
    have T : Su (fun x : Space => mT (jt G (pt (e 0) x))) (su G (e 0) fun _ => mT) := ⟨i0, rfl⟩
    have R := (((T.sub ⟨i3, rfl⟩).add (Su.cmul 2 ⟨i1, W.1⟩)).2).symm.trans L
    have B0 : (su G (e 0) fun _ => mB) ≤ 0 := by linarith [W.2]
    ext i
    have P : ∀ i, Integrable fun x : Space => ∑ m : Fin 3, D m.succ (fun z => G.b z i) (pt (e 0) x) * D m.succ (fun z => G.b z i) (pt (e 0) x) := fun i => sint E oJ (q := fun _ j => ∑ m, Jdb j m i * Jdb j m i) (De.sum (m := 4) _ fun m => (f.db m i).mul (f.db m i)) he
    have B1 : ∫ x : Space, ∑ m : Fin 3, D m.succ (fun z => G.b z i) (pt (e 0) x) * D m.succ (fun z => G.b z i) (pt (e 0) x) ≤ su G (e 0) fun _ => mB := by
      refine integral_mono (P i) (sint E oJ (q := fun _ => mB) (mB_De f) he) fun x => ?_
      change _ ≤ ∑ m, ∑ l, Jdb (jt G (pt (e 0) x)) m l * Jdb (jt G (pt (e 0) x)) m l
      exact Finset.sum_le_sum fun m _ => Finset.single_le_sum (f := fun l => Jdb (jt G (pt (e 0) x)) m l * Jdb (jt G (pt (e 0) x)) m l) (fun _ _ => mul_self_nonneg _) (Finset.mem_univ i)
    have := gone oJ ((A.fair.b.i oJ i).kink oJ) (f.b i) (fun m => f.db m i) he (B1.trans B0) (place e); rwa [pe] at this
  refine fun e he => ⟨aa e he, dd e he, bb e he, ?_, uu e he⟩
  have g := A.grow e he (no e)
  have sb : spread G.b e = 0 := Finset.sum_eq_zero fun i _ => o (F := fun z => G.b z i) (fun e he => by rw [bb e he]; rfl) e he _
  unfold swell at g; rw [o dd e he, sb, bb e he, inner_zero_left] at g; simp only [n1, f1] at g; linarith
end
/-- smooth where Y is not nothing, times Y -/
lemma glue {F Y : Event → ℝ} (cY : ContDiff ℝ ∞ Y) (sub : tsupport Y ⊆ {e : Event | e 0 ∈ J}) (cF : ∀ e, e 0 ∈ J → ContDiffAt ℝ ∞ F e) : ContDiff ℝ ∞ fun e => F e * Y e := contDiff_iff_contDiffAt.2 fun e => by
  by_cases h : e ∈ tsupport Y
  · exact (cF e (sub h)).mul cY.contDiffAt
  · have q : (fun e => F e * Y e) =ᶠ[𝓝 e] fun _ => 0 := by
      filter_upwards [(isClosed_tsupport Y).isOpen_compl.mem_nhds h] with z hz; rw [image_eq_zero_of_notMem_tsupport hz, mul_zero]
    exact contDiffAt_const.congr_of_eventuallyEq q
lemma four {q : ℝ} (a a' b b' : Fin 3 → ℝ) : ∑ i, q * (-(1 / 2) * (a i + a' i) + (b i + b' i)) = q * (-(1 / 2) * (∑ i, a i + ∑ i, a' i) + (∑ i, b i + ∑ i, b' i)) := by simp only [Fin.sum_univ_three]; ring

section
variable (E : Env c K (empty mu) ∅) (oJ : IsOpen J) (oc : J.OrdConnected) (A : Mo c K (empty mu) ∅ J G G')
include E oJ oc A
/-- what is left passes at light's speed -/
theorem waves : ∀ e, e 0 ∈ J → ∀ i l, D 0 (D 0 fun z => G.s z i l) e = lap (fun z => G.s z i l) e := by
  intro e₀ h₀ i₀ l₀
  have Qu := quiet E oJ oc A
  have k0 := (kpi_pos c).ne'
  set κ := kpi c with hκ
  have no : ∀ e : Event, place e ∉ (∅ : Set Space) := fun _ => notMem_empty _
  have near : ∀ {F F' : Event → ℝ}, (∀ e, e 0 ∈ J → F e = F' e) → ∀ e, e 0 ∈ J → ∀ c, D c F e = D c F' e := fun h e he c =>
    D_near (show ∀ᶠ z in 𝓝 e, _ by filter_upwards [(isOpen_time oJ).mem_nhds he] with z hz; exact h z hz) c
  have zero : ∀ {F : Event → ℝ}, (∀ e, e 0 ∈ J → F e = 0) → ∀ e, e 0 ∈ J → ∀ c, D c F e = 0 := fun {F} h e he c => (near (F' := fun _ => 0) h e he c).trans (HasD.const 0).v
  have gs : ∀ i l e, e 0 ∈ J → ContDiffAt ℝ ∞ (fun z => G.s z i l) e := fun i l e he => (A.fair.s.ij oJ i l).1 e he (no e)
  have g1 : ∀ c i l e, e 0 ∈ J → ContDiffAt ℝ ∞ (D c fun z => G.s z i l) e := fun c i l e he => LCC10.D_cd' (gs i l e he) c (by simp)
  have g2 : ∀ d c i l e, e 0 ∈ J → ContDiffAt ℝ ∞ (D d (D c fun z => G.s z i l)) e := fun d c i l e he => LCC10.D_cd' (g1 c i l e he) d (by simp)
  set r : Fin 3 → Fin 3 → Event → ℝ := fun i l e => D 0 (D 0 fun z => G.s z i l) e - lap (fun z => G.s z i l) e with hr
  have gr : ∀ i l e, e 0 ∈ J → ContDiffAt ℝ ∞ (r i l) e := fun i l e he => (g2 0 0 i l e he).sub (ContDiffAt.sum fun m _ => g2 m.succ m.succ i l e he)
  have r_sym : ∀ i l e, e 0 ∈ J → r i l e = r l i e := fun i l e he => by
    have s := A.fair.sym
    have a : ∀ c d, D d (D c fun z => G.s z i l) e = D d (D c fun z => G.s z l i) e := fun c d => near (near (fun z hz => s z hz i l) · · c) e he d
    simp only [hr, a, LCC9.lap]
  have r_tr : ∀ e, e 0 ∈ J → ∑ i, r i i e = 0 := fun e he => by
    have a : ∀ c, ∑ i, D c (D c fun z => G.s z i i) e = 0 := fun c => by
      rw [← (HasD.sum Finset.univ fun i : Fin 3 => HasD.of (c := c) (g1 c i i e he)).v]
      refine zero (fun z hz => ?_) e he c
      rw [← (HasD.sum Finset.univ fun i : Fin 3 => HasD.of (c := c) (gs i i z hz)).v]
      exact zero (fun z hz => A.fair.even z hz) z hz c
    have b : ∑ i, lap (fun z => G.s z i i) e = 0 := by unfold LCC9.lap; rw [Finset.sum_comm]; exact Finset.sum_eq_zero fun m _ => a m.succ
    simp only [hr, Finset.sum_sub_distrib]; rw [a, b, sub_zero]
  -- the change
  obtain ⟨χ, sub, cC, cχ, rng, one⟩ := exists_contDiff_tsupport_subset (n := (⊤ : ℕ∞)) ((isOpen_time oJ).mem_nhds h₀)
  set C := tsupport χ with hC
  have χ0 : ∀ e, 0 ≤ χ e := fun e => (rng ⟨e, rfl⟩).1
  have χz : ∀ e, e ∉ C → χ e = 0 := fun e he => image_eq_zero_of_notMem_tsupport he
  set Y : Fin 3 → Fin 3 → Event → ℝ := fun i l e => r i l e * χ e with hY
  have cY : ∀ i l, ContDiff ℝ ∞ (Y i l) := fun i l => glue cχ sub (gr i l)
  have sY : ∀ i l, tsupport (Y i l) ⊆ {e : Event | e 0 ∈ J} := fun i l => (tsupport_mul_subset_right (f := r i l) (g := χ)).trans sub
  have Yz : ∀ i l e, e ∉ C → Y i l e = 0 := fun i l e he => by simp only [hY]; rw [χz e he, mul_zero]
  have inJ : ∀ e, e 0 ∉ J → χ e = 0 := fun e he => χz e fun h => he (sub h)
  set X : Rip 0 := Ps fun e i l => Y i l e with hX
  have fX : Fair ∅ J X := fPs oJ (Soft.sm oJ (contDiff_pi.2 fun i => contDiff_pi.2 fun l => cY i l)) (fun (e : Event) i l => by
      by_cases h : e 0 ∈ J
      · simp only [hY]; rw [r_sym i l e h]
      · simp only [hY]; rw [inJ e h, mul_zero, mul_zero]) fun (e : Event) => by
      by_cases h : e 0 ∈ J
      · simp only [hY]; rw [← Finset.sum_mul, r_tr e h, zero_mul]
      · simp only [hY]; simp only [inJ e h, mul_zero, Finset.sum_const_zero]
  have z : ∀ e, e ∉ C → X.a e = 0 ∧ X.d e = 0 ∧ X.s e = 0 ∧ X.b e = 0 ∧ X.l e = 0 ∧ X.u e = 0 ∧ X.p e = 0 ∧ ∀ j, X.x j e = 0 := fun e he => ⟨rfl, rfl, funext fun i => funext fun l => Yz i l e he, rfl, rfl, rfl, rfl, fun _ => rfl⟩
  have L := (A.law X ⟨fX, C, cC, sub, z⟩).2
  -- the arrows
  set V0 : Event → ℝ := fun e => (2 * κ)⁻¹ * ∑ i, ∑ l, D 0 (fun z => G.s z i l) e * Y i l e with hV0
  set V : Fin 3 → Event → ℝ := fun i e => κ⁻¹ * (-(1 / 2) * (∑ m : Fin 3, ∑ l : Fin 3, D i.succ (fun z => G.s z m l) e * Y m l e) + ∑ m : Fin 3, ∑ l : Fin 3, D m.succ (fun z => G.s z i l) e * Y m l e) with hV
  have g : ∀ c i l m n, ContDiff ℝ ∞ fun e => D c (fun z => G.s z i l) e * Y m n e := fun c i l m n => glue (cY m n) (sY m n) (g1 c i l)
  have c0 : ContDiff ℝ ∞ V0 := contDiff_const.mul (ContDiff.sum fun i _ => ContDiff.sum fun l _ => g 0 i l i l)
  have cV : ∀ i, ContDiff ℝ ∞ (V i) := fun i => contDiff_const.mul ((contDiff_const.mul (ContDiff.sum fun m _ => ContDiff.sum fun l _ => g _ m l m l)).add (ContDiff.sum fun m _ => ContDiff.sum fun l _ => g _ i l m l))
  have s0 : ∀ e ∉ C, V0 e = 0 := fun e he => by simp only [hV0, Yz _ _ e he, mul_zero, Finset.sum_const_zero]
  have sV : ∀ i, ∀ e ∉ C, V i e = 0 := fun i e he => by simp only [hV, Yz _ _ e he, mul_zero, Finset.sum_const_zero, add_zero]
  have I0 := slope_none c0 (.intro cC s0) 0
  have I := fun i : Fin 3 => slope_none (cV i) (.intro cC (sV i)) i.succ
  set R : Event → ℝ := fun e => (∑ i, ∑ l, r i l e * r i l e) * χ e with hR
  have cR : ContDiff ℝ ∞ R := glue cχ sub fun e he => ContDiffAt.sum fun i _ => ContDiffAt.sum fun l _ => (gr i l e he).mul (gr i l e he)
  have iR : Integrable R := cR.continuous.integrable_of_hasCompactSupport (.intro cC fun e he => by simp only [hR]; rw [χz e he, mul_zero])
  have key : ∀ e, two c K (empty mu) G X e = D 0 V0 e + ∑ i : Fin 3, D i.succ (V i) e - (2 * κ)⁻¹ * R e := by
    intro e
    by_cases hC' : e ∈ C
    swap
    · have ev : ∀ᶠ z in 𝓝 e, z ∉ C := cC.isClosed.isOpen_compl.mem_nhds hC'
      have q : ∀ {F : Event → ℝ}, (∀ e ∉ C, F e = 0) → ∀ c, D c F e = 0 := fun h c => by rw [D_near (F := fun _ => 0) (ev.mono h) c]; exact (HasD.const 0).v
      rw [two_off cC z hC', q s0, Finset.sum_eq_zero fun i _ => q (sV i) _]; simp only [hR]; rw [χz e hC']; ring
    have he : e 0 ∈ J := sub hC'
    have H : ∀ {F : Event → ℝ} (c : Fin 4), ContDiffAt ℝ ∞ F e → HasD c F (D c F e) e := fun c h => HasD.of h
    have a0 := fun e he => (Qu e he).1; have d0 := fun e he => (Qu e he).2.1; have b0 := fun e he => (Qu e he).2.2.1; have u0 := (Qu e he).2.2.2.2
    have P := flat_pol (c := c) (mu := mu) (K := K) (x := place e) (fun g => g.elim0) (jt G e) (jt X e) (a0 e he) (d0 e he) (fun i => zero a0 e he _) (fun i => zero d0 e he _) (fun i => congrArg (fun v : Space => v i) u0) (fun m => A.across e he (no e) m)
    have t1 : ∀ i l, jtw (jt G e) i l = D 0 (fun z => G.s z i l) e := fun i l => by
      have : ∀ i l, Jdb (jt G e) i l = 0 := fun i l => zero (F := fun z => G.b z l) (fun e he => by rw [b0 e he]; rfl) e he _
      unfold jtw; simp only [this, Finset.sum_const_zero, one0, mul_zero, sub_zero, add_zero]; rfl
    have t2 : ∀ i l, jtw (jt X e) i l = D 0 (Y i l) e := fun i l => by
      have b : ∀ i l, Jdb (jt X e) i l = 0 := fun i l => by rw [hX, jt_s]; rfl
      unfold jtw; simp only [b, Finset.sum_const_zero, one0, mul_zero, sub_zero, add_zero]; rfl
    have t3 : ∀ i, Jdu (jt X e) i = 0 := fun i => by rw [hX, jt_s]; rfl
    have t4 : ∀ m i l, Jds (jt X e) m i l = D m.succ (Y i l) e := fun _ _ _ => rfl
    have t5 : ∀ m i l, Jds (jt G e) m i l = D m.succ (fun z => G.s z i l) e := fun _ _ _ => rfl
    unfold two; rw [A.grow e he (no e), P, ← hκ]
    simp only [t1, t2, t3, t4, t5, Finset.univ_eq_empty (α := Fin 0), Finset.sum_empty, mul_zero, zero_mul, zero_div, Finset.sum_const_zero, add_zero, sub_zero]
    have r1 : HasD 0 (fun e => ∑ i, ∑ l, D 0 (fun z => G.s z i l) e * Y i l e) (∑ i, ∑ l, D 0 (fun z => G.s z i l) e * D 0 (Y i l) e + ∑ i, ∑ l, D 0 (D 0 fun z => G.s z i l) e * Y i l e) e := by
      have := HasD.sum Finset.univ fun i : Fin 3 => HasD.sum Finset.univ fun l : Fin 3 => hmul (H 0 (g1 0 i l e he)) (H 0 (cY i l).contDiffAt)
      simpa only [Finset.sum_add_distrib] using this
    have a1 : ∀ i : Fin 3, HasD i.succ (fun e => ∑ m : Fin 3, ∑ l : Fin 3, D i.succ (fun z => G.s z m l) e * Y m l e) (∑ m : Fin 3, ∑ l : Fin 3, D i.succ (fun z => G.s z m l) e * D i.succ (Y m l) e + ∑ m : Fin 3, ∑ l : Fin 3, D i.succ (D i.succ fun z => G.s z m l) e * Y m l e) e := fun i => by
      have := HasD.sum Finset.univ fun m : Fin 3 => HasD.sum Finset.univ fun l : Fin 3 => hmul (H i.succ (g1 i.succ m l e he)) (H i.succ (cY m l).contDiffAt)
      simpa only [Finset.sum_add_distrib] using this
    have a2 : ∀ i : Fin 3, HasD i.succ (fun e => ∑ m : Fin 3, ∑ l : Fin 3, D m.succ (fun z => G.s z i l) e * Y m l e) (∑ m : Fin 3, ∑ l : Fin 3, D m.succ (fun z => G.s z i l) e * D i.succ (Y m l) e + ∑ m : Fin 3, ∑ l : Fin 3, D i.succ (D m.succ fun z => G.s z i l) e * Y m l e) e := fun i => by
      have := HasD.sum Finset.univ fun m : Fin 3 => HasD.sum Finset.univ fun l : Fin 3 => hmul (H i.succ (g1 m.succ i l e he)) (H i.succ (cY m l).contDiffAt)
      simpa only [Finset.sum_add_distrib] using this
    have h3 : ∑ i : Fin 3, ∑ m : Fin 3, ∑ l : Fin 3, D i.succ (D i.succ fun z => G.s z m l) e * Y m l e = ∑ i, ∑ l, lap (fun z => G.s z i l) e * Y i l e := by
      rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun m _ => ?_
      rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun l _ => ?_
      rw [← Finset.sum_mul]; rfl
    have h4 : ∑ i : Fin 3, ∑ m : Fin 3, ∑ l : Fin 3, D i.succ (D m.succ fun z => G.s z i l) e * Y m l e = 0 := by
      rw [Finset.sum_comm]; refine Finset.sum_eq_zero fun m _ => ?_
      rw [Finset.sum_comm]; refine Finset.sum_eq_zero fun l _ => ?_
      rw [← Finset.sum_mul]
      have a : D m.succ (fun z => ∑ i : Fin 3, D i.succ (fun z => G.s z i l) z) e = 0 := zero (fun z hz => A.across z hz (no z) l) e he _
      rw [(HasD.sum Finset.univ fun i : Fin 3 => H m.succ (g1 i.succ i l e he)).v] at a
      rw [Finset.sum_congr rfl fun i _ => D_comm (gs i l e he) i.succ m.succ, a, zero_mul]
    have h5 : R e = ∑ i, ∑ l, D 0 (D 0 fun z => G.s z i l) e * Y i l e - ∑ i, ∑ l, lap (fun z => G.s z i l) e * Y i l e := by
      simp only [hR, hY, Finset.sum_mul, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by simp only [hr]; ring
    have h10 : ∑ m : Fin 3, ∑ i : Fin 3, ∑ l : Fin 3, D m.succ (fun z => G.s z i l) e * D i.succ (Y m l) e = ∑ i : Fin 3, ∑ m : Fin 3, ∑ l : Fin 3, D m.succ (fun z => G.s z i l) e * D i.succ (Y m l) e := Finset.sum_comm
    change _ = D 0 (fun e => _ * _) e + ∑ i : Fin 3, D i.succ (fun e => _ * _) e - _
    rw [(r1.cmul (2 * κ)⁻¹).v, Finset.sum_congr rfl fun i _ => ((((a1 i).cmul (-(1 / 2))).add (a2 i)).cmul κ⁻¹).v, four, h3, h4, h5, h10]
    field_simp; ring
  rw [integral_congr_ae (.of_forall key)] at L
  have L' : (∫ e, D 0 V0 e) + ∫ e, (∑ i : Fin 3, D i.succ (V i) e) - (2 * κ)⁻¹ * R e = 0 := by
    have iS : Integrable fun e => (∑ i : Fin 3, D i.succ (V i) e) - (2 * κ)⁻¹ * R e := (integrable_finsetSum _ fun i _ => (I i).1).sub (iR.const_mul _)
    refine (integral_add (f := D 0 V0) (g := fun e => (∑ i : Fin 3, D i.succ (V i) e) - (2 * κ)⁻¹ * R e) I0.1 iS).symm.trans (Eq.trans (integral_congr_ae (.of_forall fun e => ?_)) L)
    change _ + (_ - _) = _; ring
  rw [I0.2, zero_add, integral_sub (integrable_finsetSum _ fun i _ => (I i).1) (iR.const_mul _), integral_finsetSum _ fun i _ => (I i).1, Finset.sum_eq_zero fun i _ => (I i).2, zero_sub, integral_const_mul, neg_eq_zero] at L'
  have R0 := (mul_eq_zero.1 L').resolve_left (by positivity)
  have pos : ∀ e, 0 ≤ R e := fun e => mul_nonneg (ss00 _) (χ0 e)
  have ae := (integral_eq_zero_iff_of_nonneg pos iR).1 R0
  have fin := congrFun ((cR.continuous.ae_eq_iff_eq volume continuous_const).1 ae) e₀
  change (∑ i, ∑ l, r i l e₀ * r i l e₀) * χ e₀ = 0 at fin
  rw [one, mul_one] at fin
  have a := (Finset.sum_eq_zero_iff_of_nonneg fun i _ => Finset.sum_nonneg fun l _ => mul_self_nonneg (r i l e₀)).1 fin i₀ (Finset.mem_univ _)
  have b := mul_self_eq_zero.1 ((Finset.sum_eq_zero_iff_of_nonneg fun l _ => mul_self_nonneg (r i₀ l e₀)).1 a l₀ (Finset.mem_univ _))
  exact sub_eq_zero.1 b
end
/-- the first half of S6 -/
theorem s6a (w : Law) (K : Fin 0 → Kind) (mu : ℝ) (hL : w.Lam = 0) (hD : (w.par mu).D0 < 1) (J : Set ℝ) (G : Rip 0) (oJ : IsOpen J) (oc : J.OrdConnected) (A : Around w K (empty mu) ∅ J G) (e : Event) (he : e 0 ∈ J) :
    G.a e = 0 ∧ G.d e = 0 ∧ G.b e = 0 ∧ spread G.l e = 0 ∧ grad G.u e = 0 ∧ ∀ i j, D 0 (D 0 fun z => G.s z i j) e = lap (fun z => G.s z i j) e := by
  have E : Env (w.par mu) K (empty mu) ∅ := env_empty (home_empty hD (fun j => j.elim0) (fun j => j.elim0) (R := 0) fun j => j.elim0)
  have M := A.mo hL E oJ oc
  obtain ⟨a, d, b, l, u⟩ := quiet E oJ oc M e he
  exact ⟨a, d, b, l, u, waves E oJ oc M e he⟩
end LCC14
