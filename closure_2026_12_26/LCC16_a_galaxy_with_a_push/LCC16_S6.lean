import LCC16_Statement
import LCC14_Wave
/-! S6: around a cloud at rest in flat space LCC14's condition ties the clock's ripple to the cloud's density. The proof tests the condition with one change: the places told otherwise. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC16
open LCC1 LCC2 LCC3 LCC14
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {c : Par} {K : Fin k → Kind} {J : Set ℝ} {G : Rip k} {mu : ℝ} {x : Space} {e : Event} {φ : Event → ℝ}

/-- the two-sided form in flat space against a change that moves the places only -/
theorem flat_pol' (hm : ∀ g, (K g).m x = 0) (j y : Jt k) (hj : ∀ m, dv j m = 0) (t0 : ∀ i l, jtw y i l = 0) (g0 : ∀ g i, jga y g i = 0) (p0 : ∀ i, Jp y i = 0) (u0 : ∀ i, Jdu y i = 0) (ad : Ja y = Jd y) (dad : ∀ i, Jda y i = Jdd y i) :
    pol (QQ c K (empty mu) x) j y = (kpi c)⁻¹ * (8 * (∑ i, (Jdd j i + Jda j i) * Jdd y i) + (-(1 / 2) * (∑ m, ∑ i, ∑ l, Jds j m i l * Jds y m i l) + ∑ m, ∑ i, ∑ l, Jds j m i l * Jds y i m l) - ∑ m, (Jdd j m + Jda j m) * dv y m)
      - (∑ g, (K g).M x * ((∑ i, Jx y g i * (Jda j i - Jdd j i)) - Jd y * (Ja j - Jd j))) := by
  have k0 := (kpi_pos c).ne'
  have n1 : (empty mu).n x = 1 := rfl
  have f1 : (empty mu).f x = 1 := rfl
  rw [pol_parts]
  have p1 : pol (q1 c (empty mu) x) j y = 0 := by
    have : ∀ i l, jtw (j + y) i l = jtw j i l := fun i l => by rw [(ltw i l).map_add, t0, add_zero]
    unfold pol q1; simp only [this, t0]; simp
  have p2 : pol (q2 K (empty mu) x) j y = 0 := by
    have : ∀ g i, jga (j + y) g i = jga j g i := fun g i => by rw [(lga g i).map_add, g0, add_zero]
    unfold pol q2; simp only [this, g0]; simp
  have p3 : pol (q3 c) j y = (kpi c)⁻¹ * (8 * (∑ i, (Jdd j i + Jda j i) * Jdd y i)) := by
    unfold pol q3; simp only [aJdd, aJda, dad, Fin.sum_univ_three]; field_simp; ring
  have p4 : pol (q4 c (empty mu) x) j y = 0 := by unfold pol q4; simp only [e_n, e_f, mul_zero, zero_mul, add_zero, Finset.sum_const_zero, sub_zero]
  have p5 : pol (q5 c (empty mu) x) j y = 0 := by unfold pol q5; simp only [e_n, mul_zero, zero_mul, Finset.sum_const_zero, sub_zero]
  have p6 : pol (q6 c (empty mu) x) j y = (kpi c)⁻¹ * (-(1 / 2) * (∑ m, ∑ i, ∑ l, Jds j m i l * Jds y m i l) + ∑ m, ∑ i, ∑ l, Jds j m i l * Jds y i m l) := by
    have sw : ∑ m, ∑ i, ∑ l, Jds y m i l * Jds j i m l = ∑ m, ∑ i, ∑ l, Jds j m i l * Jds y i m l := by rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun l _ => mul_comm _ _
    have : ∑ m, ∑ i, ∑ l, (-(1 / 4) * (Jds (j + y) m i l * Jds (j + y) m i l) + 1 / 2 * (Jds (j + y) m i l * Jds (j + y) i m l))
        = ∑ m, ∑ i, ∑ l, (-(1 / 4) * (Jds j m i l * Jds j m i l) + 1 / 2 * (Jds j m i l * Jds j i m l)) + ∑ m, ∑ i, ∑ l, (-(1 / 4) * (Jds y m i l * Jds y m i l) + 1 / 2 * (Jds y m i l * Jds y i m l))
          + (-(1 / 2) * (∑ m, ∑ i, ∑ l, Jds j m i l * Jds y m i l) + 1 / 2 * (∑ m, ∑ i, ∑ l, Jds j m i l * Jds y i m l) + 1 / 2 * ∑ m, ∑ i, ∑ l, Jds y m i l * Jds j i m l) := by
      simp only [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by simp only [aJds]; ring
    unfold pol q6; rw [this, sw, n1, f1]; ring
  have p7 : pol (q7 c (empty mu) x) j y = (kpi c)⁻¹ * ∑ m, (Jdd j m + Jda j m) * dv y m := by
    have : ∀ m, dv (j + y) m = dv y m := fun m => by rw [(ldv m).map_add, hj, zero_add]
    unfold pol q7; simp only [this, hj, e_n, e_f, aJdd, aJda, n1, f1, zero_mul, mul_zero, add_zero, zero_add, one_mul, Finset.sum_const_zero, sub_zero, Fin.sum_univ_three]; ring
  have p8 : pol (q8 c (empty mu) x) j y = 0 := by unfold pol q8; simp only [e_n, e_f, mul_zero, zero_mul, add_zero, Finset.sum_const_zero, sub_zero]
  have p9 : pol q9 j y = 0 := by unfold pol q9; simp only [aJp, aJdu, p0, u0, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p10 : pol (q10 c (empty mu) x) j y = 0 := by unfold pol q10; simp only [e_load, e_W, e_rise, c.slope_zero, mul_zero, zero_mul, zero_div, add_zero, sub_zero]
  have p11 : pol (q11 K (empty mu) x) j y = ∑ g, (K g).M x * ((∑ i, Jx y g i * (Jda j i - Jdd j i)) - Jd y * (Ja j - Jd j)) := by
    have t0 : ∀ v, twice (fun x => (empty mu).n x / (empty mu).f x) x v = 0 := fun v => by unfold twice empty; simp
    have b : ∀ y : Jt k, bt (empty mu) x y = Ja y - Jd y := fun y => by unfold bt; rw [n1, f1]; ring
    have db : ∀ (y : Jt k) i, dbt (empty mu) x y i = Jda y i - Jdd y i := fun y i => by unfold dbt; rw [n1, f1, e_n, e_f]; ring
    unfold pol q11; rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun g _ => ?_
    simp only [hm, t0, b, db, aJa, aJd, aJda, aJdd, aJx, dad, ad, zero_mul, zero_div, zero_add, add_zero, f1, inv_one, one_mul, Fin.sum_univ_three, PiLp.add_apply]; ring
  rw [p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11]; ring

/-- one if i is l, else nothing -/
def dl (i l : Fin 3) : ℝ := if i = l then 1 else 0
/-- THE PLACES TOLD OTHERWISE: moved by φ along the direction p -/
noncomputable def moved (k : ℕ) (p : Fin 3) (φ : Event → ℝ) : Rip k where
  a e := 1 / 6 * D p.succ φ e
  d e := 1 / 6 * D p.succ φ e
  s e i l := dl l p * D i.succ φ e + dl i p * D l.succ φ e + -(2 / 3) * dl i l * D p.succ φ e
  b e := WithLp.toLp 2 fun i => dl i p * D 0 φ e
  l _ := 0
  u _ := 0
  p _ := 0
  x _ e := WithLp.toLp 2 fun i => -dl i p * φ e
section
variable (cφ : ContDiff ℝ ∞ φ) (p : Fin 3)
include cφ
lemma moved_fair (oJ : IsOpen J) : Fair ∅ J (moved k p φ) := by
  have d := fun c => D_cd cφ c
  refine ⟨(Soft.sm oJ (contDiff_const.mul (d _))).kink oJ, (Soft.sm oJ (contDiff_const.mul (d _))).kink oJ, Soft.sm oJ ?_, Soft.sm oJ (sm_vec fun i => contDiff_const.mul (d 0)), Soft.sm oJ contDiff_const, (Soft.sm oJ contDiff_const).kink oJ, jsm oJ contDiff_const, fun j => jsm oJ (sm_vec fun i => contDiff_const.mul cφ), fun j => jsm oJ (sm_vec fun i => D_cd (contDiff_const.mul cφ) 0), fun e _ i l => ?_, fun e _ => ?_⟩
  · exact contDiff_pi.2 fun i => contDiff_pi.2 fun l => ((contDiff_const.mul (d _)).add (contDiff_const.mul (d _))).add (contDiff_const.mul (d _))
  · have : dl i l = dl l i := by unfold dl; simp only [eq_comm]
    simp only [moved, this]; ring
  · simp only [moved, Fin.sum_univ_three]; fin_cases p <;> simp [dl] <;> ring
lemma moved_bump (oJ : IsOpen J) (kφ : HasCompactSupport φ) (sφ : tsupport φ ⊆ {e | e 0 ∈ J}) : Bump ∅ J (moved k p φ) := by
  refine ⟨moved_fair cφ p oJ, tsupport φ, kφ, sφ, fun e he => ?_⟩
  have z : φ e = 0 := image_eq_zero_of_notMem_tsupport he
  have dz : ∀ c, D c φ e = 0 := fun c => by
    have : fderiv ℝ φ e = 0 := image_eq_zero_of_notMem_tsupport fun h => he (tsupport_fderiv_subset ℝ h)
    unfold LCC2.D; rw [this]; rfl
  simp only [moved, z, dz, mul_zero, add_zero]
  exact ⟨trivial, trivial, rfl, by ext i; simp, trivial, trivial, trivial, fun _ => by ext i; simp⟩
end
/-- a function that is smooth at the times J times a smooth one that ends in J -/
lemma on_mul {U : Set Event} {F g : Event → ℝ} (h : ∀ e ∈ U, ContDiffAt ℝ ∞ F e) (cg : ContDiff ℝ ∞ g) (sg : tsupport g ⊆ U) : ContDiff ℝ ∞ fun e => F e * g e := contDiff_iff_contDiffAt.2 fun e => by
  by_cases he : e ∈ U
  · exact (h e he).mul cg.contDiffAt
  · have o : g =ᶠ[𝓝 e] 0 := notMem_tsupport_iff_eventuallyEq.1 fun k => he (sg k)
    exact (contDiffAt_const (c := (0 : ℝ))).congr_of_eventuallyEq (o.mono fun z hz => by simp [hz])

/-- the slopes put together, at one event -/
lemma alg (p : Fin 3) {q : ℝ} (a1 b1 f1 M1 : Fin 3 → ℝ) (a2 f2 s2 : Fin 3 → Fin 3 → ℝ) (s1 : Fin 3 → Fin 3 → Fin 3 → ℝ) (M B φ : ℝ)
    (ya : ∀ i l, a2 i l = a2 l i) (yf : ∀ i l, f2 i l = f2 l i) (ys : ∀ m i l, s1 m i l = s1 m l i) (tr : ∀ m, ∑ i, s1 m i i = 0) (dv0 : ∀ l, ∑ m, s1 m m l = 0) (d2 : ∀ l, ∑ i, s2 i l = 0) :
    q * (8 * (∑ i, a1 i * (1 / 6 * f2 i p)) + (-(1 / 2) * (∑ m, ∑ i, ∑ l, s1 m i l * (dl l p * f2 m i + dl i p * f2 m l + -(2 / 3) * dl i l * f2 m p)) + ∑ m, ∑ i, ∑ l, s1 m i l * (dl l p * f2 i m + dl m p * f2 i l + -(2 / 3) * dl m l * f2 i p))
        - ∑ m, a1 m * ∑ i, (dl m p * f2 i i + dl i p * f2 i m + -(2 / 3) * dl i m * f2 i p)) - M * ((∑ i, (-dl i p * φ) * b1 i) - 1 / 6 * f1 p * B)
      = (∑ i, (q * ((dl i p * ∑ m, (a1 m * f2 i m + a2 i m * f1 m)) - (a1 p * f2 i i + a2 i p * f1 i) + ∑ l, (s1 p i l * f2 i l + s2 i l * f1 l)) + dl i p * (1 / 6 * (M * B) * f1 i + 1 / 6 * (M * b1 i + M1 i * B) * φ))) + 1 / 6 * (φ * (5 * M * b1 p - B * M1 p)) := by
  have ya1 := ya 1 0; have ya2 := ya 2 0; have ya3 := ya 2 1; have yf1 := yf 1 0; have yf2 := yf 2 0; have yf3 := yf 2 1
  have ys1 := fun m => ys m 1 0; have ys2 := fun m => ys m 2 0; have ys3 := fun m => ys m 2 1
  have t0 := tr 0; have t1 := tr 1; have t2 := tr 2; have v0 := dv0 0; have v1 := dv0 1; have v2 := dv0 2; have w0 := d2 0; have w1 := d2 1; have w2 := d2 2
  simp only [Fin.sum_univ_three] at t0 t1 t2 v0 v1 v2 w0 w1 w2
  simp only [ya1, ya2, ya3, yf1, yf2, yf3, ys1, ys2, ys3] at t0 t1 t2 v0 v1 v2 w0 w1 w2 ⊢
  fin_cases p
  · simp [Fin.sum_univ_three, dl]
    simp only [ya1, ya2, ya3, yf1, yf2, yf3, ys1, ys2, ys3]
    linear_combination q * (1 / 3 * (f2 0 0 * t0 + f2 0 1 * t1 + f2 0 2 * t2) - 2 / 3 * (f2 0 0 * v0 + f2 0 1 * v1 + f2 0 2 * v2) - (f1 0 * w0 + f1 1 * w1 + f1 2 * w2))
  · simp [Fin.sum_univ_three, dl]
    simp only [ya1, ya2, ya3, yf1, yf2, yf3, ys1, ys2, ys3]
    linear_combination q * (1 / 3 * (f2 0 1 * t0 + f2 1 1 * t1 + f2 1 2 * t2) - 2 / 3 * (f2 0 1 * v0 + f2 1 1 * v1 + f2 1 2 * v2) - (f1 0 * w0 + f1 1 * w1 + f1 2 * w2))
  · simp [Fin.sum_univ_three, dl]
    simp only [ya1, ya2, ya3, yf1, yf2, yf3, ys1, ys2, ys3]
    linear_combination q * (1 / 3 * (f2 0 2 * t0 + f2 1 2 * t1 + f2 2 2 * t2) - 2 / 3 * (f2 0 2 * v0 + f2 1 2 * v1 + f2 2 2 * v2) - (f1 0 * w0 + f1 1 * w1 + f1 2 * w2))

theorem s6 : S6 := by
  intro k w K mu J G hL hS hm oJ A e₀ he₀ p
  set κ := kpi (w.par mu) with hκ
  set U : Set Event := {e | e 0 ∈ J} with hU
  have oU : IsOpen U := isOpen_time oJ
  have ga : ∀ e ∈ U, ContDiffAt ℝ ∞ G.a e := fun e he => A.fair.a.1 e he (notMem_empty _)
  have gd : ∀ e ∈ U, ContDiffAt ℝ ∞ G.d e := fun e he => A.fair.d.1 e he (notMem_empty _)
  have gs : ∀ i l, ∀ e ∈ U, ContDiffAt ℝ ∞ (fun z => G.s z i l) e := fun i l e he => (A.fair.s.ij oJ i l).1 e he (notMem_empty _)
  set Mt : Event → ℝ := fun e => ∑ j, (K j).M (place e) with hMt
  have cM : ContDiff ℝ ∞ Mt := ContDiff.sum fun j _ => contDiff_iff_contDiffAt.2 fun e => (hS.M j).1 e trivial (notMem_empty _)
  set B : Event → ℝ := fun e => G.a e - G.d e with hB
  set Aa : Event → ℝ := fun e => G.d e + G.a e with hAa
  have gB : ∀ e ∈ U, ContDiffAt ℝ ∞ B e := fun e he => (ga e he).sub (gd e he)
  have gA : ∀ e ∈ U, ContDiffAt ℝ ∞ Aa e := fun e he => (gd e he).add (ga e he)
  have bB : beat (empty mu) G = B := funext fun e => by unfold beat; change G.a e / 1 - 1 * G.d e / 1 ^ 2 = _; ring
  have dU : ∀ {F : Event → ℝ} (c : Fin 4), (∀ e ∈ U, ContDiffAt ℝ ∞ F e) → ∀ e ∈ U, ContDiffAt ℝ ∞ (D c F) e := fun c h e he => LCC10.D_cd' (h e he) c (by simp)
  set W : Event → ℝ := fun e => 5 * Mt e * D p.succ B e - B e * D p.succ Mt e with hW
  have gW : ∀ e ∈ U, ContDiffAt ℝ ∞ W e := fun e he => ((contDiffAt_const.mul cM.contDiffAt).mul (dU _ gB e he)).sub ((gB e he).mul (D_cd cM _).contDiffAt)
  suffices main : ∀ e ∈ U, W e = 0 by
    have := main e₀ he₀; rw [bB]; simp only [hW] at this; linarith
  have weak : ∀ φ : Event → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → tsupport φ ⊆ U → ∫ e, φ e • W e = 0 := fun φ cφ kφ sφ => by
    have z := (first hL hS oJ A.fair A.allowed (moved_bump (k := k) cφ p oJ kφ sφ)).2
    have dφ := fun c => D_cd cφ c
    have sd : ∀ c, tsupport (D c φ) ⊆ U := fun c => (closure_minimal (fun e he => by
      by_contra h
      have : fderiv ℝ φ e = 0 := image_eq_zero_of_notMem_tsupport fun k => h (tsupport_fderiv_subset ℝ k)
      exact he (by unfold LCC2.D; rw [this]; rfl)) (isClosed_tsupport φ)).trans sφ
    have off : ∀ e ∉ tsupport φ, φ e = 0 ∧ ∀ c, D c φ e = 0 := fun e he => ⟨image_eq_zero_of_notMem_tsupport he, fun c => by
      have : fderiv ℝ φ e = 0 := image_eq_zero_of_notMem_tsupport fun k => he (tsupport_fderiv_subset ℝ k)
      unfold LCC2.D; rw [this]; rfl⟩
    -- three arrows
    set V : Fin 3 → Event → ℝ := fun i e => κ⁻¹ * ((dl i p * ∑ m : Fin 3, D m.succ Aa e * D m.succ φ e) - D p.succ Aa e * D i.succ φ e + ∑ l : Fin 3, D p.succ (fun z => G.s z i l) e * D l.succ φ e) + dl i p * (1 / 6 * (Mt e * B e) * φ e) with hV
    have cV : ∀ i, ContDiff ℝ ∞ (V i) := fun i => by
      have m1 : ∀ m : Fin 3, ContDiff ℝ ∞ fun e => D m.succ Aa e * D m.succ φ e := fun m => on_mul (dU _ gA) (dφ _) (sd _)
      have m2 : ContDiff ℝ ∞ fun e => D p.succ Aa e * D i.succ φ e := on_mul (dU _ gA) (dφ _) (sd _)
      have m3 : ∀ l : Fin 3, ContDiff ℝ ∞ fun e => D p.succ (fun z => G.s z i l) e * D l.succ φ e := fun l => on_mul (dU _ (gs i l)) (dφ _) (sd _)
      have m4 : ContDiff ℝ ∞ fun e => 1 / 6 * (Mt e * B e) * φ e := on_mul (F := fun e => 1 / 6 * (Mt e * B e)) (fun e he => contDiffAt_const.mul (cM.contDiffAt.mul (gB e he))) cφ sφ
      exact (contDiff_const.mul (((contDiff_const.mul (ContDiff.sum fun m _ => m1 m)).sub m2).add (ContDiff.sum fun l _ => m3 l))).add (contDiff_const.mul m4)
    have sV : ∀ i, HasCompactSupport (V i) := fun i => HasCompactSupport.intro kφ fun e he => by
      obtain ⟨a, b⟩ := off e he; simp [hV, a, b]
    have I := fun i : Fin 3 => slope_none (cV i) (sV i) i.succ
    have key : ∀ e, two (w.par mu) K (empty mu) G (moved k p φ) e = ∑ i : Fin 3, D i.succ (V i) e + 1 / 6 * (φ e * W e) := fun e => by
      by_cases he : e ∈ U
      · have ha := fun (c d : Fin 4) => HasD.of (c := c) (dU d gA e he)
        have hs := fun (c d : Fin 4) i l => HasD.of (c := c) (dU d (gs i l) e he)
        have hf := fun (c d : Fin 4) => ofC (dφ d) c e
        have h1 := fun c => ofC cφ c e
        have hB' := fun c => HasD.of (c := c) (gB e he); have hM' := fun c => ofC cM c e
        have xs : ∀ c i l, D c (fun z => (moved k p φ).s z i l) e = dl l p * D c (D i.succ φ) e + dl i p * D c (D l.succ φ) e + -(2 / 3) * dl i l * D c (D p.succ φ) e := fun c i l => ((((hf c i.succ).cmul _).add ((hf c l.succ).cmul _)).add ((hf c p.succ).cmul _)).v
        have xb : ∀ c i, D c (fun z => (moved k p φ).b z i) e = dl i p * D c (D 0 φ) e := fun c i => ((hf c 0).cmul _).v
        have xa : ∀ c, D c (moved k p φ).a e = 1 / 6 * D c (D p.succ φ) e := fun c => ((hf c p.succ).cmul _).v
        have xd : ∀ c, D c (moved k p φ).d e = 1 / 6 * D c (D p.succ φ) e := fun c => ((hf c p.succ).cmul _).v
        have xx : ∀ c g i, D c (fun z => (moved k p φ).x g z i) e = -dl i p * D c φ e := fun c g i => ((h1 c).cmul _).v
        have sy : ∀ c d, D c (D d φ) e = D d (D c φ) e := fun c d => D_comm cφ.contDiffAt c d
        have sb : ∑ i : Fin 3, D i.succ (fun z => (moved k p φ).b z i) e = D p.succ (D 0 φ) e := by simp only [xb]; simp [dl]
        have sw : swell (empty mu) (moved k p φ) e = 0 := by
          have l0 : spread (moved k p φ).l e = 0 := spread00 e
          have s0 : spread (moved k p φ).b e = D p.succ (D 0 φ) e := sb
          unfold swell; rw [l0, s0, xd, (e_grad (mu := mu) (place e)).1, inner_zero_right, sy 0 p.succ]; change _ / _ * (6 * (1 / 6 * _) / (1 : ℝ) - _ - 6 * 0 / (1 : ℝ) - 3 * 0 / (1 : ℝ) ^ 6) = 0; ring
        have P := flat_pol' (c := w.par mu) (mu := mu) (K := K) (x := place e) (fun g => hm g _) (jt G e) (jt (moved k p φ) e) (fun m => A.across e he m)
          (fun i l => by
            change D 0 (fun z => (moved k p φ).s z i l) e - D i.succ (fun z => (moved k p φ).b z l) e - D l.succ (fun z => (moved k p φ).b z i) e + 2 / 3 * LCC10.one i l (∑ i : Fin 3, D i.succ (fun z => (moved k p φ).b z i) e) = 0
            rw [xs, xb, xb, sb, sy 0 i.succ, sy 0 l.succ, sy 0 p.succ]; unfold LCC10.one dl; split_ifs <;> ring)
          (fun g i => by change D 0 (fun z => (moved k p φ).x g z i) e + dl i p * D 0 φ e = 0; rw [xx]; ring)
          (fun i => rfl) (fun i => D00 _) rfl (fun i => by change D i.succ (moved k p φ).a e = D i.succ (moved k p φ).d e; rw [xa, xd])
        have dA : ∀ c, D c Aa e = D c G.d e + D c G.a e := fun c => ((HasD.of (gd e he)).add (HasD.of (ga e he))).v
        have dB : ∀ c, D c B e = D c G.a e - D c G.d e := fun c => ((HasD.of (ga e he)).sub (HasD.of (gd e he))).v
        have dV : ∀ i : Fin 3, D i.succ (V i) e = κ⁻¹ * ((dl i p * ∑ m : Fin 3, (D m.succ Aa e * D i.succ (D m.succ φ) e + D i.succ (D m.succ Aa) e * D m.succ φ e)) - (D p.succ Aa e * D i.succ (D i.succ φ) e + D i.succ (D p.succ Aa) e * D i.succ φ e) + ∑ l : Fin 3, (D p.succ (fun z => G.s z i l) e * D i.succ (D l.succ φ) e + D i.succ (D p.succ fun z => G.s z i l) e * D l.succ φ e))
            + dl i p * (1 / 6 * (Mt e * B e) * D i.succ φ e + 1 / 6 * (Mt e * D i.succ B e + D i.succ Mt e * B e) * φ e) := fun i =>
          (((((HasD.sum Finset.univ fun m : Fin 3 => hmul (ha i.succ m.succ) (hf i.succ m.succ)).cmul (dl i p)).sub (hmul (ha i.succ p.succ) (hf i.succ i.succ))).add (HasD.sum Finset.univ fun l : Fin 3 => hmul (hs i.succ p.succ i l) (hf i.succ l.succ))).cmul κ⁻¹).add ((hmul ((hmul (hM' i.succ) (hB' i.succ)).cmul (1 / 6)) (h1 i.succ)).cmul (dl i p)) |>.v
        have near : ∀ᶠ z in 𝓝 e, z ∈ U := oU.mem_nhds he
        have al := alg p (q := κ⁻¹) (fun i => D i.succ Aa e) (fun i => D i.succ B e) (fun i => D i.succ φ e) (fun i => D i.succ Mt e) (fun i l => D i.succ (D l.succ Aa) e) (fun i l => D i.succ (D l.succ φ) e) (fun i l => D i.succ (D p.succ fun z => G.s z i l) e) (fun m i l => D m.succ (fun z => G.s z i l) e) (Mt e) (B e) (φ e)
          (fun i l => D_comm (gA e he) _ _) (fun i l => sy _ _)
          (fun m i l => D_near (near.mono fun z hz => A.fair.sym z hz i l) _)
          (fun m => by
            have a : D m.succ (fun z => ∑ i, G.s z i i) e = 0 := by rw [D_near (F := fun _ => 0) (near.mono fun z hz => A.fair.even z hz)]; exact D00 _
            rwa [(HasD.sum Finset.univ fun i : Fin 3 => HasD.of (c := m.succ) (gs i i e he)).v] at a)
          (fun l => A.across e he l)
          (fun l => by
            have a : D p.succ (fun z => ∑ i : Fin 3, D i.succ (fun z => G.s z i l) z) e = 0 := by rw [D_near (F := fun _ => 0) (near.mono fun z hz => A.across z hz l)]; exact D00 _
            rw [(HasD.sum Finset.univ fun i : Fin 3 => hs p.succ i.succ i l).v] at a
            rw [← a]; exact Finset.sum_congr rfl fun i _ => D_comm (gs i l e he) _ _)
        unfold two; rw [sw, P, Finset.sum_congr rfl fun i _ => dV i]
        have M0 : ∑ g, (K g).M (place e) * ((∑ i, Jx (jt (moved k p φ) e) g i * (Jda (jt G e) i - Jdd (jt G e) i)) - Jd (jt (moved k p φ) e) * (Ja (jt G e) - Jd (jt G e))) = Mt e * ((∑ i : Fin 3, (-dl i p * φ e) * D i.succ B e) - 1 / 6 * D p.succ φ e * B e) := by
          simp only [hMt, Finset.sum_mul]; refine Finset.sum_congr rfl fun g _ => ?_
          simp only [dB]; rfl
        have A0 : ∀ i, Jdd (jt G e) i + Jda (jt G e) i = D i.succ Aa e := fun i => (dA i.succ).symm
        have D1 : ∀ i, Jdd (jt (moved k p φ) e) i = 1 / 6 * D i.succ (D p.succ φ) e := fun i => xd i.succ
        have S1' : ∀ m i l, Jds (jt (moved k p φ) e) m i l = dl l p * D m.succ (D i.succ φ) e + dl i p * D m.succ (D l.succ φ) e + -(2 / 3) * dl i l * D m.succ (D p.succ φ) e := fun m i l => xs m.succ i l
        have S2' : ∀ m, dv (jt (moved k p φ) e) m = ∑ i : Fin 3, (dl m p * D i.succ (D i.succ φ) e + dl i p * D i.succ (D m.succ φ) e + -(2 / 3) * dl i m * D i.succ (D p.succ φ) e) := fun m => Finset.sum_congr rfl fun i _ => S1' i i m
        have S3' : ∀ m i l, Jds (jt G e) m i l = D m.succ (fun z => G.s z i l) e := fun _ _ _ => rfl
        rw [M0]; simp only [A0, D1, S1', S2', S3']
        rw [← hκ, al]; simp only [hW]; ring
      · have nt : e ∉ tsupport φ := fun h => he (sφ h)
        have o : ∀ᶠ z in 𝓝 e, z ∉ tsupport φ := (isClosed_tsupport φ).isOpen_compl.mem_nhds nt
        obtain ⟨_, C, cC, hC, z⟩ := moved_bump (k := k) cφ p oJ kφ sφ
        have a : ∀ i : Fin 3, D i.succ (V i) e = 0 := fun i => by
          rw [D_near (F := fun _ => 0) (o.mono fun z hz => by obtain ⟨a, b⟩ := off z hz; simp [hV, a, b])]; exact D00 _
        rw [two_off cC z fun h => he (hC h), (off e nt).1, Finset.sum_congr rfl fun i _ => a i]; simp
    have cW : Continuous fun e => φ e * W e := by
      have := (on_mul gW cφ sφ).continuous; exact this.congr fun e => mul_comm _ _
    have iW : Integrable fun e => φ e * W e := cW.integrable_of_hasCompactSupport kφ.mul_right
    have z' : ∫ e, (∑ i : Fin 3, D i.succ (V i) e + 1 / 6 * (φ e * W e)) = 0 := by rw [← z]; exact integral_congr_ae (.of_forall fun e => (key e).symm)
    rw [integral_add (integrable_finsetSum _ fun i _ => (I i).1) (iW.const_mul _), integral_finsetSum _ fun i _ => (I i).1, Finset.sum_eq_zero fun i _ => (I i).2, zero_add, integral_const_mul] at z'
    simpa using z'
  have cW : ContinuousOn W U := fun e he => (gW e he).continuousAt.continuousWithinAt
  have ae := oU.ae_eq_zero_of_integral_contDiff_smul_eq_zero (μ := volume) (cW.locallyIntegrableOn oU.measurableSet) weak
  intro e he
  exact Measure.eqOn_open_of_ae_eq (μ := volume) (f := W) (g := fun _ => 0) ((ae_restrict_iff' oU.measurableSet).2 ae) oU cW continuousOn_const he
end LCC16
