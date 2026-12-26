import LCC14_Same
/-! Empty space, or a thin cloud in it: what the action allows there. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G X : Rip k} {h : Space → ℝ} {ep lam t mu : ℝ} {x : Space} {e : Event}

/-! ### nothing bends, nothing pushes -/
lemma e_load (x : Space) : load (empty mu) x = 0 := by unfold load empty; simp
lemma e_n (x : Space) (i : Fin 3) : sl (empty mu).n x i = 0 := by unfold sl empty; simp
lemma e_f (x : Space) (i : Fin 3) : sl (empty mu).f x i = 0 := by unfold sl empty; simp
lemma e_W : c.W 0 = 0 := by unfold Par.W; simp
lemma e_rise (x : Space) : rise c (empty mu) x = 0 := by unfold rise; rw [e_load, c.slope_zero]; simp
lemma e_grad (x : Space) : gradient (empty mu).f x = 0 ∧ gradient (empty mu).n x = 0 := by
  constructor <;> exact norm_eq_zero.1 (by rw [grad_norm]; unfold empty; simp)
lemma jsm {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] (oJ : IsOpen J) {f : Event → F} (h : ContDiff ℝ ∞ f) : Jump Z J f := ((Soft.sm oJ h).kink oJ).jump oJ
theorem home_empty (hD : c.D0 < 1) (cM : ∀ j, ContDiff ℝ ∞ (K j).M) (cm : ∀ j, ContDiff ℝ ∞ (K j).m) {R : ℝ} (z : ∀ j x, R ≤ ‖x‖ → (K j).M x = 0 ∧ (K j).m x = 0) : Home c K (empty mu) ∅ where
  closed := isClosed_empty
  thin := measure_empty
  low := hD
  n0 _ := one_pos
  f0 _ := one_pos
  n := Soft.sm isOpen_univ contDiff_const
  f := Soft.sm isOpen_univ contDiff_const
  Y := Soft.sm isOpen_univ contDiff_const
  P := jsm isOpen_univ contDiff_const
  M j := jsm isOpen_univ ((cM j).comp place_cd)
  m j := jsm isOpen_univ ((cm j).comp place_cd)
  ends := ⟨R, z⟩
  door x _ := by
    have := c.ha; have := c.h0; have := c.hG; have := Real.pi_pos
    have d : 0 < door c := by unfold LCC9.door; positivity
    change load (empty mu) x ≠ _; rw [e_load]; exact d.ne
  edge x _ := by change c.slope (load (empty mu) x) ≠ _; rw [e_load, c.slope_zero]; exact (c.edge_pos hD).ne
theorem env_empty (H : Home c K (empty mu) ∅) : Env c K (empty mu) ∅ where
  home := H
  n1 _ := by change (1 : ℝ) / 2 ≤ 1 ∧ (1 : ℝ) ≤ 2; norm_num
  f1 _ := by change (1 : ℝ) / 2 ≤ 1 ∧ (1 : ℝ) ≤ 2; norm_num
  far := ⟨0, fun x => by rw [(e_grad x).1, (e_grad x).2]; simp [empty]⟩

/-! ### the two-sided form there, for a ripple of shape, drift, flux and matter alone -/
theorem flat_pol (hm : ∀ g, (K g).m x = 0) (j y : Jt k) (a0 : Ja j = 0) (d0 : Jd j = 0) (da0 : ∀ i, Jda j i = 0) (dd0 : ∀ i, Jdd j i = 0) (du0 : ∀ i, Jdu j i = 0) (dv0 : ∀ m, dv j m = 0) :
    pol (QQ c K (empty mu) x) j y = (2 * kpi c)⁻¹ * ∑ i, ∑ l, jtw j i l * jtw y i l + ∑ g, (K g).M x * ∑ i, jga j g i * jga y g i
      + (kpi c)⁻¹ * (-(1 / 2) * (∑ m, ∑ i, ∑ l, Jds j m i l * Jds y m i l) + ∑ m, ∑ i, ∑ l, Jds j m i l * Jds y i m l) + ∑ i, Jp j i * Jdu y i - ∑ g, (K g).M x * ∑ i, Jx j g i * (Jda y i - Jdd y i) := by
  have k0 := (kpi_pos c).ne'
  have n1 : (empty mu).n x = 1 := rfl
  have f1 : (empty mu).f x = 1 := rfl
  rw [pol_parts]
  have p1 : pol (q1 c (empty mu) x) j y = (2 * kpi c)⁻¹ * ∑ i, ∑ l, jtw j i l * jtw y i l := by
    have : ∑ i, ∑ l, jtw (j + y) i l * jtw (j + y) i l = ∑ i, ∑ l, jtw j i l * jtw j i l + 2 * ∑ i, ∑ l, jtw j i l * jtw y i l + ∑ i, ∑ l, jtw y i l * jtw y i l := by
      simp only [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by rw [(ltw i l).map_add]; ring
    unfold pol q1; rw [this, n1, f1]; field_simp; ring
  have p2 : pol (q2 K (empty mu) x) j y = ∑ g, (K g).M x * ∑ i, jga j g i * jga y g i := by
    unfold pol q2; rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib, n1, f1]
    refine Finset.sum_congr rfl fun g _ => ?_
    have : ∑ i, jga (j + y) g i * jga (j + y) g i = ∑ i, jga j g i * jga j g i + 2 * ∑ i, jga j g i * jga y g i + ∑ i, jga y g i * jga y g i := by
      simp only [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by rw [(lga g i).map_add]; ring
    rw [this]; ring
  have p3 : pol (q3 c) j y = 0 := by unfold pol q3; simp only [aJdd, aJda, da0, dd0, zero_add, zero_mul, Finset.sum_const_zero, mul_zero, sub_zero, sub_self]
  have p4 : pol (q4 c (empty mu) x) j y = 0 := by unfold pol q4; simp only [e_n, e_f, mul_zero, zero_mul, add_zero, Finset.sum_const_zero, sub_zero]
  have p5 : pol (q5 c (empty mu) x) j y = 0 := by unfold pol q5; simp only [e_n, mul_zero, zero_mul, Finset.sum_const_zero, sub_zero]
  have p6 : pol (q6 c (empty mu) x) j y = (kpi c)⁻¹ * (-(1 / 2) * (∑ m, ∑ i, ∑ l, Jds j m i l * Jds y m i l) + ∑ m, ∑ i, ∑ l, Jds j m i l * Jds y i m l) := by
    have sw : ∑ m, ∑ i, ∑ l, Jds y m i l * Jds j i m l = ∑ m, ∑ i, ∑ l, Jds j m i l * Jds y i m l := by rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun l _ => mul_comm _ _
    have : ∑ m, ∑ i, ∑ l, (-(1 / 4) * (Jds (j + y) m i l * Jds (j + y) m i l) + 1 / 2 * (Jds (j + y) m i l * Jds (j + y) i m l))
        = ∑ m, ∑ i, ∑ l, (-(1 / 4) * (Jds j m i l * Jds j m i l) + 1 / 2 * (Jds j m i l * Jds j i m l)) + ∑ m, ∑ i, ∑ l, (-(1 / 4) * (Jds y m i l * Jds y m i l) + 1 / 2 * (Jds y m i l * Jds y i m l))
          + (-(1 / 2) * (∑ m, ∑ i, ∑ l, Jds j m i l * Jds y m i l) + 1 / 2 * (∑ m, ∑ i, ∑ l, Jds j m i l * Jds y i m l) + 1 / 2 * ∑ m, ∑ i, ∑ l, Jds y m i l * Jds j i m l) := by
      simp only [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by simp only [aJds]; ring
    unfold pol q6; rw [this, sw, n1, f1]; ring
  have p7 : pol (q7 c (empty mu) x) j y = 0 := by
    have : ∀ m, dv (j + y) m = dv y m := fun m => by rw [(ldv m).map_add, dv0, zero_add]
    unfold pol q7; simp only [this, dv0, e_n, e_f, aJdd, aJda, da0, dd0, zero_add, zero_mul, mul_zero, add_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p8 : pol (q8 c (empty mu) x) j y = 0 := by unfold pol q8; simp only [e_n, e_f, mul_zero, zero_mul, add_zero, Finset.sum_const_zero, sub_zero]
  have p9 : pol q9 j y = ∑ i, Jp j i * Jdu y i := by unfold pol q9; simp only [aJp, aJdu, du0, zero_add, add_mul, mul_zero, Finset.sum_const_zero, sub_zero, Finset.sum_add_distrib]; ring
  have p10 : pol (q10 c (empty mu) x) j y = 0 := by unfold pol q10; simp only [e_load, e_W, e_rise, c.slope_zero, mul_zero, zero_mul, zero_div, add_zero, sub_zero]
  have p11 : pol (q11 K (empty mu) x) j y = ∑ g, (K g).M x * ∑ i, Jx j g i * (Jda y i - Jdd y i) := by
    have t0 : ∀ v, twice (fun x => (empty mu).n x / (empty mu).f x) x v = 0 := fun v => by unfold twice empty; simp
    have b : ∀ y : Jt k, bt (empty mu) x y = Ja y - Jd y := fun y => by unfold bt; rw [n1, f1]; ring
    have db : ∀ (y : Jt k) i, dbt (empty mu) x y i = Jda y i - Jdd y i := fun y i => by unfold dbt; rw [n1, f1, e_n, e_f]; ring
    unfold pol q11; rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun g _ => ?_
    simp only [hm, t0, b, db, aJa, aJd, aJda, aJdd, aJx, a0, d0, da0, dd0, zero_add, zero_mul, zero_div, add_zero, sub_zero, mul_zero, Finset.sum_const_zero]
    have : ∑ i, (Jx j g + Jx y g) i * (Jda y i - Jdd y i) = ∑ i, Jx j g i * (Jda y i - Jdd y i) + ∑ i, Jx y g i * (Jda y i - Jdd y i) := by rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by rw [PiLp.add_apply]; ring
    rw [this]; ring
  rw [p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11]; ring

/-! ### from the two-sided form to what is allowed -/
theorem allowed_of (hL : w.Lam = 0) (hS : Home (w.par S.mu) K S Z) (oJ : IsOpen J) (hG : Fair Z J G) (H : ∀ X, Bump Z J X → ∫ e, two (w.par S.mu) K S G X e = 0) : Allowed w K S Z J G := by
  intro X hX
  obtain ⟨fX, C, cC, hC, z⟩ := id hX
  obtain ⟨mA, vA⟩ := piece hS cC
  set A := {e ∈ C | place e ∉ Z} with hA
  have null : ∀ᵐ e : Event, place e ∉ Z := by have := place_null (Z := Z) hS.thin; rw [ae_iff]; simpa using this
  have iG := act_int hS oJ hG cC hC; have iX := act_int hS oJ fX cC hC
  have i1 := act_int hS oJ (hG.plus hS.thin oJ fX 1) cC hC
  have iT : IntegrableOn (two (w.par S.mu) K S G X) A := by
    refine IntegrableOn.congr_fun ((i1.sub iG).sub iX) (fun e he => ?_) mA
    have := act_plus hS oJ hG fX (hC he.1) he.2 1
    change act (w.par S.mu) K S (plus G X 1) e - act (w.par S.mu) K S G e - act (w.par S.mu) K S X e = _
    rw [this]; ring
  have sm : ∀ t, Same C G (plus G X t) := fun t e he => by
    obtain ⟨a, d, s, b, l, u, p, x⟩ := z e he
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, fun j => ?_⟩ <;> simp only [plus, a, d, s, b, l, u, p, x, mul_zero, smul_zero, add_zero]
  have ind : A.indicator (two (w.par S.mu) K S G X) =ᵐ[volume] two (w.par S.mu) K S G X := null.mono fun e hz => by
    by_cases he : e ∈ C
    · exact indicator_of_mem (show e ∈ A from ⟨he, hz⟩) _
    · rw [indicator_of_notMem fun h : e ∈ A => he h.1, two_off cC z he]
  have z1 : ∫ e in A, two (w.par S.mu) K S G X e = 0 := by rw [← integral_indicator mA, integral_congr_ae ind]; exact H X hX
  refine ⟨fun t => t * (∫ e in A, two (w.par S.mu) K S G X e) + t ^ 2 * ∫ e in A, act (w.par S.mu) K S X e, fun t => ?_, ?_⟩
  · have a := s1 k w K S Z J G (plus G X t) C hL hS oJ hG (hG.plus hS.thin oJ fX t) cC hC (sm t)
    have b : ∫ e, ((moving (w.par S.mu) K S (plus G X t) e - holding (w.par S.mu) K S (plus G X t) e) - (moving (w.par S.mu) K S G e - holding (w.par S.mu) K S G e)) = ∫ e in A, (t * two (w.par S.mu) K S G X e + t ^ 2 * act (w.par S.mu) K S X e) := by
      rw [← setIntegral_eq_integral_of_ae_compl_eq_zero (s := A) (null.mono fun e hz he => by
        have : e ∉ C := fun h => he ⟨h, hz⟩
        rw [mv_off (sm t) cC this, sub_self])]
      refine setIntegral_congr_fun mA fun e he => ?_
      have := act_plus hS oJ hG fX (hC he.1) he.2 t
      change act (w.par S.mu) K S (plus G X t) e - act (w.par S.mu) K S G e = _
      rw [this]; ring
    rw [b, integral_add (iT.const_mul t) (iX.const_mul _), integral_const_mul, integral_const_mul] at a; exact a
  · rw [z1]
    have d := ((hasDerivAt_id (0 : ℝ)).mul_const (0 : ℝ)).add (((hasDerivAt_id (0 : ℝ)).pow 2).mul_const (∫ e in A, act (w.par S.mu) K S X e))
    refine d.congr_deriv ?_; simp

/-- a slope of what is smooth and zero far off sums to nothing -/
lemma slope_none {V : Event → ℝ} (cV : ContDiff ℝ ∞ V) (sV : HasCompactSupport V) (c : Fin 4) : Integrable (D c V) ∧ ∫ e, D c V e = 0 := by
  have a : Continuous (D c V) := (cV.continuous_fderiv (by simp)).clm_apply continuous_const
  refine ⟨a.integrable_of_hasCompactSupport ?_, flat volume (cV.of_le (by simp : (1 : WithTop ℕ∞) ≤ ∞)).locallyLipschitz sV _⟩
  exact (sV.fderiv ℝ).mono fun e he => by
    intro h; exact he (by unfold LCC2.D; rw [h]; rfl)
/-- smooth everywhere -/
lemma cd_all {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {F : Event → E} (h : ∀ e, e 0 ∈ (univ : Set ℝ) → place e ∉ (∅ : Set Space) → ContDiffAt ℝ ∞ F e) : ContDiff ℝ ∞ F := contDiff_iff_contDiffAt.2 fun e => h e trivial (notMem_empty _)
lemma D_cd {F : Event → ℝ} (h : ContDiff ℝ ∞ F) (c : Fin 4) : ContDiff ℝ ∞ (D c F) := contDiff_iff_contDiffAt.2 fun e => LCC10.D_cd' h.contDiffAt c (by simp)

lemma six {q : ℝ} (a a' b b' c c' d d' g g' : Fin 3 → ℝ) : ∑ i, (q * (-(1 / 2) * (a i + a' i) + (b i + b' i)) - q * (c i + c' i) + (d i + d' i) - (g i + g' i))
    = q * (-(1 / 2) * (∑ i, a i + ∑ i, a' i) + (∑ i, b i + ∑ i, b' i)) - q * (∑ i, c i + ∑ i, c' i) + (∑ i, d i + ∑ i, d' i) - (∑ i, g i + ∑ i, g' i) := by simp only [Fin.sum_univ_three]; ring
theorem flat_allowed (hL : w.Lam = 0) (hS : Home (w.par mu) K (empty mu) ∅) (hm : ∀ j x, (K j).m x = 0) (cM : ∀ j, ContDiff ℝ ∞ (K j).M) (hG : Fair ∅ univ G) (a0 : ∀ e, G.a e = 0) (d0 : ∀ e, G.d e = 0) (l0 : ∀ e, G.l e = 0) (u0 : ∀ e, G.u e = 0)
    (across : ∀ e l, ∑ i : Fin 3, D i.succ (fun z => G.s z i l) e = 0) (sb : ∀ e, spread G.b e = 0) (shape : ∀ e i l, D 0 (fun z => twist G z i l) e = lap (fun z => G.s z i l) e)
    (drift : ∀ e l, (kpi (w.par mu))⁻¹ * (∑ i : Fin 3, D i.succ (fun z => twist G z i l) e) + ∑ j, (K j).M (place e) * gait G j e l = 0)
    (mat : ∀ j e i, (K j).M (place e) * D 0 (fun z => gait G j z i) e = 0) (flux : ∀ e, ∑ i : Fin 3, D i.succ (fun z => G.p z i) e = 0) (heap : ∀ e, ∑ i : Fin 3, D i.succ (fun z => ∑ j, (K j).M (place z) * G.x j z i) e = 0) : Allowed w K (empty mu) ∅ univ G := by
  refine allowed_of (S := empty mu) hL hS isOpen_univ hG fun X bX => ?_
  obtain ⟨fX, C, cC, hC, z⟩ := id bX
  have oU := isOpen_univ (X := ℝ)
  set κ := kpi (w.par mu) with hκ
  have k0 : κ ≠ 0 := (kpi_pos _).ne'
  -- all is smooth
  have gs : ∀ i l, ContDiff ℝ ∞ fun z => G.s z i l := fun i l => cd_all (hG.s.ij oU i l).1
  have gb : ∀ i, ContDiff ℝ ∞ fun z => G.b z i := fun i => cd_all (hG.b.i oU i).1
  have gp : ∀ i, ContDiff ℝ ∞ fun z => G.p z i := fun i => cd_all (hG.p.i i).1
  have gx : ∀ j i, ContDiff ℝ ∞ fun z => G.x j z i := fun j i => cd_all ((hG.x j).i i).1
  have xa : ContDiff ℝ ∞ X.a := cd_all fX.a.1
  have xd : ContDiff ℝ ∞ X.d := cd_all fX.d.1
  have xu : ContDiff ℝ ∞ X.u := cd_all fX.u.1
  have xs : ∀ i l, ContDiff ℝ ∞ fun z => X.s z i l := fun i l => cd_all (fX.s.ij oU i l).1
  have xb : ∀ i, ContDiff ℝ ∞ fun z => X.b z i := fun i => cd_all (fX.b.i oU i).1
  have xx : ∀ j i, ContDiff ℝ ∞ fun z => X.x j z i := fun j i => cd_all ((fX.x j).i i).1
  have gt : ∀ i l, ContDiff ℝ ∞ fun z => twist G z i l := fun i l => by
    have e : (fun z => twist G z i l) = fun z => D 0 (fun z => G.s z i l) z - D i.succ (fun z => G.b z l) z - D l.succ (fun z => G.b z i) z := funext fun z => by unfold twist; rw [sb]; unfold LCC10.one; simp
    rw [e]; exact ((D_cd (gs i l) 0).sub (D_cd (gb l) _)).sub (D_cd (gb i) _)
  have gg : ∀ j i, ContDiff ℝ ∞ fun z => gait G j z i := fun j i => (D_cd (gx j i) 0).add (gb i)
  have cm : ∀ j, ContDiff ℝ ∞ fun z : Event => (K j).M (place z) := fun j => (cM j).comp place_cd
  -- four arrows
  set V0 : Event → ℝ := fun e => (2 * κ)⁻¹ * ∑ i, ∑ l, twist G e i l * X.s e i l + ∑ j, (K j).M (place e) * ∑ i, gait G j e i * X.x j e i with hV0
  set V : Fin 3 → Event → ℝ := fun i e => κ⁻¹ * (-(1 / 2) * (∑ m : Fin 3, ∑ l : Fin 3, D i.succ (fun z => G.s z m l) e * X.s e m l) + ∑ m : Fin 3, ∑ l : Fin 3, D m.succ (fun z => G.s z i l) e * X.s e m l)
    - κ⁻¹ * (∑ l, twist G e i l * X.b e l) + G.p e i * X.u e - (∑ j, (K j).M (place e) * G.x j e i) * (X.a e - X.d e) with hV
  have c0 : ContDiff ℝ ∞ V0 := (contDiff_const.mul (ContDiff.sum fun i _ => ContDiff.sum fun l _ => (gt i l).mul (xs i l))).add (ContDiff.sum fun j _ => (cm j).mul (ContDiff.sum fun i _ => (gg j i).mul (xx j i)))
  have cV : ∀ i, ContDiff ℝ ∞ (V i) := fun i => (((contDiff_const.mul ((contDiff_const.mul (ContDiff.sum fun m _ => ContDiff.sum fun l _ => (D_cd (gs m l) _).mul (xs m l))).add (ContDiff.sum fun m _ => ContDiff.sum fun l _ => (D_cd (gs i l) _).mul (xs m l)))).sub
    (contDiff_const.mul (ContDiff.sum fun l _ => (gt i l).mul (xb l)))).add ((gp i).mul xu)).sub ((ContDiff.sum fun j _ => (cm j).mul (gx j i)).mul (xa.sub xd))
  have s0 : HasCompactSupport V0 := HasCompactSupport.intro cC fun e he => by
    obtain ⟨_, _, s, _, _, _, _, x⟩ := z e he; simp [hV0, s, x]
  have sV : ∀ i, HasCompactSupport (V i) := fun i => HasCompactSupport.intro cC fun e he => by
    obtain ⟨a, d, s, b, _, u, _, _⟩ := z e he; simp [hV, a, d, s, b, u]
  have I0 := slope_none c0 s0 0
  have I := fun i : Fin 3 => slope_none (cV i) (sV i) i.succ
  suffices key : ∀ e, two (w.par mu) K (empty mu) G X e = D 0 V0 e + ∑ i : Fin 3, D i.succ (V i) e by
    change ∫ e, two (w.par mu) K (empty mu) G X e = 0
    rw [integral_congr_ae (.of_forall key)]
    exact (integral_add I0.1 (integrable_finsetSum _ fun i _ => (I i).1)).trans (by rw [I0.2, integral_finsetSum _ fun i _ => (I i).1, Finset.sum_eq_zero fun i _ => (I i).2, add_zero])
  intro e
  have H : ∀ {F : Event → ℝ} (c : Fin 4), ContDiff ℝ ∞ F → HasD c F (D c F e) e := fun c h => HasD.of h.contDiffAt
  have sg : swell (empty mu) G e = 0 := by
    have d1 : D 0 G.d e = 0 := by rw [show G.d = fun _ => 0 from funext d0]; exact (HasD.const 0).v
    have l1 : spread G.l e = 0 := Finset.sum_eq_zero fun i _ => by rw [show (fun z => G.l z i) = fun _ => 0 from funext fun z => by rw [l0]; rfl]; exact (HasD.const 0).v
    unfold swell; simp only [d1, l1, sb, (e_grad (mu := mu) (place e)).1, inner_zero_right]; simp
  have z' : ∀ {F : Event → ℝ}, (∀ e, F e = 0) → ∀ c, D c F e = 0 := fun h c => by rw [show _ = fun _ => (0 : ℝ) from funext h]; exact (HasD.const 0).v
  have P := flat_pol (c := w.par mu) (mu := mu) (K := K) (x := place e) (fun g => hm g _) (jt G e) (jt X e) (a0 e) (d0 e) (fun i => z' a0 _) (fun i => z' d0 _) (fun i => z' u0 _) (fun m => across e m)
  unfold two; rw [sg, P, ← hκ]
  -- the slopes of the arrows
  have M0 : ∀ j, D 0 (fun z => (K j).M (place z)) e = 0 := fun j => D_place0 ((cM j).differentiable (by simp) _)
  have r1 : HasD 0 (fun e => ∑ i, ∑ l, twist G e i l * X.s e i l) (∑ i, ∑ l, twist G e i l * D 0 (fun z => X.s z i l) e + ∑ i, ∑ l, D 0 (fun z => twist G z i l) e * X.s e i l) e := by
    have := HasD.sum Finset.univ fun i : Fin 3 => HasD.sum Finset.univ fun l : Fin 3 => hmul (H 0 (gt i l)) (H 0 (xs i l))
    simpa only [Finset.sum_add_distrib] using this
  have r2 : HasD 0 (fun e => ∑ j, (K j).M (place e) * ∑ i, gait G j e i * X.x j e i) (∑ g, (K g).M (place e) * (∑ i, gait G g e i * D 0 (fun z => X.x g z i) e) + ∑ g, (K g).M (place e) * ∑ i, X.x g e i * D 0 (fun z => gait G g z i) e) e := by
    have := HasD.sum Finset.univ fun j : Fin k => hmul (H 0 (cm j)) (HasD.sum Finset.univ fun i : Fin 3 => hmul (H 0 (gg j i)) (H 0 (xx j i)))
    refine ⟨this.d, this.v.trans ?_⟩
    rw [← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun j _ => ?_
    rw [M0, zero_mul, add_zero, Finset.sum_add_distrib, mul_add]; congr 2; exact Finset.sum_congr rfl fun i _ => mul_comm _ _
  have a1 : ∀ i : Fin 3, HasD i.succ (fun e => ∑ m : Fin 3, ∑ l : Fin 3, D i.succ (fun z => G.s z m l) e * X.s e m l) (∑ m : Fin 3, ∑ l : Fin 3, D i.succ (fun z => G.s z m l) e * D i.succ (fun z => X.s z m l) e + ∑ m : Fin 3, ∑ l : Fin 3, D i.succ (D i.succ fun z => G.s z m l) e * X.s e m l) e := fun i => by
    have := HasD.sum Finset.univ fun m : Fin 3 => HasD.sum Finset.univ fun l : Fin 3 => hmul (H i.succ (D_cd (gs m l) i.succ)) (H i.succ (xs m l))
    simpa only [Finset.sum_add_distrib] using this
  have a2 : ∀ i : Fin 3, HasD i.succ (fun e => ∑ m : Fin 3, ∑ l : Fin 3, D m.succ (fun z => G.s z i l) e * X.s e m l) (∑ m : Fin 3, ∑ l : Fin 3, D m.succ (fun z => G.s z i l) e * D i.succ (fun z => X.s z m l) e + ∑ m : Fin 3, ∑ l : Fin 3, D i.succ (D m.succ fun z => G.s z i l) e * X.s e m l) e := fun i => by
    have := HasD.sum Finset.univ fun m : Fin 3 => HasD.sum Finset.univ fun l : Fin 3 => hmul (H i.succ (D_cd (gs i l) m.succ)) (H i.succ (xs m l))
    simpa only [Finset.sum_add_distrib] using this
  have a3 : ∀ i : Fin 3, HasD i.succ (fun e => ∑ l, twist G e i l * X.b e l) (∑ l : Fin 3, twist G e i l * D i.succ (fun z => X.b z l) e + ∑ l, D i.succ (fun z => twist G z i l) e * X.b e l) e := fun i => by
    have := HasD.sum Finset.univ fun l : Fin 3 => hmul (H i.succ (gt i l)) (H i.succ (xb l))
    simpa only [Finset.sum_add_distrib] using this
  have a4 : ∀ i : Fin 3, HasD i.succ (fun e => G.p e i * X.u e) (G.p e i * D i.succ X.u e + X.u e * D i.succ (fun z => G.p z i) e) e := fun i => by
    have := hmul (H i.succ (gp i)) (H i.succ xu); rwa [mul_comm (D i.succ (fun z => G.p z i) e)] at this
  have a5 : ∀ i : Fin 3, HasD i.succ (fun e => (∑ j, (K j).M (place e) * G.x j e i) * (X.a e - X.d e)) ((∑ j, (K j).M (place e) * G.x j e i) * (D i.succ X.a e - D i.succ X.d e) + (X.a e - X.d e) * D i.succ (fun z => ∑ j, (K j).M (place z) * G.x j z i) e) e := fun i => by
    have := hmul (H i.succ (ContDiff.sum fun j (_ : j ∈ Finset.univ) => (cm j).mul (gx j i))) ((H i.succ xa).sub (H i.succ xd))
    rwa [mul_comm (D i.succ (fun z => ∑ j, (K j).M (place z) * G.x j z i) e)] at this
  have e0 := ((r1.cmul (2 * κ)⁻¹).add r2).v
  have ei := fun i => (((((((a1 i).cmul (-(1 / 2))).add (a2 i)).cmul κ⁻¹).sub ((a3 i).cmul κ⁻¹)).add (a4 i)).sub (a5 i)).v
  -- sums one by one
  have h1 : ∑ i, ∑ l, jtw (jt G e) i l * jtw (jt X e) i l = ∑ i, ∑ l, twist G e i l * D 0 (fun z => X.s z i l) e - 2 * ∑ i : Fin 3, ∑ l : Fin 3, twist G e i l * D i.succ (fun z => X.b z l) e := by
    have sy : ∀ i l, twist G e i l = twist G e l i := fun i l => by
      have q : (fun z => G.s z i l) = fun z => G.s z l i := funext fun z => hG.sym z trivial i l
      unfold twist; rw [q, sb]; unfold LCC10.one; simp; ring
    have tr : ∑ i, twist G e i i = 0 := by
      have q : ∑ i : Fin 3, D 0 (fun z => G.s z i i) e = 0 := by rw [← (HasD.sum Finset.univ fun i : Fin 3 => H 0 (gs i i)).v]; exact z' (fun z => hG.even z trivial) 0
      have b := sb e; unfold LCC9.spread at b
      unfold twist; rw [sb]; unfold LCC10.one; simp only [mul_zero, ite_self, add_zero, Finset.sum_sub_distrib]; rw [q, b]; ring
    have o : ∑ i, ∑ l, twist G e i l * LCC10.one i l (∑ m, Jdb (jt X e) m m) = 0 := by
      have : ∀ i, ∑ l, twist G e i l * LCC10.one i l (∑ m, Jdb (jt X e) m m) = twist G e i i * ∑ m, Jdb (jt X e) m m := fun i => by
        rw [Finset.sum_eq_single i (fun l _ h => by simp [LCC10.one, h.symm]) (by simp)]; simp [LCC10.one]
      rw [Finset.sum_congr rfl fun i _ => this i, ← Finset.sum_mul, tr, zero_mul]
    have sw : ∑ i, ∑ l, twist G e i l * Jdb (jt X e) l i = ∑ i, ∑ l, twist G e i l * Jdb (jt X e) i l := by rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by rw [sy]
    have s : ∑ i, ∑ l, jtw (jt G e) i l * jtw (jt X e) i l = ∑ i, ∑ l, twist G e i l * D 0 (fun z => X.s z i l) e - ∑ i, ∑ l, twist G e i l * Jdb (jt X e) i l - ∑ i, ∑ l, twist G e i l * Jdb (jt X e) l i + 2 / 3 * ∑ i, ∑ l, twist G e i l * LCC10.one i l (∑ m, Jdb (jt X e) m m) := by
      simp only [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by
        change twist G e i l * (D 0 (fun z => X.s z i l) e - Jdb (jt X e) i l - Jdb (jt X e) l i + 2 / 3 * LCC10.one i l (∑ m, Jdb (jt X e) m m)) = _; ring
    rw [s, o, sw]; change _ - ∑ i : Fin 3, ∑ l : Fin 3, twist G e i l * D i.succ (fun z => X.b z l) e - ∑ i : Fin 3, ∑ l : Fin 3, twist G e i l * D i.succ (fun z => X.b z l) e + _ = _; ring
  have h2 : ∑ g, (K g).M (place e) * ∑ i, jga (jt G e) g i * jga (jt X e) g i = ∑ g, (K g).M (place e) * (∑ i, gait G g e i * D 0 (fun z => X.x g z i) e) + ∑ l, (∑ g, (K g).M (place e) * gait G g e l) * X.b e l := by
    have : ∑ l, (∑ g, (K g).M (place e) * gait G g e l) * X.b e l = ∑ g, (K g).M (place e) * ∑ l, gait G g e l * X.b e l := by
      simp only [Finset.sum_mul, Finset.mul_sum]; rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun g _ => Finset.sum_congr rfl fun l _ => by ring
    rw [this, ← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun g _ => ?_
    rw [← mul_add, ← Finset.sum_add_distrib]; congr 1; exact Finset.sum_congr rfl fun i _ => by change gait G g e i * (D 0 (fun z => X.x g z i) e + X.b e i) = _; ring
  have h3 : ∑ i : Fin 3, ∑ m : Fin 3, ∑ l : Fin 3, D i.succ (D i.succ fun z => G.s z m l) e * X.s e m l = ∑ i, ∑ l, D 0 (fun z => twist G z i l) e * X.s e i l := by
    rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun m _ => ?_
    rw [Finset.sum_comm]; refine Finset.sum_congr rfl fun l _ => ?_
    rw [← Finset.sum_mul, shape]; rfl
  have h4 : ∑ i : Fin 3, ∑ m : Fin 3, ∑ l : Fin 3, D i.succ (D m.succ fun z => G.s z i l) e * X.s e m l = 0 := by
    rw [Finset.sum_comm]; refine Finset.sum_eq_zero fun m _ => ?_
    rw [Finset.sum_comm]; refine Finset.sum_eq_zero fun l _ => ?_
    rw [← Finset.sum_mul]
    have a : D m.succ (fun z => ∑ i : Fin 3, D i.succ (fun z => G.s z i l) z) e = 0 := z' (fun z => across z l) _
    rw [(HasD.sum Finset.univ fun i : Fin 3 => H m.succ (D_cd (gs i l) i.succ)).v] at a
    rw [Finset.sum_congr rfl fun i _ => D_comm (gs i l).contDiffAt i.succ m.succ, a, zero_mul]
  have h5 : ∑ i : Fin 3, ∑ l, D i.succ (fun z => twist G z i l) e * X.b e l = -κ * ∑ l, (∑ g, (K g).M (place e) * gait G g e l) * X.b e l := by
    rw [Finset.sum_comm, Finset.mul_sum]; refine Finset.sum_congr rfl fun l _ => ?_
    rw [← Finset.sum_mul]; have := drift e l
    have q : ∑ i : Fin 3, D i.succ (fun z => twist G z i l) e = -κ * ∑ g, (K g).M (place e) * gait G g e l := by field_simp at this; linarith
    rw [q]; ring
  have h6 : ∑ g, (K g).M (place e) * ∑ i, X.x g e i * D 0 (fun z => gait G g z i) e = 0 := Finset.sum_eq_zero fun g _ => by
    rw [Finset.mul_sum]; exact Finset.sum_eq_zero fun i _ => by have := mat g e i; linear_combination X.x g e i * this
  have h7 : ∑ i : Fin 3, X.u e * D i.succ (fun z => G.p z i) e = 0 := by rw [← Finset.mul_sum, flux, mul_zero]
  have h8 : ∑ i : Fin 3, (X.a e - X.d e) * D i.succ (fun z => ∑ j, (K j).M (place z) * G.x j z i) e = 0 := by rw [← Finset.mul_sum, heap, mul_zero]
  have h9 : ∑ g, (K g).M (place e) * ∑ i, Jx (jt G e) g i * (Jda (jt X e) i - Jdd (jt X e) i) = ∑ i : Fin 3, (∑ j, (K j).M (place e) * G.x j e i) * (D i.succ X.a e - D i.succ X.d e) := by
    simp only [Finset.sum_mul, Finset.mul_sum]; rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun g _ => by change _ * (G.x g e i * (D i.succ X.a e - D i.succ X.d e)) = _; ring
  change _ = D 0 (fun e => _ + _) e + ∑ i : Fin 3, D i.succ (fun e => _ - _) e
  rw [e0, Finset.sum_congr rfl fun i _ => ei i, six, h1, h2, h9, h3, h4, h5, h6, h7, h8]
  have h10 : ∑ m, ∑ i, ∑ l, Jds (jt G e) m i l * Jds (jt X e) i m l = ∑ i : Fin 3, ∑ m : Fin 3, ∑ l : Fin 3, D m.succ (fun z => G.s z i l) e * D i.succ (fun z => X.s z m l) e := Finset.sum_comm
  have h11 : ∑ m, ∑ i, ∑ l, Jds (jt G e) m i l * Jds (jt X e) m i l = ∑ i : Fin 3, ∑ m : Fin 3, ∑ l : Fin 3, D i.succ (fun z => G.s z m l) e * D i.succ (fun z => X.s z m l) e := rfl
  have h12 : ∑ i, Jp (jt G e) i * Jdu (jt X e) i = ∑ i : Fin 3, G.p e i * D i.succ X.u e := rfl
  rw [h10, h11, h12]; field_simp; ring
end LCC14
