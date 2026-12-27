import LCC13_Motion
import LCC11_Box
import LCC10_Taylor
/-! Sums over the box at one moment: how they add, what is never below zero, what is zero against every test, and that slopes that go round the box sum to nothing. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13
open LCC1 LCC2 LCC3
open LCC4 (HasD)
open LCC9 (Glued cube cube_compact)

/-- a sum over the box at the time t -/
noncomputable def Sum (A t : ℝ) (f : Event → ℝ) : ℝ := ∫ x in cube A, f (Fin.cons t x)
/-- a test: one continuous slope at the events of the slice t, and it fits the box -/
structure Test (A t : ℝ) (f : Event → ℝ) : Prop where
  c1 : ∀ e, e 0 = t → ContDiffAt ℝ 1 f e
  glue : Glued A f
/-- continuous at the events of the slice t -/
def Cs (t : ℝ) (f : Event → ℝ) : Prop := ∀ e, e 0 = t → ContinuousAt f e

section sums
variable {A t : ℝ} {f g : Event → ℝ}
lemma cons_cont (t : ℝ) : Continuous fun x : Fin 3 → ℝ => (Fin.cons t x : Event) := continuous_pi fun c => by
  refine Fin.cases ?_ (fun i => ?_) c
  · exact continuous_const
  · exact continuous_apply i
lemma Cs.cont (h : Cs t f) : Continuous fun x : Fin 3 → ℝ => f (Fin.cons t x) := continuous_iff_continuousAt.2 fun x => ContinuousAt.comp (g := f) (f := fun x : Fin 3 → ℝ => (Fin.cons t x : Event)) (h (Fin.cons t x) rfl) (cons_cont t).continuousAt
lemma Cs.int (h : Cs t f) : IntegrableOn (fun x : Fin 3 → ℝ => f (Fin.cons t x)) (cube A) := h.cont.continuousOn.integrableOn_compact (cube_compact A)
lemma Test.cs (h : Test A t f) : Cs t f := fun e he => (h.c1 e he).continuousAt
lemma Test.ds (h : Test A t f) (c : Fin 4) : Cs t (D c f) := fun e he => D_ca (h.c1 e he) c
lemma Test.d (h : Test A t f) {e : Event} (he : e 0 = t) : DifferentiableAt ℝ f e := (h.c1 e he).differentiableAt (by simp)
lemma Sum_congr (h : ∀ e, e 0 = t → f e = g e) : Sum A t f = Sum A t g := setIntegral_congr_fun (cube_compact A).measurableSet fun x _ => h (Fin.cons t x) rfl
lemma Sum_add (hf : Cs t f) (hg : Cs t g) : Sum A t (fun e => f e + g e) = Sum A t f + Sum A t g := integral_add hf.int hg.int
lemma Sum_sub (hf : Cs t f) (hg : Cs t g) : Sum A t (fun e => f e - g e) = Sum A t f - Sum A t g := integral_sub hf.int hg.int
lemma Sum_mul (c : ℝ) (f : Event → ℝ) : Sum A t (fun e => c * f e) = c * Sum A t f := integral_const_mul c _
lemma Sum_neg (f : Event → ℝ) : Sum A t (fun e => -f e) = -Sum A t f := integral_neg _
lemma Sum_fin {ι : Type*} (s : Finset ι) {f : ι → Event → ℝ} (hf : ∀ i ∈ s, Cs t (f i)) : Sum A t (fun e => ∑ i ∈ s, f i e) = ∑ i ∈ s, Sum A t (f i) := integral_finsetSum s fun i hi => (hf i hi).int
lemma Sum_le (hf : Cs t f) (hg : Cs t g) (h : ∀ e, e 0 = t → f e ≤ g e) : Sum A t f ≤ Sum A t g := setIntegral_mono hf.int hg.int fun x => h (Fin.cons t x) rfl
lemma Sum_nonneg (h : ∀ e, e 0 = t → 0 ≤ f e) : 0 ≤ Sum A t f := setIntegral_nonneg (cube_compact A).measurableSet fun x _ => h (Fin.cons t x) rfl
lemma cons_tail (e : Event) (he : e 0 = t) : (Fin.cons t fun i => e i.succ : Event) = e := by rw [← he]; exact Fin.cons_self_tail e
/-- never below zero, nothing in the sum: nothing anywhere on the slice -/
lemma Sum_zero (hA : 0 < A) (hf : Cs t f) (gf : Glued A f) (h0 : ∀ e, e 0 = t → 0 ≤ f e) (z : Sum A t f = 0) : ∀ e, e 0 = t → f e = 0 := by
  have k := LCC9.cube_zero hA hf.cont.continuousOn (fun x _ => h0 _ rfl) z
  refine from_cube hA gf (g := fun _ => 0) (fun _ _ => rfl) fun x hx => k x hx
lemma Sum_pos (hA : 0 < A) (hf : Cs t f) (gf : Glued A f) (h0 : ∀ e, e 0 = t → 0 < f e) : 0 < Sum A t f := by
  refine lt_of_le_of_ne (Sum_nonneg fun e he => (h0 e he).le) fun h => ?_
  exact (h0 (Fin.cons t 0) rfl).ne' (Sum_zero hA hf gf (fun e he => (h0 e he).le) h.symm _ rfl)

/-! ### nothing against every test: nothing -/
/-- a smooth function of one number that comes back after A, above zero near the whole multiples of A and zero elsewhere -/
noncomputable def hump (A r y : ℝ) : ℝ := Real.smoothTransition (Real.cos (2 * Real.pi * y / A) - Real.cos (2 * Real.pi * r / A))
lemma hump_cd (A r : ℝ) : ContDiff ℝ ∞ (hump A r) := by unfold hump; exact Real.smoothTransition.contDiff.comp (by fun_prop)
lemma hump_back (hA : 0 < A) (r y : ℝ) : hump A r (y + A) = hump A r y := by
  unfold hump; congr 2
  rw [show 2 * Real.pi * (y + A) / A = 2 * Real.pi * y / A + 2 * Real.pi by field_simp]; exact Real.cos_add_two_pi _
lemma hump_nonneg (A r y : ℝ) : 0 ≤ hump A r y := Real.smoothTransition.nonneg _
lemma hump_zero (hA : 0 < A) {r : ℝ} (h0 : 0 < r) (h1 : r < A / 2) : 0 < hump A r 0 := by
  unfold hump; refine Real.smoothTransition.pos_of_pos ?_
  have a : Real.cos (2 * Real.pi * r / A) < Real.cos 0 := by
    refine Real.cos_lt_cos_of_nonneg_of_le_pi le_rfl ?_ (by positivity)
    rw [div_le_iff₀ hA]; nlinarith [Real.pi_pos]
  simp only [mul_zero, zero_div]; linarith
/-- where the hump is above zero one is close to a whole multiple of A -/
lemma hump_near (hA : 0 < A) {r y : ℝ} (h0 : 0 < r) (h : hump A r y ≠ 0) : ∃ n : ℤ, |y + n * A| < r := by
  refine ⟨-round (y / A), ?_⟩
  have p : 0 < Real.cos (2 * Real.pi * y / A) - Real.cos (2 * Real.pi * r / A) := by
    by_contra q; exact h (Real.smoothTransition.zero_of_nonpos (not_lt.1 q))
  set z := y + ((-round (y / A) : ℤ) : ℝ) * A with hz
  have z1 : |z| ≤ A / 2 := by
    have := abs_sub_round (y / A)
    have e : z = (y / A - round (y / A)) * A := by rw [hz]; push_cast; field_simp; ring
    rw [e, abs_mul, abs_of_pos hA]; nlinarith
  have c : Real.cos (2 * Real.pi * y / A) = Real.cos (2 * Real.pi * |z| / A) := by
    have e : 2 * Real.pi * |z| / A = |2 * Real.pi * z / A| := by rw [abs_div, abs_mul, abs_of_pos hA, abs_of_pos (by positivity : (0 : ℝ) < 2 * Real.pi)]
    rw [e, Real.cos_abs, show 2 * Real.pi * z / A = 2 * Real.pi * y / A + ((-round (y / A) : ℤ) : ℝ) * (2 * Real.pi) by rw [hz]; field_simp]
    exact (Real.cos_add_int_mul_two_pi _ _).symm
  by_contra q
  rw [not_lt] at q
  have m : Real.cos (2 * Real.pi * |z| / A) ≤ Real.cos (2 * Real.pi * r / A) := by
    refine Real.cos_le_cos_of_nonneg_of_le_pi (by positivity) ?_ ?_
    · rw [div_le_iff₀ hA]; nlinarith [Real.pi_pos]
    · gcongr
  rw [c] at p; linarith
/-- WHAT IS ZERO AGAINST EVERY SMOOTH TEST IS ZERO -/
lemma quiet (hA : 0 < A) (hf : Cs t f) (gf : Glued A f) (h : ∀ φ : Event → ℝ, ContDiff ℝ ∞ φ → Glued A φ → Sum A t (fun e => f e * φ e) = 0) : ∀ e, e 0 = t → f e = 0 := by
  -- it is enough to rule out a value above zero
  have key : ∀ g : Event → ℝ, Cs t g → Glued A g → (∀ φ : Event → ℝ, ContDiff ℝ ∞ φ → Glued A φ → Sum A t (fun e => g e * φ e) = 0) → ∀ e, e 0 = t → ¬ 0 < g e := fun g hg gg h e0 h0 p => by
    have near : ∀ᶠ e in 𝓝 e0, 0 < g e := (hg e0 h0).eventually_const_lt p
    obtain ⟨R, R0, hR⟩ := Metric.eventually_nhds_iff.1 near
    let r := min (R / 2) (A / 4)
    have r0 : 0 < r := lt_min (by linarith) (by linarith)
    have r1 : r < A / 2 := (min_le_right _ _).trans_lt (by linarith)
    have r2 : r < R := (min_le_left _ _).trans_lt (by linarith)
    let φ : Event → ℝ := fun e => ∏ i : Fin 3, hump A r (e i.succ - e0 i.succ)
    have cφ : ContDiff ℝ ∞ φ := contDiff_prod fun i _ => (hump_cd A r).comp (by fun_prop)
    have gφ : Glued A φ := fun e j => by
      refine Finset.prod_congr rfl fun i _ => ?_
      by_cases q : i = j
      · subst q
        have z : (e + A • Pi.single i.succ 1 : Event) i.succ - e0 i.succ = e i.succ - e0 i.succ + A := by simp; ring
        rw [z]; exact hump_back hA _ _
      · have z : (e + A • Pi.single j.succ 1 : Event) i.succ = e i.succ := by simp [Fin.succ_inj, q]
        rw [z]
    have n0 : ∀ e, e 0 = t → 0 ≤ g e * φ e := fun e he => by
      by_cases z : φ e = 0
      · rw [z, mul_zero]
      · have a : ∀ i : Fin 3, hump A r (e i.succ - e0 i.succ) ≠ 0 := fun i => (Finset.prod_ne_zero_iff.1 z) i (Finset.mem_univ i)
        choose n hn using fun i => hump_near hA r0 (a i)
        have b : g (e + ((n 0 : ℝ) * A) • Pi.single (Fin.succ 0) 1 + ((n 1 : ℝ) * A) • Pi.single (Fin.succ 1) 1 + ((n 2 : ℝ) * A) • Pi.single (Fin.succ 2) 1) = g e := by rw [gg.int 2, gg.int 1, gg.int 0]
        rw [← b]
        refine mul_nonneg (hR ?_).le (Finset.prod_nonneg fun i _ => hump_nonneg _ _ _)
        refine (dist_pi_lt_iff R0).2 fun c => ?_
        refine Fin.cases ?_ (fun i => ?_) c
        · simp [he, h0, R0]
        · refine lt_of_eq_of_lt ?_ ((hn i).trans r2)
          rw [Real.dist_eq]; congr 1
          simp only [Pi.add_apply, Pi.smul_apply, Pi.single_apply, Fin.succ_inj, smul_eq_mul]
          fin_cases i <;> simp <;> ring
    have z := Sum_zero (f := fun e => g e * φ e) hA (fun e he => (hg e he).mul cφ.continuous.continuousAt) (fun e i => by simp only [gg e i, gφ e i]) n0 (h φ cφ gφ) e0 h0
    rcases mul_eq_zero.1 z with z | z
    · exact p.ne' z
    · refine absurd z (Finset.prod_pos fun i _ => ?_).ne'
      rw [sub_self]; exact hump_zero hA r0 r1
  intro e he
  have a := key f hf gf h e he
  have b := key (fun e => -f e) (fun e he => (hf e he).neg) (fun e i => by simp only [gf e i]) (fun φ h1 h2 => by
    have := h φ h1 h2; rw [show (fun e => -f e * φ e) = fun e => -(f e * φ e) from funext fun e => by ring, Sum_neg, this, neg_zero]) e he
  change ¬ 0 < -f e at b
  linarith

/-! ### slopes along the slice -/
/-- the way along a slice -/
lemma cons_der (t : ℝ) (x : Fin 3 → ℝ) : HasFDerivAt (fun x : Fin 3 → ℝ => (Fin.cons t x : Event)) (ContinuousLinearMap.pi (Fin.cons (0 : (Fin 3 → ℝ) →L[ℝ] ℝ) fun i : Fin 3 => ContinuousLinearMap.proj i)) x := hasFDerivAt_pi'' fun c => by
  refine Fin.cases ?_ (fun j => ?_) c
  · exact (hasFDerivAt_const t x).congr_fderiv (by ext v; simp)
  · exact ((ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) j).hasFDerivAt (x := x)).congr_fderiv (by ext v; simp)
lemma cons_single (i : Fin 3) : (ContinuousLinearMap.pi (Fin.cons (0 : (Fin 3 → ℝ) →L[ℝ] ℝ) fun i : Fin 3 => ContinuousLinearMap.proj i) : (Fin 3 → ℝ) →L[ℝ] Event) (Pi.single i 1) = Pi.single i.succ 1 := by
  funext c; refine Fin.cases ?_ (fun j => ?_) c
  · simp
  · simp [Pi.single_apply, Fin.succ_inj]
/-- the slopes along the slice are told by the slice alone -/
lemma D_tail {f : Event → ℝ} {t : ℝ} {x : Fin 3 → ℝ} (h : DifferentiableAt ℝ f (Fin.cons t x)) (i : Fin 3) : D i.succ f (Fin.cons t x) = fderiv ℝ (fun x : Fin 3 → ℝ => f (Fin.cons t x)) x (Pi.single i 1) := by
  have := (h.hasFDerivAt.comp x (cons_der t x)).fderiv
  rw [show (fun x : Fin 3 → ℝ => f (Fin.cons t x)) = f ∘ fun x : Fin 3 → ℝ => (Fin.cons t x : Event) from rfl, this, ContinuousLinearMap.comp_apply, cons_single]; rfl
lemma D_slice (hf : ∀ e, e 0 = t → DifferentiableAt ℝ f e) (hg : ∀ e, e 0 = t → DifferentiableAt ℝ g e) (h : ∀ e, e 0 = t → f e = g e) (i : Fin 3) {e : Event} (he : e 0 = t) : D i.succ f e = D i.succ g e := by
  rw [← cons_tail e he, D_tail (hf _ rfl), D_tail (hg _ rfl), show (fun x : Fin 3 → ℝ => f (Fin.cons t x)) = fun x => g (Fin.cons t x) from funext fun x => h _ rfl]
/-- no slopes along the slice: one number on it -/
lemma one_number (hf : ∀ e, e 0 = t → DifferentiableAt ℝ f e) (z : ∀ e, e 0 = t → ∀ i : Fin 3, D i.succ f e = 0) {e e' : Event} (he : e 0 = t) (he' : e' 0 = t) : f e = f e' := by
  have c : ∀ x : Fin 3 → ℝ, HasFDerivAt (fun x : Fin 3 → ℝ => f (Fin.cons t x)) (0 : (Fin 3 → ℝ) →L[ℝ] ℝ) x := fun x => by
    have a := (hf (Fin.cons t x) rfl).hasFDerivAt.comp x (cons_der t x)
    refine a.congr_fderiv (ContinuousLinearMap.coe_injective (LinearMap.pi_ext fun i r => ?_))
    have k := D_tail (hf (Fin.cons t x) rfl) i
    rw [z _ rfl i, show (fun x : Fin 3 → ℝ => f (Fin.cons t x)) = f ∘ fun x : Fin 3 → ℝ => (Fin.cons t x : Event) from rfl, a.fderiv] at k
    have q : (Pi.single i r : Fin 3 → ℝ) = r • Pi.single i 1 := by rw [← Pi.single_smul, smul_eq_mul, mul_one]
    rw [q, map_smul, map_smul]
    exact (congrArg (r • ·) k.symm).trans (by simp)
  have := is_const_of_fderiv_eq_zero (𝕜 := ℝ) (fun x => (c x).differentiableAt) (fun x => (c x).fderiv) (fun i => e i.succ) fun i => e' i.succ
  rwa [cons_tail e he, cons_tail e' he'] at this
/-- slopes that go round the box sum to nothing -/
lemma Sum_div (hA : 0 < A) {F : Fin 3 → Event → ℝ} (hF : ∀ i e, e 0 = t → ContDiffAt ℝ 1 (F i) e) (gF : ∀ i, Glued A (F i)) : Sum A t (fun e => ∑ i : Fin 3, D i.succ (F i) e) = 0 := by
  have d := fun i x => ((hF i (Fin.cons t x) rfl).differentiableAt (by simp)).hasFDerivAt.comp x (cons_der t x)
  have s : ∀ i, Cs t (F i) := fun i e he => (hF i e he).continuousAt
  have ds : ∀ i, Cs t (D i.succ (F i)) := fun i e he => D_ca (hF i e he) _
  have v : ∀ i x, (fderiv ℝ (F i) (Fin.cons t x) ∘L (ContinuousLinearMap.pi (Fin.cons (0 : (Fin 3 → ℝ) →L[ℝ] ℝ) fun i : Fin 3 => ContinuousLinearMap.proj i) : (Fin 3 → ℝ) →L[ℝ] Event)) (Pi.single i 1) = D i.succ (F i) (Fin.cons t x) := fun i x => by
    rw [ContinuousLinearMap.comp_apply, cons_single]; rfl
  have k := integral_divergence_of_hasFDerivAt_off_countable' (0 : Fin 3 → ℝ) (fun _ => A) (fun _ => hA.le) (fun i x => F i (Fin.cons t x)) (fun i x => fderiv ℝ (F i) (Fin.cons t x) ∘L (ContinuousLinearMap.pi (Fin.cons (0 : (Fin 3 → ℝ) →L[ℝ] ℝ) fun i : Fin 3 => ContinuousLinearMap.proj i)))
    ∅ countable_empty (fun i => (s i).cont.continuousOn) (fun x _ i => d i x) (by
      simp only [v]
      exact (Continuous.continuousOn (continuous_finsetSum _ fun i _ => (ds i).cont)).integrableOn_compact (cube_compact A))
  simp only [v] at k
  refine Eq.trans ?_ (k.trans (Finset.sum_eq_zero fun i _ => ?_))
  · rfl
  · rw [sub_eq_zero]; refine integral_congr_ae (ae_of_all _ fun x => ?_)
    have : (Fin.cons t (i.insertNth A x) : Event) = Fin.cons t (i.insertNth 0 x) + A • Pi.single i.succ 1 := by
      funext c; refine Fin.cases ?_ (fun j => ?_) c
      · simp
      · simp only [Fin.cons_succ, Pi.add_apply, Pi.smul_apply, Pi.single_apply, Fin.succ_inj, smul_eq_mul]
        refine Fin.succAboveCases i ?_ (fun m => ?_) j
        · simp
        · simp [Fin.succAbove_ne]
    show F i (Fin.cons t (i.insertNth A x)) = F i (Fin.cons t (i.insertNth 0 x))
    rw [this, gF i]
end sums
end LCC13
