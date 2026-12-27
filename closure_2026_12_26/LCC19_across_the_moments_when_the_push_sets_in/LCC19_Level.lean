import LCC13_Fn
import LCC13_KindA
/-! What has no jumps on a slice, and whose slope is nothing against every smooth test that fits the box, is one number on the slice. No slope of it is asked for. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC19
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near)
open LCC9 (Glued cube cube_compact)

/-- the way from one hump to another, as a slope: it comes back after A -/
noncomputable def way (A r a b y : ℝ) : ℝ := ∫ u in (0 : ℝ)..y, (hump A r (u - a) - hump A r (u - b))
section one
variable {A : ℝ} (hA : 0 < A) (r a b : ℝ)
lemma way_c : Continuous fun u => hump A r (u - a) - hump A r (u - b) := ((hump_cd A r).continuous.comp (by fun_prop)).sub ((hump_cd A r).continuous.comp (by fun_prop))
lemma way_d (y : ℝ) : HasDerivAt (way A r a b) (hump A r (y - a) - hump A r (y - b)) y :=
  intervalIntegral.integral_hasDerivAt_right ((way_c r a b).intervalIntegrable _ _) ((way_c r a b).stronglyMeasurableAtFilter _ _) (way_c r a b).continuousAt
lemma way_cd : ContDiff ℝ ∞ (way A r a b) := by
  refine contDiff_infty_iff_deriv.2 ⟨fun y => (way_d r a b y).differentiableAt, ?_⟩
  rw [show deriv (way A r a b) = fun y => hump A r (y - a) - hump A r (y - b) from funext fun y => (way_d r a b y).deriv]
  exact ((hump_cd A r).comp (by fun_prop)).sub ((hump_cd A r).comp (by fun_prop))
include hA in
lemma way_back (y : ℝ) : way A r a b (y + A) = way A r a b y := by
  have p : Function.Periodic (hump A r) A := fun y => hump_back hA r y
  have c := (hump_cd A r).continuous
  have one : ∀ a, ∫ u in y..(y + A), hump A r (u - a) = ∫ u in (0 : ℝ)..(0 + A), hump A r u := fun a => by
    rw [intervalIntegral.integral_comp_sub_right (fun u => hump A r u) a, show y + A - a = y - a + A by ring]; exact p.intervalIntegral_add_eq _ _
  have i : ∀ a p q, IntervalIntegrable (fun u => hump A r (u - a)) volume p q := fun a p q => (c.comp (by fun_prop)).intervalIntegrable _ _
  have s := intervalIntegral.integral_add_adjacent_intervals ((way_c (A := A) r a b).intervalIntegrable 0 y (μ := volume)) ((way_c r a b).intervalIntegrable y (y + A))
  rw [intervalIntegral.integral_sub (i a y _) (i b y _), one, one, sub_self, add_zero] at s
  exact s.symm
end one

/-- humps about a point, side by side in the three directions -/
noncomputable def bun (A r : ℝ) (a : Fin 3 → ℝ) (e : Event) : ℝ := ∏ i : Fin 3, hump A r (e i.succ - a i)
section two
variable {A t : ℝ} (hA : 0 < A)
lemma bun_cd (r : ℝ) (a : Fin 3 → ℝ) : ContDiff ℝ ∞ (bun A r a) := contDiff_prod fun i _ => (hump_cd A r).comp (by fun_prop)
/-- a product of three functions of one place each, that come back after A, fits the box -/
lemma prod_glue {f : Fin 3 → ℝ → ℝ} (h : ∀ i y, f i (y + A) = f i y) : Glued A fun e : Event => ∏ i : Fin 3, f i (e i.succ) := fun e j => by
  refine Finset.prod_congr rfl fun i _ => ?_
  by_cases q : i = j
  · subst q
    rw [show (e + A • Pi.single i.succ 1 : Event) i.succ = e i.succ + A by simp]; exact h i _
  · rw [show (e + A • Pi.single j.succ 1 : Event) i.succ = e i.succ by simp [Fin.succ_inj, q]]
include hA in
lemma bun_glue (r : ℝ) (a : Fin 3 → ℝ) : Glued A (bun A r a) := prod_glue (f := fun i y => hump A r (y - a i)) fun i y => by rw [show y + A - a i = y - a i + A by ring]; exact hump_back hA _ _
include hA in
/-- WHAT HAS NO SLOPE AGAINST TESTS sees all bunches alike -/
lemma bun_same {f : Event → ℝ} (hf : Cs t f) (z : ∀ (i : Fin 3) (φ : Event → ℝ), ContDiff ℝ ∞ φ → Glued A φ → Sum A t (fun e => f e * D i.succ φ e) = 0) (r : ℝ) (a b : Fin 3 → ℝ) :
    Sum A t (fun e => f e * bun A r a e) = Sum A t (fun e => f e * bun A r b e) := by
  -- one place after the other
  have step : ∀ (i : Fin 3) (a : Fin 3 → ℝ) (y : ℝ), Sum A t (fun e => f e * bun A r a e) = Sum A t (fun e => f e * bun A r (Function.update a i y) e) := fun i a y => by
    let g : Fin 3 → ℝ → ℝ := fun j => if j = i then way A r (a i) y else fun u => hump A r (u - a j)
    have gc : ∀ j, ContDiff ℝ ∞ (g j) := fun j => by
      by_cases h : j = i
      · simp only [g, h, ite_true]; exact way_cd _ _ _
      · simp only [g, h, ite_false]; exact (hump_cd A r).comp (by fun_prop)
    have gb : ∀ j u, g j (u + A) = g j u := fun j u => by
      by_cases h : j = i
      · simp only [g, h, ite_true]; exact way_back hA _ _ _ _
      · simp only [g, h, ite_false]; rw [show u + A - a j = u - a j + A by ring]; exact hump_back hA _ _
    have cφ : ContDiff ℝ ∞ fun e : Event => ∏ j : Fin 3, g j (e j.succ) := contDiff_prod fun j _ => (gc j).comp (by fun_prop)
    have k := z i _ cφ (prod_glue gb)
    have d : ∀ e : Event, D i.succ (fun e : Event => ∏ j : Fin 3, g j (e j.succ)) e = bun A r a e - bun A r (Function.update a i y) e := fun e => by
      have l := D_line ((cφ.differentiable (by simp)) e) i.succ
      have q : (fun s : ℝ => ∏ j : Fin 3, g j ((e + s • (Pi.single i.succ 1 : Event)) j.succ)) = fun s => way A r (a i) y (e i.succ + s) * ∏ j ∈ Finset.univ.erase i, hump A r (e j.succ - a j) := funext fun s => by
        rw [← Finset.mul_prod_erase _ _ (Finset.mem_univ i)]
        congr 1
        · simp [g]
        · refine Finset.prod_congr rfl fun j hj => ?_
          have h := Finset.ne_of_mem_erase hj
          simp [g, h, Fin.succ_inj]
      rw [q] at l
      have w : HasDerivAt (fun s => way A r (a i) y (e i.succ + s)) (hump A r (e i.succ - a i) - hump A r (e i.succ - y)) 0 := by
        have := way_d (A := A) r (a i) y (e i.succ + 0)
        rw [add_zero] at this
        exact HasDerivAt.comp_const_add (e i.succ) 0 (by rwa [add_zero])
      rw [l.unique (w.mul_const _)]
      unfold bun
      rw [← Finset.mul_prod_erase _ (fun j => hump A r (e j.succ - a j)) (Finset.mem_univ i), ← Finset.mul_prod_erase _ (fun j => hump A r (e j.succ - Function.update a i y j)) (Finset.mem_univ i), Function.update_self,
        Finset.prod_congr (f := fun j => hump A r (e j.succ - Function.update a i y j)) (g := fun j => hump A r (e j.succ - a j)) rfl fun j hj => by rw [Function.update_of_ne (Finset.ne_of_mem_erase hj)]]
      ring
    have s := Sum_sub (A := A) (f := fun e => f e * bun A r a e) (g := fun e => f e * bun A r (Function.update a i y) e) (t := t) (fun e he => (hf e he).mul (bun_cd r _).continuous.continuousAt) fun e he => (hf e he).mul (bun_cd r _).continuous.continuousAt
    have k' : Sum A t (fun e => f e * bun A r a e - f e * bun A r (Function.update a i y) e) = 0 := by rw [← k]; exact Sum_congr fun e _ => by rw [d]; ring
    linarith
  have u : Function.update (Function.update (Function.update a 0 (b 0)) 1 (b 1)) 2 (b 2) = b := by funext j; fin_cases j <;> simp [Function.update]
  rw [step 0 a (b 0), step 1 _ (b 1), step 2 _ (b 2), u]
include hA in
/-- above m at a point: above it, summed over small enough bunches about that point -/
lemma bun_above {f : Event → ℝ} (hf : Cs t f) (gf : Glued A f) {e0 : Event} (h0 : e0 0 = t) {m : ℝ} (p : m < f e0) :
    ∃ r0 > 0, ∀ r, 0 < r → r ≤ r0 → r < A / 2 → 0 < Sum A t fun e => (f e - m) * bun A r (fun i => e0 i.succ) e := by
  have near : ∀ᶠ e in 𝓝 e0, m < f e := (hf e0 h0).eventually_const_lt p
  obtain ⟨R, R0, hR⟩ := Metric.eventually_nhds_iff.1 near
  refine ⟨R / 2, by linarith, fun r r0 r1 r2 => ?_⟩
  have n0 : ∀ e, e 0 = t → 0 ≤ (f e - m) * bun A r (fun i => e0 i.succ) e := fun e he => by
    by_cases z : bun A r (fun i => e0 i.succ) e = 0
    · rw [z, mul_zero]
    · have a : ∀ i : Fin 3, hump A r (e i.succ - e0 i.succ) ≠ 0 := fun i => (Finset.prod_ne_zero_iff.1 z) i (Finset.mem_univ i)
      choose n hn using fun i => hump_near hA r0 (a i)
      have b : f (e + ((n 0 : ℝ) * A) • Pi.single (Fin.succ 0) 1 + ((n 1 : ℝ) * A) • Pi.single (Fin.succ 1) 1 + ((n 2 : ℝ) * A) • Pi.single (Fin.succ 2) 1) = f e := by rw [gf.int 2, gf.int 1, gf.int 0]
      rw [← b]
      refine mul_nonneg (sub_nonneg.2 (hR ?_).le) (Finset.prod_nonneg fun i _ => hump_nonneg _ _ _)
      refine (dist_pi_lt_iff R0).2 fun c => ?_
      refine Fin.cases ?_ (fun i => ?_) c
      · simp [he, h0, R0]
      · refine lt_of_eq_of_lt ?_ ((hn i).trans (by linarith : r < R))
        rw [Real.dist_eq]; congr 1
        simp only [Pi.add_apply, Pi.smul_apply, Pi.single_apply, Fin.succ_inj, smul_eq_mul]
        fin_cases i <;> simp <;> ring
  refine lt_of_le_of_ne (Sum_nonneg n0) fun h => ?_
  have z := Sum_zero (f := fun e => (f e - m) * bun A r (fun i => e0 i.succ) e) hA (fun e he => ((hf e he).sub continuousAt_const).mul (bun_cd r _).continuous.continuousAt)
    (fun e i => by simp only [gf e i, bun_glue hA r _ e i]) n0 h.symm e0 h0
  rcases mul_eq_zero.1 z with z | z
  · linarith
  · refine absurd z (Finset.prod_pos fun i _ => ?_).ne'
    rw [sub_self]; exact hump_zero hA r0 r2
include hA in
/-- WHAT HAS NO JUMPS, and no slope against any test, IS ONE NUMBER ON THE SLICE -/
theorem level {f : Event → ℝ} (hf : Cs t f) (gf : Glued A f) (z : ∀ (i : Fin 3) (φ : Event → ℝ), ContDiff ℝ ∞ φ → Glued A φ → Sum A t (fun e => f e * D i.succ φ e) = 0) {e e' : Event} (he : e 0 = t) (he' : e' 0 = t) : f e = f e' := by
  have key : ∀ {e e' : Event}, e 0 = t → e' 0 = t → ¬ f e' < f e := fun {e e'} he he' p => by
    let m := (f e + f e') / 2
    obtain ⟨r1, p1, h1⟩ := bun_above hA hf gf he (m := m) (by simp only [m]; linarith)
    obtain ⟨r2, p2, h2⟩ := bun_above hA (f := fun e => -f e) (fun e he => (hf e he).neg) (fun e i => by simp only [gf e i]) he' (m := -m) (by simp only [m]; linarith)
    let r := min (min r1 r2) (A / 4)
    have r0 : 0 < r := lt_min (lt_min p1 p2) (by linarith)
    have r3 : r < A / 2 := (min_le_right _ _).trans_lt (by linarith)
    have a := h1 r r0 ((min_le_left _ _).trans (min_le_left _ _)) r3
    have b := h2 r r0 ((min_le_left _ _).trans (min_le_right _ _)) r3
    have c := bun_same hA (t := t) (f := fun e => f e - m) (fun e he => (hf e he).sub continuousAt_const) (fun i φ hφ gφ => by
      have q := Sum_div (t := t) hA (F := fun j => if j = i then φ else fun _ => 0) (fun j z _ => by by_cases h : j = i <;> simp only [h, ite_true, ite_false] <;> [exact hφ.contDiffAt.of_le (by simp); exact contDiffAt_const]) fun j => by
        by_cases h : j = i <;> simp only [h, ite_true, ite_false] <;> [exact gφ; exact fun _ _ => rfl]
      have q' : Sum A t (D i.succ φ) = 0 := by
        rw [← q]; refine Sum_congr fun z _ => ?_
        rw [Finset.sum_eq_single i (fun j _ h => by simp only [h, ite_false]; exact D_none _ _) (by simp)]; simp only [ite_true]
      have dc : Cs t (D i.succ φ) := fun e _ => D_ca (hφ.contDiffAt.of_le (by simp)) _
      have s := Sum_sub (A := A) (f := fun e => f e * D i.succ φ e) (g := fun e => m * D i.succ φ e) (fun e he => (hf e he).mul (dc e he)) fun e he => continuousAt_const.mul (dc e he)
      rw [z i φ hφ gφ, Sum_mul, q', mul_zero, sub_self] at s
      rw [← s]; exact Sum_congr fun e _ => by ring) r (fun i => e i.succ) fun i => e' i.succ
    have d : Sum A t (fun e => (-f e - -m) * bun A r (fun i => e' i.succ) e) = -Sum A t fun e => (f e - m) * bun A r (fun i => e' i.succ) e := by rw [← Sum_neg]; exact Sum_congr fun e _ => by ring
    rw [d, ← c] at b; linarith
  exact le_antisymm (not_lt.1 (key he he')) (not_lt.1 (key he' he))
end two
end LCC19
