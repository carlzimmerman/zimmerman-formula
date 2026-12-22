/-
HFL5: what is proved about the test of halo shapes. Lean certifies that the conclusions follow from the premises written here;
it does not certify the simulations, the measured number or the theory. kappa = 1/2, 5.41 and L* are fitted.
1. a halo whose contours all have the same small stretch e gives Euclid's signal e times the template (`constant_stretch`)
2. a stretched part that ends at the edge R leaves only a tail that falls as r^-4 (`beyond_the_edge`)
3. a round inside can only dilute the stretch of what lies outside: the fitted number lies between 0 and e (`round_inside_dilutes`)
4. gravity has no scale: a halo grown once may be rescaled to any mass, background and tide included (`rescaled_halo`)
5. the law's pull used in the runs solves the law's equation (`law_solves`)
6. if the law reads ordinary matter only and pulls on the cold component too, then by action and reaction a cold element of mass m pulls the galaxy
   1 + a0/g times as hard as Newton says (`pull_back_over_newton`), and for a light enough galaxy that pull exceeds every bound (`light_galaxy_is_thrown`)
7. there is no way out inside an energy that does not care where in space the pair sits: the two forces are opposite (`forces_cancel`), so
   "the law pulls the cold part, the cold part pulls back by Newton only" has no such energy (`no_one_sided_pull`)
-/
import Mathlib
open MeasureTheory intervalIntegral Finset
noncomputable section
namespace HFL5

/-- the estimator: A = -S2 + 6 r^-4 Int_0^r x^3 S2 dx, and the signal is A/4 -/
def signal (S2 : ℝ → ℝ) (r : ℝ) : ℝ := (-(S2 r) + 6 / r ^ 4 * ∫ x in (0:ℝ)..r, x ^ 3 * S2 x) / 4

/-- the template of a round mass S0 with slope S0' -/
def template (S0 S0' : ℝ → ℝ) (r : ℝ) : ℝ := (r * S0' r - 6 * S0 r + 24 / r ^ 4 * ∫ x in (0:ℝ)..r, x ^ 3 * S0 x) / 4

theorem inner_moment (S0 S0' : ℝ → ℝ) (r : ℝ) (h : ∀ x, HasDerivAt S0 (S0' x) x) (hc : Continuous S0') :
    ∫ x in (0:ℝ)..r, x ^ 3 * (x * S0' x) = r ^ 4 * S0 r - 4 * ∫ x in (0:ℝ)..r, x ^ 3 * S0 x := by
  have hS : Continuous S0 := continuous_iff_continuousAt.2 fun x => (h x).continuousAt
  have hp : ∀ x ∈ Set.uIcc (0:ℝ) r, HasDerivAt (fun y : ℝ => y ^ 4) (4 * x ^ 3) x := fun x _ => by
    simpa using hasDerivAt_pow 4 x
  have key := integral_mul_deriv_eq_deriv_mul (a := (0:ℝ)) (b := r) hp (fun x _ => h x)
    ((by fun_prop : Continuous fun x : ℝ => 4 * x ^ 3).intervalIntegrable _ _) (hc.intervalIntegrable _ _)
  have e1 : (∫ x in (0:ℝ)..r, x ^ 3 * (x * S0' x)) = ∫ x in (0:ℝ)..r, x ^ 4 * S0' x := by
    congr 1; ext x; ring
  have e2 : (∫ x in (0:ℝ)..r, 4 * x ^ 3 * S0 x) = 4 * ∫ x in (0:ℝ)..r, x ^ 3 * S0 x := by
    rw [← intervalIntegral.integral_const_mul]; congr 1; ext x; ring
  rw [e1, key, e2]; ring

/-- 1. contours with one small stretch e: S2 = -e dS0/dlnr. Then the signal is e times the template. -/
theorem constant_stretch (S0 S0' : ℝ → ℝ) (e r : ℝ) (hr : 0 < r) (h : ∀ x, HasDerivAt S0 (S0' x) x) (hc : Continuous S0') :
    signal (fun x => -(e * (x * S0' x))) r = e * template S0 S0' r := by
  have e3 : (∫ x in (0:ℝ)..r, x ^ 3 * -(e * (x * S0' x))) = -e * ∫ x in (0:ℝ)..r, x ^ 3 * (x * S0' x) := by
    rw [← intervalIntegral.integral_const_mul]; congr 1; ext x; ring
  unfold signal template
  rw [e3, inner_moment S0 S0' r h hc]
  field_simp
  ring

/-- 2. a stretched part that ends at R leaves outside only 6 Q(R) / (4 r^4) -/
theorem beyond_the_edge (S2 : ℝ → ℝ) (R r : ℝ) (hR : 0 < R) (hr : R < r) (h0 : ∀ x, R < x → S2 x = 0) (hi : IntervalIntegrable (fun x => x ^ 3 * S2 x) volume 0 R) :
    signal S2 r = 6 / (4 * r ^ 4) * ∫ x in (0:ℝ)..R, x ^ 3 * S2 x := by
  have hz : Set.EqOn (fun x => x ^ 3 * S2 x) (fun _ => (0:ℝ)) (Set.uIoc R r) := by
    intro x hx; rw [Set.uIoc_of_le hr.le] at hx; simp [h0 x hx.1]
  have hi2 : IntervalIntegrable (fun x => x ^ 3 * S2 x) volume R r :=
    (intervalIntegrable_const (c := (0:ℝ))).congr (fun x hx => (hz hx).symm)
  have hsplit := integral_add_adjacent_intervals hi hi2
  have hzero : (∫ x in R..r, x ^ 3 * S2 x) = 0 := by
    rw [intervalIntegral.integral_congr_ae (g := fun _ => (0:ℝ)) (Filter.Eventually.of_forall fun x hx => hz hx)]; simp
  unfold signal
  rw [h0 r hr, ← hsplit, hzero]
  have : r ≠ 0 := by linarith
  field_simp
  ring

/-- 3. the fit with the template of the whole mass, T = Tin + Tout, when only the outside is stretched, by e -/
theorem round_inside_dilutes {n : ℕ} (w Tin Tout : Fin n → ℝ) (e : ℝ) (he : 0 ≤ e) (hw : ∀ i, 0 ≤ w i) (h1 : ∀ i, 0 ≤ Tin i) (h2 : ∀ i, 0 ≤ Tout i)
    (hpos : 0 < ∑ i, w i * (Tin i + Tout i) ^ 2) :
    0 ≤ (∑ i, w i * (e * Tout i) * (Tin i + Tout i)) / ∑ i, w i * (Tin i + Tout i) ^ 2 ∧
    (∑ i, w i * (e * Tout i) * (Tin i + Tout i)) / ∑ i, w i * (Tin i + Tout i) ^ 2 ≤ e := by
  constructor
  · apply div_nonneg _ hpos.le
    exact sum_nonneg fun i _ => mul_nonneg (mul_nonneg (hw i) (mul_nonneg he (h2 i))) (add_nonneg (h1 i) (h2 i))
  · rw [div_le_iff₀ hpos, mul_sum]
    apply sum_le_sum
    intro i _
    have a := mul_nonneg (mul_nonneg (mul_nonneg (hw i) he) (h1 i)) (add_nonneg (h1 i) (h2 i))
    nlinarith [a]

/-- the pull of all points on a place y, softened by eps, plus the even pull k y of background and tide (k a linear map) -/
def pull {n : ℕ} (G eps : ℝ) (m : Fin n → ℝ) (x : Fin n → EuclideanSpace ℝ (Fin 3)) (k : EuclideanSpace ℝ (Fin 3) →ₗ[ℝ] EuclideanSpace ℝ (Fin 3)) (y : EuclideanSpace ℝ (Fin 3)) : EuclideanSpace ℝ (Fin 3) :=
  (∑ j, (G * m j / (Real.sqrt (‖x j - y‖ ^ 2 + eps ^ 2)) ^ 3) • (x j - y)) + k y

/-- 4. lengths times L, masses times L^3, softening times L: every pull is multiplied by L, at the same times -/
theorem rescaled_halo {n : ℕ} (G eps L : ℝ) (hL : 0 < L) (heps : 0 < eps) (m : Fin n → ℝ) (x : Fin n → EuclideanSpace ℝ (Fin 3)) (k : EuclideanSpace ℝ (Fin 3) →ₗ[ℝ] EuclideanSpace ℝ (Fin 3)) (y : EuclideanSpace ℝ (Fin 3)) :
    pull G (L * eps) (fun j => L ^ 3 * m j) (fun j => L • x j) k (L • y) = L • pull G eps m x k y := by
  unfold pull
  rw [smul_add, map_smul, smul_sum]
  congr 1
  apply sum_congr rfl
  intro j _
  have hn : ‖L • x j - L • y‖ ^ 2 + (L * eps) ^ 2 = L ^ 2 * (‖x j - y‖ ^ 2 + eps ^ 2) := by
    rw [← smul_sub, norm_smul, Real.norm_of_nonneg hL.le]; ring
  have hs : 0 < Real.sqrt (‖x j - y‖ ^ 2 + eps ^ 2) := Real.sqrt_pos.2 (by positivity)
  rw [hn, Real.sqrt_mul (by positivity), Real.sqrt_sq hL.le, ← smul_sub, smul_smul, smul_smul]
  congr 1
  field_simp

/-- 5. the pull used in the runs solves g^2/(a0 + g) = gN -/
theorem law_solves (a0 gN : ℝ) (ha : 0 < a0) (hg : 0 < gN) :
    let g := (gN + Real.sqrt (gN ^ 2 + 4 * gN * a0)) / 2
    0 < g ∧ g ^ 2 / (a0 + g) = gN := by
  intro g
  have hs := Real.sq_sqrt (show 0 ≤ gN ^ 2 + 4 * gN * a0 by positivity)
  have hp : 0 ≤ Real.sqrt (gN ^ 2 + 4 * gN * a0) := Real.sqrt_nonneg _
  have hg0 : 0 < g := by simp only [g]; linarith
  refine ⟨hg0, ?_⟩
  rw [div_eq_iff (by linarith)]
  simp only [g]
  nlinarith [hs]

/-- the law's pull at distance r of a galaxy of ordinary mass M -/
def lawPull (G a0 r M : ℝ) : ℝ := (G * M / r ^ 2 + Real.sqrt ((G * M / r ^ 2) ^ 2 + 4 * (G * M / r ^ 2) * a0)) / 2

/-- 6a. action = reaction: the cold element m is pulled with m g, so the galaxy is pulled with m g / M; over Newton's G m / r^2 that is 1 + a0/g -/
theorem pull_back_over_newton (G a0 r M m : ℝ) (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r) (hM : 0 < M) (hm : 0 < m) :
    (m * lawPull G a0 r M / M) / (G * m / r ^ 2) = 1 + a0 / lawPull G a0 r M := by
  have hN : 0 < G * M / r ^ 2 := by positivity
  obtain ⟨hg, he⟩ := law_solves a0 (G * M / r ^ 2) ha hN
  change 0 < lawPull G a0 r M at hg
  change lawPull G a0 r M ^ 2 / (a0 + lawPull G a0 r M) = G * M / r ^ 2 at he
  generalize lawPull G a0 r M = g at hg he ⊢
  have h1 : g ^ 2 * r ^ 2 = G * M * (a0 + g) := by
    rw [div_eq_div_iff (by linarith) (by positivity)] at he; exact he
  rw [div_div_eq_mul_div, div_eq_iff (by positivity)]
  field_simp
  nlinarith [h1]

/-- 6b. for every bound there is a galaxy mass below which the pull back of one cold element exceeds it -/
theorem light_galaxy_is_thrown (G a0 r m : ℝ) (hG : 0 < G) (ha : 0 < a0) (hr : 0 < r) (hm : 0 < m) (K : ℝ) (hK : 0 < K) :
    ∃ M0 > 0, ∀ M, 0 < M → M < M0 → K < m * lawPull G a0 r M / M := by
  refine ⟨m ^ 2 * G * a0 / (r ^ 2 * K ^ 2), by positivity, fun M hM hlt => ?_⟩
  have hN : 0 < G * M / r ^ 2 := by positivity
  have hlow : Real.sqrt (G * M / r ^ 2 * a0) ≤ lawPull G a0 r M := by
    have h2 : Real.sqrt (4 * (G * M / r ^ 2 * a0)) ≤ Real.sqrt ((G * M / r ^ 2) ^ 2 + 4 * (G * M / r ^ 2) * a0) :=
      Real.sqrt_le_sqrt (by nlinarith [sq_nonneg (G * M / r ^ 2)])
    have h3 : Real.sqrt (4 * (G * M / r ^ 2 * a0)) = 2 * Real.sqrt (G * M / r ^ 2 * a0) := by
      rw [Real.sqrt_mul (by norm_num), show (4:ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    unfold lawPull; linarith
  have hkey : K * M / m < Real.sqrt (G * M / r ^ 2 * a0) := by
    apply Real.lt_sqrt_of_sq_lt
    rw [lt_div_iff₀ (by positivity)] at hlt
    have : (K * M / m) ^ 2 = K ^ 2 * M ^ 2 / m ^ 2 := by ring
    rw [this, div_lt_iff₀ (by positivity)]
    have e : G * M / r ^ 2 * a0 * m ^ 2 = (m ^ 2 * G * a0) * M / r ^ 2 := by ring
    rw [e, lt_div_iff₀ (by positivity)]
    nlinarith [mul_lt_mul_of_pos_right hlt hM]
  rw [lt_div_iff₀ hM]
  have := lt_of_lt_of_le hkey hlow
  rw [div_lt_iff₀ hm] at this
  linarith

/-- 7a. an energy of galaxy and cold element that is unchanged when both are shifted by the same t: its two forces add up to zero -/
theorem forces_cancel {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (V : E × E → ℝ) (A : E × E →L[ℝ] ℝ) (p : E × E)
    (hV : HasFDerivAt V A p) (hs : ∀ (q : E × E) (t : E), V (q + (t, t)) = V q) (t : E) : A (t, 0) + A (0, t) = 0 := by
  have hline : HasDerivAt (fun s : ℝ => p + s • ((t, t) : E × E)) (t, t) 0 := by
    simpa using ((hasDerivAt_id (0:ℝ)).smul_const ((t, t) : E × E)).const_add p
  have hV' : HasFDerivAt V A (p + (0:ℝ) • ((t, t) : E × E)) := by simpa using hV
  have h1 : HasDerivAt (fun s : ℝ => V (p + s • ((t, t) : E × E))) (A (t, t)) 0 := hV'.comp_hasDerivAt (0:ℝ) hline
  have h2 : (fun s : ℝ => V (p + s • ((t, t) : E × E))) = fun _ => V p := by
    funext s; simpa using hs p (s • t)
  rw [h2] at h1
  have h3 := h1.unique (hasDerivAt_const (0:ℝ) (V p))
  rw [← map_add]; simpa using h3

/-- 7b. so the force m g on the cold element (law) and the force m gN on the galaxy (Newton) cannot both come from such an energy:
along the line u between them A(0,u) = -(m g) and A(u,0) = m gN would force g = gN, that is a0 = 0 -/
theorem no_one_sided_pull {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (V : E × E → ℝ) (A : E × E →L[ℝ] ℝ) (p : E × E)
    (hV : HasFDerivAt V A p) (hs : ∀ (q : E × E) (t : E), V (q + (t, t)) = V q) (u : E) (a0 g gN m : ℝ) (ha : 0 < a0) (hg : 0 < g) (hm : 0 < m)
    (law : g ^ 2 / (a0 + g) = gN) (cold : A (0, u) = -(m * g)) (back : A (u, 0) = m * gN) : False := by
  have h := forces_cancel V A p hV hs u
  rw [cold, back] at h
  have h1 : gN = g := by
    have : m * (gN - g) = 0 := by linarith
    rcases mul_eq_zero.1 this with h | h <;> linarith
  rw [h1, div_eq_iff (by linarith)] at law
  nlinarith [mul_pos ha hg]

end HFL5
#print axioms HFL5.constant_stretch
#print axioms HFL5.beyond_the_edge
#print axioms HFL5.round_inside_dilutes
#print axioms HFL5.rescaled_halo
#print axioms HFL5.law_solves
#print axioms HFL5.pull_back_over_newton
#print axioms HFL5.light_galaxy_is_thrown
#print axioms HFL5.forces_cancel
#print axioms HFL5.no_one_sided_pull
