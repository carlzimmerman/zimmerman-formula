/-
HFL5: what is proved about the test of halo shapes. Lean certifies that the conclusions follow from the premises written here;
it does not certify the simulations, the measured number or the theory. kappa = 1/2, 5.41 and L* are fitted.
1. a halo whose contours all have the same small stretch e gives Euclid's signal e times the template (`constant_stretch`)
2. a stretched part that ends at the edge R leaves only a tail that falls as r^-4 (`beyond_the_edge`)
3. a round inside can only dilute the stretch of what lies outside: the fitted number lies between 0 and e (`round_inside_dilutes`)
4. gravity has no scale: a halo grown once may be rescaled to any mass, background and tide included (`rescaled_halo`)
5. the law's pull used in the runs solves the law's equation (`law_solves`)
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

end HFL5
#print axioms HFL5.constant_stretch
#print axioms HFL5.beyond_the_edge
#print axioms HFL5.round_inside_dilutes
#print axioms HFL5.rescaled_halo
#print axioms HFL5.law_solves
