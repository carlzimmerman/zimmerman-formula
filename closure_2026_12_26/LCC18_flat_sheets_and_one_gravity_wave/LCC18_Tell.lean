import LCC18_First
import LCC15_First
/-! THE UNEVEN GROWTH IS TOLD BY THE MOVING DATA, a wave let in: by the drift's equation, matter's momenta and places, the wave's beat times its slope, and one number tell it at every height. -/
open MeasureTheory Set Filter Topology
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15
variable {ι : Type*} {k : ℕ} {l : Filter ι} {e : ι → ℝ}
/-- two uneven growths q whose slopes are told by momenta w at the places X and by g, the beat times the slope of the wave -/
theorem tell {A c : ℝ} (hA : 0 < A) {m : Fin k → ℝ → ℝ} (m0 : ∀ j q, 0 ≤ m j q) (mc : ∀ j, Continuous (m j)) {X1 X2 w1 w2 : ι → Fin k → ℝ → ℝ} {q1 q2 g1 g2 : ι → ℝ → ℝ}
    (cX1 : ∀ i j, Continuous (X1 i j)) (cX2 : ∀ i j, Continuous (X2 i j)) (cw1 : ∀ i j, Continuous (w1 i j)) (cw2 : ∀ i j, Continuous (w2 i j)) (cq1 : ∀ i, Continuous (q1 i)) (cq2 : ∀ i, Continuous (q2 i))
    (pq1 : ∀ i, Function.Periodic (q1 i) A) (pq2 : ∀ i, Function.Periodic (q2 i) A) (cg1 : ∀ i, Continuous (g1 i)) (cg2 : ∀ i, Continuous (g2 i))
    (d1 : ∀ i φ φ', Tst A φ φ' → Rd A (fun x => q1 i x * φ' x) = c * (∑ j, Rd A fun q => m j q * w1 i j q * φ (X1 i j q)) - Rd A fun x => g1 i x * φ x)
    (d2 : ∀ i φ φ', Tst A φ φ' → Rd A (fun x => q2 i x * φ' x) = c * (∑ j, Rd A fun q => m j q * w2 i j q * φ (X2 i j q)) - Rd A fun x => g2 i x * φ x)
    (bw : Bd l fun i (p : Bit m) => w1 i p.1.1 p.1.2) (dX : Od l e fun i (p : Bit m) => X2 i p.1.1 p.1.2 - X1 i p.1.1 p.1.2) (dw : Od l e fun i (p : Bit m) => w2 i p.1.1 p.1.2 - w1 i p.1.1 p.1.2)
    (dg : Od l e fun i x => g2 i x - g1 i x) (dn : ∃ R, 0 ≤ R ∧ ∀ᶠ i in l, ∀ φ φ', Tst A φ φ' → (∀ x, 0 ≤ φ x) → ∑ j, Rd A (fun q => m j q * φ (X1 i j q)) ≤ R * Rd A φ)
    (hQ : On l e fun i => Rd A (q2 i) - Rd A (q1 i)) : Od l e fun i x => q2 i x - q1 i x := by
  have w1' : Wk A l e fun i φ _ => Mat A m (fun j q => w2 i j q - w1 i j q) (X2 i) φ := .mat hA.le m0 mc dw
  have w2' := Wk.move hA.le m0 mc (R := w1) cw1 cX1 cX2 bw dX dn
  have w3 : Wk A l e fun i φ φ' => c * (Mat A m (fun j q => w2 i j q - w1 i j q) (X2 i) φ + (Mat A m (w1 i) (X2 i) φ - Mat A m (w1 i) (X1 i) φ)) := by
    obtain ⟨C, C0, h⟩ := w1'.add w2'
    refine ⟨|c| * C, by positivity, h.mono fun i hi φ φ' M T S => ?_⟩
    rw [abs_mul]; exact (mul_le_mul_of_nonneg_left (hi φ φ' M T S) (abs_nonneg _)).trans_eq (by ring)
  have w5 : Wk A l e fun i φ φ' => Lin A (fun x => g2 i x - g1 i x) (fun _ => 0) φ φ' := .lin hA.le (fun i => (cg2 i).sub (cg1 i)) (fun _ => continuous_const) (dg.o1 hA.le) ⟨0, le_rfl, .of_forall fun i x => by simp⟩
  have w4 : Wk A l e fun i _ φ' => Rd A fun x => (q2 i x - q1 i x) * φ' x := (w3.sub w5).congr fun i φ φ' T => by
    have c1 := cq1 i; have c2 := cq2 i; have c' := T.c; have cφ := T.cont; have e1 := cg1 i; have e2 := cg2 i
    rw [show (fun x => (q2 i x - q1 i x) * φ' x) = fun x => q2 i x * φ' x - q1 i x * φ' x from funext fun x => by ring, Rd_sub (by fun_prop) (by fun_prop), d2 i φ φ' T, d1 i φ φ' T]
    have a : Lin A (fun x => g2 i x - g1 i x) (fun _ => 0) φ φ' = Rd A (fun x => g2 i x * φ x) - Rd A fun x => g1 i x * φ x := by
      unfold Lin; rw [← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun x => by ring
    have b : ∀ j, Rd A (fun q => m j q * (w2 i j q - w1 i j q) * φ (X2 i j q)) = Rd A (fun q => m j q * w2 i j q * φ (X2 i j q)) - Rd A fun q => m j q * w1 i j q * φ (X2 i j q) := fun j => by
      have := mc j; have := cw1 i j; have := cw2 i j; have := cX2 i j
      rw [← Rd_sub (by fun_prop) (by fun_prop)]; exact Rd_congr fun q => by ring
    rw [a]; unfold Mat
    simp only [b, Finset.sum_sub_distrib]; ring
  have os := w4.osc hA (ρ := fun i x => q2 i x - q1 i x) (fun i => (cq2 i).sub (cq1 i)) (fun i x => by simp only [pq2 i x, pq1 i x])
  refine Od.of_osc hA (a := fun _ _ => 1) (fun i => (cq2 i).sub (cq1 i)) (fun _ => continuous_const) os (.const one_pos) (hQ.congr fun i => ?_)
  show _ = Rd A fun x => (1 : ℝ) * (q2 i x - q1 i x)
  simp only [one_mul]; rw [Rd_sub (cq2 i) (cq1 i)]
/-- energy and clock read uneven growth and beat as one: that moves no more than both -/
lemma eff_le (a b p r : ℝ) : |√(a ^ 2 + p ^ 2 / 3) - √(b ^ 2 + r ^ 2 / 3)| ≤ |a - b| + |p - r| := by
  have key : ∀ a b p r : ℝ, √(a ^ 2 + p ^ 2 / 3) - √(b ^ 2 + r ^ 2 / 3) ≤ |a - b| + |p - r| := fun a b p r => by
    have n := Real.sqrt_nonneg (b ^ 2 + r ^ 2 / 3)
    have s := Real.sq_sqrt (show 0 ≤ b ^ 2 + r ^ 2 / 3 by positivity)
    have b1 : |b| ≤ √(b ^ 2 + r ^ 2 / 3) := Real.abs_le_sqrt (by linarith [sq_nonneg r])
    have r1 : |r| ≤ 3 * √(b ^ 2 + r ^ 2 / 3) := by
      have : |r / 3| ≤ √(b ^ 2 + r ^ 2 / 3) := Real.abs_le_sqrt (by nlinarith [sq_nonneg r, sq_nonneg b])
      rw [abs_div, abs_of_pos (by norm_num : (0 : ℝ) < 3)] at this; linarith
    rw [sub_le_iff_le_add]
    refine Real.sqrt_le_iff.2 ⟨by positivity, ?_⟩
    have x1 : a ^ 2 ≤ (|a - b| + |b|) ^ 2 := by rw [← sq_abs a]; exact pow_le_pow_left₀ (abs_nonneg _) (by have := abs_sub_abs_le_abs_sub a b; linarith) 2
    have x2 : p ^ 2 ≤ (|p - r| + |r|) ^ 2 := by rw [← sq_abs p]; exact pow_le_pow_left₀ (abs_nonneg _) (by have := abs_sub_abs_le_abs_sub p r; linarith) 2
    have y1 := abs_nonneg (a - b); have y2 := abs_nonneg (p - r); have y3 := sq_abs b; have y4 := sq_abs r
    nlinarith [mul_le_mul_of_nonneg_left b1 y1, mul_le_mul_of_nonneg_left r1 y2, mul_nonneg y1 y2]
  have h2 := key b a r p
  rw [abs_sub_comm b a, abs_sub_comm r p] at h2
  rw [abs_le]; constructor <;> linarith [key a b p r]
/-- small differences of both make a small one of that -/
lemma od_eff {q1 q2 z1 z2 : ι → ℝ → ℝ} (hq : Od l e fun i x => q2 i x - q1 i x) (hz : Od l e fun i x => z2 i x - z1 i x) : Od l e fun i x => √(q2 i x ^ 2 + z2 i x ^ 2 / 3) - √(q1 i x ^ 2 + z1 i x ^ 2 / 3) := by
  obtain ⟨C, C0, hq⟩ := hq; obtain ⟨C', C0', hz⟩ := hz
  refine ⟨C + C', by positivity, ?_⟩
  filter_upwards [hq, hz] with i a b x
  have := a x; have := b x
  rw [add_mul]; exact (eff_le _ _ _ _).trans (by linarith)
end LCC18
