import SOB1.PoissonC2
import Mathlib.Analysis.PSeries

/-!
# SOB1.Lattice — A2 stage R1-T5: sine-scale H^s data with s > d/2 have absolutely summable coefficients

The lattice sum sum_k lambda_k^(-s) is finite for s > d/2 (d = n + 1): lambda_k >= (pi/Ls)^2 kk_m^2 for every
coordinate m, so lambda_k^(-s) = prod_m lambda_k^(-s/d) <= C prod_m kk_m^(-2s/d), a product of p-series with
p = 2s/d > 1. Then |c| <= (lambda^s c^2 + lambda^(-s))/2.
-/

open MeasureTheory Real Set Filter

namespace SOB1

/-- products of a nonnegative summable sequence over the tuples Fin m -> N are summable -/
theorem summable_pi_prod (g : ℕ → ℝ) (hg : Summable g) (h0 : 0 ≤ g) :
    ∀ m : ℕ, Summable fun k : Fin m → ℕ => ∏ i, g (k i)
  | 0 => Summable.of_finite
  | m + 1 => by
      have ih := summable_pi_prod g hg h0 m
      have hp := hg.mul_of_nonneg ih h0 fun k => Finset.prod_nonneg fun i _ => h0 _
      refine (Fin.consEquiv fun _ : Fin (m + 1) => ℕ).summable_iff.1 ?_
      refine hp.congr fun x => ?_
      simp [Fin.consEquiv, Fin.prod_univ_succ]

namespace Box

variable {n : ℕ} (B : Box n)

noncomputable def Ls : ℝ := ∑ m, B.L m

theorem L_le_Ls (m : Fin (n + 1)) : B.L m ≤ B.Ls :=
  Finset.single_le_sum (f := B.L) (fun j _ => (B.L_pos j).le) (Finset.mem_univ m)

theorem Ls_pos : 0 < B.Ls := lt_of_lt_of_le (B.L_pos 0) (B.L_le_Ls 0)

theorem kk_pos (k : Mode n) (m : Fin (n + 1)) : (0 : ℝ) < kk k m := by
  unfold kk; positivity

theorem lam_ge_coord (k : Mode n) (m : Fin (n + 1)) : (π / B.Ls) ^ 2 * (kk k m : ℝ) ^ 2 ≤ B.lam k := by
  unfold lam
  have h1 : ((kk k m : ℝ) / B.L m) ^ 2 ≤ ∑ i, ((kk k i : ℝ) / B.L i) ^ 2 :=
    Finset.single_le_sum (f := fun i => ((kk k i : ℝ) / B.L i) ^ 2) (fun _ _ => sq_nonneg _)
      (Finset.mem_univ m)
  have h2 : (kk k m : ℝ) / B.Ls ≤ (kk k m : ℝ) / B.L m :=
    div_le_div_of_nonneg_left (kk_pos k m).le (B.L_pos m) (B.L_le_Ls m)
  have h3 : ((kk k m : ℝ) / B.Ls) ^ 2 ≤ ((kk k m : ℝ) / B.L m) ^ 2 :=
    pow_le_pow_left₀ (div_nonneg (kk_pos k m).le B.Ls_pos.le) h2 2
  have hp := sq_nonneg π
  calc (π / B.Ls) ^ 2 * (kk k m : ℝ) ^ 2 = π ^ 2 * ((kk k m : ℝ) / B.Ls) ^ 2 := by ring
    _ ≤ π ^ 2 * ∑ i, ((kk k i : ℝ) / B.L i) ^ 2 := mul_le_mul_of_nonneg_left (h3.trans h1) hp

/-- the lattice sum: sum_k lambda_k^(-s) < infinity for s > d/2 -/
theorem lattice_summable (s : ℝ) (hs : ((n : ℝ) + 1) / 2 < s) : Summable fun k => B.lam k ^ (-s) := by
  set d : ℝ := (n : ℝ) + 1
  have hd : 0 < d := by positivity
  set t : ℝ := s / d
  have ht : 0 < t := div_pos (by linarith [div_pos hd two_pos]) hd
  set c : ℝ := (π / B.Ls) ^ 2
  have hc : 0 < c := by have := B.Ls_pos; have := Real.pi_pos; positivity
  set g : ℕ → ℝ := fun j => c ^ (-t) * ((j + 1 : ℕ) : ℝ) ^ (-(2 * t))
  have hp : 1 < 2 * t := by
    rw [show 2 * t = s / (d / 2) by simp only [t]; field_simp]
    rw [lt_div_iff₀ (by positivity)]; linarith
  have hg : Summable g := by
    have h1 := (Real.summable_nat_rpow_inv.2 hp)
    have h2 := (summable_nat_add_iff 1).2 h1
    refine (h2.mul_left (c ^ (-t))).congr fun j => ?_
    simp only [g, Real.rpow_neg (Nat.cast_nonneg _)]
  have hg0 : 0 ≤ g := fun j => by
    simp only [g]; exact mul_nonneg (Real.rpow_nonneg hc.le _) (Real.rpow_nonneg (Nat.cast_nonneg _) _)
  refine Summable.of_nonneg_of_le (fun k => Real.rpow_nonneg (B.lam_pos k).le _) (fun k => ?_)
    (summable_pi_prod g hg hg0 (n + 1))
  have hl := B.lam_pos k
  have e : B.lam k ^ (-s) = ∏ _m : Fin (n + 1), B.lam k ^ (-t) := by
    rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin, ← Real.rpow_mul_natCast hl.le]
    congr 1; simp only [t, d]; push_cast; field_simp
  rw [e]
  refine Finset.prod_le_prod (fun _ _ => Real.rpow_nonneg hl.le _) fun m _ => ?_
  have hk := kk_pos k m
  have h1 : B.lam k ^ (-t) ≤ (c * (kk k m : ℝ) ^ 2) ^ (-t) :=
    Real.rpow_le_rpow_of_nonpos (by positivity) (B.lam_ge_coord k m) (by linarith)
  refine h1.trans (le_of_eq ?_)
  simp only [g, kk]
  rw [Real.mul_rpow hc.le (sq_nonneg _), ← Real.rpow_natCast, ← Real.rpow_mul (by positivity)]
  push_cast; ring_nf

/-- R1-T5 -/
theorem abs_summable_of_sobolev (f : B.L2Q) (s : ℝ) (hs : ((n : ℝ) + 1) / 2 < s)
    (h : Summable fun k => B.lam k ^ s * B.cf2 f k ^ 2) : Summable fun k => |B.cf2 f k| := by
  refine Summable.of_nonneg_of_le (fun _ => abs_nonneg _) (fun k => ?_)
    ((h.add (B.lattice_summable s hs)).div_const 2)
  have hl := B.lam_pos k
  set a := B.lam k ^ s
  have ha : 0 < a := Real.rpow_pos_of_pos hl s
  rw [Real.rpow_neg hl.le]
  change |B.cf2 f k| ≤ (a * B.cf2 f k ^ 2 + a⁻¹) / 2
  rw [le_div_iff₀ two_pos]
  have h1 : a * (|B.cf2 f k| * 2) ≤ a * (a * B.cf2 f k ^ 2 + a⁻¹) := by
    rw [mul_add, ← mul_assoc, mul_inv_cancel₀ ha.ne', ← sq_abs (B.cf2 f k)]
    nlinarith [sq_nonneg (a * |B.cf2 f k| - 1)]
  exact le_of_mul_le_mul_left h1 ha

/-- R1, end to end: sine-scale H^s data with s > d/2 give a classical C^2 solution -/
theorem poisson_C2_of_sobolev (f : B.L2Q) (s : ℝ) (hs : ((n : ℝ) + 1) / 2 < s)
    (h : Summable fun k => B.lam k ^ s * B.cf2 f k ^ 2) :
    ∃ ut ft : Pt n → ℝ, ContDiff ℝ 2 ut ∧ Continuous ft ∧
      (B.U (B.poissonSol f) : Pt n → ℝ) =ᵐ[B.μ] ut ∧ (f : Pt n → ℝ) =ᵐ[B.μ] ft ∧
      (∀ x i, x i = 0 ∨ x i = B.L i → ut x = 0) ∧
      ∀ x, ∑ i, ELV1.D3.pdi (ELV1.D3.pdi ut i) i x = ft x :=
  B.poisson_C2 f (B.abs_summable_of_sobolev f s hs h)

end Box

end SOB1
