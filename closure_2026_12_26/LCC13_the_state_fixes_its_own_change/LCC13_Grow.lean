import LCC13_Jet
import LCC13_Conf
/-! Gravity's part of the action when all lengths of the slice change by one factor that may differ from place to place. -/
open Set Filter Topology
namespace LCC13
open LCC1 LCC2 LCC3
open LCC10 hiding Same Bump

/-- the derivative of a polynomial in functions, by hand -/
lemma root_scaled {h : Shape} {u : ℝ} (hu : 0 < u) : √(Matrix.of fun i j => u * h i j).det = √u ^ 3 * √(Matrix.of h).det := by
  have e : (Matrix.of fun i j => u * h i j) = u • Matrix.of h := rfl
  rw [e, Matrix.det_smul, Fintype.card_fin, Real.sqrt_mul (by positivity)]
  congr 1
  rw [Real.sqrt_eq_iff_mul_self_eq (by positivity) (by positivity)]
  have := Real.mul_self_sqrt hu.le
  calc u ^ 3 = (√u * √u) ^ 3 := by rw [this]
    _ = √u ^ 3 * √u ^ 3 := by ring
lemma qi_scaled {h : Shape} (hd : 0 < (Matrix.of h).det) {u : ℝ} (hu : 0 < u) : qi (fun i j => u * h i j) = fun i j => u⁻¹ * qi h i j := by
  have H : (Matrix.of fun i j => u * h i j) * (u⁻¹ • (Matrix.of h)⁻¹) = 1 := by
    show (u • Matrix.of h) * (u⁻¹ • (Matrix.of h)⁻¹) = 1
    rw [Matrix.smul_mul, Matrix.mul_smul, smul_smul, mul_inv_cancel₀ hu.ne', one_smul, Matrix.mul_nonsing_inv _ (isUnit_iff_ne_zero.2 hd.ne')]
  funext i j; unfold qi; rw [Matrix.inv_eq_right_inv H]; rfl

section
variable {h : Shape} (hd : 0 < (Matrix.of h).det) (hs : ∀ i j, h i j = h j i) {s : Fin 4 → Shape} (ss : ∀ c i j, s c i j = s c j i) (Lam : ℝ) {N : ℝ} (hN : N ≠ 0) (n : Fin 3 → ℝ) (ς ψ : ℝ) (f : Fin 4 → ℝ)
include hd hs ss
/-- gravity's part, all lengths changed -/
lemma grav_scaled (r : ℝ) (hu : 0 < 1 + r * ψ) :
    Grav Lam N n (h + r • fun i j => ψ * h i j) (s + r • fun c i j => ψ * s c i j + f c * h i j) ς =
      √(1 + r * ψ) ^ 3 * √(Matrix.of h).det / N * ((∑ i, ∑ j, up (qi h) (fun i j => s 0 i j / 2) i j * up (qi h) (fun i j => s 0 i j / 2) j i) + r / (1 + r * ψ) * f 0 * (∑ i, up (qi h) (fun i j => s 0 i j / 2) i i) + 3 / 4 * (r / (1 + r * ψ) * f 0) ^ 2
          - (∑ i, up (qi h) (fun i j => s 0 i j / 2) i i + 3 / 2 * (r / (1 + r * ψ) * f 0)) ^ 2)
        + (4 * (∑ i, up (qi h) (fun i j => s 0 i j / 2) i i + 3 / 2 * (r / (1 + r * ψ) * f 0)) * ς - 6 * ς ^ 2 / (√(1 + r * ψ) ^ 3 * √(Matrix.of h).det)) / N
        + √(1 + r * ψ) ^ 3 * √(Matrix.of h).det * (N * ((1 + r * ψ)⁻¹ * (L3 (qi h) s + r / (1 + r * ψ) * (-(∑ k : Fin 3, f k.succ * Fl (qi h) s k) / 2) + (r / (1 + r * ψ)) ^ 2 * two (qi h) (gain h (qi h) fun m => f m.succ) (gain h (qi h) fun m => f m.succ)))
          - (1 + r * ψ)⁻¹ * (∑ i, n i * Fl (qi h) s i - r / (1 + r * ψ) * (2 * ∑ i, n i * ∑ l : Fin 3, qi h i l * f l.succ)))
        - 2 * Lam * N * (√(1 + r * ψ) ^ 3 * √(Matrix.of h).det) := by
  set u := 1 + r * ψ with hu'
  set b := r / u with hb
  have ub : u * b = r := by rw [hb]; field_simp
  have H : ∀ i j, ∑ l, h i l * qi h l j = if i = j then 1 else 0 := fun i j => by rw [Fin.sum_univ_three]; exact (qi_inv hd).at i j
  have qs : ∀ i j, qi h i j = qi h j i := qi_symm hs
  have e1 : (h + r • fun i j => ψ * h i j) = fun i j => u * h i j := by funext i j; simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul, hu']; ring
  have e2 : (s + r • fun c i j => ψ * s c i j + f c * h i j) = fun c i j => u * (s c i j + b * (f c * h i j)) := by
    funext c i j; simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    have : u * (s c i j + b * (f c * h i j)) = u * s c i j + (u * b) * (f c * h i j) := by ring
    rw [this, ub, hu']; ring
  have U : ∀ i j, up (qi fun i j => u * h i j) (fun i j => u * (s 0 i j + b * (f 0 * h i j)) / 2) i j = up (qi h) (fun i j => s 0 i j / 2) i j + b * f 0 / 2 * if i = j then 1 else 0 := fun i j => by
    have Q : ∑ l, qi h i l * h l j = if i = j then 1 else 0 := by
      rw [show (if i = j then (1 : ℝ) else 0) = if j = i then 1 else 0 by simp only [eq_comm], ← H j i]
      exact Finset.sum_congr rfl fun l _ => by rw [qs i l, hs l j]; ring
    rw [qi_scaled hd hu, ← Q]; unfold up; simp only [Fin.sum_univ_three]; field_simp; ring
  unfold Grav
  rw [e1, e2]; simp only [U]
  rw [root_scaled hu, qi_scaled hd hu, L3_scale, L3_conf H hs qs s ss f b]
  simp only [Fl_scale, Fl_conf H hs qs s f b]
  have x1 : u⁻¹ ^ 3 * u ^ 2 = u⁻¹ := by field_simp
  have x2 : u⁻¹ ^ 2 * u = u⁻¹ := by field_simp
  rw [x1, x2]
  simp only [Fin.sum_univ_three]; simp; ring
include hN
/-- its first change -/
theorem grav_oneway : HasDerivAt (fun r : ℝ => Grav Lam N n (h + r • fun i j => ψ * h i j) (s + r • fun c i j => ψ * s c i j + f c * h i j) ς)
    (√(Matrix.of h).det / N * (3 / 2 * ψ * (∑ i, ∑ j, up (qi h) (fun i j => s 0 i j / 2) i j * up (qi h) (fun i j => s 0 i j / 2) j i - (∑ i, up (qi h) (fun i j => s 0 i j / 2) i i) ^ 2) - 2 * (∑ i, up (qi h) (fun i j => s 0 i j / 2) i i) * f 0)
      + (6 * f 0 * ς + 9 * ψ * ς ^ 2 / √(Matrix.of h).det) / N
      + √(Matrix.of h).det * (1 / 2 * (N * ψ * L3 (qi h) s - ∑ i : Fin 3, (ψ * n i + N * f i.succ) * Fl (qi h) s i) + 2 * ∑ i, n i * ∑ l : Fin 3, qi h i l * f l.succ) - 3 * Lam * N * ψ * √(Matrix.of h).det) 0 := by
  have R := (Real.sqrt_pos.2 hd).ne'
  have near : ∀ᶠ r : ℝ in 𝓝 0, 0 < 1 + r * ψ := by
    have : ContinuousAt (fun r : ℝ => 1 + r * ψ) 0 := by fun_prop
    exact this.eventually_const_lt (by simp)
  refine HasDerivAt.congr_of_eventuallyEq ?_ (near.mono fun r hr => grav_scaled hd hs ss Lam n ς ψ f r hr)
  have hu : HasDerivAt (fun r : ℝ => 1 + r * ψ) ψ 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).mul_const ψ).const_add 1
  have c1 : HasDerivAt (fun r : ℝ => √(1 + r * ψ)) (ψ / 2) 0 := by have := hu.sqrt (by simp); simpa using this
  have c3 : HasDerivAt (fun r : ℝ => √(1 + r * ψ) ^ 3) (3 / 2 * ψ) 0 := (c1.fun_pow 3).congr_deriv (by simp; ring)
  have iu : HasDerivAt (fun r : ℝ => (1 + r * ψ)⁻¹) (-ψ) 0 := (hu.fun_inv (by simp)).congr_deriv (by simp)
  have bu : HasDerivAt (fun r : ℝ => r / (1 + r * ψ)) 1 0 := ((hasDerivAt_id' (0 : ℝ)).fun_div hu (by simp)).congr_deriv (by simp)
  generalize √(Matrix.of h).det = R0 at *
  generalize (∑ i, ∑ j, up (qi h) (fun i j => s 0 i j / 2) i j * up (qi h) (fun i j => s 0 i j / 2) j i) = E
  generalize (∑ i, up (qi h) (fun i j => s 0 i j / 2) i i) = T
  generalize two (qi h) (gain h (qi h) fun m => f m.succ) (gain h (qi h) fun m => f m.succ) = l2
  have bf := bu.mul_const (f 0)
  have s0 : HasDerivAt (fun r : ℝ => √(1 + r * ψ) ^ 3 * R0) (3 / 2 * ψ * R0) 0 := c3.mul_const R0
  have p1 := (s0.div_const N).fun_mul ((((bf.mul_const T).const_add E).fun_add ((bf.fun_pow 2).const_mul (3 / 4))).fun_sub (((bf.const_mul (3 / 2)).const_add T).fun_pow 2))
  have p2 := ((((bf.const_mul (3 / 2)).const_add T).const_mul 4).mul_const ς).fun_sub ((hasDerivAt_const (0 : ℝ) (6 * ς ^ 2)).fun_div s0 (by simpa using R)) |>.div_const N
  have p3 := s0.fun_mul (((iu.fun_mul (((bu.mul_const (-(∑ k : Fin 3, f k.succ * Fl (qi h) s k) / 2)).const_add (L3 (qi h) s)).fun_add ((bu.fun_pow 2).mul_const l2))).const_mul N).fun_sub
    (iu.fun_mul ((bu.mul_const (2 * ∑ i, n i * ∑ l : Fin 3, qi h i l * f l.succ)).const_sub (∑ i, n i * Fl (qi h) s i))))
  have p4 := s0.const_mul (2 * Lam * N)
  refine (((p1.fun_add p2).fun_add p3).fun_sub p4).congr_deriv ?_
  simp only [Fin.sum_univ_three]; simp; field_simp; ring
end
end LCC13
