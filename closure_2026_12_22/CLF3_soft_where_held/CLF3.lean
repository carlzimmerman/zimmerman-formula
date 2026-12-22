import Mathlib

/-!
# CLF3: a clock that is soft where it is held and stiff where it falls: health, halo edge, and the ceiling no healthy key can beat

Lean certifies that the conclusions follow from the premises. It does not certify that nature uses form B.
Pull `u` in units of `a0`, `J'(u) = u²/(1+u)`, `H = J - η`, `H_u = J' + s`. Health (KYN1's lines): `0 < H_u/u < 1`, `0 < H_uu < 1`.

1. `law_slope`: `J'' = 1 - 1/(1+u)²`. `weak_ratio`, `weak_slope`: the first branch `s = θ u/(1+u)` is healthy for `0 < θ < 1`. `strong_slope`, `strong_ratio`: so is the second, `s = θ (J'(u₁) - J'(u))`. `ghost`: for `θ > 1` the first branch is not.
2. `charge`: on the law the charge inside `R` over the baryons is exactly `1/u`. `edge`: with charge `q` and baryons `m`, `R² = q (q + m)/m`.
3. `cap_weak`, `cap_strong`: whatever its shape, a healthy key has `s < u/(1+u)` and `s ≤ J'(u₁) - J'(u)`. `area_weak`, `area_strong`: antiderivatives of the two caps. `ceiling`: together they enclose exactly `u₁ - log(1+u₁) - u₁²/(2(1+u₁)²)`.
4. `far_tail`: `(x S)'' = x S` for `S = e^{-x}/x`, the field far from everything.
-/

open Real

namespace CLF3

theorem law_slope (u : ℝ) (hu : 0 ≤ u) : HasDerivAt (fun v => v ^ 2 / (1 + v)) (1 - 1 / (1 + u) ^ 2) u := by
  have h1 : (1 : ℝ) + u ≠ 0 := by positivity
  have h : HasDerivAt (fun v : ℝ => 1 + v) 1 u := (hasDerivAt_id' u).const_add 1
  have h2 : HasDerivAt (fun v : ℝ => v ^ 2) (2 * u) u := by simpa using hasDerivAt_pow 2 u
  exact (h2.div h h1).congr_deriv (by field_simp; ring)

theorem weak_ratio (u θ : ℝ) (hu : 0 < u) (h0 : 0 < θ) (h1 : θ < 1) :
    0 < (u ^ 2 / (1 + u) + θ * (u / (1 + u))) / u ∧ (u ^ 2 / (1 + u) + θ * (u / (1 + u))) / u < 1 := by
  have e : (u ^ 2 / (1 + u) + θ * (u / (1 + u))) / u = (u + θ) / (1 + u) := by field_simp
  rw [e]
  exact ⟨by positivity, by rw [div_lt_one (by positivity)]; linarith⟩

theorem weak_slope (u θ : ℝ) (hu : 0 ≤ u) (h0 : 0 < θ) (h1 : θ < 1) :
    0 < 1 - (1 - θ) / (1 + u) ^ 2 ∧ 1 - (1 - θ) / (1 + u) ^ 2 < 1 := by
  have h : (1 : ℝ) ≤ (1 + u) ^ 2 := by nlinarith
  have hp : (0 : ℝ) < (1 + u) ^ 2 := by positivity
  constructor
  · have : (1 - θ) / (1 + u) ^ 2 < 1 := by rw [div_lt_one hp]; linarith
    linarith
  · have : 0 < (1 - θ) / (1 + u) ^ 2 := div_pos (by linarith) hp
    linarith

theorem strong_slope (u θ : ℝ) (hu : 0 < u) (h0 : 0 < θ) (h1 : θ < 1) :
    0 < (1 - θ) * (1 - 1 / (1 + u) ^ 2) ∧ (1 - θ) * (1 - 1 / (1 + u) ^ 2) < 1 := by
  have hp : (1 : ℝ) < (1 + u) ^ 2 := by nlinarith
  have a : 1 / (1 + u) ^ 2 < 1 := by rw [div_lt_one (by positivity)]; exact hp
  have b : 0 < 1 / (1 + u) ^ 2 := by positivity
  exact ⟨mul_pos (by linarith) (by linarith), by nlinarith⟩

theorem strong_ratio (u θ s : ℝ) (hu : 0 < u) (h1 : θ < 1) (hs0 : 0 ≤ s) (hs : s ≤ θ * (u / (1 + u))) :
    0 < (u ^ 2 / (1 + u) + s) / u ∧ (u ^ 2 / (1 + u) + s) / u < 1 := by
  have a : 0 < u ^ 2 / (1 + u) := by positivity
  have b : 0 < u / (1 + u) := by positivity
  have c : u ^ 2 / (1 + u) + u / (1 + u) = u := by field_simp; ring
  refine ⟨div_pos (by linarith) hu, ?_⟩
  rw [div_lt_one hu]
  nlinarith

theorem ghost (u θ : ℝ) (hu : 0 ≤ u) (h1 : 1 < θ) : 1 < 1 - (1 - θ) / (1 + u) ^ 2 := by
  have : (1 - θ) / (1 + u) ^ 2 < 0 := div_neg_of_neg_of_pos (by linarith) (by positivity)
  linarith

theorem charge (u : ℝ) (hu : 0 < u) : (u - u ^ 2 / (1 + u)) / (u ^ 2 / (1 + u)) = 1 / u := by
  field_simp
  ring

theorem edge (R m q u : ℝ) (hR : 0 < R) (_hm : 0 < m) (hu : 0 < u) (hq : q = m / u) (law : u ^ 2 / (1 + u) = m / R ^ 2) :
    R ^ 2 = q * (q + m) / m := by
  have h1 : (1 : ℝ) + u ≠ 0 := by positivity
  rw [div_eq_div_iff h1 (by positivity)] at law
  subst hq
  field_simp
  nlinarith

theorem cap_weak (u s Hu : ℝ) (hu : 0 < u) (hH : Hu = u ^ 2 / (1 + u) + s) (health : Hu < u) : s < u / (1 + u) := by
  have c : u ^ 2 / (1 + u) + u / (1 + u) = u := by field_simp; ring
  linarith

theorem cap_strong (Hu : ℝ → ℝ) (s : ℝ → ℝ) (u u₁ : ℝ) (h : u ≤ u₁) (hH : ∀ v, Hu v = v ^ 2 / (1 + v) + s v) (h1 : s u₁ = 0)
    (health : Monotone Hu) : s u ≤ u₁ ^ 2 / (1 + u₁) - u ^ 2 / (1 + u) := by
  have := health h
  rw [hH, hH, h1] at this
  linarith

theorem area_weak (u : ℝ) (hu : 0 ≤ u) : HasDerivAt (fun v => v - log (1 + v)) (u / (1 + u)) u := by
  have h1 : (1 : ℝ) + u ≠ 0 := by positivity
  have h : HasDerivAt (fun v : ℝ => 1 + v) 1 u := (hasDerivAt_id' u).const_add 1
  exact ((hasDerivAt_id' u).sub (h.log h1)).congr_deriv (by field_simp; ring)

theorem area_strong (c u : ℝ) (hu : 0 ≤ u) : HasDerivAt (fun v => c * v - (v ^ 2 / 2 - v + log (1 + v))) (c - u ^ 2 / (1 + u)) u := by
  have h1 : (1 : ℝ) + u ≠ 0 := by positivity
  have h : HasDerivAt (fun v : ℝ => 1 + v) 1 u := (hasDerivAt_id' u).const_add 1
  have h2 : HasDerivAt (fun v : ℝ => v ^ 2) (2 * u) u := by simpa using hasDerivAt_pow 2 u
  have h3 : HasDerivAt (fun v : ℝ => c * v) (c * 1) u := (hasDerivAt_id' u).const_mul c
  exact (h3.sub (((h2.div_const 2).sub (hasDerivAt_id' u)).add (h.log h1))).congr_deriv (by field_simp; ring)

theorem ceiling (a X : ℝ) (ha : 0 < a) (hX : X = a ^ 2 / (1 + a)) :
    (X - log (1 + X)) + ((a ^ 2 / (1 + a) * a - (a ^ 2 / 2 - a + log (1 + a))) - (a ^ 2 / (1 + a) * X - (X ^ 2 / 2 - X + log (1 + X))))
      = a - log (1 + a) - a ^ 2 / (2 * (1 + a) ^ 2) := by
  have h1 : (1 : ℝ) + a ≠ 0 := by positivity
  have e : X + (a ^ 2 / (1 + a) * a - (a ^ 2 / 2 - a)) - (a ^ 2 / (1 + a) * X - (X ^ 2 / 2 - X)) = a - a ^ 2 / (2 * (1 + a) ^ 2) := by
    rw [hX]; field_simp; ring
  linarith

theorem far_tail (x : ℝ) : HasDerivAt (fun y => -exp (-y)) (exp (-x)) x := by
  have h : HasDerivAt (fun y : ℝ => -y) (-1) x := (hasDerivAt_id' x).neg
  exact (h.exp.neg).congr_deriv (by ring)

end CLF3

#print axioms CLF3.law_slope
#print axioms CLF3.weak_ratio
#print axioms CLF3.weak_slope
#print axioms CLF3.strong_slope
#print axioms CLF3.strong_ratio
#print axioms CLF3.ghost
#print axioms CLF3.charge
#print axioms CLF3.edge
#print axioms CLF3.cap_weak
#print axioms CLF3.cap_strong
#print axioms CLF3.area_weak
#print axioms CLF3.area_strong
#print axioms CLF3.ceiling
#print axioms CLF3.far_tail
