import LCC15_Coer1
/-! LCC15's two estimates for sums once round a circle (LCC15_Coer1), once more, with numbers that do for many slices at once: they depend on the bounds alone and not on the slice. Nothing of physics in here. -/
open MeasureTheory Set Filter Topology
namespace LCC19.Cores
open LCC15 LCC15.Coer
variable {A : ℝ} (hA : 0 < A)
include hA
/-- the clock's estimate, alike for all slices within the same bounds -/
theorem clock_all {κ1 c1 lo hi d C v1 p1 p2 : ℝ} (l0 : 0 < lo) (hi0 : 0 < hi) (v10 : 0 < v1) (p10 : 0 < p1) (p20 : 0 ≤ p2) (c0 : 0 < c1) (thin : κ1 ^ 2 * hi * (C * d) ^ 2 < 8 * lo ^ 2 * c1) :
    ∃ c0 > 0, ∃ C0, 0 ≤ C0 ∧ ∀ (v p N Y : ℝ → ℝ) (κ c : ℝ), Continuous v → Continuous p → Continuous N → Continuous Y → (∀ x, v1 ≤ v x) → (∀ x, p1 ≤ p x) → (∀ x, p x ≤ p2) →
      (∀ x, lo ≤ N x) → (∀ x, N x ≤ hi) → (∀ x, |Y x| ≤ d) → |κ| ≤ κ1 → c1 ≤ c →
      (∀ f f' : ℝ → ℝ, Tst A f f' → Rd A (fun x => v x * f x) = 0 → Rd A (fun x => v x * f x ^ 2) ≤ C ^ 2 * Rd A fun x => p x * f' x ^ 2) →
      ∀ u u' f f' : ℝ → ℝ, Tst A u u' → Tst A f f' → Rd A (fun x => v x * f x) = 0 →
      c0 * Rd A (fun x => u x ^ 2 + u' x ^ 2) ≤ 2 * Rd A (fun x => p x * N x ^ 2 * u' x ^ 2) + c * Rd A (fun x => v x * N x * u x ^ 2)
        - κ * Rd A (fun x => v x * N x * u x * f x) + C0 * Rd A fun x => (f' x - Y x * u' x) ^ 2 := by
  -- numbers
  set T := κ1 ^ 2 * hi * (C * d) ^ 2 with hT
  have T0 : 0 ≤ T := by positivity
  set α := (T / (8 * lo ^ 2) + c1) / 2 with hα
  have Tl : T / (8 * lo ^ 2) < c1 := by rw [div_lt_iff₀ (by positivity)]; linarith
  have α0 : 0 < α := by have : 0 ≤ T / (8 * lo ^ 2) := by positivity
                        linarith
  have α1 : α < c1 := by linarith
  have α2 : T / (4 * α) < 2 * lo ^ 2 := by
    have : T / (8 * lo ^ 2) < α := by linarith
    rw [div_lt_iff₀ (by positivity)] at this ⊢; linarith
  set s := T / (4 * α) with hs
  have s0 : 0 ≤ s := by positivity
  set δ := (2 * lo ^ 2 - s) / (2 * (s + 1)) with hδ
  have δ0 : 0 < δ := div_pos (by linarith) (by linarith)
  have δ1 : δ * (2 * (s + 1)) = 2 * lo ^ 2 - s := div_mul_cancel₀ _ (by positivity)
  set m := 2 * lo ^ 2 - s * (1 + δ) with hm
  have m0 : 0 < m := by have : m = (2 * lo ^ 2 - s) / 2 + δ := by rw [hm]; linarith
                        rw [this]; linarith
  set k := κ1 ^ 2 / (4 * α) * hi * C ^ 2 with hk
  have k0 : 0 ≤ k := by positivity
  have ks : k * d ^ 2 = s := by rw [hk, hs, hT]; ring
  refine ⟨min (m * p1) ((c1 - α) * (v1 * lo)), lt_min (mul_pos m0 p10) (mul_pos (by linarith) (mul_pos v10 l0)), k * (1 + 1 / δ) * p2, by positivity,
    fun v p N Y κ c cv cp cN cY hv1 hp1 hp2 N1 N2 Yd hκ hc long u u' f f' hu hf z => ?_⟩
  have v0 : ∀ x, 0 < v x := fun x => v10.trans_le (hv1 x)
  have p0 : ∀ x, 0 < p x := fun x => p10.trans_le (hp1 x)
  have cu := hu.cont; have cu' := hu.c; have cf := hf.cont; have cf' := hf.c
  have L := long f f' hf z
  have κκ : κ ^ 2 ≤ κ1 ^ 2 := by rw [← sq_abs κ]; exact pow_le_pow_left₀ (abs_nonneg _) hκ 2
  -- the product
  have a1 : κ * Rd A (fun x => v x * N x * u x * f x) ≤ α * Rd A (fun x => v x * N x * u x ^ 2) + κ1 ^ 2 / (4 * α) * hi * Rd A (fun x => v x * f x ^ 2) := by
    rw [← Rd_mul, ← Rd_mul, ← Rd_mul, ← Rd_add (by fun_prop) (by fun_prop)]
    refine Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => ?_
    have s1 : κ * u x * f x ≤ α * u x ^ 2 + κ1 ^ 2 / (4 * α) * f x ^ 2 :=
      (split α κ (u x) (f x) α0).trans (add_le_add_right (mul_le_mul_of_nonneg_right (div_le_div_of_nonneg_right κκ (by positivity)) (sq_nonneg _)) _)
    have a := mul_le_mul_of_nonneg_left s1 (mul_nonneg (v0 x).le (l0.le.trans (N1 x)))
    have b := mul_le_mul_of_nonneg_left (N2 x) (by have := v0 x; positivity : 0 ≤ κ1 ^ 2 / (4 * α) * (v x * f x ^ 2))
    linarith
  have a2 : Rd A (fun x => p x * f' x ^ 2) ≤ (1 + δ) * d ^ 2 * Rd A (fun x => p x * u' x ^ 2) + (1 + 1 / δ) * p2 * Rd A fun x => (f' x - Y x * u' x) ^ 2 := by
    rw [← Rd_mul, ← Rd_mul, ← Rd_add (by fun_prop) (by fun_prop)]
    refine Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => ?_
    have a := parts2 δ (Y x * u' x) (f' x - Y x * u' x) δ0
    rw [add_sub_cancel] at a
    have b := mul_le_mul_of_nonneg_left a (p0 x).le
    have y : Y x ^ 2 ≤ d ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (Yd x) 2
    have c := mul_le_mul_of_nonneg_left y (by have := p0 x; positivity : 0 ≤ (1 + δ) * (p x * u' x ^ 2))
    have e := mul_le_mul_of_nonneg_left (hp2 x) (by positivity : 0 ≤ (1 + 1 / δ) * (f' x - Y x * u' x) ^ 2)
    linarith
  have a3 : lo ^ 2 * Rd A (fun x => p x * u' x ^ 2) ≤ Rd A (fun x => p x * N x ^ 2 * u' x ^ 2) := by
    rw [← Rd_mul]
    refine Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => ?_
    have := mul_le_mul_of_nonneg_left (pow_le_pow_left₀ l0.le (N1 x) 2) (by have := p0 x; positivity : 0 ≤ p x * u' x ^ 2)
    linarith
  have a4 : p1 * Rd A (fun x => u' x ^ 2) ≤ Rd A (fun x => p x * u' x ^ 2) := by
    rw [← Rd_mul]
    exact Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => mul_le_mul_of_nonneg_right (hp1 x) (sq_nonneg _)
  have a5 : v1 * lo * Rd A (fun x => u x ^ 2) ≤ Rd A (fun x => v x * N x * u x ^ 2) := by
    rw [← Rd_mul]
    exact Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => mul_le_mul_of_nonneg_right (mul_le_mul (hv1 x) (N1 x) l0.le (v0 x).le) (sq_nonneg _)
  have u0 : 0 ≤ Rd A (fun x => u x ^ 2) := Rd_nonneg hA.le fun x => sq_nonneg _
  have u0' : 0 ≤ Rd A (fun x => u' x ^ 2) := Rd_nonneg hA.le fun x => sq_nonneg _
  have w0 : 0 ≤ Rd A (fun x => v x * N x * u x ^ 2) := Rd_nonneg hA.le fun x => mul_nonneg (mul_nonneg (v0 x).le (l0.le.trans (N1 x))) (sq_nonneg _)
  rw [Rd_add (by fun_prop) (by fun_prop)]
  generalize Rd A (fun x => u x ^ 2) = U at *
  generalize Rd A (fun x => u' x ^ 2) = U' at *
  generalize Rd A (fun x => p x * u' x ^ 2) = V at *
  generalize Rd A (fun x => (f' x - Y x * u' x) ^ 2) = E at *
  generalize Rd A (fun x => p x * f' x ^ 2) = F' at *
  generalize Rd A (fun x => v x * f x ^ 2) = Q at *
  generalize Rd A (fun x => v x * N x * u x ^ 2) = W at *
  have b1 : κ1 ^ 2 / (4 * α) * hi * Q ≤ s * (1 + δ) * V + k * (1 + 1 / δ) * p2 * E := by
    have x1 := mul_le_mul_of_nonneg_left L (by positivity : 0 ≤ κ1 ^ 2 / (4 * α) * hi)
    have x2 := mul_le_mul_of_nonneg_left a2 k0
    rw [← ks]; rw [hk] at x2 ⊢; linarith
  have b2 := mul_le_mul_of_nonneg_left a4 m0.le
  have b3 := mul_le_mul_of_nonneg_left a5 (by linarith : 0 ≤ c1 - α)
  have b4 := mul_le_mul_of_nonneg_right (min_le_left (m * p1) ((c1 - α) * (v1 * lo))) u0'
  have b5 := mul_le_mul_of_nonneg_right (min_le_right (m * p1) ((c1 - α) * (v1 * lo))) u0
  have b6 : m * V = 2 * lo ^ 2 * V - s * (1 + δ) * V := by rw [hm]; ring
  have b7 := mul_le_mul_of_nonneg_right hc w0
  linarith

/-- the shape's estimate, alike for all slices within the same bounds -/
theorem shape_all {g B q v1 p1 h1 : ℝ} (g0 : 0 ≤ g) (B0 : 0 ≤ B) (v10 : 0 < v1) (p10 : 0 < p1) (h10 : 0 ≤ h1) (qB : B < q) :
    ∃ c0 > 0, ∀ v p N H R : ℝ → ℝ, Continuous v → Continuous p → Continuous N → Continuous H → Continuous R → (∀ x, v1 ≤ v x) → (∀ x, p1 ≤ p x * N x) → (∀ x, N x * H x ≤ h1) →
      (∀ τ τ' : ℝ → ℝ, Tst A τ τ' → g * Rd A (fun x => v x * N x * H x * τ x ^ 2) ≤ 4 * Rd A (fun x => p x * N x * τ' x ^ 2) + B * Rd A fun x => v x * τ x ^ 2) → (∀ x, q ≤ R x) →
      ∀ τ τ' : ℝ → ℝ, Tst A τ τ' → c0 * Rd A (fun x => τ x ^ 2 + τ' x ^ 2) ≤ 4 * Rd A (fun x => p x * N x * τ' x ^ 2) + Rd A fun x => v x * τ x ^ 2 * (R x - g * N x * H x) := by
  set δ := min 1 ((q - B) / (2 * (g * h1 + 1))) with hδ
  have gh : 0 ≤ g * h1 := mul_nonneg g0 h10
  have δ0 : 0 < δ := lt_min one_pos (div_pos (by linarith) (by linarith))
  have δ1 : δ ≤ 1 := min_le_left _ _
  have δ2 : δ * (2 * (g * h1 + 1)) ≤ q - B := (le_div_iff₀ (by linarith)).1 (min_le_right _ _)
  have δ3 : δ * (g * h1) ≤ (q - B) / 2 := by linarith
  refine ⟨min (4 * δ * p1) ((q - B) / 2 * v1), lt_min (by positivity) (mul_pos (by linarith) v10), fun v p N H R cv cp cN cH cR hv1 hp1 hh1 weigh low τ τ' h => ?_⟩
  have v0 : ∀ x, 0 < v x := fun x => v10.trans_le (hv1 x)
  have cτ := h.cont; have cτ' := h.c
  have a1 := weigh τ τ' h
  have a2 : g * Rd A (fun x => v x * N x * H x * τ x ^ 2) ≤ g * h1 * Rd A fun x => v x * τ x ^ 2 := by
    rw [mul_assoc]; refine mul_le_mul_of_nonneg_left ?_ g0
    rw [← Rd_mul]
    refine Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => ?_
    have := mul_le_mul_of_nonneg_left (hh1 x) (by have := v0 x; positivity : 0 ≤ v x * τ x ^ 2)
    linarith
  have a3 : q * Rd A (fun x => v x * τ x ^ 2) - g * Rd A (fun x => v x * N x * H x * τ x ^ 2) ≤ Rd A fun x => v x * τ x ^ 2 * (R x - g * N x * H x) := by
    rw [← Rd_mul, ← Rd_mul, ← Rd_sub (by fun_prop) (by fun_prop)]
    refine Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => ?_
    have := mul_le_mul_of_nonneg_left (low x) (by have := v0 x; positivity : 0 ≤ v x * τ x ^ 2)
    linarith
  have a4 : p1 * Rd A (fun x => τ' x ^ 2) ≤ Rd A (fun x => p x * N x * τ' x ^ 2) := by
    rw [← Rd_mul]
    exact Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => mul_le_mul_of_nonneg_right (hp1 x) (sq_nonneg _)
  have a5 : v1 * Rd A (fun x => τ x ^ 2) ≤ Rd A (fun x => v x * τ x ^ 2) := by
    rw [← Rd_mul]
    exact Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => mul_le_mul_of_nonneg_right (hv1 x) (sq_nonneg _)
  have u0 : 0 ≤ Rd A (fun x => τ x ^ 2) := Rd_nonneg hA.le fun x => sq_nonneg _
  have u0' : 0 ≤ Rd A (fun x => τ' x ^ 2) := Rd_nonneg hA.le fun x => sq_nonneg _
  have r0 : 0 ≤ Rd A (fun x => v x * τ x ^ 2) := Rd_nonneg hA.le fun x => by have := v0 x; positivity
  rw [Rd_add (by fun_prop) (by fun_prop)]
  generalize Rd A (fun x => τ x ^ 2) = U at *
  generalize Rd A (fun x => τ' x ^ 2) = U' at *
  generalize Rd A (fun x => v x * τ x ^ 2) = Q at *
  generalize Rd A (fun x => p x * N x * τ' x ^ 2) = V at *
  generalize Rd A (fun x => v x * N x * H x * τ x ^ 2) = Z at *
  have b1 := mul_le_mul_of_nonneg_left a1 (by linarith : 0 ≤ 1 - δ)
  have b2 := mul_le_mul_of_nonneg_left a2 δ0.le
  have b3 := mul_le_mul_of_nonneg_right δ3 r0
  have b4 := mul_le_mul_of_nonneg_left a4 (by linarith : 0 ≤ 4 * δ)
  have b5 := mul_le_mul_of_nonneg_left a5 (by linarith : 0 ≤ (q - B) / 2)
  have b6 := mul_le_mul_of_nonneg_right (min_le_left (4 * δ * p1) ((q - B) / 2 * v1)) u0'
  have b7 := mul_le_mul_of_nonneg_right (min_le_right (4 * δ * p1) ((q - B) / 2 * v1)) u0
  have b8 := mul_nonneg (mul_nonneg δ0.le B0) r0
  linarith
end LCC19.Cores
