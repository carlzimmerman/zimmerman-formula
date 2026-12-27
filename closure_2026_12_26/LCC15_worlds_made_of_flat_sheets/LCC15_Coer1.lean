import LCC15_Near
/-! Two estimates for sums once round a circle, with a margin. Nothing of physics in here. -/
open MeasureTheory Set Filter Topology
namespace LCC15
namespace Coer
/-- what goes round without jumps lies between two numbers; if it is positive, above a positive one -/
lemma above {A : ℝ} (hA : 0 < A) {f : ℝ → ℝ} (c : Continuous f) (p : Function.Periodic f A) : ∃ m, 0 ≤ m ∧ ∀ x, |f x| ≤ m := by
  obtain ⟨m, h⟩ := isCompact_Icc.exists_bound_of_continuousOn (s := Icc 0 A) c.continuousOn
  refine ⟨m, (norm_nonneg _).trans (h 0 ⟨le_rfl, hA.le⟩), fun x => ?_⟩
  obtain ⟨y, hy, e⟩ := inbox hA p x
  rw [e]; exact h y hy
lemma below {A : ℝ} (hA : 0 < A) {f : ℝ → ℝ} (c : Continuous f) (p : Function.Periodic f A) (h0 : ∀ x, 0 < f x) : ∃ m > 0, ∀ x, m ≤ f x := by
  obtain ⟨y, _, h⟩ := isCompact_Icc.exists_isMinOn (s := Icc 0 A) ⟨0, le_rfl, hA.le⟩ c.continuousOn
  refine ⟨f y, h0 y, fun x => ?_⟩
  obtain ⟨z, hz, e⟩ := inbox hA p x
  rw [e]; exact h hz

/-- a product against two squares -/
lemma split (α κ x y : ℝ) (h : 0 < α) : κ * x * y ≤ α * x ^ 2 + κ ^ 2 / (4 * α) * y ^ 2 := by
  have e : α * x ^ 2 + κ ^ 2 / (4 * α) * y ^ 2 - κ * x * y = α * (x - κ / (2 * α) * y) ^ 2 := by field_simp; ring
  have := mul_nonneg h.le (sq_nonneg (x - κ / (2 * α) * y)); linarith
/-- a square of a sum against two squares -/
lemma parts2 (δ x y : ℝ) (h : 0 < δ) : (x + y) ^ 2 ≤ (1 + δ) * x ^ 2 + (1 + 1 / δ) * y ^ 2 := by
  have e : (1 + δ) * x ^ 2 + (1 + 1 / δ) * y ^ 2 - (x + y) ^ 2 = δ * (x - 1 / δ * y) ^ 2 := by field_simp; ring
  have := mul_nonneg h.le (sq_nonneg (x - 1 / δ * y)); linarith

section
variable {A : ℝ} (hA : 0 < A)
include hA
/-- the clock's estimate -/
theorem clock_core {v p N Y : ℝ → ℝ} {κ c1 lo hi d C : ℝ} (cv : Continuous v) (cp : Continuous p) (cN : Continuous N) (cY : Continuous Y) (pv : Function.Periodic v A) (pp : Function.Periodic p A)
    (v0 : ∀ x, 0 < v x) (p0 : ∀ x, 0 < p x) (l0 : 0 < lo) (N1 : ∀ x, lo ≤ N x) (N2 : ∀ x, N x ≤ hi) (Yd : ∀ x, |Y x| ≤ d)
    (long : ∀ f f' : ℝ → ℝ, Tst A f f' → Rd A (fun x => v x * f x) = 0 → Rd A (fun x => v x * f x ^ 2) ≤ C ^ 2 * Rd A fun x => p x * f' x ^ 2)
    (c0 : 0 < c1) (thin : κ ^ 2 * hi * (C * d) ^ 2 < 8 * lo ^ 2 * c1) :
    ∃ c0 > 0, ∃ C0, 0 ≤ C0 ∧ ∀ u u' f f' : ℝ → ℝ, Tst A u u' → Tst A f f' → Rd A (fun x => v x * f x) = 0 →
      c0 * Rd A (fun x => u x ^ 2 + u' x ^ 2) ≤ 2 * Rd A (fun x => p x * N x ^ 2 * u' x ^ 2) + c1 * Rd A (fun x => v x * N x * u x ^ 2)
        - κ * Rd A (fun x => v x * N x * u x * f x) + C0 * Rd A fun x => (f' x - Y x * u' x) ^ 2 := by
  obtain ⟨v1, v10, hv1⟩ := below hA cv pv v0
  obtain ⟨p1, p10, hp1⟩ := below hA cp pp p0
  obtain ⟨p2, p20, hp2⟩ := above hA cp pp
  have hi0 : 0 < hi := l0.trans_le ((N1 0).trans (N2 0))
  -- numbers
  set T := κ ^ 2 * hi * (C * d) ^ 2 with hT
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
  set k := κ ^ 2 / (4 * α) * hi * C ^ 2 with hk
  have k0 : 0 ≤ k := by positivity
  have ks : k * d ^ 2 = s := by rw [hk, hs, hT]; ring
  refine ⟨min (m * p1) ((c1 - α) * (v1 * lo)), lt_min (mul_pos m0 p10) (mul_pos (by linarith) (mul_pos v10 l0)), k * (1 + 1 / δ) * p2, by positivity, fun u u' f f' hu hf z => ?_⟩
  have cu := hu.cont; have cu' := hu.c; have cf := hf.cont; have cf' := hf.c
  have L := long f f' hf z
  -- the product
  have a1 : κ * Rd A (fun x => v x * N x * u x * f x) ≤ α * Rd A (fun x => v x * N x * u x ^ 2) + κ ^ 2 / (4 * α) * hi * Rd A (fun x => v x * f x ^ 2) := by
    rw [← Rd_mul, ← Rd_mul, ← Rd_mul, ← Rd_add (by fun_prop) (by fun_prop)]
    refine Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => ?_
    have a := mul_le_mul_of_nonneg_left (split α κ (u x) (f x) α0) (mul_nonneg (v0 x).le (l0.le.trans (N1 x)))
    have b := mul_le_mul_of_nonneg_left (N2 x) (by have := v0 x; positivity : 0 ≤ κ ^ 2 / (4 * α) * (v x * f x ^ 2))
    linarith
  have a2 : Rd A (fun x => p x * f' x ^ 2) ≤ (1 + δ) * d ^ 2 * Rd A (fun x => p x * u' x ^ 2) + (1 + 1 / δ) * p2 * Rd A fun x => (f' x - Y x * u' x) ^ 2 := by
    rw [← Rd_mul, ← Rd_mul, ← Rd_add (by fun_prop) (by fun_prop)]
    refine Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => ?_
    have a := parts2 δ (Y x * u' x) (f' x - Y x * u' x) δ0
    rw [add_sub_cancel] at a
    have b := mul_le_mul_of_nonneg_left a (p0 x).le
    have y : Y x ^ 2 ≤ d ^ 2 := by rw [← sq_abs]; exact pow_le_pow_left₀ (abs_nonneg _) (Yd x) 2
    have c := mul_le_mul_of_nonneg_left y (by have := p0 x; positivity : 0 ≤ (1 + δ) * (p x * u' x ^ 2))
    have e := mul_le_mul_of_nonneg_left ((le_abs_self _).trans (hp2 x)) (by positivity : 0 ≤ (1 + 1 / δ) * (f' x - Y x * u' x) ^ 2)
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
  rw [Rd_add (by fun_prop) (by fun_prop)]
  generalize Rd A (fun x => u x ^ 2) = U at *
  generalize Rd A (fun x => u' x ^ 2) = U' at *
  generalize Rd A (fun x => p x * u' x ^ 2) = V at *
  generalize Rd A (fun x => (f' x - Y x * u' x) ^ 2) = E at *
  generalize Rd A (fun x => p x * f' x ^ 2) = F' at *
  generalize Rd A (fun x => v x * f x ^ 2) = Q at *
  have b1 : κ ^ 2 / (4 * α) * hi * Q ≤ s * (1 + δ) * V + k * (1 + 1 / δ) * p2 * E := by
    have x1 := mul_le_mul_of_nonneg_left L (by positivity : 0 ≤ κ ^ 2 / (4 * α) * hi)
    have x2 := mul_le_mul_of_nonneg_left a2 k0
    rw [← ks]; rw [hk] at x2 ⊢; linarith
  have b2 := mul_le_mul_of_nonneg_left a4 m0.le
  have b3 := mul_le_mul_of_nonneg_left a5 (by linarith : 0 ≤ c1 - α)
  have b4 := mul_le_mul_of_nonneg_right (min_le_left (m * p1) ((c1 - α) * (v1 * lo))) u0'
  have b5 := mul_le_mul_of_nonneg_right (min_le_right (m * p1) ((c1 - α) * (v1 * lo))) u0
  have b6 : m * V = 2 * lo ^ 2 * V - s * (1 + δ) * V := by rw [hm]; ring
  linarith

/-- the shape's estimate: Z = v N H tau^2 is paid by the slopes and by B -/
theorem shape_core {v p N H R : ℝ → ℝ} {g B q : ℝ} (cv : Continuous v) (cp : Continuous p) (cN : Continuous N) (cH : Continuous H) (cR : Continuous R) (pv : Function.Periodic v A) (pp : Function.Periodic p A)
    (pN : Function.Periodic N A) (pH : Function.Periodic H A) (v0 : ∀ x, 0 < v x) (p0 : ∀ x, 0 < p x) (N0 : ∀ x, 0 < N x) (g0 : 0 ≤ g) (B0 : 0 ≤ B)
    (weigh : ∀ τ τ' : ℝ → ℝ, Tst A τ τ' → g * Rd A (fun x => v x * N x * H x * τ x ^ 2) ≤ 4 * Rd A (fun x => p x * N x * τ' x ^ 2) + B * Rd A fun x => v x * τ x ^ 2)
    (low : ∀ x, q ≤ R x) (qB : B < q) :
    ∃ c0 > 0, ∀ τ τ' : ℝ → ℝ, Tst A τ τ' → c0 * Rd A (fun x => τ x ^ 2 + τ' x ^ 2) ≤ 4 * Rd A (fun x => p x * N x * τ' x ^ 2) + Rd A fun x => v x * τ x ^ 2 * (R x - g * N x * H x) := by
  obtain ⟨v1, v10, hv1⟩ := below hA cv pv v0
  obtain ⟨p1, p10, hp1⟩ := below hA (cp.mul cN) (pp.mul pN) fun x => mul_pos (p0 x) (N0 x)
  obtain ⟨h1, h10, hh1⟩ := above hA (cN.mul cH) (pN.mul pH)
  set δ := min 1 ((q - B) / (2 * (g * h1 + 1))) with hδ
  have gh : 0 ≤ g * h1 := mul_nonneg g0 h10
  have δ0 : 0 < δ := lt_min one_pos (div_pos (by linarith) (by linarith))
  have δ1 : δ ≤ 1 := min_le_left _ _
  have δ2 : δ * (2 * (g * h1 + 1)) ≤ q - B := (le_div_iff₀ (by linarith)).1 (min_le_right _ _)
  have δ3 : δ * (g * h1) ≤ (q - B) / 2 := by linarith
  refine ⟨min (4 * δ * p1) ((q - B) / 2 * v1), lt_min (by positivity) (mul_pos (by linarith) v10), fun τ τ' h => ?_⟩
  have cτ := h.cont; have cτ' := h.c
  have a1 := weigh τ τ' h
  have a2 : g * Rd A (fun x => v x * N x * H x * τ x ^ 2) ≤ g * h1 * Rd A fun x => v x * τ x ^ 2 := by
    rw [mul_assoc]; refine mul_le_mul_of_nonneg_left ?_ g0
    rw [← Rd_mul]
    refine Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => ?_
    have := mul_le_mul_of_nonneg_left ((le_abs_self _).trans (hh1 x)) (by have := v0 x; positivity : 0 ≤ v x * τ x ^ 2)
    simp only [Pi.mul_apply] at this; linarith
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
end
end Coer
end LCC15
