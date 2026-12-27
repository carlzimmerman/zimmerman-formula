import LCC13_LongFlat
/-! The flat box, put together: x and y in the box, from x to y one coordinate at a time. -/
open MeasureTheory Set Filter Topology
namespace LCC13.LongFlat
open LCC9 (cube cube_compact)

variable {A : ℝ}

lemma cint {f : (Fin 3 → ℝ) → ℝ} (hf : Continuous f) : IntegrableOn f (cube A) := hf.continuousOn.integrableOn_compact (cube_compact A)
lemma whole (hA : 0 < A) (c : ℝ) : ∫ _x in cube A, c = A ^ 3 * c := by
  rw [three A continuous_const]; simp only [line hA]; ring

lemma comb_cont {f1 f2 f3 : (Fin 3 → ℝ) → ℝ} (h1 : Continuous f1) (h2 : Continuous f2) (h3 : Continuous f3) (a b c : ℝ) : Continuous fun x => a * f1 x + b * f2 x + c * f3 x := by fun_prop
lemma comb {f1 f2 f3 : (Fin 3 → ℝ) → ℝ} (h1 : Continuous f1) (h2 : Continuous f2) (h3 : Continuous f3) (a b c : ℝ) :
    ∫ x in cube A, (a * f1 x + b * f2 x + c * f3 x) = a * (∫ x in cube A, f1 x) + b * (∫ x in cube A, f2 x) + c * ∫ x in cube A, f3 x := by
  have i1 : IntegrableOn (fun x => a * f1 x) (cube A) := cint (by fun_prop)
  have i2 : IntegrableOn (fun x => b * f2 x) (cube A) := cint (by fun_prop)
  have i3 : IntegrableOn (fun x => c * f3 x) (cube A) := cint (by fun_prop)
  have i4 : IntegrableOn (fun x => a * f1 x + b * f2 x) (cube A) := cint (by fun_prop)
  rw [integral_add i4 i3, integral_add i1 i2, integral_const_mul, integral_const_mul, integral_const_mul]
lemma mono {f h : (Fin 3 → ℝ) → ℝ} (hf : Continuous f) (hh : Continuous h) (k : ∀ x ∈ cube A, f x ≤ h x) : ∫ x in cube A, f x ≤ ∫ x in cube A, h x :=
  setIntegral_mono_on (cint hf) (cint hh) (cube_compact A).measurableSet k

/-- a sum of a continuous function of two numbers over one of them -/
lemma part_cont {X : Type*} [TopologicalSpace X] [FirstCountableTopology X] [LocallyCompactSpace X] {F : X → ℝ → ℝ} (h : Continuous fun p : X × ℝ => F p.1 p.2) : Continuous fun x => ∫ s in Icc 0 A, F x s :=
  continuous_parametric_integral_of_continuous (f := F) h isCompact_Icc

lemma at0 (a b c s : ℝ) : Function.update (![a, b, c] : Fin 3 → ℝ) 0 s = ![s, b, c] := by ext i; fin_cases i <;> simp
lemma at1 (a b c s : ℝ) : Function.update (![a, b, c] : Fin 3 → ℝ) 1 s = ![a, s, c] := by ext i; fin_cases i <;> simp
lemma at2 (a b c s : ℝ) : Function.update (![a, b, c] : Fin 3 → ℝ) 2 s = ![a, b, s] := by ext i; fin_cases i <;> simp

theorem flat (hA : 0 < A) {g : (Fin 3 → ℝ) → ℝ} {p : Fin 3 → (Fin 3 → ℝ) → ℝ} (hg : Continuous g) (hp : ∀ i, Continuous (p i))
    (hd : ∀ i x s, HasDerivAt (fun s => g (Function.update x i s)) (p i (Function.update x i s)) s) :
    ∃ c, ∫ x in cube A, (g x - c) ^ 2 ≤ 3 / 2 * A ^ 2 * ∫ x in cube A, ∑ i, p i x ^ 2 := by
  -- the three steps
  have cv : ∀ {X : Type} [TopologicalSpace X] {f1 f2 f3 : X → ℝ}, Continuous f1 → Continuous f2 → Continuous f3 → Continuous fun x => (![f1 x, f2 x, f3 x] : Fin 3 → ℝ) := fun h1 h2 h3 => vec_cont.comp (h1.prodMk (h2.prodMk h3))
  let q0 : ℝ × ℝ → ℝ := fun z => ∫ s in Icc 0 A, p 0 ![s, z.1, z.2] ^ 2
  let q1 : ℝ × ℝ → ℝ := fun z => ∫ s in Icc 0 A, p 1 ![z.1, s, z.2] ^ 2
  let q2 : ℝ × ℝ → ℝ := fun z => ∫ s in Icc 0 A, p 2 ![z.1, z.2, s] ^ 2
  have c0 : Continuous q0 := part_cont (F := fun (z : ℝ × ℝ) s => p 0 ![s, z.1, z.2] ^ 2) (((hp 0).comp (cv (by fun_prop) (by fun_prop) (by fun_prop))).pow 2)
  have c1 : Continuous q1 := part_cont (F := fun (z : ℝ × ℝ) s => p 1 ![z.1, s, z.2] ^ 2) (((hp 1).comp (cv (by fun_prop) (by fun_prop) (by fun_prop))).pow 2)
  have c2 : Continuous q2 := part_cont (F := fun (z : ℝ × ℝ) s => p 2 ![z.1, z.2, s] ^ 2) (((hp 2).comp (cv (by fun_prop) (by fun_prop) (by fun_prop))).pow 2)
  have near : ∀ x ∈ cube A, ∀ y ∈ cube A, (g x - g y) ^ 2 ≤ 3 * A * (q0 (x 1, x 2) + q1 (y 0, x 2) + q2 (y 0, y 1)) := fun x hx y hy => by
    have mx : ∀ i, x i ∈ Icc 0 A := fun i => ⟨hx.1 i, hx.2 i⟩
    have my : ∀ i, y i ∈ Icc 0 A := fun i => ⟨hy.1 i, hy.2 i⟩
    have ex : x = ![x 0, x 1, x 2] := by ext i; fin_cases i <;> rfl
    have ey : y = ![y 0, y 1, y 2] := by ext i; fin_cases i <;> rfl
    have s0 := step hA (u := fun s => g ![s, x 1, x 2]) (v := fun s => p 0 ![s, x 1, x 2]) (fun s => by have := hd 0 ![0, x 1, x 2] s; simpa only [at0] using this) ((hp 0).comp (cv (by fun_prop) (by fun_prop) (by fun_prop))) (mx 0) (my 0)
    have s1 := step hA (u := fun s => g ![y 0, s, x 2]) (v := fun s => p 1 ![y 0, s, x 2]) (fun s => by have := hd 1 ![y 0, 0, x 2] s; simpa only [at1] using this) ((hp 1).comp (cv (by fun_prop) (by fun_prop) (by fun_prop))) (mx 1) (my 1)
    have s2 := step hA (u := fun s => g ![y 0, y 1, s]) (v := fun s => p 2 ![y 0, y 1, s]) (fun s => by have := hd 2 ![y 0, y 1, 0] s; simpa only [at2] using this) ((hp 2).comp (cv (by fun_prop) (by fun_prop) (by fun_prop))) (mx 2) (my 2)
    rw [← ex] at s0; rw [← ey] at s2
    change _ ≤ A * q0 (x 1, x 2) at s0
    change _ ≤ A * q1 (y 0, x 2) at s1
    change _ ≤ A * q2 (y 0, y 1) at s2
    set a := g ![y 0, x 1, x 2]
    set b := g ![y 0, y 1, x 2]
    nlinarith [sq_nonneg ((g x - a) - (a - b)), sq_nonneg ((a - b) - (b - g y)), sq_nonneg ((g x - a) - (b - g y))]
  -- what the three parts sum to
  let I : Fin 3 → ℝ := fun i => ∫ x in cube A, p i x ^ 2
  have t0 : ∫ b in Icc 0 A, ∫ c in Icc 0 A, q0 (b, c) = I 0 := by
    have k : ∀ b, ∫ c in Icc 0 A, q0 (b, c) = ∫ s in Icc 0 A, ∫ c in Icc 0 A, p 0 ![s, b, c] ^ 2 := fun b =>
      swap A (F := fun c s => p 0 ![s, b, c] ^ 2) (((hp 0).comp (cv (by fun_prop) (by fun_prop) (by fun_prop))).pow 2)
    simp only [k]
    rw [swap A (F := fun b s => ∫ c in Icc 0 A, p 0 ![s, b, c] ^ 2) (part_cont (F := fun (z : ℝ × ℝ) c => p 0 ![z.2, z.1, c] ^ 2) (((hp 0).comp (cv (by fun_prop) (by fun_prop) (by fun_prop))).pow 2))]
    exact (three A ((hp 0).pow 2)).symm
  have t1 : ∫ a in Icc 0 A, ∫ c in Icc 0 A, q1 (a, c) = I 1 := by
    have k : ∀ a, ∫ c in Icc 0 A, q1 (a, c) = ∫ s in Icc 0 A, ∫ c in Icc 0 A, p 1 ![a, s, c] ^ 2 := fun a =>
      swap A (F := fun c s => p 1 ![a, s, c] ^ 2) (((hp 1).comp (cv (by fun_prop) (by fun_prop) (by fun_prop))).pow 2)
    simp only [k]
    exact (three A ((hp 1).pow 2)).symm
  have t2 : ∫ a in Icc 0 A, ∫ b in Icc 0 A, q2 (a, b) = I 2 := (three A ((hp 2).pow 2)).symm
  let r : ℝ → ℝ := fun c => ∫ a in Icc 0 A, q1 (a, c)
  have cr : Continuous r := part_cont (F := fun c a => q1 (a, c)) (c1.comp (by fun_prop))
  have t1' : ∫ c in Icc 0 A, r c = I 1 := by rw [← t1]; exact swap A (F := fun c a => q1 (a, c)) (c1.comp (by fun_prop))
  have f0 : Continuous fun x : Fin 3 → ℝ => q0 (x 1, x 2) := c0.comp (by fun_prop)
  have f2 : Continuous fun y : Fin 3 → ℝ => q2 (y 0, y 1) := c2.comp (by fun_prop)
  have fr : Continuous fun x : Fin 3 → ℝ => r (x 2) := cr.comp (by fun_prop)
  have f1 : ∀ c, Continuous fun y : Fin 3 → ℝ => q1 (y 0, c) := fun c => c1.comp (by fun_prop)
  have w0 : ∫ x in cube A, q0 (x 1, x 2) = A * I 0 := by
    rw [three A f0]; change ∫ a in Icc 0 A, ∫ b in Icc 0 A, ∫ c in Icc 0 A, q0 (b, c) = _; rw [t0, line hA]
  have w2 : ∫ y in cube A, q2 (y 0, y 1) = A * I 2 := by
    rw [three A f2]; change ∫ a in Icc 0 A, ∫ b in Icc 0 A, ∫ c in Icc 0 A, q2 (a, b) = _
    simp only [line hA, integral_const_mul]; rw [t2]
  have w1 : ∀ c, ∫ y in cube A, q1 (y 0, c) = A ^ 2 * r c := fun c => by
    rw [three A (f1 c)]; change ∫ a in Icc 0 A, ∫ _b in Icc 0 A, ∫ _c in Icc 0 A, q1 (a, c) = _
    simp only [line hA, integral_const_mul]; change A * (A * r c) = _; ring
  have wr : ∫ x in cube A, r (x 2) = A ^ 2 * I 1 := by
    rw [three A fr]; change ∫ a in Icc 0 A, ∫ b in Icc 0 A, ∫ c in Icc 0 A, r c = _
    rw [t1', line hA, line hA]; ring
  set G := ∫ x in cube A, g x with hG
  set G2 := ∫ x in cube A, g x ^ 2 with hG2
  have g2 : Continuous fun x => g x ^ 2 := hg.pow 2
  have a3 : 0 < A ^ 3 := by positivity
  have k1 : Continuous fun _ : Fin 3 → ℝ => (1 : ℝ) := continuous_const
  have o1 : ∫ _x in cube A, (1 : ℝ) = A ^ 3 := by rw [whole hA, mul_one]
  -- y summed
  have inner : ∀ x ∈ cube A, A ^ 3 * g x ^ 2 + -(2 * G) * g x + G2 * 1 ≤ 3 * A * A ^ 3 * q0 (x 1, x 2) + 3 * A * A ^ 2 * r (x 2) + 3 * A * (A * I 2) * 1 := fun x hx => by
    have m := mono (A := A) (comb_cont g2 hg k1 1 (-(2 * g x)) (g x ^ 2)) (comb_cont (f1 (x 2)) f2 k1 (3 * A) (3 * A) (3 * A * q0 (x 1, x 2))) fun y hy => by have := near x hx y hy; linarith
    rw [comb g2 hg k1, comb (f1 (x 2)) f2 k1, o1, w1, w2, ← hG, ← hG2] at m
    linarith
  -- x summed
  have outer := mono (A := A) (comb_cont g2 hg k1 (A ^ 3) (-(2 * G)) G2) (comb_cont f0 fr k1 (3 * A * A ^ 3) (3 * A * A ^ 2) (3 * A * (A * I 2))) inner
  rw [comb g2 hg k1, comb f0 fr k1, o1, w0, wr, ← hG, ← hG2] at outer
  refine ⟨G / A ^ 3, ?_⟩
  have e : ∫ x in cube A, (g x - G / A ^ 3) ^ 2 = G2 - G ^ 2 / A ^ 3 := by
    rw [show (fun x => (g x - G / A ^ 3) ^ 2) = fun x => 1 * g x ^ 2 + -(2 * (G / A ^ 3)) * g x + (G / A ^ 3) ^ 2 * 1 from funext fun y => by ring, comb g2 hg k1, o1, ← hG, ← hG2]
    field_simp; ring
  have s : ∫ x in cube A, ∑ i, p i x ^ 2 = I 0 + I 1 + I 2 := by
    have ii : ∀ i, IntegrableOn (fun x => p i x ^ 2) (cube A) := fun i => cint ((hp i).pow 2)
    rw [integral_finsetSum _ fun i _ => ii i, Fin.sum_univ_three]
  rw [e, s]
  have : 2 * A ^ 3 * (G2 - G ^ 2 / A ^ 3) = 2 * (A ^ 3 * G2) - 2 * G ^ 2 := by field_simp
  refine le_of_mul_le_mul_left (a := 2 * A ^ 3) ?_ (by positivity)
  rw [this]; nlinarith [outer]

end LCC13.LongFlat
