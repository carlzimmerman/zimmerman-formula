import Mathlib

/-! TWIN of SHO21.lean. First the unchanged file, then one false copy of each theorem (name _wrong). Every copy must fail. -/

/-!
# SHO21: symmetries of the static action, and how much an exchange between solutions leaves free

Units a0 = 1.  x total pull, y = W'/2 Newtonian pull, W energy function, V = W(0), kappa^2 = 8 pi / V.
Lean certifies that conclusions follow from premises.  It does not certify the premises.
-/

open Set Filter Topology

noncomputable section
namespace SHO21

/-! ## 1. Contact symmetries reduce to point symmetries in three dimensions

PREMISE (derived in RESULT.md, checked in sho21.py): a contact symmetry with characteristic Q(g), g = grad Phi, needs
the mixed cofactor of Hess Q and Hess W to vanish.  At g = (x,0,0): Hess W = diag(W'', W'/x, W'/x). -/

/-- Mixed cofactor of two 3x3 matrices (polarisation of the adjugate). -/
def mixedCof (A B : Matrix (Fin 3) (Fin 3) ℝ) : Matrix (Fin 3) (Fin 3) ℝ :=
  (A + B).adjugate - A.adjugate - B.adjugate

theorem contact_is_point (A : Matrix (Fin 3) (Fin 3) ℝ) (hA : A.transpose = A) (u v : ℝ) (hu : u ≠ 0) (hv : v ≠ 0)
    (h : mixedCof A (Matrix.diagonal ![u, v, v]) = 0) : A = 0 := by
  have s01 : A 1 0 = A 0 1 := congrFun (congrFun hA 0) 1
  have s02 : A 2 0 = A 0 2 := congrFun (congrFun hA 0) 2
  have s12 : A 2 1 = A 1 2 := congrFun (congrFun hA 1) 2
  have e00 := congrFun (congrFun h 0) 0
  have e11 := congrFun (congrFun h 1) 1
  have e22 := congrFun (congrFun h 2) 2
  have e01 := congrFun (congrFun h 0) 1
  have e02 := congrFun (congrFun h 0) 2
  have e12 := congrFun (congrFun h 1) 2
  simp [mixedCof, Matrix.adjugate_fin_three, Matrix.diagonal] at e00 e11 e22 e01 e02 e12
  have k01 : A 0 1 = 0 := by
    have : v * A 0 1 = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_left hv
  have k02 : A 0 2 = 0 := by
    have : v * A 0 2 = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_left hv
  have k12 : A 1 2 = 0 := by
    have : u * A 1 2 = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_left hu
  have t : A 1 1 + A 2 2 = 0 := by
    have : v * (A 1 1 + A 2 2) = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_left hv
  have d : A 1 1 = A 2 2 := by
    have : u * (A 1 1 - A 2 2) = 0 := by linarith
    have := (mul_eq_zero.1 this).resolve_left hu
    linarith
  have k11 : A 1 1 = 0 := by linarith
  have k22 : A 2 2 = 0 := by linarith
  have k00 : A 0 0 = 0 := by
    have : v * A 0 0 = 0 := by
      have : u * A 1 1 = 0 := by simp [k11]
      linarith
    exact (mul_eq_zero.1 this).resolve_left hv
  ext i j
  fin_cases i <;> fin_cases j <;> simp [*]

/-! ## 2. Point symmetries of Int W(|grad Phi|) d^3r

PREMISE (derived in RESULT.md): for the generator dPhi = eta(r,Phi), dr = xi(r,Phi), at a point, with a = grad eta,
e = d eta/dPhi, m = (div xi)/3, c = d xi/dPhi, the action changes by a total derivative iff the traceless part of
grad xi vanishes and, for all x > 0,
  (l = 0)  (e - m) x W'(x) + 3 m W(x) = beta0
  (l = 1)  c (W(x) - x W'(x)) + a W'(x)/x = beta     (each component).
beta0, beta are the total-derivative terms (zero if the volume is dynamical). -/

/-- PREMISE deep law: y/x^2 -> 1, with vacuum constant V. -/
structure Deep (W W' : ℝ → ℝ) (V : ℝ) : Prop where
  energy : Tendsto (fun x => (W x - V) / x ^ 3) (𝓝[>] 0) (𝓝 (2 / 3))
  pull : Tendsto (fun x => W' x / x ^ 2) (𝓝[>] 0) (𝓝 2)

/-- PREMISE Newton at strong field: y/x -> 1. -/
structure Newton (W W' : ℝ → ℝ) : Prop where
  energy : Tendsto (fun x => W x / x ^ 2) atTop (𝓝 1)
  pull : Tendsto (fun x => W' x / x) atTop (𝓝 2)

lemma pow_zero_right (n : ℕ) (hn : n ≠ 0) : Tendsto (fun x : ℝ => x ^ n) (𝓝[>] 0) (𝓝 0) := by
  have : Tendsto (fun x : ℝ => x ^ n) (𝓝 0) (𝓝 (0 ^ n)) := (continuous_pow n).tendsto 0
  rw [zero_pow hn] at this
  exact this.mono_left nhdsWithin_le_nhds

/-- Deep law alone: l = 0 leaves only the scaling with W - V a pure cube. Holds for the total pull and for a separate carrier. -/
theorem deep_only_scaling (W W' : ℝ → ℝ) (V e m β0 : ℝ) (hd : Deep W W' V)
    (h : ∀ x > 0, (e - m) * (x * W' x) + 3 * m * W x = β0) :
    e = 0 ∧ β0 = 3 * m * V ∧ (m = 0 ∨ ∀ x > 0, x * W' x = 3 * (W x - V)) := by
  have ev : ∀ᶠ x : ℝ in 𝓝[>] 0, 0 < x := self_mem_nhdsWithin
  have l1 : Tendsto (fun x => (e - m) * (W' x / x ^ 2 * x ^ 3) + 3 * m * ((W x - V) / x ^ 3 * x ^ 3 + V))
      (𝓝[>] 0) (𝓝 ((e - m) * (2 * 0) + 3 * m * (2 / 3 * 0 + V))) :=
    ((hd.pull.mul (pow_zero_right 3 (by norm_num))).const_mul _).add
      (((hd.energy.mul (pow_zero_right 3 (by norm_num))).add_const V).const_mul _)
  have hb : β0 = 3 * m * V := by
    have : Tendsto (fun _ : ℝ => β0) (𝓝[>] (0:ℝ)) (𝓝 ((e - m) * (2 * 0) + 3 * m * (2 / 3 * 0 + V))) := by
      refine l1.congr' ?_
      filter_upwards [ev] with x hx
      rw [← h x hx]; field_simp; ring
    have := tendsto_nhds_unique this tendsto_const_nhds
    linarith
  have l2 : Tendsto (fun x => (e - m) * (W' x / x ^ 2) + 3 * m * ((W x - V) / x ^ 3)) (𝓝[>] 0)
      (𝓝 ((e - m) * 2 + 3 * m * (2 / 3))) := (hd.pull.const_mul _).add (hd.energy.const_mul _)
  have he : e = 0 := by
    have : Tendsto (fun _ : ℝ => (0:ℝ)) (𝓝[>] (0:ℝ)) (𝓝 ((e - m) * 2 + 3 * m * (2 / 3))) := by
      refine l2.congr' ?_
      filter_upwards [ev] with x hx
      have := h x hx
      rw [hb] at this
      field_simp
      linarith
    have := tendsto_nhds_unique this tendsto_const_nhds
    linarith
  refine ⟨he, hb, ?_⟩
  by_cases hm : m = 0
  · exact Or.inl hm
  · right
    intro x hx
    have := h x hx
    rw [hb, he] at this
    have h2 : m * (x * W' x - 3 * (W x - V)) = 0 := by linarith
    have := (mul_eq_zero.1 h2).resolve_left hm
    linarith

/-- Deep law alone: no symmetry mixes the potential with position (no boost, no rotation, no Born-Infeld type map). -/
theorem deep_no_boost (W W' : ℝ → ℝ) (V a c β : ℝ) (hd : Deep W W' V)
    (h : ∀ x > 0, c * (W x - x * W' x) + a * (W' x / x) = β) : a = 0 ∧ c = 0 := by
  have ev : ∀ᶠ x : ℝ in 𝓝[>] 0, 0 < x := self_mem_nhdsWithin
  have p1 := pow_zero_right 1 (by norm_num)
  have p2 := pow_zero_right 2 (by norm_num)
  have p3 := pow_zero_right 3 (by norm_num)
  have l1 : Tendsto (fun x => c * ((W x - V) / x ^ 3 * x ^ 3 + V - W' x / x ^ 2 * x ^ 3) + a * (W' x / x ^ 2 * x ^ 1))
      (𝓝[>] 0) (𝓝 (c * (2 / 3 * 0 + V - 2 * 0) + a * (2 * 0))) :=
    ((((hd.energy.mul p3).add_const V).sub (hd.pull.mul p3)).const_mul _).add ((hd.pull.mul p1).const_mul _)
  have hb : β = c * V := by
    have : Tendsto (fun _ : ℝ => β) (𝓝[>] (0:ℝ)) (𝓝 (c * (2 / 3 * 0 + V - 2 * 0) + a * (2 * 0))) := by
      refine l1.congr' ?_
      filter_upwards [ev] with x hx
      rw [← h x hx]; field_simp; ring
    have := tendsto_nhds_unique this tendsto_const_nhds
    linarith
  have l2 : Tendsto (fun x => c * ((W x - V) / x ^ 3 * x ^ 2 - W' x / x ^ 2 * x ^ 2) + a * (W' x / x ^ 2))
      (𝓝[>] 0) (𝓝 (c * (2 / 3 * 0 - 2 * 0) + a * 2)) :=
    (((hd.energy.mul p2).sub (hd.pull.mul p2)).const_mul _).add (hd.pull.const_mul _)
  have ha : a = 0 := by
    have : Tendsto (fun _ : ℝ => (0:ℝ)) (𝓝[>] (0:ℝ)) (𝓝 (c * (2 / 3 * 0 - 2 * 0) + a * 2)) := by
      refine l2.congr' ?_
      filter_upwards [ev] with x hx
      have := h x hx
      rw [hb] at this
      field_simp at this ⊢
      linarith
    have := tendsto_nhds_unique this tendsto_const_nhds
    linarith
  refine ⟨ha, ?_⟩
  have l3 : Tendsto (fun x => c * ((W x - V) / x ^ 3 - W' x / x ^ 2)) (𝓝[>] 0) (𝓝 (c * (2 / 3 - 2))) :=
    (hd.energy.sub hd.pull).const_mul _
  have : Tendsto (fun _ : ℝ => (0:ℝ)) (𝓝[>] (0:ℝ)) (𝓝 (c * (2 / 3 - 2))) := by
    refine l3.congr' ?_
    filter_upwards [ev] with x hx
    have := h x hx
    rw [hb, ha] at this
    field_simp
    linarith
  have := tendsto_nhds_unique this tendsto_const_nhds
  linarith

/-- MAIN. Deep law and Newton together: every point symmetry has a = c = 0 and e = m = 0, that is, only shifts,
translations and rotations are left.  None of them moves V. -/
theorem no_symmetry_moves_V (W W' : ℝ → ℝ) (V e m β0 : ℝ) (a c β : Fin 3 → ℝ) (hd : Deep W W' V) (hN : Newton W W')
    (h0 : ∀ x > 0, (e - m) * (x * W' x) + 3 * m * W x = β0)
    (h1 : ∀ i, ∀ x > 0, c i * (W x - x * W' x) + a i * (W' x / x) = β i) :
    e = 0 ∧ m = 0 ∧ a = 0 ∧ c = 0 := by
  obtain ⟨he, hb, -⟩ := deep_only_scaling W W' V e m β0 hd h0
  refine ⟨he, ?_, funext fun i => (deep_no_boost W W' V _ _ _ hd (h1 i)).1,
    funext fun i => (deep_no_boost W W' V _ _ _ hd (h1 i)).2⟩
  have l : Tendsto (fun x => (e - m) * (W' x / x) + 3 * m * (W x / x ^ 2)) atTop (𝓝 ((e - m) * 2 + 3 * m * 1)) :=
    (hN.pull.const_mul _).add (hN.energy.const_mul _)
  have l0 : Tendsto (fun x : ℝ => β0 / x ^ 2) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (tendsto_pow_atTop (by norm_num))
  have : Tendsto (fun x : ℝ => β0 / x ^ 2) atTop (𝓝 ((e - m) * 2 + 3 * m * 1)) := by
    refine l.congr' ?_
    filter_upwards [eventually_gt_atTop 0] with x hx
    rw [← h0 x hx]; field_simp
  have := tendsto_nhds_unique this l0
  rw [he] at this
  linarith

/-- Finite maps. After removing translations and rotations a finite symmetry can only rescale the pull, W(kx) = c W(x) + C
(normaliser argument, RESULT.md).  Deep law and Newton leave k = 1. -/
theorem no_discrete_symmetry (W W' : ℝ → ℝ) (V k c C : ℝ) (hk : 0 < k) (hd : Deep W W' V) (hN : Newton W W')
    (h : ∀ x > 0, W (k * x) = c * W x + C) : k = 1 := by
  have hc : c = k ^ 2 := by
    have t : Tendsto (fun x : ℝ => k * x) atTop atTop := tendsto_id.const_mul_atTop hk
    have l1 : Tendsto (fun x => W (k * x) / (k * x) ^ 2 * k ^ 2) atTop (𝓝 (1 * k ^ 2)) := (hN.energy.comp t).mul_const _
    have l2 : Tendsto (fun x : ℝ => c * (W x / x ^ 2) + C / x ^ 2) atTop (𝓝 (c * 1 + 0)) :=
      (hN.energy.const_mul _).add (tendsto_const_nhds.div_atTop (tendsto_pow_atTop (by norm_num)))
    have l3 : Tendsto (fun x => W (k * x) / (k * x) ^ 2 * k ^ 2) atTop (𝓝 (c * 1 + 0)) := by
      refine l2.congr' ?_
      filter_upwards [eventually_gt_atTop 0] with x hx
      rw [h x hx]; field_simp
    have := tendsto_nhds_unique l1 l3
    linarith
  have ev : ∀ᶠ x : ℝ in 𝓝[>] 0, 0 < x := self_mem_nhdsWithin
  have t : Tendsto (fun x : ℝ => k * x) (𝓝[>] 0) (𝓝[>] 0) := by
    apply tendsto_nhdsWithin_iff.2
    constructor
    · have : Tendsto (fun x : ℝ => k * x) (𝓝 0) (𝓝 (k * 0)) := (continuous_const.mul continuous_id).tendsto 0
      rw [mul_zero] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [ev] with x hx using mul_pos hk hx
  have l1 : Tendsto (fun x => (W (k * x) - V) / (k * x) ^ 3 * k ^ 3) (𝓝[>] 0) (𝓝 (2 / 3 * k ^ 3)) :=
    (hd.energy.comp t).mul_const _
  have p3 := pow_zero_right 3 (by norm_num)
  have hC : C = V - c * V := by
    have a1 : Tendsto (fun x => (W (k * x) - V) / (k * x) ^ 3 * k ^ 3 * x ^ 3 - c * ((W x - V) / x ^ 3 * x ^ 3))
        (𝓝[>] 0) (𝓝 (2 / 3 * k ^ 3 * 0 - c * (2 / 3 * 0))) :=
      (l1.mul p3).sub ((hd.energy.mul p3).const_mul _)
    have a2 : Tendsto (fun _ : ℝ => C + c * V - V) (𝓝[>] (0:ℝ)) (𝓝 (2 / 3 * k ^ 3 * 0 - c * (2 / 3 * 0))) := by
      refine a1.congr' ?_
      filter_upwards [ev] with x hx
      rw [h x hx]; field_simp; ring
    have := tendsto_nhds_unique a2 tendsto_const_nhds
    linarith
  have l2 : Tendsto (fun x => (W (k * x) - V) / (k * x) ^ 3 * k ^ 3) (𝓝[>] 0) (𝓝 (c * (2 / 3))) := by
    refine (hd.energy.const_mul c).congr' ?_
    filter_upwards [ev] with x hx
    rw [h x hx, hC]; field_simp; ring
  have h3 := tendsto_nhds_unique l1 l2
  rw [hc] at h3
  have : k ^ 2 * (k - 1) = 0 := by linarith
  have := (mul_eq_zero.1 this).resolve_left (by positivity)
  linarith

/-! ## 3. Maps that act on the metric and the lapse

PREMISE (derived in RESULT.md): N = exp U, h = exp(-2U) gamma.  Keeping sqrt(gamma) R fixes gamma -> c^2 gamma.  With U -> F(U)
the potential term exp(-2U) W(exp(U) g) must then obey the hypothesis below. -/

/-- A vacuum constant leaves only F = U + ln c, a change of the unit of time. -/
theorem lapse_only_clock_unit (W F F' : ℝ → ℝ) (c : ℝ) (hc : 0 < c) (hV : W 0 ≠ 0)
    (h : ∀ U g, c ^ 2 * (Real.exp (-2 * F U) * W (Real.exp (F U) * (F' U * g / c))) =
      Real.exp (-2 * U) * W (Real.exp U * g)) : ∀ U, F U = U + Real.log c := by
  intro U
  have h1 := h U 0
  simp only [mul_zero, zero_div] at h1
  have h2 : c ^ 2 * Real.exp (-2 * F U) = Real.exp (-2 * U) := by
    apply mul_right_cancel₀ hV; linarith
  have h3 : Real.exp (2 * Real.log c + -2 * F U) = Real.exp (-2 * U) := by
    rw [Real.exp_add, ← h2, two_mul, Real.exp_add, Real.exp_log hc]; ring
  have := Real.exp_injective h3
  linarith

/-- The exchange N -> 1/N of vacuum general relativity is broken by the deep law even when V = 0. -/
theorem lapse_inversion_broken (W W' : ℝ → ℝ) (hd : Deep W W' 0)
    (h : ∀ U, ∀ g > 0, Real.exp (2 * U) * W (Real.exp (-U) * g) = Real.exp (-2 * U) * W (Real.exp U * g)) : False := by
  have ev : ∀ᶠ x : ℝ in 𝓝[>] 0, 0 < x := self_mem_nhdsWithin
  have sc : ∀ k > 0, Tendsto (fun g : ℝ => W (k * g) / g ^ 3) (𝓝[>] 0) (𝓝 (2 / 3 * k ^ 3)) := by
    intro k hk
    have t : Tendsto (fun x : ℝ => k * x) (𝓝[>] 0) (𝓝[>] 0) := by
      apply tendsto_nhdsWithin_iff.2
      constructor
      · have : Tendsto (fun x : ℝ => k * x) (𝓝 0) (𝓝 (k * 0)) := (continuous_const.mul continuous_id).tendsto 0
        rw [mul_zero] at this
        exact this.mono_left nhdsWithin_le_nhds
      · filter_upwards [ev] with x hx using mul_pos hk hx
    refine ((hd.energy.comp t).mul_const (k ^ 3)).congr' ?_
    filter_upwards [ev] with x hx
    simp only [Function.comp, sub_zero]
    field_simp
  have l1 := (sc _ (Real.exp_pos (-1))).const_mul (Real.exp (2 * 1))
  have l2 := (sc _ (Real.exp_pos 1)).const_mul (Real.exp (-2 * 1))
  have l3 : Tendsto (fun g : ℝ => Real.exp (2 * 1) * (W (Real.exp (-1) * g) / g ^ 3)) (𝓝[>] 0)
      (𝓝 (Real.exp (-2 * 1) * (2 / 3 * Real.exp 1 ^ 3))) := by
    refine l2.congr' ?_
    filter_upwards [ev] with g hg
    have := h 1 g hg
    rw [← mul_div_assoc, ← mul_div_assoc, this]
  have h4 := tendsto_nhds_unique l1 l3
  rw [← Real.exp_nat_mul, ← Real.exp_nat_mul] at h4
  have h5 : Real.exp (2 * 1) * Real.exp (((3:ℕ):ℝ) * -1) = Real.exp (-2 * 1) * Real.exp (((3:ℕ):ℝ) * 1) :=
    mul_left_cancel₀ (show (2 / 3 : ℝ) ≠ 0 by norm_num) (by rw [mul_left_comm, h4, mul_left_comm])
  rw [← Real.exp_add, ← Real.exp_add] at h5
  have := Real.exp_injective h5
  norm_num at this

/-- B1. Dropping the deep law allows maps that mix potential and position (l = 1 with c = 1, no total derivative). With F > 0
at zero field (dark energy of the right sign) and y > 0, the slope obeys x F' <= F: no pull at which y grows without bound, no level. -/
theorem boost_positive_vacuum_no_level (F F' : ℝ → ℝ) (a X : ℝ) (hX : 0 < X)
    (h : ∀ x, 0 < x → x < X → F x - x * F' x + a * (F' x / x) = 0)
    (hF : ∀ x, 0 < x → x < X → 0 < F x) (hF' : ∀ x, 0 < x → x < X → 0 < F' x) :
    ∀ x, 0 < x → x < X → x * F' x ≤ F x := by
  have ha : a ≤ 0 := by
    by_contra hc
    push Not at hc
    set z := min (X / 2) (min a 1) with hz
    have z0 : 0 < z := lt_min (by linarith) (lt_min hc one_pos)
    have zX : z < X := lt_of_le_of_lt (min_le_left _ _) (by linarith)
    have za : z ≤ a := (min_le_right _ _).trans (min_le_left _ _)
    have z1 : z ≤ 1 := (min_le_right _ _).trans (min_le_right _ _)
    have h1 := h z z0 zX
    have h2 := hF z z0 zX
    have h3 := hF' z z0 zX
    have h4 : z * F' z ≤ a * (F' z / z) := by
      rw [← mul_div_assoc, le_div_iff₀ z0]
      nlinarith [mul_le_mul_of_nonneg_right (show z * z ≤ a by nlinarith) h3.le]
    linarith
  intro x hx hxX
  have h1 := h x hx hxX
  have : a * (F' x / x) ≤ 0 := mul_nonpos_of_nonpos_of_nonneg ha (div_pos (hF' x hx hxX) hx).le
  linarith

/-! ## 4. Exchange between solutions (SHO20), general weight

X = total pull at the self-dual point s = X^2/(1+X), adopted law below it.
I(X) = Int_0^s y p'(y) dy = Int_0^X x^2/(1+x)^3 dx,  p'(s) = 1/(X(X+2)). -/

def I (X : ℝ) : ℝ := Real.log (1 + X) + 2 / (1 + X) - 1 / (2 * (1 + X) ^ 2) - 3 / 2
def sd (X : ℝ) : ℝ := X ^ 2 / (1 + X)

theorem I_zero : I 0 = 0 := by norm_num [I]

/-- I is the integral named above: right derivative and I(0) = 0. -/
theorem I_deriv (X : ℝ) (hX : 0 ≤ X) : HasDerivAt I (X ^ 2 / (1 + X) ^ 3) X := by
  have h0 : (1 + X) ≠ 0 := by positivity
  have hb : HasDerivAt (fun z : ℝ => 1 + z) 1 X := (hasDerivAt_id X).const_add 1
  have h1 := hb.log h0
  have h2 := (hasDerivAt_const X (2:ℝ)).div hb h0
  have h3 := (hasDerivAt_const X (1:ℝ)).div ((hb.pow 2).const_mul 2) (by show 2 * (1 + X) ^ 2 ≠ 0; positivity)
  have h4 := ((h1.add h2).sub h3).sub_const (3 / 2)
  refine (show HasDerivAt I _ X from h4).congr_deriv ?_
  have e : (0 * (2 * (1 + X) ^ 2) - 1 * (2 * (((2:ℕ):ℝ) * (1 + X) ^ (2 - 1) * 1))) / (2 * (1 + X) ^ 2) ^ 2 =
      -1 / (1 + X) ^ 3 := by push_cast; field_simp; norm_num
  show 1 / (1 + X) + (0 * (1 + X) - 2 * 1) / (1 + X) ^ 2 -
    (0 * (2 * (1 + X) ^ 2) - 1 * (2 * (((2:ℕ):ℝ) * (1 + X) ^ (2 - 1) * 1))) / (2 * (1 + X) ^ 2) ^ 2 = _
  rw [e]
  field_simp
  ring

/-- PREMISES: L(y) = g(y) L(b/y) near s = sqrt b, L smooth at s.  Then 2 s L'(s) = s g'(s) L(s). -/
theorem corner (L g : ℝ → ℝ) (s dL dg : ℝ) (hs : 0 < s) (hL : HasDerivAt L dL s) (hg : HasDerivAt g dg s) (hg1 : g s = 1)
    (h : ∀ y > 0, L y = g y * L (s ^ 2 / y)) : 2 * dL = dg * L s := by
  have hb : s ^ 2 / s = s := by field_simp
  have h1 : HasDerivAt (fun y : ℝ => s ^ 2 / y) (-1) s := by
    have := (hasDerivAt_const s (s ^ 2)).div (hasDerivAt_id s) hs.ne'
    refine (show HasDerivAt (fun y : ℝ => s ^ 2 / y) _ s from this).congr_deriv ?_
    show (0 * s - s ^ 2 * 1) / s ^ 2 = -1
    field_simp
    ring
  have h2 : HasDerivAt (fun y => L (s ^ 2 / y)) (dL * -1) s := by
    have hL' : HasDerivAt L dL (s ^ 2 / s) := by rw [hb]; exact hL
    exact hL'.comp s h1
  have h3 := hg.mul h2
  have h4 : HasDerivAt L (dg * L (s ^ 2 / s) + g s * (dL * -1)) s := by
    refine h3.congr_of_eventuallyEq ?_
    filter_upwards [lt_mem_nhds hs] with y hy using h y hy
  have := hL.unique h4
  rw [hb, hg1] at this
  linarith

/-- The extra pull of SHO20 rises above s: its slope there is (2 I - z^2 p'(z))/b with z = b/y, and this is positive. -/
theorem sho20_pull_rises (X : ℝ) (hX : 0 < X) : 0 < 2 * I X - sd X ^ 2 * (1 / (X * (X + 2))) := by
  let H : ℝ → ℝ := fun z => 2 * I z - z ^ 3 / ((1 + z) ^ 2 * (z + 2))
  have hd : ∀ z, 0 ≤ z → HasDerivAt H (2 * z ^ 2 / ((1 + z) * (z + 2) ^ 2)) z := by
    intro z hz
    have hb : HasDerivAt (fun z : ℝ => 1 + z) 1 z := (hasDerivAt_id z).const_add 1
    have hc : HasDerivAt (fun z : ℝ => z + 2) 1 z := (hasDerivAt_id z).add_const 2
    have hq := ((hasDerivAt_id z).pow 3).div ((hb.pow 2).mul hc) (by show (1 + z) ^ 2 * (z + 2) ≠ 0; positivity)
    have := ((I_deriv z hz).const_mul 2).sub hq
    refine (show HasDerivAt H _ z from this).congr_deriv ?_
    show 2 * (z ^ 2 / (1 + z) ^ 3) - (((3:ℕ):ℝ) * z ^ (3 - 1) * 1 * ((1 + z) ^ 2 * (z + 2)) -
      z ^ 3 * (((2:ℕ):ℝ) * (1 + z) ^ (2 - 1) * 1 * (z + 2) + (1 + z) ^ 2 * 1)) / ((1 + z) ^ 2 * (z + 2)) ^ 2 = _
    push_cast
    field_simp
    ring
  have hm : StrictMonoOn H (Ici 0) := by
    apply strictMonoOn_of_deriv_pos (convex_Ici 0)
    · exact fun z hz => (hd z hz).continuousAt.continuousWithinAt
    · intro z hz
      rw [interior_Ici] at hz
      have hz' : 0 < z := hz
      rw [(hd z hz'.le).deriv]; positivity
  have h1 := hm (self_mem_Ici) (mem_Ici.2 hX.le) hX
  have h0 : H 0 = 0 := by simp [H, I_zero]
  rw [h0] at h1
  have : sd X ^ 2 * (1 / (X * (X + 2))) = X ^ 3 / ((1 + X) ^ 2 * (X + 2)) := by unfold sd; field_simp
  rw [this]; exact h1

/-- SHO20 is a MISS: any self-dual point with weight y^2/b has X < 3, hence V < 81/16 and kappa > 2.2. -/
theorem sho20_miss (X k : ℝ) (hX : 0 < X) (hk : 0 < k) (hc : sd X ^ 2 * (1 / (X * (X + 2))) = I X)
    (hkap : k ^ 2 = 8 * Real.pi / sd X ^ 2) : 2.2 < k := by
  let H : ℝ → ℝ := fun z => I z - z ^ 3 / ((1 + z) ^ 2 * (z + 2))
  have hd : ∀ z, 0 ≤ z → HasDerivAt H (z ^ 2 * (z ^ 2 - 2) / ((1 + z) ^ 3 * (z + 2) ^ 2)) z := by
    intro z hz
    have hb : HasDerivAt (fun z : ℝ => 1 + z) 1 z := (hasDerivAt_id z).const_add 1
    have hc : HasDerivAt (fun z : ℝ => z + 2) 1 z := (hasDerivAt_id z).add_const 2
    have hq := ((hasDerivAt_id z).pow 3).div ((hb.pow 2).mul hc) (by show (1 + z) ^ 2 * (z + 2) ≠ 0; positivity)
    have := (I_deriv z hz).sub hq
    refine (show HasDerivAt H _ z from this).congr_deriv ?_
    show z ^ 2 / (1 + z) ^ 3 - (((3:ℕ):ℝ) * z ^ (3 - 1) * 1 * ((1 + z) ^ 2 * (z + 2)) -
      z ^ 3 * (((2:ℕ):ℝ) * (1 + z) ^ (2 - 1) * 1 * (z + 2) + (1 + z) ^ 2 * 1)) / ((1 + z) ^ 2 * (z + 2)) ^ 2 = _
    push_cast
    field_simp
    ring
  have hm : MonotoneOn H (Ici 3) := by
    apply monotoneOn_of_deriv_nonneg (convex_Ici 3)
    · exact fun z hz => (hd z (by have : (3:ℝ) ≤ z := hz; linarith)).continuousAt.continuousWithinAt
    · intro z hz
      rw [interior_Ici] at hz
      have : (3:ℝ) < z := hz
      exact (hd z (by linarith)).differentiableAt.differentiableWithinAt
    · intro z hz
      rw [interior_Ici] at hz
      have h3 : (3:ℝ) < z := hz
      rw [(hd z (by linarith)).deriv]
      have : 0 ≤ z ^ 2 - 2 := by nlinarith
      positivity
  have hX3 : X < 3 := by
    by_contra hge
    push Not at hge
    have h1 := hm (self_mem_Ici) (mem_Ici.2 hge) hge
    have hl : Real.log (1 + 3) = 2 * Real.log 2 := by
      rw [show (1 + 3 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; norm_num
    have h3 : 0 < H 3 := by
      simp only [H, I]; rw [hl]
      have := Real.log_two_gt_d9
      norm_num; linarith
    have e : sd X ^ 2 * (1 / (X * (X + 2))) = X ^ 3 / ((1 + X) ^ 2 * (X + 2)) := by unfold sd; field_simp
    rw [e] at hc
    have : H X = 0 := by simp only [H]; linarith
    linarith
  have hs0 : 0 < sd X := by unfold sd; positivity
  have hs : sd X < 9 / 4 := by unfold sd; rw [div_lt_iff₀ (by linarith)]; nlinarith
  have hs2 : sd X ^ 2 < 81 / 16 := by nlinarith
  have hp := Real.pi_gt_d2
  have : 4.84 < k ^ 2 := by
    rw [hkap, lt_div_iff₀ (by positivity)]; nlinarith
  nlinarith

/-- PREMISES: exchange with weight (y^2/b) m(y/s), m -> 1/t at strong field, Newton at strong field.  Then V = t b. -/
theorem weight_sets_vacuum (L m : ℝ → ℝ) (s t V : ℝ) (hs : 0 < s) (ht : 0 < t)
    (h : ∀ y > 0, L y = y ^ 2 / s ^ 2 * m (y / s) * L (s ^ 2 / y))
    (h0 : Tendsto L (𝓝[>] 0) (𝓝 V)) (hm : Tendsto m atTop (𝓝 (1 / t)))
    (hN : Tendsto (fun y => L y / y ^ 2) atTop (𝓝 1)) : V = t * s ^ 2 := by
  have t1 : Tendsto (fun y : ℝ => s ^ 2 / y) atTop (𝓝[>] 0) := tendsto_nhdsWithin_iff.2
    ⟨tendsto_const_nhds.div_atTop tendsto_id, (eventually_gt_atTop 0).mono fun y hy => div_pos (by positivity) hy⟩
  have t2 : Tendsto (fun y : ℝ => y / s) atTop atTop := tendsto_id.atTop_div_const hs
  have l1 := ((hm.comp t2).mul (h0.comp t1)).div_const (s ^ 2)
  have l2 : Tendsto (fun y => L y / y ^ 2) atTop (𝓝 (1 / t * V / s ^ 2)) := by
    refine l1.congr' ?_
    filter_upwards [eventually_gt_atTop 0] with y hy
    simp only [Function.comp]
    rw [h y hy]; field_simp
  have := tendsto_nhds_unique hN l2
  field_simp at this
  linarith

/-- NO SELECTION. With the weight m(u) = (u^2+t)/(1+t u^2) the no-corner condition is s^2 p'(s) (1+t) = 2 I and V = t s^2.
For every kappa > 0 there is a t > 0 and a self-dual point that satisfy both, always with the adopted law below s. -/
theorem every_kappa_occurs (k : ℝ) (hk : 0 < k) :
    ∃ X > 0, ∃ t > 0, sd X ^ 2 * (1 / (X * (X + 2))) * (1 + t) = 2 * I X ∧ k ^ 2 = 8 * Real.pi / (t * sd X ^ 2) := by
  set V := 8 * Real.pi / k ^ 2 with hVd
  have hV : 0 < V := by have := Real.pi_pos; positivity
  let f : ℝ → ℝ := fun X => 2 * I X * (X * (X + 2)) - (sd X ^ 2 + V)
  have hIle : ∀ X, 0 ≤ X → I X ≤ X := by
    intro X hX
    have h1 : Real.log (1 + X) ≤ X := by have := Real.log_le_sub_one_of_pos (show 0 < 1 + X by linarith); linarith
    have h2 : 2 / (1 + X) - 1 / (2 * (1 + X) ^ 2) - 3 / 2 ≤ 0 := by
      have : 2 / (1 + X) - 1 / (2 * (1 + X) ^ 2) - 3 / 2 = -(X * (3 * X + 2)) / (2 * (1 + X) ^ 2) := by field_simp; ring
      rw [this]
      exact div_nonpos_of_nonpos_of_nonneg (by nlinarith) (by positivity)
    unfold I; linarith
  have hlow : ∃ x, 0 < x ∧ x ≤ 1 ∧ f x ≤ 0 := by
    refine ⟨min 1 (V / 6), lt_min one_pos (by linarith), min_le_left _ _, ?_⟩
    set x := min 1 (V / 6) with hx
    have x0 : 0 < x := lt_min one_pos (by linarith)
    have x1 : x ≤ 1 := min_le_left _ _
    have x2 : x ≤ V / 6 := min_le_right _ _
    have hq : x * (x + 2) ≤ 3 := by nlinarith
    have hq0 : 0 ≤ x * (x + 2) := by positivity
    have h1 : 2 * I x * (x * (x + 2)) ≤ 2 * x * 3 := by
      calc 2 * I x * (x * (x + 2)) ≤ 2 * x * (x * (x + 2)) :=
            mul_le_mul_of_nonneg_right (by linarith [hIle x x0.le]) hq0
        _ ≤ 2 * x * 3 := mul_le_mul_of_nonneg_left hq (by linarith)
    have : 0 ≤ sd x ^ 2 := sq_nonneg _
    simp only [f]; linarith
  have hhigh : ∃ x, 1 ≤ x ∧ 0 ≤ f x := by
    refine ⟨Real.exp (V + 5), Real.one_le_exp (by linarith), ?_⟩
    set x := Real.exp (V + 5) with hx
    have x1 : 1 ≤ x := Real.one_le_exp (by linarith)
    have h1 : V + 5 ≤ Real.log (1 + x) := by
      rw [Real.le_log_iff_exp_le (by linarith)]; linarith
    have h2 : 1 / (2 * (1 + x) ^ 2) ≤ 2 / (1 + x) := by
      rw [div_le_div_iff₀ (by positivity) (by positivity)]; nlinarith
    have h3 : V + 3 ≤ I x := by unfold I; linarith
    have h4 : sd x ^ 2 ≤ x ^ 2 := by
      have : sd x ≤ x := by unfold sd; rw [div_le_iff₀ (by linarith)]; nlinarith
      have : 0 ≤ sd x := by unfold sd; positivity
      nlinarith
    have h5 : 2 * (V + 3) * (x * (x + 2)) ≤ 2 * I x * (x * (x + 2)) :=
      mul_le_mul_of_nonneg_right (by linarith) (by positivity)
    simp only [f]
    nlinarith [mul_pos hV (show 0 < x by linarith), mul_nonneg hV.le (show 0 ≤ x ^ 2 - 1 by nlinarith)]
  obtain ⟨x, x0, x1, hx⟩ := hlow
  obtain ⟨z, z1, hz⟩ := hhigh
  have hc : ContinuousOn f (Icc x z) := by
    intro w hw
    have w0 : 0 < w := lt_of_lt_of_le x0 hw.1
    have hI := (I_deriv w w0.le).continuousAt
    have hS : ContinuousAt sd w := by
      unfold sd
      exact (continuousAt_id.pow 2).div (continuousAt_const.add continuousAt_id) (by show 1 + w ≠ 0; positivity)
    exact (((continuousAt_const.mul hI).mul (continuousAt_id.mul (continuousAt_id.add continuousAt_const))).sub
      ((hS.pow 2).add continuousAt_const)).continuousWithinAt
  obtain ⟨X, hXm, hX⟩ := intermediate_value_Icc (x1.trans z1) hc ⟨hx, hz⟩
  have X0 : 0 < X := lt_of_lt_of_le x0 hXm.1
  have s0 : 0 < sd X := by unfold sd; positivity
  refine ⟨X, X0, V / sd X ^ 2, by positivity, ?_, ?_⟩
  · simp only [f] at hX
    have e : sd X ^ 2 * (1 / (X * (X + 2))) * (1 + V / sd X ^ 2) = (sd X ^ 2 + V) / (X * (X + 2)) := by field_simp
    rw [e, div_eq_iff (by positivity)]; linarith
  · have := Real.pi_pos
    rw [div_mul_cancel₀ _ (by positivity), hVd]; field_simp


/-! # False copies -/

theorem contact_is_point_wrong (A : Matrix (Fin 3) (Fin 3) ℝ) (hA : A.transpose = A) (u v : ℝ) (hu : u ≠ 0) (hv : v = v)
    (h : mixedCof A (Matrix.diagonal ![u, v, v]) = 0) : A = 0 := by
  have s01 : A 1 0 = A 0 1 := congrFun (congrFun hA 0) 1
  have s02 : A 2 0 = A 0 2 := congrFun (congrFun hA 0) 2
  have s12 : A 2 1 = A 1 2 := congrFun (congrFun hA 1) 2
  have e00 := congrFun (congrFun h 0) 0
  have e11 := congrFun (congrFun h 1) 1
  have e22 := congrFun (congrFun h 2) 2
  have e01 := congrFun (congrFun h 0) 1
  have e02 := congrFun (congrFun h 0) 2
  have e12 := congrFun (congrFun h 1) 2
  simp [mixedCof, Matrix.adjugate_fin_three, Matrix.diagonal] at e00 e11 e22 e01 e02 e12
  have k01 : A 0 1 = 0 := by
    have : v * A 0 1 = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_left hv
  have k02 : A 0 2 = 0 := by
    have : v * A 0 2 = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_left hv
  have k12 : A 1 2 = 0 := by
    have : u * A 1 2 = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_left hu
  have t : A 1 1 + A 2 2 = 0 := by
    have : v * (A 1 1 + A 2 2) = 0 := by linarith
    exact (mul_eq_zero.1 this).resolve_left hv
  have d : A 1 1 = A 2 2 := by
    have : u * (A 1 1 - A 2 2) = 0 := by linarith
    have := (mul_eq_zero.1 this).resolve_left hu
    linarith
  have k11 : A 1 1 = 0 := by linarith
  have k22 : A 2 2 = 0 := by linarith
  have k00 : A 0 0 = 0 := by
    have : v * A 0 0 = 0 := by
      have : u * A 1 1 = 0 := by simp [k11]
      linarith
    exact (mul_eq_zero.1 this).resolve_left hv
  ext i j
  fin_cases i <;> fin_cases j <;> simp [*]

theorem deep_only_scaling_wrong (W W' : ℝ → ℝ) (V e m β0 : ℝ) (hd : Deep W W' V)
    (h : ∀ x > 0, (e - m) * (x * W' x) + 3 * m * W x = β0) :
    e = 0 ∧ β0 = 3 * m * V ∧ (m = 0 ∨ ∀ x > 0, x * W' x = 2 * (W x - V)) := by
  have ev : ∀ᶠ x : ℝ in 𝓝[>] 0, 0 < x := self_mem_nhdsWithin
  have l1 : Tendsto (fun x => (e - m) * (W' x / x ^ 2 * x ^ 3) + 3 * m * ((W x - V) / x ^ 3 * x ^ 3 + V))
      (𝓝[>] 0) (𝓝 ((e - m) * (2 * 0) + 3 * m * (2 / 3 * 0 + V))) :=
    ((hd.pull.mul (pow_zero_right 3 (by norm_num))).const_mul _).add
      (((hd.energy.mul (pow_zero_right 3 (by norm_num))).add_const V).const_mul _)
  have hb : β0 = 3 * m * V := by
    have : Tendsto (fun _ : ℝ => β0) (𝓝[>] (0:ℝ)) (𝓝 ((e - m) * (2 * 0) + 3 * m * (2 / 3 * 0 + V))) := by
      refine l1.congr' ?_
      filter_upwards [ev] with x hx
      rw [← h x hx]; field_simp; ring
    have := tendsto_nhds_unique this tendsto_const_nhds
    linarith
  have l2 : Tendsto (fun x => (e - m) * (W' x / x ^ 2) + 3 * m * ((W x - V) / x ^ 3)) (𝓝[>] 0)
      (𝓝 ((e - m) * 2 + 3 * m * (2 / 3))) := (hd.pull.const_mul _).add (hd.energy.const_mul _)
  have he : e = 0 := by
    have : Tendsto (fun _ : ℝ => (0:ℝ)) (𝓝[>] (0:ℝ)) (𝓝 ((e - m) * 2 + 3 * m * (2 / 3))) := by
      refine l2.congr' ?_
      filter_upwards [ev] with x hx
      have := h x hx
      rw [hb] at this
      field_simp
      linarith
    have := tendsto_nhds_unique this tendsto_const_nhds
    linarith
  refine ⟨he, hb, ?_⟩
  by_cases hm : m = 0
  · exact Or.inl hm
  · right
    intro x hx
    have := h x hx
    rw [hb, he] at this
    have h2 : m * (x * W' x - 3 * (W x - V)) = 0 := by linarith
    have := (mul_eq_zero.1 h2).resolve_left hm
    linarith

theorem deep_no_boost_wrong (W W' : ℝ → ℝ) (V a c β : ℝ) (hd : Deep W W' V)
    (h : ∀ x > 0, c * (W x - x * W' x) + a * (W' x / x) = β) : a = 0 ∧ c = 1 := by
  have ev : ∀ᶠ x : ℝ in 𝓝[>] 0, 0 < x := self_mem_nhdsWithin
  have p1 := pow_zero_right 1 (by norm_num)
  have p2 := pow_zero_right 2 (by norm_num)
  have p3 := pow_zero_right 3 (by norm_num)
  have l1 : Tendsto (fun x => c * ((W x - V) / x ^ 3 * x ^ 3 + V - W' x / x ^ 2 * x ^ 3) + a * (W' x / x ^ 2 * x ^ 1))
      (𝓝[>] 0) (𝓝 (c * (2 / 3 * 0 + V - 2 * 0) + a * (2 * 0))) :=
    ((((hd.energy.mul p3).add_const V).sub (hd.pull.mul p3)).const_mul _).add ((hd.pull.mul p1).const_mul _)
  have hb : β = c * V := by
    have : Tendsto (fun _ : ℝ => β) (𝓝[>] (0:ℝ)) (𝓝 (c * (2 / 3 * 0 + V - 2 * 0) + a * (2 * 0))) := by
      refine l1.congr' ?_
      filter_upwards [ev] with x hx
      rw [← h x hx]; field_simp; ring
    have := tendsto_nhds_unique this tendsto_const_nhds
    linarith
  have l2 : Tendsto (fun x => c * ((W x - V) / x ^ 3 * x ^ 2 - W' x / x ^ 2 * x ^ 2) + a * (W' x / x ^ 2))
      (𝓝[>] 0) (𝓝 (c * (2 / 3 * 0 - 2 * 0) + a * 2)) :=
    (((hd.energy.mul p2).sub (hd.pull.mul p2)).const_mul _).add (hd.pull.const_mul _)
  have ha : a = 0 := by
    have : Tendsto (fun _ : ℝ => (0:ℝ)) (𝓝[>] (0:ℝ)) (𝓝 (c * (2 / 3 * 0 - 2 * 0) + a * 2)) := by
      refine l2.congr' ?_
      filter_upwards [ev] with x hx
      have := h x hx
      rw [hb] at this
      field_simp at this ⊢
      linarith
    have := tendsto_nhds_unique this tendsto_const_nhds
    linarith
  refine ⟨ha, ?_⟩
  have l3 : Tendsto (fun x => c * ((W x - V) / x ^ 3 - W' x / x ^ 2)) (𝓝[>] 0) (𝓝 (c * (2 / 3 - 2))) :=
    (hd.energy.sub hd.pull).const_mul _
  have : Tendsto (fun _ : ℝ => (0:ℝ)) (𝓝[>] (0:ℝ)) (𝓝 (c * (2 / 3 - 2))) := by
    refine l3.congr' ?_
    filter_upwards [ev] with x hx
    have := h x hx
    rw [hb, ha] at this
    field_simp
    linarith
  have := tendsto_nhds_unique this tendsto_const_nhds
  linarith

theorem no_symmetry_moves_V_wrong (W W' : ℝ → ℝ) (V e m β0 : ℝ) (a c β : Fin 3 → ℝ) (hd : Deep W W' V) (hN : Newton W W')
    (h0 : ∀ x > 0, (e - m) * (x * W' x) + 3 * m * W x = β0)
    (h1 : ∀ i, ∀ x > 0, c i * (W x - x * W' x) + a i * (W' x / x) = β i) :
    e = 0 ∧ m = 1 ∧ a = 0 ∧ c = 0 := by
  obtain ⟨he, hb, -⟩ := deep_only_scaling W W' V e m β0 hd h0
  refine ⟨he, ?_, funext fun i => (deep_no_boost W W' V _ _ _ hd (h1 i)).1,
    funext fun i => (deep_no_boost W W' V _ _ _ hd (h1 i)).2⟩
  have l : Tendsto (fun x => (e - m) * (W' x / x) + 3 * m * (W x / x ^ 2)) atTop (𝓝 ((e - m) * 2 + 3 * m * 1)) :=
    (hN.pull.const_mul _).add (hN.energy.const_mul _)
  have l0 : Tendsto (fun x : ℝ => β0 / x ^ 2) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (tendsto_pow_atTop (by norm_num))
  have : Tendsto (fun x : ℝ => β0 / x ^ 2) atTop (𝓝 ((e - m) * 2 + 3 * m * 1)) := by
    refine l.congr' ?_
    filter_upwards [eventually_gt_atTop 0] with x hx
    rw [← h0 x hx]; field_simp
  have := tendsto_nhds_unique this l0
  rw [he] at this
  linarith

theorem no_discrete_symmetry_wrong (W W' : ℝ → ℝ) (V k c C : ℝ) (hk : 0 < k) (hd : Deep W W' V) (hN : Newton W W')
    (h : ∀ x > 0, W (k * x) = c * W x + C) : k = 2 := by
  have hc : c = k ^ 2 := by
    have t : Tendsto (fun x : ℝ => k * x) atTop atTop := tendsto_id.const_mul_atTop hk
    have l1 : Tendsto (fun x => W (k * x) / (k * x) ^ 2 * k ^ 2) atTop (𝓝 (1 * k ^ 2)) := (hN.energy.comp t).mul_const _
    have l2 : Tendsto (fun x : ℝ => c * (W x / x ^ 2) + C / x ^ 2) atTop (𝓝 (c * 1 + 0)) :=
      (hN.energy.const_mul _).add (tendsto_const_nhds.div_atTop (tendsto_pow_atTop (by norm_num)))
    have l3 : Tendsto (fun x => W (k * x) / (k * x) ^ 2 * k ^ 2) atTop (𝓝 (c * 1 + 0)) := by
      refine l2.congr' ?_
      filter_upwards [eventually_gt_atTop 0] with x hx
      rw [h x hx]; field_simp
    have := tendsto_nhds_unique l1 l3
    linarith
  have ev : ∀ᶠ x : ℝ in 𝓝[>] 0, 0 < x := self_mem_nhdsWithin
  have t : Tendsto (fun x : ℝ => k * x) (𝓝[>] 0) (𝓝[>] 0) := by
    apply tendsto_nhdsWithin_iff.2
    constructor
    · have : Tendsto (fun x : ℝ => k * x) (𝓝 0) (𝓝 (k * 0)) := (continuous_const.mul continuous_id).tendsto 0
      rw [mul_zero] at this
      exact this.mono_left nhdsWithin_le_nhds
    · filter_upwards [ev] with x hx using mul_pos hk hx
  have l1 : Tendsto (fun x => (W (k * x) - V) / (k * x) ^ 3 * k ^ 3) (𝓝[>] 0) (𝓝 (2 / 3 * k ^ 3)) :=
    (hd.energy.comp t).mul_const _
  have p3 := pow_zero_right 3 (by norm_num)
  have hC : C = V - c * V := by
    have a1 : Tendsto (fun x => (W (k * x) - V) / (k * x) ^ 3 * k ^ 3 * x ^ 3 - c * ((W x - V) / x ^ 3 * x ^ 3))
        (𝓝[>] 0) (𝓝 (2 / 3 * k ^ 3 * 0 - c * (2 / 3 * 0))) :=
      (l1.mul p3).sub ((hd.energy.mul p3).const_mul _)
    have a2 : Tendsto (fun _ : ℝ => C + c * V - V) (𝓝[>] (0:ℝ)) (𝓝 (2 / 3 * k ^ 3 * 0 - c * (2 / 3 * 0))) := by
      refine a1.congr' ?_
      filter_upwards [ev] with x hx
      rw [h x hx]; field_simp; ring
    have := tendsto_nhds_unique a2 tendsto_const_nhds
    linarith
  have l2 : Tendsto (fun x => (W (k * x) - V) / (k * x) ^ 3 * k ^ 3) (𝓝[>] 0) (𝓝 (c * (2 / 3))) := by
    refine (hd.energy.const_mul c).congr' ?_
    filter_upwards [ev] with x hx
    rw [h x hx, hC]; field_simp; ring
  have h3 := tendsto_nhds_unique l1 l2
  rw [hc] at h3
  have : k ^ 2 * (k - 1) = 0 := by linarith
  have := (mul_eq_zero.1 this).resolve_left (by positivity)
  linarith

theorem lapse_only_clock_unit_wrong (W F F' : ℝ → ℝ) (c : ℝ) (hc : 0 < c) (hV : W 0 ≠ 0)
    (h : ∀ U g, c ^ 2 * (Real.exp (-2 * F U) * W (Real.exp (F U) * (F' U * g / c))) =
      Real.exp (-2 * U) * W (Real.exp U * g)) : ∀ U, F U = U - Real.log c := by
  intro U
  have h1 := h U 0
  simp only [mul_zero, zero_div] at h1
  have h2 : c ^ 2 * Real.exp (-2 * F U) = Real.exp (-2 * U) := by
    apply mul_right_cancel₀ hV; linarith
  have h3 : Real.exp (2 * Real.log c + -2 * F U) = Real.exp (-2 * U) := by
    rw [Real.exp_add, ← h2, two_mul, Real.exp_add, Real.exp_log hc]; ring
  have := Real.exp_injective h3
  linarith

theorem lapse_inversion_broken_wrong (W W' : ℝ → ℝ) (hd : Deep W W' 0)
    (h : ∀ U, ∀ g > 0, Real.exp (3 * U) * W (Real.exp (-U) * g) = Real.exp (-3 * U) * W (Real.exp U * g)) : False := by
  have ev : ∀ᶠ x : ℝ in 𝓝[>] 0, 0 < x := self_mem_nhdsWithin
  have sc : ∀ k > 0, Tendsto (fun g : ℝ => W (k * g) / g ^ 3) (𝓝[>] 0) (𝓝 (2 / 3 * k ^ 3)) := by
    intro k hk
    have t : Tendsto (fun x : ℝ => k * x) (𝓝[>] 0) (𝓝[>] 0) := by
      apply tendsto_nhdsWithin_iff.2
      constructor
      · have : Tendsto (fun x : ℝ => k * x) (𝓝 0) (𝓝 (k * 0)) := (continuous_const.mul continuous_id).tendsto 0
        rw [mul_zero] at this
        exact this.mono_left nhdsWithin_le_nhds
      · filter_upwards [ev] with x hx using mul_pos hk hx
    refine ((hd.energy.comp t).mul_const (k ^ 3)).congr' ?_
    filter_upwards [ev] with x hx
    simp only [Function.comp, sub_zero]
    field_simp
  have l1 := (sc _ (Real.exp_pos (-1))).const_mul (Real.exp (2 * 1))
  have l2 := (sc _ (Real.exp_pos 1)).const_mul (Real.exp (-2 * 1))
  have l3 : Tendsto (fun g : ℝ => Real.exp (2 * 1) * (W (Real.exp (-1) * g) / g ^ 3)) (𝓝[>] 0)
      (𝓝 (Real.exp (-2 * 1) * (2 / 3 * Real.exp 1 ^ 3))) := by
    refine l2.congr' ?_
    filter_upwards [ev] with g hg
    have := h 1 g hg
    rw [← mul_div_assoc, ← mul_div_assoc, this]
  have h4 := tendsto_nhds_unique l1 l3
  rw [← Real.exp_nat_mul, ← Real.exp_nat_mul] at h4
  have h5 : Real.exp (2 * 1) * Real.exp (((3:ℕ):ℝ) * -1) = Real.exp (-2 * 1) * Real.exp (((3:ℕ):ℝ) * 1) :=
    mul_left_cancel₀ (show (2 / 3 : ℝ) ≠ 0 by norm_num) (by rw [mul_left_comm, h4, mul_left_comm])
  rw [← Real.exp_add, ← Real.exp_add] at h5
  have := Real.exp_injective h5
  norm_num at this

theorem boost_positive_vacuum_no_level_wrong (F F' : ℝ → ℝ) (a X : ℝ) (hX : 0 < X)
    (h : ∀ x, 0 < x → x < X → F x - x * F' x + a * (F' x / x) = 0)
    (hF : ∀ x, 0 < x → x < X → 0 < F x) (hF' : ∀ x, 0 < x → x < X → 0 < F' x) :
    ∀ x, 0 < x → x < X → 2 * (x * F' x) ≤ F x := by
  have ha : a ≤ 0 := by
    by_contra hc
    push Not at hc
    set z := min (X / 2) (min a 1) with hz
    have z0 : 0 < z := lt_min (by linarith) (lt_min hc one_pos)
    have zX : z < X := lt_of_le_of_lt (min_le_left _ _) (by linarith)
    have za : z ≤ a := (min_le_right _ _).trans (min_le_left _ _)
    have z1 : z ≤ 1 := (min_le_right _ _).trans (min_le_right _ _)
    have h1 := h z z0 zX
    have h2 := hF z z0 zX
    have h3 := hF' z z0 zX
    have h4 : z * F' z ≤ a * (F' z / z) := by
      rw [← mul_div_assoc, le_div_iff₀ z0]
      nlinarith [mul_le_mul_of_nonneg_right (show z * z ≤ a by nlinarith) h3.le]
    linarith
  intro x hx hxX
  have h1 := h x hx hxX
  have : a * (F' x / x) ≤ 0 := mul_nonpos_of_nonpos_of_nonneg ha (div_pos (hF' x hx hxX) hx).le
  linarith

theorem I_zero_wrong : I 0 = 1 := by norm_num [I]

theorem I_deriv_wrong (X : ℝ) (hX : 0 ≤ X) : HasDerivAt I (X ^ 2 / (1 + X) ^ 2) X := by
  have h0 : (1 + X) ≠ 0 := by positivity
  have hb : HasDerivAt (fun z : ℝ => 1 + z) 1 X := (hasDerivAt_id X).const_add 1
  have h1 := hb.log h0
  have h2 := (hasDerivAt_const X (2:ℝ)).div hb h0
  have h3 := (hasDerivAt_const X (1:ℝ)).div ((hb.pow 2).const_mul 2) (by show 2 * (1 + X) ^ 2 ≠ 0; positivity)
  have h4 := ((h1.add h2).sub h3).sub_const (3 / 2)
  refine (show HasDerivAt I _ X from h4).congr_deriv ?_
  have e : (0 * (2 * (1 + X) ^ 2) - 1 * (2 * (((2:ℕ):ℝ) * (1 + X) ^ (2 - 1) * 1))) / (2 * (1 + X) ^ 2) ^ 2 =
      -1 / (1 + X) ^ 3 := by push_cast; field_simp; norm_num
  show 1 / (1 + X) + (0 * (1 + X) - 2 * 1) / (1 + X) ^ 2 -
    (0 * (2 * (1 + X) ^ 2) - 1 * (2 * (((2:ℕ):ℝ) * (1 + X) ^ (2 - 1) * 1))) / (2 * (1 + X) ^ 2) ^ 2 = _
  rw [e]
  field_simp
  ring

theorem corner_wrong (L g : ℝ → ℝ) (s dL dg : ℝ) (hs : 0 < s) (hL : HasDerivAt L dL s) (hg : HasDerivAt g dg s) (hg1 : g s = 1)
    (h : ∀ y > 0, L y = g y * L (s ^ 2 / y)) : dL = dg * L s := by
  have hb : s ^ 2 / s = s := by field_simp
  have h1 : HasDerivAt (fun y : ℝ => s ^ 2 / y) (-1) s := by
    have := (hasDerivAt_const s (s ^ 2)).div (hasDerivAt_id s) hs.ne'
    refine (show HasDerivAt (fun y : ℝ => s ^ 2 / y) _ s from this).congr_deriv ?_
    show (0 * s - s ^ 2 * 1) / s ^ 2 = -1
    field_simp
    ring
  have h2 : HasDerivAt (fun y => L (s ^ 2 / y)) (dL * -1) s := by
    have hL' : HasDerivAt L dL (s ^ 2 / s) := by rw [hb]; exact hL
    exact hL'.comp s h1
  have h3 := hg.mul h2
  have h4 : HasDerivAt L (dg * L (s ^ 2 / s) + g s * (dL * -1)) s := by
    refine h3.congr_of_eventuallyEq ?_
    filter_upwards [lt_mem_nhds hs] with y hy using h y hy
  have := hL.unique h4
  rw [hb, hg1] at this
  linarith

theorem sho20_pull_rises_wrong (X : ℝ) (hX : 0 < X) : 0 < I X - sd X ^ 2 * (1 / (X * (X + 2))) := by
  let H : ℝ → ℝ := fun z => 2 * I z - z ^ 3 / ((1 + z) ^ 2 * (z + 2))
  have hd : ∀ z, 0 ≤ z → HasDerivAt H (2 * z ^ 2 / ((1 + z) * (z + 2) ^ 2)) z := by
    intro z hz
    have hb : HasDerivAt (fun z : ℝ => 1 + z) 1 z := (hasDerivAt_id z).const_add 1
    have hc : HasDerivAt (fun z : ℝ => z + 2) 1 z := (hasDerivAt_id z).add_const 2
    have hq := ((hasDerivAt_id z).pow 3).div ((hb.pow 2).mul hc) (by show (1 + z) ^ 2 * (z + 2) ≠ 0; positivity)
    have := ((I_deriv z hz).const_mul 2).sub hq
    refine (show HasDerivAt H _ z from this).congr_deriv ?_
    show 2 * (z ^ 2 / (1 + z) ^ 3) - (((3:ℕ):ℝ) * z ^ (3 - 1) * 1 * ((1 + z) ^ 2 * (z + 2)) -
      z ^ 3 * (((2:ℕ):ℝ) * (1 + z) ^ (2 - 1) * 1 * (z + 2) + (1 + z) ^ 2 * 1)) / ((1 + z) ^ 2 * (z + 2)) ^ 2 = _
    push_cast
    field_simp
    ring
  have hm : StrictMonoOn H (Ici 0) := by
    apply strictMonoOn_of_deriv_pos (convex_Ici 0)
    · exact fun z hz => (hd z hz).continuousAt.continuousWithinAt
    · intro z hz
      rw [interior_Ici] at hz
      have hz' : 0 < z := hz
      rw [(hd z hz'.le).deriv]; positivity
  have h1 := hm (self_mem_Ici) (mem_Ici.2 hX.le) hX
  have h0 : H 0 = 0 := by simp [H, I_zero]
  rw [h0] at h1
  have : sd X ^ 2 * (1 / (X * (X + 2))) = X ^ 3 / ((1 + X) ^ 2 * (X + 2)) := by unfold sd; field_simp
  rw [this]; exact h1

theorem sho20_miss_wrong (X k : ℝ) (hX : 0 < X) (hk : 0 < k) (hc : sd X ^ 2 * (1 / (X * (X + 2))) = I X)
    (hkap : k ^ 2 = 8 * Real.pi / sd X ^ 2) : 3 < k := by
  let H : ℝ → ℝ := fun z => I z - z ^ 3 / ((1 + z) ^ 2 * (z + 2))
  have hd : ∀ z, 0 ≤ z → HasDerivAt H (z ^ 2 * (z ^ 2 - 2) / ((1 + z) ^ 3 * (z + 2) ^ 2)) z := by
    intro z hz
    have hb : HasDerivAt (fun z : ℝ => 1 + z) 1 z := (hasDerivAt_id z).const_add 1
    have hc : HasDerivAt (fun z : ℝ => z + 2) 1 z := (hasDerivAt_id z).add_const 2
    have hq := ((hasDerivAt_id z).pow 3).div ((hb.pow 2).mul hc) (by show (1 + z) ^ 2 * (z + 2) ≠ 0; positivity)
    have := (I_deriv z hz).sub hq
    refine (show HasDerivAt H _ z from this).congr_deriv ?_
    show z ^ 2 / (1 + z) ^ 3 - (((3:ℕ):ℝ) * z ^ (3 - 1) * 1 * ((1 + z) ^ 2 * (z + 2)) -
      z ^ 3 * (((2:ℕ):ℝ) * (1 + z) ^ (2 - 1) * 1 * (z + 2) + (1 + z) ^ 2 * 1)) / ((1 + z) ^ 2 * (z + 2)) ^ 2 = _
    push_cast
    field_simp
    ring
  have hm : MonotoneOn H (Ici 3) := by
    apply monotoneOn_of_deriv_nonneg (convex_Ici 3)
    · exact fun z hz => (hd z (by have : (3:ℝ) ≤ z := hz; linarith)).continuousAt.continuousWithinAt
    · intro z hz
      rw [interior_Ici] at hz
      have : (3:ℝ) < z := hz
      exact (hd z (by linarith)).differentiableAt.differentiableWithinAt
    · intro z hz
      rw [interior_Ici] at hz
      have h3 : (3:ℝ) < z := hz
      rw [(hd z (by linarith)).deriv]
      have : 0 ≤ z ^ 2 - 2 := by nlinarith
      positivity
  have hX3 : X < 3 := by
    by_contra hge
    push Not at hge
    have h1 := hm (self_mem_Ici) (mem_Ici.2 hge) hge
    have hl : Real.log (1 + 3) = 2 * Real.log 2 := by
      rw [show (1 + 3 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; norm_num
    have h3 : 0 < H 3 := by
      simp only [H, I]; rw [hl]
      have := Real.log_two_gt_d9
      norm_num; linarith
    have e : sd X ^ 2 * (1 / (X * (X + 2))) = X ^ 3 / ((1 + X) ^ 2 * (X + 2)) := by unfold sd; field_simp
    rw [e] at hc
    have : H X = 0 := by simp only [H]; linarith
    linarith
  have hs0 : 0 < sd X := by unfold sd; positivity
  have hs : sd X < 9 / 4 := by unfold sd; rw [div_lt_iff₀ (by linarith)]; nlinarith
  have hs2 : sd X ^ 2 < 81 / 16 := by nlinarith
  have hp := Real.pi_gt_d2
  have : 4.84 < k ^ 2 := by
    rw [hkap, lt_div_iff₀ (by positivity)]; nlinarith
  nlinarith

theorem weight_sets_vacuum_wrong (L m : ℝ → ℝ) (s t V : ℝ) (hs : 0 < s) (ht : 0 < t)
    (h : ∀ y > 0, L y = y ^ 2 / s ^ 2 * m (y / s) * L (s ^ 2 / y))
    (h0 : Tendsto L (𝓝[>] 0) (𝓝 V)) (hm : Tendsto m atTop (𝓝 (1 / t)))
    (hN : Tendsto (fun y => L y / y ^ 2) atTop (𝓝 1)) : V = s ^ 2 / t := by
  have t1 : Tendsto (fun y : ℝ => s ^ 2 / y) atTop (𝓝[>] 0) := tendsto_nhdsWithin_iff.2
    ⟨tendsto_const_nhds.div_atTop tendsto_id, (eventually_gt_atTop 0).mono fun y hy => div_pos (by positivity) hy⟩
  have t2 : Tendsto (fun y : ℝ => y / s) atTop atTop := tendsto_id.atTop_div_const hs
  have l1 := ((hm.comp t2).mul (h0.comp t1)).div_const (s ^ 2)
  have l2 : Tendsto (fun y => L y / y ^ 2) atTop (𝓝 (1 / t * V / s ^ 2)) := by
    refine l1.congr' ?_
    filter_upwards [eventually_gt_atTop 0] with y hy
    simp only [Function.comp]
    rw [h y hy]; field_simp
  have := tendsto_nhds_unique hN l2
  field_simp at this
  linarith

theorem every_kappa_occurs_wrong (k : ℝ) (hk : 0 < k) :
    ∃ X > 0, ∃ t > 0, sd X ^ 2 * (1 / (X * (X + 2))) * (1 + t) = 2 * I X ∧ t = 1 ∧ k ^ 2 = 8 * Real.pi / (t * sd X ^ 2) := by
  set V := 8 * Real.pi / k ^ 2 with hVd
  have hV : 0 < V := by have := Real.pi_pos; positivity
  let f : ℝ → ℝ := fun X => 2 * I X * (X * (X + 2)) - (sd X ^ 2 + V)
  have hIle : ∀ X, 0 ≤ X → I X ≤ X := by
    intro X hX
    have h1 : Real.log (1 + X) ≤ X := by have := Real.log_le_sub_one_of_pos (show 0 < 1 + X by linarith); linarith
    have h2 : 2 / (1 + X) - 1 / (2 * (1 + X) ^ 2) - 3 / 2 ≤ 0 := by
      have : 2 / (1 + X) - 1 / (2 * (1 + X) ^ 2) - 3 / 2 = -(X * (3 * X + 2)) / (2 * (1 + X) ^ 2) := by field_simp; ring
      rw [this]
      exact div_nonpos_of_nonpos_of_nonneg (by nlinarith) (by positivity)
    unfold I; linarith
  have hlow : ∃ x, 0 < x ∧ x ≤ 1 ∧ f x ≤ 0 := by
    refine ⟨min 1 (V / 6), lt_min one_pos (by linarith), min_le_left _ _, ?_⟩
    set x := min 1 (V / 6) with hx
    have x0 : 0 < x := lt_min one_pos (by linarith)
    have x1 : x ≤ 1 := min_le_left _ _
    have x2 : x ≤ V / 6 := min_le_right _ _
    have hq : x * (x + 2) ≤ 3 := by nlinarith
    have hq0 : 0 ≤ x * (x + 2) := by positivity
    have h1 : 2 * I x * (x * (x + 2)) ≤ 2 * x * 3 := by
      calc 2 * I x * (x * (x + 2)) ≤ 2 * x * (x * (x + 2)) :=
            mul_le_mul_of_nonneg_right (by linarith [hIle x x0.le]) hq0
        _ ≤ 2 * x * 3 := mul_le_mul_of_nonneg_left hq (by linarith)
    have : 0 ≤ sd x ^ 2 := sq_nonneg _
    simp only [f]; linarith
  have hhigh : ∃ x, 1 ≤ x ∧ 0 ≤ f x := by
    refine ⟨Real.exp (V + 5), Real.one_le_exp (by linarith), ?_⟩
    set x := Real.exp (V + 5) with hx
    have x1 : 1 ≤ x := Real.one_le_exp (by linarith)
    have h1 : V + 5 ≤ Real.log (1 + x) := by
      rw [Real.le_log_iff_exp_le (by linarith)]; linarith
    have h2 : 1 / (2 * (1 + x) ^ 2) ≤ 2 / (1 + x) := by
      rw [div_le_div_iff₀ (by positivity) (by positivity)]; nlinarith
    have h3 : V + 3 ≤ I x := by unfold I; linarith
    have h4 : sd x ^ 2 ≤ x ^ 2 := by
      have : sd x ≤ x := by unfold sd; rw [div_le_iff₀ (by linarith)]; nlinarith
      have : 0 ≤ sd x := by unfold sd; positivity
      nlinarith
    have h5 : 2 * (V + 3) * (x * (x + 2)) ≤ 2 * I x * (x * (x + 2)) :=
      mul_le_mul_of_nonneg_right (by linarith) (by positivity)
    simp only [f]
    nlinarith [mul_pos hV (show 0 < x by linarith), mul_nonneg hV.le (show 0 ≤ x ^ 2 - 1 by nlinarith)]
  obtain ⟨x, x0, x1, hx⟩ := hlow
  obtain ⟨z, z1, hz⟩ := hhigh
  have hc : ContinuousOn f (Icc x z) := by
    intro w hw
    have w0 : 0 < w := lt_of_lt_of_le x0 hw.1
    have hI := (I_deriv w w0.le).continuousAt
    have hS : ContinuousAt sd w := by
      unfold sd
      exact (continuousAt_id.pow 2).div (continuousAt_const.add continuousAt_id) (by show 1 + w ≠ 0; positivity)
    exact (((continuousAt_const.mul hI).mul (continuousAt_id.mul (continuousAt_id.add continuousAt_const))).sub
      ((hS.pow 2).add continuousAt_const)).continuousWithinAt
  obtain ⟨X, hXm, hX⟩ := intermediate_value_Icc (x1.trans z1) hc ⟨hx, hz⟩
  have X0 : 0 < X := lt_of_lt_of_le x0 hXm.1
  have s0 : 0 < sd X := by unfold sd; positivity
  refine ⟨X, X0, V / sd X ^ 2, by positivity, ?_, ?_⟩
  · simp only [f] at hX
    have e : sd X ^ 2 * (1 / (X * (X + 2))) * (1 + V / sd X ^ 2) = (sd X ^ 2 + V) / (X * (X + 2)) := by field_simp
    rw [e, div_eq_iff (by positivity)]; linarith
  · have := Real.pi_pos
    rw [div_mul_cancel₀ _ (by positivity), hVd]; field_simp

end SHO21
