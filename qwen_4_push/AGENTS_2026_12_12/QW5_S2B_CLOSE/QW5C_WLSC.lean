import QW5C_Poincare
import Mathlib.Analysis.Normed.Operator.BanachSteinhaus
import Mathlib.Topology.MetricSpace.Bounded

/-!
# QW5_S2B_CLOSE — weak lower semicontinuity (F4e closed)

The route is the Bregman subgradient identity, with no weak compactness input.

For `y : H` the subgradient of the record's profile along `y` is the continuous linear functional

  `subgradFun K y = z |-> inner (DfLp K y) (grad z) = integral (Df (grad y)) * (grad z)`,

an `L^2` pairing, so a genuine element of the dual. The record's pointwise subgradient inequality
`SOB1.Coef.Pf_subgrad` integrates to

  `Qfun K z >= Qfun K y + subgradFun K y (z - y)`   (`Qfun_subgrad`),

so for any sequence converging in the duality pairing,

  `Qfun K x = sup_y (Qfun K y + subgradFun K y (x - y)) <= liminf Qfun K (xn n)`,

because every term of the supremum is an eventual lower bound whose limit is the term at `x`.
Nothing about weak compactness, and nothing about the topology of `H`, is used for that step.

The one extra input is boundedness: `liminf` on `R` is only the least upper bound of the eventual
lower bounds when that set is bounded above, and the duality hypothesis alone does not supply a
norm bound by elementary means. The uniform boundedness principle (Banach-Steinhaus, Mathlib
`banach_steinhaus`) does: the pairing functionals `z |-> inner (emb (xn n)) (emb z)` are pointwise
bounded by the hypothesis, hence uniformly bounded, and `‖xn n‖^2 = g n (xn n)`.
-/

noncomputable section

open MeasureTheory Filter Topology
open QW5.S2bBuild

namespace QW5.S2bClose

variable {a b : ℝ}

/-! ## The record's subgradient profile and its functional -/

/-- The record's subgradient profile `Df (grad y)` is an `L^2` element (it is Lipschitz in the
gradient, `SOB1.Coef.Df_bound`). -/
theorem memLp_Df_grad (K : SOB1.Coef) (y : H a b) :
    MemLp (fun t => K.Df (grad a b y t)) 2 (μΩ a b) := by
  have hmeas : AEStronglyMeasurable (fun t => K.Df (grad a b y t)) (μΩ a b) :=
    K.Df_continuous.comp_aestronglyMeasurable (Lp.aestronglyMeasurable _)
  have hbound : ∀ᵐ t ∂(μΩ a b),
      ‖K.Df (grad a b y t)‖ ≤ (2 * K.c / K.a0 ^ 2) * ‖grad a b y t‖ :=
    Filter.Eventually.of_forall fun t => K.Df_bound _
  exact MemLp.of_le_mul (Lp.memLp (grad a b y)) hmeas hbound

/-- The subgradient profile of the energy at `y`, as an `L^2` element. -/
def DfLp (K : SOB1.Coef) (y : H a b) : Lp ℝ 2 (μΩ a b) :=
  (memLp_Df_grad K y).toLp (fun t => K.Df (grad a b y t))

theorem DfLp_coeFn (K : SOB1.Coef) (y : H a b) :
    (DfLp K y : ℝ → ℝ) =ᵐ[μΩ a b] fun t => K.Df (grad a b y t) := by
  rw [DfLp]
  exact MemLp.coeFn_toLp (memLp_Df_grad K y)

/-- The subgradient of the energy at `y`, as a continuous linear functional on `H`. -/
def subgradFun (K : SOB1.Coef) (y : H a b) : H a b →L[ℝ] ℝ :=
  (innerSL ℝ (DfLp K y)).comp (grad a b)

theorem subgradFun_apply (K : SOB1.Coef) (y z : H a b) :
    subgradFun K y z = inner ℝ (DfLp K y) (grad a b z) := rfl

/-- **The subgradient inequality on the completion**: `Q z >= Q y + dQ_y (z - y)`. -/
theorem Qfun_subgrad (K : SOB1.Coef) (y z : H a b) :
    Qfun K y + subgradFun K y (z - y) ≤ Qfun K z := by
  have hy : Integrable (fun t => K.Pf (grad a b y t)) (μΩ a b) := integrable_Pf_grad K y
  have hz : Integrable (fun t => K.Pf (grad a b z t)) (μΩ a b) := integrable_Pf_grad K z
  have hpint : Integrable
      (fun t => K.Df (grad a b y t) * (grad a b z t - grad a b y t)) (μΩ a b) := by
    have h := MeasureTheory.L2.integrable_inner (𝕜 := ℝ) (DfLp K y) (grad a b (z - y))
    refine h.congr ?_
    filter_upwards [DfLp_coeFn K y, grad_sub_coeFn z y] with t h1 h2
    rw [Real.inner_apply, h1, h2]
  have hpt : ∀ t, K.Pf (grad a b y t) +
      K.Df (grad a b y t) * (grad a b z t - grad a b y t) ≤ K.Pf (grad a b z t) := by
    intro t
    have h := K.Pf_subgrad (E := ℝ) (grad a b y t) (grad a b z t)
    simpa only [Real.inner_apply] using h
  have hmono : ∫ t, (K.Pf (grad a b y t) +
      K.Df (grad a b y t) * (grad a b z t - grad a b y t)) ∂(μΩ a b) ≤ Qfun K z :=
    integral_mono (hy.add hpint) hz hpt
  have hsplit : ∫ t, (K.Pf (grad a b y t) +
      K.Df (grad a b y t) * (grad a b z t - grad a b y t)) ∂(μΩ a b)
      = (∫ t, K.Pf (grad a b y t) ∂(μΩ a b)) +
        (∫ t, K.Df (grad a b y t) * (grad a b z t - grad a b y t) ∂(μΩ a b)) :=
    integral_add hy hpint
  have hpair : subgradFun K y (z - y)
      = ∫ t, K.Df (grad a b y t) * (grad a b z t - grad a b y t) ∂(μΩ a b) := by
    rw [subgradFun_apply, L2.inner_def]
    refine integral_congr_ae ?_
    filter_upwards [DfLp_coeFn K y, grad_sub_coeFn z y] with t h1 h2
    rw [Real.inner_apply, h1, h2]
  have hQy : Qfun K y = ∫ t, K.Pf (grad a b y t) ∂(μΩ a b) := rfl
  linarith [hmono, hsplit, hpair, hy, hQy]

/-! ## The duality-pairing hypothesis bounds the sequence (Banach-Steinhaus) -/

/-- The gradient never increases the graph norm. -/
theorem norm_grad_le (x : H a b) : ‖grad a b x‖ ≤ ‖x‖ := by
  have h := norm_sq_decomp x
  nlinarith [norm_nonneg (incl a b x), norm_nonneg (grad a b x), norm_nonneg x]

/-- The operator norm applied to a vector, with the `NormedSpace` instance of the completion
supplied explicitly (instance search cannot find it in a nested elaboration). -/
theorem opNorm_apply_le (g : H a b →L[ℝ] ℝ) (x : H a b) : ‖g x‖ ≤ ‖g‖ * ‖x‖ :=
  @ContinuousLinearMap.le_opNorm ℝ ℝ (H a b) ℝ _ _ _ _
    (UniformSpace.Completion.instNormedSpace ℝ (GraphSpace a b)) _ (RingHom.id ℝ) _ g x

/-- Uniform boundedness of a family of functionals on `H`, stated with the family as an explicit
parameter so that the instance arguments of `H` are resolved once. -/
theorem banach_step (g : ℕ → H a b →L[ℝ] ℝ) (h : ∀ z, ∃ C, ∀ n, ‖g n z‖ ≤ C) :
    ∃ C', ∀ n, ‖g n‖ ≤ C' :=
  banach_steinhaus (E := H a b) (F := ℝ) (𝕜 := ℝ) (𝕜₂ := ℝ) (σ₁₂ := RingHom.id ℝ) h

/-- **The sequence is bounded**: Banach-Steinhaus on the pairing functionals
`z |-> inner (emb (xn n)) (emb z)`, whose values are the duality pairings of the hypothesis. -/
theorem exists_norm_bound_of_pairing {x : H a b} {xn : ℕ → H a b}
    (h : ∀ ell : H a b →L[ℝ] ℝ, Tendsto (fun n => ell (xn n)) atTop (𝓝 (ell x))) :
    ∃ C : ℝ, ∀ n, ‖xn n‖ ≤ C := by
  set pF : H a b → H a b →L[ℝ] ℝ := fun z => (innerSL ℝ (emb a b z)).comp (emb a b) with hpF
  set g : ℕ → H a b →L[ℝ] ℝ := fun n => pF (xn n) with hg
  have hbdd : ∀ z : H a b, ∃ C : ℝ, ∀ n, ‖g n z‖ ≤ C := by
    intro z
    have hsym : ∀ n, g n z = pF z (xn n) := by
      intro n
      rw [hg, hpF]
      simp only [ContinuousLinearMap.comp_apply, innerSL_apply_apply, real_inner_comm]
    have ht : Tendsto (fun n => pF z (xn n)) atTop (𝓝 (pF z x)) := h (pF z)
    have hb : Bornology.IsBounded (Set.range fun n => g n z) := by
      have hb0 := Metric.isBounded_range_of_tendsto (fun n => pF z (xn n)) ht
      simpa only [hsym] using hb0
    obtain ⟨r, hr⟩ := (Metric.isBounded_iff_subset_closedBall (0 : ℝ)).1 hb
    refine ⟨r, fun n => ?_⟩
    have hmem : g n z ∈ Set.range (fun n => g n z) := ⟨n, rfl⟩
    have hle := hr hmem
    simpa [Real.dist_eq, sub_zero, Real.norm_eq_abs] using hle
  obtain ⟨C', hC'⟩ := banach_step g hbdd
  refine ⟨C', fun n => ?_⟩
  have hC'0 : 0 ≤ C' := le_trans (norm_nonneg (g 0)) (hC' 0)
  rcases eq_or_lt_of_le (norm_nonneg (xn n)) with h0 | hpos
  · rw [← h0]; exact hC'0
  · have h1 : g n (xn n) = ‖xn n‖ ^ 2 := by
      rw [hg, hpF]
      simp only [ContinuousLinearMap.comp_apply, innerSL_apply_apply,
        real_inner_self_eq_norm_sq, emb_norm]
    have h2 : ‖xn n‖ ^ 2 ≤ C' * ‖xn n‖ := by
      calc ‖xn n‖ ^ 2 = g n (xn n) := h1.symm
        _ ≤ ‖(g n) (xn n)‖ := le_abs_self _
        _ ≤ ‖g n‖ * ‖xn n‖ := opNorm_apply_le (g n) (xn n)
        _ ≤ C' * ‖xn n‖ := mul_le_mul_of_nonneg_right (hC' n) (norm_nonneg _)
    nlinarith [norm_nonneg (xn n)]

/-- `Qfun` is bounded above along a pairing-convergent sequence. -/
theorem Qfun_le_of_norm_bound {K : SOB1.Coef} {xn : ℕ → H a b} {C : ℝ}
    (hC : ∀ n, ‖xn n‖ ≤ C) : ∀ n, Qfun K (xn n) ≤ (K.c / K.a0 ^ 2) * C ^ 2 := by
  intro n
  have hc : 0 ≤ K.c / K.a0 ^ 2 := (div_pos K.c_pos (pow_pos K.a0_pos 2)).le
  have hgn : ‖grad a b (xn n)‖ ≤ C := le_trans (norm_grad_le _) (hC n)
  calc Qfun K (xn n) ≤ (K.c / K.a0 ^ 2) * ‖grad a b (xn n)‖ ^ 2 := Qfun_le K _
    _ ≤ (K.c / K.a0 ^ 2) * C ^ 2 := by
        refine mul_le_mul_of_nonneg_left ?_ hc
        nlinarith [norm_nonneg (grad a b (xn n))]

/-! ## F4e: `WLSC`, verbatim -/

/-- **F4e, closed**: `WLSC`, verbatim. -/
theorem wlsc (K : SOB1.Coef) (a b : ℝ) : WLSC K a b := by
  intro x xn hconv
  obtain ⟨C, hC⟩ := exists_norm_bound_of_pairing hconv
  have hvbound : ∀ n, Qfun K (xn n) ≤ (K.c / K.a0 ^ 2) * C ^ 2 :=
    Qfun_le_of_norm_bound hC
  -- the sequence of energies is bounded above, so its eventual lower bounds are bounded above
  have hv : Filter.atTop.IsCoboundedUnder (· ≥ ·) (fun n => Qfun K (xn n)) := by
    refine ⟨(K.c / K.a0 ^ 2) * C ^ 2, fun c hc => ?_⟩
    rw [Filter.eventually_map] at hc
    obtain ⟨N, hN⟩ := Filter.eventually_atTop.1 hc
    exact le_trans (hN N le_rfl) (hvbound N)
  have key : ∀ y : H a b, Qfun K y + subgradFun K y (x - y) ≤
      liminf (fun n => Qfun K (xn n)) atTop := by
    intro y
    have hseq : ∀ n, Qfun K y + subgradFun K y (xn n - y) ≤ Qfun K (xn n) := by
      intro n
      have := Qfun_subgrad K y (xn n)
      linarith
    have htend : Tendsto (fun n => Qfun K y + subgradFun K y (xn n - y)) atTop
        (𝓝 (Qfun K y + subgradFun K y (x - y))) := by
      have h1 := hconv (subgradFun K y)
      have hy : ∀ n, subgradFun K y (xn n - y) = subgradFun K y (xn n) - subgradFun K y y := by
        intro n
        rw [map_sub]
      have h3 : subgradFun K y x - subgradFun K y y = subgradFun K y (x - y) := by rw [map_sub]
      have h4 : Tendsto (fun n => subgradFun K y (xn n) - subgradFun K y y) atTop
          (𝓝 (subgradFun K y (x - y))) := by
        rw [← h3]
        exact h1.sub_const _
      have h5 : Tendsto (fun n => Qfun K y + (subgradFun K y (xn n) - subgradFun K y y)) atTop
          (𝓝 (Qfun K y + subgradFun K y (x - y))) := h4.const_add (Qfun K y)
      simpa only [hy] using h5
    have hmono : liminf (fun n => Qfun K y + subgradFun K y (xn n - y)) atTop ≤
        liminf (fun n => Qfun K (xn n)) atTop :=
      Filter.liminf_le_liminf (Filter.Eventually.of_forall hseq) htend.isBoundedUnder_ge hv
    rw [htend.liminf_eq] at hmono
    exact hmono
  have := key x
  simpa using this

end QW5.S2bClose
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
