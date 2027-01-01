import Mathlib

/-!
# LCC26, part 1: bits that move in a steady field

What a test reads, what a motion is, and three facts on motions: motion plus depth is kept
(T2 of the frozen page), a fall through a given pull exists for all times, and a bit that starts
inward comes to the middle.

Lean checks mathematics, not nature. LCC26; information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section
open Set Filter Topology
open scoped NNReal Gradient

section motions
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

/-- A bit moves in the steady potential `W` (energy per mass), at all times:
`x' = v` and `v' = -grad W`. Nothing is said about energy. -/
structure Motion (W : E → ℝ) (x v : ℝ → E) : Prop where
  vel : ∀ t, HasDerivAt x (v t) t
  acc : ∀ t, HasDerivAt v (-(∇ W (x t))) t

/-- **T2, with all that can pull.** A halo moves with the steady velocity `u` and carries its
potential `φ` and the height `H` of its push along. A bit feels the gravity, `σ` times the push
(`σ = 1`: it feels it, `σ = 0`: it does not) and any other pull `a`. Then its energy against the halo,
`|v - u|^2/2 + φ + σ H`, changes only by the work of the others, `a · (v - u)`. -/
theorem halo_energy_rate {φ H : E → ℝ} (σ : ℝ) (u : E) {x v a : ℝ → E}
    (hφ : ∀ t, DifferentiableAt ℝ φ (x t - t • u)) (hH : ∀ t, DifferentiableAt ℝ H (x t - t • u))
    (hx : ∀ t, HasDerivAt x (v t) t)
    (hv : ∀ t, HasDerivAt v (-(∇ φ (x t - t • u)) - σ • ∇ H (x t - t • u) + a t) t) (t : ℝ) :
    HasDerivAt (fun t => ‖v t - u‖ ^ 2 / 2 + φ (x t - t • u) + σ * H (x t - t • u))
      (inner ℝ (a t) (v t - u)) t := by
  have hy : HasDerivAt (fun t => x t - t • u) (v t - u) t := by
    have := (hx t).fun_sub ((hasDerivAt_id' t).smul_const u)
    rwa [one_smul] at this
  have h1 := (((hv t).sub_const u).norm_sq).div_const 2
  have h2 : HasDerivAt (fun t => φ (x t - t • u)) (inner ℝ (∇ φ (x t - t • u)) (v t - u)) t := by
    have := (hφ t).hasGradientAt.hasFDerivAt.comp_hasDerivAt t hy
    rwa [InnerProductSpace.toDual_apply_apply] at this
  have h3 : HasDerivAt (fun t => H (x t - t • u)) (inner ℝ (∇ H (x t - t • u)) (v t - u)) t := by
    have := (hH t).hasGradientAt.hasFDerivAt.comp_hasDerivAt t hy
    rwa [InnerProductSpace.toDual_apply_apply] at this
  refine ((h1.add h2).add (h3.const_mul σ)).congr_deriv ?_
  rw [inner_add_right, inner_sub_right, inner_neg_right, real_inner_smul_right,
    real_inner_comm (v t - u) (∇ φ (x t - t • u)), real_inner_comm (v t - u) (∇ H (x t - t • u)),
    real_inner_comm (v t - u) (a t)]
  ring

/-- **T2.** In a halo that is alone: `|v - u|^2/2 + φ + σ H` is kept. With `P = -φ` that is
`|v - u|^2/2 - P` for a bit that does not feel the push (`σ = 0`) and `|v - u|^2/2 - P + H` for one
that does (`σ = 1`). -/
theorem halo_energy_kept {φ H : E → ℝ} (σ : ℝ) (u : E) {x v : ℝ → E}
    (hφ : ∀ t, DifferentiableAt ℝ φ (x t - t • u)) (hH : ∀ t, DifferentiableAt ℝ H (x t - t • u))
    (hx : ∀ t, HasDerivAt x (v t) t)
    (hv : ∀ t, HasDerivAt v (-(∇ φ (x t - t • u)) - σ • ∇ H (x t - t • u)) t) (t t' : ℝ) :
    ‖v t - u‖ ^ 2 / 2 + φ (x t - t • u) + σ * H (x t - t • u) =
      ‖v t' - u‖ ^ 2 / 2 + φ (x t' - t' • u) + σ * H (x t' - t' • u) := by
  have h := fun t => halo_energy_rate σ u (a := fun _ => 0) hφ hH hx (by simpa using hv) t
  exact is_const_of_deriv_eq_zero (fun t => (h t).differentiableAt)
    (fun t => by rw [(h t).deriv]; simp) t t'

/-- Motion plus depth is kept along every motion, if the potential has slopes where the bit goes. -/
theorem Motion.energy_on {W : E → ℝ} {x v : ℝ → E} (h : Motion W x v)
    (hW : ∀ t, DifferentiableAt ℝ W (x t)) (t t' : ℝ) :
    ‖v t‖ ^ 2 / 2 + W (x t) = ‖v t'‖ ^ 2 / 2 + W (x t') := by
  have h1 : ∀ t : ℝ, x t - t • (0 : E) = x t := fun t => by rw [smul_zero, sub_zero]
  have := halo_energy_kept (φ := W) (H := W) 0 0 (x := x) (v := v) (fun t => by rw [h1]; exact hW t)
    (fun t => by rw [h1]; exact hW t) h.vel (by simpa using h.acc) t t'
  simpa using this

/-- The same for a potential that has slopes everywhere. -/
theorem Motion.energy {W : E → ℝ} (hW : Differentiable ℝ W) {x v : ℝ → E} (h : Motion W x v)
    (t t' : ℝ) : ‖v t‖ ^ 2 / 2 + W (x t) = ‖v t'‖ ^ 2 / 2 + W (x t') :=
  h.energy_on (fun t => hW (x t)) t t'

/-! ## What a test reads, and demand (A) -/

/-- A test: yes or no, from three numbers at the place of the bit. `s`: speed against the halo.
`W`: potential energy per mass in the halo's own fields. `g`: size of the pull there. -/
abbrev Test := ℝ → ℝ → ℝ → Prop

/-- What the test says of a bit at `x` with velocity `v` in the potential `W`. -/
def Test.says (T : Test) (W : E → ℝ) (x v : E) : Prop := T ‖v‖ (W x) ‖∇ W x‖

/-- **Demand (A)**, for a class `C` of steady potentials: along every motion in every one of them the
test gives the same answer at all times. -/
def SameAlongOrbits (C : Set (E → ℝ)) (T : Test) : Prop :=
  ∀ W ∈ C, ∀ x v : ℝ → E, Motion W x v → ∀ t t' : ℝ, T.says W (x t) (v t) ↔ T.says W (x t') (v t')

/-- Demand (A) asked only of bits that fall on a straight line through the middle. It is less. -/
def SameAlongFalls (C : Set (E → ℝ)) (T : Test) : Prop :=
  ∀ W ∈ C, ∀ x v : ℝ → E, Motion W x v → (∃ n : E, ∀ t, ∃ a : ℝ, x t = a • n) →
    ∀ t t' : ℝ, T.says W (x t) (v t) ↔ T.says W (x t') (v t')

theorem SameAlongOrbits.falls {C : Set (E → ℝ)} {T : Test} (h : SameAlongOrbits C T) :
    SameAlongFalls C T := fun W hW x v hm _ => h W hW x v hm

theorem SameAlongFalls.mono {C C' : Set (E → ℝ)} {T : Test} (h : SameAlongFalls C T) (hC : C' ⊆ C) :
    SameAlongFalls C' T := fun W hW => h W (hC hW)

/-- Any test that looks at the energy `s^2/2 + W` alone meets (A), for every class of steady
potentials that have slopes. -/
theorem energy_test_meets_A (τ : ℝ → Prop) {C : Set (E → ℝ)} (hC : ∀ W ∈ C, Differentiable ℝ W) :
    SameAlongOrbits C (fun s W _ => τ (s ^ 2 / 2 + W)) := by
  intro W hW x v hm t t'
  simp only [Test.says]
  rw [hm.energy (hC W hW) t t']

end motions

/-! ## A fall exists for all times -/

/-- The state `(place, velocity)` changes by `(velocity, pull)`; that is Lipschitz if the pull is. -/
private lemma field_lipschitz {F : ℝ → ℝ} {K : ℝ≥0} (hF : LipschitzWith K F) {c : ℝ → ℝ}
    (hc : LipschitzWith 1 c) : LipschitzWith (max 1 K) (fun p : ℝ × ℝ => (c p.2, F p.1)) := by
  have h1 : LipschitzWith 1 (fun p : ℝ × ℝ => c p.2) := by
    have := hc.comp (LipschitzWith.prod_snd (α := ℝ) (β := ℝ))
    rwa [mul_one] at this
  have h2 : LipschitzWith K (fun p : ℝ × ℝ => F p.1) := by
    have := hF.comp (LipschitzWith.prod_fst (α := ℝ) (β := ℝ))
    rwa [mul_one] at this
  exact h1.prodMk h2

private lemma clamp_lipschitz (M : ℝ) : LipschitzWith 1 (fun v : ℝ => max (-M) (min M v)) := by
  have h := ((LipschitzWith.id (α := ℝ)).const_min M).const_max (-M)
  simpa using h

/-- On any span of time `(-T, T)`. -/
private lemma fall_on (F : ℝ → ℝ) {K : ℝ≥0} (hF : LipschitzWith K F) {B : ℝ} (hB : ∀ x, |F x| ≤ B)
    (x0 v0 : ℝ) {T : ℝ} (hT : 0 < T) : ∃ p : ℝ → ℝ × ℝ, p 0 = (x0, v0) ∧
      ∀ t ∈ Ioo (-T) T, HasDerivAt p ((p t).2, F (p t).1) t := by
  have hB0 : 0 ≤ B := (abs_nonneg _).trans (hB 0)
  set M : ℝ := |v0| + B * T with hM
  have hM0 : 0 ≤ M := by positivity
  set G : ℝ × ℝ → ℝ × ℝ := fun p => (max (-M) (min M p.2), F p.1) with hG
  have hGl : LipschitzWith (max 1 K) G := field_lipschitz hF (clamp_lipschitz M)
  set L : ℝ≥0 := ⟨max M B, le_max_of_le_left hM0⟩ with hL
  have hGb : ∀ p, ‖G p‖ ≤ L := by
    intro p
    have h1 : |max (-M) (min M p.2)| ≤ M := by
      rw [abs_le]; constructor
      · exact le_max_left _ _
      · exact max_le (by linarith) (min_le_left _ _)
    have h2 := hB p.1
    rw [hG, Prod.norm_def, hL]
    exact max_le_max h1 h2
  have h0 : (0 : ℝ) ∈ Icc (-T) T := ⟨by linarith, hT.le⟩
  have hPL : IsPicardLindelof (fun _ : ℝ => G) (tmin := -T) (tmax := T) ⟨0, h0⟩ (x0, v0)
      (L * ⟨T, hT.le⟩) 0 L (max 1 K) := by
    refine IsPicardLindelof.of_time_independent (fun p _ => hGb p) (hGl.lipschitzOnWith) ?_
    have h1 : ((L * ⟨T, hT.le⟩ : ℝ≥0) : ℝ) = (L : ℝ) * T := rfl
    rw [h1]; simp
  obtain ⟨p, hp0, hp⟩ := hPL.exists_eq_forall_mem_Icc_hasDerivWithinAt₀
  have hd : ∀ t ∈ Ioo (-T) T, HasDerivAt p (G (p t)) t := fun t ht =>
    (hp t (Ioo_subset_Icc_self ht)).hasDerivAt (Icc_mem_nhds ht.1 ht.2)
  refine ⟨p, hp0, fun t ht => ?_⟩
  -- the velocity never leaves the range in which nothing was cut off
  have hv : ∀ t ∈ Ioo (-T) T, HasDerivAt (fun t => (p t).2) (F (p t).1) t := fun t ht =>
    (hasFDerivAt_snd (𝕜 := ℝ) (p := p t)).comp_hasDerivAt t (hd t ht)
  have hvb : |(p t).2 - v0| ≤ B * |t| := by
    have hconv : Convex ℝ (Ioo (-T) T) := convex_Ioo _ _
    have h00 : (0 : ℝ) ∈ Ioo (-T) T := ⟨by linarith, hT⟩
    have := hconv.norm_image_sub_le_of_norm_hasDerivWithin_le (C := B)
      (fun s hs => (hv s hs).hasDerivWithinAt) (fun s _ => hB _) h00 ht
    simpa [hp0, Real.norm_eq_abs] using this
  have ht' : |t| ≤ T := abs_le.mpr ⟨ht.1.le, ht.2.le⟩
  have hvM : |(p t).2| ≤ M := by
    have h1 : |(p t).2| ≤ |(p t).2 - v0| + |v0| := by
      have := abs_add_le ((p t).2 - v0) v0
      simpa using this
    have h2 : B * |t| ≤ B * T := mul_le_mul_of_nonneg_left ht' hB0
    linarith
  have hcut : G (p t) = ((p t).2, F (p t).1) := by
    rw [hG]
    simp only [Prod.mk.injEq, and_true]
    rw [min_eq_right (abs_le.mp hvM).2, max_eq_right (abs_le.mp hvM).1]
  rw [← hcut]
  exact hd t ht

/-- **A fall exists.** If the pull `F` on a line is bounded and Lipschitz, then from every place and
with every speed there is a motion, and it goes on for all times, forward and back. -/
theorem exists_fall (F : ℝ → ℝ) {K : ℝ≥0} (hF : LipschitzWith K F) {B : ℝ} (hB : ∀ x, |F x| ≤ B)
    (x0 v0 : ℝ) : ∃ ξ η : ℝ → ℝ, ξ 0 = x0 ∧ η 0 = v0 ∧
      (∀ t, HasDerivAt ξ (η t) t) ∧ ∀ t, HasDerivAt η (F (ξ t)) t := by
  have h := fun n : ℕ => fall_on F hF hB x0 v0 (T := (n : ℝ) + 1) (by positivity)
  choose p hp0 hp using h
  have hl : LipschitzWith (max 1 K) (fun q : ℝ × ℝ => (q.2, F q.1)) :=
    field_lipschitz hF LipschitzWith.id
  have agree : ∀ m n : ℕ, m ≤ n → ∀ t ∈ Ioo (-((m : ℝ) + 1)) ((m : ℝ) + 1), p m t = p n t := by
    intro m n hmn
    have hmn' : (m : ℝ) ≤ n := by exact_mod_cast hmn
    exact ODE_solution_unique_of_mem_Ioo (v := fun _ q => (q.2, F q.1)) (s := fun _ => univ)
      (fun t _ => hl.lipschitzOnWith) (t₀ := 0) ⟨by have := m.cast_nonneg (α := ℝ); linarith,
        by positivity⟩
      (fun t ht => ⟨hp m t ht, mem_univ _⟩)
      (fun t ht => ⟨hp n t ⟨by linarith [ht.1], by linarith [ht.2]⟩, mem_univ _⟩)
      (by rw [hp0, hp0])
  set N : ℝ → ℕ := fun t => ⌈|t|⌉₊ with hN
  have hNt : ∀ t, t ∈ Ioo (-((N t : ℝ) + 1)) ((N t : ℝ) + 1) := by
    intro t
    have h1 : |t| ≤ (N t : ℝ) := Nat.le_ceil _
    have h2 := abs_le.mp h1
    exact ⟨by linarith [h2.1], by linarith [h2.2]⟩
  have key : ∀ t, HasDerivAt (fun t => p (N t) t) ((p (N t) t).2, F (p (N t) t).1) t := by
    intro t
    set M : ℕ := N t + 1 with hM
    have hev : (fun t => p (N t) t) =ᶠ[𝓝 t] p M := by
      have hopen : Ioo (t - 1) (t + 1) ∈ 𝓝 t := Ioo_mem_nhds (by linarith) (by linarith)
      filter_upwards [hopen] with y hy
      refine agree (N y) M ?_ y (hNt y)
      have h1 : |y| ≤ |t| + 1 := by
        have h2 : |y - t| ≤ 1 := abs_le.mpr ⟨by linarith [hy.1], by linarith [hy.2]⟩
        have h3 := abs_add_le (y - t) t
        rw [sub_add_cancel] at h3
        linarith
      have h4 : |t| ≤ (N t : ℝ) := Nat.le_ceil _
      refine Nat.ceil_le.mpr ?_
      rw [hM]; push_cast; linarith
    have htM : t ∈ Ioo (-((M : ℝ) + 1)) ((M : ℝ) + 1) := by
      have := hNt t
      rw [hM]; push_cast
      exact ⟨by linarith [this.1], by linarith [this.2]⟩
    have h5 := (hp M t htM).congr_of_eventuallyEq hev
    have h6 : p (N t) t = p M t := hev.self_of_nhds
    rw [h6]; exact h5
  refine ⟨fun t => (p (N t) t).1, fun t => (p (N t) t).2, ?_, ?_, fun t => ?_, fun t => ?_⟩
  · simp [hp0]
  · simp [hp0]
  · exact HasFDerivAt.comp_hasDerivAt (f := fun t => p (N t) t) t hasFDerivAt_fst (key t)
  · exact HasFDerivAt.comp_hasDerivAt (f := fun t => p (N t) t) t hasFDerivAt_snd (key t)

/-! ## A bit that starts inward comes to the middle -/

/-- **It comes to the middle.** A bit on a line starts at `r > 0`, at rest or inward. Between the middle
and `r` the pull is inward. Then at some time it is at the middle. (At rest it still gets there: at `r`
itself something pulls.) -/
theorem reaches_middle {f ξ η : ℝ → ℝ} {r : ℝ} (hr : 0 < r) (hξ : ∀ t, HasDerivAt ξ (η t) t)
    (hη : ∀ t, HasDerivAt η (-f (ξ t)) t) (h0 : ξ 0 = r) (h1 : η 0 ≤ 0)
    (hf : ∀ y, 0 < y → y ≤ r → 0 < f y) : ∃ t, ξ t = 0 := by
  by_contra hne
  push Not at hne
  have cξ : Continuous ξ := continuous_iff_continuousAt.mpr fun t => (hξ t).continuousAt
  have cη : Continuous η := continuous_iff_continuousAt.mpr fun t => (hη t).continuousAt
  have pos : ∀ t, 0 ≤ t → 0 < ξ t := by
    intro t ht
    by_contra hc
    push Not at hc
    have : (0 : ℝ) ∈ ξ '' Icc 0 t :=
      intermediate_value_Icc' ht cξ.continuousOn ⟨hc, by rw [h0]; exact hr.le⟩
    obtain ⟨y, _, hy⟩ := this
    exact hne y hy
  have stay : ∀ T, 0 ≤ T → ξ T ≤ r ∧ η T ≤ 0 := by
    intro T hT
    have hS : Icc (0 : ℝ) T ⊆ {t | ξ t ≤ r ∧ η t ≤ 0} := by
      refine IsClosed.Icc_subset_of_forall_mem_nhdsWithin ?_ ?_ ?_
      · exact ((isClosed_le cξ continuous_const).inter (isClosed_le cη continuous_const)).inter
          isClosed_Icc
      · exact ⟨h0.le, h1⟩
      · rintro t ⟨⟨ha, hb⟩, ht⟩
        have hneg : -f (ξ t) < 0 := by linarith [hf (ξ t) (pos t ht.1) ha]
        have hev : ∀ᶠ y in 𝓝[>] t, η y < η t := by
          have h2 := (hη t).hasDerivWithinAt (s := Ioi t)
          have h3 := (hasDerivWithinAt_iff_tendsto_slope' (by simp)).mp h2
          have h4 := h3.eventually (Iio_mem_nhds hneg)
          filter_upwards [h4, self_mem_nhdsWithin] with y hy hy'
          have hy'' : 0 < y - t := sub_pos.mpr hy'
          rw [slope_def_field] at hy
          have := (div_neg_iff.mp hy)
          rcases this with h | h
          · linarith [h.2]
          · linarith [h.1]
        obtain ⟨δ, hδ, hδ'⟩ := (mem_nhdsGT_iff_exists_Ioo_subset).mp hev
        filter_upwards [Ioo_mem_nhdsGT hδ] with y hy
        have hηy : ∀ z ∈ Ioo t y, η z ≤ 0 := fun z hz =>
          (le_of_lt (hδ' ⟨hz.1, hz.2.trans hy.2⟩)).trans hb
        have hanti : AntitoneOn ξ (Icc t y) := by
          refine antitoneOn_of_deriv_nonpos (convex_Icc _ _) cξ.continuousOn
            (fun z _ => (hξ z).differentiableAt.differentiableWithinAt) ?_
          intro z hz
          rw [interior_Icc] at hz
          rw [(hξ z).deriv]
          exact hηy z hz
        exact ⟨(hanti ⟨le_rfl, hy.1.le⟩ ⟨hy.1.le, le_rfl⟩ hy.1.le).trans ha,
          (le_of_lt (hδ' hy)).trans hb⟩
    exact hS ⟨hT, le_rfl⟩
  have hanti : StrictAntiOn η (Ici 0) := by
    refine strictAntiOn_of_deriv_neg (convex_Ici 0) cη.continuousOn ?_
    intro t ht
    rw [interior_Ici] at ht
    rw [(hη t).deriv]
    linarith [hf (ξ t) (pos t (le_of_lt ht)) (stay t (le_of_lt ht)).1]
  have hη1 : η 1 < 0 := (hanti (mem_Ici.mpr le_rfl) (mem_Ici.mpr zero_le_one) zero_lt_one).trans_le h1
  -- from time 1 on it moves inward at least as fast as then, so it would pass the middle
  set T : ℝ := 1 + ξ 1 / (-η 1) with hTdef
  have hq : 0 < ξ 1 / (-η 1) := div_pos (pos 1 zero_le_one) (by linarith)
  have h1T : (1 : ℝ) ≤ T := by linarith
  have hmv : ξ T - ξ 1 ≤ η 1 * (T - 1) := by
    refine (convex_Icc (1 : ℝ) T).image_sub_le_mul_sub_of_deriv_le cξ.continuousOn
      (fun z _ => (hξ z).differentiableAt.differentiableWithinAt) ?_ 1 ⟨le_rfl, h1T⟩ T ⟨h1T, le_rfl⟩ h1T
    intro z hz
    rw [interior_Icc] at hz
    rw [(hξ z).deriv]
    exact (hanti.antitoneOn (mem_Ici.mpr zero_le_one)
      (mem_Ici.mpr (by linarith [hz.1])) hz.1.le)
  have hcalc : η 1 * (T - 1) = -ξ 1 := by
    rw [hTdef]
    have : η 1 ≠ 0 := hη1.ne
    field_simp
    ring
  have := pos T (by linarith)
  linarith

end
end LCC26
