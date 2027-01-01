import Mathlib

/-!
# LCC29, part 1: ways down in a steady pull

What a way down is; that there is one from every place and no other (T0); when it stays inside a ball,
and when it comes into one. Nothing here knows of stars or halos: `F` is any bounded Lipschitz pull.

Lean checks mathematics, not nature. Information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC29
noncomputable section
open Set Filter Topology
open scoped NNReal

section tame
variable {E : Type*} [NormedAddCommGroup E]

/-- A steady pull that is bounded and Lipschitz. The pull of every body is such a one (`Body.tame`). -/
structure Tame (F : E → E) : Prop where
  lip : ∃ K : ℝ≥0, LipschitzWith K F
  bdd : ∃ B : ℝ, ∀ x, ‖F x‖ ≤ B

theorem Tame.continuous {F : E → E} (h : Tame F) : Continuous F := by
  obtain ⟨K, hK⟩ := h.lip; exact hK.continuous

theorem Tame.zero : Tame (fun _ : E => (0 : E)) :=
  ⟨⟨0, LipschitzWith.const _⟩, ⟨0, fun _ => by simp⟩⟩

theorem Tame.add {F F' : E → E} (h : Tame F) (h' : Tame F') : Tame (fun x => F x + F' x) := by
  obtain ⟨K, hK⟩ := h.lip
  obtain ⟨K', hK'⟩ := h'.lip
  obtain ⟨B, hB⟩ := h.bdd
  obtain ⟨B', hB'⟩ := h'.bdd
  exact ⟨⟨K + K', hK.add hK'⟩, ⟨B + B', fun x => (norm_add_le _ _).trans (add_le_add (hB x) (hB' x))⟩⟩

end tame

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- **A way down** from `x` in the pull `F`: it starts at `x` and at every time `t ≥ 0` it goes with the
pull at the place where it is. (At `t = 0` the slope is taken from the right.) -/
structure IsWay (F : E → E) (x : E) (g : ℝ → E) : Prop where
  start : g 0 = x
  down : ∀ t, 0 ≤ t → HasDerivWithinAt g (F (g t)) (Ici 0) t

/-- **Leads to** the ball of radius `R` about `s`: from some time on the way is in it, for ever. -/
def LeadsTo (F : E → E) (x s : E) (R : ℝ) : Prop :=
  ∃ g, IsWay F x g ∧ ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → ‖g t - s‖ ≤ R

/-- **Comes to** the set `K`: at some time the way is in it. -/
def ComesTo (F : E → E) (x : E) (K : Set E) : Prop :=
  ∃ g, IsWay F x g ∧ ∃ t, 0 ≤ t ∧ g t ∈ K

/-! ## 1. There is one way down, and no other -/

section existence
variable [CompleteSpace E]

private lemma way_on {F : E → E} {K : ℝ≥0} (hF : LipschitzWith K F) {B : ℝ} (hB : ∀ x, ‖F x‖ ≤ B)
    (x : E) {T : ℝ} (hT : 0 < T) :
    ∃ g : ℝ → E, g 0 = x ∧ ∀ t ∈ Ioo (-T) T, HasDerivAt g (F (g t)) t := by
  have hB0 : 0 ≤ B := (norm_nonneg _).trans (hB x)
  set L : ℝ≥0 := ⟨B, hB0⟩ with hL
  have h0 : (0 : ℝ) ∈ Icc (-T) T := ⟨by linarith, hT.le⟩
  have hPL : IsPicardLindelof (fun _ : ℝ => F) (tmin := -T) (tmax := T) ⟨0, h0⟩ x
      (L * ⟨T, hT.le⟩) 0 L K := by
    refine IsPicardLindelof.of_time_independent (fun p _ => hB p) (hF.lipschitzOnWith) ?_
    have h1 : ((L * ⟨T, hT.le⟩ : ℝ≥0) : ℝ) = (L : ℝ) * T := rfl
    rw [h1]; simp
  obtain ⟨p, hp0, hp⟩ := hPL.exists_eq_forall_mem_Icc_hasDerivWithinAt₀
  exact ⟨p, hp0, fun t ht => (hp t (Ioo_subset_Icc_self ht)).hasDerivAt (Icc_mem_nhds ht.1 ht.2)⟩

/-- From every place there is a curve that goes with the pull at all times, forward and back. -/
theorem exists_curve {F : E → E} (hF : Tame F) (x : E) :
    ∃ g : ℝ → E, g 0 = x ∧ ∀ t, HasDerivAt g (F (g t)) t := by
  obtain ⟨K, hK⟩ := hF.lip
  obtain ⟨B, hB⟩ := hF.bdd
  have h := fun n : ℕ => way_on hK hB x (T := (n : ℝ) + 1) (by positivity)
  choose p hp0 hp using h
  have agree : ∀ m n : ℕ, m ≤ n → ∀ t ∈ Ioo (-((m : ℝ) + 1)) ((m : ℝ) + 1), p m t = p n t := by
    intro m n hmn
    have hmn' : (m : ℝ) ≤ n := by exact_mod_cast hmn
    exact ODE_solution_unique_of_mem_Ioo (v := fun _ q => F q) (s := fun _ => univ)
      (fun t _ => hK.lipschitzOnWith) (t₀ := 0) ⟨by have := m.cast_nonneg (α := ℝ); linarith,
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
  refine ⟨fun t => p (N t) t, by simp [hp0], fun t => ?_⟩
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
  simp only [h6]; exact h5

/-- **T0, there is a way down** from every place. -/
theorem exists_way {F : E → E} (hF : Tame F) (x : E) : ∃ g, IsWay F x g := by
  obtain ⟨g, h0, h1⟩ := exists_curve hF x
  exact ⟨g, h0, fun t _ => (h1 t).hasDerivWithinAt⟩

end existence

theorem IsWay.right {F : E → E} {x : E} {g : ℝ → E} (h : IsWay F x g) {t : ℝ} (ht : 0 ≤ t) :
    HasDerivWithinAt g (F (g t)) (Ici t) t := (h.down t ht).mono (Ici_subset_Ici.2 ht)

theorem IsWay.both {F : E → E} {x : E} {g : ℝ → E} (h : IsWay F x g) {t : ℝ} (ht : 0 < t) :
    HasDerivAt g (F (g t)) t := (h.down t ht.le).hasDerivAt (Ici_mem_nhds ht)

theorem IsWay.continuousOn {F : E → E} {x : E} {g : ℝ → E} (h : IsWay F x g) :
    ContinuousOn g (Ici 0) := fun t ht => (h.down t ht).continuousWithinAt

/-- **T0, and no other.** -/
theorem IsWay.unique {F : E → E} (hF : Tame F) {x : E} {g g' : ℝ → E} (h : IsWay F x g)
    (h' : IsWay F x g') {t : ℝ} (ht : 0 ≤ t) : g t = g' t := by
  obtain ⟨K, hK⟩ := hF.lip
  have hc : Icc 0 t ⊆ Ici (0 : ℝ) := fun u hu => hu.1
  exact ODE_solution_unique (v := fun _ q => F q) (fun _ => hK) (h.continuousOn.mono hc)
    (fun u hu => h.right hu.1) (h'.continuousOn.mono hc) (fun u hu => h'.right hu.1)
    (by rw [h.start, h'.start]) ⟨ht, le_refl t⟩

/-- What is left of a way down is a way down. -/
theorem IsWay.rest {F : E → E} {x : E} {g : ℝ → E} (h : IsWay F x g) {a : ℝ} (ha : 0 ≤ a) :
    IsWay F (g a) (fun t => g (a + t)) where
  start := by rw [add_zero]
  down t ht := by
    have h1 : HasDerivWithinAt g (F (g (a + t))) (Ici 0) (a + t) := h.down (a + t) (by linarith)
    have h2 : HasDerivWithinAt (fun t : ℝ => a + t) 1 (Ici 0) t :=
      ((hasDerivAt_id' t).const_add a).hasDerivWithinAt
    have h3 := h1.scomp t h2 (fun u hu => by
      have : (0 : ℝ) ≤ u := hu
      show (0 : ℝ) ≤ a + u
      linarith)
    rwa [one_smul] at h3

/-- As the way is the only one: to lead somewhere can be read off any way down from there. -/
theorem IsWay.leadsTo_iff {F : E → E} (hF : Tame F) {x : E} {g : ℝ → E} (h : IsWay F x g) {s : E}
    {R : ℝ} : LeadsTo F x s R ↔ ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → ‖g t - s‖ ≤ R := by
  constructor
  · rintro ⟨g', h', T, hT, H⟩
    exact ⟨T, hT, fun t ht => by rw [h.unique hF h' (hT.trans ht)]; exact H t ht⟩
  · rintro H; exact ⟨g, h, H⟩

theorem IsWay.comesTo_iff {F : E → E} (hF : Tame F) {x : E} {g : ℝ → E} (h : IsWay F x g) {K : Set E} :
    ComesTo F x K ↔ ∃ t, 0 ≤ t ∧ g t ∈ K := by
  constructor
  · rintro ⟨g', h', t, ht, H⟩
    exact ⟨t, ht, by rw [h.unique hF h' ht]; exact H⟩
  · rintro H; exact ⟨g, h, H⟩

theorem LeadsTo.mono {F : E → E} {x s : E} {R R' : ℝ} (h : LeadsTo F x s R) (hR : R ≤ R') :
    LeadsTo F x s R' := by
  obtain ⟨g, hg, T, hT, H⟩ := h
  exact ⟨g, hg, T, hT, fun t ht => (H t ht).trans hR⟩

/-- To lead to a ball is more than to come to it. -/
theorem LeadsTo.comesTo {F : E → E} {x s : E} {R : ℝ} (h : LeadsTo F x s R) :
    ComesTo F x (Metric.closedBall s R) := by
  obtain ⟨g, hg, T, hT, H⟩ := h
  exact ⟨g, hg, T, hT, by rw [mem_closedBall_iff_norm]; exact H T (le_refl T)⟩

/-- **T3, one foot only.** No way down leads to two balls that lie apart. -/
theorem one_foot_only {F : E → E} (hF : Tame F) {x s s' : E} {R R' : ℝ} (apart : R + R' < ‖s - s'‖) :
    ¬ (LeadsTo F x s R ∧ LeadsTo F x s' R') := by
  rintro ⟨⟨g, hg, T, hT, H⟩, h'⟩
  obtain ⟨T', hT', H'⟩ := (hg.leadsTo_iff hF).1 h'
  have h1 := H (max T T') (le_max_left _ _)
  have h2 := H' (max T T') (le_max_right _ _)
  have h3 : ‖s - s'‖ ≤ ‖g (max T T') - s‖ + ‖g (max T T') - s'‖ := by
    have : s - s' = (g (max T T') - s') - (g (max T T') - s) := by abel
    rw [this, add_comm]; exact norm_sub_le _ _
  linarith

/-! ## 2. Distance from a place, along the way -/

theorem IsWay.dist_sq {F : E → E} {x : E} {g : ℝ → E} (h : IsWay F x g) (s : E) {t : ℝ} (ht : 0 ≤ t) :
    HasDerivWithinAt (fun t => ‖g t - s‖ ^ 2) (2 * inner ℝ (F (g t)) (g t - s)) (Ici t) t := by
  have := ((h.right ht).sub_const s).norm_sq
  rwa [real_inner_comm] at this

theorem IsWay.dist_sq_cont {F : E → E} {x : E} {g : ℝ → E} (h : IsWay F x g) (s : E) (T : ℝ) :
    ContinuousOn (fun t => ‖g t - s‖ ^ 2) (Icc 0 T) :=
  ((h.continuousOn.mono fun _ hu => hu.1).sub continuousOn_const).norm.pow 2

/-- **It stays inside.** If the pull points inward all over the sphere of radius `ρ` about `s`, no way
down leaves the ball. -/
theorem IsWay.stays {F : E → E} {x s : E} {g : ℝ → E} {ρ : ℝ} (h : IsWay F x g) (h0 : ‖x - s‖ ≤ ρ)
    (inward : ∀ y, ‖y - s‖ = ρ → inner ℝ (F y) (y - s) < 0) {t : ℝ} (ht : 0 ≤ t) : ‖g t - s‖ ≤ ρ := by
  have hρ : 0 ≤ ρ := (norm_nonneg _).trans h0
  have key := image_le_of_deriv_right_lt_deriv_boundary (f := fun t => ‖g t - s‖ ^ 2)
    (f' := fun t => 2 * inner ℝ (F (g t)) (g t - s)) (a := 0) (b := t) (h.dist_sq_cont s t)
    (fun u hu => h.dist_sq s hu.1) (B := fun _ => ρ ^ 2) (B' := fun _ => 0)
    (by simp only [h.start]; exact pow_le_pow_left₀ (norm_nonneg _) h0 2)
    (fun u => hasDerivAt_const u _)
    (fun u _ hu => by
      have h1 : ‖g u - s‖ = ρ := by
        have := (sq_eq_sq₀ (norm_nonneg (g u - s)) hρ).1 hu
        exact this
      have := inward (g u) h1
      linarith) ⟨ht, le_refl t⟩
  exact (sq_le_sq₀ (norm_nonneg _) hρ).1 key

/-- **It comes in.** If between `R` and `ρ` the pull has everywhere an inward part of at least `κ` over
the distance, a way down that starts within `ρ` is within `R` from some time on. -/
theorem IsWay.comes_in {F : E → E} {x s : E} {g : ℝ → E} {ρ R κ : ℝ} (h : IsWay F x g) (hκ : 0 < κ)
    (hR : 0 ≤ R) (hRρ : R ≤ ρ) (h0 : ‖x - s‖ ≤ ρ)
    (inward : ∀ y, R ≤ ‖y - s‖ → ‖y - s‖ ≤ ρ → inner ℝ (F y) (y - s) ≤ -κ) :
    ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → ‖g t - s‖ ≤ R := by
  have hin : ∀ t, 0 ≤ t → ‖g t - s‖ ≤ ρ := fun t ht =>
    h.stays h0 (fun y hy => by have := inward y (by rw [hy]; exact hRρ) hy.le; linarith) ht
  have hT0 : 0 ≤ (ρ ^ 2 - R ^ 2) / (2 * κ) := by
    have : R ^ 2 ≤ ρ ^ 2 := pow_le_pow_left₀ hR hRρ 2
    exact div_nonneg (by linarith) (by linarith)
  set T := (ρ ^ 2 - R ^ 2) / (2 * κ) with hT
  have hcome : ∃ a, 0 ≤ a ∧ ‖g a - s‖ ≤ R := by
    by_contra hne
    push Not at hne
    have key := image_le_of_deriv_right_le_deriv_boundary (f := fun t => ‖g t - s‖ ^ 2)
      (f' := fun t => 2 * inner ℝ (F (g t)) (g t - s)) (a := 0) (b := T) (h.dist_sq_cont s T)
      (fun u hu => h.dist_sq s hu.1) (B := fun t => ρ ^ 2 - 2 * κ * t) (B' := fun _ => -(2 * κ))
      (by simp only [h.start, mul_zero, sub_zero]; exact pow_le_pow_left₀ (norm_nonneg _) h0 2)
      (by fun_prop)
      (fun u _ => by
        have h1 := ((hasDerivAt_id' u).const_mul (2 * κ)).const_sub (ρ ^ 2)
        rw [mul_one] at h1
        exact h1.hasDerivWithinAt)
      (fun u hu => by
        have := inward (g u) (hne u hu.1).le (hin u hu.1)
        linarith) ⟨hT0, le_refl T⟩
    have h2 : 2 * κ * T = ρ ^ 2 - R ^ 2 := by rw [hT]; field_simp
    have h3 : ‖g T - s‖ ^ 2 ≤ R ^ 2 := by
      have : ‖g T - s‖ ^ 2 ≤ ρ ^ 2 - 2 * κ * T := key
      linarith
    have h4 := (sq_le_sq₀ (norm_nonneg _) hR).1 h3
    exact absurd h4 (not_le.2 (hne T hT0))
  obtain ⟨a, ha, haR⟩ := hcome
  refine ⟨a, ha, fun t hat => ?_⟩
  have h5 := (h.rest ha).stays haR
    (fun y hy => by have := inward y hy.ge (by rw [hy]; exact hRρ); linarith) (t := t - a) (by linarith)
  have h6 : a + (t - a) = t := by ring
  simpa only [h6] using h5

/-- **By when it is in.** If at every place at `R` or farther the inward part of the pull is at least
`κ / r²`, the way down is in the ball of radius `R` at the time `(r0³ - R³) / (3 κ)` at the latest. -/
theorem IsWay.in_by {F : E → E} {x s : E} {g : ℝ → E} {R κ : ℝ} (h : IsWay F x g) (hκ : 0 < κ) (hR : 0 < R)
    (h0 : R ≤ ‖x - s‖) (inward : ∀ y, R ≤ ‖y - s‖ → inner ℝ (F y) (y - s) * ‖y - s‖ ≤ -κ) :
    ∃ a, 0 ≤ a ∧ a ≤ (‖x - s‖ ^ 3 - R ^ 3) / (3 * κ) ∧ ‖g a - s‖ ≤ R := by
  set T := (‖x - s‖ ^ 3 - R ^ 3) / (3 * κ) with hT
  have hT0 : 0 ≤ T := div_nonneg (by have := pow_le_pow_left₀ hR.le h0 3; linarith) (by linarith)
  by_contra hne
  push Not at hne
  have hout : ∀ t, 0 ≤ t → t ≤ T → R < ‖g t - s‖ := fun t h1 h2 => hne t h1 h2
  have hd : ∀ t ∈ Ico 0 T, HasDerivWithinAt (fun t => ‖g t - s‖ ^ 3)
      (3 * (inner ℝ (F (g t)) (g t - s) * ‖g t - s‖)) (Ici t) t := by
    intro t ht
    have hpos : 0 < ‖g t - s‖ := hR.trans (hout t ht.1 ht.2.le)
    have h1 := (h.dist_sq s ht.1).sqrt (by positivity)
    have h2 : (fun t => √(‖g t - s‖ ^ 2)) = fun t => ‖g t - s‖ := by
      funext u; exact Real.sqrt_sq (norm_nonneg _)
    rw [h2, Real.sqrt_sq hpos.le] at h1
    refine (h1.fun_pow 3).congr_deriv ?_
    push_cast; field_simp
  have hc : ContinuousOn (fun t => ‖g t - s‖ ^ 3) (Icc 0 T) :=
    ((h.continuousOn.mono fun _ hu => hu.1).sub continuousOn_const).norm.pow 3
  have key := image_le_of_deriv_right_le_deriv_boundary hc hd
    (B := fun t => ‖x - s‖ ^ 3 - 3 * κ * t) (B' := fun _ => -(3 * κ))
    (by simp only [h.start, mul_zero, sub_zero]; exact le_refl _) (by fun_prop)
    (fun u _ => by
      have h1 := ((hasDerivAt_id' u).const_mul (3 * κ)).const_sub (‖x - s‖ ^ 3)
      rw [mul_one] at h1
      exact h1.hasDerivWithinAt)
    (fun u hu => by have := inward (g u) (hout u hu.1 hu.2.le).le; linarith) ⟨hT0, le_refl T⟩
  have h2 : 3 * κ * T = ‖x - s‖ ^ 3 - R ^ 3 := by rw [hT]; field_simp
  have h3 : ‖g T - s‖ ^ 3 ≤ R ^ 3 := by
    have : ‖g T - s‖ ^ 3 ≤ ‖x - s‖ ^ 3 - 3 * κ * T := key
    linarith
  have h4 := hout T hT0 (le_refl T)
  have h5 := pow_lt_pow_left₀ h4 hR.le (show (3 : ℕ) ≠ 0 by norm_num)
  linarith

/-- **The same with no number.** Space of finitely many dimensions, a continuous pull with an inward part
at every place at `R` or farther from `s`: every way down leads into the ball of radius `R`. -/
theorem IsWay.leads [ProperSpace E] {F : E → E} (cF : Continuous F) {x s : E} {g : ℝ → E} {R : ℝ}
    (h : IsWay F x g) (hR : 0 ≤ R) (inward : ∀ y, R ≤ ‖y - s‖ → inner ℝ (F y) (y - s) < 0) :
    ∃ T, 0 ≤ T ∧ ∀ t, T ≤ t → ‖g t - s‖ ≤ R := by
  set ρ := max R ‖x - s‖ with hρ
  set A : Set E := Metric.closedBall s ρ ∩ {y | R ≤ ‖y - s‖} with hA
  have hAc : IsCompact A := (isCompact_closedBall s ρ).inter_right
    (isClosed_le continuous_const (by fun_prop))
  have hκ : ∃ κ, 0 < κ ∧ ∀ y, R ≤ ‖y - s‖ → ‖y - s‖ ≤ ρ → inner ℝ (F y) (y - s) ≤ -κ := by
    rcases A.eq_empty_or_nonempty with he | hne
    · refine ⟨1, one_pos, fun y h1 h2 => ?_⟩
      have : y ∈ A := ⟨mem_closedBall_iff_norm.2 h2, h1⟩
      rw [he] at this; exact absurd this (notMem_empty y)
    · obtain ⟨z, hz, hmax⟩ := hAc.exists_isMaxOn hne
        (f := fun y => (inner ℝ (F y) (y - s) : ℝ))
        ((cF.inner (continuous_id.sub continuous_const)).continuousOn)
      refine ⟨-(inner ℝ (F z) (z - s) : ℝ), by have := inward z hz.2; linarith, fun y h1 h2 => ?_⟩
      have : y ∈ A := ⟨mem_closedBall_iff_norm.2 h2, h1⟩
      have h3 : (inner ℝ (F y) (y - s) : ℝ) ≤ inner ℝ (F z) (z - s) := hmax this
      linarith
  obtain ⟨κ, h1, h2⟩ := hκ
  exact h.comes_in h1 hR (le_max_left _ _) (le_max_right _ _) h2

end
end LCC29
