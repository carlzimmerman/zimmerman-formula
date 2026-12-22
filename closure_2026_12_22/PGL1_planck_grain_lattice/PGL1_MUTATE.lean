import Mathlib

/-!
# PGL1, wrong twins: the true file, the proofs that the twins are false, then one altered copy of each theorem with the same proof.
Every copy named `_WRONG` must fail, and nothing else may. The last section lets Lean check that each refutation refutes exactly its twin.

Lean certifies that the conclusions follow from the premises. It does not certify the premises, and nothing here derives `κ = 1/2`.
`G M d E c` = Newton's constant, a grain's mass, the lattice step, the energy per cell, the speed of light. Dark energy's mass density is `ρ = E / (d ^ 3 * c ^ 2)`, and `κ` is defined by `a0 ^ 2 = κ ^ 2 * (G * ρ * c ^ 2)`.

1. `pair_over_cell`, `half_iff_four_pairs`: for any grains, `κ ^ 2` is the energy of one pair over the energy of one cell; `1/2` needs a cell worth exactly four pairs.
2. `hbar_cancels`, `debye_cell`, `planck_value`: Planck-mass grains whose zero-point energy (three light-speed branches, Debye cut-off) is dark energy give `0.477 < κ < 0.478`. Not `1/2`.
3. `pull_class`, `holes_needed`, `half_at_most`: for grains of any mass at nearest distance `r`, volume per grain `q r ^ 3` and mass share `W`, `κ ^ 2 = q W (G M / (r c ^ 2))`.
   With `q ≤ 1` (a lattice at least as dense as the simple cubic one), grains no heavier than dark energy reach `κ ^ 2 ≥ 1/8` only if `G M / (r c ^ 2) ≥ 1/8`, that is, close to touching black holes; and if horizons do not overlap, `κ ≤ 1/2`.
4. `conserved_grains`: if the grains are only carried apart by expansion, the pull between neighbours grows as `(1 + z) ^ 2` into the past.
5. `cell_pressure`, `dark_energy_needs`: a cell energy that falls as `d ^ (-m)` has pressure `m / 3` times its energy density; dark energy (`-1`) needs `m = -3`, a cell energy that grows with its volume. Zero-point sound has `m = 1`.
6. `long_waves_grow`: sound at the speed of light in a lattice of pulling grains is unstable for every wave number below `√(4 π G n M) / c`. The wave law itself is put in, not proved.
7. `natural_unit`, `half_is_one`, `threshold_average`: form B in the unit `A = 2 a0`; `κ = 1/2` is the statement `A = c √(G ρ)` with coefficient one; and form B as an average over thresholds (their mean `a0` is only checked numerically). These are identities, not a derivation.
8. Added after the criteria: `tail_in_heat`, `horizon_number`, `heat_needs_time`. The heat factor `exp (-m g z / θ)` averaged over a body's quantum tail `exp (-m c z / ħ)` is `1 / (1 + g / a0)` with `a0 = c θ / ħ`; the horizon's heat gives `κ ^ 2 = 2 / (3 π)`, `0.46 < κ < 0.461`;
   and an energy `ħ g / c` takes at least `c / (2 g)` to tell apart.

Not covered: the step from zero-point sound to the energy per cell in 2 (a sum over modes, checked numerically).
-/

open Real

noncomputable section

namespace PGL1

theorem pair_over_cell (G M d E c : ℝ) (hd : 0 < d) (hE : 0 < E) (hc : 0 < c) :
    (G * M / d ^ 2) ^ 2 = (G * M ^ 2 / d / E) * (G * (E / (d ^ 3 * c ^ 2)) * c ^ 2) := by
  field_simp

theorem half_iff_four_pairs (κ e E : ℝ) (hκ : 0 < κ) (hE : 0 < E) (h : κ ^ 2 = e / E) :
    κ = 1 / 2 ↔ E = 4 * e := by
  have h' : κ ^ 2 * E = e := by rw [h]; field_simp
  constructor
  · intro hk; rw [hk] at h'; linarith
  · intro h4
    have h1 : κ ^ 2 = 1 / 4 := by
      have : (κ ^ 2 - 1 / 4) * E = 0 := by linarith
      rcases mul_eq_zero.mp this with h2 | h2 <;> linarith
    nlinarith

theorem hbar_cancels (G M d c ħ C : ℝ) (hd : 0 < d) (hc : 0 < c) (hħ : 0 < ħ) (hC : 0 < C) (hP : G * M ^ 2 = ħ * c) :
    G * M ^ 2 / d / (C * ħ * c / d) = 1 / C := by
  rw [hP]; field_simp

theorem debye_cell : 3 * (6 * π ^ 2) ^ (4 / 3 : ℝ) / (16 * π ^ 2) = 9 / 8 * (6 * π ^ 2) ^ (1 / 3 : ℝ) := by
  have hp : 0 < 6 * π ^ 2 := by positivity
  have h : (6 * π ^ 2) ^ (4 / 3 : ℝ) = (6 * π ^ 2) * (6 * π ^ 2) ^ (1 / 3 : ℝ) := by
    rw [show (4 / 3 : ℝ) = 1 + 1 / 3 by norm_num, Real.rpow_add hp, Real.rpow_one]
  rw [h]; field_simp; ring

theorem planck_value (κ : ℝ) (hκ : 0 < κ) (h : κ ^ 2 = 1 / (3 * (6 * π ^ 2) ^ (4 / 3 : ℝ) / (16 * π ^ 2))) :
    0.477 < κ ∧ κ < 0.478 := by
  rw [debye_cell] at h
  set t := (6 * π ^ 2) ^ (1 / 3 : ℝ) with ht
  have hp : 0 < 6 * π ^ 2 := by positivity
  have t0 : 0 < t := Real.rpow_pos_of_pos hp _
  have t3 : t ^ 3 = 6 * π ^ 2 := by
    rw [ht, ← Real.rpow_natCast, ← Real.rpow_mul hp.le]; norm_num
  have p1 := Real.pi_gt_d4; have p2 := Real.pi_lt_d4
  have q1 : 59.2 < t ^ 3 := by rw [t3]; nlinarith
  have q2 : t ^ 3 < 59.22 := by rw [t3]; nlinarith
  have r1 : 3.897 < t := by
    by_contra hh; rw [not_lt] at hh
    have : t ^ 3 ≤ 3.897 ^ 3 := pow_le_pow_left₀ t0.le hh 3
    norm_num at this; linarith
  have r2 : t < 3.899 := by
    by_contra hh; rw [not_lt] at hh
    have : (3.899 : ℝ) ^ 3 ≤ t ^ 3 := pow_le_pow_left₀ (by norm_num) hh 3
    norm_num at this; linarith
  have k : κ ^ 2 * (9 / 8 * t) = 1 := by rw [h]; field_simp
  constructor
  · by_contra hh; rw [not_lt] at hh
    have : κ ^ 2 ≤ 0.477 ^ 2 := pow_le_pow_left₀ hκ.le hh 2
    nlinarith
  · by_contra hh; rw [not_lt] at hh
    have : (0.478 : ℝ) ^ 2 ≤ κ ^ 2 := pow_le_pow_left₀ (by norm_num) hh 2
    nlinarith

theorem pull_class (G M r q W c : ℝ) (hr : 0 < r) (hq : 0 < q) (hW : 0 < W) (hc : 0 < c) :
    (G * M / r ^ 2) ^ 2 = (q * W * (G * M / (r * c ^ 2))) * (G * (M / (W * (q * r ^ 3))) * c ^ 2) := by
  field_simp

theorem holes_needed (k2 q W s : ℝ) (hq : 0 ≤ q) (hq1 : q ≤ 1) (hW1 : W ≤ 1) (hs : 0 ≤ s) (h : k2 = q * W * s) (hk : 1 / 8 ≤ k2) :
    1 / 8 ≤ s := by
  have h1 : q * W ≤ 1 := by nlinarith
  have h2 : q * W * s ≤ 1 * s := mul_le_mul_of_nonneg_right h1 hs
  linarith

theorem half_at_most (κ q W s : ℝ) (hq : 0 ≤ q) (hq1 : q ≤ 1) (hW1 : W ≤ 1) (hs : 0 ≤ s) (hs1 : s ≤ 1 / 4) (h : κ ^ 2 = q * W * s) :
    κ ≤ 1 / 2 := by
  have h1 : q * W ≤ 1 := by nlinarith
  have h2 : q * W * s ≤ 1 * s := mul_le_mul_of_nonneg_right h1 hs
  nlinarith

theorem conserved_grains (G M d z : ℝ) (hz : 0 < 1 + z) :
    G * M / (d / (1 + z)) ^ 2 = (1 + z) ^ 2 * (G * M / d ^ 2) := by
  have : (1 + z) ≠ 0 := hz.ne'
  rcases eq_or_ne d 0 with rfl | hd
  · simp
  · field_simp

theorem cell_pressure (A m V : ℝ) (hV : 0 < V) :
    HasDerivAt (fun v : ℝ => A * v ^ (-(m / 3))) (-(m / 3 * (A * V ^ (-(m / 3)) / V))) V := by
  have h := (Real.hasDerivAt_rpow_const (x := V) (p := -(m / 3)) (Or.inl hV.ne')).const_mul A
  exact h.congr_deriv (by rw [Real.rpow_sub_one hV.ne']; ring)

theorem dark_energy_needs (m : ℝ) : m / 3 = -1 ↔ m = -3 := by
  constructor <;> intro h <;> linarith

theorem long_waves_grow (c k G n M : ℝ) (hc : 0 < c) (hk : 0 ≤ k) :
    c ^ 2 * k ^ 2 - 4 * π * G * n * M < 0 ↔ k < √(4 * π * G * n * M) / c := by
  rw [lt_div_iff₀ hc, Real.lt_sqrt (by positivity)]
  constructor <;> intro h <;> nlinarith

theorem natural_unit (a b g : ℝ) (ha : 0 < a) (hb : 0 ≤ b) (h : g ^ 2 = b * (g + a)) :
    b = √((g + (g - b)) ^ 2 + (2 * a) ^ 2) - 2 * a := by
  have : (g + (g - b)) ^ 2 + (2 * a) ^ 2 = (b + 2 * a) ^ 2 := by nlinarith
  rw [this, Real.sqrt_sq (by linarith)]; ring

theorem half_is_one (κ A : ℝ) (hA : A ≠ 0) : 2 * (κ * A) = A ↔ κ = 1 / 2 := by
  constructor
  · intro h
    have : (2 * κ - 1) * A = 0 := by linarith
    rcases mul_eq_zero.mp this with h1 | h1
    · linarith
    · exact absurd h1 hA
  · rintro rfl; ring

theorem threshold_average (a g : ℝ) (ha : 0 < a) (hg : 0 ≤ g) :
    ∫ s in (0 : ℝ)..g, (g - s) * (2 * a ^ 2 / (a + s) ^ 3) = g ^ 2 / (a + g) := by
  have pos : ∀ s ∈ Set.uIcc 0 g, 0 < a + s := by
    intro s hs; rw [Set.uIcc_of_le hg] at hs; linarith [hs.1]
  have d : ∀ s ∈ Set.uIcc 0 g, HasDerivAt (fun s => 2 * a ^ 2 * ((a + s)⁻¹ - (g + a) / 2 * ((a + s) ^ 2)⁻¹)) ((g - s) * (2 * a ^ 2 / (a + s) ^ 3)) s := by
    intro s hs
    have hp := pos s hs
    have h0 : HasDerivAt (fun s : ℝ => a + s) 1 s := by simpa using (hasDerivAt_id s).const_add a
    have h1 := h0.inv hp.ne'
    have h2 := (h0.pow 2).inv (pow_ne_zero 2 hp.ne')
    have h := (h1.sub (h2.const_mul ((g + a) / 2))).const_mul (2 * a ^ 2)
    refine HasDerivAt.congr_deriv (f := fun s => 2 * a ^ 2 * ((a + s)⁻¹ - (g + a) / 2 * ((a + s) ^ 2)⁻¹)) h ?_
    have := hp.ne'
    norm_num
    field_simp
    ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt d]
  · have h1 : a + g ≠ 0 := by positivity
    have h2 : a ≠ 0 := ha.ne'
    have h3 : a + 0 ≠ 0 := by simpa using h2
    field_simp
    ring
  · apply ContinuousOn.intervalIntegrable
    apply ContinuousOn.mul (by fun_prop)
    apply ContinuousOn.div (by fun_prop) (by fun_prop)
    intro s hs; exact pow_ne_zero 3 (pos s hs).ne'

theorem tail_in_heat (m g c ħ θ : ℝ) (hm : 0 < m) (hg : 0 ≤ g) (hc : 0 < c) (hħ : 0 < ħ) (hθ : 0 < θ) :
    (∫ z in Set.Ioi (0 : ℝ), exp (-(m * c / ħ) * z) * exp (-(m * g / θ) * z)) / (∫ z in Set.Ioi (0 : ℝ), exp (-(m * c / ħ) * z)) = 1 / (1 + g / (c * θ / ħ)) := by
  have h1 : (fun z : ℝ => exp (-(m * c / ħ) * z) * exp (-(m * g / θ) * z)) = fun z => exp (-(m * c / ħ + m * g / θ) * z) := by
    funext z; rw [← exp_add]; congr 1; ring
  have p1 : 0 < m * c / ħ := by positivity
  have p2 : 0 ≤ m * g / θ := by positivity
  rw [h1, integral_exp_mul_Ioi (by linarith) 0, integral_exp_mul_Ioi (by linarith) 0]
  simp only [mul_zero, exp_zero]
  field_simp

theorem horizon_number (κ c G ρ H : ℝ) (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hH : H ^ 2 = 8 * π * G * ρ / 3) (h : κ ^ 2 * (G * ρ * c ^ 2) = (c * (H / (2 * π))) ^ 2) :
    κ ^ 2 = 2 / (3 * π) ∧ 0.46 < κ ∧ κ < 0.461 := by
  have hp := Real.pi_pos; have p1 := Real.pi_gt_d4; have p2 := Real.pi_lt_d4
  have e : κ ^ 2 = 2 / (3 * π) := by
    have h2 : κ ^ 2 * (G * ρ * c ^ 2) = 2 / (3 * π) * (G * ρ * c ^ 2) := by
      rw [h, mul_pow, div_pow, hH]; field_simp; ring
    exact mul_right_cancel₀ (by positivity) h2
  have k : κ ^ 2 * (3 * π) = 2 := by rw [e]; field_simp
  refine ⟨e, ?_, ?_⟩
  · by_contra hh; rw [not_lt] at hh
    have : κ ^ 2 ≤ 0.46 ^ 2 := pow_le_pow_left₀ hκ.le hh 2
    nlinarith
  · by_contra hh; rw [not_lt] at hh
    have : (0.461 : ℝ) ^ 2 ≤ κ ^ 2 := pow_le_pow_left₀ (by norm_num) hh 2
    nlinarith

theorem heat_needs_time (ħ c g t : ℝ) (hħ : 0 < ħ) (hc : 0 < c) (hg : 0 < g) (h : ħ / 2 ≤ ħ * g / c * t) :
    c / (2 * g) ≤ t := by
  rw [div_le_iff₀ (by positivity)]
  have h1 : ħ * g / c * t = ħ * (g * t) / c := by ring
  rw [h1, le_div_iff₀ hc] at h
  have : ħ * c ≤ ħ * (t * (2 * g)) := by nlinarith
  exact le_of_mul_le_mul_left this hħ

/-! ## Every wrong twin is false -/

theorem pair_over_cell_false : ¬ (∀ (G M d E c : ℝ) (hd : 0 < d) (hE : 0 < E) (hc : 0 < c), (G * M / d ^ 2) ^ 2 = (G * M ^ 2 / d / E) * (G * (E / (d ^ 2 * c ^ 2)) * c ^ 2)) := by
  intro h; have := h 1 1 2 1 1 (by norm_num) (by norm_num) (by norm_num); norm_num at this

theorem half_iff_four_pairs_false : ¬ (∀ (κ e E : ℝ) (hκ : 0 < κ) (hE : 0 < E) (h : κ ^ 2 = e / E), κ = 1 / 2 ↔ E = 2 * e) := by
  intro h; have := (h (1/2) 1 4 (by norm_num) (by norm_num) (by norm_num)).mp rfl; norm_num at this

theorem hbar_cancels_false : ¬ (∀ (G M d c ħ C : ℝ) (hd : 0 < d) (hc : 0 < c) (hħ : 0 < ħ) (hC : 0 < C) (hP : G * M ^ 2 = ħ * c), G * M ^ 2 / d / (C * ħ * c / d) = C) := by
  intro h; have := h 1 1 1 1 1 2 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num); norm_num at this

theorem debye_cell_false : ¬ (3 * (6 * π ^ 2) ^ (4 / 3 : ℝ) / (16 * π ^ 2) = 4 / 3 * (6 * π ^ 2) ^ (1 / 3 : ℝ)) := by
  rw [debye_cell]; intro h
  have : 0 < (6 * π ^ 2) ^ (1 / 3 : ℝ) := Real.rpow_pos_of_pos (by positivity) _
  linarith

theorem planck_value_false : ¬ (∀ (κ : ℝ) (hκ : 0 < κ) (h : κ ^ 2 = 1 / (3 * (6 * π ^ 2) ^ (4 / 3 : ℝ) / (16 * π ^ 2))), 0.49 < κ ∧ κ < 0.51) := by
  intro h
  have p : 0 < 1 / (3 * (6 * π ^ 2) ^ (4 / 3 : ℝ) / (16 * π ^ 2)) := by positivity
  have q := h _ (Real.sqrt_pos.mpr p) (Real.sq_sqrt p.le)
  have r := planck_value _ (Real.sqrt_pos.mpr p) (Real.sq_sqrt p.le)
  linarith [q.1, r.2]

theorem pull_class_false : ¬ (∀ (G M r q W c : ℝ) (hr : 0 < r) (hq : 0 < q) (hW : 0 < W) (hc : 0 < c), (G * M / r ^ 2) ^ 2 = (q * W * (G * M / (r * c ^ 2))) * (G * (M / (W * (q * r ^ 2))) * c ^ 2)) := by
  intro h; have := h 1 1 2 1 1 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num); norm_num at this

theorem holes_needed_false : ¬ (∀ (k2 q W s : ℝ) (hq : 0 ≤ q) (hq1 : q ≤ 1) (hW1 : W ≤ 1) (hs : 0 ≤ s) (h : k2 = q * W * s) (hk : 1 / 8 ≤ k2), 1 / 4 ≤ s) := by
  intro h; have := h (1/8) 1 1 (1/8) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num); norm_num at this

theorem half_at_most_false : ¬ (∀ (κ q W s : ℝ) (hq : 0 ≤ q) (hq1 : q ≤ 1) (hW1 : W ≤ 1) (hs : 0 ≤ s) (hs1 : s ≤ 1 / 4) (h : κ ^ 2 = q * W * s), κ ≤ 2 / 5) := by
  intro h; have := h (1/2) 1 1 (1/4) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num); norm_num at this

theorem conserved_grains_false : ¬ (∀ (G M d z : ℝ) (hz : 0 < 1 + z), G * M / (d / (1 + z)) ^ 2 = (1 + z) ^ 3 * (G * M / d ^ 2)) := by
  intro h; have := h 1 1 1 1 (by norm_num); norm_num at this

theorem cell_pressure_false : ¬ (∀ (A m V : ℝ) (hV : 0 < V), HasDerivAt (fun v : ℝ => A * v ^ (-(m / 3))) (m / 3 * (A * V ^ (-(m / 3)) / V)) V) := by
  intro h; have := (h 1 3 1 (by norm_num)).unique (cell_pressure 1 3 1 (by norm_num)); norm_num at this

theorem dark_energy_needs_false : ¬ (∀ (m : ℝ), m / 3 = -1 ↔ m = -1) := by
  intro h; have := (h (-3)).mp (by norm_num); norm_num at this

theorem long_waves_grow_false : ¬ (∀ (c k G n M : ℝ) (hc : 0 < c) (hk : 0 ≤ k), c ^ 2 * k ^ 2 - 4 * π * G * n * M < 0 ↔ √(4 * π * G * n * M) / c < k) := by
  intro h; have q := (h 1 0 1 1 1 (by norm_num) (by norm_num)).mp (by have := Real.pi_pos; nlinarith)
  have p : 0 ≤ √(4 * π * 1 * 1 * 1) / 1 := by positivity
  linarith

theorem natural_unit_false : ¬ (∀ (a b g : ℝ) (ha : 0 < a) (hb : 0 ≤ b) (h : g ^ 2 = b * (g + a)), b = √((g + (g - b)) ^ 2 + a ^ 2) - a) := by
  intro h; have := h 1 (1/2) 1 (by norm_num) (by norm_num) (by norm_num)
  have q : √((1 + (1 - 1 / 2 : ℝ)) ^ 2 + 1 ^ 2) = 3 / 2 := by linarith
  have r := Real.sq_sqrt (show (0:ℝ) ≤ (1 + (1 - 1 / 2 : ℝ)) ^ 2 + 1 ^ 2 by norm_num)
  rw [q] at r; norm_num at r

theorem half_is_one_false : ¬ (∀ (κ A : ℝ) (hA : A ≠ 0), 2 * (κ * A) = A ↔ κ = 1) := by
  intro h; have := (h (1/2) 1 (by norm_num)).mp (by norm_num); norm_num at this

theorem threshold_average_false : ¬ (∀ (a g : ℝ) (ha : 0 < a) (hg : 0 ≤ g), ∫ s in (0 : ℝ)..g, (g - s) * (2 * a ^ 2 / (a + s) ^ 3) = g / (a + g)) := by
  intro h; have := h 1 2 (by norm_num) (by norm_num)
  rw [threshold_average 1 2 (by norm_num) (by norm_num)] at this; norm_num at this

theorem tail_in_heat_false : ¬ (∀ (m g c ħ θ : ℝ) (hm : 0 < m) (hg : 0 ≤ g) (hc : 0 < c) (hħ : 0 < ħ) (hθ : 0 < θ), (∫ z in Set.Ioi (0 : ℝ), exp (-(m * c / ħ) * z) * exp (-(m * g / θ) * z)) / (∫ z in Set.Ioi (0 : ℝ), exp (-(m * c / ħ) * z)) = 1 / (1 + g / (2 * (c * θ / ħ)))) := by
  intro h; have := h 1 1 1 1 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
  rw [tail_in_heat 1 1 1 1 1 (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)] at this; norm_num at this

theorem horizon_number_false : ¬ (∀ (κ c G ρ H : ℝ) (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hH : H ^ 2 = 8 * π * G * ρ / 3) (h : κ ^ 2 * (G * ρ * c ^ 2) = (c * (H / (2 * π))) ^ 2), κ ^ 2 = 2 / (3 * π) ∧ 0.49 < κ ∧ κ < 0.51) := by
  intro h
  have p : 0 < 2 / (3 * π) := by positivity
  have e : √(2 / (3 * π)) ^ 2 * (1 * 1 * 1 ^ 2) = (1 * (√(8 * π * 1 * 1 / 3) / (2 * π))) ^ 2 := by
    rw [mul_pow, div_pow, Real.sq_sqrt p.le, Real.sq_sqrt (show (0:ℝ) ≤ 8 * π * 1 * 1 / 3 by positivity)]
    first | (field_simp; ring) | field_simp
  have q := h _ 1 1 1 _ (Real.sqrt_pos.mpr p) one_pos one_pos one_pos (Real.sq_sqrt (by positivity)) e
  have r := horizon_number _ 1 1 1 _ (Real.sqrt_pos.mpr p) one_pos one_pos one_pos (Real.sq_sqrt (by positivity)) e
  linarith [q.2.1, r.2.2]

theorem heat_needs_time_false : ¬ (∀ (ħ c g t : ℝ) (hħ : 0 < ħ) (hc : 0 < c) (hg : 0 < g) (h : ħ / 2 ≤ ħ * g / c * t), c / g ≤ t) := by
  intro h; have := h 1 1 1 (1/2) (by norm_num) (by norm_num) (by norm_num) (by norm_num); norm_num at this

/-! ## Wrong twins -/

theorem pair_over_cell_WRONG (G M d E c : ℝ) (hd : 0 < d) (hE : 0 < E) (hc : 0 < c) :
    (G * M / d ^ 2) ^ 2 = (G * M ^ 2 / d / E) * (G * (E / (d ^ 2 * c ^ 2)) * c ^ 2) := by
  field_simp

theorem half_iff_four_pairs_WRONG (κ e E : ℝ) (hκ : 0 < κ) (hE : 0 < E) (h : κ ^ 2 = e / E) :
    κ = 1 / 2 ↔ E = 2 * e := by
  have h' : κ ^ 2 * E = e := by rw [h]; field_simp
  constructor
  · intro hk; rw [hk] at h'; linarith
  · intro h4
    have h1 : κ ^ 2 = 1 / 4 := by
      have : (κ ^ 2 - 1 / 4) * E = 0 := by linarith
      rcases mul_eq_zero.mp this with h2 | h2 <;> linarith
    nlinarith

theorem hbar_cancels_WRONG (G M d c ħ C : ℝ) (hd : 0 < d) (hc : 0 < c) (hħ : 0 < ħ) (hC : 0 < C) (hP : G * M ^ 2 = ħ * c) :
    G * M ^ 2 / d / (C * ħ * c / d) = C := by
  rw [hP]; field_simp

theorem debye_cell_WRONG : 3 * (6 * π ^ 2) ^ (4 / 3 : ℝ) / (16 * π ^ 2) = 4 / 3 * (6 * π ^ 2) ^ (1 / 3 : ℝ) := by
  have hp : 0 < 6 * π ^ 2 := by positivity
  have h : (6 * π ^ 2) ^ (4 / 3 : ℝ) = (6 * π ^ 2) * (6 * π ^ 2) ^ (1 / 3 : ℝ) := by
    rw [show (4 / 3 : ℝ) = 1 + 1 / 3 by norm_num, Real.rpow_add hp, Real.rpow_one]
  rw [h]; field_simp; ring

theorem planck_value_WRONG (κ : ℝ) (hκ : 0 < κ) (h : κ ^ 2 = 1 / (3 * (6 * π ^ 2) ^ (4 / 3 : ℝ) / (16 * π ^ 2))) :
    0.49 < κ ∧ κ < 0.51 := by
  rw [debye_cell] at h
  set t := (6 * π ^ 2) ^ (1 / 3 : ℝ) with ht
  have hp : 0 < 6 * π ^ 2 := by positivity
  have t0 : 0 < t := Real.rpow_pos_of_pos hp _
  have t3 : t ^ 3 = 6 * π ^ 2 := by
    rw [ht, ← Real.rpow_natCast, ← Real.rpow_mul hp.le]; norm_num
  have p1 := Real.pi_gt_d4; have p2 := Real.pi_lt_d4
  have q1 : 59.2 < t ^ 3 := by rw [t3]; nlinarith
  have q2 : t ^ 3 < 59.22 := by rw [t3]; nlinarith
  have r1 : 3.897 < t := by
    by_contra hh; rw [not_lt] at hh
    have : t ^ 3 ≤ 3.897 ^ 3 := pow_le_pow_left₀ t0.le hh 3
    norm_num at this; linarith
  have r2 : t < 3.899 := by
    by_contra hh; rw [not_lt] at hh
    have : (3.899 : ℝ) ^ 3 ≤ t ^ 3 := pow_le_pow_left₀ (by norm_num) hh 3
    norm_num at this; linarith
  have k : κ ^ 2 * (9 / 8 * t) = 1 := by rw [h]; field_simp
  constructor
  · by_contra hh; rw [not_lt] at hh
    have : κ ^ 2 ≤ 0.477 ^ 2 := pow_le_pow_left₀ hκ.le hh 2
    nlinarith
  · by_contra hh; rw [not_lt] at hh
    have : (0.478 : ℝ) ^ 2 ≤ κ ^ 2 := pow_le_pow_left₀ (by norm_num) hh 2
    nlinarith

theorem pull_class_WRONG (G M r q W c : ℝ) (hr : 0 < r) (hq : 0 < q) (hW : 0 < W) (hc : 0 < c) :
    (G * M / r ^ 2) ^ 2 = (q * W * (G * M / (r * c ^ 2))) * (G * (M / (W * (q * r ^ 2))) * c ^ 2) := by
  field_simp

theorem holes_needed_WRONG (k2 q W s : ℝ) (hq : 0 ≤ q) (hq1 : q ≤ 1) (hW1 : W ≤ 1) (hs : 0 ≤ s) (h : k2 = q * W * s) (hk : 1 / 8 ≤ k2) :
    1 / 4 ≤ s := by
  have h1 : q * W ≤ 1 := by nlinarith
  have h2 : q * W * s ≤ 1 * s := mul_le_mul_of_nonneg_right h1 hs
  linarith

theorem half_at_most_WRONG (κ q W s : ℝ) (hq : 0 ≤ q) (hq1 : q ≤ 1) (hW1 : W ≤ 1) (hs : 0 ≤ s) (hs1 : s ≤ 1 / 4) (h : κ ^ 2 = q * W * s) :
    κ ≤ 2 / 5 := by
  have h1 : q * W ≤ 1 := by nlinarith
  have h2 : q * W * s ≤ 1 * s := mul_le_mul_of_nonneg_right h1 hs
  nlinarith

theorem conserved_grains_WRONG (G M d z : ℝ) (hz : 0 < 1 + z) :
    G * M / (d / (1 + z)) ^ 2 = (1 + z) ^ 3 * (G * M / d ^ 2) := by
  have : (1 + z) ≠ 0 := hz.ne'
  rcases eq_or_ne d 0 with rfl | hd
  · simp
  · field_simp

theorem cell_pressure_WRONG (A m V : ℝ) (hV : 0 < V) :
    HasDerivAt (fun v : ℝ => A * v ^ (-(m / 3))) (m / 3 * (A * V ^ (-(m / 3)) / V)) V := by
  have h := (Real.hasDerivAt_rpow_const (x := V) (p := -(m / 3)) (Or.inl hV.ne')).const_mul A
  exact h.congr_deriv (by rw [Real.rpow_sub_one hV.ne']; ring)

theorem dark_energy_needs_WRONG (m : ℝ) : m / 3 = -1 ↔ m = -1 := by
  constructor <;> intro h <;> linarith

theorem long_waves_grow_WRONG (c k G n M : ℝ) (hc : 0 < c) (hk : 0 ≤ k) :
    c ^ 2 * k ^ 2 - 4 * π * G * n * M < 0 ↔ √(4 * π * G * n * M) / c < k := by
  rw [lt_div_iff₀ hc, Real.lt_sqrt (by positivity)]
  constructor <;> intro h <;> nlinarith

theorem natural_unit_WRONG (a b g : ℝ) (ha : 0 < a) (hb : 0 ≤ b) (h : g ^ 2 = b * (g + a)) :
    b = √((g + (g - b)) ^ 2 + a ^ 2) - a := by
  have : (g + (g - b)) ^ 2 + (2 * a) ^ 2 = (b + 2 * a) ^ 2 := by nlinarith
  rw [this, Real.sqrt_sq (by linarith)]; ring

theorem half_is_one_WRONG (κ A : ℝ) (hA : A ≠ 0) : 2 * (κ * A) = A ↔ κ = 1 := by
  constructor
  · intro h
    have : (2 * κ - 1) * A = 0 := by linarith
    rcases mul_eq_zero.mp this with h1 | h1
    · linarith
    · exact absurd h1 hA
  · rintro rfl; ring

theorem threshold_average_WRONG (a g : ℝ) (ha : 0 < a) (hg : 0 ≤ g) :
    ∫ s in (0 : ℝ)..g, (g - s) * (2 * a ^ 2 / (a + s) ^ 3) = g / (a + g) := by
  have pos : ∀ s ∈ Set.uIcc 0 g, 0 < a + s := by
    intro s hs; rw [Set.uIcc_of_le hg] at hs; linarith [hs.1]
  have d : ∀ s ∈ Set.uIcc 0 g, HasDerivAt (fun s => 2 * a ^ 2 * ((a + s)⁻¹ - (g + a) / 2 * ((a + s) ^ 2)⁻¹)) ((g - s) * (2 * a ^ 2 / (a + s) ^ 3)) s := by
    intro s hs
    have hp := pos s hs
    have h0 : HasDerivAt (fun s : ℝ => a + s) 1 s := by simpa using (hasDerivAt_id s).const_add a
    have h1 := h0.inv hp.ne'
    have h2 := (h0.pow 2).inv (pow_ne_zero 2 hp.ne')
    have h := (h1.sub (h2.const_mul ((g + a) / 2))).const_mul (2 * a ^ 2)
    refine HasDerivAt.congr_deriv (f := fun s => 2 * a ^ 2 * ((a + s)⁻¹ - (g + a) / 2 * ((a + s) ^ 2)⁻¹)) h ?_
    have := hp.ne'
    norm_num
    field_simp
    ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt d]
  · have h1 : a + g ≠ 0 := by positivity
    have h2 : a ≠ 0 := ha.ne'
    have h3 : a + 0 ≠ 0 := by simpa using h2
    field_simp
    ring
  · apply ContinuousOn.intervalIntegrable
    apply ContinuousOn.mul (by fun_prop)
    apply ContinuousOn.div (by fun_prop) (by fun_prop)
    intro s hs; exact pow_ne_zero 3 (pos s hs).ne'

theorem tail_in_heat_WRONG (m g c ħ θ : ℝ) (hm : 0 < m) (hg : 0 ≤ g) (hc : 0 < c) (hħ : 0 < ħ) (hθ : 0 < θ) :
    (∫ z in Set.Ioi (0 : ℝ), exp (-(m * c / ħ) * z) * exp (-(m * g / θ) * z)) / (∫ z in Set.Ioi (0 : ℝ), exp (-(m * c / ħ) * z)) = 1 / (1 + g / (2 * (c * θ / ħ))) := by
  have h1 : (fun z : ℝ => exp (-(m * c / ħ) * z) * exp (-(m * g / θ) * z)) = fun z => exp (-(m * c / ħ + m * g / θ) * z) := by
    funext z; rw [← exp_add]; congr 1; ring
  have p1 : 0 < m * c / ħ := by positivity
  have p2 : 0 ≤ m * g / θ := by positivity
  rw [h1, integral_exp_mul_Ioi (by linarith) 0, integral_exp_mul_Ioi (by linarith) 0]
  simp only [mul_zero, exp_zero]
  field_simp

theorem horizon_number_WRONG (κ c G ρ H : ℝ) (hκ : 0 < κ) (hc : 0 < c) (hG : 0 < G) (hρ : 0 < ρ) (hH : H ^ 2 = 8 * π * G * ρ / 3) (h : κ ^ 2 * (G * ρ * c ^ 2) = (c * (H / (2 * π))) ^ 2) :
    κ ^ 2 = 2 / (3 * π) ∧ 0.49 < κ ∧ κ < 0.51 := by
  have hp := Real.pi_pos; have p1 := Real.pi_gt_d4; have p2 := Real.pi_lt_d4
  have e : κ ^ 2 = 2 / (3 * π) := by
    have h2 : κ ^ 2 * (G * ρ * c ^ 2) = 2 / (3 * π) * (G * ρ * c ^ 2) := by
      rw [h, mul_pow, div_pow, hH]; field_simp; ring
    exact mul_right_cancel₀ (by positivity) h2
  have k : κ ^ 2 * (3 * π) = 2 := by rw [e]; field_simp
  refine ⟨e, ?_, ?_⟩
  · by_contra hh; rw [not_lt] at hh
    have : κ ^ 2 ≤ 0.46 ^ 2 := pow_le_pow_left₀ hκ.le hh 2
    nlinarith
  · by_contra hh; rw [not_lt] at hh
    have : (0.461 : ℝ) ^ 2 ≤ κ ^ 2 := pow_le_pow_left₀ (by norm_num) hh 2
    nlinarith

theorem heat_needs_time_WRONG (ħ c g t : ℝ) (hħ : 0 < ħ) (hc : 0 < c) (hg : 0 < g) (h : ħ / 2 ≤ ħ * g / c * t) :
    c / g ≤ t := by
  rw [div_le_iff₀ (by positivity)]
  have h1 : ħ * g / c * t = ħ * (g * t) / c := by ring
  rw [h1, le_div_iff₀ hc] at h
  have : ħ * c ≤ ħ * (t * (2 * g)) := by nlinarith
  exact le_of_mul_le_mul_left this hħ

/-! ## Each refutation refutes exactly its twin -/

example : ¬ type_of% @pair_over_cell_WRONG := pair_over_cell_false
example : ¬ type_of% @half_iff_four_pairs_WRONG := half_iff_four_pairs_false
example : ¬ type_of% @hbar_cancels_WRONG := hbar_cancels_false
example : ¬ type_of% @debye_cell_WRONG := debye_cell_false
example : ¬ type_of% @planck_value_WRONG := planck_value_false
example : ¬ type_of% @pull_class_WRONG := pull_class_false
example : ¬ type_of% @holes_needed_WRONG := holes_needed_false
example : ¬ type_of% @half_at_most_WRONG := half_at_most_false
example : ¬ type_of% @conserved_grains_WRONG := conserved_grains_false
example : ¬ type_of% @cell_pressure_WRONG := cell_pressure_false
example : ¬ type_of% @dark_energy_needs_WRONG := dark_energy_needs_false
example : ¬ type_of% @long_waves_grow_WRONG := long_waves_grow_false
example : ¬ type_of% @natural_unit_WRONG := natural_unit_false
example : ¬ type_of% @half_is_one_WRONG := half_is_one_false
example : ¬ type_of% @threshold_average_WRONG := threshold_average_false
example : ¬ type_of% @tail_in_heat_WRONG := tail_in_heat_false
example : ¬ type_of% @horizon_number_WRONG := horizon_number_false
example : ¬ type_of% @heat_needs_time_WRONG := heat_needs_time_false

end PGL1
