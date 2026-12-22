import Mathlib

/-!
# HCM1, wrong twins: the true file, the proofs that the twins are false, then one altered copy of each main theorem with the same proof.
Every copy named `_WRONG` must fail, and nothing else may. The last section lets Lean check that each refutation refutes exactly its twin.

Lean certifies that the conclusions follow from the premises. It does not certify the premises.
`a₀ = κ c √(G ρ)`, with `ρ` the density of dark energy, and `x = g / a₀`.

* **P1** (postulate): empty space has a two-dimensional crystal sheet. A pull `g` multiplies the sheet's elastic energy by `1 + x`. The law's extra energy is the change
  this makes in the sheet's equilibrium free energy, beyond first order.
* **P2** (postulate): the sheet is the cosmic horizon, and its free energy counts evenly through the volume inside.
* **K1**: no linear answer at zero pull. **K2**: temperature and entropy of the horizon, and Friedmann's equation with vacuum energy alone.
* **K3**: sound in the sheet is not faster than light, the sheet's inertia per area being `T s / c²`. **K4**: a sheet is a crystal only while pairs of defects stay bound.

Results.
1. `full_chain`: the field equation is form B, `g² / (a₀ + g) = g_N`, and `κ ≤ (1/2) (4/3)^(1/4) = 0.5373`, for every stiffness and every lattice with one site per cell
   and two motions per site. With `p` sites per cell the ceiling is `√p` times higher (`sites_per_cell`), so there is no general one.
   With sound at `c` and at the melting point: 1/2 for one site per `b²`, 0.5373 for the triangular lattice, 0.5066 for springs between neighbours
   (`kappa_half`, `kappa_triangular`, `kappa_springs`). It is only a ceiling (`every_smaller_value`), and it needs both K3 and K4.
2. **The premises do not hold together once there is a pull** (`ceiling_under_pull`, `half_stops`, `no_sheet_for_every_pull`). P1 makes the sheet stiffer and so its sound faster.
   At `κ = 1/2` K3 fails as soon as `g > 0.155 a₀`. So `full_chain` is true, but it does not describe a galaxy. The heat law behind P1 also fails at the horizon's own
   temperature, where every wave of the sheet is quantum. Lean does not see this.
3. A repair, found after the criteria were frozen (`grain_chain`): one loose grain per site feels the pull, not the springs. Same law, same ceiling; K3 is assumed for springs that no pull touches.
   In it `a₀` is exactly half of the weakest pull that can hold the grains (`edge_half`). One grain per site is a further postulate.
4. `too_slow`: if the law's extra pull comes from mass that the pull shifts in flat layers, the answer takes at least `√(2 a₀ / ((a₀ + g) 4 π G r))`, `r` being the density of that mass.

So this file certifies implications. It is not a derivation of one half.
-/

open MeasureTheory Filter Real Set Topology Module

namespace HCM1

/-! ## 1. Free energy of a stiffened sheet -/

section Sheet
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [MeasurableSpace E] [BorelSpace E] [FiniteDimensional ℝ E]
  (m : Measure E) [m.IsAddHaarMeasure]

/-- Sum of the thermal weights of all shapes of a sheet with elastic energy `U`, at thermal energy `τ = k T`. -/
noncomputable def weights (U : E → ℝ) (τ : ℝ) : ℝ := ∫ u, exp (-(U u / τ)) ∂m

/-- Equilibrium free energy of the sheet. -/
noncomputable def freeEnergy (U : E → ℝ) (τ : ℝ) : ℝ := -(τ * log (weights m U τ))

/-- Stiffening every spring of a sheet with `N` sites (`2 N` sideways motions) by `s` divides the weight sum by `s ^ N`, whatever the springs are. -/
theorem stiffen {U : E → ℝ} {τ s : ℝ} {N : ℕ} (hU : ∀ (r : ℝ) (u : E), U (r • u) = r ^ 2 * U u) (hN : finrank ℝ E = 2 * N) (hs : 0 < s) :
    weights m (fun u => s * U u) τ = (s ^ N)⁻¹ * weights m U τ := by
  have h := Measure.integral_comp_smul m (fun u => exp (-(U u / τ))) (√s)
  have e : (fun u => exp (-(s * U u / τ))) = fun u => exp (-(U (√s • u) / τ)) := by
    funext u; rw [hU, Real.sq_sqrt hs.le]
  unfold weights
  rw [e, h, hN, pow_mul, Real.sq_sqrt hs.le, abs_of_pos (by positivity), smul_eq_mul]

lemma freeEnergy_stiffen {U : E → ℝ} {τ s : ℝ} {N : ℕ} (hU : ∀ (r : ℝ) (u : E), U (r • u) = r ^ 2 * U u) (hN : finrank ℝ E = 2 * N)
    (hZ : 0 < weights m U τ) (hs : 0 < s) : freeEnergy m (fun u => s * U u) τ = N * τ * log s + freeEnergy m U τ := by
  unfold freeEnergy
  rw [stiffen m hU hN hs, log_mul (by positivity) hZ.ne', log_inv, log_pow]; ring

lemma freeEnergy_slope {U : E → ℝ} {τ : ℝ} {N : ℕ} (hU : ∀ (r : ℝ) (u : E), U (r • u) = r ^ 2 * U u) (hN : finrank ℝ E = 2 * N)
    (hZ : 0 < weights m U τ) : deriv (fun t => freeEnergy m (fun u => (1 + t) * U u) τ) 0 = N * τ := by
  have h1 : HasDerivAt (fun t : ℝ => N * τ * log (1 + t) + freeEnergy m U τ) (N * τ * (1 / (1 + 0))) 0 :=
    ((((hasDerivAt_id (0:ℝ)).const_add 1).log (by norm_num)).const_mul (N * τ)).add_const _
  have h2 : (fun t => freeEnergy m (fun u => (1 + t) * U u) τ) =ᶠ[𝓝 0] fun t => N * τ * log (1 + t) + freeEnergy m U τ := by
    filter_upwards [lt_mem_nhds (show (-1:ℝ) < 0 by norm_num)] with t ht
    exact freeEnergy_stiffen m hU hN hZ (by linarith)
  rw [(h1.congr_of_eventuallyEq h2).deriv]; norm_num

/-- **P1 worked out.** If a pull `g` stiffens the sheet by `1 + x`, its free energy changes, beyond first order, by `-N k T (x - log (1 + x))`. -/
theorem sheet_law {U : E → ℝ} {τ x : ℝ} {N : ℕ} (hU : ∀ (r : ℝ) (u : E), U (r • u) = r ^ 2 * U u) (hN : finrank ℝ E = 2 * N)
    (hZ : 0 < weights m U τ) (hx : 0 ≤ x) :
    freeEnergy m (fun u => (1 + x) * U u) τ - freeEnergy m U τ - x * deriv (fun t => freeEnergy m (fun u => (1 + t) * U u) τ) 0
      = -(N * τ * (x - log (1 + x))) := by
  rw [freeEnergy_slope m hU hN hZ, freeEnergy_stiffen m hU hN hZ (by linarith)]; ring

end Sheet

/-! ## 2. The law: Einstein's field energy and the sheet's part -/

/-- Energy per volume of a pull `g`: Einstein's `g² / (8 π G)` and an extra part of strength `A`. -/
noncomputable def energy (G A a g : ℝ) : ℝ := g ^ 2 / (8 * π * G) - A * (g / a - log (1 + g / a))

lemma log_cubic {y : ℝ} (hy : 0 < y) (h1 : y < 1) : |(y - log (1 + y)) / y ^ 2 - 1 / 2| ≤ y / (1 - y) := by
  have h := abs_log_sub_add_sum_range_le (x := -y) (by rw [abs_neg, abs_of_pos hy]; exact h1) 2
  rw [abs_neg, abs_of_pos hy] at h
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, sub_neg_eq_add] at h
  have e : (y - log (1 + y)) / y ^ 2 - 1 / 2 = -((0 + (-y) ^ (0 + 1) / ((0:ℕ) + 1) + (-y) ^ (1 + 1) / ((1:ℕ) + 1) + log (1 + y)) / y ^ 2) := by
    field_simp; push_cast; ring
  rw [e, abs_neg, abs_div, abs_of_pos (by positivity : 0 < y ^ 2), div_le_iff₀ (by positivity)]
  refine h.trans (le_of_eq ?_); have : 1 - y ≠ 0 := by linarith
  field_simp

lemma log_limit : Tendsto (fun y : ℝ => (y - log (1 + y)) / y ^ 2) (𝓝[>] 0) (𝓝 (1 / 2)) := by
  rw [tendsto_iff_norm_sub_tendsto_zero]
  have h0 : Tendsto (fun y : ℝ => y / (1 - y)) (𝓝[>] 0) (𝓝 0) := by
    have : ContinuousAt (fun y : ℝ => y / (1 - y)) 0 := by
      apply ContinuousAt.div <;> first | fun_prop | norm_num
    simpa using this.tendsto.mono_left nhdsWithin_le_nhds
  refine squeeze_zero' (Eventually.of_forall fun _ => norm_nonneg _) ?_ h0
  filter_upwards [Ioo_mem_nhdsGT (show (0:ℝ) < 1 by norm_num)] with y hy
  exact log_cubic hy.1 hy.2

/-- The answer of the vacuum to a very weak pull, in units of `g²`. -/
theorem weak_pull {G a : ℝ} (A : ℝ) (ha : 0 < a) :
    Tendsto (fun g => energy G A a g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / (8 * π * G) - A / (2 * a ^ 2))) := by
  have hs : Tendsto (fun g : ℝ => g / a) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Continuous fun g : ℝ => g / a := by fun_prop
      simpa using (this.tendsto 0).mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with g hg; exact div_pos hg ha
  have h := (log_limit.comp hs).const_mul (-(A / a ^ 2))
  have h2 := h.const_add (1 / (8 * π * G))
  have e : 1 / (8 * π * G) + -(A / a ^ 2) * (1 / 2) = 1 / (8 * π * G) - A / (2 * a ^ 2) := by ring
  rw [e] at h2
  refine h2.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with g hg
  have hg' : g ≠ 0 := ne_of_gt hg
  simp only [Function.comp, energy]; field_simp; ring

/-- **K1 worked out.** No linear answer at zero pull fixes the scale: `a₀² = 4 π G A`. -/
theorem scale_fixed {G A a : ℝ} (hG : 0 < G) (ha : 0 < a) (h : Tendsto (fun g => energy G A a g / g ^ 2) (𝓝[>] 0) (𝓝 0)) :
    a ^ 2 = 4 * π * G * A := by
  have := tendsto_nhds_unique (weak_pull (G := G) A ha) h
  have hp := pi_pos; field_simp at this; linarith

/-- With that strength the field equation is form B: `g² / (a₀ + g)` is Newton's pull. -/
theorem field_law {G a g : ℝ} (hG : 0 < G) (ha : 0 < a) (hg : 0 ≤ g) :
    HasDerivAt (energy G (a ^ 2 / (4 * π * G)) a) (g ^ 2 / (a + g) / (4 * π * G)) g := by
  have hp := pi_pos; have h1 : 1 + g / a ≠ 0 := by positivity
  have hd : HasDerivAt (fun g : ℝ => g / a) (1 / a) g := (hasDerivAt_id g).div_const a
  have h := ((hasDerivAt_pow 2 g).div_const (8 * π * G)).sub ((hd.sub ((hd.const_add 1).log h1)).const_mul (a ^ 2 / (4 * π * G)))
  have h3 : a + g ≠ 0 := by positivity
  refine (h.congr_deriv ?_); field_simp; push_cast; ring

/-! ## 3. The horizon and the sheet's stiffness -/

/-- Temperature `ħ H / (2 π k)` times entropy `k c³ (4 π R²) / (4 G ħ)` of the horizon is the vacuum energy inside it. -/
theorem horizon_heat {G c ħ k ρ H : ℝ} (hG : 0 < G) (hh : 0 < ħ) (hk : 0 < k) (hH : 0 < H) (hF : H ^ 2 = 8 * π * G * ρ / 3) :
    ħ * H / (2 * π * k) * (k * c ^ 3 * (4 * π * (c / H) ^ 2) / (4 * G * ħ)) = ρ * c ^ 2 * (4 / 3 * π * (c / H) ^ 3) := by
  have hp := pi_pos; have e : ρ = 3 * H ^ 2 / (8 * π * G) := by rw [hF]; field_simp
  rw [e]; field_simp; ring

/-- Young's modulus of a two-dimensional sheet with bulk modulus `B` and shear modulus `μ`. -/
noncomputable def young (B μ : ℝ) : ℝ := 4 * B * μ / (B + μ)

/-- Young's modulus is at most `B + μ`, the stiffness that sets the speed of sound, and equal to it only for `B = μ`. -/
theorem young_le {B μ : ℝ} (hB : 0 < B) (hμ : 0 < μ) : young B μ ≤ B + μ ∧ (young B μ = B + μ ↔ B = μ) := by
  have h : 0 < B + μ := by positivity
  unfold young; constructor
  · rw [div_le_iff₀ h]; nlinarith [sq_nonneg (B - μ)]
  · rw [div_eq_iff h.ne']; constructor
    · intro e; have : (B - μ) ^ 2 = 0 := by linarith [e]
      have := pow_eq_zero_iff (two_ne_zero) |>.1 this; linarith
    · rintro rfl; ring

/-- A sheet kept at one temperature is no stiffer than one that keeps its heat. -/
theorem young_mono {B₁ B₂ μ : ℝ} (hB : 0 < B₁) (hμ : 0 < μ) (h : B₁ ≤ B₂) : young B₁ μ ≤ young B₂ μ := by
  have h2 : 0 < B₂ := hB.trans_le h
  unfold young; rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg (mul_nonneg hμ.le hμ.le) (sub_nonneg.2 h)]

/-- **At least `16 π` units of entropy per lattice step squared.** `s`: entropy per area. Sound no faster than light gives `B₂ + μ ≤ T s`; a sheet that is not melted has
`16 π k T ≤ Y b²`. The temperature drops out. -/
theorem entropy_per_step {k T s B₁ B₂ μ b : ℝ} (hT : 0 < T) (hB : 0 < B₁) (hμ : 0 < μ) (hiso : B₁ ≤ B₂) (hsound : B₂ + μ ≤ T * s)
    (hmelt : 16 * π * (k * T) ≤ young B₁ μ * b ^ 2) : 16 * π * k ≤ s * b ^ 2 := by
  have h1 : young B₁ μ ≤ T * s := (young_mono hB hμ hiso).trans ((young_le (hB.trans_le hiso) hμ).1.trans hsound)
  have h2 := hmelt.trans (mul_le_mul_of_nonneg_right h1 (sq_nonneg b))
  have h3 : T * (16 * π * k) ≤ T * (s * b ^ 2) := by linarith
  exact le_of_mul_le_mul_left h3 hT

/-! ## 4. The defect: a dislocation with step `b` in an isotropic sheet (Young's modulus `Y`, Poisson's ratio `ν`) -/

/-- Outward and sideways displacement round a dislocation. -/
noncomputable def ur (ν b r θ : ℝ) : ℝ := b / (4 * π) * (-((1 - ν) * sin θ * log r) + 2 * (sin θ + θ * cos θ))
noncomputable def ut (ν b r θ : ℝ) : ℝ := b / (4 * π) * ((1 - ν) * cos θ * (1 - log r) - 2 * (θ * sin θ))
/-- Strains in polar coordinates. -/
noncomputable def err (ν b r θ : ℝ) : ℝ := deriv (fun s => ur ν b s θ) r
noncomputable def ett (ν b r θ : ℝ) : ℝ := (deriv (fun t => ut ν b r t) θ + ur ν b r θ) / r
noncomputable def ert (ν b r θ : ℝ) : ℝ := (deriv (fun t => ur ν b r t) θ / r + deriv (fun s => ut ν b s θ) r - ut ν b r θ / r) / 2
/-- Stresses from Hooke's law in two dimensions. -/
noncomputable def srr (Y ν b r θ : ℝ) : ℝ := Y / (1 - ν ^ 2) * (err ν b r θ + ν * ett ν b r θ)
noncomputable def stt (Y ν b r θ : ℝ) : ℝ := Y / (1 - ν ^ 2) * (ett ν b r θ + ν * err ν b r θ)
noncomputable def srt (Y ν b r θ : ℝ) : ℝ := Y / (1 + ν) * ert ν b r θ

variable {Y ν b r θ : ℝ}

lemma d_ur_r (hr : r ≠ 0) : HasDerivAt (fun s => ur ν b s θ) (-(b / (4 * π) * ((1 - ν) * sin θ / r))) r := by
  have h := (((((hasDerivAt_log hr).const_mul ((1 - ν) * sin θ)).neg).add_const (2 * (sin θ + θ * cos θ))).const_mul (b / (4 * π)))
  exact h.congr_deriv (by field_simp)

lemma d_ut_r (hr : r ≠ 0) : HasDerivAt (fun s => ut ν b s θ) (-(b / (4 * π) * ((1 - ν) * cos θ / r))) r := by
  have h := ((((hasDerivAt_log hr).const_sub 1).const_mul ((1 - ν) * cos θ)).sub_const (2 * (θ * sin θ))).const_mul (b / (4 * π))
  exact h.congr_deriv (by field_simp)

lemma d_ur_t : HasDerivAt (fun t => ur ν b r t) (b / (4 * π) * (-((1 - ν) * cos θ * log r) + 2 * (cos θ + (1 * cos θ + θ * -sin θ)))) θ :=
  ((((((hasDerivAt_sin θ).const_mul (1 - ν)).mul_const (log r)).neg).add
    (((hasDerivAt_sin θ).add ((hasDerivAt_id θ).mul (hasDerivAt_cos θ))).const_mul 2)).const_mul (b / (4 * π)))

lemma d_ut_t : HasDerivAt (fun t => ut ν b r t) (b / (4 * π) * ((1 - ν) * -sin θ * (1 - log r) - 2 * (1 * sin θ + θ * cos θ))) θ :=
  ((((hasDerivAt_cos θ).const_mul (1 - ν)).mul_const (1 - log r)).sub
    (((hasDerivAt_id θ).mul (hasDerivAt_sin θ)).const_mul 2)).const_mul (b / (4 * π))

lemma err_eq (hr : r ≠ 0) : err ν b r θ = -(b / (4 * π) * ((1 - ν) * sin θ / r)) := (d_ur_r hr).deriv

lemma ett_eq : ett ν b r θ = -(b / (4 * π) * ((1 - ν) * sin θ / r)) := by unfold ett; rw [d_ut_t.deriv]; unfold ur; ring

lemma ert_eq (hr : r ≠ 0) : ert ν b r θ = b / (4 * π) * ((1 + ν) * cos θ / r) := by
  unfold ert; rw [d_ur_t.deriv, (d_ut_r hr).deriv]; unfold ut; ring

/-- The stress round the defect falls as `1 / r` and has size `Y b / (4 π r)`. -/
theorem defect_stress (hr : 0 < r) (h1 : -1 < ν) (h2 : ν < 1) :
    srr Y ν b r θ = -(Y * b / (4 * π) * (sin θ / r)) ∧ stt Y ν b r θ = -(Y * b / (4 * π) * (sin θ / r)) ∧ srt Y ν b r θ = Y * b / (4 * π) * (cos θ / r) := by
  have a1 : 1 + ν ≠ 0 := by linarith
  have a2 : 1 - ν ≠ 0 := by linarith
  have a3 : 1 - ν ^ 2 ≠ 0 := by have : 1 - ν ^ 2 = (1 - ν) * (1 + ν) := by ring
                                rw [this]; exact mul_ne_zero a2 a1
  have hp := pi_pos.ne'; have hr' := hr.ne'
  refine ⟨?_, ?_, ?_⟩
  · unfold srr; rw [err_eq hr', ett_eq]; field_simp; ring
  · unfold stt; rw [err_eq hr', ett_eq]; field_simp; ring
  · unfold srt; rw [ert_eq hr']; field_simp

/-- The forces balance everywhere outside the core. -/
theorem defect_balance (hr : 0 < r) (h1 : -1 < ν) (h2 : ν < 1) :
    deriv (fun s => srr Y ν b s θ) r + deriv (fun t => srt Y ν b r t) θ / r + (srr Y ν b r θ - stt Y ν b r θ) / r = 0
    ∧ deriv (fun s => srt Y ν b s θ) r + deriv (fun t => stt Y ν b r t) θ / r + 2 * srt Y ν b r θ / r = 0 := by
  have hr' := hr.ne'
  have near : ∀ᶠ s in 𝓝 r, 0 < s := lt_mem_nhds hr
  have e1 : (fun s => srr Y ν b s θ) =ᶠ[𝓝 r] fun s => -(Y * b / (4 * π) * (sin θ / s)) := by filter_upwards [near] with s hs; exact (defect_stress hs h1 h2).1
  have e2 : (fun s => srt Y ν b s θ) =ᶠ[𝓝 r] fun s => Y * b / (4 * π) * (cos θ / s) := by filter_upwards [near] with s hs; exact (defect_stress hs h1 h2).2.2
  have e3 : (fun t => srt Y ν b r t) = fun t => Y * b / (4 * π) * (cos t / r) := by funext t; exact (defect_stress hr h1 h2).2.2
  have e4 : (fun t => stt Y ν b r t) = fun t => -(Y * b / (4 * π) * (sin t / r)) := by funext t; exact (defect_stress hr h1 h2).2.1
  have i1 : ∀ q : ℝ, HasDerivAt (fun s : ℝ => q / s) (-(q / r ^ 2)) r := fun q => by
    have := (hasDerivAt_inv hr').const_mul q; simpa [div_eq_mul_inv] using this
  have d1 : deriv (fun s => srr Y ν b s θ) r = -(Y * b / (4 * π) * (-(sin θ / r ^ 2))) := by rw [e1.deriv_eq]; exact (((i1 _).const_mul _).neg).deriv
  have d2 : deriv (fun s => srt Y ν b s θ) r = Y * b / (4 * π) * (-(cos θ / r ^ 2)) := by rw [e2.deriv_eq]; exact ((i1 _).const_mul _).deriv
  have d3 : deriv (fun t => srt Y ν b r t) θ = Y * b / (4 * π) * (-sin θ / r) := by rw [e3]; exact (((hasDerivAt_cos θ).div_const r).const_mul _).deriv
  have d4 : deriv (fun t => stt Y ν b r t) θ = -(Y * b / (4 * π) * (cos θ / r)) := by rw [e4]; exact ((((hasDerivAt_sin θ).div_const r).const_mul _).neg).deriv
  obtain ⟨s1, s2, s3⟩ := defect_stress (Y := Y) (b := b) (θ := θ) hr h1 h2
  rw [d1, d2, d3, d4, s1, s2, s3]; constructor <;> (field_simp; ring)

/-- Going once round the defect, the sheet fails to close by exactly one step `b`. -/
theorem defect_gap (ν b r : ℝ) :
    (ur ν b r (2 * π) * cos (2 * π) - ut ν b r (2 * π) * sin (2 * π)) - (ur ν b r 0 * cos 0 - ut ν b r 0 * sin 0) = b
    ∧ (ur ν b r (2 * π) * sin (2 * π) + ut ν b r (2 * π) * cos (2 * π)) - (ur ν b r 0 * sin 0 + ut ν b r 0 * cos 0) = 0 := by
  have hp := pi_pos.ne'
  unfold ur ut; simp only [sin_two_pi, cos_two_pi, sin_zero, cos_zero]; constructor <;> (field_simp; ring)

/-- The elastic energy between radius `a` and `R` round one defect is `Y b² / (8 π)` for every e-fold of radius, whatever Poisson's ratio is. -/
theorem defect_energy {a R : ℝ} (ha : 0 < a) (hR : a ≤ R) (h1 : -1 < ν) (h2 : ν < 1) :
    ∫ r in a..R, (∫ θ in (0:ℝ)..(2 * π), (srr Y ν b r θ * err ν b r θ + stt Y ν b r θ * ett ν b r θ + 2 * srt Y ν b r θ * ert ν b r θ) / 2) * r
      = Y * b ^ 2 / (8 * π) * log (R / a) := by
  have hp := pi_pos.ne'
  have inner : ∀ r : ℝ, 0 < r → (∫ θ in (0:ℝ)..(2 * π), (srr Y ν b r θ * err ν b r θ + stt Y ν b r θ * ett ν b r θ + 2 * srt Y ν b r θ * ert ν b r θ) / 2) * r
      = Y * b ^ 2 / (8 * π) * r⁻¹ := by
    intro r hr
    have hr' := hr.ne'
    have e : ∀ θ : ℝ, (srr Y ν b r θ * err ν b r θ + stt Y ν b r θ * ett ν b r θ + 2 * srt Y ν b r θ * ert ν b r θ) / 2
        = Y * b ^ 2 / (16 * π ^ 2 * r ^ 2) * (1 - ν) * sin θ ^ 2 + Y * b ^ 2 / (16 * π ^ 2 * r ^ 2) * (1 + ν) * cos θ ^ 2 := by
      intro θ; obtain ⟨s1, s2, s3⟩ := defect_stress (Y := Y) (b := b) (θ := θ) hr h1 h2
      rw [s1, s2, s3, err_eq hr', ett_eq, ert_eq hr']; field_simp; ring
    simp only [e]
    rw [intervalIntegral.integral_add ((by fun_prop : Continuous _).intervalIntegrable _ _) ((by fun_prop : Continuous _).intervalIntegrable _ _),
      intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, integral_sin_sq, integral_cos_sq]
    simp only [sin_two_pi, cos_two_pi, sin_zero, cos_zero]; field_simp; ring
  rw [intervalIntegral.integral_congr (g := fun r => Y * b ^ 2 / (8 * π) * r⁻¹) (fun r hr => inner r (by
    rw [uIcc_of_le hR] at hr; exact ha.trans_le hr.1)), intervalIntegral.integral_const_mul, integral_inv_of_pos ha (ha.trans_le hR)]

/-! ## 5. When the sheet melts -/

/-- **The melting number.** Two opposite defects at distance `r` cost twice `Y b² / (8 π)` per e-fold. In the plane, their mean square distance is
`∫ r³ exp (-cost / k T) dr`. It is finite, so the pair stays bound, exactly when `16 π k T < Y b²`. That the sheet melts where this ends is the textbook step K4; it is not proved here. -/
theorem pair_bound {Y b τ : ℝ} (hτ : 0 < τ) :
    IntegrableOn (fun r : ℝ => r ^ 3 * exp (-(2 * (Y * b ^ 2 / (8 * π)) * log r / τ))) (Ioi 1) ↔ 16 * π * τ < Y * b ^ 2 := by
  have hp := pi_pos
  have e : EqOn (fun r : ℝ => r ^ 3 * exp (-(2 * (Y * b ^ 2 / (8 * π)) * log r / τ))) (fun r => r ^ (3 - Y * b ^ 2 / (4 * π * τ))) (Ioi 1) := by
    intro r hr
    have hr0 : (0:ℝ) < r := lt_trans one_pos hr
    simp only
    rw [sub_eq_add_neg, rpow_add hr0, rpow_def_of_pos hr0 (-(Y * b ^ 2 / (4 * π * τ))), show (3:ℝ) = ((3:ℕ):ℝ) by norm_num, rpow_natCast]
    congr 2; field_simp; ring
  rw [integrableOn_congr_fun e measurableSet_Ioi, integrableOn_Ioi_rpow_iff one_pos]
  have h4 : 0 < 4 * π * τ := by positivity
  constructor
  · intro h; have : 4 < Y * b ^ 2 / (4 * π * τ) := by linarith
    rw [lt_div_iff₀ h4] at this; linarith
  · intro h; have : 4 < Y * b ^ 2 / (4 * π * τ) := by rw [lt_div_iff₀ h4]; linarith
    linarith

/-! ## 6. No plane lattice with one site per cell packs its sites closer than the triangular one -/

/-- `(u₁, u₂)` and `(v₁, v₂)` span the lattice and the first is a shortest step. Then `(√3 / 2) b² ≤` area per site, here squared. -/
theorem lattice_shape {u₁ u₂ v₁ v₂ : ℝ} (hu : 0 < u₁ ^ 2 + u₂ ^ 2)
    (hmin : ∀ m n : ℤ, (m ≠ 0 ∨ n ≠ 0) → u₁ ^ 2 + u₂ ^ 2 ≤ (m * u₁ + n * v₁) ^ 2 + (m * u₂ + n * v₂) ^ 2) :
    3 * (u₁ ^ 2 + u₂ ^ 2) ^ 2 ≤ 4 * (u₁ * v₂ - u₂ * v₁) ^ 2 := by
  set B := u₁ ^ 2 + u₂ ^ 2 with hB
  set d := u₁ * v₁ + u₂ * v₂ with hd
  set n := round (d / B) with hn
  have h1 : |d / B - n| ≤ 1 / 2 := abs_sub_round _
  have h2 : (d - n * B) ^ 2 ≤ B ^ 2 / 4 := by
    have : d - n * B = (d / B - n) * B := by field_simp
    rw [this, mul_pow]
    have h3 : (d / B - n) ^ 2 ≤ (1 / 2) ^ 2 := sq_le_sq' (by linarith [(abs_le.1 h1).1]) (abs_le.1 h1).2
    nlinarith [sq_nonneg B]
  have h4 := hmin (-n) 1 (Or.inr one_ne_zero)
  push_cast at h4
  have h5 : B * ((-(n:ℝ) * u₁ + 1 * v₁) ^ 2 + (-(n:ℝ) * u₂ + 1 * v₂) ^ 2) = (u₁ * v₂ - u₂ * v₁) ^ 2 + (d - n * B) ^ 2 := by rw [hB, hd]; ring
  have h6 : B * B ≤ B * ((-(n:ℝ) * u₁ + 1 * v₁) ^ 2 + (-(n:ℝ) * u₂ + 1 * v₂) ^ 2) := mul_le_mul_of_nonneg_left h4 hu.le
  nlinarith

/-- The triangular lattice reaches it: steps `(1, 0)` and `(1/2, √3/2)`. -/
theorem triangular_shape : (∀ m n : ℤ, (m ≠ 0 ∨ n ≠ 0) → (1:ℝ) ^ 2 + 0 ^ 2 ≤ (m * 1 + n * (1 / 2)) ^ 2 + (m * 0 + n * (√3 / 2)) ^ 2)
    ∧ 3 * ((1:ℝ) ^ 2 + 0 ^ 2) ^ 2 = 4 * (1 * (√3 / 2) - 0 * (1 / 2)) ^ 2 := by
  have h3 : √3 ^ 2 = (3:ℝ) := Real.sq_sqrt (by norm_num)
  constructor
  · intro m n h
    have e : ((m:ℝ) * 1 + n * (1 / 2)) ^ 2 + (m * 0 + n * (√3 / 2)) ^ 2 = ((m ^ 2 + m * n + n ^ 2 : ℤ) : ℝ) := by
      push_cast; nlinarith [h3]
    have p : 1 ≤ m ^ 2 + m * n + n ^ 2 := by
      by_contra hc; rw [not_le] at hc
      have q : m ^ 2 + m * n + n ^ 2 ≤ 0 := by omega
      have hn0 : n = 0 := by
        by_contra hn; have : 0 < n ^ 2 := by positivity
        nlinarith [sq_nonneg (2 * m + n)]
      have hm0 : m = 0 := by
        by_contra hm; have : 0 < m ^ 2 := by positivity
        rw [hn0] at q; nlinarith
      rcases h with h | h <;> contradiction
    rw [e]; have : (1:ℝ) ≤ ((m ^ 2 + m * n + n ^ 2 : ℤ) : ℝ) := by exact_mod_cast p
    linarith
  · nlinarith [h3]

/-! ## 7. The ceiling -/

/-- `(1/2) (4/3)^(1/4)`, written as `√(1 / (2 √3))`. -/
noncomputable def top : ℝ := √(1 / (2 * √3))

/-- One horizon sheet in numbers: sites `N`, one in each cell of the lattice, thermal energy `τ = k T`, volume inside `V`, bulk modulus at fixed temperature `B₁` and at fixed heat `B₂`,
shear modulus `μ`, lattice step `b`, area per site `ac`, heat per area `q = T s`. -/
structure Sheet where
  (N τ V B₁ B₂ μ b ac q : ℝ)

/-- Everything is positive, `B₁ ≤ B₂`, the heat of the horizon is the vacuum energy inside (`horizon_heat`), and the lattice is a plane one (`lattice_shape`). -/
structure Sheet.Fits (w : Sheet) (c ρ : ℝ) : Prop where
  pos : 0 < w.N ∧ 0 < w.τ ∧ 0 < w.V ∧ 0 < w.B₁ ∧ 0 < w.μ ∧ 0 < w.b ∧ 0 < w.ac
  iso : w.B₁ ≤ w.B₂
  heat : w.q * (w.N * w.ac) = ρ * c ^ 2 * w.V
  lattice : √3 * w.b ^ 2 ≤ 2 * w.ac

/-- Sound in the sheet is not faster than light. -/
def Sheet.Sound (w : Sheet) : Prop := w.B₂ + w.μ ≤ w.q
/-- The sheet has not melted (`pair_bound`), the limit itself included. -/
def Sheet.Solid (w : Sheet) : Prop := 16 * π * w.τ ≤ young w.B₁ w.μ * w.b ^ 2
/-- The scale the sheet gives (`sheet_law`, `scale_fixed`): `a₀² = 4 π G × (N k T / V)`. -/
def Sheet.Scale (w : Sheet) (G a : ℝ) : Prop := a ^ 2 = 4 * π * G * (w.N * w.τ / w.V)

lemma sq_root {G ρ c : ℝ} (hG : 0 < G) (hρ : 0 < ρ) : (c * √(G * ρ)) ^ 2 = G * ρ * c ^ 2 := by
  rw [mul_pow, Real.sq_sqrt (by positivity)]; ring

lemma top_sq : top ^ 2 = 1 / (2 * √3) := Real.sq_sqrt (by positivity)

/-- **The ceiling.** Any sheet with one site per cell that carries sound no faster than light and has not melted gives `κ ≤ (1/2) (4/3)^(1/4) = 0.5373`. -/
theorem kappa_ceiling {w : Sheet} {G c ρ a : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (hw : w.Fits c ρ) (hs : w.Sound) (hm : w.Solid)
    (h : w.Scale G a) : a ≤ top * (c * √(G * ρ)) := by
  obtain ⟨hN, hτ, hV, hB, hμ, hb, hac⟩ := hw.pos
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  unfold Sheet.Sound at hs; unfold Sheet.Solid at hm; unfold Sheet.Scale at h
  have y1 : young w.B₁ w.μ ≤ w.q := (young_mono hB hμ hw.iso).trans ((young_le (hB.trans_le hw.iso) hμ).1.trans hs)
  have hq : 0 < w.q := by linarith [hB.trans_le hw.iso]
  have y2 : 16 * π * w.τ ≤ w.q * w.b ^ 2 := hm.trans (mul_le_mul_of_nonneg_right y1 (sq_nonneg _))
  have y3 : √3 * (16 * π * w.τ) ≤ w.q * (2 * w.ac) := by
    calc √3 * (16 * π * w.τ) ≤ √3 * (w.q * w.b ^ 2) := mul_le_mul_of_nonneg_left y2 h3.le
      _ = w.q * (√3 * w.b ^ 2) := by ring
      _ ≤ w.q * (2 * w.ac) := mul_le_mul_of_nonneg_left hw.lattice hq.le
  have y4 : √3 * (16 * π * w.τ) * w.N ≤ 2 * (ρ * c ^ 2 * w.V) := by
    have := mul_le_mul_of_nonneg_right y3 hN.le
    calc √3 * (16 * π * w.τ) * w.N ≤ w.q * (2 * w.ac) * w.N := this
      _ = 2 * (w.q * (w.N * w.ac)) := by ring
      _ = 2 * (ρ * c ^ 2 * w.V) := by rw [hw.heat]
  have y5 : a ^ 2 ≤ (top * (c * √(G * ρ))) ^ 2 := by
    rw [mul_pow, top_sq, sq_root hG hρ, h, div_mul_eq_mul_div, le_div_iff₀ (by positivity), one_mul]
    have e : 4 * π * G * (w.N * w.τ / w.V) * (2 * √3) = G * (√3 * (16 * π * w.τ) * w.N) / (2 * w.V) := by field_simp; ring
    rw [e, div_le_iff₀ (by positivity)]
    calc G * (√3 * (16 * π * w.τ) * w.N) ≤ G * (2 * (ρ * c ^ 2 * w.V)) := mul_le_mul_of_nonneg_left y4 hG.le
      _ = G * ρ * c ^ 2 * (2 * w.V) := by ring
  exact le_of_sq_le_sq y5 (by unfold top; positivity)

/-- At its melting point, with Young's modulus a share `f` of `T s` and `b² = g × area per site`, the sheet gives `κ² = f g / 4`. The two `4 π` cancel. -/
theorem kappa_exact {w : Sheet} {G c ρ a f g : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (ha : 0 ≤ a) (hw : w.Fits c ρ) (h : w.Scale G a)
    (hf : young w.B₁ w.μ = f * w.q) (hg : w.b ^ 2 = g * w.ac) (hm : 16 * π * w.τ = young w.B₁ w.μ * w.b ^ 2) (hfg : 0 ≤ f * g) :
    a = √(f * g / 4) * (c * √(G * ρ)) := by
  obtain ⟨hN, hτ, hV, hB, hμ, hb, hac⟩ := hw.pos
  have hp := pi_pos; unfold Sheet.Scale at h
  have t : w.τ = f * w.q * (g * w.ac) / (16 * π) := by rw [eq_div_iff (by positivity), ← hf, ← hg, ← hm]; ring
  have e : a ^ 2 = (√(f * g / 4) * (c * √(G * ρ))) ^ 2 := by
    rw [mul_pow, Real.sq_sqrt (by positivity), sq_root hG hρ, h, t]
    have : w.N * (f * w.q * (g * w.ac) / (16 * π)) = f * g / (16 * π) * (w.q * (w.N * w.ac)) := by ring
    rw [this, hw.heat]; field_simp; ring
  exact (pow_left_inj₀ ha (by positivity) two_ne_zero).1 e

/-- **One half.** A sheet as stiff as relativity allows (`B = μ`, sound at `c`), at its melting point, one site per `b²`: `a₀ = (1/2) c √(G ρ)`.
The triangular lattice has less area per site than that. A square lattice fits, if its stiffness is tuned to be the same in every direction. -/
theorem kappa_half {w : Sheet} {G c ρ a : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (ha : 0 ≤ a) (hw : w.Fits c ρ) (h : w.Scale G a)
    (hB : w.B₁ = w.μ) (hs : w.B₁ + w.μ = w.q) (hg : w.b ^ 2 = w.ac) (hm : 16 * π * w.τ = young w.B₁ w.μ * w.b ^ 2) :
    a = 1 / 2 * (c * √(G * ρ)) := by
  have y : young w.B₁ w.μ = 1 * w.q := by rw [one_mul, ← hs]; exact ((young_le hw.pos.2.2.2.1 hw.pos.2.2.2.2.1).2).2 hB
  rw [kappa_exact hG hc hρ ha hw h y (by rw [hg, one_mul]) hm (by norm_num)]
  congr 1; rw [show (1:ℝ) * 1 / 4 = (1 / 2) ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)

/-- The same sheet with the triangular lattice sits exactly at the ceiling. -/
theorem kappa_triangular {w : Sheet} {G c ρ a : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (ha : 0 ≤ a) (hw : w.Fits c ρ) (h : w.Scale G a)
    (hB : w.B₁ = w.μ) (hs : w.B₁ + w.μ = w.q) (hg : √3 * w.b ^ 2 = 2 * w.ac) (hm : 16 * π * w.τ = young w.B₁ w.μ * w.b ^ 2) :
    a = top * (c * √(G * ρ)) := by
  have h3 : √3 ≠ 0 := by positivity
  have y : young w.B₁ w.μ = 1 * w.q := by rw [one_mul, ← hs]; exact ((young_le hw.pos.2.2.2.1 hw.pos.2.2.2.2.1).2).2 hB
  have g' : w.b ^ 2 = 2 / √3 * w.ac := by field_simp; linarith
  rw [kappa_exact hG hc hρ ha hw h y g' hm (by positivity)]; unfold top; congr 2; field_simp; norm_num

/-- Triangular lattice with nearest-neighbour springs (`B = 2 μ`), sound at `c`, at its melting point: `κ = √(4 / (9 √3)) = 0.5066`. -/
theorem kappa_springs {w : Sheet} {G c ρ a : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (ha : 0 ≤ a) (hw : w.Fits c ρ) (h : w.Scale G a)
    (hB : w.B₁ = 2 * w.μ) (hs : w.B₁ + w.μ = w.q) (hg : √3 * w.b ^ 2 = 2 * w.ac) (hm : 16 * π * w.τ = young w.B₁ w.μ * w.b ^ 2) :
    a = √(4 / (9 * √3)) * (c * √(G * ρ)) := by
  have h3 : √3 ≠ 0 := by positivity
  have hμ : w.μ ≠ 0 := hw.pos.2.2.2.2.1.ne'
  have y : young w.B₁ w.μ = 8 / 9 * w.q := by rw [← hs, hB]; unfold young; field_simp; ring
  have g' : w.b ^ 2 = 2 / √3 * w.ac := by field_simp; linarith
  rw [kappa_exact hG hc hρ ha hw h y g' hm (by positivity)]; congr 2; field_simp; norm_num

lemma sqrt3_bounds : 1.73205 < √3 ∧ √3 < 1.73206 := by
  constructor
  · exact Real.lt_sqrt_of_sq_lt (by norm_num)
  · rw [Real.sqrt_lt' (by norm_num)]; norm_num

/-- The numbers. -/
theorem kappa_values : (0.5372 < top ∧ top < 0.5373) ∧ (0.5065 < √(4 / (9 * √3)) ∧ √(4 / (9 * √3)) < 0.5066) := by
  obtain ⟨l, u⟩ := sqrt3_bounds
  have h3 : 0 < √3 := by positivity
  refine ⟨⟨Real.lt_sqrt_of_sq_lt ?_, ?_⟩, ⟨Real.lt_sqrt_of_sq_lt ?_, ?_⟩⟩
  · rw [lt_div_iff₀ (by positivity)]; nlinarith
  · unfold top; rw [Real.sqrt_lt' (by norm_num), div_lt_iff₀ (by positivity)]; nlinarith
  · rw [lt_div_iff₀ (by positivity)]; nlinarith
  · rw [Real.sqrt_lt' (by norm_num), div_lt_iff₀ (by positivity)]; nlinarith

/-! ## 8. What the premises do not give -/

lemma mk_scale {κ G c ρ : ℝ} (hG : 0 < G) (hρ : 0 < ρ) : (κ * (c * √(G * ρ))) ^ 2 = 4 * π * G * (1 * (κ ^ 2 * ρ * c ^ 2 / (4 * π)) / 1) := by
  have hp := pi_pos; rw [mul_pow, sq_root hG hρ]; field_simp

lemma step_ok : √3 * √(2 / √3) ^ 2 ≤ 2 * 1 := by
  have h3 : √3 ≠ 0 := by positivity
  rw [Real.sq_sqrt (by positivity)]; apply le_of_eq; field_simp

/-- **Only a ceiling.** Every smaller positive `κ` is allowed by some sheet that obeys all the premises. -/
theorem every_smaller_value {κ G c ρ : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (h0 : 0 < κ) (h1 : κ ≤ top) :
    ∃ w : Sheet, w.Fits c ρ ∧ w.Sound ∧ w.Solid ∧ w.Scale G (κ * (c * √(G * ρ))) := by
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  refine ⟨⟨1, κ ^ 2 * ρ * c ^ 2 / (4 * π), 1, ρ * c ^ 2 / 2, ρ * c ^ 2 / 2, ρ * c ^ 2 / 2, √(2 / √3), 1, ρ * c ^ 2⟩,
    ⟨⟨by positivity, by positivity, by positivity, by positivity, by positivity, by positivity, by positivity⟩, le_refl _, by simp, step_ok⟩, ?_, ?_, ?_⟩
  · unfold Sheet.Sound; simp only; linarith
  · unfold Sheet.Solid young; simp only
    rw [Real.sq_sqrt (by positivity)]
    have k2 : κ ^ 2 ≤ 1 / (2 * √3) := by rw [← top_sq]; exact pow_le_pow_left₀ h0.le h1 2
    have e1 : 16 * π * (κ ^ 2 * ρ * c ^ 2 / (4 * π)) = 4 * (ρ * c ^ 2) * κ ^ 2 := by field_simp; ring
    have e2 : 4 * (ρ * c ^ 2 / 2) * (ρ * c ^ 2 / 2) / (ρ * c ^ 2 / 2 + ρ * c ^ 2 / 2) * (2 / √3) = 4 * (ρ * c ^ 2) * (1 / (2 * √3)) := by field_simp; norm_num
    rw [e1, e2]; exact mul_le_mul_of_nonneg_left k2 (by positivity)
  · exact mk_scale hG hρ

/-- Without the limit on the speed of sound there is no ceiling. -/
theorem no_ceiling_without_sound {κ G c ρ : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (h0 : 0 < κ) :
    ∃ w : Sheet, w.Fits c ρ ∧ w.Solid ∧ w.Scale G (κ * (c * √(G * ρ))) := by
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  refine ⟨⟨1, κ ^ 2 * ρ * c ^ 2 / (4 * π), 1, √3 * κ ^ 2 * ρ * c ^ 2, √3 * κ ^ 2 * ρ * c ^ 2, √3 * κ ^ 2 * ρ * c ^ 2, √(2 / √3), 1, ρ * c ^ 2⟩,
    ⟨⟨by positivity, by positivity, by positivity, by positivity, by positivity, by positivity, by positivity⟩, le_refl _, by simp, step_ok⟩, ?_, ?_⟩
  · unfold Sheet.Solid young; simp only
    rw [Real.sq_sqrt (by positivity)]; apply le_of_eq; field_simp; norm_num
  · exact mk_scale hG hρ

/-- Without the melting limit there is no ceiling. -/
theorem no_ceiling_without_melting {κ G c ρ : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (h0 : 0 < κ) :
    ∃ w : Sheet, w.Fits c ρ ∧ w.Sound ∧ w.Scale G (κ * (c * √(G * ρ))) := by
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  refine ⟨⟨1, κ ^ 2 * ρ * c ^ 2 / (4 * π), 1, ρ * c ^ 2 / 2, ρ * c ^ 2 / 2, ρ * c ^ 2 / 2, √(2 / √3), 1, ρ * c ^ 2⟩,
    ⟨⟨by positivity, by positivity, by positivity, by positivity, by positivity, by positivity, by positivity⟩, le_refl _, by simp, step_ok⟩, ?_, ?_⟩
  · unfold Sheet.Sound; simp only; linarith
  · exact mk_scale hG hρ

/-- **The ceiling is for one site per cell.** `w` counts cells here: `w.N` cells, step `b` between cells. With `p` sites in every cell there are `p` times more motions, and the
ceiling rises by `√p`. -/
theorem sites_per_cell {w : Sheet} {G c ρ a p : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (hp : 0 < p) (hw : w.Fits c ρ) (hs : w.Sound) (hm : w.Solid)
    (h : a ^ 2 = 4 * π * G * (p * w.N * w.τ / w.V)) : a ≤ √p * top * (c * √(G * ρ)) := by
  have hr : 0 < √p := Real.sqrt_pos.2 hp
  have key := kappa_ceiling (a := a / √p) hG hc hρ hw hs hm (by unfold Sheet.Scale; rw [div_pow, Real.sq_sqrt hp.le, h]; field_simp)
  rw [div_le_iff₀ hr] at key; linarith

/-! ## 9. The whole chain in one statement -/

/-- The part shared by both versions: `N` sites cover the horizon, `a₀² = 4 π G N k T / V`, and the law's extra energy is `-(N k T / V) (x - log (1 + x))`. -/
lemma chain_core {N : ℕ} {G c ħ k ρ H T a₀ B₁ B₂ μ u₁ u₂ v₁ v₂ : ℝ} {extra : ℝ → ℝ}
    (hG : 0 < G) (hc : 0 < c) (hh : 0 < ħ) (hk : 0 < k) (hH : 0 < H) (ha : 0 < a₀) (hN : 0 < N)
    (hF : H ^ 2 = 8 * π * G * ρ / 3) (hT : T = ħ * H / (2 * π * k))
    (ex : ∀ g, 0 ≤ g → g ^ 2 / (8 * π * G) + extra g = energy G (N * (k * T) / (4 / 3 * π * (c / H) ^ 3)) a₀ g)
    (sc : a₀ ^ 2 = 4 * π * G * (N * (k * T) / (4 / 3 * π * (c / H) ^ 3)))
    (cover : N * |u₁ * v₂ - u₂ * v₁| = 4 * π * (c / H) ^ 2) (hu : 0 < u₁ ^ 2 + u₂ ^ 2)
    (short : ∀ m n : ℤ, (m ≠ 0 ∨ n ≠ 0) → u₁ ^ 2 + u₂ ^ 2 ≤ (m * u₁ + n * v₁) ^ 2 + (m * u₂ + n * v₂) ^ 2)
    (hB : 0 < B₁) (hμ : 0 < μ) (iso : B₁ ≤ B₂) (sound : B₂ + μ ≤ T * (k * c ^ 3 / (4 * G * ħ)))
    (solid : IntegrableOn (fun r : ℝ => r ^ 3 * exp (-(2 * (young B₁ μ * √(u₁ ^ 2 + u₂ ^ 2) ^ 2 / (8 * π)) * log r / (k * T)))) (Ioi 1)) :
    a₀ ≤ top * (c * √(G * ρ)) ∧
      ∀ g, 0 < g → HasDerivAt (fun g => g ^ 2 / (8 * π * G) + extra g) (g ^ 2 / (a₀ + g) / (4 * π * G)) g := by
  have hp := pi_pos
  have hT0 : 0 < T := by rw [hT]; positivity
  have hτ : 0 < k * T := by positivity
  have hN' : (0:ℝ) < N := by exact_mod_cast hN
  have hρ : 0 < ρ := by
    have : ρ = 3 * H ^ 2 / (8 * π * G) := by rw [hF]; field_simp
    rw [this]; positivity
  set V := 4 / 3 * π * (c / H) ^ 3 with hV
  have hV0 : 0 < V := by rw [hV]; positivity
  have sh := lattice_shape hu short
  have hac : 0 < |u₁ * v₂ - u₂ * v₁| := by
    rw [abs_pos]; intro h0; rw [h0] at sh; nlinarith [pow_pos hu 2]
  have hb2 : √(u₁ ^ 2 + u₂ ^ 2) ^ 2 = u₁ ^ 2 + u₂ ^ 2 := Real.sq_sqrt hu.le
  constructor
  · let w : Sheet := ⟨N, k * T, V, B₁, B₂, μ, √(u₁ ^ 2 + u₂ ^ 2), |u₁ * v₂ - u₂ * v₁|, T * (k * c ^ 3 / (4 * G * ħ))⟩
    refine kappa_ceiling (w := w) hG hc hρ ⟨⟨hN', hτ, hV0, hB, hμ, Real.sqrt_pos.2 hu, hac⟩, iso, ?_, ?_⟩ sound ((pair_bound hτ).1 solid).le sc
    · change T * (k * c ^ 3 / (4 * G * ħ)) * (N * |u₁ * v₂ - u₂ * v₁|) = ρ * c ^ 2 * V
      rw [cover, hT, hV, ← horizon_heat hG hh hk hH hF]; field_simp
    · change √3 * √(u₁ ^ 2 + u₂ ^ 2) ^ 2 ≤ 2 * |u₁ * v₂ - u₂ * v₁|
      rw [hb2]; refine le_of_sq_le_sq ?_ (by positivity)
      rw [mul_pow, mul_pow, sq_abs, Real.sq_sqrt (by norm_num)]; linarith
  · intro g hg
    have e : (fun g => g ^ 2 / (8 * π * G) + extra g) =ᶠ[𝓝 g] energy G (a₀ ^ 2 / (4 * π * G)) a₀ := by
      filter_upwards [lt_mem_nhds hg] with x hx
      rw [ex x hx.le, sc]; congr 1; field_simp
    exact (field_law hG ha hg.le).congr_of_eventuallyEq e

/-- From the two postulates and the four known inputs to the ceiling **and** form B's field equation.
* P1, P2 (`law`): the law's extra energy per volume at pull `g` is what stiffening the sheet by `1 + g / a₀` does to its free energy beyond first order, spread evenly over
  the volume inside the horizon. `U` is any harmonic elastic energy of `N` sites. Nothing here links `U` to the stiffnesses `B₁`, `B₂`, `μ`: that both belong to one sheet is a further premise.
* K1 (`weak`): no linear answer at zero pull.
* K2: horizon temperature `ħ H / (2 π k)`, entropy per area `k c³ / (4 G ħ)`; the `N` sites cover the horizon (`cover`).
* K3 (`sound`): sound in the sheet is not faster than light.
* K4 (`solid`): defect pairs stay bound. `(u₁, u₂)` is a shortest step of the lattice. -/
theorem full_chain {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [MeasurableSpace E] [BorelSpace E] [FiniteDimensional ℝ E]
    (m : Measure E) [m.IsAddHaarMeasure] {U : E → ℝ} {N : ℕ} {G c ħ k ρ H T a₀ B₁ B₂ μ u₁ u₂ v₁ v₂ : ℝ} {extra : ℝ → ℝ}
    (hG : 0 < G) (hc : 0 < c) (hh : 0 < ħ) (hk : 0 < k) (hH : 0 < H) (ha : 0 < a₀) (hN : 0 < N)
    (hF : H ^ 2 = 8 * π * G * ρ / 3) (hT : T = ħ * H / (2 * π * k))
    (hU : ∀ (r : ℝ) (u : E), U (r • u) = r ^ 2 * U u) (hdim : finrank ℝ E = 2 * N) (hZ : 0 < weights m U (k * T))
    (law : ∀ g, 0 ≤ g → extra g = (freeEnergy m (fun u => (1 + g / a₀) * U u) (k * T) - freeEnergy m U (k * T)
      - g / a₀ * deriv (fun t => freeEnergy m (fun u => (1 + t) * U u) (k * T)) 0) / (4 / 3 * π * (c / H) ^ 3))
    (weak : Tendsto (fun g => (g ^ 2 / (8 * π * G) + extra g) / g ^ 2) (𝓝[>] 0) (𝓝 0))
    (cover : N * |u₁ * v₂ - u₂ * v₁| = 4 * π * (c / H) ^ 2) (hu : 0 < u₁ ^ 2 + u₂ ^ 2)
    (short : ∀ m n : ℤ, (m ≠ 0 ∨ n ≠ 0) → u₁ ^ 2 + u₂ ^ 2 ≤ (m * u₁ + n * v₁) ^ 2 + (m * u₂ + n * v₂) ^ 2)
    (hB : 0 < B₁) (hμ : 0 < μ) (iso : B₁ ≤ B₂) (sound : B₂ + μ ≤ T * (k * c ^ 3 / (4 * G * ħ)))
    (solid : IntegrableOn (fun r : ℝ => r ^ 3 * exp (-(2 * (young B₁ μ * √(u₁ ^ 2 + u₂ ^ 2) ^ 2 / (8 * π)) * log r / (k * T)))) (Ioi 1)) :
    a₀ ≤ top * (c * √(G * ρ)) ∧
      ∀ g, 0 < g → HasDerivAt (fun g => g ^ 2 / (8 * π * G) + extra g) (g ^ 2 / (a₀ + g) / (4 * π * G)) g := by
  have hp := pi_pos
  have hT0 : 0 < T := by rw [hT]; positivity
  have ex : ∀ g, 0 ≤ g → g ^ 2 / (8 * π * G) + extra g = energy G (N * (k * T) / (4 / 3 * π * (c / H) ^ 3)) a₀ g := by
    intro g hg; rw [law g hg, sheet_law m hU hdim hZ (by positivity)]; unfold energy; ring
  refine chain_core hG hc hh hk hH ha hN hF hT ex (scale_fixed hG ha (weak.congr' ?_)) cover hu short hB hμ iso sound solid
  filter_upwards [self_mem_nhdsWithin] with g hg; rw [ex g (le_of_lt hg)]

/-! ## 10. A pull breaks the sheet's own rule

`kappa_ceiling` uses the limit on sound for the sheet at rest. But P1 says that a pull stiffens the sheet by `1 + x`, and stiffer means faster sound. -/

/-- If sound stays below light while a pull `x = g / a₀` acts, the ceiling drops by `√(1 + x)`. -/
theorem ceiling_under_pull {w : Sheet} {G c ρ a x : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (hx : 0 ≤ x) (hw : w.Fits c ρ)
    (hs : (1 + x) * (w.B₂ + w.μ) ≤ w.q) (hm : w.Solid) (h : w.Scale G a) : a ≤ top / √(1 + x) * (c * √(G * ρ)) := by
  obtain ⟨hN, hτ, hV, hB, hμ, hb, hac⟩ := hw.pos
  have hx1 : 0 < 1 + x := by linarith
  have hr : 0 < √(1 + x) := Real.sqrt_pos.2 hx1
  have key := kappa_ceiling (w := { w with q := w.q / (1 + x), V := w.V / (1 + x) }) (a := √(1 + x) * a) hG hc hρ
    ⟨⟨hN, hτ, by positivity, hB, hμ, hb, hac⟩, hw.iso, by have := hw.heat; simp only; rw [div_mul_eq_mul_div, this, mul_div_assoc], hw.lattice⟩
    (by unfold Sheet.Sound; simp only; rw [le_div_iff₀ hx1]; linarith) hm
    (by unfold Sheet.Scale at h ⊢; simp only; rw [mul_pow, Real.sq_sqrt hx1.le, h]; field_simp)
  rw [div_mul_eq_mul_div, le_div_iff₀ hr]; linarith

/-- At `κ = 1/2` the rule survives only pulls below `0.155 a₀`. -/
theorem half_stops {w : Sheet} {G c ρ x : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (hx : 0 ≤ x) (hw : w.Fits c ρ)
    (hs : (1 + x) * (w.B₂ + w.μ) ≤ w.q) (hm : w.Solid) (h : w.Scale G (1 / 2 * (c * √(G * ρ)))) : x ≤ 2 / √3 - 1 := by
  have hq : 0 < c * √(G * ρ) := by positivity
  have h1 := le_of_mul_le_mul_right (ceiling_under_pull hG hc hρ hx hw hs hm h) hq
  have hx1 : 0 < 1 + x := by linarith
  have h2 : (1 / 2 : ℝ) ^ 2 ≤ (top / √(1 + x)) ^ 2 := pow_le_pow_left₀ (by norm_num) h1 2
  rw [div_pow top (√(1 + x)) 2, top_sq, Real.sq_sqrt hx1.le, le_div_iff₀ hx1] at h2
  have e : 1 / (2 * √3) = 2 / √3 / 4 := by field_simp; norm_num
  rw [e] at h2; linarith

/-- No sheet keeps the rule for every pull. -/
theorem no_sheet_for_every_pull {w : Sheet} {c ρ : ℝ} (hw : w.Fits c ρ) : ¬ ∀ x, 0 ≤ x → (1 + x) * (w.B₂ + w.μ) ≤ w.q := by
  obtain ⟨-, -, -, hB, hμ, -, -⟩ := hw.pos
  intro h
  have hS : 0 < w.B₂ + w.μ := by linarith [hw.iso]
  have h0 := h 0 le_rfl
  have h1 := h (w.q / (w.B₂ + w.μ)) (div_nonneg (by linarith) hS.le)
  have e : (1 + w.q / (w.B₂ + w.μ)) * (w.B₂ + w.μ) = w.B₂ + w.μ + w.q := by field_simp
  rw [e] at h1; linarith

/-! ## 11. A repair, found after the criteria were frozen: loose grains held at the edge

The sheet's own springs no longer feel the pull. Each site carries one loose grain that rests on it, and a pull presses the grain down. -/

/-- Free energy of `N` grains in heat `τ`. `M` is a grain's mass times its height, `w` the pull that presses it down.
The weight `M ^ (s - 1)` has no scale of its own; `s = 1` is one height per grain. -/
noncomputable def grainEnergy (N s τ w : ℝ) : ℝ := -(N * τ * log (∫ M in Ioi (0:ℝ), M ^ (s - 1) * exp (-(w / τ * M))))

lemma grain_sum {s τ w : ℝ} (hs : 0 < s) (hτ : 0 < τ) (hw : 0 < w) : ∫ M in Ioi (0:ℝ), M ^ (s - 1) * exp (-(w / τ * M)) = (1 / (w / τ)) ^ s * Gamma s :=
  Real.integral_rpow_mul_exp_neg_mul_Ioi hs (by positivity)

lemma grainEnergy_eq {N s τ w : ℝ} (hs : 0 < s) (hτ : 0 < τ) (hw : 0 < w) : grainEnergy N s τ w = N * s * τ * (log w - log τ) - N * τ * log (Gamma s) := by
  have hg := Gamma_pos_of_pos hs
  unfold grainEnergy
  rw [grain_sum hs hτ hw, log_mul (by positivity) hg.ne', log_rpow (by positivity), one_div, log_inv, log_div hw.ne' hτ.ne']; ring

/-- Pressing the grains down gives the same law as `sheet_law`, and leaves the sheet's springs alone. -/
theorem grains_law {N s τ a g : ℝ} (hs : 0 < s) (hτ : 0 < τ) (ha : 0 < a) (hg : 0 ≤ g) :
    grainEnergy N s τ (a + g) - grainEnergy N s τ a - g * deriv (fun t => grainEnergy N s τ (a + t)) 0 = -(N * s * τ * (g / a - log (1 + g / a))) := by
  have h1 : HasDerivAt (fun t : ℝ => N * s * τ * (log (a + t) - log τ) - N * τ * log (Gamma s)) (N * s * τ * (1 / (a + 0))) 0 :=
    ((((((hasDerivAt_id (0:ℝ)).const_add a).log (by simpa using ha.ne')).sub_const _).const_mul (N * s * τ))).sub_const _
  have h2 : (fun t => grainEnergy N s τ (a + t)) =ᶠ[𝓝 0] fun t => N * s * τ * (log (a + t) - log τ) - N * τ * log (Gamma s) := by
    filter_upwards [lt_mem_nhds (show -a < 0 by linarith)] with t ht
    exact grainEnergy_eq hs hτ (by linarith)
  rw [(h1.congr_of_eventuallyEq h2).deriv, grainEnergy_eq hs hτ (by linarith), grainEnergy_eq hs hτ ha]
  have e : 1 + g / a = (a + g) / a := by field_simp
  rw [e, log_div (by linarith) ha.ne', add_zero]; ring

/-- Mean mass times height of a grain: `s τ / w`. Twice the pull, half the height. -/
theorem grain_height {s τ w : ℝ} (hs : 0 < s) (hτ : 0 < τ) (hw : 0 < w) :
    (∫ M in Ioi (0:ℝ), M ^ (s + 1 - 1) * exp (-(w / τ * M))) / (∫ M in Ioi (0:ℝ), M ^ (s - 1) * exp (-(w / τ * M))) = s * τ / w := by
  have hg := Gamma_pos_of_pos hs
  rw [grain_sum hs hτ hw, grain_sum (by linarith) hτ hw, Gamma_add_one hs.ne', rpow_add (by positivity), rpow_one]
  have : (1 / (w / τ)) ^ s ≠ 0 := (rpow_pos_of_pos (by positivity) s).ne'
  field_simp

/-- Balance of pulls on the grains, in flat layers. `w`: net pull that presses them down. `B`: pull that holds them when no matter is near. `gN`: Newton's pull of matter.
The grains' own mass, raised to its mean height, pulls the other way by `4 π G` times mass times height per volume. `n`: grains per volume, `q = s τ`. -/
def Held (G n q B gN w : ℝ) : Prop := w = B + gN - 4 * π * G * (n * (q / w))

/-- The weakest pull that can hold the grains. -/
theorem least_hold {G n q : ℝ} (hG : 0 < G) (hn : 0 < n) (hq : 0 < q) :
    IsLeast {B | ∃ w, 0 < w ∧ Held G n q B 0 w} (2 * √(4 * π * G * (n * q))) := by
  have hp := pi_pos
  set C := 4 * π * G * (n * q) with hC
  have hC0 : 0 < C := by positivity
  have s2 : √C ^ 2 = C := Real.sq_sqrt hC0.le
  have s0 : 0 < √C := Real.sqrt_pos.2 hC0
  constructor
  · refine ⟨√C, s0, ?_⟩; unfold Held
    have : 4 * π * G * (n * (q / √C)) = C / √C := by rw [hC]; ring
    rw [this]; have : C / √C = √C := by rw [div_eq_iff s0.ne', ← s2]; simp [sq]
    rw [this]; ring
  · rintro B ⟨w, hw, h⟩; unfold Held at h
    have e : 4 * π * G * (n * (q / w)) = C / w := by rw [hC]; ring
    rw [e] at h
    have : B * w = w ^ 2 + C := by field_simp at h; linarith
    have h3 : 0 ≤ (w - √C) ^ 2 := sq_nonneg _
    have h4 : 2 * √C * w ≤ B * w := by nlinarith
    exact le_of_mul_le_mul_right h4 hw

/-- **At the edge `a₀` is exactly half the holding pull, and the law is exactly form B.** The edge: `B` is the weakest pull that can hold the grains. -/
theorem edge_half {G n q B : ℝ} (hG : 0 < G) (hn : 0 < n) (hq : 0 < q) (h : IsLeast {B | ∃ w, 0 < w ∧ Held G n q B 0 w} B) :
    (B / 2) ^ 2 = 4 * π * G * (n * q) ∧ (∀ w, 0 < w → (Held G n q B 0 w ↔ w = B / 2)) ∧
      ∀ g gN, 0 ≤ g → (Held G n q B gN (B / 2 + g) ↔ g ^ 2 / (B / 2 + g) = gN) := by
  have hp := pi_pos
  have hC0 : 0 < 4 * π * G * (n * q) := by positivity
  have e := h.unique (least_hold hG hn hq)
  have s2 := Real.sq_sqrt hC0.le
  have s0 := Real.sqrt_pos.2 hC0
  have hb : B / 2 = √(4 * π * G * (n * q)) := by rw [e]; ring
  have hsq : (B / 2) ^ 2 = 4 * π * G * (n * q) := by rw [hb, s2]
  have hB : 0 < B / 2 := by rw [hb]; exact s0
  have r : ∀ w, 4 * π * G * (n * (q / w)) = (B / 2) ^ 2 / w := fun w => by rw [hsq]; ring
  refine ⟨hsq, fun w hw => ?_, fun g gN hg => ?_⟩
  · unfold Held; rw [r]; constructor
    · intro h1; have h2 : (w - B / 2) ^ 2 = 0 := by field_simp at h1; nlinarith
      have := pow_eq_zero_iff two_ne_zero |>.1 h2; linarith
    · intro h1; subst h1; field_simp; ring
  · have hw : 0 < B / 2 + g := by linarith
    unfold Held; rw [r, div_eq_iff hw.ne']; constructor
    · intro h1; have h2 := congrArg (· * (B / 2 + g)) h1; simp only [sub_mul, div_mul_cancel₀ _ hw.ne'] at h2; nlinarith
    · intro h1; rw [eq_sub_iff_add_eq, ← eq_sub_iff_add_eq', div_eq_iff hw.ne']; nlinarith

/-- **The same ceiling with loose grains, one per site.** `sound` is a premise about springs that no pull touches. The grains' own heat, which a pull lowers, is left out of it.
K1 is replaced by the edge: `2 a₀` is the weakest pull that can hold the grains. -/
theorem grain_chain {N : ℕ} {G c ħ k ρ H T a₀ B₁ B₂ μ u₁ u₂ v₁ v₂ : ℝ} {extra : ℝ → ℝ}
    (hG : 0 < G) (hc : 0 < c) (hh : 0 < ħ) (hk : 0 < k) (hH : 0 < H) (ha : 0 < a₀) (hN : 0 < N)
    (hF : H ^ 2 = 8 * π * G * ρ / 3) (hT : T = ħ * H / (2 * π * k))
    (law : ∀ g, 0 ≤ g → extra g = (grainEnergy N 1 (k * T) (a₀ + g) - grainEnergy N 1 (k * T) a₀
      - g * deriv (fun t => grainEnergy N 1 (k * T) (a₀ + t)) 0) / (4 / 3 * π * (c / H) ^ 3))
    (edge : IsLeast {B | ∃ w, 0 < w ∧ Held G (N / (4 / 3 * π * (c / H) ^ 3)) (k * T) B 0 w} (2 * a₀))
    (cover : N * |u₁ * v₂ - u₂ * v₁| = 4 * π * (c / H) ^ 2) (hu : 0 < u₁ ^ 2 + u₂ ^ 2)
    (short : ∀ m n : ℤ, (m ≠ 0 ∨ n ≠ 0) → u₁ ^ 2 + u₂ ^ 2 ≤ (m * u₁ + n * v₁) ^ 2 + (m * u₂ + n * v₂) ^ 2)
    (hB : 0 < B₁) (hμ : 0 < μ) (iso : B₁ ≤ B₂) (sound : B₂ + μ ≤ T * (k * c ^ 3 / (4 * G * ħ)))
    (solid : IntegrableOn (fun r : ℝ => r ^ 3 * exp (-(2 * (young B₁ μ * √(u₁ ^ 2 + u₂ ^ 2) ^ 2 / (8 * π)) * log r / (k * T)))) (Ioi 1)) :
    a₀ ≤ top * (c * √(G * ρ)) ∧
      ∀ g, 0 < g → HasDerivAt (fun g => g ^ 2 / (8 * π * G) + extra g) (g ^ 2 / (a₀ + g) / (4 * π * G)) g := by
  have hp := pi_pos
  have hT0 : 0 < T := by rw [hT]; positivity
  have hτ : 0 < k * T := by positivity
  have hN' : (0:ℝ) < N := by exact_mod_cast hN
  refine chain_core hG hc hh hk hH ha hN hF hT (fun g hg => ?_) ?_ cover hu short hB hμ iso sound solid
  · rw [law g hg, grains_law one_pos hτ ha hg]; unfold energy; ring
  · have e := (edge_half hG (by positivity) hτ edge).1
    rw [mul_div_cancel_left₀ _ (two_ne_zero)] at e; rw [e]; ring

/-! ## 12. Why vacuum matter is too slow -/

/-- **Too slow.** Form B's extra pull at pull `g` is `g - g² / (a + g)`. If it comes from mass that the pull shifts in flat layers, the mass times shift per volume must change by that over `4 π G`.
From rest, mass of density `r` shifts by at most `g t² / 2`. Both enter through the premise `move`; then the time needed is at least `√(2 a / ((a + g) 4 π G r))`.
This does not cover a large infall from all sides, which is several times faster. -/
theorem too_slow {G a g r t : ℝ} (hG : 0 < G) (ha : 0 < a) (hg : 0 < g) (hr : 0 < r)
    (move : (g - g ^ 2 / (a + g)) / (4 * π * G) ≤ r * (g * t ^ 2 / 2)) : 2 * a / ((a + g) * (4 * π * G * r)) ≤ t ^ 2 := by
  have hp := pi_pos; have hag : 0 < a + g := by linarith
  have e : (g - g ^ 2 / (a + g)) / (4 * π * G) = g * (2 * a / ((a + g) * (4 * π * G * r))) * (r / 2) := by field_simp; ring
  rw [e] at move
  have h1 : g * (2 * a / ((a + g) * (4 * π * G * r))) * (r / 2) ≤ g * t ^ 2 * (r / 2) := by linarith
  exact le_of_mul_le_mul_left (le_of_mul_le_mul_right h1 (by positivity)) hg

/-! ## Every wrong twin is false -/

set_option linter.unusedVariables false

/-! ### Examples: a real sheet, and sheets in numbers. They also show that the premises can all hold at once. -/

/-- One site: two sideways motions. -/
abbrev Disc := EuclideanSpace ℝ (Fin 2)

lemma disc_hom (r : ℝ) (u : Disc) : ‖r • u‖ ^ 2 = r ^ 2 * ‖u‖ ^ 2 := by rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs]

lemma disc_dim : finrank ℝ Disc = 2 * 1 := by simp

lemma disc_pos {τ : ℝ} (hτ : 0 < τ) : 0 < weights (volume : Measure Disc) (fun u => ‖u‖ ^ 2) τ := by
  have h := GaussianFourier.integral_rexp_neg_mul_sq_norm (V := Disc) (b := 1 / τ) (by positivity)
  have e : (fun u : Disc => exp (-(‖u‖ ^ 2 / τ))) = fun u => exp (-(1 / τ) * ‖u‖ ^ 2) := by funext u; congr 1; ring
  unfold weights; rw [e, h]; positivity

/-- The law's extra energy for the one-site sheet. -/
noncomputable def discExtra (a T g : ℝ) : ℝ := (freeEnergy volume (fun u : Disc => (1 + g / a) * ‖u‖ ^ 2) (1 * T) - freeEnergy volume (fun u : Disc => ‖u‖ ^ 2) (1 * T)
      - g / a * deriv (fun t => freeEnergy volume (fun u : Disc => (1 + t) * ‖u‖ ^ 2) (1 * T)) 0) / (4 / 3 * π * (1 / 1) ^ 3)

lemma discExtra_eq {a T g : ℝ} (ha : 0 < a) (hT : 0 < 1 * T) (hg : 0 ≤ g) :
    discExtra a T g = -(1 * T / (4 / 3 * π) * (g / a - log (1 + g / a))) := by
  have s := sheet_law (volume : Measure Disc) (U := fun u => ‖u‖ ^ 2) (N := 1) (x := g / a) disc_hom disc_dim (disc_pos hT) (by positivity)
  unfold discExtra; rw [s]; push_cast; ring

/-- One set of numbers that meets every premise of both chains. -/
lemma chain_example : ∃ L a T : ℝ, 0 < L ∧ 0 < a ∧ 0 < 1 * T ∧ T = 1 / 100 * 1 / (2 * π * 1) ∧ a ^ 2 = 3 / (200 * π) ∧
    ((1:ℕ):ℝ) * |L * (L * √3 / 2) - 0 * (L / 2)| = 4 * π * (1 / 1) ^ 2 ∧
    (∀ p q : ℤ, (p ≠ 0 ∨ q ≠ 0) → L ^ 2 + 0 ^ 2 ≤ (p * L + q * (L / 2)) ^ 2 + (p * 0 + q * (L * √3 / 2)) ^ 2) ∧
    1 / (16 * π) + 1 / (16 * π) ≤ T * (1 * 1 ^ 3 / (4 * 1 * (1 / 100))) ∧
    IntegrableOn (fun r : ℝ => r ^ 3 * exp (-(2 * (young (1 / (16 * π)) (1 / (16 * π)) * √(L ^ 2 + 0 ^ 2) ^ 2 / (8 * π)) * log r / (1 * T)))) (Ioi 1) := by
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  have h33 : √3 ^ 2 = (3:ℝ) := Real.sq_sqrt (by norm_num)
  obtain ⟨L, L0, L2⟩ : ∃ L : ℝ, 0 < L ∧ L ^ 2 = 8 * π / √3 := ⟨√(8 * π / √3), Real.sqrt_pos.2 (by positivity), Real.sq_sqrt (by positivity)⟩
  obtain ⟨a, a0, a2⟩ : ∃ a : ℝ, 0 < a ∧ a ^ 2 = 3 / (200 * π) := ⟨√(3 / (200 * π)), Real.sqrt_pos.2 (by positivity), Real.sq_sqrt (by positivity)⟩
  obtain ⟨T, hT⟩ : ∃ T : ℝ, T = 1 / 100 * 1 / (2 * π * 1) := ⟨_, rfl⟩
  have T0 : 0 < 1 * T := by rw [hT]; positivity
  have b2 : √(L ^ 2 + 0 ^ 2) ^ 2 = 8 * π / √3 := by rw [Real.sq_sqrt (by positivity), ← L2]; ring
  have cover : ((1:ℕ):ℝ) * |L * (L * √3 / 2) - 0 * (L / 2)| = 4 * π * (1 / 1) ^ 2 := by
    have e : L * (L * √3 / 2) - 0 * (L / 2) = 4 * π := by
      have : L * (L * √3 / 2) - 0 * (L / 2) = L ^ 2 * √3 / 2 := by ring
      rw [this, L2]; field_simp; norm_num
    rw [e, abs_of_pos (by positivity)]; norm_num
  have short : ∀ p q : ℤ, (p ≠ 0 ∨ q ≠ 0) → L ^ 2 + 0 ^ 2 ≤ (p * L + q * (L / 2)) ^ 2 + (p * 0 + q * (L * √3 / 2)) ^ 2 := by
    intro p q hpq
    have t := triangular_shape.1 p q hpq
    have e : ((p:ℝ) * L + q * (L / 2)) ^ 2 + (p * 0 + q * (L * √3 / 2)) ^ 2 = L ^ 2 * ((p * 1 + q * (1 / 2)) ^ 2 + (p * 0 + q * (√3 / 2)) ^ 2) := by ring
    rw [e]; nlinarith [sq_nonneg L]
  have sound : 1 / (16 * π) + 1 / (16 * π) ≤ T * (1 * 1 ^ 3 / (4 * 1 * (1 / 100))) := by rw [hT]; apply le_of_eq; field_simp; norm_num
  have solid : IntegrableOn (fun r : ℝ => r ^ 3 * exp (-(2 * (young (1 / (16 * π)) (1 / (16 * π)) * √(L ^ 2 + 0 ^ 2) ^ 2 / (8 * π)) * log r / (1 * T)))) (Ioi 1) := by
    refine (pair_bound T0).2 ?_
    rw [b2]; unfold young
    have e1 : 16 * π * (1 * T) = 0.08 := by rw [hT]; field_simp; norm_num
    have e2 : 4 * (1 / (16 * π)) * (1 / (16 * π)) / (1 / (16 * π) + 1 / (16 * π)) * (8 * π / √3) = 1 / √3 := by field_simp; norm_num
    rw [e1, e2, lt_div_iff₀ h3]; nlinarith
  exact ⟨L, a, T, L0, a0, T0, hT, a2, cover, short, sound, solid⟩

/-- Triangular lattice, `B = μ`, `ρ c² = 1`. -/
noncomputable def wp (τ B : ℝ) : Sheet := ⟨1, τ, 1, B, B, B, √(2 / √3), 1, 1⟩

lemma wp_ok {τ B : ℝ} (hτ : 0 < τ) (hB : 0 < B) : (wp τ B).Fits 1 1 := by
  have h3 : 0 < √3 := by positivity
  exact ⟨⟨by norm_num [wp], hτ, by norm_num [wp], hB, hB, by simp only [wp]; positivity, by norm_num [wp]⟩, le_refl _, by norm_num [wp], step_ok⟩

lemma wh_pulled : (wp (1 / (16 * π)) (10 / 23)).Fits 1 1 ∧ (wp (1 / (16 * π)) (10 / 23)).Solid ∧ (wp (1 / (16 * π)) (10 / 23)).Scale 1 (1 / 2 * (1 * √(1 * 1))) := by
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  refine ⟨wp_ok (by positivity) (by norm_num), ?_, ?_⟩
  · unfold Sheet.Solid; simp only [wp]; rw [Real.sq_sqrt (by positivity)]; unfold young
    have e1 : 16 * π * (1 / (16 * π)) = 1 := by field_simp
    rw [e1]; norm_num; rw [← mul_div_assoc, le_div_iff₀ h3]; linarith [sqrt3_bounds.2]
  · unfold Sheet.Scale; rw [mul_one, sqrt_one]; simp only [wp]; field_simp; norm_num

/-- One site per `b²`, `B = μ`, at the melting point. -/
noncomputable def wh : Sheet := ⟨1, 1 / (8 * π), 1, 1, 1, 1, 1, 1, 2⟩

lemma wh_ok : wh.Fits 1 2 ∧ wh.Scale 1 (√(1 / 2)) ∧ young wh.B₁ wh.μ = 1 * wh.q := by
  have hp := pi_pos; have := sqrt3_bounds
  refine ⟨⟨⟨by norm_num [wh], by simp only [wh]; positivity, by norm_num [wh], by norm_num [wh], by norm_num [wh], by norm_num [wh], by norm_num [wh]⟩, le_refl _, by norm_num [wh],
    by simp only [wh]; linarith⟩, ?_, by norm_num [wh, young]⟩
  unfold Sheet.Scale; rw [Real.sq_sqrt (by norm_num)]; simp only [wh]; field_simp; norm_num

/-- Triangular lattice with `B = B`, `μ = 1`, sound at `c`, at the melting point. -/
noncomputable def wt (B : ℝ) : Sheet := ⟨1, young B 1 / (16 * π), 1, B, B, 1, 1, √3 / 2, B + 1⟩

lemma wt_ok (B : ℝ) (hB : 0 < B) : (wt B).Fits 1 ((B + 1) * (√3 / 2)) ∧ (wt B).Scale 1 (√(young B 1 / 4)) := by
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  have y : 0 < young B 1 := by unfold young; positivity
  refine ⟨⟨⟨by norm_num [wt], by simp only [wt]; positivity, by norm_num [wt], hB, by norm_num [wt], by norm_num [wt], by simp only [wt]; positivity⟩, le_refl _, by simp only [wt]; ring,
    by simp only [wt]; linarith⟩, ?_⟩
  unfold Sheet.Scale; rw [Real.sq_sqrt (by positivity)]; simp only [wt]; field_simp; norm_num

theorem stiffen_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [MeasurableSpace E] [BorelSpace E] [FiniteDimensional ℝ E] (m : Measure E) [m.IsAddHaarMeasure] {U : E → ℝ} {τ s : ℝ} {N : ℕ} (hU : ∀ (r : ℝ) (u : E), U (r • u) = r ^ 2 * U u) (hN : finrank ℝ E = 2 * N) (hs : 0 < s),
    weights m (fun u => s * U u) τ = (s ^ (2 * N))⁻¹ * weights m U τ) := by
  intro h
  have h1 := h (volume : Measure Disc) (U := fun u => ‖u‖ ^ 2) (τ := 1) (s := 2) (N := 1) disc_hom disc_dim (by norm_num)
  rw [stiffen (volume : Measure Disc) (U := fun u => ‖u‖ ^ 2) disc_hom disc_dim (by norm_num)] at h1
  have := disc_pos one_pos; norm_num at h1; linarith

theorem sheet_law_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [MeasurableSpace E] [BorelSpace E] [FiniteDimensional ℝ E] (m : Measure E) [m.IsAddHaarMeasure] {U : E → ℝ} {τ x : ℝ} {N : ℕ} (hU : ∀ (r : ℝ) (u : E), U (r • u) = r ^ 2 * U u) (hN : finrank ℝ E = 2 * N)
    (hZ : 0 < weights m U τ) (hx : 0 ≤ x),
    freeEnergy m (fun u => (1 + x) * U u) τ - freeEnergy m U τ - x * deriv (fun t => freeEnergy m (fun u => (1 + t) * U u) τ) 0
      = -(2 * (N * τ * (x - log (1 + x))))) := by
  intro h
  have h1 := h (volume : Measure Disc) (U := fun u => ‖u‖ ^ 2) (τ := 1) (x := 1) (N := 1) disc_hom disc_dim (disc_pos one_pos) (by norm_num)
  rw [sheet_law (volume : Measure Disc) (U := fun u => ‖u‖ ^ 2) disc_hom disc_dim (disc_pos one_pos) (by norm_num)] at h1
  have := Real.log_two_lt_d9; norm_num at h1; linarith

theorem weak_pull_false : ¬ (∀ {G a : ℝ} (A : ℝ) (ha : 0 < a),
    Tendsto (fun g => energy G A a g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / (8 * π * G) - A / a ^ 2))) := by
  intro h
  have h1 := tendsto_nhds_unique (h (G := 1) (a := 1) 1 one_pos) (weak_pull (G := 1) (a := 1) 1 one_pos)
  norm_num at h1

theorem scale_fixed_false : ¬ (∀ {G A a : ℝ} (hG : 0 < G) (ha : 0 < a) (h : Tendsto (fun g => energy G A a g / g ^ 2) (𝓝[>] 0) (𝓝 0)),
    a ^ 2 = 8 * π * G * A) := by
  intro h
  have hp := pi_pos
  have e : (1:ℝ) / (8 * π * 1) - 1 / (4 * π) / (2 * 1 ^ 2) = 0 := by field_simp; norm_num
  have h1 := h (G := 1) (A := 1 / (4 * π)) (a := 1) one_pos one_pos (e ▸ weak_pull (G := 1) (1 / (4 * π)) one_pos)
  field_simp at h1; norm_num at h1

theorem field_law_false : ¬ (∀ {G a g : ℝ} (hG : 0 < G) (ha : 0 < a) (hg : 0 ≤ g),
    HasDerivAt (energy G (a ^ 2 / (4 * π * G)) a) (g ^ 2 / (a + 2 * g) / (4 * π * G)) g) := by
  intro h
  have hp := pi_pos
  have h1 := (h (G := 1) (a := 1) (g := 1) one_pos one_pos zero_le_one).unique (field_law (G := 1) (a := 1) (g := 1) one_pos one_pos zero_le_one)
  field_simp at h1; norm_num at h1

theorem horizon_heat_false : ¬ (∀ {G c ħ k ρ H : ℝ} (hG : 0 < G) (hh : 0 < ħ) (hk : 0 < k) (hH : 0 < H) (hF : H ^ 2 = 8 * π * G * ρ / 3),
    ħ * H / (2 * π * k) * (k * c ^ 3 * (4 * π * (c / H) ^ 2) / (4 * G * ħ)) = ρ * c ^ 2 * (2 * π ^ 2 * (c / H) ^ 3)) := by
  intro h
  have hp := pi_pos; have hp3 := pi_gt_three
  have f : (1:ℝ) ^ 2 = 8 * π * 1 * (3 / (8 * π)) / 3 := by field_simp
  have h1 := h (G := 1) (c := 1) (ħ := 1) (k := 1) (ρ := 3 / (8 * π)) (H := 1) one_pos one_pos one_pos one_pos f
  rw [horizon_heat (G := 1) (c := 1) (ħ := 1) (k := 1) (ρ := 3 / (8 * π)) (H := 1) one_pos one_pos one_pos one_pos f] at h1
  field_simp at h1; nlinarith

theorem young_le_false : ¬ (∀ {B μ : ℝ} (hB : 0 < B) (hμ : 0 < μ),
    young B μ ≤ (B + μ) / 2 ∧ (young B μ = B + μ ↔ B = μ)) := by
  intro h
  have := (h (B := 1) (μ := 1) one_pos one_pos).1; unfold young at this; norm_num at this

theorem young_mono_false : ¬ (∀ {B₁ B₂ μ : ℝ} (hB : 0 < B₁) (hμ : 0 < μ) (h : B₁ ≤ B₂),
    young B₂ μ ≤ young B₁ μ) := by
  intro h
  have := h (B₁ := 1) (B₂ := 2) (μ := 1) one_pos one_pos (by norm_num); unfold young at this; norm_num at this

theorem entropy_per_step_false : ¬ (∀ {k T s B₁ B₂ μ b : ℝ} (hT : 0 < T) (hB : 0 < B₁) (hμ : 0 < μ) (hiso : B₁ ≤ B₂) (hsound : B₂ + μ ≤ T * s)
    (hmelt : 16 * π * (k * T) ≤ young B₁ μ * b ^ 2),
    32 * π * k ≤ s * b ^ 2) := by
  intro h
  have hp := pi_pos
  have hb : √(8 * π) ^ 2 = 8 * π := Real.sq_sqrt (by positivity)
  have := h (k := 1) (T := 1) (s := 2) (B₁ := 1) (B₂ := 1) (μ := 1) (b := √(8 * π)) one_pos one_pos one_pos (le_refl _) (by norm_num)
    (by rw [hb]; unfold young; norm_num; linarith)
  rw [hb] at this; linarith

theorem defect_stress_false : ¬ (∀ {Y ν b r θ : ℝ} (hr : 0 < r) (h1 : -1 < ν) (h2 : ν < 1),
    srr Y ν b r θ = -(Y * b / (4 * π) * (sin θ / r)) ∧ stt Y ν b r θ = -(Y * b / (4 * π) * (sin θ / r)) ∧ srt Y ν b r θ = Y * b / (2 * π) * (cos θ / r)) := by
  intro h
  have hp := pi_pos
  have h1 := (h (Y := 1) (ν := 0) (b := 1) (r := 1) (θ := 0) one_pos (by norm_num) (by norm_num)).2.2
  rw [(defect_stress (Y := 1) (ν := 0) (b := 1) (r := 1) (θ := 0) one_pos (by norm_num) (by norm_num)).2.2, cos_zero] at h1
  field_simp at h1; norm_num at h1

theorem defect_balance_false : ¬ (∀ {Y ν b r θ : ℝ} (hr : 0 < r) (h1 : -1 < ν) (h2 : ν < 1),
    deriv (fun s => srr Y ν b s θ) r + deriv (fun t => srt Y ν b r t) θ / r + (srr Y ν b r θ - stt Y ν b r θ) / r = 0
    ∧ deriv (fun s => srt Y ν b s θ) r + deriv (fun t => stt Y ν b r t) θ / r + srt Y ν b r θ / r = 0) := by
  intro h
  have hp := pi_pos
  have h1 := (h (Y := 1) (ν := 0) (b := 1) (r := 1) (θ := 0) one_pos (by norm_num) (by norm_num)).2
  have h2 := (defect_balance (Y := 1) (ν := 0) (b := 1) (r := 1) (θ := 0) one_pos (by norm_num) (by norm_num)).2
  have h3 := (defect_stress (Y := 1) (ν := 0) (b := 1) (r := 1) (θ := 0) one_pos (by norm_num) (by norm_num)).2.2
  rw [cos_zero] at h3
  have h4 : 0 < srt 1 0 1 1 0 := by rw [h3]; positivity
  simp only [div_one] at h1 h2; linarith

theorem defect_gap_false : ¬ (∀ (ν b r : ℝ),
    (ur ν b r (2 * π) * cos (2 * π) - ut ν b r (2 * π) * sin (2 * π)) - (ur ν b r 0 * cos 0 - ut ν b r 0 * sin 0) = 2 * b
    ∧ (ur ν b r (2 * π) * sin (2 * π) + ut ν b r (2 * π) * cos (2 * π)) - (ur ν b r 0 * sin 0 + ut ν b r 0 * cos 0) = 0) := by
  intro h
  have h1 := (h 0 1 1).1; rw [(defect_gap 0 1 1).1] at h1; norm_num at h1

theorem defect_energy_false : ¬ (∀ {Y ν b : ℝ} {a R : ℝ} (ha : 0 < a) (hR : a ≤ R) (h1 : -1 < ν) (h2 : ν < 1),
    ∫ r in a..R, (∫ θ in (0:ℝ)..(2 * π), (srr Y ν b r θ * err ν b r θ + stt Y ν b r θ * ett ν b r θ + 2 * srt Y ν b r θ * ert ν b r θ) / 2) * r
      = Y * b ^ 2 / (4 * π) * log (R / a)) := by
  intro h
  have hp := pi_pos
  have e : (1:ℝ) ≤ exp 1 := by have := add_one_le_exp (1:ℝ); linarith
  have h1 := h (Y := 1) (ν := 0) (b := 1) (a := 1) (R := exp 1) one_pos e (by norm_num) (by norm_num)
  rw [defect_energy (Y := 1) (ν := 0) (b := 1) one_pos e (by norm_num) (by norm_num), div_one, log_exp] at h1
  field_simp at h1; norm_num at h1

theorem pair_bound_false : ¬ (∀ {Y b τ : ℝ} (hτ : 0 < τ),
    IntegrableOn (fun r : ℝ => r ^ 3 * exp (-(2 * (Y * b ^ 2 / (8 * π)) * log r / τ))) (Ioi 1) ↔ 8 * π * τ < Y * b ^ 2) := by
  intro h
  have hp := pi_pos
  have h1 := (h (Y := 12 * π) (b := 1) (τ := 1) one_pos).2 (by linarith)
  have h2 := (pair_bound (Y := 12 * π) (b := 1) (τ := 1) one_pos).1 h1
  linarith

theorem lattice_shape_false : ¬ (∀ {u₁ u₂ v₁ v₂ : ℝ} (hu : 0 < u₁ ^ 2 + u₂ ^ 2)
    (hmin : ∀ m n : ℤ, (m ≠ 0 ∨ n ≠ 0) → u₁ ^ 2 + u₂ ^ 2 ≤ (m * u₁ + n * v₁) ^ 2 + (m * u₂ + n * v₂) ^ 2),
    4 * (u₁ ^ 2 + u₂ ^ 2) ^ 2 ≤ 4 * (u₁ * v₂ - u₂ * v₁) ^ 2) := by
  intro h
  have h1 := h (u₁ := 1) (u₂ := 0) (v₁ := 1 / 2) (v₂ := √3 / 2) (by norm_num) triangular_shape.1
  have := triangular_shape.2; linarith

theorem triangular_shape_false : ¬ ((∀ m n : ℤ, (m ≠ 0 ∨ n ≠ 0) → (1:ℝ) ^ 2 + 0 ^ 2 ≤ (m * 1 + n * (1 / 2)) ^ 2 + (m * 0 + n * (√3 / 2)) ^ 2)
    ∧ 4 * ((1:ℝ) ^ 2 + 0 ^ 2) ^ 2 = 4 * (1 * (√3 / 2) - 0 * (1 / 2)) ^ 2) := by
  intro h
  have h1 := h.2; have := triangular_shape.2; linarith

theorem kappa_ceiling_false : ¬ (∀ {w : Sheet} {G c ρ a : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (hw : w.Fits c ρ) (hs : w.Sound) (hm : w.Solid)
    (h : w.Scale G a),
    a ≤ 1 / 2 * (c * √(G * ρ))) := by
  intro h
  obtain ⟨w, f, s, m, k⟩ := every_smaller_value (κ := top) (G := 1) (c := 1) (ρ := 1) one_pos one_pos one_pos (by linarith [kappa_values.1.1]) (le_refl _)
  have h1 := h (w := w) (G := 1) (c := 1) (ρ := 1) one_pos one_pos one_pos f s m k
  rw [mul_one, sqrt_one, mul_one, mul_one, mul_one] at h1; linarith [kappa_values.1.1]

theorem kappa_exact_false : ¬ (∀ {w : Sheet} {G c ρ a f g : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (ha : 0 ≤ a) (hw : w.Fits c ρ) (h : w.Scale G a)
    (hf : young w.B₁ w.μ = f * w.q) (hg : w.b ^ 2 = g * w.ac) (hm : 16 * π * w.τ = young w.B₁ w.μ * w.b ^ 2) (hfg : 0 ≤ f * g),
    a = √(f * g / 2) * (c * √(G * ρ))) := by
  intro h
  obtain ⟨f, s, y⟩ := wh_ok
  have hq : (0:ℝ) < 1 * √(1 * 2) := by positivity
  have a1 := h (f := 1) (g := 1) one_pos one_pos two_pos (Real.sqrt_nonneg _) f s y (by simp [wh]) (by simp only [wh]; field_simp; norm_num [young]) (by norm_num)
  have a2 := kappa_exact (f := 1) (g := 1) one_pos one_pos two_pos (Real.sqrt_nonneg _) f s y (by simp [wh]) (by simp only [wh]; field_simp; norm_num [young]) (by norm_num)
  have a3 := mul_right_cancel₀ hq.ne' (a1.symm.trans a2)
  have a4 := (Real.sqrt_inj (by norm_num) (by norm_num)).1 a3; norm_num at a4

theorem kappa_half_false : ¬ (∀ {w : Sheet} {G c ρ a : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (ha : 0 ≤ a) (hw : w.Fits c ρ) (h : w.Scale G a)
    (hB : w.B₁ = w.μ) (hs : w.B₁ + w.μ = w.q) (hg : w.b ^ 2 = w.ac) (hm : 16 * π * w.τ = young w.B₁ w.μ * w.b ^ 2),
    a = 1 / 3 * (c * √(G * ρ))) := by
  intro h
  obtain ⟨f, s, y⟩ := wh_ok
  have hq : (0:ℝ) < 1 * √(1 * 2) := by positivity
  have a1 := h one_pos one_pos two_pos (Real.sqrt_nonneg _) f s rfl (by norm_num [wh]) (by simp [wh]) (by simp only [wh]; field_simp; norm_num [young])
  have a2 := kappa_half one_pos one_pos two_pos (Real.sqrt_nonneg _) f s rfl (by norm_num [wh]) (by simp [wh]) (by simp only [wh]; field_simp; norm_num [young])
  have a3 := mul_right_cancel₀ hq.ne' (a1.symm.trans a2); norm_num at a3

theorem kappa_triangular_false : ¬ (∀ {w : Sheet} {G c ρ a : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (ha : 0 ≤ a) (hw : w.Fits c ρ) (h : w.Scale G a)
    (hB : w.B₁ = w.μ) (hs : w.B₁ + w.μ = w.q) (hg : √3 * w.b ^ 2 = 2 * w.ac) (hm : 16 * π * w.τ = young w.B₁ w.μ * w.b ^ 2),
    a = 1 / 2 * (c * √(G * ρ))) := by
  intro h
  have h3 : 0 < √3 := by positivity
  obtain ⟨f, s⟩ := wt_ok 1 one_pos
  have hq : (0:ℝ) < 1 * √(1 * ((1 + 1) * (√3 / 2))) := by positivity
  have a1 := h one_pos one_pos (by positivity) (Real.sqrt_nonneg _) f s rfl rfl (by simp only [wt]; ring) (by simp only [wt]; field_simp)
  have a2 := kappa_triangular one_pos one_pos (by positivity) (Real.sqrt_nonneg _) f s rfl rfl (by simp only [wt]; ring) (by simp only [wt]; field_simp)
  have a3 := mul_right_cancel₀ hq.ne' (a1.symm.trans a2); linarith [kappa_values.1.1]

theorem kappa_springs_false : ¬ (∀ {w : Sheet} {G c ρ a : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (ha : 0 ≤ a) (hw : w.Fits c ρ) (h : w.Scale G a)
    (hB : w.B₁ = 2 * w.μ) (hs : w.B₁ + w.μ = w.q) (hg : √3 * w.b ^ 2 = 2 * w.ac) (hm : 16 * π * w.τ = young w.B₁ w.μ * w.b ^ 2),
    a = 1 / 2 * (c * √(G * ρ))) := by
  intro h
  have h3 : 0 < √3 := by positivity
  obtain ⟨f, s⟩ := wt_ok 2 two_pos
  have hq : (0:ℝ) < 1 * √(1 * ((2 + 1) * (√3 / 2))) := by positivity
  have a1 := h one_pos one_pos (by positivity) (Real.sqrt_nonneg _) f s (by norm_num [wt]) rfl (by simp only [wt]; ring) (by simp only [wt]; field_simp)
  have a2 := kappa_springs one_pos one_pos (by positivity) (Real.sqrt_nonneg _) f s (by norm_num [wt]) rfl (by simp only [wt]; ring) (by simp only [wt]; field_simp)
  have a3 := mul_right_cancel₀ hq.ne' (a1.symm.trans a2); linarith [kappa_values.2.1]

theorem kappa_values_false : ¬ ((0.5373 < top ∧ top < 0.5373) ∧ (0.5065 < √(4 / (9 * √3)) ∧ √(4 / (9 * √3)) < 0.5066)) := by
  intro h
  linarith [h.1.1, kappa_values.1.2]

theorem every_smaller_value_false : ¬ (∀ {κ G c ρ : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (h0 : 0 < κ) (h1 : κ ≤ 1),
    ∃ w : Sheet, w.Fits c ρ ∧ w.Sound ∧ w.Solid ∧ w.Scale G (κ * (c * √(G * ρ)))) := by
  intro h
  obtain ⟨w, f, s, m, k⟩ := h (κ := 1) (G := 1) (c := 1) (ρ := 1) one_pos one_pos one_pos one_pos (le_refl _)
  have h1 := kappa_ceiling one_pos one_pos one_pos f s m k
  rw [mul_one, sqrt_one, mul_one, mul_one, mul_one] at h1; linarith [kappa_values.1.2]

theorem no_ceiling_without_sound_false : ¬ (∀ {κ G c ρ : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (h0 : 0 < κ),
    ∃ w : Sheet, w.Fits c ρ ∧ w.Sound ∧ w.Solid ∧ w.Scale G (κ * (c * √(G * ρ)))) := by
  intro h
  obtain ⟨w, f, s, m, k⟩ := h (κ := 1) (G := 1) (c := 1) (ρ := 1) one_pos one_pos one_pos one_pos
  have h1 := kappa_ceiling one_pos one_pos one_pos f s m k
  rw [mul_one, sqrt_one, mul_one, mul_one, mul_one] at h1; linarith [kappa_values.1.2]

theorem no_ceiling_without_melting_false : ¬ (∀ {κ G c ρ : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (h0 : 0 < κ),
    ∃ w : Sheet, w.Fits c ρ ∧ w.Solid ∧ w.Sound ∧ w.Scale G (κ * (c * √(G * ρ)))) := by
  intro h
  obtain ⟨w, f, m, s, k⟩ := h (κ := 1) (G := 1) (c := 1) (ρ := 1) one_pos one_pos one_pos one_pos
  have h1 := kappa_ceiling one_pos one_pos one_pos f s m k
  rw [mul_one, sqrt_one, mul_one, mul_one, mul_one] at h1; linarith [kappa_values.1.2]

theorem sites_per_cell_false : ¬ (∀ {w : Sheet} {G c ρ a p : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (hp : 0 < p) (hw : w.Fits c ρ) (hs : w.Sound) (hm : w.Solid)
    (h : a ^ 2 = 4 * π * G * (p * w.N * w.τ / w.V)),
    a ≤ top * (c * √(G * ρ))) := by
  intro h
  obtain ⟨w, f, s, m, k⟩ := every_smaller_value (κ := top) (G := 1) (c := 1) (ρ := 1) one_pos one_pos one_pos (by linarith [kappa_values.1.1]) (le_refl _)
  have h2 : (√4) ^ 2 = (4:ℝ) := Real.sq_sqrt (by norm_num)
  have h4 : √4 = (2:ℝ) := by rw [show (4:ℝ) = 2 ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)
  have h1 := h (w := w) (G := 1) (c := 1) (ρ := 1) (p := 4) (a := √4 * (top * (1 * √(1 * 1)))) one_pos one_pos one_pos (by norm_num) f s m
    (by unfold Sheet.Scale at k; rw [mul_pow, h2, k]; ring)
  rw [h4, mul_one, sqrt_one, mul_one, mul_one] at h1; linarith [kappa_values.1.1]

set_option maxHeartbeats 2000000 in
theorem full_chain_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [MeasurableSpace E] [BorelSpace E] [FiniteDimensional ℝ E]
    (m : Measure E) [m.IsAddHaarMeasure] {U : E → ℝ} {N : ℕ} {G c ħ k ρ H T a₀ B₁ B₂ μ u₁ u₂ v₁ v₂ : ℝ} {extra : ℝ → ℝ}
    (hG : 0 < G) (hc : 0 < c) (hh : 0 < ħ) (hk : 0 < k) (hH : 0 < H) (ha : 0 < a₀) (hN : 0 < N)
    (hF : H ^ 2 = 8 * π * G * ρ / 3) (hT : T = ħ * H / (2 * π * k))
    (hU : ∀ (r : ℝ) (u : E), U (r • u) = r ^ 2 * U u) (hdim : finrank ℝ E = 2 * N) (hZ : 0 < weights m U (k * T))
    (law : ∀ g, 0 ≤ g → extra g = (freeEnergy m (fun u => (1 + g / a₀) * U u) (k * T) - freeEnergy m U (k * T)
      - g / a₀ * deriv (fun t => freeEnergy m (fun u => (1 + t) * U u) (k * T)) 0) / (4 / 3 * π * (c / H) ^ 3))
    (weak : Tendsto (fun g => (g ^ 2 / (8 * π * G) + extra g) / g ^ 2) (𝓝[>] 0) (𝓝 0))
    (cover : N * |u₁ * v₂ - u₂ * v₁| = 4 * π * (c / H) ^ 2) (hu : 0 < u₁ ^ 2 + u₂ ^ 2)
    (short : ∀ m n : ℤ, (m ≠ 0 ∨ n ≠ 0) → u₁ ^ 2 + u₂ ^ 2 ≤ (m * u₁ + n * v₁) ^ 2 + (m * u₂ + n * v₂) ^ 2)
    (hB : 0 < B₁) (hμ : 0 < μ) (iso : B₁ ≤ B₂) (sound : B₂ + μ ≤ T * (k * c ^ 3 / (4 * G * ħ)))
    (solid : IntegrableOn (fun r : ℝ => r ^ 3 * exp (-(2 * (young B₁ μ * √(u₁ ^ 2 + u₂ ^ 2) ^ 2 / (8 * π)) * log r / (k * T)))) (Ioi 1)),
    a₀ ≤ 1 / 10 * (c * √(G * ρ)) ∧
      ∀ g, 0 < g → HasDerivAt (fun g => g ^ 2 / (8 * π * G) + extra g) (g ^ 2 / (a₀ + g) / (4 * π * G)) g) := by
  intro h
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  have h33 : √3 ^ 2 = (3:ℝ) := Real.sq_sqrt (by norm_num)
  obtain ⟨L, L0, L2⟩ : ∃ L : ℝ, 0 < L ∧ L ^ 2 = 8 * π / √3 := ⟨√(8 * π / √3), Real.sqrt_pos.2 (by positivity), Real.sq_sqrt (by positivity)⟩
  obtain ⟨a, a0, a2⟩ : ∃ a : ℝ, 0 < a ∧ a ^ 2 = 3 / (200 * π) := ⟨√(3 / (200 * π)), Real.sqrt_pos.2 (by positivity), Real.sq_sqrt (by positivity)⟩
  obtain ⟨T, hT⟩ : ∃ T : ℝ, T = 1 / 100 * 1 / (2 * π * 1) := ⟨_, rfl⟩
  have T0 : 0 < 1 * T := by rw [hT]; positivity
  have b2 : √(L ^ 2 + 0 ^ 2) ^ 2 = 8 * π / √3 := by rw [Real.sq_sqrt (by positivity), ← L2]; ring
  have weak : Tendsto (fun g => (g ^ 2 / (8 * π * 1) + discExtra a T g) / g ^ 2) (𝓝[>] 0) (𝓝 0) := by
    have w := weak_pull (G := 1) (1 * T / (4 / 3 * π)) a0
    have e0 : 1 / (8 * π * 1) - 1 * T / (4 / 3 * π) / (2 * a ^ 2) = 0 := by rw [a2, hT]; field_simp; norm_num
    rw [e0] at w; refine w.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with g hg
    rw [discExtra_eq a0 T0 (le_of_lt hg)]; unfold energy; ring
  have cover : ((1:ℕ):ℝ) * |L * (L * √3 / 2) - 0 * (L / 2)| = 4 * π * (1 / 1) ^ 2 := by
    have e : L * (L * √3 / 2) - 0 * (L / 2) = 4 * π := by
      have : L * (L * √3 / 2) - 0 * (L / 2) = L ^ 2 * √3 / 2 := by ring
      rw [this, L2]; field_simp; norm_num
    rw [e, abs_of_pos (by positivity)]; norm_num
  have short : ∀ p q : ℤ, (p ≠ 0 ∨ q ≠ 0) → L ^ 2 + 0 ^ 2 ≤ (p * L + q * (L / 2)) ^ 2 + (p * 0 + q * (L * √3 / 2)) ^ 2 := by
    intro p q hpq
    have t := triangular_shape.1 p q hpq
    have e : ((p:ℝ) * L + q * (L / 2)) ^ 2 + (p * 0 + q * (L * √3 / 2)) ^ 2 = L ^ 2 * ((p * 1 + q * (1 / 2)) ^ 2 + (p * 0 + q * (√3 / 2)) ^ 2) := by ring
    rw [e]; nlinarith [sq_nonneg L]
  have sound : 1 / (16 * π) + 1 / (16 * π) ≤ T * (1 * 1 ^ 3 / (4 * 1 * (1 / 100))) := by rw [hT]; apply le_of_eq; field_simp; norm_num
  have solid : IntegrableOn (fun r : ℝ => r ^ 3 * exp (-(2 * (young (1 / (16 * π)) (1 / (16 * π)) * √(L ^ 2 + 0 ^ 2) ^ 2 / (8 * π)) * log r / (1 * T)))) (Ioi 1) := by
    refine (pair_bound T0).2 ?_
    rw [b2]; unfold young
    have e1 : 16 * π * (1 * T) = 0.08 := by rw [hT]; field_simp; norm_num
    have e2 : 4 * (1 / (16 * π)) * (1 / (16 * π)) / (1 / (16 * π) + 1 / (16 * π)) * (8 * π / √3) = 1 / √3 := by field_simp; norm_num
    rw [e1, e2, lt_div_iff₀ h3]; nlinarith
  have fr : (1:ℝ) ^ 2 = 8 * π * 1 * (3 / (8 * π)) / 3 := by field_simp
  have hu : 0 < L ^ 2 + (0:ℝ) ^ 2 := by positivity
  have hB : 0 < 1 / (16 * π) := by positivity
  have key := (h (volume : Measure Disc) (U := fun u => ‖u‖ ^ 2) (N := 1) (G := 1) (c := 1) (ħ := 1 / 100) (k := 1) (ρ := 3 / (8 * π)) (H := 1) (T := T) (a₀ := a)
    (B₁ := 1 / (16 * π)) (B₂ := 1 / (16 * π)) (μ := 1 / (16 * π)) (u₁ := L) (u₂ := 0) (v₁ := L / 2) (v₂ := L * √3 / 2) (extra := discExtra a T)
    one_pos one_pos (by norm_num) one_pos one_pos a0 one_pos fr hT disc_hom disc_dim (disc_pos T0) (fun g _ => rfl) weak cover hu short hB hB (le_refl _) sound solid).1
  have k2 : a ^ 2 ≤ (1 / 10 * (1 * √(1 * (3 / (8 * π))))) ^ 2 := pow_le_pow_left₀ a0.le key 2
  rw [a2, mul_pow, sq_root one_pos (by positivity)] at k2
  rw [div_le_iff₀ (by positivity)] at k2; field_simp at k2; norm_num at k2

theorem ceiling_under_pull_false : ¬ (∀ {w : Sheet} {G c ρ a x : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (hx : 0 ≤ x) (hw : w.Fits c ρ)
    (hs : (1 + x) * (w.B₂ + w.μ) ≤ w.q) (hm : w.Solid) (h : w.Scale G a),
    a ≤ top / (1 + x) * (c * √(G * ρ))) := by
  intro h
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  have t := kappa_values.1.1
  have h1 := h (w := wp (1 / (32 * √3 * π)) (1 / 8)) (G := 1) (c := 1) (ρ := 1) (a := top / 2) (x := 3) one_pos one_pos one_pos (by norm_num) (wp_ok (by positivity) (by norm_num))
    (by norm_num [wp]) (by unfold Sheet.Solid; simp only [wp]; rw [Real.sq_sqrt (by positivity)]; unfold young; apply le_of_eq; field_simp; norm_num)
    (by unfold Sheet.Scale; rw [div_pow, top_sq]; simp only [wp]; field_simp; norm_num)
  rw [mul_one, sqrt_one, mul_one, mul_one] at h1; norm_num at h1; linarith

theorem half_stops_false : ¬ (∀ {w : Sheet} {G c ρ x : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (hx : 0 ≤ x) (hw : w.Fits c ρ)
    (hs : (1 + x) * (w.B₂ + w.μ) ≤ w.q) (hm : w.Solid) (h : w.Scale G (1 / 2 * (c * √(G * ρ)))),
    x ≤ 1 / 10) := by
  intro h
  have h1 := h (w := wp (1 / (16 * π)) (10 / 23)) (G := 1) (c := 1) (ρ := 1) (x := 3 / 20) one_pos one_pos one_pos (by norm_num) wh_pulled.1 (by norm_num [wp]) wh_pulled.2.1 wh_pulled.2.2
  norm_num at h1

theorem no_sheet_for_every_pull_false : ¬ (∀ {w : Sheet} {c ρ : ℝ} (hw : w.Fits c ρ),
    ¬ ∀ x, 0 ≤ x → x ≤ 1 / 10 → (1 + x) * (w.B₂ + w.μ) ≤ w.q) := by
  intro h
  refine h (w := wp (1 / (16 * π)) (10 / 23)) (c := 1) (ρ := 1) wh_pulled.1 ?_
  intro x h0 h1; simp only [wp]; linarith

theorem grains_law_false : ¬ (∀ {N s τ a g : ℝ} (hs : 0 < s) (hτ : 0 < τ) (ha : 0 < a) (hg : 0 ≤ g),
    grainEnergy N s τ (a + g) - grainEnergy N s τ a - g * deriv (fun t => grainEnergy N s τ (a + t)) 0 = -(2 * (N * s * τ * (g / a - log (1 + g / a))))) := by
  intro h
  have h1 := h (N := 1) (s := 1) (τ := 1) (a := 1) (g := 1) one_pos one_pos one_pos zero_le_one
  rw [grains_law (N := 1) (s := 1) (τ := 1) (a := 1) (g := 1) one_pos one_pos one_pos zero_le_one] at h1
  have := Real.log_two_lt_d9; norm_num at h1; linarith

theorem grain_height_false : ¬ (∀ {s τ w : ℝ} (hs : 0 < s) (hτ : 0 < τ) (hw : 0 < w),
    (∫ M in Ioi (0:ℝ), M ^ (s + 1 - 1) * exp (-(w / τ * M))) / (∫ M in Ioi (0:ℝ), M ^ (s - 1) * exp (-(w / τ * M))) = 2 * s * τ / w) := by
  intro h
  have h1 := h (s := 1) (τ := 1) (w := 1) one_pos one_pos one_pos
  rw [grain_height (s := 1) (τ := 1) (w := 1) one_pos one_pos one_pos] at h1; norm_num at h1

theorem least_hold_false : ¬ (∀ {G n q : ℝ} (hG : 0 < G) (hn : 0 < n) (hq : 0 < q),
    IsLeast {B | ∃ w, 0 < w ∧ Held G n q B 0 w} (√(4 * π * G * (n * q)))) := by
  intro h
  have hp := pi_pos
  have e := (h (G := 1) (n := 1) (q := 1) one_pos one_pos one_pos).unique (least_hold (G := 1) (n := 1) (q := 1) one_pos one_pos one_pos)
  have : 0 < √(4 * π * 1 * (1 * 1)) := Real.sqrt_pos.2 (by positivity)
  linarith

theorem edge_half_false : ¬ (∀ {G n q B : ℝ} (hG : 0 < G) (hn : 0 < n) (hq : 0 < q) (h : IsLeast {B | ∃ w, 0 < w ∧ Held G n q B 0 w} B),
    B ^ 2 = 4 * π * G * (n * q) ∧ (∀ w, 0 < w → (Held G n q B 0 w ↔ w = B / 2)) ∧
      ∀ g gN, 0 ≤ g → (Held G n q B gN (B / 2 + g) ↔ g ^ 2 / (B / 2 + g) = gN)) := by
  intro h
  have hp := pi_pos
  have l := least_hold (G := 1) (n := 1) (q := 1) one_pos one_pos one_pos
  have h1 := (h (G := 1) (n := 1) (q := 1) one_pos one_pos one_pos l).1
  have h2 := (edge_half (G := 1) (n := 1) (q := 1) one_pos one_pos one_pos l).1
  have h3 : (2 * √(4 * π * 1 * (1 * 1))) ^ 2 = 4 * (2 * √(4 * π * 1 * (1 * 1)) / 2) ^ 2 := by ring
  rw [h3, h2] at h1; linarith

set_option maxHeartbeats 2000000 in
theorem grain_chain_false : ¬ (∀ {N : ℕ} {G c ħ k ρ H T a₀ B₁ B₂ μ u₁ u₂ v₁ v₂ : ℝ} {extra : ℝ → ℝ}
    (hG : 0 < G) (hc : 0 < c) (hh : 0 < ħ) (hk : 0 < k) (hH : 0 < H) (ha : 0 < a₀) (hN : 0 < N)
    (hF : H ^ 2 = 8 * π * G * ρ / 3) (hT : T = ħ * H / (2 * π * k))
    (law : ∀ g, 0 ≤ g → extra g = (grainEnergy N 1 (k * T) (a₀ + g) - grainEnergy N 1 (k * T) a₀
      - g * deriv (fun t => grainEnergy N 1 (k * T) (a₀ + t)) 0) / (4 / 3 * π * (c / H) ^ 3))
    (edge : IsLeast {B | ∃ w, 0 < w ∧ Held G (N / (4 / 3 * π * (c / H) ^ 3)) (k * T) B 0 w} (2 * a₀))
    (cover : N * |u₁ * v₂ - u₂ * v₁| = 4 * π * (c / H) ^ 2) (hu : 0 < u₁ ^ 2 + u₂ ^ 2)
    (short : ∀ m n : ℤ, (m ≠ 0 ∨ n ≠ 0) → u₁ ^ 2 + u₂ ^ 2 ≤ (m * u₁ + n * v₁) ^ 2 + (m * u₂ + n * v₂) ^ 2)
    (hB : 0 < B₁) (hμ : 0 < μ) (iso : B₁ ≤ B₂) (sound : B₂ + μ ≤ T * (k * c ^ 3 / (4 * G * ħ)))
    (solid : IntegrableOn (fun r : ℝ => r ^ 3 * exp (-(2 * (young B₁ μ * √(u₁ ^ 2 + u₂ ^ 2) ^ 2 / (8 * π)) * log r / (k * T)))) (Ioi 1)),
    a₀ ≤ 1 / 10 * (c * √(G * ρ)) ∧
      ∀ g, 0 < g → HasDerivAt (fun g => g ^ 2 / (8 * π * G) + extra g) (g ^ 2 / (a₀ + g) / (4 * π * G)) g) := by
  intro h
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  obtain ⟨L, a, T, L0, a0, T0, hT, a2, cover, short, sound, solid⟩ := chain_example
  have edge : IsLeast {B | ∃ w, 0 < w ∧ Held 1 (((1:ℕ):ℝ) / (4 / 3 * π * (1 / 1) ^ 3)) (1 * T) B 0 w} (2 * a) := by
    have l := least_hold (G := 1) (n := ((1:ℕ):ℝ) / (4 / 3 * π * (1 / 1) ^ 3)) (q := 1 * T) one_pos (by positivity) T0
    have e : √(4 * π * 1 * (((1:ℕ):ℝ) / (4 / 3 * π * (1 / 1) ^ 3) * (1 * T))) = a := by
      rw [show 4 * π * 1 * (((1:ℕ):ℝ) / (4 / 3 * π * (1 / 1) ^ 3) * (1 * T)) = a ^ 2 by rw [a2, hT]; push_cast; field_simp; norm_num]
      exact Real.sqrt_sq a0.le
    rwa [e] at l
  have fr : (1:ℝ) ^ 2 = 8 * π * 1 * (3 / (8 * π)) / 3 := by field_simp
  have hB : 0 < 1 / (16 * π) := by positivity
  have key := (h (N := 1) (G := 1) (c := 1) (ħ := 1 / 100) (k := 1) (ρ := 3 / (8 * π)) (H := 1) (T := T) (a₀ := a)
    (B₁ := 1 / (16 * π)) (B₂ := 1 / (16 * π)) (μ := 1 / (16 * π)) (u₁ := L) (u₂ := 0) (v₁ := L / 2) (v₂ := L * √3 / 2)
    (extra := fun g => (grainEnergy ((1:ℕ):ℝ) 1 (1 * T) (a + g) - grainEnergy ((1:ℕ):ℝ) 1 (1 * T) a
      - g * deriv (fun t => grainEnergy ((1:ℕ):ℝ) 1 (1 * T) (a + t)) 0) / (4 / 3 * π * (1 / 1) ^ 3))
    one_pos one_pos (by norm_num) one_pos one_pos a0 one_pos fr hT (fun g _ => rfl) edge cover (by positivity) short hB hB (le_refl _) sound solid).1
  have k2 : a ^ 2 ≤ (1 / 10 * (1 * √(1 * (3 / (8 * π))))) ^ 2 := pow_le_pow_left₀ a0.le key 2
  rw [a2, mul_pow, sq_root one_pos (by positivity)] at k2
  rw [div_le_iff₀ (by positivity)] at k2; field_simp at k2; norm_num at k2

theorem too_slow_false : ¬ (∀ {G a g r t : ℝ} (hG : 0 < G) (ha : 0 < a) (hg : 0 < g) (hr : 0 < r)
    (move : (g - g ^ 2 / (a + g)) / (4 * π * G) ≤ r * (g * t ^ 2 / 2)),
    4 * a / ((a + g) * (4 * π * G * r)) ≤ t ^ 2) := by
  intro h
  have hp := pi_pos
  have e : 4 * π * (1 / (4 * π)) = 1 := by field_simp
  have h1 := h (G := 1 / (4 * π)) (a := 1) (g := 1) (r := 1) (t := 1) (by positivity) one_pos one_pos one_pos (by rw [e]; norm_num)
  rw [e] at h1; norm_num at h1

/-! ## Wrong twins -/

section Twins
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [MeasurableSpace E] [BorelSpace E] [FiniteDimensional ℝ E]
  (m : Measure E) [m.IsAddHaarMeasure]

theorem stiffen_WRONG {U : E → ℝ} {τ s : ℝ} {N : ℕ} (hU : ∀ (r : ℝ) (u : E), U (r • u) = r ^ 2 * U u) (hN : finrank ℝ E = 2 * N) (hs : 0 < s) :
    weights m (fun u => s * U u) τ = (s ^ (2 * N))⁻¹ * weights m U τ := by
  have h := Measure.integral_comp_smul m (fun u => exp (-(U u / τ))) (√s)
  have e : (fun u => exp (-(s * U u / τ))) = fun u => exp (-(U (√s • u) / τ)) := by
    funext u; rw [hU, Real.sq_sqrt hs.le]
  unfold weights
  rw [e, h, hN, pow_mul, Real.sq_sqrt hs.le, abs_of_pos (by positivity), smul_eq_mul]

end Twins

section Twins
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [MeasurableSpace E] [BorelSpace E] [FiniteDimensional ℝ E]
  (m : Measure E) [m.IsAddHaarMeasure]

theorem sheet_law_WRONG {U : E → ℝ} {τ x : ℝ} {N : ℕ} (hU : ∀ (r : ℝ) (u : E), U (r • u) = r ^ 2 * U u) (hN : finrank ℝ E = 2 * N)
    (hZ : 0 < weights m U τ) (hx : 0 ≤ x) :
    freeEnergy m (fun u => (1 + x) * U u) τ - freeEnergy m U τ - x * deriv (fun t => freeEnergy m (fun u => (1 + t) * U u) τ) 0
      = -(2 * (N * τ * (x - log (1 + x)))) := by
  rw [freeEnergy_slope m hU hN hZ, freeEnergy_stiffen m hU hN hZ (by linarith)]; ring

end Twins

theorem weak_pull_WRONG {G a : ℝ} (A : ℝ) (ha : 0 < a) :
    Tendsto (fun g => energy G A a g / g ^ 2) (𝓝[>] 0) (𝓝 (1 / (8 * π * G) - A / a ^ 2)) := by
  have hs : Tendsto (fun g : ℝ => g / a) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have : Continuous fun g : ℝ => g / a := by fun_prop
      simpa using (this.tendsto 0).mono_left nhdsWithin_le_nhds
    · filter_upwards [self_mem_nhdsWithin] with g hg; exact div_pos hg ha
  have h := (log_limit.comp hs).const_mul (-(A / a ^ 2))
  have h2 := h.const_add (1 / (8 * π * G))
  have e : 1 / (8 * π * G) + -(A / a ^ 2) * (1 / 2) = 1 / (8 * π * G) - A / (2 * a ^ 2) := by ring
  rw [e] at h2
  refine h2.congr' ?_
  filter_upwards [self_mem_nhdsWithin] with g hg
  have hg' : g ≠ 0 := ne_of_gt hg
  simp only [Function.comp, energy]; field_simp; ring

theorem scale_fixed_WRONG {G A a : ℝ} (hG : 0 < G) (ha : 0 < a) (h : Tendsto (fun g => energy G A a g / g ^ 2) (𝓝[>] 0) (𝓝 0)) :
    a ^ 2 = 8 * π * G * A := by
  have := tendsto_nhds_unique (weak_pull (G := G) A ha) h
  have hp := pi_pos; field_simp at this; linarith

theorem field_law_WRONG {G a g : ℝ} (hG : 0 < G) (ha : 0 < a) (hg : 0 ≤ g) :
    HasDerivAt (energy G (a ^ 2 / (4 * π * G)) a) (g ^ 2 / (a + 2 * g) / (4 * π * G)) g := by
  have hp := pi_pos; have h1 : 1 + g / a ≠ 0 := by positivity
  have hd : HasDerivAt (fun g : ℝ => g / a) (1 / a) g := (hasDerivAt_id g).div_const a
  have h := ((hasDerivAt_pow 2 g).div_const (8 * π * G)).sub ((hd.sub ((hd.const_add 1).log h1)).const_mul (a ^ 2 / (4 * π * G)))
  have h3 : a + g ≠ 0 := by positivity
  refine (h.congr_deriv ?_); field_simp; push_cast; ring

theorem horizon_heat_WRONG {G c ħ k ρ H : ℝ} (hG : 0 < G) (hh : 0 < ħ) (hk : 0 < k) (hH : 0 < H) (hF : H ^ 2 = 8 * π * G * ρ / 3) :
    ħ * H / (2 * π * k) * (k * c ^ 3 * (4 * π * (c / H) ^ 2) / (4 * G * ħ)) = ρ * c ^ 2 * (2 * π ^ 2 * (c / H) ^ 3) := by
  have hp := pi_pos; have e : ρ = 3 * H ^ 2 / (8 * π * G) := by rw [hF]; field_simp
  rw [e]; field_simp; ring

theorem young_le_WRONG {B μ : ℝ} (hB : 0 < B) (hμ : 0 < μ) : young B μ ≤ (B + μ) / 2 ∧ (young B μ = B + μ ↔ B = μ) := by
  have h : 0 < B + μ := by positivity
  unfold young; constructor
  · rw [div_le_iff₀ h]; nlinarith [sq_nonneg (B - μ)]
  · rw [div_eq_iff h.ne']; constructor
    · intro e; have : (B - μ) ^ 2 = 0 := by linarith [e]
      have := pow_eq_zero_iff (two_ne_zero) |>.1 this; linarith
    · rintro rfl; ring

theorem young_mono_WRONG {B₁ B₂ μ : ℝ} (hB : 0 < B₁) (hμ : 0 < μ) (h : B₁ ≤ B₂) : young B₂ μ ≤ young B₁ μ := by
  have h2 : 0 < B₂ := hB.trans_le h
  unfold young; rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg (mul_nonneg hμ.le hμ.le) (sub_nonneg.2 h)]

theorem entropy_per_step_WRONG {k T s B₁ B₂ μ b : ℝ} (hT : 0 < T) (hB : 0 < B₁) (hμ : 0 < μ) (hiso : B₁ ≤ B₂) (hsound : B₂ + μ ≤ T * s)
    (hmelt : 16 * π * (k * T) ≤ young B₁ μ * b ^ 2) : 32 * π * k ≤ s * b ^ 2 := by
  have h1 : young B₁ μ ≤ T * s := (young_mono hB hμ hiso).trans ((young_le (hB.trans_le hiso) hμ).1.trans hsound)
  have h2 := hmelt.trans (mul_le_mul_of_nonneg_right h1 (sq_nonneg b))
  have h3 : T * (16 * π * k) ≤ T * (s * b ^ 2) := by linarith
  exact le_of_mul_le_mul_left h3 hT

theorem defect_stress_WRONG (hr : 0 < r) (h1 : -1 < ν) (h2 : ν < 1) :
    srr Y ν b r θ = -(Y * b / (4 * π) * (sin θ / r)) ∧ stt Y ν b r θ = -(Y * b / (4 * π) * (sin θ / r)) ∧ srt Y ν b r θ = Y * b / (2 * π) * (cos θ / r) := by
  have a1 : 1 + ν ≠ 0 := by linarith
  have a2 : 1 - ν ≠ 0 := by linarith
  have a3 : 1 - ν ^ 2 ≠ 0 := by have : 1 - ν ^ 2 = (1 - ν) * (1 + ν) := by ring
                                rw [this]; exact mul_ne_zero a2 a1
  have hp := pi_pos.ne'; have hr' := hr.ne'
  refine ⟨?_, ?_, ?_⟩
  · unfold srr; rw [err_eq hr', ett_eq]; field_simp; ring
  · unfold stt; rw [err_eq hr', ett_eq]; field_simp; ring
  · unfold srt; rw [ert_eq hr']; field_simp

theorem defect_balance_WRONG (hr : 0 < r) (h1 : -1 < ν) (h2 : ν < 1) :
    deriv (fun s => srr Y ν b s θ) r + deriv (fun t => srt Y ν b r t) θ / r + (srr Y ν b r θ - stt Y ν b r θ) / r = 0
    ∧ deriv (fun s => srt Y ν b s θ) r + deriv (fun t => stt Y ν b r t) θ / r + srt Y ν b r θ / r = 0 := by
  have hr' := hr.ne'
  have near : ∀ᶠ s in 𝓝 r, 0 < s := lt_mem_nhds hr
  have e1 : (fun s => srr Y ν b s θ) =ᶠ[𝓝 r] fun s => -(Y * b / (4 * π) * (sin θ / s)) := by filter_upwards [near] with s hs; exact (defect_stress hs h1 h2).1
  have e2 : (fun s => srt Y ν b s θ) =ᶠ[𝓝 r] fun s => Y * b / (4 * π) * (cos θ / s) := by filter_upwards [near] with s hs; exact (defect_stress hs h1 h2).2.2
  have e3 : (fun t => srt Y ν b r t) = fun t => Y * b / (4 * π) * (cos t / r) := by funext t; exact (defect_stress hr h1 h2).2.2
  have e4 : (fun t => stt Y ν b r t) = fun t => -(Y * b / (4 * π) * (sin t / r)) := by funext t; exact (defect_stress hr h1 h2).2.1
  have i1 : ∀ q : ℝ, HasDerivAt (fun s : ℝ => q / s) (-(q / r ^ 2)) r := fun q => by
    have := (hasDerivAt_inv hr').const_mul q; simpa [div_eq_mul_inv] using this
  have d1 : deriv (fun s => srr Y ν b s θ) r = -(Y * b / (4 * π) * (-(sin θ / r ^ 2))) := by rw [e1.deriv_eq]; exact (((i1 _).const_mul _).neg).deriv
  have d2 : deriv (fun s => srt Y ν b s θ) r = Y * b / (4 * π) * (-(cos θ / r ^ 2)) := by rw [e2.deriv_eq]; exact ((i1 _).const_mul _).deriv
  have d3 : deriv (fun t => srt Y ν b r t) θ = Y * b / (4 * π) * (-sin θ / r) := by rw [e3]; exact (((hasDerivAt_cos θ).div_const r).const_mul _).deriv
  have d4 : deriv (fun t => stt Y ν b r t) θ = -(Y * b / (4 * π) * (cos θ / r)) := by rw [e4]; exact ((((hasDerivAt_sin θ).div_const r).const_mul _).neg).deriv
  obtain ⟨s1, s2, s3⟩ := defect_stress (Y := Y) (b := b) (θ := θ) hr h1 h2
  rw [d1, d2, d3, d4, s1, s2, s3]; constructor <;> (field_simp; ring)

theorem defect_gap_WRONG (ν b r : ℝ) :
    (ur ν b r (2 * π) * cos (2 * π) - ut ν b r (2 * π) * sin (2 * π)) - (ur ν b r 0 * cos 0 - ut ν b r 0 * sin 0) = 2 * b
    ∧ (ur ν b r (2 * π) * sin (2 * π) + ut ν b r (2 * π) * cos (2 * π)) - (ur ν b r 0 * sin 0 + ut ν b r 0 * cos 0) = 0 := by
  have hp := pi_pos.ne'
  unfold ur ut; simp only [sin_two_pi, cos_two_pi, sin_zero, cos_zero]; constructor <;> (field_simp; ring)

theorem defect_energy_WRONG {a R : ℝ} (ha : 0 < a) (hR : a ≤ R) (h1 : -1 < ν) (h2 : ν < 1) :
    ∫ r in a..R, (∫ θ in (0:ℝ)..(2 * π), (srr Y ν b r θ * err ν b r θ + stt Y ν b r θ * ett ν b r θ + 2 * srt Y ν b r θ * ert ν b r θ) / 2) * r
      = Y * b ^ 2 / (4 * π) * log (R / a) := by
  have hp := pi_pos.ne'
  have inner : ∀ r : ℝ, 0 < r → (∫ θ in (0:ℝ)..(2 * π), (srr Y ν b r θ * err ν b r θ + stt Y ν b r θ * ett ν b r θ + 2 * srt Y ν b r θ * ert ν b r θ) / 2) * r
      = Y * b ^ 2 / (8 * π) * r⁻¹ := by
    intro r hr
    have hr' := hr.ne'
    have e : ∀ θ : ℝ, (srr Y ν b r θ * err ν b r θ + stt Y ν b r θ * ett ν b r θ + 2 * srt Y ν b r θ * ert ν b r θ) / 2
        = Y * b ^ 2 / (16 * π ^ 2 * r ^ 2) * (1 - ν) * sin θ ^ 2 + Y * b ^ 2 / (16 * π ^ 2 * r ^ 2) * (1 + ν) * cos θ ^ 2 := by
      intro θ; obtain ⟨s1, s2, s3⟩ := defect_stress (Y := Y) (b := b) (θ := θ) hr h1 h2
      rw [s1, s2, s3, err_eq hr', ett_eq, ert_eq hr']; field_simp; ring
    simp only [e]
    rw [intervalIntegral.integral_add ((by fun_prop : Continuous _).intervalIntegrable _ _) ((by fun_prop : Continuous _).intervalIntegrable _ _),
      intervalIntegral.integral_const_mul, intervalIntegral.integral_const_mul, integral_sin_sq, integral_cos_sq]
    simp only [sin_two_pi, cos_two_pi, sin_zero, cos_zero]; field_simp; ring
  rw [intervalIntegral.integral_congr (g := fun r => Y * b ^ 2 / (8 * π) * r⁻¹) (fun r hr => inner r (by
    rw [uIcc_of_le hR] at hr; exact ha.trans_le hr.1)), intervalIntegral.integral_const_mul, integral_inv_of_pos ha (ha.trans_le hR)]

theorem pair_bound_WRONG {Y b τ : ℝ} (hτ : 0 < τ) :
    IntegrableOn (fun r : ℝ => r ^ 3 * exp (-(2 * (Y * b ^ 2 / (8 * π)) * log r / τ))) (Ioi 1) ↔ 8 * π * τ < Y * b ^ 2 := by
  have hp := pi_pos
  have e : EqOn (fun r : ℝ => r ^ 3 * exp (-(2 * (Y * b ^ 2 / (8 * π)) * log r / τ))) (fun r => r ^ (3 - Y * b ^ 2 / (4 * π * τ))) (Ioi 1) := by
    intro r hr
    have hr0 : (0:ℝ) < r := lt_trans one_pos hr
    simp only
    rw [sub_eq_add_neg, rpow_add hr0, rpow_def_of_pos hr0 (-(Y * b ^ 2 / (4 * π * τ))), show (3:ℝ) = ((3:ℕ):ℝ) by norm_num, rpow_natCast]
    congr 2; field_simp; ring
  rw [integrableOn_congr_fun e measurableSet_Ioi, integrableOn_Ioi_rpow_iff one_pos]
  have h4 : 0 < 4 * π * τ := by positivity
  constructor
  · intro h; have : 4 < Y * b ^ 2 / (4 * π * τ) := by linarith
    rw [lt_div_iff₀ h4] at this; linarith
  · intro h; have : 4 < Y * b ^ 2 / (4 * π * τ) := by rw [lt_div_iff₀ h4]; linarith
    linarith

theorem lattice_shape_WRONG {u₁ u₂ v₁ v₂ : ℝ} (hu : 0 < u₁ ^ 2 + u₂ ^ 2)
    (hmin : ∀ m n : ℤ, (m ≠ 0 ∨ n ≠ 0) → u₁ ^ 2 + u₂ ^ 2 ≤ (m * u₁ + n * v₁) ^ 2 + (m * u₂ + n * v₂) ^ 2) :
    4 * (u₁ ^ 2 + u₂ ^ 2) ^ 2 ≤ 4 * (u₁ * v₂ - u₂ * v₁) ^ 2 := by
  set B := u₁ ^ 2 + u₂ ^ 2 with hB
  set d := u₁ * v₁ + u₂ * v₂ with hd
  set n := round (d / B) with hn
  have h1 : |d / B - n| ≤ 1 / 2 := abs_sub_round _
  have h2 : (d - n * B) ^ 2 ≤ B ^ 2 / 4 := by
    have : d - n * B = (d / B - n) * B := by field_simp
    rw [this, mul_pow]
    have h3 : (d / B - n) ^ 2 ≤ (1 / 2) ^ 2 := sq_le_sq' (by linarith [(abs_le.1 h1).1]) (abs_le.1 h1).2
    nlinarith [sq_nonneg B]
  have h4 := hmin (-n) 1 (Or.inr one_ne_zero)
  push_cast at h4
  have h5 : B * ((-(n:ℝ) * u₁ + 1 * v₁) ^ 2 + (-(n:ℝ) * u₂ + 1 * v₂) ^ 2) = (u₁ * v₂ - u₂ * v₁) ^ 2 + (d - n * B) ^ 2 := by rw [hB, hd]; ring
  have h6 : B * B ≤ B * ((-(n:ℝ) * u₁ + 1 * v₁) ^ 2 + (-(n:ℝ) * u₂ + 1 * v₂) ^ 2) := mul_le_mul_of_nonneg_left h4 hu.le
  nlinarith

theorem triangular_shape_WRONG : (∀ m n : ℤ, (m ≠ 0 ∨ n ≠ 0) → (1:ℝ) ^ 2 + 0 ^ 2 ≤ (m * 1 + n * (1 / 2)) ^ 2 + (m * 0 + n * (√3 / 2)) ^ 2)
    ∧ 4 * ((1:ℝ) ^ 2 + 0 ^ 2) ^ 2 = 4 * (1 * (√3 / 2) - 0 * (1 / 2)) ^ 2 := by
  have h3 : √3 ^ 2 = (3:ℝ) := Real.sq_sqrt (by norm_num)
  constructor
  · intro m n h
    have e : ((m:ℝ) * 1 + n * (1 / 2)) ^ 2 + (m * 0 + n * (√3 / 2)) ^ 2 = ((m ^ 2 + m * n + n ^ 2 : ℤ) : ℝ) := by
      push_cast; nlinarith [h3]
    have p : 1 ≤ m ^ 2 + m * n + n ^ 2 := by
      by_contra hc; rw [not_le] at hc
      have q : m ^ 2 + m * n + n ^ 2 ≤ 0 := by omega
      have hn0 : n = 0 := by
        by_contra hn; have : 0 < n ^ 2 := by positivity
        nlinarith [sq_nonneg (2 * m + n)]
      have hm0 : m = 0 := by
        by_contra hm; have : 0 < m ^ 2 := by positivity
        rw [hn0] at q; nlinarith
      rcases h with h | h <;> contradiction
    rw [e]; have : (1:ℝ) ≤ ((m ^ 2 + m * n + n ^ 2 : ℤ) : ℝ) := by exact_mod_cast p
    linarith
  · nlinarith [h3]

theorem kappa_ceiling_WRONG {w : Sheet} {G c ρ a : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (hw : w.Fits c ρ) (hs : w.Sound) (hm : w.Solid)
    (h : w.Scale G a) : a ≤ 1 / 2 * (c * √(G * ρ)) := by
  obtain ⟨hN, hτ, hV, hB, hμ, hb, hac⟩ := hw.pos
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  unfold Sheet.Sound at hs; unfold Sheet.Solid at hm; unfold Sheet.Scale at h
  have y1 : young w.B₁ w.μ ≤ w.q := (young_mono hB hμ hw.iso).trans ((young_le (hB.trans_le hw.iso) hμ).1.trans hs)
  have hq : 0 < w.q := by linarith [hB.trans_le hw.iso]
  have y2 : 16 * π * w.τ ≤ w.q * w.b ^ 2 := hm.trans (mul_le_mul_of_nonneg_right y1 (sq_nonneg _))
  have y3 : √3 * (16 * π * w.τ) ≤ w.q * (2 * w.ac) := by
    calc √3 * (16 * π * w.τ) ≤ √3 * (w.q * w.b ^ 2) := mul_le_mul_of_nonneg_left y2 h3.le
      _ = w.q * (√3 * w.b ^ 2) := by ring
      _ ≤ w.q * (2 * w.ac) := mul_le_mul_of_nonneg_left hw.lattice hq.le
  have y4 : √3 * (16 * π * w.τ) * w.N ≤ 2 * (ρ * c ^ 2 * w.V) := by
    have := mul_le_mul_of_nonneg_right y3 hN.le
    calc √3 * (16 * π * w.τ) * w.N ≤ w.q * (2 * w.ac) * w.N := this
      _ = 2 * (w.q * (w.N * w.ac)) := by ring
      _ = 2 * (ρ * c ^ 2 * w.V) := by rw [hw.heat]
  have y5 : a ^ 2 ≤ (top * (c * √(G * ρ))) ^ 2 := by
    rw [mul_pow, top_sq, sq_root hG hρ, h, div_mul_eq_mul_div, le_div_iff₀ (by positivity), one_mul]
    have e : 4 * π * G * (w.N * w.τ / w.V) * (2 * √3) = G * (√3 * (16 * π * w.τ) * w.N) / (2 * w.V) := by field_simp; ring
    rw [e, div_le_iff₀ (by positivity)]
    calc G * (√3 * (16 * π * w.τ) * w.N) ≤ G * (2 * (ρ * c ^ 2 * w.V)) := mul_le_mul_of_nonneg_left y4 hG.le
      _ = G * ρ * c ^ 2 * (2 * w.V) := by ring
  exact le_of_sq_le_sq y5 (by unfold top; positivity)

theorem kappa_exact_WRONG {w : Sheet} {G c ρ a f g : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (ha : 0 ≤ a) (hw : w.Fits c ρ) (h : w.Scale G a)
    (hf : young w.B₁ w.μ = f * w.q) (hg : w.b ^ 2 = g * w.ac) (hm : 16 * π * w.τ = young w.B₁ w.μ * w.b ^ 2) (hfg : 0 ≤ f * g) :
    a = √(f * g / 2) * (c * √(G * ρ)) := by
  obtain ⟨hN, hτ, hV, hB, hμ, hb, hac⟩ := hw.pos
  have hp := pi_pos; unfold Sheet.Scale at h
  have t : w.τ = f * w.q * (g * w.ac) / (16 * π) := by rw [eq_div_iff (by positivity), ← hf, ← hg, ← hm]; ring
  have e : a ^ 2 = (√(f * g / 4) * (c * √(G * ρ))) ^ 2 := by
    rw [mul_pow, Real.sq_sqrt (by positivity), sq_root hG hρ, h, t]
    have : w.N * (f * w.q * (g * w.ac) / (16 * π)) = f * g / (16 * π) * (w.q * (w.N * w.ac)) := by ring
    rw [this, hw.heat]; field_simp; ring
  exact (pow_left_inj₀ ha (by positivity) two_ne_zero).1 e

theorem kappa_half_WRONG {w : Sheet} {G c ρ a : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (ha : 0 ≤ a) (hw : w.Fits c ρ) (h : w.Scale G a)
    (hB : w.B₁ = w.μ) (hs : w.B₁ + w.μ = w.q) (hg : w.b ^ 2 = w.ac) (hm : 16 * π * w.τ = young w.B₁ w.μ * w.b ^ 2) :
    a = 1 / 3 * (c * √(G * ρ)) := by
  have y : young w.B₁ w.μ = 1 * w.q := by rw [one_mul, ← hs]; exact ((young_le hw.pos.2.2.2.1 hw.pos.2.2.2.2.1).2).2 hB
  rw [kappa_exact hG hc hρ ha hw h y (by rw [hg, one_mul]) hm (by norm_num)]
  congr 1; rw [show (1:ℝ) * 1 / 4 = (1 / 2) ^ 2 by norm_num]; exact Real.sqrt_sq (by norm_num)

theorem kappa_triangular_WRONG {w : Sheet} {G c ρ a : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (ha : 0 ≤ a) (hw : w.Fits c ρ) (h : w.Scale G a)
    (hB : w.B₁ = w.μ) (hs : w.B₁ + w.μ = w.q) (hg : √3 * w.b ^ 2 = 2 * w.ac) (hm : 16 * π * w.τ = young w.B₁ w.μ * w.b ^ 2) :
    a = 1 / 2 * (c * √(G * ρ)) := by
  have h3 : √3 ≠ 0 := by positivity
  have y : young w.B₁ w.μ = 1 * w.q := by rw [one_mul, ← hs]; exact ((young_le hw.pos.2.2.2.1 hw.pos.2.2.2.2.1).2).2 hB
  have g' : w.b ^ 2 = 2 / √3 * w.ac := by field_simp; linarith
  rw [kappa_exact hG hc hρ ha hw h y g' hm (by positivity)]; unfold top; congr 2; field_simp; norm_num

theorem kappa_springs_WRONG {w : Sheet} {G c ρ a : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (ha : 0 ≤ a) (hw : w.Fits c ρ) (h : w.Scale G a)
    (hB : w.B₁ = 2 * w.μ) (hs : w.B₁ + w.μ = w.q) (hg : √3 * w.b ^ 2 = 2 * w.ac) (hm : 16 * π * w.τ = young w.B₁ w.μ * w.b ^ 2) :
    a = 1 / 2 * (c * √(G * ρ)) := by
  have h3 : √3 ≠ 0 := by positivity
  have hμ : w.μ ≠ 0 := hw.pos.2.2.2.2.1.ne'
  have y : young w.B₁ w.μ = 8 / 9 * w.q := by rw [← hs, hB]; unfold young; field_simp; ring
  have g' : w.b ^ 2 = 2 / √3 * w.ac := by field_simp; linarith
  rw [kappa_exact hG hc hρ ha hw h y g' hm (by positivity)]; congr 2; field_simp; norm_num

theorem kappa_values_WRONG : (0.5373 < top ∧ top < 0.5373) ∧ (0.5065 < √(4 / (9 * √3)) ∧ √(4 / (9 * √3)) < 0.5066) := by
  obtain ⟨l, u⟩ := sqrt3_bounds
  have h3 : 0 < √3 := by positivity
  refine ⟨⟨Real.lt_sqrt_of_sq_lt ?_, ?_⟩, ⟨Real.lt_sqrt_of_sq_lt ?_, ?_⟩⟩
  · rw [lt_div_iff₀ (by positivity)]; nlinarith
  · unfold top; rw [Real.sqrt_lt' (by norm_num), div_lt_iff₀ (by positivity)]; nlinarith
  · rw [lt_div_iff₀ (by positivity)]; nlinarith
  · rw [Real.sqrt_lt' (by norm_num), div_lt_iff₀ (by positivity)]; nlinarith

theorem every_smaller_value_WRONG {κ G c ρ : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (h0 : 0 < κ) (h1 : κ ≤ 1) :
    ∃ w : Sheet, w.Fits c ρ ∧ w.Sound ∧ w.Solid ∧ w.Scale G (κ * (c * √(G * ρ))) := by
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  refine ⟨⟨1, κ ^ 2 * ρ * c ^ 2 / (4 * π), 1, ρ * c ^ 2 / 2, ρ * c ^ 2 / 2, ρ * c ^ 2 / 2, √(2 / √3), 1, ρ * c ^ 2⟩,
    ⟨⟨by positivity, by positivity, by positivity, by positivity, by positivity, by positivity, by positivity⟩, le_refl _, by simp, step_ok⟩, ?_, ?_, ?_⟩
  · unfold Sheet.Sound; simp only; linarith
  · unfold Sheet.Solid young; simp only
    rw [Real.sq_sqrt (by positivity)]
    have k2 : κ ^ 2 ≤ 1 / (2 * √3) := by rw [← top_sq]; exact pow_le_pow_left₀ h0.le h1 2
    have e1 : 16 * π * (κ ^ 2 * ρ * c ^ 2 / (4 * π)) = 4 * (ρ * c ^ 2) * κ ^ 2 := by field_simp; ring
    have e2 : 4 * (ρ * c ^ 2 / 2) * (ρ * c ^ 2 / 2) / (ρ * c ^ 2 / 2 + ρ * c ^ 2 / 2) * (2 / √3) = 4 * (ρ * c ^ 2) * (1 / (2 * √3)) := by field_simp; norm_num
    rw [e1, e2]; exact mul_le_mul_of_nonneg_left k2 (by positivity)
  · exact mk_scale hG hρ

theorem no_ceiling_without_sound_WRONG {κ G c ρ : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (h0 : 0 < κ) :
    ∃ w : Sheet, w.Fits c ρ ∧ w.Sound ∧ w.Solid ∧ w.Scale G (κ * (c * √(G * ρ))) := by
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  refine ⟨⟨1, κ ^ 2 * ρ * c ^ 2 / (4 * π), 1, √3 * κ ^ 2 * ρ * c ^ 2, √3 * κ ^ 2 * ρ * c ^ 2, √3 * κ ^ 2 * ρ * c ^ 2, √(2 / √3), 1, ρ * c ^ 2⟩,
    ⟨⟨by positivity, by positivity, by positivity, by positivity, by positivity, by positivity, by positivity⟩, le_refl _, by simp, step_ok⟩, ?_, ?_⟩
  · unfold Sheet.Solid young; simp only
    rw [Real.sq_sqrt (by positivity)]; apply le_of_eq; field_simp; norm_num
  · exact mk_scale hG hρ

theorem no_ceiling_without_melting_WRONG {κ G c ρ : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (h0 : 0 < κ) :
    ∃ w : Sheet, w.Fits c ρ ∧ w.Solid ∧ w.Sound ∧ w.Scale G (κ * (c * √(G * ρ))) := by
  have hp := pi_pos; have h3 : 0 < √3 := by positivity
  refine ⟨⟨1, κ ^ 2 * ρ * c ^ 2 / (4 * π), 1, ρ * c ^ 2 / 2, ρ * c ^ 2 / 2, ρ * c ^ 2 / 2, √(2 / √3), 1, ρ * c ^ 2⟩,
    ⟨⟨by positivity, by positivity, by positivity, by positivity, by positivity, by positivity, by positivity⟩, le_refl _, by simp, step_ok⟩, ?_, ?_⟩
  · unfold Sheet.Sound; simp only; linarith
  · exact mk_scale hG hρ

theorem sites_per_cell_WRONG {w : Sheet} {G c ρ a p : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (hp : 0 < p) (hw : w.Fits c ρ) (hs : w.Sound) (hm : w.Solid)
    (h : a ^ 2 = 4 * π * G * (p * w.N * w.τ / w.V)) : a ≤ top * (c * √(G * ρ)) := by
  have hr : 0 < √p := Real.sqrt_pos.2 hp
  have key := kappa_ceiling (a := a / √p) hG hc hρ hw hs hm (by unfold Sheet.Scale; rw [div_pow, Real.sq_sqrt hp.le, h]; field_simp)
  rw [div_le_iff₀ hr] at key; linarith

theorem full_chain_WRONG {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] [MeasurableSpace E] [BorelSpace E] [FiniteDimensional ℝ E]
    (m : Measure E) [m.IsAddHaarMeasure] {U : E → ℝ} {N : ℕ} {G c ħ k ρ H T a₀ B₁ B₂ μ u₁ u₂ v₁ v₂ : ℝ} {extra : ℝ → ℝ}
    (hG : 0 < G) (hc : 0 < c) (hh : 0 < ħ) (hk : 0 < k) (hH : 0 < H) (ha : 0 < a₀) (hN : 0 < N)
    (hF : H ^ 2 = 8 * π * G * ρ / 3) (hT : T = ħ * H / (2 * π * k))
    (hU : ∀ (r : ℝ) (u : E), U (r • u) = r ^ 2 * U u) (hdim : finrank ℝ E = 2 * N) (hZ : 0 < weights m U (k * T))
    (law : ∀ g, 0 ≤ g → extra g = (freeEnergy m (fun u => (1 + g / a₀) * U u) (k * T) - freeEnergy m U (k * T)
      - g / a₀ * deriv (fun t => freeEnergy m (fun u => (1 + t) * U u) (k * T)) 0) / (4 / 3 * π * (c / H) ^ 3))
    (weak : Tendsto (fun g => (g ^ 2 / (8 * π * G) + extra g) / g ^ 2) (𝓝[>] 0) (𝓝 0))
    (cover : N * |u₁ * v₂ - u₂ * v₁| = 4 * π * (c / H) ^ 2) (hu : 0 < u₁ ^ 2 + u₂ ^ 2)
    (short : ∀ m n : ℤ, (m ≠ 0 ∨ n ≠ 0) → u₁ ^ 2 + u₂ ^ 2 ≤ (m * u₁ + n * v₁) ^ 2 + (m * u₂ + n * v₂) ^ 2)
    (hB : 0 < B₁) (hμ : 0 < μ) (iso : B₁ ≤ B₂) (sound : B₂ + μ ≤ T * (k * c ^ 3 / (4 * G * ħ)))
    (solid : IntegrableOn (fun r : ℝ => r ^ 3 * exp (-(2 * (young B₁ μ * √(u₁ ^ 2 + u₂ ^ 2) ^ 2 / (8 * π)) * log r / (k * T)))) (Ioi 1)) :
    a₀ ≤ 1 / 10 * (c * √(G * ρ)) ∧
      ∀ g, 0 < g → HasDerivAt (fun g => g ^ 2 / (8 * π * G) + extra g) (g ^ 2 / (a₀ + g) / (4 * π * G)) g := by
  have hp := pi_pos
  have hT0 : 0 < T := by rw [hT]; positivity
  have ex : ∀ g, 0 ≤ g → g ^ 2 / (8 * π * G) + extra g = energy G (N * (k * T) / (4 / 3 * π * (c / H) ^ 3)) a₀ g := by
    intro g hg; rw [law g hg, sheet_law m hU hdim hZ (by positivity)]; unfold energy; ring
  refine chain_core hG hc hh hk hH ha hN hF hT ex (scale_fixed hG ha (weak.congr' ?_)) cover hu short hB hμ iso sound solid
  filter_upwards [self_mem_nhdsWithin] with g hg; rw [ex g (le_of_lt hg)]

theorem ceiling_under_pull_WRONG {w : Sheet} {G c ρ a x : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (hx : 0 ≤ x) (hw : w.Fits c ρ)
    (hs : (1 + x) * (w.B₂ + w.μ) ≤ w.q) (hm : w.Solid) (h : w.Scale G a) : a ≤ top / (1 + x) * (c * √(G * ρ)) := by
  obtain ⟨hN, hτ, hV, hB, hμ, hb, hac⟩ := hw.pos
  have hx1 : 0 < 1 + x := by linarith
  have hr : 0 < √(1 + x) := Real.sqrt_pos.2 hx1
  have key := kappa_ceiling (w := { w with q := w.q / (1 + x), V := w.V / (1 + x) }) (a := √(1 + x) * a) hG hc hρ
    ⟨⟨hN, hτ, by positivity, hB, hμ, hb, hac⟩, hw.iso, by have := hw.heat; simp only; rw [div_mul_eq_mul_div, this, mul_div_assoc], hw.lattice⟩
    (by unfold Sheet.Sound; simp only; rw [le_div_iff₀ hx1]; linarith) hm
    (by unfold Sheet.Scale at h ⊢; simp only; rw [mul_pow, Real.sq_sqrt hx1.le, h]; field_simp)
  rw [div_mul_eq_mul_div, le_div_iff₀ hr]; linarith

theorem half_stops_WRONG {w : Sheet} {G c ρ x : ℝ} (hG : 0 < G) (hc : 0 < c) (hρ : 0 < ρ) (hx : 0 ≤ x) (hw : w.Fits c ρ)
    (hs : (1 + x) * (w.B₂ + w.μ) ≤ w.q) (hm : w.Solid) (h : w.Scale G (1 / 2 * (c * √(G * ρ)))) : x ≤ 1 / 10 := by
  have hq : 0 < c * √(G * ρ) := by positivity
  have h1 := le_of_mul_le_mul_right (ceiling_under_pull hG hc hρ hx hw hs hm h) hq
  have hx1 : 0 < 1 + x := by linarith
  have h2 : (1 / 2 : ℝ) ^ 2 ≤ (top / √(1 + x)) ^ 2 := pow_le_pow_left₀ (by norm_num) h1 2
  rw [div_pow top (√(1 + x)) 2, top_sq, Real.sq_sqrt hx1.le, le_div_iff₀ hx1] at h2
  have e : 1 / (2 * √3) = 2 / √3 / 4 := by field_simp; norm_num
  rw [e] at h2; linarith

theorem no_sheet_for_every_pull_WRONG {w : Sheet} {c ρ : ℝ} (hw : w.Fits c ρ) : ¬ ∀ x, 0 ≤ x → x ≤ 1 / 10 → (1 + x) * (w.B₂ + w.μ) ≤ w.q := by
  obtain ⟨-, -, -, hB, hμ, -, -⟩ := hw.pos
  intro h
  have hS : 0 < w.B₂ + w.μ := by linarith [hw.iso]
  have h0 := h 0 le_rfl
  have h1 := h (w.q / (w.B₂ + w.μ)) (div_nonneg (by linarith) hS.le)
  have e : (1 + w.q / (w.B₂ + w.μ)) * (w.B₂ + w.μ) = w.B₂ + w.μ + w.q := by field_simp
  rw [e] at h1; linarith

theorem grains_law_WRONG {N s τ a g : ℝ} (hs : 0 < s) (hτ : 0 < τ) (ha : 0 < a) (hg : 0 ≤ g) :
    grainEnergy N s τ (a + g) - grainEnergy N s τ a - g * deriv (fun t => grainEnergy N s τ (a + t)) 0 = -(2 * (N * s * τ * (g / a - log (1 + g / a)))) := by
  have h1 : HasDerivAt (fun t : ℝ => N * s * τ * (log (a + t) - log τ) - N * τ * log (Gamma s)) (N * s * τ * (1 / (a + 0))) 0 :=
    ((((((hasDerivAt_id (0:ℝ)).const_add a).log (by simpa using ha.ne')).sub_const _).const_mul (N * s * τ))).sub_const _
  have h2 : (fun t => grainEnergy N s τ (a + t)) =ᶠ[𝓝 0] fun t => N * s * τ * (log (a + t) - log τ) - N * τ * log (Gamma s) := by
    filter_upwards [lt_mem_nhds (show -a < 0 by linarith)] with t ht
    exact grainEnergy_eq hs hτ (by linarith)
  rw [(h1.congr_of_eventuallyEq h2).deriv, grainEnergy_eq hs hτ (by linarith), grainEnergy_eq hs hτ ha]
  have e : 1 + g / a = (a + g) / a := by field_simp
  rw [e, log_div (by linarith) ha.ne', add_zero]; ring

theorem grain_height_WRONG {s τ w : ℝ} (hs : 0 < s) (hτ : 0 < τ) (hw : 0 < w) :
    (∫ M in Ioi (0:ℝ), M ^ (s + 1 - 1) * exp (-(w / τ * M))) / (∫ M in Ioi (0:ℝ), M ^ (s - 1) * exp (-(w / τ * M))) = 2 * s * τ / w := by
  have hg := Gamma_pos_of_pos hs
  rw [grain_sum hs hτ hw, grain_sum (by linarith) hτ hw, Gamma_add_one hs.ne', rpow_add (by positivity), rpow_one]
  have : (1 / (w / τ)) ^ s ≠ 0 := (rpow_pos_of_pos (by positivity) s).ne'
  field_simp

theorem least_hold_WRONG {G n q : ℝ} (hG : 0 < G) (hn : 0 < n) (hq : 0 < q) :
    IsLeast {B | ∃ w, 0 < w ∧ Held G n q B 0 w} (√(4 * π * G * (n * q))) := by
  have hp := pi_pos
  set C := 4 * π * G * (n * q) with hC
  have hC0 : 0 < C := by positivity
  have s2 : √C ^ 2 = C := Real.sq_sqrt hC0.le
  have s0 : 0 < √C := Real.sqrt_pos.2 hC0
  constructor
  · refine ⟨√C, s0, ?_⟩; unfold Held
    have : 4 * π * G * (n * (q / √C)) = C / √C := by rw [hC]; ring
    rw [this]; have : C / √C = √C := by rw [div_eq_iff s0.ne', ← s2]; simp [sq]
    rw [this]; ring
  · rintro B ⟨w, hw, h⟩; unfold Held at h
    have e : 4 * π * G * (n * (q / w)) = C / w := by rw [hC]; ring
    rw [e] at h
    have : B * w = w ^ 2 + C := by field_simp at h; linarith
    have h3 : 0 ≤ (w - √C) ^ 2 := sq_nonneg _
    have h4 : 2 * √C * w ≤ B * w := by nlinarith
    exact le_of_mul_le_mul_right h4 hw

theorem edge_half_WRONG {G n q B : ℝ} (hG : 0 < G) (hn : 0 < n) (hq : 0 < q) (h : IsLeast {B | ∃ w, 0 < w ∧ Held G n q B 0 w} B) :
    B ^ 2 = 4 * π * G * (n * q) ∧ (∀ w, 0 < w → (Held G n q B 0 w ↔ w = B / 2)) ∧
      ∀ g gN, 0 ≤ g → (Held G n q B gN (B / 2 + g) ↔ g ^ 2 / (B / 2 + g) = gN) := by
  have hp := pi_pos
  have hC0 : 0 < 4 * π * G * (n * q) := by positivity
  have e := h.unique (least_hold hG hn hq)
  have s2 := Real.sq_sqrt hC0.le
  have s0 := Real.sqrt_pos.2 hC0
  have hb : B / 2 = √(4 * π * G * (n * q)) := by rw [e]; ring
  have hsq : (B / 2) ^ 2 = 4 * π * G * (n * q) := by rw [hb, s2]
  have hB : 0 < B / 2 := by rw [hb]; exact s0
  have r : ∀ w, 4 * π * G * (n * (q / w)) = (B / 2) ^ 2 / w := fun w => by rw [hsq]; ring
  refine ⟨hsq, fun w hw => ?_, fun g gN hg => ?_⟩
  · unfold Held; rw [r]; constructor
    · intro h1; have h2 : (w - B / 2) ^ 2 = 0 := by field_simp at h1; nlinarith
      have := pow_eq_zero_iff two_ne_zero |>.1 h2; linarith
    · intro h1; subst h1; field_simp; ring
  · have hw : 0 < B / 2 + g := by linarith
    unfold Held; rw [r, div_eq_iff hw.ne']; constructor
    · intro h1; have h2 := congrArg (· * (B / 2 + g)) h1; simp only [sub_mul, div_mul_cancel₀ _ hw.ne'] at h2; nlinarith
    · intro h1; rw [eq_sub_iff_add_eq, ← eq_sub_iff_add_eq', div_eq_iff hw.ne']; nlinarith

theorem grain_chain_WRONG {N : ℕ} {G c ħ k ρ H T a₀ B₁ B₂ μ u₁ u₂ v₁ v₂ : ℝ} {extra : ℝ → ℝ}
    (hG : 0 < G) (hc : 0 < c) (hh : 0 < ħ) (hk : 0 < k) (hH : 0 < H) (ha : 0 < a₀) (hN : 0 < N)
    (hF : H ^ 2 = 8 * π * G * ρ / 3) (hT : T = ħ * H / (2 * π * k))
    (law : ∀ g, 0 ≤ g → extra g = (grainEnergy N 1 (k * T) (a₀ + g) - grainEnergy N 1 (k * T) a₀
      - g * deriv (fun t => grainEnergy N 1 (k * T) (a₀ + t)) 0) / (4 / 3 * π * (c / H) ^ 3))
    (edge : IsLeast {B | ∃ w, 0 < w ∧ Held G (N / (4 / 3 * π * (c / H) ^ 3)) (k * T) B 0 w} (2 * a₀))
    (cover : N * |u₁ * v₂ - u₂ * v₁| = 4 * π * (c / H) ^ 2) (hu : 0 < u₁ ^ 2 + u₂ ^ 2)
    (short : ∀ m n : ℤ, (m ≠ 0 ∨ n ≠ 0) → u₁ ^ 2 + u₂ ^ 2 ≤ (m * u₁ + n * v₁) ^ 2 + (m * u₂ + n * v₂) ^ 2)
    (hB : 0 < B₁) (hμ : 0 < μ) (iso : B₁ ≤ B₂) (sound : B₂ + μ ≤ T * (k * c ^ 3 / (4 * G * ħ)))
    (solid : IntegrableOn (fun r : ℝ => r ^ 3 * exp (-(2 * (young B₁ μ * √(u₁ ^ 2 + u₂ ^ 2) ^ 2 / (8 * π)) * log r / (k * T)))) (Ioi 1)) :
    a₀ ≤ 1 / 10 * (c * √(G * ρ)) ∧
      ∀ g, 0 < g → HasDerivAt (fun g => g ^ 2 / (8 * π * G) + extra g) (g ^ 2 / (a₀ + g) / (4 * π * G)) g := by
  have hp := pi_pos
  have hT0 : 0 < T := by rw [hT]; positivity
  have hτ : 0 < k * T := by positivity
  have hN' : (0:ℝ) < N := by exact_mod_cast hN
  refine chain_core hG hc hh hk hH ha hN hF hT (fun g hg => ?_) ?_ cover hu short hB hμ iso sound solid
  · rw [law g hg, grains_law one_pos hτ ha hg]; unfold energy; ring
  · have e := (edge_half hG (by positivity) hτ edge).1
    rw [mul_div_cancel_left₀ _ (two_ne_zero)] at e; rw [e]; ring

theorem too_slow_WRONG {G a g r t : ℝ} (hG : 0 < G) (ha : 0 < a) (hg : 0 < g) (hr : 0 < r)
    (move : (g - g ^ 2 / (a + g)) / (4 * π * G) ≤ r * (g * t ^ 2 / 2)) : 4 * a / ((a + g) * (4 * π * G * r)) ≤ t ^ 2 := by
  have hp := pi_pos; have hag : 0 < a + g := by linarith
  have e : (g - g ^ 2 / (a + g)) / (4 * π * G) = g * (2 * a / ((a + g) * (4 * π * G * r))) * (r / 2) := by field_simp; ring
  rw [e] at move
  have h1 : g * (2 * a / ((a + g) * (4 * π * G * r))) * (r / 2) ≤ g * t ^ 2 * (r / 2) := by linarith
  exact le_of_mul_le_mul_left (le_of_mul_le_mul_right h1 (by positivity)) hg

/-! ## Each refutation refutes exactly its twin -/

example : ¬ type_of% @stiffen_WRONG.{0} := stiffen_false
example : ¬ type_of% @sheet_law_WRONG.{0} := sheet_law_false
example : ¬ type_of% @weak_pull_WRONG := weak_pull_false
example : ¬ type_of% @scale_fixed_WRONG := scale_fixed_false
example : ¬ type_of% @field_law_WRONG := field_law_false
example : ¬ type_of% @horizon_heat_WRONG := horizon_heat_false
example : ¬ type_of% @young_le_WRONG := young_le_false
example : ¬ type_of% @young_mono_WRONG := young_mono_false
example : ¬ type_of% @entropy_per_step_WRONG := entropy_per_step_false
example : ¬ type_of% @defect_stress_WRONG := defect_stress_false
example : ¬ type_of% @defect_balance_WRONG := defect_balance_false
example : ¬ type_of% @defect_gap_WRONG := defect_gap_false
example : ¬ type_of% @defect_energy_WRONG := defect_energy_false
example : ¬ type_of% @pair_bound_WRONG := pair_bound_false
example : ¬ type_of% @lattice_shape_WRONG := lattice_shape_false
example : ¬ type_of% @triangular_shape_WRONG := triangular_shape_false
example : ¬ type_of% @kappa_ceiling_WRONG := kappa_ceiling_false
example : ¬ type_of% @kappa_exact_WRONG := kappa_exact_false
example : ¬ type_of% @kappa_half_WRONG := kappa_half_false
example : ¬ type_of% @kappa_triangular_WRONG := kappa_triangular_false
example : ¬ type_of% @kappa_springs_WRONG := kappa_springs_false
example : ¬ type_of% @kappa_values_WRONG := kappa_values_false
example : ¬ type_of% @every_smaller_value_WRONG := every_smaller_value_false
example : ¬ type_of% @no_ceiling_without_sound_WRONG := no_ceiling_without_sound_false
example : ¬ type_of% @no_ceiling_without_melting_WRONG := no_ceiling_without_melting_false
example : ¬ type_of% @sites_per_cell_WRONG := sites_per_cell_false
example : ¬ type_of% @full_chain_WRONG.{0} := full_chain_false
example : ¬ type_of% @ceiling_under_pull_WRONG := ceiling_under_pull_false
example : ¬ type_of% @half_stops_WRONG := half_stops_false
example : ¬ type_of% @no_sheet_for_every_pull_WRONG := no_sheet_for_every_pull_false
example : ¬ type_of% @grains_law_WRONG := grains_law_false
example : ¬ type_of% @grain_height_WRONG := grain_height_false
example : ¬ type_of% @least_hold_WRONG := least_hold_false
example : ¬ type_of% @edge_half_WRONG := edge_half_false
example : ¬ type_of% @grain_chain_WRONG := grain_chain_false
example : ¬ type_of% @too_slow_WRONG := too_slow_false

end HCM1
