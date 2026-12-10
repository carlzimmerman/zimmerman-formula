import FPC1_CLOSED
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.Calculus.MeanValue

/-!
# FPC1 addendum A9 ("EX") — the static spherical solution constructed from the density

Lane FPC1, addendum A9 (criteria `FROZEN_CRITERIA_A9.md`). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED. No footing is used by the construction (the
joint witness is stated per footing, never pooled). The cold component is cold dark energy.

The closed chain (`FPC1Closed.ClosedPremises`) takes the spherical solution as EXISTENCE premises: `S : SphData A`,
`M_pos`, `ρ_nonneg`. With the cold term absent (mu_K = 0) the solution is CONSTRUCTED here from the density:

    M(r) = M0 + int_0^r 4 pi s^2 rho(s) ds,  g_N = (K/(4 pi)) M/r^2,  g = (g_N + sqrt(g_N^2 + 4 a0 g_N))/2,
    phi(r) = int_1^r g(s) ds,

with M0 >= 0 a central point mass (M0 = 0 is the target's M(r) = int_0^r; it is kept as a parameter because E4 needs
it as a counterexample). The Euler-Lagrange expression is A5's own `ELsph` / `AQUALsph`, never redefined.

* E1 `root`, `E1_inversion`, `E1_existsUnique`, `root_eq_nuB` (via FPC1 `T1_cap_iff_law`, `T1_cap_nu`).
* E2 `Menc_hasDeriv`, `phiOf_hasDeriv`, `E2_aqual`, `E2_EL` (and `E2_construction`, the target as stated).
* E3 `sphOf` (A5's `SphData` built), `sph_exists` (M0 = 0, hypothesis `SuppAtZero`), `sph_exists_M0`;
  the hypothesis: `gpos_iff_supp` (necessary and sufficient for g > 0 in the construction with M0 = 0),
  `M_pos_of_sph` (positive enclosed mass is forced for EVERY SphData with the cold term absent).
* E4 `E4_unique` (needs equal central mass, `Tendsto (S1.M - S2.M) (𝓝[>] 0) (𝓝 0)`), and `E4_needs_central_mass`
  (without it uniqueness is false: rho = 1 with M0 = 0 and M0 = 1).
* E5 `closedPremises_of_density`, `closedPremises_of_density_fp`, `closed_chain_of_density`,
  `closed_chain_of_density_fp`, witness `one_in_class`, `closed_of_density_consistent`.
-/

open Filter Topology Real Set MeasureTheory

namespace FPC1A9

open DRV1 FPC1 FPC1A5

/-! ## E1: the algebraic inversion -/

/-- the non-negative root of g^2 = gN (a0 + g) -/
noncomputable def root (a0 x : ℝ) : ℝ := (x + Real.sqrt (x ^ 2 + 4 * a0 * x)) / 2

/-- the other root of the same quadratic -/
noncomputable def rootMinus (a0 x : ℝ) : ℝ := (x - Real.sqrt (x ^ 2 + 4 * a0 * x)) / 2

theorem disc_nonneg {a0 x : ℝ} (ha : 0 < a0) (hx : 0 ≤ x) : 0 ≤ x ^ 2 + 4 * a0 * x := by positivity

theorem root_nonneg {a0 x : ℝ} (hx : 0 ≤ x) : 0 ≤ root a0 x := by
  unfold root; have := Real.sqrt_nonneg (x ^ 2 + 4 * a0 * x); positivity

theorem root_pos {a0 x : ℝ} (hx : 0 < x) : 0 < root a0 x := by
  unfold root; have := Real.sqrt_nonneg (x ^ 2 + 4 * a0 * x); linarith

theorem root_zero (a0 : ℝ) : root a0 0 = 0 := by simp [root]

/-- the quadratic: root^2 = x (a0 + root) -/
theorem root_quad {a0 x : ℝ} (ha : 0 < a0) (hx : 0 ≤ x) : root a0 x ^ 2 = x * (a0 + root a0 x) := by
  unfold root
  have hs := Real.sq_sqrt (disc_nonneg ha hx)
  linear_combination hs / 4

/-- root solves g^2/(a0 + g) = x -/
theorem root_solves {a0 x : ℝ} (ha : 0 < a0) (hx : 0 ≤ x) : root a0 x ^ 2 / (a0 + root a0 x) = x := by
  have h1 : 0 < a0 + root a0 x := by have := root_nonneg (a0 := a0) hx; linarith
  rw [div_eq_iff h1.ne', root_quad ha hx]

/-- E1: for a0 > 0 and gN >= 0, g = root is a non-negative solution and the only one -/
theorem E1_inversion {a0 x : ℝ} (ha : 0 < a0) (hx : 0 ≤ x) :
    0 ≤ root a0 x ∧ root a0 x ^ 2 / (a0 + root a0 x) = x ∧
      ∀ g : ℝ, 0 ≤ g → g ^ 2 / (a0 + g) = x → g = root a0 x := by
  refine ⟨root_nonneg hx, root_solves ha hx, ?_⟩
  intro g hg h
  have hag : 0 < a0 + g := by linarith
  rw [div_eq_iff hag.ne'] at h
  set s := Real.sqrt (x ^ 2 + 4 * a0 * x) with hs_def
  have hs := Real.sq_sqrt (disc_nonneg ha hx)
  rw [← hs_def] at hs
  have hs0 : 0 ≤ s := Real.sqrt_nonneg _
  have hfac : (g - (x + s) / 2) * (g - (x - s) / 2) = 0 := by linear_combination h - hs / 4
  rcases mul_eq_zero.1 hfac with h1 | h1
  · unfold root; rw [← hs_def]; linarith
  · -- g = (x - s)/2 <= 0, so g = 0, hence x a0 = 0, x = 0
    have hxs : x ≤ s := by nlinarith
    have hg0 : g = 0 := by linarith
    rw [hg0] at h
    have hx0 : x = 0 := by nlinarith
    rw [hg0, hx0, root_zero]

/-- E1 as unique existence on [0, inf) -/
theorem E1_existsUnique {a0 x : ℝ} (ha : 0 < a0) (hx : 0 ≤ x) :
    ∃! g : ℝ, 0 ≤ g ∧ g ^ 2 / (a0 + g) = x :=
  ⟨root a0 x, ⟨root_nonneg hx, root_solves ha hx⟩, fun g ⟨hg, h⟩ => (E1_inversion ha hx).2.2 g hg h⟩

/-- E1: for gN > 0 the root is nuB(gN/a0) gN (FPC1 T1: the law gives the cap identity, the cap identity gives nu) -/
theorem root_eq_nuB {a0 x : ℝ} (ha : 0 < a0) (hx : 0 < x) : root a0 x = nuB (x / a0) * x :=
  T1_cap_nu (root_pos hx) ha ((T1_cap_iff_law (root_pos hx) ha).2 (root_solves ha hx.le).symm)

/-- the other root is negative for x > 0 -/
theorem rootMinus_neg {a0 x : ℝ} (ha : 0 < a0) (hx : 0 < x) : rootMinus a0 x < 0 := by
  unfold rootMinus
  have hs := Real.sq_sqrt (disc_nonneg ha hx.le)
  have hs0 := Real.sqrt_nonneg (x ^ 2 + 4 * a0 * x)
  have : x < Real.sqrt (x ^ 2 + 4 * a0 * x) := by nlinarith [mul_pos ha hx]
  linarith

theorem root_continuous (a0 : ℝ) : Continuous (root a0) := by unfold root; fun_prop

theorem root_differentiableAt {a0 x : ℝ} (ha : 0 < a0) (hx : 0 < x) : DifferentiableAt ℝ (root a0) x := by
  unfold root
  have hd : x ^ 2 + 4 * a0 * x ≠ 0 := by positivity
  have h1 : DifferentiableAt ℝ (fun y : ℝ => y ^ 2 + 4 * a0 * y) x := by fun_prop
  exact ((differentiableAt_id.add (h1.sqrt hd)).div_const 2)

/-- on g >= 0, muB(g/a0) g = g^2/(a0 + g) -/
theorem muB_mul_eq {a0 g : ℝ} (ha : 0 < a0) (hg : 0 ≤ g) : muB (g / a0) * g = g ^ 2 / (a0 + g) := by
  unfold muB
  have : 0 < a0 + g := by linarith
  field_simp

/-! ## E2: the construction by two quadratures and the inversion -/

/-- enclosed mass with central point mass M0: M(r) = M0 + int_0^r 4 pi s^2 rho(s) ds -/
noncomputable def Menc (M0 : ℝ) (ρ : ℝ → ℝ) (r : ℝ) : ℝ := M0 + ∫ s in (0 : ℝ)..r, 4 * π * s ^ 2 * ρ s

/-- Newtonian field g_N = (K/(4 pi)) M/r^2 (G = K/(4 pi), A5's `SphData.newton` form) -/
noncomputable def gNof (K M0 : ℝ) (ρ : ℝ → ℝ) (r : ℝ) : ℝ := K / (4 * π) * Menc M0 ρ r / r ^ 2

/-- the field g = root(g_N) -/
noncomputable def gof (a0 K M0 : ℝ) (ρ : ℝ → ℝ) (r : ℝ) : ℝ := root a0 (gNof K M0 ρ r)

/-- the potential phi(r) = int_1^r g(s) ds -/
noncomputable def phiOf (a0 K M0 : ℝ) (ρ : ℝ → ℝ) (r : ℝ) : ℝ := ∫ s in (1 : ℝ)..r, gof a0 K M0 ρ s

theorem Menc_zero_def (ρ : ℝ → ℝ) (r : ℝ) : Menc 0 ρ r = ∫ s in (0 : ℝ)..r, 4 * π * s ^ 2 * ρ s := by
  simp [Menc]

theorem Menc_at_zero (M0 : ℝ) (ρ : ℝ → ℝ) : Menc M0 ρ 0 = M0 := by simp [Menc]

/-- E2: M' = 4 pi r^2 rho (every r; continuity of rho is used here) -/
theorem Menc_hasDeriv {ρ : ℝ → ℝ} (hc : Continuous ρ) (M0 r : ℝ) :
    HasDerivAt (Menc M0 ρ) (4 * π * r ^ 2 * ρ r) r := by
  have hf : Continuous (fun s : ℝ => 4 * π * s ^ 2 * ρ s) := by fun_prop
  exact ((hf.integral_hasStrictDerivAt 0 r).hasDerivAt).const_add M0

theorem Menc_continuous {ρ : ℝ → ℝ} (hc : Continuous ρ) (M0 : ℝ) : Continuous (Menc M0 ρ) :=
  continuous_iff_continuousAt.2 fun r => (Menc_hasDeriv hc M0 r).continuousAt

theorem Menc_nonneg {ρ : ℝ → ℝ} {M0 r : ℝ} (hM0 : 0 ≤ M0) (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) (hr : 0 ≤ r) :
    0 ≤ Menc M0 ρ r := by
  unfold Menc
  have : 0 ≤ ∫ s in (0 : ℝ)..r, 4 * π * s ^ 2 * ρ s :=
    intervalIntegral.integral_nonneg hr (fun u hu => by have := hnn u hu.1; positivity)
  linarith

theorem gNof_nonneg {ρ : ℝ → ℝ} {K M0 r : ℝ} (hK : 0 < K) (hM0 : 0 ≤ M0) (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s)
    (hr : 0 ≤ r) : 0 ≤ gNof K M0 ρ r := by
  unfold gNof
  have := Menc_nonneg hM0 hnn hr
  have := Real.pi_pos
  positivity

theorem gNof_differentiableAt {ρ : ℝ → ℝ} (hc : Continuous ρ) (K M0 : ℝ) {r : ℝ} (hr : r ≠ 0) :
    DifferentiableAt ℝ (gNof K M0 ρ) r := by
  unfold gNof
  exact (((Menc_hasDeriv hc M0 r).differentiableAt).const_mul _).div (differentiableAt_pow 2) (pow_ne_zero 2 hr)

theorem gof_continuousOn {ρ : ℝ → ℝ} (hc : Continuous ρ) (a0 K M0 : ℝ) :
    ContinuousOn (gof a0 K M0 ρ) (Ioi 0) := by
  intro r hr
  exact ((root_continuous a0).continuousAt.comp
    (gNof_differentiableAt hc K M0 (ne_of_gt hr)).continuousAt).continuousWithinAt

/-- E2: phi' = g at every r > 0 -/
theorem phiOf_hasDeriv {ρ : ℝ → ℝ} (hc : Continuous ρ) (a0 K M0 : ℝ) {r : ℝ} (hr : 0 < r) :
    HasDerivAt (phiOf a0 K M0 ρ) (gof a0 K M0 ρ r) r := by
  have hcont := gof_continuousOn hc a0 K M0
  have hsub : uIcc 1 r ⊆ Ioi (0 : ℝ) := by
    intro x hx
    rw [mem_uIcc] at hx
    show 0 < x
    rcases hx with ⟨h1, _⟩ | ⟨h1, _⟩ <;> linarith
  exact intervalIntegral.integral_hasDerivAt_right ((hcont.mono hsub).intervalIntegrable)
    (hcont.stronglyMeasurableAtFilter isOpen_Ioi r hr) (hcont.continuousAt (Ioi_mem_nhds hr))

theorem deriv_phiOf {ρ : ℝ → ℝ} (hc : Continuous ρ) (a0 K M0 : ℝ) {r : ℝ} (hr : 0 < r) :
    deriv (phiOf a0 K M0 ρ) r = gof a0 K M0 ρ r := (phiOf_hasDeriv hc a0 K M0 hr).deriv

/-- the flux of the constructed field equals (K/(4 pi)) M on r > 0 -/
theorem flux_eq {ρ : ℝ → ℝ} (hc : Continuous ρ) {a0 K M0 : ℝ} (ha : 0 < a0) (hK : 0 < K) (hM0 : 0 ≤ M0)
    (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) {s : ℝ} (hs : 0 < s) :
    s ^ 2 * (muB (|deriv (phiOf a0 K M0 ρ) s| / a0) * deriv (phiOf a0 K M0 ρ) s)
      = K / (4 * π) * Menc M0 ρ s := by
  have hgN := gNof_nonneg hK hM0 hnn hs.le (ρ := ρ)
  rw [deriv_phiOf hc a0 K M0 hs]
  unfold gof
  rw [abs_of_nonneg (root_nonneg hgN), muB_mul_eq ha (root_nonneg hgN), root_solves ha hgN]
  unfold gNof
  have : s ≠ 0 := hs.ne'
  field_simp

/-- E2: A5's own AQUAL equation (r^2 measure, muB) for the constructed phi, at every r > 0 -/
theorem E2_aqual {ρ : ℝ → ℝ} (hc : Continuous ρ) {a0 K M0 : ℝ} (ha : 0 < a0) (hK : 0 < K) (hM0 : 0 ≤ M0)
    (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) {r : ℝ} (hr : 0 < r) : AQUALsph a0 K ρ (phiOf a0 K M0 ρ) r := by
  unfold AQUALsph
  have heq : (fun s => s ^ 2 * (muB (|deriv (phiOf a0 K M0 ρ) s| / a0) * deriv (phiOf a0 K M0 ρ) s))
      =ᶠ[𝓝 r] fun s => K / (4 * π) * Menc M0 ρ s := by
    filter_upwards [Ioi_mem_nhds hr] with s hs
    exact flux_eq hc ha hK hM0 hnn hs
  rw [heq.deriv_eq, ((Menc_hasDeriv hc M0 r).const_mul (K / (4 * π))).deriv]
  have := Real.pi_pos
  field_simp

/-- E2: A5's own spherical Euler-Lagrange expression of L_static with mu_K = 0 vanishes (every C, Lambda) -/
theorem E2_EL {ρ : ℝ → ℝ} (hc : Continuous ρ) {a0 K M0 : ℝ} (ha : 0 < a0) (hK : 0 < K) (hM0 : 0 ≤ M0)
    (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) (C Λ : ℝ) {r : ℝ} (hr : 0 < r) :
    ELsph a0 K 0 C Λ ρ (phiOf a0 K M0 ρ) r = 0 := by
  rw [ELsph_iff ha hK]
  have h := E2_aqual hc ha hK hM0 hnn hr
  unfold AQUALsph at h
  rw [h]; ring

/-- E2 as stated in the criteria (M(r) = int_0^r, K = 4 pi G): M' = 4 pi r^2 rho, phi' = g, and A5's
    d/dr[r^2 muB(|phi'|/a0) phi'] = K r^2 rho (with its EL form), at every r > 0 -/
theorem E2_construction {ρ : ℝ → ℝ} (hc : Continuous ρ) (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) {a0 G : ℝ} (ha : 0 < a0)
    (hG : 0 < G) (C Λ : ℝ) {r : ℝ} (hr : 0 < r) :
    HasDerivAt (fun t => ∫ s in (0 : ℝ)..t, 4 * π * s ^ 2 * ρ s) (4 * π * r ^ 2 * ρ r) r ∧
    gNof (4 * π * G) 0 ρ r = G * (∫ s in (0 : ℝ)..r, 4 * π * s ^ 2 * ρ s) / r ^ 2 ∧
    HasDerivAt (phiOf a0 (4 * π * G) 0 ρ) (root a0 (gNof (4 * π * G) 0 ρ r)) r ∧
    deriv (fun s => s ^ 2 * (muB (|deriv (phiOf a0 (4 * π * G) 0 ρ) s| / a0) * deriv (phiOf a0 (4 * π * G) 0 ρ) s)) r
      = 4 * π * G * (r ^ 2 * ρ r) ∧
    ELsph a0 (4 * π * G) 0 C Λ ρ (phiOf a0 (4 * π * G) 0 ρ) r = 0 := by
  have hK : 0 < 4 * π * G := by have := Real.pi_pos; positivity
  have hM : (fun t => ∫ s in (0 : ℝ)..t, 4 * π * s ^ 2 * ρ s) = Menc 0 ρ := by
    funext t; rw [Menc_zero_def]
  refine ⟨hM ▸ Menc_hasDeriv hc 0 r, ?_, phiOf_hasDeriv hc a0 _ 0 hr, E2_aqual hc ha hK le_rfl hnn hr,
    E2_EL hc ha hK le_rfl hnn C Λ hr⟩
  unfold gNof; rw [Menc_zero_def]
  have := Real.pi_pos
  field_simp

/-! ## E3: A5's `SphData` built -/

/-- the hypothesis named for g > 0 at M0 = 0: every ball around the centre contains a point of positive density -/
def SuppAtZero (ρ : ℝ → ℝ) : Prop := ∀ r, 0 < r → ∃ s ∈ Ioo 0 r, 0 < ρ s

theorem Menc_mono {ρ : ℝ → ℝ} (hc : Continuous ρ) (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) (M0 : ℝ) :
    MonotoneOn (Menc M0 ρ) (Ici 0) := by
  refine monotoneOn_of_deriv_nonneg (convex_Ici 0) (Menc_continuous hc M0).continuousOn
    (fun x _ => (Menc_hasDeriv hc M0 x).differentiableAt.differentiableWithinAt) ?_
  intro x hx
  rw [interior_Ici] at hx
  rw [(Menc_hasDeriv hc M0 x).deriv]
  have := hnn x (le_of_lt hx); have := Real.pi_pos; positivity

/-- sufficiency: M0 > 0 or `SuppAtZero` gives M > 0 at every r > 0 -/
theorem Menc_pos {ρ : ℝ → ℝ} (hc : Continuous ρ) (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) {M0 : ℝ} (hM0 : 0 ≤ M0)
    (hpos : 0 < M0 ∨ SuppAtZero ρ) {r : ℝ} (hr : 0 < r) : 0 < Menc M0 ρ r := by
  have hmono := Menc_mono hc hnn M0
  rcases hpos with h0 | hsupp
  · have := hmono ((mem_Ici.2 le_rfl)) (mem_Ici.2 hr.le) hr.le
    rw [Menc_at_zero] at this; linarith
  · by_contra hle
    have hle := not_lt.1 hle
    obtain ⟨s, hs, hρs⟩ := hsupp r hr
    have hz : ∀ t ∈ Ioo (0 : ℝ) r, Menc M0 ρ t = M0 := by
      intro t ht
      have h1 := hmono ((mem_Ici.2 le_rfl)) (mem_Ici.2 ht.1.le) ht.1.le
      have h2 := hmono (mem_Ici.2 ht.1.le) (mem_Ici.2 hr.le) ht.2.le
      rw [Menc_at_zero] at h1
      have h3 := Menc_at_zero M0 ρ
      have h4 := hmono ((mem_Ici.2 le_rfl)) (mem_Ici.2 hr.le) hr.le
      rw [h3] at h4
      linarith
    have heq : Menc M0 ρ =ᶠ[𝓝 s] fun _ => M0 := by
      filter_upwards [Ioo_mem_nhds hs.1 hs.2] with t ht using hz t ht
    have hd0 : HasDerivAt (Menc M0 ρ) 0 s := (hasDerivAt_const s M0).congr_of_eventuallyEq heq
    have hu := (Menc_hasDeriv hc M0 s).unique hd0
    have : 0 < 4 * π * s ^ 2 * ρ s := by have := hs.1; have := Real.pi_pos; positivity
    linarith

/-- necessity (M0 = 0): positive enclosed mass at every r > 0 iff `SuppAtZero` -/
theorem Menc_pos_iff {ρ : ℝ → ℝ} (hc : Continuous ρ) (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) :
    (∀ r, 0 < r → 0 < Menc 0 ρ r) ↔ SuppAtZero ρ := by
  constructor
  · intro h r hr
    by_contra hno
    simp only [not_exists, not_and, not_lt] at hno
    have hz : ∀ x ∈ Icc (0 : ℝ) r, Menc 0 ρ x = Menc 0 ρ 0 := by
      refine constant_of_has_deriv_right_zero (Menc_continuous hc 0).continuousOn ?_
      intro x hx
      have hd := Menc_hasDeriv hc 0 x
      have h0 : 4 * π * x ^ 2 * ρ x = 0 := by
        rcases eq_or_lt_of_le hx.1 with hx0 | hx0
        · rw [← hx0]; ring
        · have := le_antisymm (hno x ⟨hx0, hx.2⟩) (hnn x hx0.le); rw [this]; ring
      rw [h0] at hd
      exact hd.hasDerivWithinAt
    have := hz r ⟨hr.le, le_rfl⟩
    rw [Menc_at_zero] at this
    have := h r hr
    linarith
  · intro hs r hr
    exact Menc_pos hc hnn le_rfl (Or.inr hs) hr

/-- necessity in the construction: g > 0 at every r > 0 iff `SuppAtZero` (M0 = 0) -/
theorem gpos_iff_supp {ρ : ℝ → ℝ} (hc : Continuous ρ) (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) {a0 K : ℝ} (hK : 0 < K) : (∀ r, 0 < r → 0 < deriv (phiOf a0 K 0 ρ) r) ↔ SuppAtZero ρ := by
  rw [← Menc_pos_iff hc hnn]
  constructor
  · intro h r hr
    have hg := h r hr
    rw [deriv_phiOf hc a0 K 0 hr] at hg
    unfold gof at hg
    have hgN := gNof_nonneg hK le_rfl hnn hr.le (ρ := ρ)
    rcases eq_or_lt_of_le hgN with h0 | h0
    · rw [← h0, root_zero] at hg; exact absurd hg (lt_irrefl 0)
    · unfold gNof at h0
      have hpi := Real.pi_pos
      have h1 : 0 < K / (4 * π) * Menc 0 ρ r := by
        have := mul_pos h0 (by positivity : (0 : ℝ) < r ^ 2)
        rwa [div_mul_cancel₀ _ (by positivity : r ^ 2 ≠ 0)] at this
      exact pos_of_mul_pos_right h1 (by positivity)
  · intro h r hr
    rw [deriv_phiOf hc a0 K 0 hr]
    apply root_pos
    unfold gNof
    have := h r hr; have := Real.pi_pos
    positivity

/-- for EVERY SphData with the cold term absent, the enclosed mass is positive on r > 0 (from A5's `L5_link`):
    positivity of M is forced by `SphData` itself; at M0 = 0 the construction needs exactly `SuppAtZero` -/
theorem M_pos_of_sph (A : ActionStatic) (S : SphData A) (hc : ColdTermAbsent A S.φ (Ioi 0)) :
    ∀ r, 0 < r → 0 < S.M r := by
  intro r hr
  have hl := ((L5_link A S hc).2 r hr).2.1
  have hg := S.g_pos r hr
  have ha := A.a0_pos
  have hgN : 0 < S.gN r := by rw [hl]; positivity
  rw [S.newton r hr.ne'] at hgN
  have hpi := Real.pi_pos
  have hK := A.K_pos
  have h1 : 0 < A.K / (4 * π) * S.M r := by
    have := mul_pos hgN (by positivity : (0 : ℝ) < r ^ 2)
    rwa [div_mul_cancel₀ _ (by positivity : r ^ 2 ≠ 0)] at this
  exact pos_of_mul_pos_right h1 (by positivity)

/-- E3: A5's `SphData A` built from the density (mu_K = 0; rho continuous, >= 0 on [0, inf); M0 >= 0; M0 > 0 or
    `SuppAtZero`) -/
noncomputable def sphOf (A : ActionStatic) (hμ : A.μK = 0) (ρ : ℝ → ℝ) (hc : Continuous ρ)
    (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) (M0 : ℝ) (hM0 : 0 ≤ M0) (hpos : 0 < M0 ∨ SuppAtZero ρ) : SphData A where
  φ := phiOf A.a0 A.K M0 ρ
  ρ := ρ
  M := Menc M0 ρ
  gN := gNof A.K M0 ρ
  EL_zero := by
    intro r hr
    show ELsph A.a0 A.K A.μK A.C A.Λ ρ (phiOf A.a0 A.K M0 ρ) r = 0
    rw [hμ]
    exact E2_EL hc A.a0_pos A.K_pos hM0 hnn A.C A.Λ hr
  g_pos := by
    intro r hr
    rw [deriv_phiOf hc _ _ _ hr]
    apply root_pos
    unfold gNof
    have := Menc_pos hc hnn hM0 hpos hr; have := Real.pi_pos; have := A.K_pos
    positivity
  g_diff := by
    intro r hr
    have heq : deriv (phiOf A.a0 A.K M0 ρ) =ᶠ[𝓝 r] gof A.a0 A.K M0 ρ := by
      filter_upwards [Ioi_mem_nhds hr] with s hs using deriv_phiOf hc _ _ _ hs
    have hgN : 0 < gNof A.K M0 ρ r := by
      unfold gNof
      have := Menc_pos hc hnn hM0 hpos hr; have := Real.pi_pos; have := A.K_pos
      positivity
    have hd : DifferentiableAt ℝ (gof A.a0 A.K M0 ρ) r :=
      (root_differentiableAt A.a0_pos hgN).comp r (gNof_differentiableAt hc A.K M0 hr.ne')
    exact hd.congr_of_eventuallyEq heq
  newton := fun _ _ => rfl
  mass := fun r _ => Menc_hasDeriv hc M0 r
  reg := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : (0 : ℝ) < s := hs
    have hgN := gNof_nonneg A.K_pos hM0 hnn hs'.le (ρ := ρ)
    rw [deriv_phiOf hc _ _ _ hs']
    unfold gof
    rw [muB_mul_eq A.a0_pos (root_nonneg hgN), root_solves A.a0_pos hgN]
    ring

theorem sphOf_φ (A : ActionStatic) (hμ : A.μK = 0) (ρ : ℝ → ℝ) (hc : Continuous ρ)
    (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) (M0 : ℝ) (hM0 : 0 ≤ M0) (hpos : 0 < M0 ∨ SuppAtZero ρ) :
    (sphOf A hμ ρ hc hnn M0 hM0 hpos).φ = phiOf A.a0 A.K M0 ρ := rfl

theorem sphOf_cold (A : ActionStatic) (hμ : A.μK = 0) (ρ : ℝ → ℝ) (hc : Continuous ρ)
    (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) (M0 : ℝ) (hM0 : 0 ≤ M0) (hpos : 0 < M0 ∨ SuppAtZero ρ) :
    ColdTermAbsent A (sphOf A hμ ρ hc hnn M0 hM0 hpos).φ (Ioi 0) := by
  intro r _; rw [hμ]; ring

/-- E3 (general): with a central mass M0 >= 0 and (M0 > 0 or `SuppAtZero`) -/
theorem sph_exists_M0 (A : ActionStatic) (hμ : A.μK = 0) {ρ : ℝ → ℝ} (hc : Continuous ρ)
    (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) {M0 : ℝ} (hM0 : 0 ≤ M0) (hpos : 0 < M0 ∨ SuppAtZero ρ) :
    ∃ S : SphData A, (∀ r, 0 < r → S.ρ r = ρ r) ∧ ColdTermAbsent A S.φ (Ioi 0) ∧
      (∀ r, 0 < r → S.M r = M0 + ∫ s in (0 : ℝ)..r, 4 * π * s ^ 2 * ρ s) :=
  ⟨sphOf A hμ ρ hc hnn M0 hM0 hpos, fun _ _ => rfl, sphOf_cold A hμ ρ hc hnn M0 hM0 hpos, fun _ _ => rfl⟩

/-- **E3, the target.** mu_K = 0, rho continuous, rho >= 0 on [0, inf), `SuppAtZero rho`: A5's `SphData A` exists
    with density rho and the cold term absent (M(r) = int_0^r 4 pi s^2 rho, no central mass) -/
theorem sph_exists (A : ActionStatic) (hμ : A.μK = 0) {ρ : ℝ → ℝ} (hc : Continuous ρ)
    (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) (hsupp : SuppAtZero ρ) :
    ∃ S : SphData A, (∀ r, 0 < r → S.ρ r = ρ r) ∧ ColdTermAbsent A S.φ (Ioi 0) :=
  ⟨sphOf A hμ ρ hc hnn 0 le_rfl (Or.inr hsupp), fun _ _ => rfl, sphOf_cold A hμ ρ hc hnn 0 le_rfl (Or.inr hsupp)⟩

/-- mu_K = 0 is necessary for the conclusion of `sph_exists` (A5 `L5_cold_iff_muK_zero`) -/
theorem sph_exists_needs_muK_zero (A : ActionStatic) (S : SphData A) (h : ColdTermAbsent A S.φ (Ioi 0)) :
    A.μK = 0 := (L5_cold_iff_muK_zero A S).1 h

/-! ## E4: uniqueness of g, and why it needs the central mass -/

/-- E4: two SphData of one A with the same rho on r > 0, both with the cold term absent and the same central mass
    (S1.M - S2.M -> 0 at 0+), have the same g = phi' on r > 0 -/
theorem E4_unique (A : ActionStatic) (S1 S2 : SphData A) (h1 : ColdTermAbsent A S1.φ (Ioi 0))
    (h2 : ColdTermAbsent A S2.φ (Ioi 0)) (hρ : ∀ r, 0 < r → S1.ρ r = S2.ρ r)
    (hM : Tendsto (fun r => S1.M r - S2.M r) (𝓝[>] 0) (𝓝 0)) :
    ∀ r, 0 < r → deriv S1.φ r = deriv S2.φ r := by
  -- D = M1 - M2 is constant on (0, inf), and its limit at 0+ is 0
  have hD : ∀ r, 0 < r → S1.M r - S2.M r = 0 := by
    intro r hr
    have hconst : ∀ ε ∈ Ioo (0 : ℝ) r, S1.M ε - S2.M ε = S1.M r - S2.M r := by
      intro ε hε
      have hd : ∀ x ∈ Icc ε r, HasDerivAt (fun t => S1.M t - S2.M t) 0 x := by
        intro x hx
        have hx0 : 0 < x := lt_of_lt_of_le hε.1 hx.1
        have := (S1.mass x hx0).sub (S2.mass x hx0)
        rw [hρ x hx0, sub_self] at this; exact this
      have hz := constant_of_has_deriv_right_zero (a := ε) (b := r)
        (fun x hx => (hd x hx).continuousAt.continuousWithinAt)
        (fun x hx => (hd x (Ico_subset_Icc_self hx)).hasDerivWithinAt) r ⟨hε.2.le, le_rfl⟩
      exact hz.symm
    have hev : (fun ε => S1.M ε - S2.M ε) =ᶠ[𝓝[>] 0] fun _ => S1.M r - S2.M r := by
      filter_upwards [Ioo_mem_nhdsGT hr] with ε hε using hconst ε hε
    have ht : Tendsto (fun _ : ℝ => S1.M r - S2.M r) (𝓝[>] 0) (𝓝 0) := hM.congr' hev
    exact tendsto_nhds_unique tendsto_const_nhds ht
  intro r hr
  have ha := A.a0_pos
  have l1 := ((L5_link A S1 h1).2 r hr).2.1
  have l2 := ((L5_link A S2 h2).2 r hr).2.1
  have hN : S1.gN r = S2.gN r := by
    rw [S1.newton r hr.ne', S2.newton r hr.ne']
    have := hD r hr
    rw [show S1.M r = S2.M r by linarith]
  have hx : 0 ≤ S2.gN r := by rw [l2]; have := S2.g_pos r hr; positivity
  have u1 := (E1_inversion ha hx).2.2 (deriv S1.φ r) (S1.g_pos r hr).le (by rw [← l1, hN])
  have u2 := (E1_inversion ha hx).2.2 (deriv S2.φ r) (S2.g_pos r hr).le l2.symm
  rw [u1, u2]

/-- the unit-density instance of the action (a0 = K = 1, mu_K = 0) -/
def A1 : ActionStatic :=
  { a0 := 1, K := 1, μK := 0, C := 0, Λ := 0, a0_pos := one_pos, K_pos := one_pos, μK_nonneg := le_rfl }

theorem A1_μK : A1.μK = 0 := rfl

theorem one_cont : Continuous (fun _ : ℝ => (1 : ℝ)) := continuous_const
theorem one_nonneg' : ∀ s : ℝ, 0 ≤ s → 0 ≤ (fun _ : ℝ => (1 : ℝ)) s := fun _ _ => zero_le_one

/-- the witness density rho = 1 is in the class -/
theorem one_supp : SuppAtZero (fun _ : ℝ => (1 : ℝ)) := fun r hr => ⟨r / 2, ⟨by linarith, by linarith⟩, one_pos⟩

/-- E4's central-mass hypothesis cannot be dropped: rho = 1 with M0 = 0 and with M0 = 1 gives two SphData of the same
    A, same rho, both with the cold term absent, with different g at r = 1 -/
theorem E4_needs_central_mass :
    ∃ S1 S2 : SphData A1, (∀ r, 0 < r → S1.ρ r = S2.ρ r) ∧ ColdTermAbsent A1 S1.φ (Ioi 0) ∧
      ColdTermAbsent A1 S2.φ (Ioi 0) ∧ deriv S1.φ 1 ≠ deriv S2.φ 1 := by
  refine ⟨sphOf A1 A1_μK _ one_cont one_nonneg' 0 le_rfl (Or.inr one_supp),
    sphOf A1 A1_μK _ one_cont one_nonneg' 1 zero_le_one (Or.inl one_pos), fun _ _ => rfl,
    sphOf_cold _ _ _ _ _ _ _ _, sphOf_cold _ _ _ _ _ _ _ _, ?_⟩
  rw [sphOf_φ, sphOf_φ, deriv_phiOf one_cont _ _ _ one_pos, deriv_phiOf one_cont _ _ _ one_pos]
  intro h
  -- root is injective on [0, inf) (E1 uniqueness), so the two g_N at r = 1 would agree
  have hx0 : 0 ≤ gNof A1.K 0 (fun _ => 1) 1 := gNof_nonneg one_pos le_rfl one_nonneg' zero_le_one
  have hx1 : 0 ≤ gNof A1.K 1 (fun _ => 1) 1 := gNof_nonneg one_pos zero_le_one one_nonneg' zero_le_one
  have s0 := root_solves A1.a0_pos hx0
  have s1 := root_solves A1.a0_pos hx1
  unfold gof at h
  rw [h] at s0
  have hN : gNof A1.K 0 (fun _ => 1) 1 = gNof A1.K 1 (fun _ => 1) 1 := by rw [← s0, s1]
  unfold gNof Menc at hN
  have hpi := Real.pi_pos
  have : (1 : ℝ) / (4 * π) * (0 + ∫ s in (0 : ℝ)..1, 4 * π * s ^ 2 * (fun _ : ℝ => (1 : ℝ)) s) / 1 ^ 2
      ≠ 1 / (4 * π) * (1 + ∫ s in (0 : ℝ)..1, 4 * π * s ^ 2 * (fun _ : ℝ => (1 : ℝ)) s) / 1 ^ 2 := by
    intro e
    field_simp at e
    linarith
  exact this hN

/-! ## E5: into the closed chain -/

open FPC1Closed

/-- E5: `ClosedPremises` from everything except `S`, `M_pos`, `ρ_nonneg`: the action A with its ties and mu_K = 0
    (forced, `FPC1Closed.ND_premises_muK_zero`) and a density in E3's class. `S` is `sphOf`; `cold`, `M_pos`,
    `ρ_nonneg` are proved. No-slip (CITED STEP P12) is stated for the constructed field. -/
noncomputable def closedPremises_of_density (FP : FirstPrinciples) (E : EinsteinFRW FP.G FP.H0 FP.X)
    (A : ActionStatic) (a0_tie : A.a0 = FP.a0) (K_tie : A.K = 4 * π * FP.G) (hμ : A.μK = 0)
    (ρ : ℝ → ℝ) (hc : Continuous ρ) (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) (hsupp : SuppAtZero ρ)
    (dΦ : ℝ → ℝ) (noSlip : P12NoSlip (deriv (phiOf A.a0 A.K 0 ρ)) dΦ)
    (m : ℝ) (m_pos : 0 < m) (m_lt_one : m < 1) (clock : FPC1A6.Fld) (clock_smooth : FPC1A6.SmF clock) :
    ClosedPremises :=
  { toFirstPrinciples := FP
    E := E
    A := A
    a0_tie := a0_tie
    K_tie := K_tie
    S := sphOf A hμ ρ hc hnn 0 le_rfl (Or.inr hsupp)
    cold := sphOf_cold A hμ ρ hc hnn 0 le_rfl (Or.inr hsupp)
    M_pos := fun _ hr => Menc_pos hc hnn le_rfl (Or.inr hsupp) hr
    ρ_nonneg := fun r hr => hnn r hr.le
    dΦ := dΦ
    noSlip := noSlip
    m := m
    m_pos := m_pos
    m_lt_one := m_lt_one
    clock := clock
    clock_smooth := clock_smooth }

/-- the action of the principles with mu_K = 0 and free offset C and Lambda: a0 and K = 4 pi G by construction -/
noncomputable def Aof (FP : FirstPrinciples) (C Λ : ℝ) : ActionStatic :=
  { a0 := FP.a0, K := 4 * π * FP.G, μK := 0, C := C, Λ := Λ, a0_pos := FP.a0_pos,
    K_pos := by have := Real.pi_pos; have := FP.hG; positivity, μK_nonneg := le_rfl }

/-- E5 with the ties met by construction (A := Aof FP C Lambda) -/
noncomputable def closedPremises_of_density_fp (FP : FirstPrinciples) (E : EinsteinFRW FP.G FP.H0 FP.X)
    (C Λ : ℝ) (ρ : ℝ → ℝ) (hc : Continuous ρ) (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) (hsupp : SuppAtZero ρ)
    (dΦ : ℝ → ℝ) (noSlip : P12NoSlip (deriv (phiOf FP.a0 (4 * π * FP.G) 0 ρ)) dΦ)
    (m : ℝ) (m_pos : 0 < m) (m_lt_one : m < 1) (clock : FPC1A6.Fld) (clock_smooth : FPC1A6.SmF clock) :
    ClosedPremises :=
  closedPremises_of_density FP E (Aof FP C Λ) rfl rfl rfl ρ hc hnn hsupp dΦ noSlip m m_pos m_lt_one clock
    clock_smooth

/-- E5: the master's whole conclusion for the constructed premises; the sphere's density is rho and its field is the
    constructed phi -/
theorem closed_chain_of_density (FP : FirstPrinciples) (E : EinsteinFRW FP.G FP.H0 FP.X)
    (A : ActionStatic) (a0_tie : A.a0 = FP.a0) (K_tie : A.K = 4 * π * FP.G) (hμ : A.μK = 0)
    (ρ : ℝ → ℝ) (hc : Continuous ρ) (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) (hsupp : SuppAtZero ρ)
    (dΦ : ℝ → ℝ) (noSlip : P12NoSlip (deriv (phiOf A.a0 A.K 0 ρ)) dΦ)
    (m : ℝ) (m_pos : 0 < m) (m_lt_one : m < 1) (clock : FPC1A6.Fld) (clock_smooth : FPC1A6.SmF clock) :
    let P := closedPremises_of_density FP E A a0_tie K_tie hμ ρ hc hnn hsupp dΦ noSlip m m_pos m_lt_one clock
      clock_smooth
    (P.S.ρ = ρ ∧ P.S.φ = phiOf A.a0 A.K 0 ρ ∧ P.S.M = Menc 0 ρ) ∧
    (T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds) :=
  ⟨⟨rfl, rfl, rfl⟩, closed_chain _⟩

/-- E5 (ties by construction): the master's whole conclusion -/
theorem closed_chain_of_density_fp (FP : FirstPrinciples) (E : EinsteinFRW FP.G FP.H0 FP.X)
    (C Λ : ℝ) (ρ : ℝ → ℝ) (hc : Continuous ρ) (hnn : ∀ s, 0 ≤ s → 0 ≤ ρ s) (hsupp : SuppAtZero ρ)
    (dΦ : ℝ → ℝ) (noSlip : P12NoSlip (deriv (phiOf FP.a0 (4 * π * FP.G) 0 ρ)) dΦ)
    (m : ℝ) (m_pos : 0 < m) (m_lt_one : m < 1) (clock : FPC1A6.Fld) (clock_smooth : FPC1A6.SmF clock) :
    let P := closedPremises_of_density_fp FP E C Λ ρ hc hnn hsupp dΦ noSlip m m_pos m_lt_one clock clock_smooth
    T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds :=
  closed_chain _

/-- the witness density rho = 1 satisfies E3's hypotheses -/
theorem one_in_class : Continuous (fun _ : ℝ => (1 : ℝ)) ∧ (∀ s : ℝ, 0 ≤ s → 0 ≤ (fun _ : ℝ => (1 : ℝ)) s) ∧
    SuppAtZero (fun _ : ℝ => (1 : ℝ)) := ⟨one_cont, one_nonneg', one_supp⟩

/-- E5 witness, on each footing: premises built from rho = 1 (placeholder numbers, not data: FPC1 `T6_consistent`,
    de Sitter, A6's `f0`), and the master's whole conclusion for them -/
theorem closed_of_density_consistent (f : Footing) :
    ∃ P : ClosedPremises, P.footing = f ∧ P.S.ρ = (fun _ => 1) ∧
      (T8Holds P ∧ ScreenHolds P ∧ ActionLawHolds P ∧ ClockHolds P ∧ KappaHolds P ∧ ScopeHolds) := by
  obtain ⟨FP, hf, -, -⟩ := T6_consistent f
  obtain ⟨E⟩ := EinsteinFRW.consistent (H0 := FP.H0) FP.hG FP.X_nonneg (one_pos : (0 : ℝ) < 1)
  exact ⟨closedPremises_of_density_fp FP E 0 0 (fun _ => 1) one_cont one_nonneg' one_supp
      (deriv (phiOf FP.a0 (4 * π * FP.G) 0 (fun _ => 1))) (fun _ _ => rfl) (1 / 2) (by norm_num) (by norm_num)
      FPC1A6.f0 FPC1A6.f0_smooth, hf, rfl, closed_chain _⟩

end FPC1A9

#print axioms FPC1A9.root
#print axioms FPC1A9.rootMinus
#print axioms FPC1A9.Menc
#print axioms FPC1A9.gNof
#print axioms FPC1A9.gof
#print axioms FPC1A9.phiOf
#print axioms FPC1A9.SuppAtZero
#print axioms FPC1A9.disc_nonneg
#print axioms FPC1A9.root_nonneg
#print axioms FPC1A9.root_pos
#print axioms FPC1A9.root_zero
#print axioms FPC1A9.root_quad
#print axioms FPC1A9.root_solves
#print axioms FPC1A9.E1_inversion
#print axioms FPC1A9.E1_existsUnique
#print axioms FPC1A9.root_eq_nuB
#print axioms FPC1A9.rootMinus_neg
#print axioms FPC1A9.root_continuous
#print axioms FPC1A9.root_differentiableAt
#print axioms FPC1A9.muB_mul_eq
#print axioms FPC1A9.Menc_zero_def
#print axioms FPC1A9.Menc_at_zero
#print axioms FPC1A9.Menc_hasDeriv
#print axioms FPC1A9.Menc_continuous
#print axioms FPC1A9.Menc_nonneg
#print axioms FPC1A9.gNof_nonneg
#print axioms FPC1A9.gNof_differentiableAt
#print axioms FPC1A9.gof_continuousOn
#print axioms FPC1A9.phiOf_hasDeriv
#print axioms FPC1A9.deriv_phiOf
#print axioms FPC1A9.flux_eq
#print axioms FPC1A9.E2_aqual
#print axioms FPC1A9.E2_EL
#print axioms FPC1A9.E2_construction
#print axioms FPC1A9.Menc_mono
#print axioms FPC1A9.Menc_pos
#print axioms FPC1A9.Menc_pos_iff
#print axioms FPC1A9.gpos_iff_supp
#print axioms FPC1A9.M_pos_of_sph
#print axioms FPC1A9.sphOf
#print axioms FPC1A9.sphOf_φ
#print axioms FPC1A9.sphOf_cold
#print axioms FPC1A9.sph_exists_M0
#print axioms FPC1A9.sph_exists
#print axioms FPC1A9.sph_exists_needs_muK_zero
#print axioms FPC1A9.E4_unique
#print axioms FPC1A9.A1
#print axioms FPC1A9.A1_μK
#print axioms FPC1A9.one_cont
#print axioms FPC1A9.one_nonneg'
#print axioms FPC1A9.one_supp
#print axioms FPC1A9.E4_needs_central_mass
#print axioms FPC1A9.closedPremises_of_density
#print axioms FPC1A9.Aof
#print axioms FPC1A9.closedPremises_of_density_fp
#print axioms FPC1A9.closed_chain_of_density
#print axioms FPC1A9.closed_chain_of_density_fp
#print axioms FPC1A9.one_in_class
#print axioms FPC1A9.closed_of_density_consistent
