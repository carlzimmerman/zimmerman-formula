import DRV1.Cosmo

/-!
# DRV1.Spine — the postulates of form B in one structure, and the top theorems

Lane DRV1 (closure_2026_12_10/DRV1_derivation_spine). Carl's decision (2026-12-10). Information only; adopts nothing;
changes no gate word. kappa = 1/2 and X = 5.41 are POSTULATE-FITTED: they are fields of `FormB` below, never derived.

Every physics premise is a named field of `FormB` (the constants, P-kappa, P-share, P-screen, the data H0 and Omega_L),
of `StaticSphere` (P-EL, P-matter, P-regularity for one static spherical system) or of `Background` (P-Friedmann,
P-charge for the FRW background), or the definition `DRV1.F` (P-action: the choice of the static Lagrangian). Lean's own
axioms are the only `axiom`s: `#print axioms` on every theorem here lists propext, Classical.choice, Quot.sound only.

`FormB.consistent`, `StaticSphere.pointMass` and `Background.exists` show the postulate set is not vacuous: explicit
instances satisfy every field.
-/

open Filter Topology Real

namespace DRV1

/-- the two footings, never pooled -/
inductive Footing
  | canonical  -- rho = rho_DE = Omega_L rho_crit
  | alt        -- rho = rho_crit

/-- THE POSTULATES (constants and data). Field names are the postulate names of POSTULATES.md. -/
structure FormB where
  /-- Newton's constant (data) -/
  G : ℝ
  /-- the speed of light (data) -/
  c : ℝ
  hG : 0 < G
  hc : 0 < c
  /-- the Hubble rate today (data) -/
  H0 : ℝ
  hH0 : 0 < H0
  /-- the dark-energy fraction (data) -/
  ΩΛ : ℝ
  hΩΛ : 0 < ΩΛ
  /-- P-kappa: the tie's coefficient. POSTULATE-FITTED -/
  κ : ℝ
  κ_fitted : κ = 1 / 2
  /-- P-share: the cold-dark-energy charge per unit baryon. POSTULATE-FITTED (to the CMB) -/
  X : ℝ
  X_fitted : X = 541 / 100
  /-- P-screen: the screen length. POSTULATE-FITTED (25 pc reading for G1/G6; 0.06 pc for MUT1's member) -/
  Lstar : ℝ
  Lstar_pos : 0 < Lstar

namespace FormB

variable (P : FormB)

/-- P-tie: a0 = kappa c sqrt(G rho), per footing -/
noncomputable def a0 : Footing → ℝ
  | .canonical => a0tie P.κ P.c P.G (P.ΩΛ * rhoCrit P.G P.H0)
  | .alt => a0tie P.κ P.c P.G (rhoCrit P.G P.H0)

theorem a0_pos (f : Footing) : 0 < P.a0 f := by
  have hk : 0 < P.κ := by rw [P.κ_fitted]; norm_num
  have := P.hG; have := P.hc; have := P.hH0; have := P.hΩΛ; have := Real.pi_pos
  cases f <;> simp only [a0, a0tie, rhoCrit] <;> exact mul_pos (mul_pos hk P.hc) (Real.sqrt_pos.mpr (by positivity))

/-- TOP (S8, alt): a0 = c H0 / (2 sqrt(8 pi/3)), with 5.7888 < 2 sqrt(8 pi/3) < 5.7889 -/
theorem a0_alt_value : P.a0 .alt = P.c * P.H0 / Zfoot ∧ 5.7888 < Zfoot ∧ Zfoot < 5.7889 :=
  ⟨a0_alt_footing P.κ_fitted P.hG P.hH0, Z_bounds⟩

/-- TOP (S8, canonical): a0 = sqrt(Omega_L) c H0 / (2 sqrt(8 pi/3)) -/
theorem a0_canonical_value : P.a0 .canonical = Real.sqrt P.ΩΛ * (P.c * P.H0 / Zfoot) :=
  a0_canonical_footing P.κ_fitted P.hG P.hH0 P.hΩΛ.le

/-- TOP (S8): the footings differ by sqrt(Omega_L) and are never pooled -/
theorem footings_ratio : P.a0 .canonical / P.a0 .alt = Real.sqrt P.ΩΛ :=
  footing_ratio (by rw [P.κ_fitted]; norm_num) P.hc P.hG P.hH0 P.hΩΛ.le

/-- TOP (S8): the Lambda form of the canonical scale, a0 = c^2 sqrt(Lambda/(32 pi)) -/
theorem a0_lambda_value {Λ : ℝ} (hΛ : 0 ≤ Λ) :
    a0tie P.κ P.c P.G (Λ * P.c ^ 2 / (8 * π * P.G)) = P.c ^ 2 * Real.sqrt (Λ / (32 * π)) :=
  a0_lambda_form P.κ_fitted P.hc P.hG hΛ

/-- TOP (S7): the BTFR on either footing, v^4 -> G M a0 -/
theorem btfr_limit (f : Footing) {M : ℝ} (hM : 0 < M) :
    Tendsto (fun r : ℝ => ((P.G * M / r) * nuB (P.G * M / (r ^ 2 * P.a0 f))) ^ 2) atTop
      (𝓝 (P.G * M * P.a0 f)) :=
  btfr P.hG hM (P.a0_pos f)

/-- TOP (S15): counted once, the hot branch's baryon fraction is 1/(1 + X) = 100/641 -/
theorem hot_baryon_fraction {Mb : ℝ} (hMb : 0 < Mb) : Mb / (Mb + P.X * Mb) = 100 / 641 := by
  rw [(counted_once hMb (by rw [P.X_fitted]; norm_num)).2, P.X_fitted]; norm_num

/-- S1: the postulate structure is consistent (a witness; the numbers are placeholders, not data) -/
theorem consistent : Nonempty FormB :=
  ⟨{ G := 1, c := 1, hG := one_pos, hc := one_pos, H0 := 1, hH0 := one_pos, ΩΛ := 7 / 10,
     hΩΛ := by norm_num, κ := 1 / 2, κ_fitted := rfl, X := 541 / 100, X_fitted := rfl, Lstar := 1,
     Lstar_pos := one_pos }⟩

end FormB

/-- ONE STATIC SPHERICAL SYSTEM under the postulates, at scale a0 (P-EL, P-matter, P-regularity) -/
structure StaticSphere (G a0 : ℝ) where
  g : ℝ → ℝ
  gN : ℝ → ℝ
  M : ℝ → ℝ
  ρ : ℝ → ℝ
  /-- P-EL: the reduced Euler-Lagrange equation of the radial action -/
  EL : ∀ r, 0 < r →
    HasDerivAt (fun s => s ^ 2 * (muB (g s / a0) * g s)) (G * (4 * π * r ^ 2 * ρ r)) r
  /-- P-matter: the baryons' Newtonian field -/
  newton : ∀ r, r ≠ 0 → gN r = G * M r / r ^ 2
  mass : ∀ r, 0 < r → HasDerivAt (M) (4 * π * r ^ 2 * ρ r) r
  /-- P-regularity at the centre -/
  reg : Tendsto (fun r => r ^ 2 * (muB (g r / a0) * g r - gN r)) (𝓝[>] 0) (𝓝 0)
  g_pos : ∀ r, 0 < r → 0 < g r
  M_pos : ∀ r, 0 < r → 0 < M r
  ρ_nonneg : ∀ r, 0 < r → 0 ≤ ρ r

namespace StaticSphere

variable {G a0 : ℝ} (S : StaticSphere G a0)

theorem gN_pos (hG : 0 < G) {r : ℝ} (hr : 0 < r) : 0 < S.gN r := by
  rw [S.newton r hr.ne']; have := S.M_pos r hr; positivity

/-- TOP (S2-S4): the law, derived from the action in spherical symmetry: g = nu(g_N/a0) g_N -/
theorem law (hG : 0 < G) (ha : 0 < a0) : ∀ r, 0 < r → S.g r = nuB (S.gN r / a0) * S.gN r :=
  spherical_law ha S.EL S.newton S.mass S.reg S.g_pos (fun _ hr => S.gN_pos hG hr)

/-- TOP (S4): the law in rule 4's words -/
theorem law_rule4 (ha : 0 < a0) : ∀ r, 0 < r → S.g r ^ 2 / (a0 + S.g r) = S.gN r :=
  spherical_law_rule4 ha S.EL S.newton S.mass S.reg S.g_pos

/-- TOP (S5): Newtonian limit, 0 <= g - g_N <= a0 -/
theorem newton_limit (hG : 0 < G) (ha : 0 < a0) {r : ℝ} (hr : 0 < r) :
    0 ≤ S.g r - S.gN r ∧ S.g r - S.gN r ≤ a0 := by
  rw [S.law hG ha r hr]; exact newton_excess ha (S.gN_pos hG hr)

/-- TOP (S6): deep form, g = [nu(y) sqrt y] sqrt(g_N a0) with nu(y) sqrt y -> 1 -/
theorem deep (hG : 0 < G) (ha : 0 < a0) {r : ℝ} (hr : 0 < r) :
    S.g r = (nuB (S.gN r / a0) * Real.sqrt (S.gN r / a0)) * Real.sqrt (S.gN r * a0) := by
  rw [S.law hG ha r hr]; exact deep_form ha (S.gN_pos hG hr)

/-- TOP (S10): the phantom mass (nu - 1) M has radial derivative 4 pi r^2 rho_ph with rho_ph >= 0 -/
theorem phantom (hG : 0 < G) (ha : 0 < a0) {r : ℝ} (hr : 0 < r) :
    HasDerivAt (fun s => (nuB (G * S.M s / (s ^ 2 * a0)) - 1) * S.M s)
      (4 * π * r ^ 2 * rhoPh G a0 r (S.ρ r) (G * S.M r / (r ^ 2 * a0))) r ∧
    0 ≤ rhoPh G a0 r (S.ρ r) (G * S.M r / (r ^ 2 * a0)) := by
  have hMr := S.M_pos r hr
  exact ⟨phantom_density hG ha hr (S.mass r hr) hMr,
    phantom_density_nonneg hG ha hr (by positivity) (S.ρ_nonneg r hr)⟩

/-- TOP (S11): with no slip (Phi = Psi, P-noslip) the lensing acceleration is the law's g and the lensing mass is
    M + M_ph -/
theorem lensing (hG : 0 < G) (ha : 0 < a0) {r : ℝ} (hr : 0 < r) {dΦ : ℝ} (hT : dΦ = S.g r) :
    (dΦ + S.g r) / 2 = nuB (S.gN r / a0) * S.gN r :=
  lensing_accel_is_law (S.law hG ha r hr) hT

/-- S1 for systems: a point mass m > 0 with g = the law is a StaticSphere (the system premises are satisfiable) -/
noncomputable def pointMass (hG : 0 < G) (ha : 0 < a0) (m : ℝ) (hm : 0 < m) : StaticSphere G a0 where
  g := fun r => nuB (G * m / r ^ 2 / a0) * (G * m / r ^ 2)
  gN := fun r => G * m / r ^ 2
  M := fun _ => m
  ρ := fun _ => 0
  EL := by
    intro r hr
    have hev : (fun s => s ^ 2 * (muB (nuB (G * m / s ^ 2 / a0) * (G * m / s ^ 2) / a0) *
        (nuB (G * m / s ^ 2 / a0) * (G * m / s ^ 2)))) =ᶠ[𝓝 r] fun _ => G * m := by
      filter_upwards [lt_mem_nhds hr] with s hs
      have hgN : 0 < G * m / s ^ 2 := by positivity
      have hg : 0 < nuB (G * m / s ^ 2 / a0) * (G * m / s ^ 2) :=
        mul_pos (by unfold nuB; positivity) hgN
      have h1 := (law_iff_nu ha hg hgN).mpr rfl
      have h2 := (gauss_iff_law ha hg).mpr h1
      rw [h2]; field_simp
    have := (hasDerivAt_const r (G * m)).congr_of_eventuallyEq hev
    simpa using this
  newton := fun _ _ => rfl
  mass := fun r _ => by simpa using hasDerivAt_const r m
  reg := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with s hs
    have hs' : 0 < s := hs
    have hgN : 0 < G * m / s ^ 2 := by positivity
    have hg : 0 < nuB (G * m / s ^ 2 / a0) * (G * m / s ^ 2) :=
      mul_pos (by unfold nuB; positivity) hgN
    have h1 := (law_iff_nu ha hg hgN).mpr rfl
    have h2 := (gauss_iff_law ha hg).mpr h1
    rw [h2]; ring
  g_pos := fun r hr => mul_pos (by unfold nuB; positivity) (by positivity)
  M_pos := fun _ _ => hm
  ρ_nonneg := fun _ _ => le_refl 0

end StaticSphere

/-- THE BACKGROUND (P-Friedmann, P-charge) at share X -/
structure Background (G H0 X : ℝ) where
  a : ℝ → ℝ
  a' : ℝ → ℝ
  H : ℝ → ℝ
  n : ℝ → ℝ
  n' : ℝ → ℝ
  ρL : ℝ
  a_pos : ∀ t, 0 < a t
  da : ∀ t, HasDerivAt a (a' t) t
  dn : ∀ t, HasDerivAt n (n' t) t
  /-- P-charge (rules 2, 3): the baryon-and-charge density obeys a conserved current -/
  conserved : ∀ t, n' t = -3 * (a' t / a t) * n t
  /-- P-Friedmann: H^2 = (8 pi G/3)(rho_b + X rho_b + rho_L), rho_b = n -/
  friedmann : ∀ t, H t ^ 2 = 8 * π * G / 3 * (n t + X * n t + ρL)
  /-- the Hubble rate is a'/a -/
  hubble : ∀ t, H t = a' t / a t
  /-- normalisation a(0) = 1 -/
  a_zero : a 0 = 1

namespace Background

variable {G H0 X : ℝ} (B : Background G H0 X)

/-- TOP (S13): the conserved charge dilutes as a^-3 (cold dust) -/
theorem dust (t : ℝ) : B.n t = B.n 0 / B.a t ^ 3 := by
  have h := conserved_comoving B.a_pos B.dn B.da B.conserved t
  rw [B.a_zero, one_pow, mul_one] at h
  have := B.a_pos t
  field_simp; linarith

/-- TOP (S13): H^2/H0^2 = (1 + X) Omega_b a^-3 + Omega_L with Omega's relative to rho_crit(H0) -/
theorem expansion (hG : 0 < G) (hH0 : 0 < H0) (t : ℝ) :
    B.H t ^ 2 / H0 ^ 2 = (1 + X) * (B.n 0 / rhoCrit G H0) / B.a t ^ 3 + B.ρL / rhoCrit G H0 := by
  have hF := B.friedmann t
  rw [B.dust t] at hF
  exact friedmann_share hG hH0 (B.a_pos t) hF

/-- S1 for the background: de Sitter (n = 0, rho_L > 0, a = exp(H t)) satisfies every field, so the background
    premises are consistent -/
theorem exists_bg {G H0 X ρL : ℝ} (hG : 0 < G) (hρ : 0 < ρL) : Nonempty (Background G H0 X) := by
  set h := Real.sqrt (8 * π * G / 3 * ρL) with hh
  have hpi := Real.pi_pos
  have hsq : h ^ 2 = 8 * π * G / 3 * ρL := Real.sq_sqrt (by positivity)
  refine ⟨{
    a := fun t => Real.exp (h * t)
    a' := fun t => h * Real.exp (h * t)
    H := fun _ => h
    n := fun _ => 0
    n' := fun _ => 0
    ρL := ρL
    a_pos := fun t => Real.exp_pos _
    da := fun t => ?_
    dn := fun t => hasDerivAt_const t 0
    conserved := fun _ => by simp
    friedmann := fun _ => by rw [hsq]; ring
    hubble := fun t => by field_simp
    a_zero := by simp }⟩
  have := ((hasDerivAt_id t).const_mul h).exp
  simpa [mul_comm] using this

end Background

end DRV1
