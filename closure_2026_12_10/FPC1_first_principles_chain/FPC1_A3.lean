import Mathlib.Data.Real.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.GCongr
import Mathlib.Order.Filter.AtTopBot.Basic
import Mathlib.Topology.Algebra.Order.Field
import Mathlib.Analysis.Calculus.Deriv.Mul

/-!
FPC1 addendum A3: SSG1's star hedgehog G M/(nu L*^2) against SKY1 / FPC1 A2's G M/L*^2.
Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* stay FITTED. Footings never pooled. Cold dark energy, never a particle.
Criteria: FROZEN_CRITERIA_A3.md (committed alone first). Standalone: no lane imports.

Scope (every statement): linear regime about a host field x0 > 0 (the star's own field a perturbation), the record's
C6 / CQ2 / SKY1 / SSG1 kernel, one fixed response slope 0 < m < 1 per direction (m = 1/(1+x0)^2 along the field,
1/(1+x0) across it). Lengths in L*, sources with K = 4 pi G, as in SSG1's `ssg1_patch.py`.

The linear operator SSG1 inverts (its `L0`): for psi = x0 z + phi, Y = M grad phi, chi = div Y = -m k^2 phi,
  -k^2 phi + m k^2 phi - (1/2) k^4 m phi = rho_hat,  so with q2 = (k L*)^2:
  * phantom response (chi per unit baryon source):            kChi m q2 = m / (1 - m + q2 m / 2)
  * auxiliary-field response (-k^2 phi per unit source, i.e.
    the source of grad psi's perturbation):                    kPsi m q2 = 1 / (1 - m + q2 m / 2)
  and the phantom's own field is Y = m grad phi, so kChi = m kPsi (`chi_eq_m_psi`).
At large q the kernels go as 2/q2 and (2/m)/q2 (`chi_large_q`, `psi_large_q`). A source kernel c/q2 at large q is a
1/k^4 Green's function, whose real-space gradient is a constant-magnitude hedgehog G M c/(2 L*^2) (`hedgehogOf`; the
1/k^4 <-> -r/(8 pi) step is standard and only its radial check `quartic_green_radial` is certified here). So:
  * the phantom's own field (the excess of the total field over the Newtonian, SKY1 / A2 / QX17C / C6P):  G M/L*^2;
  * the auxiliary field grad psi (the argument of Y, SSG1's FROZEN_CRITERIA line 43 "|grad psi|"):     G M/(m L*^2).
SSG1's "nu" is the kernel numerator m (its own SSG1.lean `yukawa_total` writes lam^2 = L^2 nu/(2 mu) with nu = m,
mu = 1 - m), NOT the law's boost (1 + x0)/x0. SSG1's printed `hedgehog_over_x0` = ystar (1 + x0)^2 / x0 is
G M/(m_par L*^2) / x0 (`ssg1_printed_is_psi_par`). The boost reading G M/(nu_boost L*^2) is below both (`boost_reading_*`).
-/

open Filter Topology

namespace FPC1A3

/-- phantom response chi/rho (SKY1 / SSG1 kernel). -/
noncomputable def kChi (m q2 : ℝ) : ℝ := m / (1 - m + q2 * m / 2)
/-- auxiliary-field response -k^2 phi / rho (SSG1's `L0` inverted, times -k^2). -/
noncomputable def kPsi (m q2 : ℝ) : ℝ := 1 / (1 - m + q2 * m / 2)

/-- hedgehog magnitude of a source kernel c/q2 at large q (1/k^4 Green's function), field units. -/
noncomputable def hedgehogOf (G M L c : ℝ) : ℝ := G * M * c / (2 * L ^ 2)
/-- SKY1 / FPC1 A2: the phantom's own field (excess over Newtonian) at the centre. -/
noncomputable def hedgehogY (G M L : ℝ) : ℝ := G * M / L ^ 2
/-- SSG1: |grad psi| (auxiliary field) at the centre, slope m. -/
noncomputable def hedgehogPsi (G M L m : ℝ) : ℝ := G * M / (m * L ^ 2)

/-- slopes of Y = x/(1+x) about the host field x0: along (dY/dx) and across (Y/x). -/
noncomputable def mPar (x : ℝ) : ℝ := 1 / (1 + x) ^ 2
noncomputable def mPerp (x : ℝ) : ℝ := 1 / (1 + x)
/-- the law's boost nu = 1/mu(x0), mu(x) = x/(1+x) (the caller's reading of SSG1's "nu"). -/
noncomputable def nuBoost (x : ℝ) : ℝ := (1 + x) / x
/-- SSG1 `ssg1_patch.py` line 226 and 233: ystar = G M/(L*^2 a0); hedgehog_over_x0 = ystar (1 + x0)^2 / x0. -/
noncomputable def ystar (G M L a0 : ℝ) : ℝ := G * M / (L ^ 2 * a0)
noncomputable def ssg1Printed (G M L a0 x : ℝ) : ℝ := ystar G M L a0 * (1 + x) ^ 2 / x

/-- FPC1 A2's lam^2 and chi0, restated (no import). -/
noncomputable def lamSq (L m : ℝ) : ℝ := L ^ 2 * m / (2 * (1 - m))
noncomputable def chi0 (m : ℝ) : ℝ := m / (1 - m)

lemma den_pos (m q2 : ℝ) (hm0 : 0 < m) (hm1 : m < 1) (hq : 0 ≤ q2) : 0 < 1 - m + q2 * m / 2 := by
  have : 0 ≤ q2 * m / 2 := by positivity
  linarith

/-- B1. Y = m grad phi: the phantom kernel is m times the auxiliary-field kernel, at every q. -/
theorem chi_eq_m_psi (m q2 : ℝ) : kChi m q2 = m * kPsi m q2 := by
  unfold kChi kPsi; ring

/-- B2. both kernels at q = 0: the law's chi0 and chi0/m = 1/(1 - m). -/
theorem chi_q0 (m : ℝ) : kChi m 0 = chi0 m := by unfold kChi chi0; ring_nf
theorem psi_q0 (m : ℝ) (hm0 : 0 < m) (hm1 : m < 1) : kPsi m 0 = chi0 m / m := by
  have : 1 - m ≠ 0 := by linarith
  unfold kPsi chi0; field_simp; ring

lemma q2_kernel (a m : ℝ) (hm0 : 0 < m) (hm1 : m < 1) :
    Tendsto (fun q2 : ℝ => q2 * (a / (1 - m + q2 * m / 2))) atTop (𝓝 (a / (m / 2))) := by
  have h0 : Tendsto (fun q2 : ℝ => (1 - m) / q2) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop tendsto_id
  have h1 : Tendsto (fun q2 : ℝ => (1 - m) / q2 + m / 2) atTop (𝓝 (0 + m / 2)) :=
    h0.add tendsto_const_nhds
  rw [zero_add] at h1
  have h2 : Tendsto (fun q2 : ℝ => a / ((1 - m) / q2 + m / 2)) atTop (𝓝 (a / (m / 2))) :=
    tendsto_const_nhds.div h1 (by positivity)
  refine h2.congr' ?_
  filter_upwards [eventually_gt_atTop (0 : ℝ)] with q2 hq
  have hd : 0 < 1 - m + q2 * m / 2 := den_pos m q2 hm0 hm1 hq.le
  have hq' : q2 ≠ 0 := ne_of_gt hq
  field_simp

/-- B3. large q: q2 kChi -> 2 (SKY1 B1, m-independent: the isotropic hedgehog). -/
theorem chi_large_q (m : ℝ) (hm0 : 0 < m) (hm1 : m < 1) :
    Tendsto (fun q2 : ℝ => q2 * kChi m q2) atTop (𝓝 2) := by
  have h := q2_kernel m m hm0 hm1
  have e : m / (m / 2) = 2 := by field_simp
  rw [e] at h
  simpa [kChi] using h

/-- B4. large q: q2 kPsi -> 2/m (SSG1's auxiliary field; depends on m). -/
theorem psi_large_q (m : ℝ) (hm0 : 0 < m) (hm1 : m < 1) :
    Tendsto (fun q2 : ℝ => q2 * kPsi m q2) atTop (𝓝 (2 / m)) := by
  have h := q2_kernel 1 m hm0 hm1
  have e : (1 : ℝ) / (m / 2) = 2 / m := by field_simp
  rw [e] at h
  simpa [kPsi] using h

/-- radial check of the 1/k^4 Green's function: f = A r has f' = A, f'' = 0, so its radial Laplacian
f'' + 2 f'/r = 2A/r is a Newtonian 1/r potential (Laplacian of a point source): Laplacian^2 (A r) is a point mass,
and |grad f| = A is constant (the hedgehog). -/
theorem quartic_green_radial (A r : ℝ) (hr : 0 < r) :
    HasDerivAt (fun s : ℝ => A * s) A r ∧ HasDerivAt (fun _ : ℝ => A) 0 r ∧ 0 + 2 * A / r = 2 * A * (1 / r) := by
  refine ⟨?_, hasDerivAt_const r A, by field_simp; ring⟩
  simpa using (hasDerivAt_id r).const_mul A

/-- B5. the two lanes' hedgehogs are hedgehogOf at the two large-q coefficients 2 and 2/m. -/
theorem hedgehogY_of (G M L : ℝ) (hL : 0 < L) : hedgehogOf G M L 2 = hedgehogY G M L := by
  unfold hedgehogOf hedgehogY; field_simp
theorem hedgehogPsi_of (G M L m : ℝ) (hL : 0 < L) (hm0 : 0 < m) :
    hedgehogOf G M L (2 / m) = hedgehogPsi G M L m := by
  unfold hedgehogOf hedgehogPsi; field_simp

/-- THE MAP. phantom hedgehog = m x auxiliary-field hedgehog (Y = m grad phi). -/
theorem map_Y_eq_m_psi (G M L m : ℝ) (hL : 0 < L) (hm0 : 0 < m) :
    hedgehogY G M L = m * hedgehogPsi G M L m := by
  unfold hedgehogY hedgehogPsi; field_simp

/-- tie to FPC1 A2 Y4: chi0/(2 lam^2) = 1/L^2, so A2's inner value with A = G M chi0 is hedgehogY, and the same
with the auxiliary kernel's q = 0 value chi0/m gives hedgehogPsi. -/
theorem A2_inner_is_Y (G M L m : ℝ) (hL : 0 < L) (hm0 : 0 < m) (hm1 : m < 1) :
    G * M * chi0 m / (2 * lamSq L m) = hedgehogY G M L := by
  have : (1 - m) ≠ 0 := by linarith
  unfold chi0 lamSq hedgehogY; field_simp
theorem A2_inner_psi (G M L m : ℝ) (hL : 0 < L) (hm0 : 0 < m) (hm1 : m < 1) :
    G * M * (chi0 m / m) / (2 * lamSq L m) = hedgehogPsi G M L m := by
  have : (1 - m) ≠ 0 := by linarith
  unfold chi0 lamSq hedgehogPsi; field_simp

/-- SSG1.lean `yukawa_total` notation: lam^2 = L^2 nu/(2 mu) is A2's lamSq exactly when nu = m and mu = 1 - m. -/
theorem ssg1_nu_is_m (L m : ℝ) : L ^ 2 * m / (2 * (1 - m)) = lamSq L m := rfl

/-- SSG1's printed number is the auxiliary-field hedgehog along the field (smallest slope), over x0, in a0 units. -/
theorem ssg1_printed_is_psi_par (G M L a0 x : ℝ) (hL : 0 < L) (ha : 0 < a0) (hx : 0 < x) :
    ssg1Printed G M L a0 x = hedgehogPsi G M L (mPar x) / (a0 * x) := by
  unfold ssg1Printed ystar hedgehogPsi mPar
  have : (1 + x) ≠ 0 := by linarith
  field_simp

/-- along the field the slope is the smallest, so SSG1's number bounds every direction (perp <= par). -/
theorem psi_perp_le_par (G M L x : ℝ) (hGM : 0 < G * M) (hL : 0 < L) (hx : 0 < x) :
    hedgehogPsi G M L (mPerp x) ≤ hedgehogPsi G M L (mPar x) := by
  unfold hedgehogPsi mPerp mPar
  have h1 : 0 < 1 + x := by linarith
  have e1 : G * M / (1 / (1 + x) * L ^ 2) = G * M * (1 + x) / L ^ 2 := by field_simp
  have e2 : G * M / (1 / (1 + x) ^ 2 * L ^ 2) = G * M * (1 + x) ^ 2 / L ^ 2 := by field_simp
  rw [e1, e2]
  apply div_le_div_of_nonneg_right _ (by positivity)
  have : (1 + x) ≤ (1 + x) ^ 2 := by nlinarith
  nlinarith

/-- the factor between SSG1's number and the phantom hedgehog is 1/m_par = (1 + x0)^2, not nu_boost = (1+x0)/x0. -/
theorem ratio_is_inv_mpar (G M L x : ℝ) (hGM : 0 < G * M) (hL : 0 < L) (hx : 0 < x) :
    hedgehogPsi G M L (mPar x) / hedgehogY G M L = (1 + x) ^ 2 := by
  unfold hedgehogPsi hedgehogY mPar
  have : (1 + x) ≠ 0 := by linarith
  have : G * M ≠ 0 := ne_of_gt hGM
  field_simp
  exact div_self this

/-- the boost reading G M/(nu_boost L^2) = mu(x0) G M/L^2 lies strictly below the phantom hedgehog ... -/
theorem boost_reading_lt_Y (G M L x : ℝ) (hGM : 0 < G * M) (hL : 0 < L) (hx : 0 < x) :
    G * M / (nuBoost x * L ^ 2) < hedgehogY G M L := by
  unfold nuBoost hedgehogY
  have h1 : 0 < 1 + x := by linarith
  have e : G * M / ((1 + x) / x * L ^ 2) = (G * M / L ^ 2) * (x / (1 + x)) := by field_simp
  rw [e]
  have hp : 0 < G * M / L ^ 2 := by positivity
  have hlt : x / (1 + x) < 1 := by rw [div_lt_one h1]; linarith
  nlinarith

/-- ... and so strictly below SSG1's printed auxiliary-field hedgehog: the boost reading matches neither number. -/
theorem boost_reading_lt_printed (G M L x : ℝ) (hGM : 0 < G * M) (hL : 0 < L) (hx : 0 < x) :
    G * M / (nuBoost x * L ^ 2) < hedgehogPsi G M L (mPar x) := by
  have h := boost_reading_lt_Y G M L x hGM hL hx
  have hr := ratio_is_inv_mpar G M L x hGM hL hx
  have hY : 0 < hedgehogY G M L := by unfold hedgehogY; positivity
  have : hedgehogPsi G M L (mPar x) = (1 + x) ^ 2 * hedgehogY G M L := by
    rw [div_eq_iff (ne_of_gt hY)] at hr; linarith
  rw [this]
  have : 1 ≤ (1 + x) ^ 2 := by nlinarith
  nlinarith

end FPC1A3

#print axioms FPC1A3.chi_eq_m_psi
#print axioms FPC1A3.chi_q0
#print axioms FPC1A3.psi_q0
#print axioms FPC1A3.chi_large_q
#print axioms FPC1A3.psi_large_q
#print axioms FPC1A3.quartic_green_radial
#print axioms FPC1A3.hedgehogY_of
#print axioms FPC1A3.hedgehogPsi_of
#print axioms FPC1A3.map_Y_eq_m_psi
#print axioms FPC1A3.A2_inner_is_Y
#print axioms FPC1A3.A2_inner_psi
#print axioms FPC1A3.ssg1_nu_is_m
#print axioms FPC1A3.ssg1_printed_is_psi_par
#print axioms FPC1A3.psi_perp_le_par
#print axioms FPC1A3.ratio_is_inv_mpar
#print axioms FPC1A3.boost_reading_lt_Y
#print axioms FPC1A3.boost_reading_lt_printed
