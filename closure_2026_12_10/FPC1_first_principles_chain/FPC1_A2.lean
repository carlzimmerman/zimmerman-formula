import FPC1
import DRV1.Rules
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.MeasureTheory.Measure.Lebesgue.Integral
import Mathlib.Analysis.SpecialFunctions.Exp
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Sqrt
import Mathlib.Analysis.Calculus.Deriv.MeanValue

/-!
# FPC1 addendum A2 — the screen as a Yukawa-subtracted response

Lane FPC1, addendum A2, 2026-12-10 (FROZEN_CRITERIA_A2.md). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. kappa = 1/2, 5.41 and L* stay FITTED on the gate card. Footings never pooled. The cold
component is cold dark energy.

SKY1's linear kernel of the stiffened equation (SKY1.lean `kernel_q0`, `pole_iff`, `lam_par`, `lam_perp`; SSG1.lean
`yukawa_total`): chi/rho = m/(1 - m + q^2 m/2), q = k L*. This file proves it is a Lorentzian in k
(`kernel_lorentzian`), the exact planar Yukawa kernel (`planar_*`), the radial Yukawa identities (`u_*`, `y_*`), the
bounds of the point-mass excess field g_x (`gx_*`), the comparison with DRV1's radius step `P14Screen`
(`YukawaScreen.vs_step`), and that naming a Yukawa mass renames L* without fixing it (`Lstar_free`, `mass_bij`,
`mass_renames_Lstar`), and wires it into the chain at FPC1's screen link (`chainYukawa`, `chain_screen_yukawa`).

Imports: `FPC1` (scratch olean outside the repo, as in addendum A1), `DRV1.Rules`, targeted Mathlib analysis modules.
Never ChainCert, never bare Mathlib.

SCOPE. m depends on direction relative to the host field (SKY1: m = 1/(1+x0)^2 along, 1/(1+x0) across), so the
isotropic 3-D formulas (`u_*`, `gx_*`, `YukawaScreen`) are a model statement for one fixed m, not the full anisotropic
kernel. The per-direction factorisation (`kernel_lorentzian`, `lam_par_sq`, `lam_perp_sq`) and the 1-D planar kernel
exp(-|x|/lam)/(2 lam) are exact for SKY1's kernel. Linear regime only (host field dominates the body's own field). The
Yukawa is SUBTRACTED from 1/r: the suppression is inside lam, not beyond it (contrast a Yukawa mass, which cuts a force
beyond its range; MUTATE A2-M3). The FORM follows from the stiffness term; the LENGTH L* stays a measured coupling.
-/

namespace FPC1A2

open Real Filter Topology Set MeasureTheory

/-! ## Y1: the kernel is a Lorentzian in k -/

/-- The Yukawa range lam = L sqrt(m / (2 (1 - m))). -/
noncomputable def lamOf (L m : ℝ) : ℝ := L * Real.sqrt (m / (2 * (1 - m)))

/-- The unscreened linear response chi0 = m / (1 - m) (the law's, SKY1 `kernel_q0`). -/
noncomputable def chi0Of (m : ℝ) : ℝ := m / (1 - m)

theorem lam_sq (L m : ℝ) (hm0 : 0 < m) (hm1 : m < 1) : lamOf L m ^ 2 = L ^ 2 * m / (2 * (1 - m)) := by
  unfold lamOf
  have h : 0 ≤ m / (2 * (1 - m)) := div_nonneg hm0.le (by linarith)
  rw [mul_pow, Real.sq_sqrt h]
  ring

theorem lam_pos (L m : ℝ) (hL : 0 < L) (hm0 : 0 < m) (hm1 : m < 1) : 0 < lamOf L m := by
  unfold lamOf
  exact mul_pos hL (Real.sqrt_pos.mpr (div_pos hm0 (by linarith)))

theorem chi0_pos (m : ℝ) (hm0 : 0 < m) (hm1 : m < 1) : 0 < chi0Of m := div_pos hm0 (by linarith)

/-- Y1: m/(1 - m + (L^2 m/2) k^2) = chi0/(1 + lam^2 k^2) for every real k. -/
theorem kernel_lorentzian (L m k : ℝ) (hm0 : 0 < m) (hm1 : m < 1) :
    m / (1 - m + (L ^ 2 * m / 2) * k ^ 2) = chi0Of m / (1 + lamOf L m ^ 2 * k ^ 2) := by
  rw [lam_sq L m hm0 hm1]
  unfold chi0Of
  have h1 : 1 - m ≠ 0 := by linarith
  have h2 : 0 ≤ L ^ 2 * m / 2 * k ^ 2 := by positivity
  have h3 : 1 - m + L ^ 2 * m / 2 * k ^ 2 ≠ 0 := by linarith
  have h4 : 0 ≤ L ^ 2 * m / (2 * (1 - m)) * k ^ 2 := by
    apply mul_nonneg _ (sq_nonneg k); exact div_nonneg (by positivity) (by linarith)
  have h5 : 1 + L ^ 2 * m / (2 * (1 - m)) * k ^ 2 ≠ 0 := by linarith
  field_simp

/-- Y1 with SKY1's along-field value m = 1/(1+x)^2: lam^2 = L^2/(2 x (x + 2)) (SKY1 `lam_par`). -/
theorem lam_par_sq (L x : ℝ) (hx : 0 < x) : lamOf L (1 / (1 + x) ^ 2) ^ 2 = L ^ 2 / (2 * x * (x + 2)) := by
  have hm0 : 0 < 1 / (1 + x) ^ 2 := by positivity
  have hm1 : 1 / (1 + x) ^ 2 < 1 := by
    rw [div_lt_one (by positivity)]; nlinarith
  rw [lam_sq L _ hm0 hm1]
  have h1 : (1 + x) ≠ 0 := by linarith
  have h2 : x + 2 ≠ 0 := by linarith
  have h3 : x ≠ 0 := ne_of_gt hx
  have key : 1 - 1 / (1 + x) ^ 2 = x * (x + 2) / (1 + x) ^ 2 := by field_simp; ring
  rw [key]
  field_simp

/-- Y1 with SKY1's across-field value m = 1/(1+x): lam^2 = L^2/(2 x) (SKY1 `lam_perp`). -/
theorem lam_perp_sq (L x : ℝ) (hx : 0 < x) : lamOf L (1 / (1 + x)) ^ 2 = L ^ 2 / (2 * x) := by
  have hm0 : 0 < 1 / (1 + x) := by positivity
  have hm1 : 1 / (1 + x) < 1 := by rw [div_lt_one (by positivity)]; linarith
  rw [lam_sq L _ hm0 hm1]
  have h1 : (1 + x) ≠ 0 := by linarith
  have h3 : x ≠ 0 := ne_of_gt hx
  have key : 1 - 1 / (1 + x) = x / (1 + x) := by field_simp; ring
  rw [key]
  field_simp

/-- Y4(b) identity: chi0/(2 lam^2) = 1/L^2, so with A = G M chi0 the inner value A/(2 lam^2) is G M/L^2. -/
theorem chi0_over_two_lam_sq (L m : ℝ) (hL : 0 < L) (hm0 : 0 < m) (hm1 : m < 1) :
    chi0Of m / (2 * lamOf L m ^ 2) = 1 / L ^ 2 := by
  rw [lam_sq L m hm0 hm1]
  unfold chi0Of
  have h1 : 1 - m ≠ 0 := by linarith
  have h2 : m ≠ 0 := ne_of_gt hm0
  have h3 : L ≠ 0 := ne_of_gt hL
  field_simp

/-- The Yukawa range equals the step radius only at m = 2/3. -/
theorem lam_eq_Lstar_iff (L m : ℝ) (hL : 0 < L) (hm0 : 0 < m) (hm1 : m < 1) :
    lamOf L m = L ↔ m = 2 / 3 := by
  have hp := lam_pos L m hL hm0 hm1
  constructor
  · intro h
    have h2 : lamOf L m ^ 2 = L ^ 2 := by rw [h]
    rw [lam_sq L m hm0 hm1] at h2
    have h1 : 1 - m ≠ 0 := by linarith
    have h3 : L ^ 2 ≠ 0 := by positivity
    field_simp at h2
    linarith
  · intro h
    have h2 : lamOf L m ^ 2 = L ^ 2 := by
      rw [lam_sq L m hm0 hm1, h]; ring
    have := (sq_eq_sq₀ hp.le hL.le).mp h2
    exact this

/-! ## Y2: the planar (1-D) Yukawa kernel, exact for SKY1's kernel along one direction -/

/-- s(x) = exp(-|x|/lam)/(2 lam). -/
noncomputable def sPlanar (lam x : ℝ) : ℝ := Real.exp (-|x| / lam) / (2 * lam)

theorem planar_pos (lam x : ℝ) (hl : 0 < lam) : 0 < sPlanar lam x := by
  unfold sPlanar; positivity

private lemma hasDerivAt_expc (lam c y : ℝ) :
    HasDerivAt (fun y => Real.exp (c * y / lam) / (2 * lam))
      (c / lam * (Real.exp (c * y / lam) / (2 * lam))) y := by
  have e : (fun y : ℝ => Real.exp (c * y / lam) / (2 * lam)) =
      fun y => Real.exp (y * (c / lam)) / (2 * lam) := by
    funext y; congr 2; ring
  rw [e]
  have h := ((hasDerivAt_mul_const (c / lam) (x := y)).exp).div_const (2 * lam)
  exact h.congr_deriv (by ring)

private lemma deriv_expc (lam c : ℝ) :
    deriv (fun y => Real.exp (c * y / lam) / (2 * lam)) =
      fun y => c / lam * (Real.exp (c * y / lam) / (2 * lam)) :=
  funext fun y => (hasDerivAt_expc lam c y).deriv

private lemma deriv2_expc (lam c x : ℝ) :
    deriv (deriv (fun y => Real.exp (c * y / lam) / (2 * lam))) x =
      c ^ 2 / lam ^ 2 * (Real.exp (c * x / lam) / (2 * lam)) := by
  rw [deriv_expc]
  have h := (hasDerivAt_expc lam c x).const_mul (c / lam)
  rw [h.deriv]
  ring

/-- Y2: s - lam^2 s'' = 0 away from the source point. -/
theorem planar_ode (lam x : ℝ) (hl : 0 < lam) (hx : x ≠ 0) :
    sPlanar lam x - lam ^ 2 * deriv (deriv (sPlanar lam)) x = 0 := by
  have hl0 : lam ≠ 0 := ne_of_gt hl
  rcases lt_or_gt_of_ne hx with hneg | hpos
  · have hev : sPlanar lam =ᶠ[𝓝 x] fun y => Real.exp (1 * y / lam) / (2 * lam) := by
      filter_upwards [Iio_mem_nhds hneg] with y hy
      unfold sPlanar
      rw [abs_of_neg (show y < 0 from hy)]
      ring_nf
    rw [(hev.deriv).deriv_eq, deriv2_expc]
    unfold sPlanar
    rw [abs_of_neg hneg]
    field_simp
    ring_nf
  · have hev : sPlanar lam =ᶠ[𝓝 x] fun y => Real.exp ((-1) * y / lam) / (2 * lam) := by
      filter_upwards [Ioi_mem_nhds hpos] with y hy
      unfold sPlanar
      rw [abs_of_pos (show 0 < y from hy)]
      ring_nf
    rw [(hev.deriv).deriv_eq, deriv2_expc]
    unfold sPlanar
    rw [abs_of_pos hpos]
    field_simp
    ring_nf

/-- Y2: the planar kernel has unit integral over the real line. -/
theorem planar_integral (lam : ℝ) (hl : 0 < lam) : ∫ x, sPlanar lam x = 1 := by
  have hl0 : lam ≠ 0 := ne_of_gt hl
  have e1 : (fun x => sPlanar lam x) = fun x => (fun y => Real.exp (-y / lam) / (2 * lam)) |x| := rfl
  rw [e1, integral_comp_abs (f := fun y => Real.exp (-y / lam) / (2 * lam))]
  have e2 : (fun y : ℝ => Real.exp (-y / lam) / (2 * lam)) = fun y => Real.exp ((-1 / lam) * y) / (2 * lam) := by
    funext y; congr 2; ring
  rw [e2, integral_div, integral_exp_mul_Ioi (by
    have : 0 < 1 / lam := one_div_pos.mpr hl
    linarith [show -1 / lam = -(1 / lam) by ring]) 0]
  simp only [mul_zero, Real.exp_zero]
  field_simp

/-! ## Y3: the 3-D radial Yukawa identities (isotropic m: model statement) -/

/-- u(r) = (1 - exp(-r/lam))/r: the extra potential per unit G M chi0, with sign -u. -/
noncomputable def u (lam r : ℝ) : ℝ := (1 - Real.exp (-r / lam)) / r

/-- u'(r). -/
noncomputable def up (lam r : ℝ) : ℝ := -(1 - (1 + r / lam) * Real.exp (-r / lam)) / r ^ 2

/-- u''(r). -/
noncomputable def upp (lam r : ℝ) : ℝ :=
  -Real.exp (-r / lam) / (lam ^ 2 * r) + 2 * (1 - (1 + r / lam) * Real.exp (-r / lam)) / r ^ 3

private lemma hasDerivAt_E (lam r : ℝ) :
    HasDerivAt (fun r => Real.exp (-r / lam)) (-(Real.exp (-r / lam)) / lam) r := by
  have e : (fun r : ℝ => Real.exp (-r / lam)) = fun r => Real.exp (r * (-1 / lam)) := by
    funext r; congr 1; ring
  rw [e]
  have h := (hasDerivAt_mul_const (-1 / lam) (x := r)).exp
  exact h.congr_deriv (by rw [show r * (-1 / lam) = -r / lam by ring]; ring)

private lemma hasDerivAt_En (s : ℝ) : HasDerivAt (fun s => Real.exp (-s)) (-Real.exp (-s)) s :=
  ((hasDerivAt_neg' (x := s)).exp).congr_deriv (by ring)

/-- Y3(a). -/
theorem u_hasDerivAt (lam r : ℝ) (hl : 0 < lam) (hr : r ≠ 0) : HasDerivAt (u lam) (up lam r) r := by
  have hl0 : lam ≠ 0 := ne_of_gt hl
  have hN : HasDerivAt (fun r => 1 - Real.exp (-r / lam)) (-(-(Real.exp (-r / lam)) / lam)) r :=
    (hasDerivAt_E lam r).const_sub 1
  have h := hN.div (hasDerivAt_id' r) hr
  unfold u up
  refine h.congr_deriv ?_
  field_simp
  ring

theorem up_hasDerivAt (lam r : ℝ) (hl : 0 < lam) (hr : r ≠ 0) : HasDerivAt (up lam) (upp lam r) r := by
  have hl0 : lam ≠ 0 := ne_of_gt hl
  have hlin : HasDerivAt (fun r => 1 + r / lam) (1 / lam) r :=
    ((hasDerivAt_id' r).div_const lam).const_add 1
  have hN : HasDerivAt (fun r => -(1 - (1 + r / lam) * Real.exp (-r / lam)))
      (-(-(1 / lam * Real.exp (-r / lam) + (1 + r / lam) * (-(Real.exp (-r / lam)) / lam)))) r :=
    ((hlin.mul (hasDerivAt_E lam r)).const_sub 1).neg
  have hsq : HasDerivAt (fun r : ℝ => r ^ 2) (2 * r) r := by
    simpa using hasDerivAt_pow 2 r
  have h := hN.div hsq (pow_ne_zero 2 hr)
  unfold up upp
  refine h.congr_deriv ?_
  field_simp
  ring

/-- Y3(a) as a derivative: deriv u = u' at every r ≠ 0. -/
theorem deriv_u (lam r : ℝ) (hl : 0 < lam) (hr : r ≠ 0) : deriv (u lam) r = up lam r :=
  (u_hasDerivAt lam r hl hr).deriv

/-- Y3(b): the radial Laplacian of u is -exp(-r/lam)/(lam^2 r), a Yukawa-smeared point source. -/
theorem u_radial_laplacian (lam r : ℝ) (hl : 0 < lam) (hr : 0 < r) :
    deriv (deriv (u lam)) r + 2 * deriv (u lam) r / r = -Real.exp (-r / lam) / (lam ^ 2 * r) := by
  have hr0 : r ≠ 0 := ne_of_gt hr
  have hl0 : lam ≠ 0 := ne_of_gt hl
  have hev : deriv (u lam) =ᶠ[𝓝 r] up lam := by
    filter_upwards [Ioi_mem_nhds hr] with y hy
    exact deriv_u lam y hl (ne_of_gt (show 0 < y from hy))
  rw [hev.deriv_eq, (up_hasDerivAt lam r hl hr0).deriv, deriv_u lam r hl hr0]
  unfold up upp
  field_simp
  ring

/-- y(r) = exp(-r/lam)/r, the Yukawa Green's function. -/
noncomputable def yk (lam r : ℝ) : ℝ := Real.exp (-r / lam) / r

noncomputable def ykp (lam r : ℝ) : ℝ := -(Real.exp (-r / lam)) * (r / lam + 1) / r ^ 2

noncomputable def ykpp (lam r : ℝ) : ℝ :=
  Real.exp (-r / lam) * (r ^ 2 / lam ^ 2 + 2 * r / lam + 2) / r ^ 3

theorem yk_hasDerivAt (lam r : ℝ) (hl : 0 < lam) (hr : r ≠ 0) : HasDerivAt (yk lam) (ykp lam r) r := by
  have hl0 : lam ≠ 0 := ne_of_gt hl
  have h := (hasDerivAt_E lam r).div (hasDerivAt_id' r) hr
  unfold yk ykp
  refine h.congr_deriv ?_
  field_simp
  ring

theorem ykp_hasDerivAt (lam r : ℝ) (hl : 0 < lam) (hr : r ≠ 0) : HasDerivAt (ykp lam) (ykpp lam r) r := by
  have hl0 : lam ≠ 0 := ne_of_gt hl
  have hlin : HasDerivAt (fun r => r / lam + 1) (1 / lam) r :=
    ((hasDerivAt_id' r).div_const lam).add_const 1
  have hnum : HasDerivAt (fun r => -(Real.exp (-r / lam)) * (r / lam + 1))
      (-(-(Real.exp (-r / lam)) / lam) * (r / lam + 1) + -(Real.exp (-r / lam)) * (1 / lam)) r :=
    (hasDerivAt_E lam r).neg.mul hlin
  have hsq : HasDerivAt (fun r : ℝ => r ^ 2) (2 * r) r := by
    simpa using hasDerivAt_pow 2 r
  have h := hnum.div hsq (pow_ne_zero 2 hr)
  unfold ykp ykpp
  refine h.congr_deriv ?_
  field_simp
  ring

/-- Y3(b): y'' + 2 y'/r = y/lam^2 for r > 0. -/
theorem yk_radial (lam r : ℝ) (hl : 0 < lam) (hr : 0 < r) :
    deriv (deriv (yk lam)) r + 2 * deriv (yk lam) r / r = yk lam r / lam ^ 2 := by
  have hr0 : r ≠ 0 := ne_of_gt hr
  have hl0 : lam ≠ 0 := ne_of_gt hl
  have hev : deriv (yk lam) =ᶠ[𝓝 r] ykp lam := by
    filter_upwards [Ioi_mem_nhds hr] with y hy
    exact (yk_hasDerivAt lam y hl (ne_of_gt (show 0 < y from hy))).deriv
  rw [hev.deriv_eq, (ykp_hasDerivAt lam r hl hr0).deriv, (yk_hasDerivAt lam r hl hr0).deriv]
  unfold ykp ykpp yk
  field_simp
  ring

/-! ## Y4: the screened excess field of a point mass (isotropic m: model statement) -/

/-- g_x(r) = (A/r^2)(1 - (1 + r/lam) exp(-r/lam)); A = G M chi0. -/
noncomputable def gx (A lam r : ℝ) : ℝ := A / r ^ 2 * (1 - (1 + r / lam) * Real.exp (-r / lam))

/-- 0 < 1 - (1 + t) e^{-t} < 1 for t > 0. -/
theorem f_bounds (t : ℝ) (ht : 0 < t) :
    0 < 1 - (1 + t) * Real.exp (-t) ∧ 1 - (1 + t) * Real.exp (-t) < 1 := by
  have hpos : 0 < (1 + t) * Real.exp (-t) := by positivity
  have hlt : t + 1 < Real.exp t := Real.add_one_lt_exp (ne_of_gt ht)
  have he : Real.exp t * Real.exp (-t) = 1 := by rw [← Real.exp_add]; simp
  have : (1 + t) * Real.exp (-t) < 1 := by
    have := mul_lt_mul_of_pos_right hlt (Real.exp_pos (-t))
    linarith
  constructor <;> linarith

private lemma interior_Ici0 : interior (Ici (0 : ℝ)) = Ioi 0 := interior_Ici

/-- 1 - (1 + t) e^{-t} <= t^2/2 for t >= 0. -/
theorem f_le_half_sq (t : ℝ) (ht : 0 ≤ t) : 1 - (1 + t) * Real.exp (-t) ≤ t ^ 2 / 2 := by
  let φ : ℝ → ℝ := fun t => t ^ 2 / 2 - 1 + (1 + t) * Real.exp (-t)
  have hd : ∀ s, HasDerivAt φ (s * (1 - Real.exp (-s))) s := by
    intro s
    have h1 : HasDerivAt (fun s : ℝ => s ^ 2 / 2) s s := by
      exact ((hasDerivAt_pow 2 s).div_const 2).congr_deriv (by norm_num)
    have hE : HasDerivAt (fun s => Real.exp (-s)) (-Real.exp (-s)) s := hasDerivAt_En s
    have h2 := ((hasDerivAt_id' s).const_add 1).mul hE
    have := (h1.sub_const 1).add h2
    exact this.congr_deriv (by ring)
  have hmono : MonotoneOn φ (Ici 0) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
    · exact fun s _ => (hd s).continuousAt.continuousWithinAt
    · intro s _; exact (hd s).hasDerivWithinAt
    · intro s hs
      rw [interior_Ici0] at hs
      have hs' : 0 < s := hs
      have : Real.exp (-s) ≤ 1 := by rw [Real.exp_le_one_iff]; linarith
      exact mul_nonneg hs'.le (by linarith)
  have := hmono ((Set.mem_Ici.mpr le_rfl)) (show t ∈ Ici (0 : ℝ) from ht) ht
  simp only [φ] at this
  simp at this
  linarith

/-- 1 - (1 + t) e^{-t} >= t^2/2 - t^3/3 for t >= 0. -/
theorem f_ge (t : ℝ) (ht : 0 ≤ t) : t ^ 2 / 2 - t ^ 3 / 3 ≤ 1 - (1 + t) * Real.exp (-t) := by
  let ψ : ℝ → ℝ := fun t => 1 - (1 + t) * Real.exp (-t) - t ^ 2 / 2 + t ^ 3 / 3
  have hd : ∀ s, HasDerivAt ψ (s * (Real.exp (-s) - 1 + s)) s := by
    intro s
    have h1 : HasDerivAt (fun s : ℝ => s ^ 2 / 2) s s := by
      exact ((hasDerivAt_pow 2 s).div_const 2).congr_deriv (by norm_num)
    have h3 : HasDerivAt (fun s : ℝ => s ^ 3 / 3) (s ^ 2) s := by
      exact ((hasDerivAt_pow 3 s).div_const 3).congr_deriv (by norm_num)
    have hE : HasDerivAt (fun s => Real.exp (-s)) (-Real.exp (-s)) s := hasDerivAt_En s
    have h2 := ((hasDerivAt_id' s).const_add 1).mul hE
    have := ((h2.const_sub 1).sub h1).add h3
    exact this.congr_deriv (by ring)
  have hmono : MonotoneOn ψ (Ici 0) := by
    apply monotoneOn_of_hasDerivWithinAt_nonneg (convex_Ici 0)
    · exact fun s _ => (hd s).continuousAt.continuousWithinAt
    · intro s _; exact (hd s).hasDerivWithinAt
    · intro s hs
      rw [interior_Ici0] at hs
      have hs' : 0 < s := hs
      have : -s + 1 ≤ Real.exp (-s) := Real.add_one_le_exp (-s)
      exact mul_nonneg hs'.le (by linarith)
  have := hmono ((Set.mem_Ici.mpr le_rfl)) (show t ∈ Ici (0 : ℝ) from ht) ht
  simp only [ψ] at this
  simp at this
  linarith

/-- (1 + t) e^{-t} is antitone on [0, inf). -/
theorem tail_antitone : AntitoneOn (fun t : ℝ => (1 + t) * Real.exp (-t)) (Ici 0) := by
  have hd : ∀ s, HasDerivAt (fun t : ℝ => (1 + t) * Real.exp (-t)) (-(s * Real.exp (-s))) s := by
    intro s
    have hE : HasDerivAt (fun s => Real.exp (-s)) (-Real.exp (-s)) s := hasDerivAt_En s
    have h2 := ((hasDerivAt_id' s).const_add 1).mul hE
    exact h2.congr_deriv (by ring)
  apply antitoneOn_of_hasDerivWithinAt_nonpos (convex_Ici 0)
  · exact fun s _ => (hd s).continuousAt.continuousWithinAt
  · intro s _; exact (hd s).hasDerivWithinAt
  · intro s hs
    rw [interior_Ici0] at hs
    have hs' : 0 < s := hs
    have := mul_pos hs' (Real.exp_pos (-s))
    linarith

/-- Rewriting g_x in the variable t = r/lam. -/
private lemma gx_eq (A lam r : ℝ) :
    gx A lam r = A / r ^ 2 * (1 - (1 + r / lam) * Real.exp (-(r / lam))) := by
  unfold gx; rw [neg_div]

/-- Y4(a): 0 < g_x(r) < A/r^2 for r > 0. -/
theorem gx_pos_lt (A lam r : ℝ) (hA : 0 < A) (hl : 0 < lam) (hr : 0 < r) :
    0 < gx A lam r ∧ gx A lam r < A / r ^ 2 := by
  rw [gx_eq]
  obtain ⟨h1, h2⟩ := f_bounds (r / lam) (div_pos hr hl)
  have hc : 0 < A / r ^ 2 := by positivity
  exact ⟨mul_pos hc h1, by have := mul_lt_mul_of_pos_left h2 hc; linarith⟩

/-- Y4(b): g_x(r) <= A/(2 lam^2) for every r > 0. -/
theorem gx_le_inner (A lam r : ℝ) (hA : 0 < A) (hl : 0 < lam) (hr : 0 < r) :
    gx A lam r ≤ A / (2 * lam ^ 2) := by
  rw [gx_eq]
  have hb := f_le_half_sq (r / lam) (div_pos hr hl).le
  have hc : 0 ≤ A / r ^ 2 := by positivity
  calc A / r ^ 2 * (1 - (1 + r / lam) * Real.exp (-(r / lam)))
      ≤ A / r ^ 2 * ((r / lam) ^ 2 / 2) := mul_le_mul_of_nonneg_left hb hc
    _ = A / (2 * lam ^ 2) := by
      have : r ≠ 0 := ne_of_gt hr
      have : lam ≠ 0 := ne_of_gt hl
      field_simp

/-- Lower bound used for the inner limit. -/
theorem gx_ge_inner (A lam r : ℝ) (hA : 0 < A) (hl : 0 < lam) (hr : 0 < r) :
    A / (2 * lam ^ 2) - A * r / (3 * lam ^ 3) ≤ gx A lam r := by
  rw [gx_eq]
  have hb := f_ge (r / lam) (div_pos hr hl).le
  have hc : 0 ≤ A / r ^ 2 := by positivity
  calc A / (2 * lam ^ 2) - A * r / (3 * lam ^ 3)
      = A / r ^ 2 * ((r / lam) ^ 2 / 2 - (r / lam) ^ 3 / 3) := by
        have : r ≠ 0 := ne_of_gt hr
        have : lam ≠ 0 := ne_of_gt hl
        field_simp
    _ ≤ A / r ^ 2 * (1 - (1 + r / lam) * Real.exp (-(r / lam))) := mul_le_mul_of_nonneg_left hb hc

/-- Y4(b): g_x -> A/(2 lam^2) as r -> 0+ (SKY1's hedgehog). -/
theorem gx_inner_limit (A lam : ℝ) (hA : 0 < A) (hl : 0 < lam) :
    Tendsto (gx A lam) (𝓝[>] 0) (𝓝 (A / (2 * lam ^ 2))) := by
  have hlow : Tendsto (fun r : ℝ => A / (2 * lam ^ 2) - A * r / (3 * lam ^ 3)) (𝓝[>] 0)
      (𝓝 (A / (2 * lam ^ 2))) := by
    have hc : Continuous (fun r : ℝ => A / (2 * lam ^ 2) - A * r / (3 * lam ^ 3)) := by fun_prop
    have := hc.tendsto 0
    simp only [mul_zero, zero_div, sub_zero] at this
    exact this.mono_left nhdsWithin_le_nhds
  refine tendsto_of_tendsto_of_tendsto_of_le_of_le' hlow tendsto_const_nhds ?_ ?_
  · filter_upwards [self_mem_nhdsWithin] with r hr
    exact gx_ge_inner A lam r hA hl hr
  · filter_upwards [self_mem_nhdsWithin] with r hr
    exact gx_le_inner A lam r hA hl hr

/-- Y4(b) with A = G M chi0: the inner value is G M / L^2. -/
theorem gx_inner_value (G M L m : ℝ) (hL : 0 < L) (hm0 : 0 < m) (hm1 : m < 1) :
    G * M * chi0Of m / (2 * lamOf L m ^ 2) = G * M / L ^ 2 := by
  rw [mul_div_assoc, chi0_over_two_lam_sq L m hL hm0 hm1]
  ring

/-- Y4(c): the unscreened fraction missing at r is (1 + r/lam) exp(-r/lam). -/
theorem gx_deficit (A lam r : ℝ) (hA : 0 < A) (hr : 0 < r) :
    1 - gx A lam r * r ^ 2 / A = (1 + r / lam) * Real.exp (-r / lam) := by
  unfold gx
  have : r ≠ 0 := ne_of_gt hr
  have : A ≠ 0 := ne_of_gt hA
  field_simp
  ring

/-- Y4(c): beyond N lam the deficit is at most (1 + N) e^{-N}. -/
theorem gx_deficit_le (A lam r N : ℝ) (hA : 0 < A) (hl : 0 < lam) (hr : 0 < r) (hN : 0 ≤ N)
    (hrN : N * lam ≤ r) : 1 - gx A lam r * r ^ 2 / A ≤ (1 + N) * Real.exp (-N) := by
  rw [gx_deficit A lam r hA hr, neg_div]
  have ht : N ≤ r / lam := by rw [le_div_iff₀ hl]; exact hrN
  exact tail_antitone (show N ∈ Ici (0 : ℝ) from hN)
    (show r / lam ∈ Ici (0 : ℝ) from le_trans hN ht) ht

/-- Y4(c): the deficit tends to 0 as r -> infinity (the unscreened linear response is recovered). -/
theorem gx_deficit_tendsto (A lam : ℝ) (hA : 0 < A) (hl : 0 < lam) :
    Tendsto (fun r => 1 - gx A lam r * r ^ 2 / A) atTop (𝓝 0) := by
  have h0 := Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero 0
  have h1 := Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero 1
  have hs : Tendsto (fun t : ℝ => (1 + t) * Real.exp (-t)) atTop (𝓝 0) := by
    have := h0.add h1
    simp only [pow_zero, pow_one, one_mul, add_zero] at this
    refine this.congr fun t => ?_
    ring
  have hdiv : Tendsto (fun r : ℝ => r / lam) atTop atTop := tendsto_id.atTop_div_const hl
  have hc := hs.comp hdiv
  refine hc.congr' ?_
  filter_upwards [eventually_gt_atTop 0] with r hr
  simp only [Function.comp]
  rw [gx_deficit A lam r hA hr, neg_div]

/-! ## Y5: the Yukawa screen against DRV1's radius step -/

/-- The screen as the stiffness term's linear response for one fixed m (isotropic model statement). L* stays a
measured coupling (FITTED); m is set by the host field (SKY1). -/
structure YukawaScreen where
  Lstar : ℝ
  m : ℝ
  Lstar_pos : 0 < Lstar
  m_pos : 0 < m
  m_lt_one : m < 1

namespace YukawaScreen

noncomputable def lam (Y : YukawaScreen) : ℝ := lamOf Y.Lstar Y.m
noncomputable def chi0 (Y : YukawaScreen) : ℝ := chi0Of Y.m

theorem lam_pos' (Y : YukawaScreen) : 0 < Y.lam := lam_pos _ _ Y.Lstar_pos Y.m_pos Y.m_lt_one
theorem chi0_pos' (Y : YukawaScreen) : 0 < Y.chi0 := chi0_pos _ Y.m_pos Y.m_lt_one

/-- DRV1's radius step with the same L*. -/
def toP14 (Y : YukawaScreen) : DRV1.P14Screen := ⟨Y.Lstar, Y.Lstar_pos⟩

/-- Y5: the step is this curve's idealisation, within these two bounds and no closer.
Inside: at every r > 0 the Yukawa excess is positive and at most G M/L*^2 (the step says excess 0 for r < L*:
`P14Screen.newton_inside`). Outside: for r >= N lam the Yukawa excess lies within the fraction (1 + N) e^{-N} below
the unscreened linear value A/r^2 = G M chi0/r^2 (the step says equal for r >= L*: `P14Screen.law_outside`). -/
theorem vs_step (Y : YukawaScreen) (G M a0 gN N : ℝ) (hG : 0 < G) (hM : 0 < M) (hN : 0 ≤ N) :
    (∀ r, 0 < r → 0 < gx (G * M * Y.chi0) Y.lam r ∧ gx (G * M * Y.chi0) Y.lam r ≤ G * M / Y.Lstar ^ 2) ∧
    (∀ r, r < Y.Lstar → Y.toP14.field a0 r gN - gN = 0) ∧
    (∀ r, 0 < r → N * Y.lam ≤ r →
      gx (G * M * Y.chi0) Y.lam r ≤ G * M * Y.chi0 / r ^ 2 ∧
      G * M * Y.chi0 / r ^ 2 - gx (G * M * Y.chi0) Y.lam r ≤
        (1 + N) * Real.exp (-N) * (G * M * Y.chi0 / r ^ 2)) ∧
    (∀ r, Y.Lstar ≤ r → Y.toP14.field a0 r gN = DRV1.nuB (gN / a0) * gN) := by
  have hA : 0 < G * M * Y.chi0 := mul_pos (mul_pos hG hM) Y.chi0_pos'
  have hl := Y.lam_pos'
  refine ⟨?_, ?_, ?_, ?_⟩
  · intro r hr
    refine ⟨(gx_pos_lt _ _ r hA hl hr).1, ?_⟩
    have := gx_le_inner _ _ r hA hl hr
    have hv : G * M * Y.chi0 / (2 * Y.lam ^ 2) = G * M / Y.Lstar ^ 2 :=
      gx_inner_value G M Y.Lstar Y.m Y.Lstar_pos Y.m_pos Y.m_lt_one
    rw [hv] at this
    exact this
  · intro r hr
    rw [Y.toP14.newton_inside hr]; ring
  · intro r hr hrN
    refine ⟨(gx_pos_lt _ _ r hA hl hr).2.le, ?_⟩
    have hd := gx_deficit_le _ _ r N hA hl hr hN hrN
    have hc : 0 < G * M * Y.chi0 / r ^ 2 := by positivity
    have e : G * M * Y.chi0 / r ^ 2 - gx (G * M * Y.chi0) Y.lam r =
        (1 - gx (G * M * Y.chi0) Y.lam r * r ^ 2 / (G * M * Y.chi0)) * (G * M * Y.chi0 / r ^ 2) := by
      have : r ≠ 0 := ne_of_gt hr
      have hA0 : G * M * Y.chi0 ≠ 0 := ne_of_gt hA
      set A := G * M * Y.chi0 with hAdef
      field_simp
    rw [e]
    exact mul_le_mul_of_nonneg_right hd hc.le
  · intro r hr
    exact Y.toP14.law_outside hr

end YukawaScreen

/-! ## Y6: what Yukawa does not do -/

/-- Y6: every L' > 0 carries a YukawaScreen: the Yukawa form does not fix L*. -/
theorem Lstar_free (L' : ℝ) (hL : 0 < L') : ∃ Y : YukawaScreen, Y.Lstar = L' :=
  ⟨⟨L', 1 / 2, hL, by norm_num, by norm_num⟩, rfl⟩

/-- Y6: lam -> m_Y = hbar/(lam c) is a bijection of (0, inf) onto (0, inf). -/
theorem mass_bij (hbar c : ℝ) (hh : 0 < hbar) (hc : 0 < c) :
    BijOn (fun l : ℝ => hbar / (l * c)) (Ioi 0) (Ioi 0) := by
  refine ⟨?_, ?_, ?_⟩
  · intro l hl; have hl' : 0 < l := hl; show 0 < hbar / (l * c); positivity
  · intro l1 h1 l2 h2 e
    have h1' : 0 < l1 := h1
    have h2' : 0 < l2 := h2
    simp only at e
    have hinv : ∀ l : ℝ, l ≠ 0 → hbar / (hbar / (l * c) * c) = l := by
      intro l hl
      have : c ≠ 0 := ne_of_gt hc
      have : hbar ≠ 0 := ne_of_gt hh
      field_simp
    rw [← hinv l1 (ne_of_gt h1'), ← hinv l2 (ne_of_gt h2'), e]
  · intro mY hm
    have hm' : 0 < mY := hm
    refine ⟨hbar / (mY * c), ?_, ?_⟩
    · show 0 < hbar / (mY * c); positivity
    · show hbar / (hbar / (mY * c) * c) = mY
      have : mY ≠ 0 := ne_of_gt hm'
      have : c ≠ 0 := ne_of_gt hc
      have : hbar ≠ 0 := ne_of_gt hh
      field_simp

/-- Y6: for fixed m, each mass m_Y > 0 corresponds to exactly one L* > 0: naming the mass renames L*. -/
theorem mass_renames_Lstar (hbar c m mY : ℝ) (hh : 0 < hbar) (hc : 0 < c) (hm0 : 0 < m) (hm1 : m < 1)
    (hmY : 0 < mY) : ∃! L : ℝ, 0 < L ∧ hbar / (lamOf L m * c) = mY := by
  set s := Real.sqrt (m / (2 * (1 - m))) with hs
  have hs0 : 0 < s := Real.sqrt_pos.mpr (div_pos hm0 (by linarith))
  have hlam : ∀ L, lamOf L m = L * s := fun L => rfl
  refine ⟨hbar / (mY * c * s), ⟨by positivity, ?_⟩, ?_⟩
  · rw [hlam]
    have : mY ≠ 0 := ne_of_gt hmY
    have : c ≠ 0 := ne_of_gt hc
    have : s ≠ 0 := ne_of_gt hs0
    have : hbar ≠ 0 := ne_of_gt hh
    field_simp
  · rintro L ⟨hL, e⟩
    rw [hlam] at e
    have : L ≠ 0 := ne_of_gt hL
    have : mY ≠ 0 := ne_of_gt hmY
    have : c ≠ 0 := ne_of_gt hc
    have : s ≠ 0 := ne_of_gt hs0
    field_simp at e
    field_simp
    linarith

/-! ## Wiring into the chain: FPC1's screen link with the Yukawa curve beside the step

`FPC1.T6_chain` item (10) uses `FP.screen` (DRV1's P14 radius step at the measured L*). Here the same L* carries a
YukawaScreen for a host response m (one fixed m: isotropic model statement), whose `toP14` IS `FP.screen`, and the
chain's step is read as this curve's idealisation within `vs_step`'s two bounds. Nothing fixes L* (`Lstar_free`,
`FPC1.T7b_X_Lstar_free`). -/

/-- The Yukawa screen of the first principles at host response m. -/
def chainYukawa (FP : FPC1.FirstPrinciples) (m : ℝ) (hm0 : 0 < m) (hm1 : m < 1) : YukawaScreen :=
  ⟨FP.Lstar, m, FP.Lstar_pos, hm0, hm1⟩

/-- The chain's screen link, Yukawa form: the step it uses is the Yukawa screen's step at the same L*, and the
Yukawa excess of a point mass M sits within `vs_step`'s bounds of it, with G the principles' G and a0 their a0. -/
theorem chain_screen_yukawa (FP : FPC1.FirstPrinciples) (m M gN N : ℝ) (hm0 : 0 < m) (hm1 : m < 1)
    (hM : 0 < M) (hN : 0 ≤ N) :
    let Y := chainYukawa FP m hm0 hm1
    Y.toP14 = FP.screen ∧ Y.Lstar = FP.Lstar ∧
    (∀ r, 0 < r → 0 < gx (FP.G * M * Y.chi0) Y.lam r ∧ gx (FP.G * M * Y.chi0) Y.lam r ≤ FP.G * M / FP.Lstar ^ 2) ∧
    (∀ r, r < FP.Lstar → FP.screen.field FP.a0 r gN - gN = 0) ∧
    (∀ r, 0 < r → N * Y.lam ≤ r →
      gx (FP.G * M * Y.chi0) Y.lam r ≤ FP.G * M * Y.chi0 / r ^ 2 ∧
      FP.G * M * Y.chi0 / r ^ 2 - gx (FP.G * M * Y.chi0) Y.lam r ≤
        (1 + N) * Real.exp (-N) * (FP.G * M * Y.chi0 / r ^ 2)) ∧
    (∀ r, FP.Lstar ≤ r → FP.screen.field FP.a0 r gN = DRV1.nuB (gN / FP.a0) * gN) := by
  intro Y
  obtain ⟨h1, h2, h3, h4⟩ := YukawaScreen.vs_step Y FP.G M FP.a0 gN N FP.hG hM hN
  exact ⟨rfl, rfl, h1, h2, h3, h4⟩

end FPC1A2

#print axioms FPC1A2.lam_sq
#print axioms FPC1A2.lam_pos
#print axioms FPC1A2.chi0_pos
#print axioms FPC1A2.kernel_lorentzian
#print axioms FPC1A2.lam_par_sq
#print axioms FPC1A2.lam_perp_sq
#print axioms FPC1A2.chi0_over_two_lam_sq
#print axioms FPC1A2.lam_eq_Lstar_iff
#print axioms FPC1A2.planar_pos
#print axioms FPC1A2.planar_ode
#print axioms FPC1A2.planar_integral
#print axioms FPC1A2.u_hasDerivAt
#print axioms FPC1A2.up_hasDerivAt
#print axioms FPC1A2.deriv_u
#print axioms FPC1A2.u_radial_laplacian
#print axioms FPC1A2.yk_hasDerivAt
#print axioms FPC1A2.ykp_hasDerivAt
#print axioms FPC1A2.yk_radial
#print axioms FPC1A2.f_bounds
#print axioms FPC1A2.f_le_half_sq
#print axioms FPC1A2.f_ge
#print axioms FPC1A2.tail_antitone
#print axioms FPC1A2.gx_pos_lt
#print axioms FPC1A2.gx_le_inner
#print axioms FPC1A2.gx_ge_inner
#print axioms FPC1A2.gx_inner_limit
#print axioms FPC1A2.gx_inner_value
#print axioms FPC1A2.gx_deficit
#print axioms FPC1A2.gx_deficit_le
#print axioms FPC1A2.gx_deficit_tendsto
#print axioms FPC1A2.YukawaScreen.lam_pos'
#print axioms FPC1A2.YukawaScreen.chi0_pos'
#print axioms FPC1A2.YukawaScreen.toP14
#print axioms FPC1A2.YukawaScreen.vs_step
#print axioms FPC1A2.Lstar_free
#print axioms FPC1A2.mass_bij
#print axioms FPC1A2.mass_renames_Lstar
#print axioms FPC1A2.chainYukawa
#print axioms FPC1A2.chain_screen_yukawa
