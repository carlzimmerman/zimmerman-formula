import BHS1.H.Covariant
import BHS1.H.Bifurcation

/-!
# QW4_B7_NOVIKRUSAL — the Novikov/Kruskal extension of the record's static spherical vacuum form
through the bifurcation sphere, and the clock question on it

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Scope: `Lambda = 0`, `M > 0`, `r > 0`, the record's static spherical form
`ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2`, `f = 1 - 2M/r` (the record's `BHS1H.A5.fS M 0`, proved equal to
`fS` here at `fS_eq_record`), with A10's PG clock `T = t + s g(r)`, `g' = v/f`. BHS1 A10
(`BHS1H.A10.no_limit_Tp`, `no_limit_Tm`) proves the PG clock has no finite limit at the bifurcation sphere;
that theorem is CITED, not re-proved. This file proves the algebra of the extension:

* `phi`, `Omega`: Kruskal's defining function and the conformal factor, with their exact values and
  monotonicity (the horizon `r = 2M` is where `phi = 0`; `Omega(2M) = 16 M^2/e > 0`);
* `kruskal_metric`: the metric identity `-f dt^2 + dr^2/f = -Omega dU dV` in the new chart;
* `hasDerivAt_Uk_t` ... `hasDerivAt_Vk_r`: the differentials of A10's `Uk`, `Vk`, so the identity is the
  coordinate transformation and not an ansatz;
* `kruskal_det`: the Jacobian `r exp(r/2M)/(16 M^3) > 0`, so the map is a local diffeomorphism;
* `xiU`, `xiV`, `xi_zero`, `xi_norm`: the static Killing field `xi = (V d_V - U d_U)/(4M)` vanishes on the
  bifurcation sphere `U = V = 0` and has `g(xi,xi) = -f`;
* `xiT_bifurcation`, `no_unit_rate_clock`: the exact obstruction — for EVERY clock `T`, `xi(T)` vanishes at
  `U = V = 0`, so no clock has the record's unit static rate `xi(T) = 1` there;
* `invariant_clock_gradient_zero`: a `xi`-invariant clock (hence a function of `r = r(UV)`) has zero
  gradient at `U = V = 0`, so it is not a clock there;
* `TK`, `TK_partials`, `TK_timelike`, `TK_Q_at_B_ne_one`: the Kruskal clock `T_K = (U+V)/2` is smooth,
  timelike, non-zero gradient at the bifurcation sphere, and its `Q` there is `sqrt(e)/4 != 1`: it is
  regular at the bifurcation sphere and it is NOT the record's `Q = 1` clock;
* `eg_clock_term_ne_zero`: the metric-equation term that vanishes iff `Q = 1` does not vanish for `Q != 1`;
* `cycloid_geodesic`: the Novikov geodesic equation in the cycloid parametrisation.

The manifold / implicit-function / Gaussian-normal steps are paper-grade with printed hypotheses (the
inverse-function hypothesis `phi'(2M) = e/(2M) != 0` is `phi_hasDerivAt` here, and the series of `r(w)` is
computed exactly in `novikov_verify.py`); see `REPORT.md`.
-/

noncomputable section
namespace QW4B7
open Real Filter Topology
open scoped Topology

/-- `f = 1 - 2M/r`: the record's static spherical function (`BHS1H.A5.fS M 0`; `fS_eq_record`). -/
def fS (M r : ℝ) : ℝ := 1 - 2*M/r

/-- Kruskal's defining function: `U V = -phi(r)`, `phi(r) = (r/2M - 1) exp(r/2M)`. -/
def phi (M r : ℝ) : ℝ := (r/(2*M) - 1) * Real.exp (r/(2*M))

/-- the conformal factor of the Kruskal chart: `ds^2 = -Omega dU dV + r^2 dOmega^2`. -/
def Omega (M r : ℝ) : ℝ := (32*M^3/r) * Real.exp (-(r/(2*M)))

/-- the static Killing field `xi = (V d_V - U d_U)/(4M)`: its `U` component. -/
def xiU (M U _V : ℝ) : ℝ := -(U/(4*M))

/-- the static Killing field `xi = (V d_V - U d_U)/(4M)`: its `V` component. -/
def xiV (M _U V : ℝ) : ℝ := V/(4*M)

/-- `xi`'s rate on a clock `T`, in the Kruskal chart. -/
def xiT (M : ℝ) (T : ℝ → ℝ → ℝ) (U V : ℝ) : ℝ :=
  (V * deriv (fun s => T U s) V - U * deriv (fun s => T s V) U) / (4*M)

/-- the Kruskal clock `T_K = (U+V)/2`. -/
def TK (U V : ℝ) : ℝ := (U + V)/2

/-! ## The record's function and the Kruskal defining function -/

/-- `fS` is the record's `BHS1H.A5.fS` at `Lambda = 0`. -/
theorem fS_eq_record (M r : ℝ) : fS M r = BHS1H.A5.fS M 0 r := by
  unfold fS BHS1H.A5.fS
  ring

/-- `phi` has the record's `r = 2M` as its zero. -/
theorem phi_two_M {M : ℝ} (hM : 0 < M) : phi M (2*M) = 0 := by
  unfold phi
  have hM0 : (2*M : ℝ) ≠ 0 := by positivity
  rw [div_self hM0]
  simp

/-- `phi` is the inverse-function candidate: its derivative never vanishes on `r > 0`. -/
theorem phi_hasDerivAt {M r : ℝ} (hM : 0 < M) (hr : 0 < r) :
    HasDerivAt (phi M) (r * Real.exp (r/(2*M)) / (4*M^2)) r := by
  have h0 : HasDerivAt (fun x : ℝ => x/(2*M)) (1/(2*M)) r := (hasDerivAt_id r).div_const (2*M)
  have h1 : HasDerivAt (fun x : ℝ => x/(2*M) - 1) (1/(2*M)) r := h0.sub_const 1
  have h2 : HasDerivAt (fun x : ℝ => Real.exp (x/(2*M)))
      (Real.exp (r/(2*M)) * (1/(2*M))) r := h0.exp
  have h3 := h1.mul h2
  unfold phi
  refine h3.congr_deriv ?_
  have hM0 : (M:ℝ) ≠ 0 := ne_of_gt hM
  field_simp <;> ring

/-- `phi` is strictly increasing on `r > 0`, so `w = UV` determines `r` uniquely. -/
theorem phi_strictMonoOn {M : ℝ} (hM : 0 < M) : StrictMonoOn (phi M) (Set.Ioi 0) := by
  apply strictMonoOn_of_deriv_pos (convex_Ioi (0:ℝ))
  · intro r hr
    exact (phi_hasDerivAt hM hr).continuousAt.continuousWithinAt
  · intro r hr
    rw [interior_Ioi] at hr
    rw [(phi_hasDerivAt hM hr).deriv]
    have he : 0 < Real.exp (r/(2*M)) := Real.exp_pos _
    have hM2 : (0:ℝ) < 4*M^2 := by positivity
    exact div_pos (mul_pos hr he) hM2

/-- hence `phi` is injective on `r > 0`: the radius is a function of `w = UV`. -/
theorem phi_inj {M r₁ r₂ : ℝ} (hM : 0 < M) (h₁ : 0 < r₁) (h₂ : 0 < r₂) (h : phi M r₁ = phi M r₂) :
    r₁ = r₂ :=
  (phi_strictMonoOn hM).injOn h₁ h₂ h

/-! ## The conformal factor -/

theorem Omega_pos {M r : ℝ} (hM : 0 < M) (hr : 0 < r) : 0 < Omega M r := by
  unfold Omega
  have h1 : 0 < 32*M^3/r := by positivity
  have h2 : 0 < Real.exp (-(r/(2*M))) := Real.exp_pos _
  exact mul_pos h1 h2

/-- the coefficient of the extended metric at the horizon: `Omega(2M) = 16 M^2/e > 0`. -/
theorem Omega_two_M {M : ℝ} (hM : 0 < M) : Omega M (2*M) = 16*M^2/Real.exp 1 := by
  unfold Omega
  have hM0 : M ≠ 0 := ne_of_gt hM
  rw [show 32*M^3/(2*M) = 16*M^2 by field_simp; ring]
  rw [show -(2*M/(2*M)) = -1 by field_simp]
  rw [Real.exp_neg, div_eq_mul_inv]

/-- `M = 1, r = 2`: `Omega = 16/e`. -/
theorem Omega_one_two : Omega 1 2 = 16/Real.exp 1 := by
  have := Omega_two_M (M := 1) (by norm_num)
  norm_num at this ⊢
  exact this

/-- the identity that makes the metric identity algebraic: `Omega phi = 16 M^2 (r-2M)/r`. -/
theorem Omega_mul_phi {M r : ℝ} (hM : 0 < M) (hr : 0 < r) :
    Omega M r * phi M r = 16*M^2*(r - 2*M)/r := by
  have hexp : Real.exp (-(r/(2*M))) * Real.exp (r/(2*M)) = 1 := by
    rw [← Real.exp_add, show -(r/(2*M)) + r/(2*M) = 0 by ring, Real.exp_zero]
  have hM0 : (M:ℝ) ≠ 0 := ne_of_gt hM
  have hr0 : (r:ℝ) ≠ 0 := ne_of_gt hr
  calc Omega M r * phi M r
      = (32*M^3/r) * (r/(2*M) - 1) * (Real.exp (-(r/(2*M))) * Real.exp (r/(2*M))) := by
        unfold Omega phi; ring
    _ = 16*M^2*(r - 2*M)/r := by
        rw [hexp]
        field_simp <;> ring_nf

/-! ## The Kruskal metric identity -/

/-- **The metric identity.** If `U V = -phi(r)` then the static spherical form is the Kruskal one:
`-f dt^2 + dr^2/f = -Omega dU dV` for `dU = U/(4M)(r dr/(r-2M) - dt)`, `dV = V/(4M)(r dr/(r-2M) + dt)`.
Every `dt, dr`; `r > 0`, `r != 2M`. At `r = 2M` the left side has no finite coefficient and the right
side does (`Omega(2M) > 0`, `kruskal_det`), which is the extension. -/
theorem kruskal_metric {M r : ℝ} (hM : 0 < M) (hr : 0 < r) (h2 : r ≠ 2*M) (U V : ℝ)
    (hUV : U * V = -phi M r) (dt dr : ℝ) :
    -(fS M r) * dt^2 + dr^2/fS M r =
      -(Omega M r) * ((U/(4*M)) * (r*dr/(r - 2*M) - dt)) *
        ((V/(4*M)) * (r*dr/(r - 2*M) + dt)) := by
  have hO := Omega_mul_phi hM hr
  have hM0 : (M:ℝ) ≠ 0 := ne_of_gt hM
  have hr0 : (r:ℝ) ≠ 0 := ne_of_gt hr
  have h2' : (r - 2*M) ≠ 0 := sub_ne_zero.mpr h2
  have huv : (U/(4*M)) * (V/(4*M)) = -(phi M r)/(16*M^2) := by
    rw [← hUV]
    field_simp <;> ring
  have h1 : -(Omega M r) * ((U/(4*M)) * (V/(4*M))) = (r - 2*M)/r := by
    rw [huv, show -(Omega M r) * (-(phi M r)/(16*M^2)) = (Omega M r * phi M r)/(16*M^2) by ring, hO]
    field_simp
  have key : -(Omega M r) * ((U/(4*M)) * (r*dr/(r - 2*M) - dt)) *
        ((V/(4*M)) * (r*dr/(r - 2*M) + dt)) =
      ((r - 2*M)/r) * ((r*dr/(r - 2*M))^2 - dt^2) := by
    calc -(Omega M r) * ((U/(4*M)) * (r*dr/(r - 2*M) - dt)) *
          ((V/(4*M)) * (r*dr/(r - 2*M) + dt))
        = (-(Omega M r) * ((U/(4*M)) * (V/(4*M)))) *
            ((r*dr/(r - 2*M) - dt) * (r*dr/(r - 2*M) + dt)) := by ring
      _ = ((r - 2*M)/r) * ((r*dr/(r - 2*M))^2 - dt^2) := by rw [h1]; ring
  rw [key]
  have hf : (r - 2*M)/r = 1 - 2*M/r := by field_simp
  have hfs : fS M r = 1 - 2*M/r := by unfold fS; ring
  rw [hf, hfs]
  field_simp <;> ring

/-! ## The differentials of A10's coordinates -/

/-- `dU/dt = -U/(4M)`. -/
theorem hasDerivAt_Uk_t {M t r : ℝ} (hM : 0 < M) (hr : 2*M < r) :
    HasDerivAt (fun s => BHS1H.A10.Uk M s r) (-(BHS1H.A10.Uk M t r)/(4*M)) t := by
  have h1 : HasDerivAt (fun s : ℝ => r - s) (-1) t := by
    simpa using (hasDerivAt_id t).const_sub r
  have harg : HasDerivAt (fun s : ℝ => (r - s)/(4*M)) (-(1/(4*M))) t := by
    simpa [neg_div] using h1.div_const (4*M)
  have hexp : HasDerivAt (fun s : ℝ => Real.exp ((r - s)/(4*M)))
      (Real.exp ((r - t)/(4*M)) * (-(1/(4*M)))) t := harg.exp
  have hsq : HasDerivAt (fun s : ℝ => Real.sqrt (r/(2*M) - 1) * Real.exp ((r - s)/(4*M)))
      (Real.sqrt (r/(2*M) - 1) * (Real.exp ((r - t)/(4*M)) * (-(1/(4*M))))) t :=
    hexp.const_mul _
  unfold BHS1H.A10.Uk
  refine hsq.neg.congr_deriv ?_
  have hM0 : (M:ℝ) ≠ 0 := ne_of_gt hM
  field_simp <;> ring_nf

/-- `dV/dt = V/(4M)`. -/
theorem hasDerivAt_Vk_t {M t r : ℝ} (hM : 0 < M) (hr : 2*M < r) :
    HasDerivAt (fun s => BHS1H.A10.Vk M s r) (BHS1H.A10.Vk M t r/(4*M)) t := by
  have h1 : HasDerivAt (fun s : ℝ => r + s) 1 t := by
    simpa using (hasDerivAt_id t).const_add r
  have harg : HasDerivAt (fun s : ℝ => (r + s)/(4*M)) (1/(4*M)) t := by
    simpa [div_eq_mul_inv, mul_comm, mul_left_comm, mul_assoc] using h1.div_const (4*M)
  have hexp : HasDerivAt (fun s : ℝ => Real.exp ((r + s)/(4*M)))
      (Real.exp ((r + t)/(4*M)) * (1/(4*M))) t := harg.exp
  have hsq : HasDerivAt (fun s : ℝ => Real.sqrt (r/(2*M) - 1) * Real.exp ((r + s)/(4*M)))
      (Real.sqrt (r/(2*M) - 1) * (Real.exp ((r + t)/(4*M)) * (1/(4*M)))) t :=
    hexp.const_mul _
  unfold BHS1H.A10.Vk
  refine hsq.congr_deriv ?_
  have hM0 : (M:ℝ) ≠ 0 := ne_of_gt hM
  field_simp <;> ring_nf

/-- `dU/dr = U r/(4M(r-2M))`. -/
theorem hasDerivAt_Uk_r {M t r : ℝ} (hM : 0 < M) (hr : 2*M < r) :
    HasDerivAt (fun s => BHS1H.A10.Uk M t s) (BHS1H.A10.Uk M t r * r/(4*M*(r - 2*M))) r := by
  have hpos : 0 < r/(2*M) - 1 := by
    rw [sub_pos, one_lt_div (by linarith)]
    linarith
  have h0 : HasDerivAt (fun s : ℝ => s/(2*M)) (1/(2*M)) r := (hasDerivAt_id r).div_const (2*M)
  have h1 : HasDerivAt (fun s : ℝ => s/(2*M) - 1) (1/(2*M)) r := h0.sub_const 1
  have hA : HasDerivAt (fun s : ℝ => Real.sqrt (s/(2*M) - 1))
      (1/(2*Real.sqrt (r/(2*M) - 1)) * (1/(2*M))) r := by
    simpa [div_eq_mul_inv, mul_comm, mul_left_comm, mul_assoc] using h1.sqrt hpos.ne'
  have h2 : HasDerivAt (fun s : ℝ => (s - t)/(4*M)) (1/(4*M)) r := by
    simpa [div_eq_mul_inv, mul_comm, mul_left_comm, mul_assoc] using
      ((hasDerivAt_id r).sub_const t).div_const (4*M)
  have hB : HasDerivAt (fun s : ℝ => Real.exp ((s - t)/(4*M)))
      (Real.exp ((r - t)/(4*M)) * (1/(4*M))) r := h2.exp
  have hAB : HasDerivAt (fun s : ℝ => Real.sqrt (s/(2*M) - 1) * Real.exp ((s - t)/(4*M)))
      (1/(2*Real.sqrt (r/(2*M) - 1)) * (1/(2*M)) * Real.exp ((r - t)/(4*M)) +
        Real.sqrt (r/(2*M) - 1) * (Real.exp ((r - t)/(4*M)) * (1/(4*M)))) r := hA.mul hB
  unfold BHS1H.A10.Uk
  refine hAB.neg.congr_deriv ?_
  have hM0 : (M:ℝ) ≠ 0 := ne_of_gt hM
  have h2M : (r - 2*M) ≠ 0 := by linarith
  set s := Real.sqrt (r/(2*M) - 1) with hs_def
  have hsq' : s^2 = r/(2*M) - 1 := by simpa [hs_def] using Real.sq_sqrt hpos.le
  have hs0 : s ≠ 0 := by rw [hs_def]; exact (Real.sqrt_pos.mpr hpos).ne'
  have hr_eq : r = 2*M*(1 + s^2) := by rw [hsq']; field_simp; ring
  have h2e : (2*M*(1 + s^2) - 2*M) = 2*M*s^2 := by ring
  rw [hr_eq, h2e]
  field_simp <;> ring

/-- `dV/dr = V r/(4M(r-2M))`. -/
theorem hasDerivAt_Vk_r {M t r : ℝ} (hM : 0 < M) (hr : 2*M < r) :
    HasDerivAt (fun s => BHS1H.A10.Vk M t s) (BHS1H.A10.Vk M t r * r/(4*M*(r - 2*M))) r := by
  have hpos : 0 < r/(2*M) - 1 := by
    rw [sub_pos, one_lt_div (by linarith)]
    linarith
  have h0 : HasDerivAt (fun s : ℝ => s/(2*M)) (1/(2*M)) r := (hasDerivAt_id r).div_const (2*M)
  have h1 : HasDerivAt (fun s : ℝ => s/(2*M) - 1) (1/(2*M)) r := h0.sub_const 1
  have hA : HasDerivAt (fun s : ℝ => Real.sqrt (s/(2*M) - 1))
      (1/(2*Real.sqrt (r/(2*M) - 1)) * (1/(2*M))) r := by
    simpa [div_eq_mul_inv, mul_comm, mul_left_comm, mul_assoc] using h1.sqrt hpos.ne'
  have h2 : HasDerivAt (fun s : ℝ => (s + t)/(4*M)) (1/(4*M)) r := by
    simpa [div_eq_mul_inv, mul_comm, mul_left_comm, mul_assoc] using
      ((hasDerivAt_id r).add_const t).div_const (4*M)
  have hB : HasDerivAt (fun s : ℝ => Real.exp ((s + t)/(4*M)))
      (Real.exp ((r + t)/(4*M)) * (1/(4*M))) r := h2.exp
  have hAB : HasDerivAt (fun s : ℝ => Real.sqrt (s/(2*M) - 1) * Real.exp ((s + t)/(4*M)))
      (1/(2*Real.sqrt (r/(2*M) - 1)) * (1/(2*M)) * Real.exp ((r + t)/(4*M)) +
        Real.sqrt (r/(2*M) - 1) * (Real.exp ((r + t)/(4*M)) * (1/(4*M)))) r := hA.mul hB
  unfold BHS1H.A10.Vk
  refine hAB.congr_deriv ?_
  have hM0 : (M:ℝ) ≠ 0 := ne_of_gt hM
  have h2M : (r - 2*M) ≠ 0 := by linarith
  set s := Real.sqrt (r/(2*M) - 1) with hs_def
  have hsq' : s^2 = r/(2*M) - 1 := by simpa [hs_def] using Real.sq_sqrt hpos.le
  have hs0 : s ≠ 0 := by rw [hs_def]; exact (Real.sqrt_pos.mpr hpos).ne'
  have hr_eq : r = 2*M*(1 + s^2) := by rw [hsq']; field_simp; ring
  have h2e : (2*M*(1 + s^2) - 2*M) = 2*M*s^2 := by ring
  rw [hr_eq, h2e]
  field_simp <;> ring

/-- A10's Kruskal relation in this file's notation: `Uk Vk = -phi`. -/
theorem Uk_mul_Vk {M t r : ℝ} (hM : 0 < M) (hr : 2*M < r) :
    BHS1H.A10.Uk M t r * BHS1H.A10.Vk M t r = -phi M r := by
  unfold phi
  exact BHS1H.A10.kruskal_UV hM t hr

/-- the bifurcation sphere `U = V = 0` is reached: `Uk = 0` on `t = 0, r = 2M`. -/
theorem Uk_at_B {M : ℝ} (hM : 0 < M) : BHS1H.A10.Uk M 0 (2*M) = 0 := by
  unfold BHS1H.A10.Uk
  have hM0 : (2*M : ℝ) ≠ 0 := by positivity
  rw [div_self hM0]
  simp

/-- `Vk = 0` on `t = 0, r = 2M`. -/
theorem Vk_at_B {M : ℝ} (hM : 0 < M) : BHS1H.A10.Vk M 0 (2*M) = 0 := by
  unfold BHS1H.A10.Vk
  have hM0 : (2*M : ℝ) ≠ 0 := by positivity
  rw [div_self hM0]
  simp

/-- **The Jacobian.** `det d(U,V)/d(t,r) = r exp(r/2M)/(16 M^3)`; non-zero for `r > 0`, so the map is a
local diffeomorphism everywhere in `r > 0` (in particular across the horizon, `r = 2M`). -/
theorem kruskal_det {M t r : ℝ} (hM : 0 < M) (hr : 2*M < r) :
    (-(BHS1H.A10.Uk M t r/(4*M))) * (BHS1H.A10.Vk M t r * r/(4*M*(r - 2*M))) -
      (BHS1H.A10.Uk M t r * r/(4*M*(r - 2*M))) * (BHS1H.A10.Vk M t r/(4*M)) =
    r*Real.exp (r/(2*M))/(16*M^3) := by
  have hUV := Uk_mul_Vk (M := M) (t := t) (r := r) hM hr
  have hd : (-(BHS1H.A10.Uk M t r/(4*M))) * (BHS1H.A10.Vk M t r * r/(4*M*(r - 2*M))) -
      (BHS1H.A10.Uk M t r * r/(4*M*(r - 2*M))) * (BHS1H.A10.Vk M t r/(4*M)) =
      -(BHS1H.A10.Uk M t r * BHS1H.A10.Vk M t r) * r/(8*M^2*(r - 2*M)) := by
    have hM0 : (M:ℝ) ≠ 0 := ne_of_gt hM
    have h2M : (r - 2*M) ≠ 0 := by linarith
    field_simp <;> ring
  rw [hd, hUV]
  unfold phi
  have hM0 : (M:ℝ) ≠ 0 := ne_of_gt hM
  have h2M : (r - 2*M) ≠ 0 := by linarith
  field_simp <;> ring

/-- the Jacobian is non-zero at the horizon (`e/(8M^2)`). -/
theorem kruskal_det_ne_zero {M r : ℝ} (hM : 0 < M) (hr : 0 < r) :
    r*Real.exp (r/(2*M))/(16*M^3) ≠ 0 := by
  have h1 : 0 < r*Real.exp (r/(2*M)) := mul_pos hr (Real.exp_pos _)
  have h2 : 0 < 16*M^3 := by positivity
  exact (div_pos h1 h2).ne'

/-! ## The static Killing field and the exact obstruction at the bifurcation sphere -/

/-- `xi = 0` on the bifurcation sphere. -/
theorem xi_zero (M : ℝ) : xiU M 0 0 = 0 ∧ xiV M 0 0 = 0 := by
  constructor <;> simp [xiU, xiV]

/-- `g(xi,xi) = -f` in the Kruskal chart: timelike outside, null on the horizon, zero at the bifurcation
sphere. The Kruskal metric is `-Omega dU dV + r^2 dOmega^2`, i.e. `g(xi,xi) = -Omega xiU xiV`. -/
theorem xi_norm {M r U V : ℝ} (hM : 0 < M) (hr : 0 < r) (hUV : U * V = -phi M r) :
    -(Omega M r) * xiU M U V * xiV M U V = -fS M r := by
  have hO := Omega_mul_phi hM hr
  have hM0 : (M:ℝ) ≠ 0 := ne_of_gt hM
  have hr0 : (r:ℝ) ≠ 0 := ne_of_gt hr
  have h1 : -(Omega M r) * xiU M U V * xiV M U V = (Omega M r * (U*V))/(16*M^2) := by
    unfold xiU xiV
    field_simp <;> ring
  rw [h1, hUV, show Omega M r * -(phi M r) = -(Omega M r * phi M r) by ring, hO]
  unfold fS
  field_simp <;> ring

/-- **The exact obstruction.** `xi(T)` evaluated at the bifurcation sphere is `0` for EVERY clock `T`:
the coefficient of every derivative vanishes there. -/
theorem xiT_bifurcation (M : ℝ) (T : ℝ → ℝ → ℝ) : xiT M T 0 0 = 0 := by
  unfold xiT
  simp

/-- **No clock has unit static rate at the bifurcation sphere.** -/
theorem no_unit_rate_clock (M : ℝ) (T : ℝ → ℝ → ℝ) : ¬ ∀ U V, xiT M T U V = 1 := by
  intro h
  have h0 := h 0 0
  rw [xiT_bifurcation] at h0
  exact zero_ne_one h0

/-- **The invariant-clock horn.** A `xi`-invariant clock is a function of `w = U V` (hence of `r`); both its
partial derivatives at the bifurcation sphere vanish, so its gradient is `0` there and it is not a clock. -/
theorem invariant_clock_gradient_zero (G : ℝ → ℝ) :
    deriv (fun U => G (U * 0)) 0 = 0 ∧ deriv (fun V => G (0 * V)) 0 = 0 := by
  constructor <;> simp

/-- the frozen name for the invariant-clock horn: a clock that is `xi`-invariant (a function of `r = r(UV)`)
has zero gradient at the bifurcation sphere. -/
theorem static_clock_gradient_zero (G : ℝ → ℝ) :
    deriv (fun U => G (U * 0)) 0 = 0 ∧ deriv (fun V => G (0 * V)) 0 = 0 :=
  invariant_clock_gradient_zero G

/-! ## The clock that is regular at the bifurcation sphere -/

/-- `T_K = (U+V)/2` has `dT_K = (dU + dV)/2 != 0` at the bifurcation sphere. -/
theorem TK_partials : deriv (fun U => TK U 0) 0 = 1/2 ∧ deriv (fun V => TK 0 V) 0 = 1/2 := by
  constructor
  · have h : (fun U : ℝ => TK U 0) = fun U => U/2 := by funext U; simp [TK]
    rw [h]
    simpa using (hasDerivAt_id (0:ℝ)).div_const 2
  · have h : (fun V : ℝ => TK 0 V) = fun V => V/2 := by funext V; simp [TK]
    rw [h]
    simpa using (hasDerivAt_id (0:ℝ)).div_const 2

/-- `Q(T_K)^2 = -g^ab d_a T_K d_b T_K = 1/Omega` at every chart point of the Kruskal chart
(`g^{UV} = -2/Omega`, `dT_K = (dU+dV)/2`). -/
theorem TK_Q_sq {M r : ℝ} (hM : 0 < M) (hr : 0 < r) :
    -(2 * (-(2/Omega M r)) * ((1:ℝ)/2) * ((1:ℝ)/2)) = 1/Omega M r := by
  have hO := Omega_pos hM hr
  have hO0 : Omega M r ≠ 0 := ne_of_gt hO
  field_simp <;> ring

/-- `T_K` is timelike at the bifurcation sphere: `-g^ab d_a T_K d_b T_K = 1/Omega > 0`. -/
theorem TK_timelike {M r : ℝ} (hM : 0 < M) (hr : 0 < r) :
    0 < -(2 * (-(2/Omega M r)) * ((1:ℝ)/2) * ((1:ℝ)/2)) := by
  rw [TK_Q_sq hM hr]
  exact one_div_pos.mpr (Omega_pos hM hr)

/-- `Q(T_K)^2 = 1/Omega` at the bifurcation sphere with `M = 1` is `e/16`, so `Q != 1`: the Kruskal clock is
regular at the bifurcation sphere and is NOT the record's `Q = 1` clock. -/
theorem TK_Q_at_B_ne_one : Real.sqrt (1/(Omega 1 2)) ≠ 1 := by
  have h16 : 1/(Omega 1 2) = Real.exp 1/16 := by
    rw [Omega_one_two]
    field_simp
  rw [h16]
  intro h
  have h1 : Real.exp 1/16 = 1 := Real.sqrt_eq_one.mp h
  have h2 : Real.exp 1 < 2.7182818286 := Real.exp_one_lt_d9
  nlinarith

/-- the frozen name: `Q(T_K) != 1` at the bifurcation sphere (`M = 1`). -/
theorem TK_Q_ne_one : Real.sqrt (1/(Omega 1 2)) ≠ 1 :=
  TK_Q_at_B_ne_one

/-! ## The record's metric equation with a `Q != 1` clock -/

/-- The metric-equation term of FEQ1's `Eg` that vanishes iff `Q = 1`:
`-mu^2 (Q-1)/(2 K Q)` is non-zero for `mu != 0`, `K != 0`, `Q not in {0,1}`. With `T_K` at the bifurcation
sphere `Q = sqrt(e)/4 != 1`, so the record's metric equation fails there for every `mu != 0`. -/
theorem eg_clock_term_ne_zero {mu K Q : ℝ} (hmu : mu ≠ 0) (hK : K ≠ 0) (hQ0 : Q ≠ 0) (hQ : Q ≠ 1) :
    -(mu^2 * (Q - 1)/(2*K*Q)) ≠ 0 := by
  have hnum : mu^2*(Q - 1) ≠ 0 := mul_ne_zero (pow_ne_zero 2 hmu) (sub_ne_zero.mpr hQ)
  have hden : 2*K*Q ≠ 0 := mul_ne_zero (mul_ne_zero two_ne_zero hK) hQ0
  intro h
  exact (div_ne_zero hnum hden) (neg_eq_zero.mp h)

/-! ## The Novikov geodesic equation (cycloid parametrisation) -/

/-- The Novikov family: `r = (R/2)(1 + cos eta)`, `tau = s (eta + sin eta)` with `s^2 = R^3/(8M)`, and
`(dr/dtau)^2 = 2M(1/r - 1/R)` — the geodesic equation of the observers at rest at the turning point `R`. -/
theorem cycloid_geodesic {M R eta s : ℝ} (hM : 0 < M) (hR : 0 < R) (hs : s^2 = R^3/(8*M))
    (h : 0 < 1 + Real.cos eta) :
    ((-(R/2)*Real.sin eta)/(s*(1 + Real.cos eta)))^2 = 2*M*(1/(R/2*(1 + Real.cos eta)) - 1/R) := by
  have hsin : Real.sin eta ^ 2 + Real.cos eta ^ 2 = 1 := Real.sin_sq_add_cos_sq eta
  have hs0 : s ≠ 0 := by
    intro h0
    rw [h0] at hs
    have h1 : (0:ℝ) < R^3/(8*M) := by positivity
    linarith
  have h1c : (1 + Real.cos eta) ≠ 0 := ne_of_gt h
  have hR0 : (R:ℝ) ≠ 0 := ne_of_gt hR
  have hM0 : (M:ℝ) ≠ 0 := ne_of_gt hM
  have hL : ((-(R/2)*Real.sin eta)/(s*(1 + Real.cos eta)))^2 =
      (R/2*Real.sin eta)^2/(s^2*(1 + Real.cos eta)^2) := by
    field_simp <;> ring
  rw [hL, hs]
  field_simp
  ring_nf
  nlinarith [hsin]

end QW4B7

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
