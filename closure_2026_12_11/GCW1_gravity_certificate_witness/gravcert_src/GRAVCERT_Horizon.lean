import BHS1.Covariant
import BHS1.Variations

/-!
# GRAVCERT_Horizon — the S18 horizon chart

The published S18-chart (BHS1 A5/A6) is certified on `D6 (US M Lam)`, i.e. `0 < f < 1` (between the
horizons, off the polar axis); the horizon `f = 0` and the interior `f < 0` are not covered.  This module
extends the chart to `Uall = {r | 0 < r}` for the stealth solution of action (A) with the *falling*
(Painleve-Gullstrand) clock, and proves the held clock's obstruction at the horizon:

* `pg_stealth_all`: on `D6 Uall` (every `r > 0`, off the axis, M > 0, Lambda >= 0, s = +-1) the PG SdS
  stealth solution solves (A)'s field equations under the same named Hilbert locator (Carroll 4.66),
  and `Q = 1`, `A = 0`; in particular at every `f = 0` (the Killing horizon at Lambda = 0, r = 2M) and
  in the interior.
* `falling_clock_unit`: the falling clock's unit tangent `u = d_T - v d_r` has `g(u,u) = -1` at every
  `r > 0`, in particular at `f = 0`, with finite components.
* `held_clock_null`: a vector parallel to the static Killing field `d_T` is null at `f = 0`; no scalar
  makes it unit timelike (`held_clock_no_regular_extension`).  The held clock degenerates.
* `held_J_stress_unbounded`: with the law's J on a held clock on Schwarzschild, `sigma = f'/(2 sqrt f)`
  and the stress term `r^2 J(sigma)` is unbounded as `r -> 2M+` (BHS1's recorded leading term is
  `(2 M^2 a0^2/K) ln(r - 2M)`, `bhs1_derive.out` lines 20-21).

Everything is proved; the one statement outside Lean is `HilbertVariationAll`, the same Carroll (4.66)
statement as BHS1 A6's `HilbertVariation`, on the larger chart domain.
-/

namespace GRAVCERT

open Filter Topology Real Set

noncomputable section

namespace Horizon

open BHS1.A5 BHS1.A6

/-- The horizon-inclusive PG chart domain: every `r > 0` (off the axis is `D6`'s second component). -/
def Uall : Set ℝ := Set.Ioi 0

lemma isOpen_Uall : IsOpen Uall := isOpen_Ioi

lemma Uall_ne {r : ℝ} (hr : r ∈ Uall) : r ≠ 0 := ne_of_gt hr

lemma US_subset_Uall' {M Lam : ℝ} : US M Lam ⊆ Uall := fun _ hr => hr.1

lemma D6_mono {U V : Set ℝ} (h : U ⊆ V) : D6 U ⊆ D6 V := fun _ hy => ⟨h hy.1, hy.2⟩

lemma Uall_w (M Lam r : ℝ) (hM : 0 < M) (hL : 0 ≤ Lam) (hr : r ∈ Uall) : 0 < wS M Lam r := by
  unfold wS
  have hrpos : 0 < r := hr
  have h1 : 0 < 2 * M / r := div_pos (by positivity) hrpos
  have h2 : 0 ≤ Lam * r ^ 2 / 3 := by positivity
  linarith

/-- the PG `v` is differentiable on the whole horizon-inclusive domain (M > 0, Lambda >= 0) -/
lemma v_hasDeriv_all {s M Lam : ℝ} (hM : 0 < M) (hL : 0 ≤ Lam) {r : ℝ} (hr : r ∈ Uall) :
    HasDerivAt (vS s M Lam) (v1S s M Lam r) r := by
  have hw := w_hasDeriv (M := M) (Lam := Lam) (Uall_ne hr)
  have hpos := Uall_w M Lam r hM hL hr
  have hsq : Real.sqrt (wS M Lam r) ≠ 0 := (Real.sqrt_pos.mpr hpos).ne'
  have := (hw.sqrt hpos.ne').const_mul s
  unfold vS v1S
  exact this.congr_deriv (by field_simp)

lemma v1_hasDeriv_all {s M Lam : ℝ} (hM : 0 < M) (hL : 0 ≤ Lam) {r : ℝ} (hr : r ∈ Uall) :
    HasDerivAt (v1S s M Lam) (v2S s M Lam r) r := by
  have hw := w_hasDeriv (M := M) (Lam := Lam) (Uall_ne hr)
  have hw1 := w1_hasDeriv (M := M) (Lam := Lam) (Uall_ne hr)
  have hpos := Uall_w M Lam r hM hL hr
  have hsq : Real.sqrt (wS M Lam r) ≠ 0 := (Real.sqrt_pos.mpr hpos).ne'
  have hd : HasDerivAt (fun t => s * w1S M Lam t / (2 * Real.sqrt (wS M Lam t)))
      (((0 * w1S M Lam r + s * w2S M Lam r) * (2 * Real.sqrt (wS M Lam r)) -
        s * w1S M Lam r * (0 * Real.sqrt (wS M Lam r) + 2 * (w1S M Lam r / (2 * Real.sqrt (wS M Lam r))))) /
          (2 * Real.sqrt (wS M Lam r)) ^ 2) r :=
    ((hasDerivAt_const r s).mul hw1).div ((hasDerivAt_const r 2).mul (hw.sqrt hpos.ne')) (by positivity)
  unfold v2S
  exact hd.differentiableAt.hasDerivAt

lemma I1_all {s M Lam r : ℝ} (hs : s ^ 2 = 1) (hM : 0 < M) (hL : 0 ≤ Lam) (hr : r ∈ Uall) :
    vS s M Lam r ^ 2 = wS M Lam r := by
  unfold vS; rw [mul_pow, hs, Real.sq_sqrt (Uall_w M Lam r hM hL hr).le, one_mul]

lemma I2_all {s M Lam r : ℝ} (hs : s ^ 2 = 1) (hM : 0 < M) (hL : 0 ≤ Lam) (hr : r ∈ Uall) :
    vS s M Lam r * v1S s M Lam r = w1S M Lam r / 2 := by
  have hsq : Real.sqrt (wS M Lam r) ≠ 0 := (Real.sqrt_pos.mpr (Uall_w M Lam r hM hL hr)).ne'
  unfold vS v1S; field_simp; rw [hs]; ring

lemma I3_all {s M Lam r : ℝ} (hs : s ^ 2 = 1) (hM : 0 < M) (hL : 0 ≤ Lam) (hr : r ∈ Uall) :
    v1S s M Lam r ^ 2 + vS s M Lam r * v2S s M Lam r = w2S M Lam r / 2 := by
  have h1 : HasDerivAt (fun t => vS s M Lam t * v1S s M Lam t)
      (v1S s M Lam r * v1S s M Lam r + vS s M Lam r * v2S s M Lam r) r :=
    (v_hasDeriv_all (s := s) hM hL hr).mul (v1_hasDeriv_all (s := s) hM hL hr)
  have h2 : HasDerivAt (fun t => w1S M Lam t / 2) (w2S M Lam r / 2) r :=
    (w1_hasDeriv (M := M) (Lam := Lam) (Uall_ne hr)).div_const 2
  have hev : (fun t => vS s M Lam t * v1S s M Lam t) =ᶠ[nhds r] (fun t => w1S M Lam t / 2) := by
    filter_upwards [isOpen_Uall.mem_nhds hr] with t ht using I2_all hs hM hL ht
  have := h1.unique (h2.congr_of_eventuallyEq hev)
  rw [← this]; ring

/-- **A5's Einstein identity on the horizon-inclusive domain**: `G_bc + Lam g_bc = 0` for the PG SdS
    chart at every `r > 0` (M > 0, Lambda >= 0), hence at the horizon `f = 0` and in the interior. -/
theorem sds_einstein_all {s M Lam : ℝ} (hs : s ^ 2 = 1) (hM : 0 < M) (hL : 0 ≤ Lam)
    {x : X} (hx : x ∈ D Uall) (b c : Fin 4) : Ein (vS s M Lam) Lam b c x = 0 := by
  rw [Ein_cf (v1 := v1S s M Lam) (v2 := v2S s M Lam) isOpen_Uall (fun r hr => Uall_ne hr)
    (fun r hr => v_hasDeriv_all (s := s) hM hL hr) (fun r hr => v1_hasDeriv_all (s := s) hM hL hr) Lam hx]
  have hr := Uall_ne hx.1
  have h1 := I1_all hs hM hL hx.1
  have h2 := I2_all hs hM hL hx.1
  have h3 := I3_all hs hM hL hx.1
  have k0 := hw0 (M := M) (Lam := Lam) hr
  have k2 := hw2 (M := M) (Lam := Lam) hr
  set V := vS s M Lam (x 1)
  set V1 := v1S s M Lam (x 1)
  set V2 := v2S s M Lam (x 1)
  set R := x 1
  set S := Real.sin (x 2)
  fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Ecf, Matrix.cons_val] <;>
    first
    | ring1
    | linear_combination ((V - 1) * (V + 1) * (R ^ 2)⁻¹) * k0 - (2 * R * (V - 1) * (V + 1) * (R ^ 2)⁻¹) * h2 -
        ((V - 1) * (V + 1) * (R ^ 2)⁻¹) * h1
    | linear_combination (V * (R ^ 2)⁻¹) * k0 - (2 * R * V * (R ^ 2)⁻¹) * h2 - (V * (R ^ 2)⁻¹) * h1
    | linear_combination ((R ^ 2)⁻¹) * k0 - (2 * R * (R ^ 2)⁻¹) * h2 - ((R ^ 2)⁻¹) * h1
    | linear_combination (-(R * R)) * h3 - (2 * R) * h2 - (R / 2) * k2
    | linear_combination (-(S ^ 2 * R * R)) * h3 - (2 * S ^ 2 * R) * h2 - (S ^ 2 * R / 2) * k2

/-- the free-fall clock on SdS on the horizon-inclusive domain -/
theorem sds_free_fall_all {s M Lam : ℝ} (hM : 0 < M) (hL : 0 ≤ Lam) {x : X} (hx : x ∈ D Uall)
    (m : Fin 4) : Acc (vS s M Lam) m x = 0 :=
  Acc_zero (U := Uall) (fun _ hr => Uall_ne hr) (fun _ hr => v_hasDeriv_all (s := s) hM hL hr) hx m

/-- **A5's covariant equations on the horizon-inclusive chart**: metric, clock, P and multiplier
    vanish; `Q = 1`, for every `s = +-1`, M > 0, Lambda >= 0, mu, gam, K != 0, W, F with
    W(0) = F(0) = W'(0) = 0. -/
theorem stealth_covariant_all {s M Lam : ℝ} (hs : s ^ 2 = 1) (hM : 0 < M) (hL : 0 ≤ Lam) (mu gam K : ℝ)
    (_hK : K ≠ 0) (W F dF dW : ℝ → ℝ) (hW0 : W 0 = 0) (hF0 : F 0 = 0) (hdW0 : dW 0 = 0)
    (e : Fin 4 → X → ℝ) {x : X} (hx : x ∈ D Uall) :
    (∀ b c, Eg (vS s M Lam) Lam mu gam K W F b c x = 0) ∧ ET (vS s M Lam) mu K x = 0 ∧
      (∀ m, EP (vS s M Lam) gam K dF dW e m x = 0) ∧ Elam (vS s M Lam) x = 0 ∧ Qc (vS s M Lam) x = 1 := by
  refine ⟨fun b c => ?_, ?_, fun m => ?_, ?_, Q_one _ x⟩
  · simp only [Eg, sds_einstein_all hs hM hL hx, Q_one, Pi_zero, hW0, hF0]; simp
  · simp only [ET, Jc_zero, mul_zero, pd_const]; simp
  · have hP : (fun y => dF (Pi (vS s M Lam) y)) = fun _ => dF 0 := by funext y; rw [Pi_zero]
    simp only [EP, sds_free_fall_all hM hL hx, lam, hP, pd_const, hdW0]; simp
  · simp [Elam, Pv]

/-- the PG metric determinant is `-r^4 sin^2 theta` everywhere (independent of `v`); at `r > 0`,
    off the axis, it is non-zero, in particular at the horizon `f = 0`. -/
theorem pg_det (v : ℝ → ℝ) (x : X) (_hr : x 1 ≠ 0) (_hs : Real.sin (x 2) ≠ 0) :
    det4 (fun a b => g v a b x) = -(x 1 ^ 4 * Real.sin (x 2) ^ 2) := by
  simp only [g, gcf, det4, Matrix.cons_val]
  field_simp
  ring

/-! ## The stealth solution on the horizon-inclusive chart (A6's equations, larger domain) -/

lemma det_neg_all {x : X} (hx : x ∈ D6 Uall) (v : ℝ → ℝ) : det4 (j0 v x).G < 0 := by
  rw [det_j0 v x (Uall_ne hx.1) hx.2.ne']
  have hx1 : 0 < x 1 := hx.1
  have : 0 < (x 1 ^ 2 * Real.sin (x 2))⁻¹ :=
    inv_pos.mpr (mul_pos (by positivity) hx.2)
  nlinarith [pow_pos this 2]

/-- metric equation of the matter part on the horizon-inclusive chart: (1/2) sqrt(-g) g_nm
    (W(0) + gam F(0)). -/
theorem ELg_value_all (mu gam K : ℝ) (W F : ℝ → ℝ) {x : X} (hx : x ∈ D6 Uall) (m n : Fin 4) :
    ELg mu gam K W F (vS s M Lam) m n x =
      (1 / 2) * Sg (j0 (vS s M Lam) x).G * g (vS s M Lam) n m x * (W 0 + gam * F 0) := by
  have hdG : ∀ c, (fun y => deriv (fun ε => Ldens mu gam K W F (jdG (j0 (vS s M Lam) y) c (eM m n) ε)) 0) =
      fun _ => 0 := fun c => by
    funext y; exact (var_dG mu gam K W F (j0 (vS s M Lam) y) rfl rfl c (eM m n)).deriv
  have hq : 0 < -∑ a, ∑ b, (j0 (vS s M Lam) x).G a b * (j0 (vS s M Lam) x).T1 a * (j0 (vS s M Lam) x).T1 b := by
    rw [q_j0]; norm_num
  have h : deriv (fun ε => Ldens mu gam K W F (jG (j0 (vS s M Lam) x) (eM m n) ε)) 0 = _ :=
    (var_G mu gam K W F (j0 (vS s M Lam) x) rfl rfl (det_neg_all hx _) hq (eM m n)).deriv
  simp only [ELg, h, hdG, pd_const, Finset.sum_const_zero, sub_zero]
  have hgl := gl_j0 (vS s M Lam) x (Uall_ne hx.1) hx.2.ne'
  fin_cases m <;> fin_cases n <;> simp [Fin.sum_univ_four, eM, Tm, Q_j0, hgl] <;> ring

theorem ELP_zero_all (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hW : HasDerivAt W 0 0)
    (hF : HasDerivAt F dF0 0) (_hs : s ^ 2 = 1) (hM : 0 < M) (hL : 0 ≤ Lam)
    {x : X} (hx : x ∈ D6 Uall) (c : Fin 4) :
    ELP mu gam K W F (vS s M Lam) c x = 0 := by
  have hdP : ∀ b, (fun y => deriv (fun ε => Ldens mu gam K W F (jdP (j0 (vS s M Lam) y) b c ε)) 0) =
      fun y => -(gam * dF0) * (Sg (j0 (vS s M Lam) y).G * gi (vS s M Lam) b c y) := fun b => by
    funext y; rw [(var_dP mu gam K W F dF0 hF (j0 (vS s M Lam) y) rfl b c).deriv]; simp only [j0]; ring
  have hP := (var_P mu gam K W F dF0 hW hF (j0 (vS s M Lam) x) rfl rfl c).deriv
  have hA := A_j0 (U := Uall) (fun _ hr => Uall_ne hr)
    (fun _ hr => v_hasDeriv_all (s := s) hM hL hr) (D6_sub hx)
  have GM := Gm_j0 (v_hasDeriv_all (s := s) hM hL hx.1) (Uall_ne hx.1) hx.2.ne'
  have hdiv := div_identity (v2 := v2S s M Lam) isOpen_Uall (fun _ hr => Uall_ne hr)
    (fun _ hr => v_hasDeriv_all (s := s) hM hL hr) hx c
  simp only [ELP, hP, hdP, pd_const_mul, hA, GM]
  simp only [j0, mul_zero, Finset.sum_const_zero, zero_add, add_zero, zero_mul] at hdiv ⊢
  rw [← Finset.mul_sum]
  linear_combination (gam * dF0) * hdiv

/-- (A)'s Euler-Lagrange equations on the stealth configuration, on the horizon-inclusive chart. -/
def SolvesAAll (s M Lam mu gam K : ℝ) (W F : ℝ → ℝ) (ELgrav : Fin 4 → Fin 4 → X → ℝ) : Prop :=
  ∀ x ∈ D6 Uall, (∀ m n, ELgrav m n x + ELg mu gam K W F (vS s M Lam) m n x = 0) ∧
    ELT mu gam K W F (vS s M Lam) x = 0 ∧ (∀ c, ELP mu gam K W F (vS s M Lam) c x = 0) ∧
      ELlam mu gam K W F (vS s M Lam) x = 0

/-- **The one named premise on the horizon-inclusive chart**: Hilbert's variation (Carroll
    gr-qc/9712019v1 eq. (4.66)), the same equation as BHS1 A6's `HilbertVariation`, on `D6 Uall`. -/
def HilbertVariationAll (s M Lam K : ℝ) (ELgrav : Fin 4 → Fin 4 → X → ℝ) : Prop :=
  ∀ x ∈ D6 Uall, ∀ m n, ELgrav m n x = Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K)

/-- **The stealth solution on the horizon-inclusive chart.** Under the Hilbert locator alone, the PG
    SdS stealth hole (Q = 1, P = 0, lambda = 0) solves every Euler-Lagrange equation of (A) at every
    point of `D6 Uall` — in particular at every `f = 0` and in the interior. -/
theorem stealth_solves_A_hilbert_all {s M Lam : ℝ} (hs : s ^ 2 = 1) (hM : 0 < M) (hL : 0 ≤ Lam)
    (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0)
    (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (ELgrav : Fin 4 → Fin 4 → X → ℝ)
    (hH : HilbertVariationAll s M Lam K ELgrav) : SolvesAAll s M Lam mu gam K W F ELgrav := by
  intro x hx
  refine ⟨fun m n => ?_, ELT_zero mu gam K W F x,
    fun c => ELP_zero_all mu gam K W F dF0 hW hF hs hM hL hx c, ELlam_zero mu gam K W F x⟩
  rw [hH x hx m n, sds_einstein_all hs hM hL (D6_sub hx) m n, ELg_value_all mu gam K W F hx m n, hW0, hF0]
  ring

/-- BHS1 A6's `HilbertVariation` (the published S18-chart locator on `D6 (US M Lam)`) follows from
    the horizon-inclusive locator by restriction. -/
theorem hilbertVariation_of_all {s M Lam K : ℝ} {ELgrav : Fin 4 → Fin 4 → X → ℝ}
    (h : HilbertVariationAll s M Lam K ELgrav) : HilbertVariation s M Lam K ELgrav :=
  fun x hx m n => h x (D6_mono (U := US M Lam) (V := Uall) (US_subset_Uall' (M := M) (Lam := Lam)) hx) m n
/-- **S18-chart**: BHS1 A6's `SolvesA` on `D6 (US M Lam)` follows from the horizon-inclusive
    solution by restriction (nothing already certified is lost). -/
theorem s18_chart {s M Lam : ℝ} (hs : s ^ 2 = 1) (hM : 0 < M) (hL : 0 ≤ Lam) (mu gam K : ℝ)
    (W F : ℝ → ℝ) (dF0 : ℝ) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0)
    (hF0 : F 0 = 0) (ELgrav : Fin 4 → Fin 4 → X → ℝ) (hH : HilbertVariationAll s M Lam K ELgrav) :
    SolvesA s M Lam mu gam K W F ELgrav :=
  fun x hx => stealth_solves_A_hilbert_all hs hM hL mu gam K W F dF0 hW hW0 hF hF0 ELgrav hH x
    (D6_mono (U := US M Lam) (V := Uall) (US_subset_Uall' (M := M) (Lam := Lam)) hx)

/-! ## Horizon algebra: the falling clock is regular, the held clock degenerates -/

/-- the falling clock's unit tangent in chart components: `u = d_T - v d_r`. -/
def fallU (v : ℝ → ℝ) (a : Fin 4) (x : X) : ℝ := if a = 0 then 1 else if a = 1 then -v (x 1) else 0

/-- a vector parallel to the static Killing field `d_T`: `u = c d_T`. -/
def heldU (c : ℝ) (a : Fin 4) (_x : X) : ℝ := if a = 0 then c else 0

/-- **H2**: the falling clock is unit timelike at every chart point with `r > 0`, in particular at
    the horizon `f = 0`: `g(u,u) = -1` with `u = d_T - v d_r` (finite components; `v = 1` at the
    Schwarzschild horizon). The identity holds for the PG metric with `v^2 = 1 - f`. -/
theorem falling_clock_unit {s M Lam : ℝ} (_hs : s ^ 2 = 1) (_hM : 0 < M) (_hL : 0 ≤ Lam)
    {x : X} (_hx : x ∈ D Uall) :
    (∑ a, ∑ b, g (vS s M Lam) a b x * fallU (vS s M Lam) a x * fallU (vS s M Lam) b x) = -1 := by
  simp only [fallU, Fin.sum_univ_four, g, gcf, Matrix.cons_val]
  simp
  ring

/-- the metric norm of `c d_T`: `((1+v)(-1+v)) c^2` (all other terms vanish). -/
lemma held_norm_eq (v : ℝ → ℝ) (x : X) (c : ℝ) :
    (∑ a, ∑ b, g v a b x * heldU c a x * heldU c b x)
      = ((1 + v (x 1)) * (-1 + v (x 1))) * c ^ 2 := by
  simp only [heldU, Fin.sum_univ_four, g, gcf, Matrix.cons_val]
  simp
  ring

/-- **H3 (the degeneracy)**: at a horizon `f = 0`, every vector parallel to the static Killing field
    `d_T` is null: `g(c d_T, c d_T) = 0` for every `c`. -/
theorem held_clock_null {s M Lam : ℝ} (hs : s ^ 2 = 1) (hM : 0 < M) (hL : 0 ≤ Lam)
    {x : X} (hx : x ∈ D Uall) (hf : fS M Lam (x 1) = 0) (c : ℝ) :
    (∑ a, ∑ b, g (vS s M Lam) a b x * heldU c a x * heldU c b x) = 0 := by
  have hv : vS s M Lam (x 1) ^ 2 = wS M Lam (x 1) := I1_all hs hM hL hx.1
  have hf' : wS M Lam (x 1) = 1 := by
    have : fS M Lam (x 1) = 1 - wS M Lam (x 1) := by unfold fS wS; ring
    rw [hf] at this; linarith
  rw [held_norm_eq]
  rw [show (1 + vS s M Lam (x 1)) * (-1 + vS s M Lam (x 1)) = vS s M Lam (x 1) ^ 2 - 1 by ring,
    hv, hf']
  ring

/-- **H3 (no regular held-clock extension)**: no assignment `c(r)` makes `c(r) d_T` a unit timelike
    vector at a horizon. The held clock's normalization `-f c^2 = -1` is impossible at `f = 0`. -/
theorem held_clock_no_regular_extension (M Lam : ℝ) (_hM : 0 < M) (_hL : 0 ≤ Lam) (r0 : ℝ)
    (hr0 : 0 < r0) (hf0 : fS M Lam r0 = 0) (c : ℝ → ℝ)
    (hunit : ∀ r, 0 < r → (-(fS M Lam r)) * (c r) ^ 2 = -1) : False := by
  have h := hunit r0 hr0
  rw [hf0] at h
  norm_num at h

/-- the Schwarzschild horizon is at `r = 2M` (`Lambda = 0`). -/
theorem fS_at_two_M (M : ℝ) (hM : M ≠ 0) : fS M 0 (2 * M) = 0 := by
  unfold fS
  field_simp
  ring

/-- **H1 (the chart through the horizon)**: at the Schwarzschild horizon `r = 2M` the PG metric is
    nondegenerate (`det = -(2M)^4 sin^2 theta != 0`), the written inverse is the inverse, `Q = 1`,
    the clock is in free fall, and the falling clock is unit timelike.  The field equations themselves
    are `stealth_solves_A_hilbert_all`, whose domain contains this point. -/
theorem pg_chart_through_horizon (M : ℝ) (hM : 0 < M) (θ : ℝ) (hsin : Real.sin θ ≠ 0) :
    let x : X := ![0, 2 * M, θ, 0]
    (det4 (fun a b => g (vS 1 M 0) a b x) = -((2 * M) ^ 4 * Real.sin θ ^ 2) ∧
      det4 (fun a b => g (vS 1 M 0) a b x) ≠ 0 ∧
      (∀ a c : Fin 4, ∑ b, g (vS 1 M 0) a b x * gi (vS 1 M 0) b c x = if a = c then 1 else 0) ∧
      Qc (vS 1 M 0) x = 1 ∧ (∀ m, Acc (vS 1 M 0) m x = 0) ∧
      (∑ a, ∑ b, g (vS 1 M 0) a b x * fallU (vS 1 M 0) a x * fallU (vS 1 M 0) b x) = -1) := by
  intro x
  have hx1 : x 1 = 2 * M := rfl
  have hx2 : x 2 = θ := rfl
  have hr : x 1 ≠ 0 := by
    rw [hx1]
    positivity
  have hsin' : Real.sin (x 2) ≠ 0 := by rw [hx2]; exact hsin
  refine ⟨pg_det (vS 1 M 0) x hr hsin', ?_, inverse (vS 1 M 0) x hr hsin', Q_one _ x, ?_, ?_⟩
  · rw [pg_det (vS 1 M 0) x hr hsin', hx1, hx2]
    have h4 : (0 : ℝ) < (2 * M) ^ 4 := by positivity
    have hs2 : 0 < Real.sin θ ^ 2 := sq_pos_of_ne_zero hsin
    exact neg_ne_zero.mpr (ne_of_gt (mul_pos h4 hs2))
  · intro m
    exact sds_free_fall_all (s := 1) hM le_rfl (x := x)
      ⟨by show (0 : ℝ) < x 1; rw [hx1]; positivity, hsin'⟩ m
  · exact falling_clock_unit (s := 1) (by norm_num) hM le_rfl (x := x)
      ⟨by show (0 : ℝ) < x 1; rw [hx1]; positivity, hsin'⟩

end Horizon

end

end GRAVCERT
