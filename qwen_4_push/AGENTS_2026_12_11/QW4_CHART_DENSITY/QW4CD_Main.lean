import QW4CD_Geom

/-!
# QW4CD_Main: the unfixed-chart density is SLP1's `Dbulk` up to a divergence, and its A slot

Lane QW4_CHART_DENSITY, wave 2026-12-11. Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

What is proved here, for ds^2 = -N^2 dt^2 + A^2 dr^2 + R^2 dOmega^2 with N, A, R INDEPENDENT:

* `ident3`: the algebraic contraction identity  n a R^2 (Rs/2 - Lam) = gravU - d/dr[(R^2 N' + 2 N R R')/A];
* `leh3`: HIL1's own Hilbert density is  sin(theta) (gravU - fluxD)/(2K);
* `chart_is_bulk`: 2K (LEH + sqrt(-g) Ldark) = sin(theta) (Dbulk - fluxD), i.e. SLP1's `Dbulk` IS the chart
  density up to the divergence, with A and R independent (no gauge fixing);
* `a_slot3`: the A slot of `Dbulk` is N Erad (SLP1's L2, reused);
* `dFlux`, `elA_chart`: the A slot of the whole chart density is N Erad minus `fluxDa`, the A-derivative of the
  divergence;
* `fluxDa_total`: `fluxDa` is exactly the r-derivative of -(R^2 N' + 2 N R R')/A^2, so the divergence's A-slot
  contribution is a total r-derivative and drops from the local equation;
* the planted exact-rational jets (de Sitter, flat, G1) and the isotropic link to SRA1's proved `RsS`.
-/

noncomputable section
namespace QW4CD
open BHS1.A5 BHS1.A6 HIL1 MeasureTheory
open scoped ContDiff

variable {U : Set ℝ} {N A R : ℝ → ℝ}

/-- C6: the chart identity. `n a R^2 (Rs/2 - Lam) = gravU - fluxD` for all slots with n, a, R nonzero. -/
theorem ident3 (n n1 n2 a a1 a2 rr r1 r2 Lam : ℝ) (hn : n ≠ 0) (ha : a ≠ 0) (hr : rr ≠ 0) :
    n * a * rr ^ 2 * (RsU n n1 n2 a a1 a2 rr r1 r2 / 2 - Lam) =
      gravU Lam n n1 a r1 rr - fluxD n n1 n2 a a1 rr r1 r2 := by
  unfold RsU gravU fluxD
  field_simp
  ring

/-- C7: the record's Hilbert density on the unfixed static chart, with the divergence removed. -/
theorem leh3 (hS : SData3 U N A R) {x : X} (hx : x ∈ D6 U) (Lam K : ℝ) (hK : K ≠ 0) :
    LEH Lam K (sG3 N A R) x =
      Real.sin (x 2) * (gravU Lam (N (x 1)) (deriv N (x 1)) (A (x 1)) (deriv R (x 1)) (R (x 1))
        - fluxD (N (x 1)) (deriv N (x 1)) (deriv (deriv N) (x 1)) (A (x 1)) (deriv A (x 1))
          (R (x 1)) (deriv R (x 1)) (deriv (deriv R) (x 1))) / (2 * K) := by
  have h := ident3 (N (x 1)) (deriv N (x 1)) (deriv (deriv N) (x 1)) (A (x 1)) (deriv A (x 1))
    (deriv (deriv A) (x 1)) (R (x 1)) (deriv R (x 1)) (deriv (deriv R) (x 1)) Lam
    (hS.N_pos _ hx.1).ne' (hS.A_pos _ hx.1).ne' (hS.R_pos _ hx.1).ne'
  unfold LEH
  rw [sq3 hS hx, Rs3 hS hx]
  linear_combination (Real.sin (x 2) / (2 * K)) * h

/-- C8 (main of Task 1): SLP1's `Dbulk` is HIL1's chart density minus the divergence, with N, A, R independent.
No gauge fixing anywhere in the statement or the proof. -/
theorem chart_is_bulk (hS : SData3 U N A R) {x : X} (hx : x ∈ D6 U) (a0 Lam mu K : ℝ) (hK : K ≠ 0) :
    2 * K * (LEH Lam K (sG3 N A R) x +
        HIL1.sq (sG3 N A R) x * Ldark a0 mu K (N (x 1)) (deriv N (x 1)) (A (x 1))) =
      Real.sin (x 2) * (Db3 a0 Lam mu (N (x 1)) (deriv N (x 1)) (A (x 1)) (deriv R (x 1)) (R (x 1))
        - fluxD (N (x 1)) (deriv N (x 1)) (deriv (deriv N) (x 1)) (A (x 1)) (deriv A (x 1))
          (R (x 1)) (deriv R (x 1)) (deriv (deriv R) (x 1))) := by
  have hN := hS.N_pos _ hx.1
  have hA := hS.A_pos _ hx.1
  have hR := hS.R_pos _ hx.1
  rw [leh3 hS hx Lam K hK, sq3 hS hx]
  unfold Ldark Db3 SLP1.Dbulk gravU
  field_simp
  ring

/-- C9: the A slot of `Dbulk` is N Erad (SLP1's L2, reused with SLP1's own proof). -/
theorem a_slot3 (ha0 : 0 < a0) (hn : 0 < n) (ha : 0 < a) (Lam mu n1 r1 rr : ℝ) :
    HasDerivAt (fun x => Db3 a0 Lam mu n n1 x r1 rr) (n * SLP1.Erad a0 Lam mu n n1 a r1 rr) a :=
  SLP1.dbulk_dA ha0 hn ha Lam mu n1 r1 rr

/-- a two-term rational derivative: d/da [c/a + d/a^2] = -c/a^2 - 2d/a^3. -/
lemma hasDerivAt_rat (c d : ℝ) {a : ℝ} (ha : a ≠ 0) :
    HasDerivAt (fun x : ℝ => c / x + d / x ^ 2) (-c / a ^ 2 - 2 * d / a ^ 3) a := by
  have h1 : HasDerivAt (fun x : ℝ => c / x) (-c / a ^ 2) a := by
    have h := (hasDerivAt_const a c).div (hasDerivAt_id' a) ha
    refine h.congr_deriv ?_
    field_simp
    ring
  have hx2 : HasDerivAt (fun x : ℝ => x ^ 2) (2 * a) a := by
    simpa using hasDerivAt_pow 2 a
  have h2 : HasDerivAt (fun x : ℝ => d / x ^ 2) (-(2 * d) / a ^ 3) a := by
    have h := (hasDerivAt_const a d).div hx2 (pow_ne_zero 2 ha)
    refine h.congr_deriv ?_
    field_simp
    ring
  have h := h1.add h2
  have e1 : ((fun x : ℝ => c / x) + fun x : ℝ => d / x ^ 2) = fun x : ℝ => c / x + d / x ^ 2 := by
    funext x; rfl
  have e2 : -c / a ^ 2 + -(2 * d) / a ^ 3 = -c / a ^ 2 - 2 * d / a ^ 3 := by ring
  rw [e1, e2] at h
  exact h

/-- C10a: the A-derivative of the divergence. -/
theorem dFlux (n n1 n2 a1 rr r1 r2 : ℝ) {a : ℝ} (ha : a ≠ 0) :
    HasDerivAt (fun x => fluxD n n1 n2 x a1 rr r1 r2) (fluxDa n n1 n2 a a1 rr r1 r2) a := by
  set c : ℝ := n2 * rr ^ 2 + 2 * n * r1 ^ 2 + 2 * rr * n * r2 + 4 * rr * n1 * r1 with hc
  set d : ℝ := -(rr * a1 * (rr * n1 + 2 * n * r1)) with hd
  have h := hasDerivAt_rat c d ha
  have h2 : HasDerivAt (fun x => fluxD n n1 n2 x a1 rr r1 r2) (-c / a ^ 2 - 2 * d / a ^ 3) a := by
    refine h.congr_of_eventuallyEq ?_
    filter_upwards [isOpen_ne.mem_nhds ha] with x hx
    unfold fluxD
    rw [hc, hd]
    field_simp
    ring
  refine h2.congr_deriv ?_
  unfold fluxDa
  rw [hc, hd]
  field_simp
  ring

/-- C10 (main): the A slot of the whole chart density is N Erad minus the A-derivative of the divergence. -/
theorem elA_chart (ha0 : 0 < a0) (hn : 0 < n) (ha : 0 < a) (Lam mu n1 n2 a1 r1 rr r2 : ℝ) :
    HasDerivAt (fun x => Db3 a0 Lam mu n n1 x r1 rr - fluxD n n1 n2 x a1 rr r1 r2)
      (n * SLP1.Erad a0 Lam mu n n1 a r1 rr - fluxDa n n1 n2 a a1 rr r1 r2) a :=
  (a_slot3 ha0 hn ha Lam mu n1 r1 rr).sub (dFlux n n1 n2 a1 rr r1 r2 ha.ne')

/-- C10b: `fluxDa` is the r-derivative of -(R^2 N' + 2 N R R')/A^2, i.e. the divergence's A-slot contribution
is a total r-derivative: it drops from the local equation. -/
theorem fluxDa_total (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) {y : X} (hy : y ∈ D6 U) :
    fluxDa (N (y 1)) (N1 (y 1)) (N2 (y 1)) (A (y 1)) (A1 (y 1)) (R (y 1)) (R1 (y 1)) (R2 (y 1)) =
      deriv (fun t => -((R t) ^ 2 * N1 t + 2 * N t * R t * R1 t) / (A t) ^ 2) (y 1) := by
  have hN : N (y 1) ≠ 0 := (hH.Np _ hy.1).ne'
  have hA : A (y 1) ≠ 0 := (hH.Ap _ hy.1).ne'
  have hR : R (y 1) ≠ 0 := (hH.Rp _ hy.1).ne'
  have hN2 : N (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 hN
  have hA2 : A (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 hA
  have hR2 : R (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 hR
  have e1 := hH.dN _ hy.1
  have e2 := hH.dN1 _ hy.1
  have e3 := hH.dA _ hy.1
  have e4 := hH.dA1 _ hy.1
  have e5 := hH.dR _ hy.1
  have e6 := hH.dR1 _ hy.1
  symm
  unfold fluxDa
  hd_close2

/-! ## Planted exact-rational jets (from cd_sympy_check.py, K3/K4) -/

/-- C11: de Sitter jet, r = 1, Lam = 9/4: RsU = 9 = 4 Lam. -/
theorem planted_dS : RsU (1 / 2) (-(3 / 2)) (-6) 2 6 60 1 1 0 = 9 := by
  unfold RsU; norm_num

/-- C11: gravU = -5/2 at the de Sitter jet. -/
theorem planted_dS_grav : gravU (9 / 4) (1 / 2) (-(3 / 2)) 2 1 1 = -(5 / 2) := by
  unfold gravU; norm_num

/-- C11: fluxD = -19/4 at the de Sitter jet. -/
theorem planted_dS_flux : fluxD (1 / 2) (-(3 / 2)) (-6) 2 6 1 1 0 = -(19 / 4) := by
  unfold fluxD; norm_num

/-- C11: the identity at the de Sitter jet: n a R^2 (Rs/2 - Lam) = 9/4. -/
theorem planted_dS_ident :
    (1 / 2 : ℝ) * 2 * 1 ^ 2 * (RsU (1 / 2) (-(3 / 2)) (-6) 2 6 60 1 1 0 / 2 - 9 / 4) = 9 / 4 := by
  rw [planted_dS]; norm_num

/-- C12: flat jet, r = 2, Lam = 1: RsU = 0. -/
theorem planted_flat : RsU 1 0 0 1 0 0 2 1 0 = 0 := by
  unfold RsU; norm_num

/-- C12: gravU = -2 at the flat jet. -/
theorem planted_flat_grav : gravU 1 1 0 1 1 2 = -2 := by
  unfold gravU; norm_num

/-- C12: fluxD = 2 at the flat jet. -/
theorem planted_flat_flux : fluxD 1 0 0 1 0 2 1 0 = 2 := by
  unfold fluxD; norm_num

/-- C12: the identity at the flat jet: n a R^2 (Rs/2 - Lam) = -4. -/
theorem planted_flat_ident : (1 : ℝ) * 1 * 2 ^ 2 * (RsU 1 0 0 1 0 0 2 1 0 / 2 - 1) = -4 := by
  rw [planted_flat]; norm_num

/-- C13: generic rational jet G1: RsU = 20276/30625 (cd_sympy_check.out, K3/K4). -/
theorem planted_G1 :
    RsU (3 / 2) (1 / 2) (-(1 / 3)) (5 / 2) (-(1 / 4)) (2 / 7) (7 / 4) (3 / 5) (-(2 / 9)) = 20276 / 30625 := by
  unfold RsU; norm_num

/-- C13: the identity holds exactly at G1 (both sides -31047/16000). -/
theorem planted_G1_ident :
    (3 / 2 : ℝ) * (5 / 2) * (7 / 4) ^ 2 *
        (RsU (3 / 2) (1 / 2) (-(1 / 3)) (5 / 2) (-(1 / 4)) (2 / 7) (7 / 4) (3 / 5) (-(2 / 9)) / 2 - 1 / 2)
      = -(31047 / 16000) := by
  rw [planted_G1]; norm_num

/-- C14: the first-order radial residual of the chart-derived equation is SLP1's E1 (SLP1's L4b, reused). -/
theorem E1_weak {a0 : ℝ} (ha0 : 0 < a0) (Lam mu r φ ψ φ1 ψ1 : ℝ) :
    HasDerivAt (SLP1.weak a0 Lam mu r φ ψ φ1 ψ1) (SLP1.E1 Lam r φ1 ψ1) 0 :=
  SLP1.weak_first_order ha0 Lam mu r φ ψ φ1 ψ1

/-- the isotropic (gauge-fixed) Ricci scalar in slots: RsU with R = r A, i.e. A = B and R = r B of SRA1. -/
def RsIso (n n1 n2 a a1 a2 r : ℝ) : ℝ :=
  RsU n n1 n2 a a1 a2 (r * a) (a + r * a1) (2 * a1 + r * a2)

/-- the isotropic link: on the slice R = r A the unfixed Ricci scalar IS the gauge-fixed one. This is the
control for twin T1 (which claims the same equality off the slice). -/
theorem Rs_iso_link (n n1 n2 a a1 a2 r : ℝ) :
    RsU n n1 n2 a a1 a2 (r * a) (a + r * a1) (2 * a1 + r * a2) = RsIso n n1 n2 a a1 a2 r := rfl

end QW4CD
end

/-! qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word. -/
