import QW4CD_Main

/-!
# QW4CD_Sources: the restored source terms — baryon radial pressure, layer stress, the gamma term

Lane QW4_CHART_DENSITY, wave 2026-12-11. Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Task 2 of the frozen criteria: restore the three terms the static lanes set to zero and prove, as far as this
lane can, exactly what each adds to the A-slot (radial) equation and what vanishes at zero.

Every source here is a matter density of the chart, `D = 2K sqrt(-g) L_m = 2K n a R^2 L_m` per sin theta, so the
A slot is  d/da D / n = 2K R^2 (L_m + a dL_m/da).  The statements below are the exact derivatives.
-/

noncomputable section
namespace QW4CD
open BHS1.A5 BHS1.A6 HIL1 MeasureTheory
open scoped ContDiff

/-- C15: a conserved baryon fluid with number density m = M/(A R^2) and energy density rho(m): the A-slot
source is 2K n R^2 p with p = m rho'(m) - rho(m), the fluid's radial pressure. -/
theorem baryon_src (K M : ℝ) {rho : ℝ → ℝ} {a rr rho' : ℝ} {n : ℝ} (ha : a ≠ 0) (hr : rr ≠ 0)
    (hrho : HasDerivAt rho rho' (M / (a * rr ^ 2))) :
    HasDerivAt (fun x => -2 * K * n * x * rr ^ 2 * rho (M / (x * rr ^ 2)))
      (n * (2 * K * rr ^ 2 * (M / (a * rr ^ 2) * rho' - rho (M / (a * rr ^ 2))))) a := by
  have hne : a * rr ^ 2 ≠ 0 := mul_ne_zero ha (pow_ne_zero 2 hr)
  have h1 : HasDerivAt (fun x : ℝ => x * rr ^ 2) (rr ^ 2) a := by
    simpa using (hasDerivAt_id' a).mul_const (rr ^ 2)
  have h2 : HasDerivAt (fun x : ℝ => M / (x * rr ^ 2))
      ((0 * (a * rr ^ 2) - M * rr ^ 2) / (a * rr ^ 2) ^ 2) a :=
    (hasDerivAt_const a M).div h1 hne
  have hm : HasDerivAt (fun x : ℝ => M / (x * rr ^ 2)) (-(M / (a * rr ^ 2) / a)) a := by
    refine h2.congr_deriv ?_
    field_simp
    ring
  have hc : HasDerivAt (fun x : ℝ => rho (M / (x * rr ^ 2))) (rho' * (-(M / (a * rr ^ 2) / a))) a :=
    hrho.comp a hm
  have h3 : HasDerivAt (fun x : ℝ => x * rho (M / (x * rr ^ 2)))
      (1 * rho (M / (a * rr ^ 2)) + a * (rho' * (-(M / (a * rr ^ 2) / a)))) a :=
    (hasDerivAt_id' a).mul hc
  have h4 : HasDerivAt (fun x : ℝ => (-2 * K * n * rr ^ 2) * (x * rho (M / (x * rr ^ 2))))
      ((-2 * K * n * rr ^ 2) *
        (1 * rho (M / (a * rr ^ 2)) + a * (rho' * (-(M / (a * rr ^ 2) / a))))) a :=
    h3.const_mul (-2 * K * n * rr ^ 2)
  have hfun : (fun x : ℝ => -2 * K * n * x * rr ^ 2 * rho (M / (x * rr ^ 2)))
      = fun x => (-2 * K * n * rr ^ 2) * (x * rho (M / (x * rr ^ 2))) := by
    funext x; ring
  rw [hfun]
  refine h4.congr_deriv ?_
  field_simp
  ring

/-- C15b: a pressureless dust fluid rho = c m (m = M/(A R^2)) adds nothing to the A slot at every order. -/
theorem dust_src (K c M : ℝ) (n : ℝ) {a rr : ℝ} (ha : a ≠ 0) (hr : rr ≠ 0) :
    HasDerivAt (fun x => -2 * K * n * x * rr ^ 2 * (c * (M / (x * rr ^ 2)))) 0 a := by
  have hne : a ≠ 0 := ha
  refine (hasDerivAt_const a (-2 * K * n * c * M)).congr_of_eventuallyEq ?_
  filter_upwards [isOpen_ne.mem_nhds ha] with x hx
  first | field_simp | (field_simp; ring)

/-- C15c: the dust reading of `baryon_src`: rho = c * id has p = m c - c m = 0. -/
theorem dust_pressure (c m : ℝ) : m * c - c * m = 0 := by ring

/-- C16a: a tangential-only layer, density sigma(m_t) with m_t = Mt/R^2 (no A-dependence in the compression):
the A-slot source is -2K n R^2 sigma, i.e. its radial stress is minus its density. -/
theorem layer_tang_A (K Mt : ℝ) {sigma : ℝ → ℝ} {n a rr : ℝ} :
    HasDerivAt (fun x => -2 * K * n * x * rr ^ 2 * sigma (Mt / rr ^ 2))
      (n * (-2 * K * rr ^ 2 * sigma (Mt / rr ^ 2))) a := by
  have h3 : HasDerivAt (fun x : ℝ => (-2 * K * n * rr ^ 2 * sigma (Mt / rr ^ 2)) * x)
      (-2 * K * n * rr ^ 2 * sigma (Mt / rr ^ 2)) a := by
    have h := (hasDerivAt_const a (-2 * K * n * rr ^ 2 * sigma (Mt / rr ^ 2))).mul (hasDerivAt_id' a)
    have e1 : ((fun x : ℝ => (-2 * K * n * rr ^ 2 * sigma (Mt / rr ^ 2))) * fun x : ℝ => x)
        = fun x : ℝ => (-2 * K * n * rr ^ 2 * sigma (Mt / rr ^ 2)) * x := by funext x; rfl
    have e2 : (0 * a + -2 * K * n * rr ^ 2 * sigma (Mt / rr ^ 2) * 1)
        = -2 * K * n * rr ^ 2 * sigma (Mt / rr ^ 2) := by ring
    rw [e1, e2] at h
    exact h
  have hfun : (fun x : ℝ => -2 * K * n * x * rr ^ 2 * sigma (Mt / rr ^ 2))
      = fun x => (-2 * K * n * rr ^ 2 * sigma (Mt / rr ^ 2)) * x := by
    funext x; ring
  rw [hfun]
  refine h3.congr_deriv ?_
  ring

/-- C16b: the same tangential layer in the R slot: 4K n A R p_t with p_t = m_t sigma' - sigma. -/
theorem layer_tang_R (K Mt : ℝ) {sigma : ℝ → ℝ} {a rr rr' : ℝ} {n : ℝ} (ha : a ≠ 0) (hr : rr ≠ 0)
    (hs : HasDerivAt sigma rr' (Mt / rr ^ 2)) :
    HasDerivAt (fun x => -2 * K * n * a * x ^ 2 * sigma (Mt / x ^ 2))
      (4 * K * n * a * rr * (Mt / rr ^ 2 * rr' - sigma (Mt / rr ^ 2))) rr := by
  have hne : rr ^ 2 ≠ 0 := pow_ne_zero 2 hr
  have h1 : HasDerivAt (fun x : ℝ => x ^ 2) (2 * rr) rr := by
    simpa using hasDerivAt_pow 2 rr
  have h2 : HasDerivAt (fun x : ℝ => Mt / x ^ 2)
      ((0 * (rr ^ 2) - Mt * (2 * rr)) / (rr ^ 2) ^ 2) rr :=
    (hasDerivAt_const rr Mt).div h1 hne
  have hm : HasDerivAt (fun x : ℝ => Mt / x ^ 2) (-(Mt / (rr ^ 2) / rr * 2)) rr := by
    refine h2.congr_deriv ?_
    field_simp
    ring
  have hc : HasDerivAt (fun x : ℝ => sigma (Mt / x ^ 2)) (rr' * (-(Mt / (rr ^ 2) / rr * 2))) rr :=
    hs.comp rr hm
  have h3 : HasDerivAt (fun x : ℝ => x ^ 2 * sigma (Mt / x ^ 2))
      (2 * rr * sigma (Mt / rr ^ 2) + rr ^ 2 * (rr' * (-(Mt / (rr ^ 2) / rr * 2)))) rr :=
    h1.mul hc
  have h4 : HasDerivAt (fun x : ℝ => (-2 * K * n * a) * (x ^ 2 * sigma (Mt / x ^ 2)))
      ((-2 * K * n * a) *
        (2 * rr * sigma (Mt / rr ^ 2) + rr ^ 2 * (rr' * (-(Mt / (rr ^ 2) / rr * 2))))) rr :=
    h3.const_mul (-2 * K * n * a)
  have hfun : (fun x : ℝ => -2 * K * n * a * x ^ 2 * sigma (Mt / x ^ 2))
      = fun x => (-2 * K * n * a) * (x ^ 2 * sigma (Mt / x ^ 2)) := by
    funext x; ring
  rw [hfun]
  refine h4.congr_deriv ?_
  field_simp
  ring

/-- C16c: the layer split. For a density that depends on the radial compression m_r = M_r/(A R^2) only, the
A slot sees p_r = m_r d_r rho - rho; the tangential compression (m_t = M_t/R^2) never enters the A slot. -/
theorem layer_A_radial (K Mr : ℝ) {rho : ℝ → ℝ} {a rr rho' : ℝ} {n : ℝ} (ha : a ≠ 0) (hr : rr ≠ 0)
    (hrho : HasDerivAt rho rho' (Mr / (a * rr ^ 2))) :
    HasDerivAt (fun x => -2 * K * n * x * rr ^ 2 * rho (Mr / (x * rr ^ 2)))
      (n * (2 * K * rr ^ 2 * (Mr / (a * rr ^ 2) * rho' - rho (Mr / (a * rr ^ 2))))) a :=
  baryon_src K Mr ha hr hrho

/-- d/da [c/a^2 + d/a^3] = -2c/a^3 - 3d/a^4. -/
lemma hasDerivAt_rat23 (c d : ℝ) {a : ℝ} (ha : a ≠ 0) :
    HasDerivAt (fun x : ℝ => c / x ^ 2 + d / x ^ 3) (-2 * c / a ^ 3 - 3 * d / a ^ 4) a := by
  have h1 : HasDerivAt (fun x : ℝ => c / x ^ 2) (-2 * c / a ^ 3) a := by
    have hx2 : HasDerivAt (fun x : ℝ => x ^ 2) (2 * a) a := by
      simpa using hasDerivAt_pow 2 a
    have h := (hasDerivAt_const a c).div hx2 (pow_ne_zero 2 ha)
    refine h.congr_deriv ?_
    field_simp
    ring
  have h2 : HasDerivAt (fun x : ℝ => d / x ^ 3) (-3 * d / a ^ 4) a := by
    have hx3 : HasDerivAt (fun x : ℝ => x ^ 3) (3 * a ^ 2) a := by
      simpa using hasDerivAt_pow 3 a
    have h := (hasDerivAt_const a d).div hx3 (pow_ne_zero 3 ha)
    refine h.congr_deriv ?_
    field_simp
    ring
  have h := h1.add h2
  have e1 : ((fun x : ℝ => c / x ^ 2) + fun x : ℝ => d / x ^ 3)
      = fun x : ℝ => c / x ^ 2 + d / x ^ 3 := by funext x; rfl
  have e2 : -2 * c / a ^ 3 + -3 * d / a ^ 4 = -2 * c / a ^ 3 - 3 * d / a ^ 4 := by ring
  rw [e1, e2] at h
  exact h

/-- C17a: the gamma term's A-slot contribution: -2K n R^2 gam (F(Pi) + a F'(Pi) dPi/da). -/
theorem gamma_src (K gam : ℝ) {F : ℝ → ℝ} {F' : ℝ} {n n1 a1 p p1 rr r1 : ℝ} {a : ℝ}
    (ha : a ≠ 0) (hn : n ≠ 0) (hr : rr ≠ 0) (hF : HasDerivAt F F' (Picf n n1 a a1 p p1 rr r1)) :
    HasDerivAt (fun x => Dgam K gam F n n1 x a1 p p1 rr r1)
      (n * (-2 * K * rr ^ 2 * gam * (F (Picf n n1 a a1 p p1 rr r1)
        + a * F' * PiAcf n n1 a a1 p p1 rr r1))) a := by
  have hP : HasDerivAt (fun x => Picf n n1 x a1 p p1 rr r1) (PiAcf n n1 a a1 p p1 rr r1) a := by
    have hC : (fun x : ℝ => Picf n n1 x a1 p p1 rr r1)
        = fun x => (rr * n * p1 - rr * n1 * p + 2 * n * r1 * p) / (rr * n) / x ^ 2
            + (-(rr * a1 * n * p)) / (rr * n) / x ^ 3 := by
      funext x; unfold Picf; field_simp; ring
    rw [hC]
    have h := hasDerivAt_rat23 ((rr * n * p1 - rr * n1 * p + 2 * n * r1 * p) / (rr * n))
      ((-(rr * a1 * n * p)) / (rr * n)) ha
    refine h.congr_deriv ?_
    unfold PiAcf
    field_simp
    ring
  have hc : HasDerivAt (fun x => F (Picf n n1 x a1 p p1 rr r1)) (F' * PiAcf n n1 a a1 p p1 rr r1) a :=
    hF.comp a hP
  have h3 : HasDerivAt (fun x : ℝ => x * F (Picf n n1 x a1 p p1 rr r1))
      (1 * F (Picf n n1 a a1 p p1 rr r1) + a * (F' * PiAcf n n1 a a1 p p1 rr r1)) a :=
    (hasDerivAt_id' a).mul hc
  have h4 : HasDerivAt (fun x : ℝ => (-2 * K * n * rr ^ 2 * gam) * (x * F (Picf n n1 x a1 p p1 rr r1)))
      ((-2 * K * n * rr ^ 2 * gam) *
        (1 * F (Picf n n1 a a1 p p1 rr r1) + a * (F' * PiAcf n n1 a a1 p p1 rr r1))) a :=
    h3.const_mul (-2 * K * n * rr ^ 2 * gam)
  have hfun : (fun x => Dgam K gam F n n1 x a1 p p1 rr r1)
      = fun x => (-2 * K * n * rr ^ 2 * gam) * (x * F (Picf n n1 x a1 p p1 rr r1)) := by
    funext x; unfold Dgam; ring
  rw [hfun]
  refine h4.congr_deriv ?_
  ring

/-- C18a: the A'-dependence of Pi: d Pi / d A' = -p/A^3, not zero. -/
theorem gamma_Aprime (n n1 a p p1 rr r1 : ℝ) {a1 : ℝ} (ha : a ≠ 0) (hn : n ≠ 0) (hr : rr ≠ 0) :
    HasDerivAt (fun x => Picf n n1 a x p p1 rr r1) (-(p / a ^ 3)) a1 := by
  have hC : (fun x : ℝ => Picf n n1 a x p p1 rr r1)
      = fun x => (-(p / a ^ 3)) * x + (rr * a * n * p1 - rr * a * n1 * p + 2 * a * n * r1 * p)
          / (rr * n * a ^ 3) := by
    funext x; unfold Picf; field_simp; ring
  rw [hC]
  simpa using ((hasDerivAt_id' a1).const_mul (-(p / a ^ 3))).const_add
    ((rr * a * n * p1 - rr * a * n1 * p + 2 * a * n * r1 * p) / (rr * n * a ^ 3))

/-- C18b: the planted value of the A'-dependence: -3/5 at p = 3/5, A = 1. -/
theorem gamma_Aprime_planted : -(3 / 5 : ℝ) / 1 ^ 3 = -(3 / 5) := by norm_num

/-- C18c: the planted value of dPi/da: 37/28 (cd_sympy_check.out, K9). -/
theorem gamma_A_planted :
    PiAcf 1 1 1 (-(1 / 4)) (3 / 5) (-(2 / 7)) 1 0 = 37 / 28 := by
  unfold PiAcf; norm_num

/-- C18d: the planted value of Pi itself: -103/140 (cd_sympy_check.out, K6). -/
theorem Pi_planted : Picf 1 1 1 (-(1 / 4)) (3 / 5) (-(2 / 7)) 1 0 = -(103 / 140) := by
  unfold Picf; norm_num

/-! ## The first-order radial equation with the restored sources -/

/-- C14/C17: at zero sources the first-order residual with sources is SLP1's E1. -/
theorem E1src_none (K Lam r φ1 ψ1 F1 phid : ℝ) :
    E1src K Lam r φ1 ψ1 0 0 F1 phid = SLP1.E1 Lam r φ1 ψ1 := by
  unfold E1src SLP1.E1; ring

/-- C15/C17: what each restored term adds to the first-order radial equation:
+2K r^2 p_b (baryon radial pressure) and -2 r^2 gam F'(0) (Phi'' + 2 Phi'/r) (gamma term). -/
theorem E1src_split (K Lam r φ1 ψ1 pb1 gam F1 phid : ℝ) :
    E1src K Lam r φ1 ψ1 pb1 gam F1 phid =
      SLP1.E1 Lam r φ1 ψ1 + 2 * K * r ^ 2 * pb1 - 2 * r ^ 2 * gam * F1 * (phid + 2 * φ1 / r) := by
  unfold E1src SLP1.E1; ring

/-- C15: dust (p_b = 0) leaves the first-order radial equation unchanged, at every order. -/
theorem E1src_dust_zero (K Lam r φ1 ψ1 F1 phid : ℝ) :
    E1src K Lam r φ1 ψ1 0 0 F1 phid = SLP1.E1 Lam r φ1 ψ1 :=
  E1src_none K Lam r φ1 ψ1 F1 phid

/-- C15: planted baryon pressure p_b1 = 7/4 at K = r = 1 adds +7/2 to the first-order residual. -/
theorem E1src_planted_pb :
    E1src 1 0 1 (3 / 5) 0 (7 / 4) 0 3 (-(2 / 7)) - E1src 1 0 1 (3 / 5) 0 0 0 3 (-(2 / 7)) = 7 / 2 := by
  unfold E1src; norm_num

/-- C17: planted gamma term gam = 1/2, F'(0) = 3, Phi' = 3/5, Phi'' = -2/7 at r = 1 adds -96/35. -/
theorem E1src_planted_gam :
    E1src 1 0 1 (3 / 5) 0 0 (1 / 2) 3 (-(2 / 7)) - E1src 1 0 1 (3 / 5) 0 0 0 3 (-(2 / 7)) = -(96 / 35) := by
  unfold E1src; norm_num

/-- C17: the gamma term is not zero at first order unless gam F'(0) = 0: at the planted values the shift is
-96/35, so the SLP1 conclusion would need gam F'(0) = 0 (the record sets gam = 0, P14). -/
theorem E1src_gam_shift_ne_zero : (1 / 2 : ℝ) * 3 ≠ 0 := by norm_num

end QW4CD
end

/-! qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word. -/
