import TPS1_Defs
import TPS1_Slots

/-! # TPS1_Equations: block 3 (the two equations: first integral of the slip, reduction to the one-potential
equation of the record, the converse, the slip at Lam != 0, the free constant, witnesses)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

The one-potential equation is FPC1 A5's `ELsph` with density slot rho - Lam/K, i.e. (SRA1 `EL_link`)
d/dr [r^2 muB(|Phi'|/a0) Phi'] + r^2 mu^2 Phi = K r^2 rho - Lam r^2.
-/

noncomputable section
namespace TPS1
open Set
open scoped ContDiff

variable {U : Set ℝ} {Φ Ψ : ℝ → ℝ}

/-! ## Helpers (tag `eq_`) -/

/-- C^2 on an open set: the derivative is differentiable at each point of the set. -/
theorem eq_dd {U : Set ℝ} {f : ℝ → ℝ} (hU : IsOpen U) (hf : ContDiffOn ℝ 2 f U) {r : ℝ} (hr : r ∈ U) :
    DifferentiableAt ℝ (deriv f) r := by
  have h2 : ContDiffOn ℝ (1 + 1) f U := by norm_num; exact hf
  have h := (contDiffOn_succ_iff_deriv_of_isOpen hU).1 h2
  exact (h.2.2.differentiableOn one_ne_zero r hr).differentiableAt (hU.mem_nhds hr)

/-- the slip function t^2 (Psi' - Phi') is differentiable at points where both derivatives are. -/
theorem eq_A_diff {Φ Ψ : ℝ → ℝ} {r : ℝ} (hΦ : DifferentiableAt ℝ (deriv Φ) r)
    (hΨ : DifferentiableAt ℝ (deriv Ψ) r) :
    DifferentiableAt ℝ (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) r :=
  (differentiableAt_id.pow 2).mul (hΨ.sub hΦ)

/-- the record's flux t^2 muB(|Phi'|/a0) Phi' is differentiable where Phi' is. -/
theorem eq_B_diff {a0 : ℝ} (ha : 0 < a0) {Φ : ℝ → ℝ} {r : ℝ} (hd : DifferentiableAt ℝ (deriv Φ) r) :
    DifferentiableAt ℝ (fun t => t ^ 2 * (DRV1.muB (|deriv Φ t| / a0) * deriv Φ t)) r := by
  have hf : (fun t => t ^ 2 * (DRV1.muB (|deriv Φ t| / a0) * deriv Φ t))
      = fun t => t ^ 2 * (deriv Φ t - a0 * deriv Φ t / (a0 + |deriv Φ t|)) := by
    funext t; rw [lawflux_muB ha]
  rw [hf]
  exact (differentiableAt_id.pow 2).mul
    (hd.sub ((lawflux_hasDeriv ha (deriv Φ r)).differentiableAt.comp r hd))

/-- EPsi from a derivative of the slip function. -/
theorem eq_EPsi_val {K Lam : ℝ} {Φ Ψ : ℝ → ℝ} {r A' : ℝ}
    (hA : HasDerivAt (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) A' r) :
    EPsi K Lam Φ Ψ r = A' / K - 3 * Lam * r ^ 2 / (2 * K) := by
  unfold EPsi
  rw [show deriv (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t) / K) r = A' / K from (hA.div_const K).deriv]

/-- EPhi from derivatives of the slip function and of the record's flux. -/
theorem eq_EPhi_val {a0 K mu Lam : ℝ} (ha : 0 < a0) {ρ Φ Ψ : ℝ → ℝ} {r A' B' : ℝ}
    (hA : HasDerivAt (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) A' r)
    (hB : HasDerivAt (fun t => t ^ 2 * (DRV1.muB (|deriv Φ t| / a0) * deriv Φ t)) B' r) :
    EPhi a0 K mu Lam ρ Φ Ψ r = (-A' - B') / K - r ^ 2 * (-(Lam / (2 * K)) + mu ^ 2 * Φ r / K - ρ r) := by
  unfold EPhi
  have hf : (fun t => t ^ 2 * (-deriv Ψ t + a0 * deriv Φ t / (a0 + |deriv Φ t|)) / K)
      = fun t => (-(t ^ 2 * (deriv Ψ t - deriv Φ t))
          - t ^ 2 * (DRV1.muB (|deriv Φ t| / a0) * deriv Φ t)) / K := by
    funext t; rw [← lawflux_muB ha]; ring
  rw [hf, show deriv (fun t => (-(t ^ 2 * (deriv Ψ t - deriv Φ t))
          - t ^ 2 * (DRV1.muB (|deriv Φ t| / a0) * deriv Φ t)) / K) r = (-A' - B') / K
      from ((hA.neg.sub hB).div_const K).deriv]

/-- the polynomial Lam t^3/2 + c has derivative 3 Lam r^2/2. -/
theorem eq_poly (Lam c r : ℝ) : HasDerivAt (fun t => Lam * t ^ 3 / 2 + c) (3 * Lam * r ^ 2 / 2) r := by
  have h := (((hasDerivAt_pow 3 r).const_mul Lam).div_const 2).add_const c
  exact h.congr_deriv (by norm_num; ring)

/-- on an open set, the first integral gives the slip function's derivative 3 Lam r^2/2. -/
theorem eq_A_of_slip {U : Set ℝ} {Φ Ψ : ℝ → ℝ} {Lam c : ℝ} (hU : IsOpen U)
    (hs : ∀ r ∈ U, r ^ 2 * (deriv Ψ r - deriv Φ r) = Lam * r ^ 3 / 2 + c) {r : ℝ} (hr : r ∈ U) :
    HasDerivAt (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) (3 * Lam * r ^ 2 / 2) r := by
  refine (eq_poly Lam c r).congr_of_eventuallyEq ?_
  filter_upwards [hU.mem_nhds hr] with t ht using hs t ht

/-- K (A'/K - 3 Lam r^2/(2K)) = A' - 3 Lam r^2/2. -/
theorem eq_keyPsi {K : ℝ} (hK : K ≠ 0) (Lam r A' : ℝ) :
    K * (A' / K - 3 * Lam * r ^ 2 / (2 * K)) = A' - 3 * Lam * r ^ 2 / 2 := by
  field_simp

theorem eq_keyPhi {K : ℝ} (hK : K ≠ 0) (mu Lam r A' B' f g : ℝ) :
    K * ((-A' - B') / K - r ^ 2 * (-(Lam / (2 * K)) + mu ^ 2 * f / K - g))
      = -A' - B' + Lam * r ^ 2 / 2 - r ^ 2 * (mu ^ 2 * f) + K * (r ^ 2 * g) := by
  field_simp; ring

/-- deriv of Phiw is 1. -/
theorem eq_Phiw_d (t : ℝ) : HasDerivAt Phiw 1 t := hasDerivAt_id t

/-- deriv of Psiw c at t != 0. -/
theorem eq_Psiw_d (c : ℝ) {t : ℝ} (ht : t ≠ 0) : HasDerivAt (Psiw c) (1 + t / 2 + c / t ^ 2) t := by
  have hf : Psiw c = fun t => t + t ^ 2 / 4 - c * t⁻¹ := by
    funext t; simp [Psiw, div_eq_mul_inv]
  rw [hf]
  have h := ((hasDerivAt_id t).add ((hasDerivAt_pow 2 t).div_const 4)).sub ((hasDerivAt_inv ht).const_mul c)
  exact h.congr_deriv (by norm_num; field_simp; ring)

/-- the witness slip: r^2 (Psiw' - Phiw') = r^3/2 + c on r > 0. -/
theorem eq_w_slip (c : ℝ) : ∀ r ∈ Ioi (0 : ℝ),
    r ^ 2 * (deriv (Psiw c) r - deriv Phiw r) = 1 * r ^ 3 / 2 + c := by
  intro r hr
  have hr0 : r ≠ 0 := ne_of_gt hr
  rw [(eq_Psiw_d c hr0).deriv, (eq_Phiw_d r).deriv]
  field_simp; ring

/-- the witness one-potential equation. -/
theorem eq_w_EL : ∀ r ∈ Ioi (0 : ℝ), FPC1A5.ELsph 1 1 1 0 1 (fun t => rhow t - 1 / 1) Phiw r = 0 := by
  intro r hr
  have hr0 : r ≠ 0 := ne_of_gt hr
  rw [SRA1.EL_link one_pos one_pos]
  have hD : deriv Phiw = fun _ => 1 := by funext s; exact (eq_Phiw_d s).deriv
  rw [hD]
  have hm : DRV1.muB (|(1 : ℝ)| / 1) * 1 = 1 / 2 := by simp [DRV1.muB]; norm_num
  simp only [hm]
  have h := (hasDerivAt_pow 2 r).mul_const (1 / 2 : ℝ)
  rw [h.deriv]
  simp only [rhow, Phiw]
  field_simp; ring


/-- Q1 (a): on a preconnected admissible U the psi equation holds iff the slip has the first integral
r^2 (Psi' - Phi') = Lam r^3/2 + c for one constant c. -/
theorem slip_first_integral {K : ℝ} (hK : 0 < K) (Lam : ℝ) (hT : TData U Φ Ψ) (hc : IsPreconnected U) :
    (∀ r ∈ U, EPsi K Lam Φ Ψ r = 0) ↔
      ∃ c : ℝ, ∀ r ∈ U, r ^ 2 * (deriv Ψ r - deriv Φ r) = Lam * r ^ 3 / 2 + c := by
  have hK0 : K ≠ 0 := ne_of_gt hK
  constructor
  · intro h
    have hAd : ∀ r ∈ U, DifferentiableAt ℝ (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) r := fun r hr =>
      eq_A_diff (eq_dd hT.hU hT.Φ2 hr) (eq_dd hT.hU hT.Ψ2 hr)
    have hg : ∀ r ∈ U, HasDerivAt (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t) - (Lam * t ^ 3 / 2 + 0))
        (deriv (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) r - 3 * Lam * r ^ 2 / 2) r := fun r hr =>
      (hAd r hr).hasDerivAt.sub (eq_poly Lam 0 r)
    obtain ⟨a, ha⟩ := hT.hU.exists_is_const_of_deriv_eq_zero hc
      (fun r hr => (hg r hr).differentiableAt.differentiableWithinAt)
      (by
        intro r hr
        rw [(hg r hr).deriv]
        have e := h r hr
        rw [eq_EPsi_val (hAd r hr).hasDerivAt] at e
        have e2 := eq_keyPsi hK0 Lam r (deriv (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) r)
        rw [e, mul_zero] at e2
        simp only [Pi.zero_apply]; linarith)
    refine ⟨a, fun r hr => ?_⟩
    have := ha r hr
    linarith
  · rintro ⟨c, hs⟩ r hr
    have hA : HasDerivAt (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) (3 * Lam * r ^ 2 / 2) r := by
      refine (eq_poly Lam c r).congr_of_eventuallyEq ?_
      filter_upwards [hT.hU.mem_nhds hr] with t ht
      show t ^ 2 * (deriv Ψ t - deriv Φ t) = Lam * t ^ 3 / 2 + c
      rw [hs t ht]
    rw [eq_EPsi_val hA]
    field_simp; ring

/-- Q2 (b): if both equations hold on admissible U, the one-potential equation of the record (A5's ELsph, density
slot rho - Lam/K) holds on U: the two equations give exactly what the no-slip reduction gives. -/
theorem two_to_one {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu Lam : ℝ) (ρ : ℝ → ℝ) (hT : TData U Φ Ψ)
    (h1 : ∀ r ∈ U, EPhi a0 K mu Lam ρ Φ Ψ r = 0) (h2 : ∀ r ∈ U, EPsi K Lam Φ Ψ r = 0) :
    ∀ r ∈ U, FPC1A5.ELsph a0 K mu 0 Lam (fun t => ρ t - Lam / K) Φ r = 0 := by
  intro r hr
  have hK0 : K ≠ 0 := ne_of_gt hK
  have dΦ := eq_dd hT.hU hT.Φ2 hr
  have dΨ := eq_dd hT.hU hT.Ψ2 hr
  have hA := (eq_A_diff dΦ dΨ).hasDerivAt
  have hB := (eq_B_diff ha dΦ).hasDerivAt
  have e2 := h2 r hr
  rw [eq_EPsi_val hA] at e2
  have k2 := eq_keyPsi hK0 Lam r (deriv (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) r)
  rw [e2, mul_zero] at k2
  have e1 := h1 r hr
  rw [eq_EPhi_val ha hA hB] at e1
  have k1 := eq_keyPhi hK0 mu Lam r (deriv (fun t => t ^ 2 * (deriv Ψ t - deriv Φ t)) r)
    (deriv (fun t => t ^ 2 * (DRV1.muB (|deriv Φ t| / a0) * deriv Φ t)) r) (Φ r) (ρ r)
  rw [e1, mul_zero] at k1
  rw [FPC1A5.ELsph_iff ha hK]
  have hKL : r ^ 2 * (K * (Lam / K)) = r ^ 2 * Lam := by rw [mul_div_cancel₀ _ hK0]
  linarith

/-- Q3 (c): conversely, the one-potential equation on an open U with Phi C^2 there, together with the slip
r^2 (Psi' - Phi') = Lam r^3/2 + c on U (any c), gives both equations on U. -/
theorem one_to_two {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu Lam c : ℝ) (ρ : ℝ → ℝ) (hU : IsOpen U)
    (hΦ : ContDiffOn ℝ 2 Φ U) (hs : ∀ r ∈ U, r ^ 2 * (deriv Ψ r - deriv Φ r) = Lam * r ^ 3 / 2 + c)
    (hE : ∀ r ∈ U, FPC1A5.ELsph a0 K mu 0 Lam (fun t => ρ t - Lam / K) Φ r = 0) :
    ∀ r ∈ U, EPhi a0 K mu Lam ρ Φ Ψ r = 0 ∧ EPsi K Lam Φ Ψ r = 0 := by
  intro r hr
  have hK0 : K ≠ 0 := ne_of_gt hK
  have dΦ := eq_dd hU hΦ hr
  have hA := eq_A_of_slip hU hs hr
  have hB := (eq_B_diff ha dΦ).hasDerivAt
  have hE' := (SRA1.EL_link ha hK mu Lam ρ Φ r).1 (hE r hr)
  refine ⟨?_, ?_⟩
  · rw [eq_EPhi_val ha hA hB]
    have k1 := eq_keyPhi hK0 mu Lam r (3 * Lam * r ^ 2 / 2)
      (deriv (fun t => t ^ 2 * (DRV1.muB (|deriv Φ t| / a0) * deriv Φ t)) r) (Φ r) (ρ r)
    have : K * ((-(3 * Lam * r ^ 2 / 2) - deriv (fun t => t ^ 2 * (DRV1.muB (|deriv Φ t| / a0) * deriv Φ t)) r)
        / K - r ^ 2 * (-(Lam / (2 * K)) + mu ^ 2 * Φ r / K - ρ r)) = 0 := by rw [k1]; linarith
    rcases mul_eq_zero.1 this with h | h
    · exact absurd h hK0
    · exact h
  · rw [eq_EPsi_val hA]
    field_simp; ring

/-- Q4 (b + c): on a preconnected admissible U, both equations hold iff the one-potential equation holds and the
slip has the first integral for some c. -/
theorem two_iff_one {a0 K : ℝ} (ha : 0 < a0) (hK : 0 < K) (mu Lam : ℝ) (ρ : ℝ → ℝ) (hT : TData U Φ Ψ)
    (hc : IsPreconnected U) :
    (∀ r ∈ U, EPhi a0 K mu Lam ρ Φ Ψ r = 0 ∧ EPsi K Lam Φ Ψ r = 0) ↔
      (∀ r ∈ U, FPC1A5.ELsph a0 K mu 0 Lam (fun t => ρ t - Lam / K) Φ r = 0) ∧
        ∃ c : ℝ, ∀ r ∈ U, r ^ 2 * (deriv Ψ r - deriv Φ r) = Lam * r ^ 3 / 2 + c := by
  constructor
  · intro h
    refine ⟨two_to_one ha hK mu Lam ρ hT (fun r hr => (h r hr).1) (fun r hr => (h r hr).2), ?_⟩
    exact (slip_first_integral hK Lam hT hc).1 (fun r hr => (h r hr).2)
  · rintro ⟨hE, c, hs⟩
    exact one_to_two ha hK mu Lam c ρ hT.hU hT.Φ2 hs hE

/-- Q5: the slip's value: on U inside r > 0 the first integral gives Psi' - Phi' = Lam r/2 + c/r^2
(Lam r/2 at c = 0). -/
theorem slip_value {Lam c : ℝ} (hpos : ∀ r ∈ U, 0 < r)
    (hs : ∀ r ∈ U, r ^ 2 * (deriv Ψ r - deriv Φ r) = Lam * r ^ 3 / 2 + c) :
    ∀ r ∈ U, deriv Ψ r - deriv Φ r = Lam * r / 2 + c / r ^ 2 := by
  intro r hr
  have hr2 : r ^ 2 ≠ 0 := pow_ne_zero 2 (ne_of_gt (hpos r hr))
  have h := hs r hr
  rw [show Lam * r / 2 + c / r ^ 2 = (Lam * r ^ 3 / 2 + c) / r ^ 2 by field_simp, ← h,
    mul_div_cancel_left₀ _ hr2]

/-- Q6 (d): Lam = 0 and c = 0 give no slip, Psi' = Phi' on U. -/
theorem noslip_of_lam_zero {Lam c : ℝ} (hpos : ∀ r ∈ U, 0 < r)
    (hs : ∀ r ∈ U, r ^ 2 * (deriv Ψ r - deriv Φ r) = Lam * r ^ 3 / 2 + c) (hL : Lam = 0) (hc0 : c = 0) :
    ∀ r ∈ U, deriv Ψ r = deriv Φ r := by
  intro r hr
  have h := slip_value hpos hs r hr
  rw [hL, hc0] at h
  simp at h
  linarith

/-- Q7 (d + e): on a non-empty open U inside r > 0 with the first integral, there is no slip on U iff Lam = 0 and
c = 0. -/
theorem noslip_iff {Lam c : ℝ} (hU : IsOpen U) (hne : U.Nonempty) (hpos : ∀ r ∈ U, 0 < r)
    (hs : ∀ r ∈ U, r ^ 2 * (deriv Ψ r - deriv Φ r) = Lam * r ^ 3 / 2 + c) :
    (∀ r ∈ U, deriv Ψ r = deriv Φ r) ↔ Lam = 0 ∧ c = 0 := by
  constructor
  · intro h
    obtain ⟨r0, hr0⟩ := hne
    obtain ⟨ε, hε, hb⟩ := Metric.isOpen_iff.1 hU r0 hr0
    have hr1 : r0 + ε / 2 ∈ U := by
      apply hb
      rw [Metric.mem_ball, Real.dist_eq, show r0 + ε / 2 - r0 = ε / 2 by ring, abs_of_pos (by linarith)]
      linarith
    have z : ∀ r ∈ U, Lam * r ^ 3 / 2 + c = 0 := by
      intro r hr
      have := hs r hr
      rw [h r hr, sub_self, mul_zero] at this
      linarith
    have z0 := z r0 hr0
    have z1 := z _ hr1
    have p0 := hpos r0 hr0
    have hpos3 : 0 < (r0 + ε / 2) ^ 3 - r0 ^ 3 := by
      rw [show (r0 + ε / 2) ^ 3 - r0 ^ 3 = (ε / 2) * ((r0 + ε / 2) ^ 2 + (r0 + ε / 2) * r0 + r0 ^ 2) by ring]
      apply mul_pos (by linarith)
      positivity
    have hL : Lam * ((r0 + ε / 2) ^ 3 - r0 ^ 3) = 0 := by linarith
    rcases mul_eq_zero.1 hL with hL | hL
    · refine ⟨hL, ?_⟩
      rw [hL] at z0; linarith
    · linarith
  · rintro ⟨hL, hc0⟩
    exact noslip_of_lam_zero hpos hs hL hc0

/-- Q8 (e): for Lam != 0 the slip is not zero on a non-empty open U inside r > 0, whatever c: no slip is false at
first order when Lam != 0 (although Q2 still holds). -/
theorem slip_ne {Lam c : ℝ} (hL : Lam ≠ 0) (hU : IsOpen U) (hne : U.Nonempty) (hpos : ∀ r ∈ U, 0 < r)
    (hs : ∀ r ∈ U, r ^ 2 * (deriv Ψ r - deriv Φ r) = Lam * r ^ 3 / 2 + c) :
    ∃ r ∈ U, deriv Ψ r ≠ deriv Φ r := by
  by_contra h
  push Not at h
  exact hL ((noslip_iff hU hne hpos hs).1 h).1

/-- Q9 (f): the reduced equations do not fix c: at a0 = K = mu = Lam = 1, with Phi = r and rho = 1/r + 1 + r, the
family Psi_c = r + r^2/4 - c/r solves both equations on r > 0 for EVERY real c, with first integral r^3/2 + c;
different c give different Psi_c, and Phi is not zero. -/
theorem c_free :
    (∀ c : ℝ, ∀ r ∈ Ioi (0 : ℝ),
      EPsi 1 1 Phiw (Psiw c) r = 0 ∧ EPhi 1 1 1 1 rhow Phiw (Psiw c) r = 0 ∧
        r ^ 2 * (deriv (Psiw c) r - deriv Phiw r) = 1 * r ^ 3 / 2 + c) ∧
    (∀ c c' : ℝ, c ≠ c' → Psiw c 1 ≠ Psiw c' 1) ∧ Phiw 1 ≠ 0 := by
  refine ⟨?_, ?_, ?_⟩
  · intro c r hr
    have hΦ : ContDiffOn ℝ 2 Phiw (Ioi 0) := contDiff_id.contDiffOn
    have h := one_to_two one_pos one_pos 1 1 c rhow isOpen_Ioi hΦ (eq_w_slip c) eq_w_EL r hr
    exact ⟨h.2, h.1, eq_w_slip c r hr⟩
  · intro c c' hne h
    apply hne
    simp only [Psiw] at h
    linarith
  · simp [Phiw]

/-- Q10 (g): the hypotheses of Q1-Q4 are met by explicit non-trivial data with Lam = 1 != 0 and mu = 1 != 0:
(Phiw, Psiw c) is admissible on r > 0 (open, preconnected), rho is continuous there, both equations hold, the
one-potential equation holds, and the slip is not zero. -/
theorem eqs_witness (c : ℝ) :
    TData (Ioi 0) Phiw (Psiw c) ∧ IsPreconnected (Ioi (0 : ℝ)) ∧ ContinuousOn rhow (Ioi 0) ∧
      (∀ r ∈ Ioi (0 : ℝ), EPhi 1 1 1 1 rhow Phiw (Psiw c) r = 0 ∧ EPsi 1 1 Phiw (Psiw c) r = 0) ∧
      (∀ r ∈ Ioi (0 : ℝ), FPC1A5.ELsph 1 1 1 0 1 (fun t => rhow t - 1 / 1) Phiw r = 0) ∧
      ∃ r ∈ Ioi (0 : ℝ), deriv (Psiw c) r ≠ deriv Phiw r := by
  have hT : TData (Ioi 0) Phiw (Psiw c) :=
    { hU := isOpen_Ioi
      pos := fun r hr => hr
      Φ2 := contDiff_id.contDiffOn
      Ψ2 := (contDiffOn_id.add ((contDiffOn_id.pow 2).div_const 4)).sub
        (contDiffOn_const.div contDiffOn_id (fun x hx => ne_of_gt hx)) }
  refine ⟨hT, isPreconnected_Ioi, ?_, ?_, eq_w_EL, ?_⟩
  · exact ((continuousOn_const.div continuousOn_id (fun x hx => ne_of_gt hx)).add continuousOn_const).add
      continuousOn_id
  · intro r hr
    have h := c_free.1 c r hr
    exact ⟨h.2.1, h.1⟩
  · exact slip_ne one_ne_zero isOpen_Ioi ⟨1, by norm_num⟩ (fun r hr => hr) (eq_w_slip c)

end TPS1
end
