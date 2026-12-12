import ELV1.Bianchi
import DRV1.Spine
import DRV1.Cosmo
import FPC1_A13
import NVA1_A2
import Mathlib.Analysis.Calculus.Darboux
import Mathlib.Analysis.Calculus.Deriv.MeanValue

/-!
# PNC1 — which universes the background classes of SPN1's rows S9, S13a and S13c hold

Lane PNC1 (closure_2026_12_11/PNC1_published_note_corrections/FROZEN_CRITERIA.md).
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

* N1 `bianchi_route_no_dust`: the hypothesis class of `ELV1.FRW.lambda_const_of_einstein` (a > 0 and Einstein's
  equation at every real time) holds no flat FRW universe whose rest is dust with positive density and whose
  rho_Lambda is non-negative, for either sign of k.
* N1w `bianchi_route_nonempty`: the same class, dust form, has a member (de Sitter, rest density zero).
* N2 `background_no_matter`: `DRV1.Background` holds none either (through NVA1).
* N3 `interval_matter_member`: FPC1 A13's interval class holds a dust + Lambda universe with n(0) = 1, rho_L = 1,
  and its rho_L-constancy, dust, expansion and a0 theorems apply to it.
* N4 `comoving_member`: `DRV1.conserved_comoving` applies to a = exp, n = exp(-3 t).
-/

open Set Real

namespace PNC1

open ELV1.FRW DRV1

/-- a positive function on all of ℝ whose derivative satisfies d ≤ a'^2 a for a fixed d > 0 does not exist:
    a' keeps one sign, and on the half-line where a ≤ a(0) the slope is bounded away from zero -/
theorem no_global_lower {a a' : ℝ → ℝ} (ha : ∀ t, 0 < a t) (hda : ∀ t, HasDerivAt a (a' t) t) {d : ℝ}
    (hd : 0 < d) (key : ∀ t, d ≤ a' t ^ 2 * a t) : False := by
  set A := a 0 with hAdef
  have hA : 0 < A := ha 0
  have hne : ∀ t ∈ (univ : Set ℝ), a' t ≠ 0 := by
    intro t _ h0
    have := key t; rw [h0] at this; simp at this; linarith
  set T : ℝ := 1 + A ^ 3 / d with hT
  have hq : 0 ≤ A ^ 3 / d := div_nonneg (pow_pos hA 3).le hd.le
  have hT1 : 1 ≤ T := by linarith
  have hT0 : 0 < T := by linarith
  have hTc : A ^ 3 ≤ d * T ^ 2 := by
    have h1 : A ^ 3 / d ≤ T := by linarith
    have h2 : A ^ 3 ≤ d * T := by rw [div_le_iff₀ hd] at h1; linarith
    have h3 : d * T ≤ d * T ^ 2 := mul_le_mul_of_nonneg_left (by nlinarith) hd.le
    linarith
  have hcont : Continuous a := continuous_iff_continuousAt.2 fun t => (hda t).continuousAt
  rcases hasDerivWithinAt_forall_lt_or_forall_gt_of_forall_ne convex_univ
    (fun t _ => (hda t).hasDerivWithinAt) hne with hneg | hpos
  · have hanti := strictAnti_of_hasDerivAt_neg hda (fun t => hneg t (mem_univ t))
    obtain ⟨ξ, hξ, hslope⟩ := exists_hasDerivAt_eq_slope a a' hT0 hcont.continuousOn (fun t _ => hda t)
    have haξ : a ξ ≤ A := hanti.antitone hξ.1.le
    have hk := key ξ
    have haT := ha T
    have hd' : a' ξ < 0 := hneg ξ (mem_univ ξ)
    have e : a' ξ * T = a T - A := by rw [hslope, sub_zero, div_mul_cancel₀ _ hT0.ne', hAdef]
    have h1 : -A < a' ξ * T := by linarith
    have h1' : a' ξ * T < 0 := mul_neg_of_neg_of_pos hd' hT0
    have h2 : (a' ξ * T) ^ 2 < A ^ 2 := by nlinarith
    have h3 : d ≤ a' ξ ^ 2 * A := by have := sq_nonneg (a' ξ); nlinarith
    have h4 : d * T ^ 2 ≤ (a' ξ * T) ^ 2 * A := by
      have := mul_le_mul_of_nonneg_right h3 (sq_nonneg T); nlinarith
    have h5 : (a' ξ * T) ^ 2 * A < A ^ 2 * A := mul_lt_mul_of_pos_right h2 hA
    nlinarith
  · have hmono := strictMono_of_hasDerivAt_pos hda (fun t => hpos t (mem_univ t))
    obtain ⟨ξ, hξ, hslope⟩ := exists_hasDerivAt_eq_slope a a' (neg_lt_zero.2 hT0) hcont.continuousOn
      (fun t _ => hda t)
    have haξ : a ξ ≤ A := hmono.monotone hξ.2.le
    have hk := key ξ
    have haT := ha (-T)
    have hd' : 0 < a' ξ := hpos ξ (mem_univ ξ)
    have e : a' ξ * T = A - a (-T) := by rw [hslope, zero_sub, neg_neg, div_mul_cancel₀ _ hT0.ne', hAdef]
    have h1 : a' ξ * T < A := by linarith
    have h1' : 0 < a' ξ * T := mul_pos hd' hT0
    have h2 : (a' ξ * T) ^ 2 < A ^ 2 := by nlinarith
    have h3 : d ≤ a' ξ ^ 2 * A := by have := sq_nonneg (a' ξ); nlinarith
    have h4 : d * T ^ 2 ≤ (a' ξ * T) ^ 2 * A := by
      have := mul_le_mul_of_nonneg_right h3 (sq_nonneg T); nlinarith
    have h5 : (a' ξ * T) ^ 2 * A < A ^ 2 * A := mul_lt_mul_of_pos_right h2 hA
    nlinarith

/-- N1: S9'S BIANCHI-ROUTE CLASS HOLDS NO UNIVERSE WITH DUST AND rho_L >= 0. Every hypothesis of
    `ELV1.FRW.lambda_const_of_einstein`, with the rest dust (pm = 0), a positive rest density at t = 0 and
    rho_Lambda(0) >= 0, is contradictory, for every k ≠ 0 -/
theorem bianchi_route_no_dust {a a' a'' ρL ρL' ρm ρm' : ℝ → ℝ} (ha : ∀ t, 0 < a t)
    (hda : ∀ t, HasDerivAt a (a' t) t) (hda' : ∀ t, HasDerivAt a' (a'' t) t)
    (hρL : ∀ t, HasDerivAt ρL (ρL' t) t) (hρm : ∀ t, HasDerivAt ρm (ρm' t) t) {k : ℝ} (hk : k ≠ 0)
    (hE : ∀ y μ ν, Gup a y μ ν =
      k * TT a (fun t => ρL t + ρm t) (fun t => -ρL t + (fun _ => (0 : ℝ)) t) (y 0) μ ν)
    (hm : ∀ x ν, divT a ρm (fun _ => (0 : ℝ)) x ν = 0)
    (hρm0 : 0 < ρm 0) (hρL0 : 0 ≤ ρL 0) : False := by
  have hL := lambda_const_of_einstein ha hda hda' hρL hρm hk hE hm
  have hmat := (conservation_iff ha hda hρm).mp hm
  -- dust: rho_m a^3 is constant
  have hD : ∀ t, ρm t * a t ^ 3 = ρm 0 * a 0 ^ 3 :=
    conserved_comoving ha hρm hda (fun t => by have h := hmat t; simp only [add_zero] at h; linear_combination h)
  -- the 00 component: 3 (a'/a)^2 = k (rho_L + rho_m)
  have hF : ∀ t, 3 * (a' t * a' t) / (a t * a t) = k * (ρL t + ρm t) := by
    intro t
    have h := hE (fun _ => t) 0 0
    rw [einstein ha hda hda'] at h
    have h00 := congrFun (TT00 a (fun t => ρL t + ρm t) (fun t => -ρL t + (fun _ => (0 : ℝ)) t)) t
    simp only [GT, ite_true] at h
    rw [h00] at h
    exact h
  have hmt : ∀ t, 0 < ρm t := by
    intro t
    have := hD t
    have hat := ha t
    have ha0 := ha 0
    have hp : 0 < ρm 0 * a 0 ^ 3 := mul_pos hρm0 (pow_pos ha0 3)
    by_contra hc
    have hc' : ρm t ≤ 0 := not_lt.mp hc
    have : ρm t * a t ^ 3 ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hc' (pow_pos hat 3).le
    linarith
  rcases lt_or_gt_of_ne hk with hkn | hkp
  · -- k < 0: the 00 equation asks a non-positive total density
    have h := hF 0
    have hl : 0 ≤ 3 * (a' 0 * a' 0) / (a 0 * a 0) :=
      div_nonneg (mul_nonneg (by norm_num) (mul_self_nonneg _)) (mul_self_nonneg _)
    have hr : k * (ρL 0 + ρm 0) < 0 := mul_neg_of_neg_of_pos hkn (by linarith)
    linarith
  · -- k > 0: a'^2 a ≥ (k/3) rho_m(0) a(0)^3 > 0 at every time
    set d := k / 3 * (ρm 0 * a 0 ^ 3) with hd
    have hdp : 0 < d := mul_pos (div_pos hkp three_pos) (mul_pos hρm0 (pow_pos (ha 0) 3))
    refine no_global_lower ha hda hdp (fun t => ?_)
    have hat := ha t
    have h := hF t
    rw [hL t] at h
    have hx : a t * a t ≠ 0 := mul_ne_zero hat.ne' hat.ne'
    rw [div_eq_iff hx] at h
    have e1 : a' t ^ 2 * a t = k / 3 * (ρL 0 * a t ^ 3 + ρm t * a t ^ 3) := by
      linear_combination (a t / 3) * h
    rw [e1, hD t, mul_add]
    have : 0 ≤ k / 3 * (ρL 0 * a t ^ 3) :=
      mul_nonneg (div_pos hkp three_pos).le (mul_nonneg hρL0 (pow_pos hat 3).le)
    linarith

/-- N1w: the dust form of the class is not empty: de Sitter with k = 1, a = exp, rho_L = 3, rest density 0 -/
theorem bianchi_route_nonempty :
    ∃ (a a' a'' ρL ρL' ρm ρm' : ℝ → ℝ) (k : ℝ), k ≠ 0 ∧ (∀ t, 0 < a t) ∧
      (∀ t, HasDerivAt a (a' t) t) ∧ (∀ t, HasDerivAt a' (a'' t) t) ∧
      (∀ t, HasDerivAt ρL (ρL' t) t) ∧ (∀ t, HasDerivAt ρm (ρm' t) t) ∧
      (∀ y μ ν, Gup a y μ ν =
        k * TT a (fun t => ρL t + ρm t) (fun t => -ρL t + (fun _ => (0 : ℝ)) t) (y 0) μ ν) ∧
      (∀ x ν, divT a ρm (fun _ => (0 : ℝ)) x ν = 0) ∧ ρL 0 = 3 ∧ ρm 0 = 0 := by
  have hexp : ∀ t, HasDerivAt Real.exp (Real.exp t) t := fun t => Real.hasDerivAt_exp t
  refine ⟨Real.exp, Real.exp, Real.exp, fun _ => 3, fun _ => 0, fun _ => 0, fun _ => 0, 1, one_ne_zero,
    fun t => Real.exp_pos t, hexp, hexp, fun t => hasDerivAt_const t (3 : ℝ),
    fun t => hasDerivAt_const t (0 : ℝ), ?_, ?_, rfl, rfl⟩
  · intro y μ ν
    rw [einstein (fun t => Real.exp_pos t) hexp hexp]
    have hx := (Real.exp_pos (y 0)).ne'
    fin_cases μ <;> fin_cases ν <;> simp [GT, TT, u, giT] <;> field_simp <;> ring
  · refine (conservation_iff (fun t => Real.exp_pos t) hexp (fun t => hasDerivAt_const t (0 : ℝ))).mpr ?_
    intro t; simp

/-- N2: S13a's and S13c's structure `DRV1.Background` holds no member with positive baryon density and
    rho_L >= 0 (NVA1's theorem, restated for this lane) -/
theorem background_no_matter {G H0 X : ℝ} (B : Background G H0 X) (hG : 0 < G) (hX : 0 < 1 + X)
    (hn : 0 < B.n 0) (hρ : 0 ≤ B.ρL) : False :=
  NVA1.A2.empty_bg_matter_lambda B hG hX hn hρ

/-- N3: FPC1 A13'S INTERVAL CLASS HOLDS A UNIVERSE WITH MATTER AND rho_L > 0, and its theorems for rows S9 (rho_L
    and a0 constant), S13a (dust) and S13c (expansion) apply to it (G = H0 = 1, X = 5.41, n(0) = 1, rho_L = 1) -/
theorem interval_matter_member :
    ∃ tb : ℝ, tb < 0 ∧ ∃ E : FPC1A13.EinsteinFRWOn (Ioi tb) 1 1 (541 / 100), E.n 0 = 1 ∧ E.ρL 0 = 1 ∧
      (∀ t ∈ Ioi tb, 0 < E.n t) ∧
      (∀ t ∈ Ioi tb, E.ρL t = E.ρL 0) ∧
      (∀ κ c, ∀ t ∈ Ioi tb, a0tie κ c 1 (E.ρL t) = a0tie κ c 1 (E.ρL 0)) ∧
      (∀ t ∈ Ioi tb, E.n t = E.n 0 / E.a t ^ 3) ∧
      (∀ t ∈ Ioi tb, (E.a' t / E.a t) ^ 2 / 1 ^ 2 =
        (1 + 541 / 100) * (E.n 0 / rhoCrit 1 1) / E.a t ^ 3 + E.ρL 0 / rhoCrit 1 1) := by
  obtain ⟨tb, htb, E, hn0, hρ0, hpos, -⟩ :=
    FPC1A13.consistentOn_matter (G := 1) (H0 := 1) (X := 541 / 100) (ρ := 1) (m := 1) one_pos (by norm_num)
      one_pos one_pos
  exact ⟨tb, htb, E, hn0, hρ0, hpos, E.rhoL_const, fun κ c => E.a0_const κ c, E.dust, E.expansion one_pos⟩

/-- N4: S13a's comoving lemma (no Friedmann equation) applies to a = exp, n = exp(-3 t) -/
theorem comoving_member (t : ℝ) :
    Real.exp (-3 * t) * Real.exp t ^ 3 = Real.exp (-3 * 0) * Real.exp 0 ^ 3 :=
  conserved_comoving (n := fun t => Real.exp (-3 * t)) (a := Real.exp) (n' := fun t => -3 * Real.exp (-3 * t))
    (a' := Real.exp) (fun t => Real.exp_pos t)
    (fun t => by
      have h := ((hasDerivAt_id t).const_mul (-3 : ℝ)).exp
      simp only [id, mul_one] at h
      exact h.congr_deriv (by ring))
    (fun t => Real.hasDerivAt_exp t)
    (fun t => by have := (Real.exp_pos t).ne'; field_simp) t

/-- N4, the member is not trivial: its density is not constant -/
theorem comoving_member_nontrivial : Real.exp (-3 * 1) ≠ Real.exp (-3 * 0) := by
  intro h; have := Real.exp_injective h; norm_num at this

end PNC1
