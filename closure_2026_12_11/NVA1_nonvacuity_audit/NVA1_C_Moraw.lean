import ELV1.Integrate5
import ELV2.Unique

/-!
# NVA1 part C — the solution class of `ELV1.D3.MorawetzIntegration` is DEGENERATE

Lane NVA1 (closure_2026_12_11/NVA1_nonvacuity_audit/FROZEN_CRITERIA.md).
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

`MorawetzIntegration A B R` (ELV1/Morawetz4.lean) quantifies over psi : R^4 -> R that are C^2, solve
A psi_tt = B Laplacian psi, and vanish off R x Ks for ONE compact Ks and ALL t in R (spatial support compact,
uniformly in time, for t in the whole line).

FINDING (`degenerate_MorawetzIntegration_class`): for A, B > 0 that class is {0}. Proof, with the record's own
lemmas: the smoothed Morawetz bulk (eps = 1, R = 1) is >= c0 (A psi_t^2 + B |grad psi|^2) on R x Ks, c0 > 0 fixed
by the size of Ks (`bulkF_lower`); integrating over [0, T] gives 2 c0 E(0) T <= int_0^T int bulk = F(0) - F(T)
<= 2 max(2, 5A/B) E(0) (the record's `ftc_eps`, `F_bound`, `km1_energy_conserved`), for every T >= 0, so E(0) = 0;
then E(t) = 0 for all t, the gradient of every slice vanishes, every slice is constant and zero off Ks: psi = 0.
(Physically: a finite-energy wave in R^3 cannot stay inside one bounded set for all time.)

Consequence (`degenerate_MorawetzIntegration_any_C`): the Prop holds with EVERY constant C, negative ones
included. It is therefore true for a trivial reason, and `ELV1.D3.morawetzIntegration_proved` (A4) proves a
vacuous statement: it says nothing about any non-zero wave.
-/

open Set Filter Topology MeasureTheory Finset

namespace NVA1.C

open ELV1.D3

/-- the record's algebra of `bulkF_nonneg`, kept to the end: bulkF >= c (A pt^2 + B V2), c = (eps^2 + s R)/(2 s (s+R)^2) -/
theorem bulkF_lower {A B R q s ε pt V2 D p0 : ℝ} (hA : 0 < A) (hB : 0 < B) (hR : 0 < R) (hs : 0 < s)
    (hq : 0 ≤ q) (hsq : s ^ 2 = q + ε ^ 2) (hV : 0 ≤ V2) (hDq0 : D ^ 2 ≤ q * V2) :
    (ε ^ 2 + s * R) / (2 * s * (s + R) ^ 2) * (A * pt ^ 2 + B * V2) ≤ bulkF A B R q s pt V2 D p0 := by
  have hp : 0 < s + R := by linarith
  have e1 : (3 / (s + R) - q / (s * (s + R) ^ 2)) / 2 - (s + R)⁻¹ =
      (ε ^ 2 + s * R) / (2 * s * (s + R) ^ 2) := by
    have : q = s ^ 2 - ε ^ 2 := by linarith
    subst this; field_simp; ring
  have e2 : (s + R)⁻¹ - (3 / (s + R) - q / (s * (s + R) ^ 2)) / 2 =
      -((ε ^ 2 + s * R) / (2 * s * (s + R) ^ 2)) := by linarith
  have e3 : 3 * (-(s * (s + R) ^ 2)⁻¹) + q * (hD R s / s) =
      -((2 * s ^ 2 * R + 3 * ε ^ 2 * s + ε ^ 2 * R) / (s ^ 3 * (s + R) ^ 3)) := by
    have : q = s ^ 2 - ε ^ 2 := by linarith
    subst this; unfold hD; field_simp; ring
  unfold bulkF
  rw [e1, e2, e3]
  have t4 : 0 ≤ (B / 2) * ((2 * s ^ 2 * R + 3 * ε ^ 2 * s + ε ^ 2 * R) / (s ^ 3 * (s + R) ^ 3)) * p0 ^ 2 := by
    positivity
  have hDq : D ^ 2 * (s * (s + R) ^ 2)⁻¹ ≤ q * V2 * (s * (s + R) ^ 2)⁻¹ :=
    mul_le_mul_of_nonneg_right hDq0 (by positivity)
  have hg : V2 * (s + R)⁻¹ - q * V2 * (s * (s + R) ^ 2)⁻¹ - (ε ^ 2 + s * R) / (2 * s * (s + R) ^ 2) * V2 =
      V2 * ((ε ^ 2 + s * R) / (2 * s * (s + R) ^ 2)) := by
    have : q = s ^ 2 - ε ^ 2 := by linarith
    subst this; field_simp; ring
  have hBg := congrArg (fun w => B * w) hg
  nlinarith [t4, hBg, mul_le_mul_of_nonneg_left hDq hB.le]

/-- c(s) = (1 + s R)/(2 s (s+R)^2) >= 1/(2 S (S+R)^2) for 0 < s <= S -/
theorem c_lower {R s S : ℝ} (hR : 0 < R) (hs : 0 < s) (hsS : s ≤ S) :
    1 / (2 * S * (S + R) ^ 2) ≤ ((1 : ℝ) ^ 2 + s * R) / (2 * s * (s + R) ^ 2) := by
  have hS : 0 < S := lt_of_lt_of_le hs hsS
  have hden : 2 * s * (s + R) ^ 2 ≤ 2 * S * (S + R) ^ 2 := by
    have h1 : (s + R) ^ 2 ≤ (S + R) ^ 2 := by nlinarith
    have h2 : 0 ≤ (s + R) ^ 2 := sq_nonneg _
    nlinarith
  have h1 : 1 / (2 * S * (S + R) ^ 2) ≤ 1 / (2 * s * (s + R) ^ 2) :=
    one_div_le_one_div_of_le (by positivity) hden
  have h2 : 1 / (2 * s * (s + R) ^ 2) ≤ ((1 : ℝ) ^ 2 + s * R) / (2 * s * (s + R) ^ 2) :=
    div_le_div_of_nonneg_right (by nlinarith) (by positivity)
  exact h1.trans h2

/-- MAIN FINDING: every member of the class `MorawetzIntegration` quantifies over is zero (A, B > 0) -/
theorem degenerate_MorawetzIntegration_class {A B : ℝ} (hA : 0 < A) (hB : 0 < B) (ψ : (Fin 4 → ℝ) → ℝ)
    (hψ : ContDiff ℝ 2 ψ) (hwave : ∀ z, A * pdi (pdi ψ 0) 0 z = B * slap ψ z)
    (hsupp : ∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧ ∀ t y, y ∉ Ks → ψ (emb t y) = 0) :
    ψ = 0 := by
  obtain ⟨Ks, hKs, hsl⟩ := hsupp
  have hψS : SuppK Ks ψ := suppK_of_slices hsl
  have hR : (0 : ℝ) < 1 := one_pos
  have hε : (1 : ℝ) ≠ 0 := one_ne_zero
  set κ := max 2 (5 * A / B) with hκdef
  set E := energy (fun _ => A) (fun i j _ => if i = j then B else (0 : ℝ)) ψ with hEdef
  have hκ : 0 ≤ κ := le_trans (by norm_num) (le_max_left _ _)
  have hE0 : 0 ≤ E 0 := energy_nonneg (fun _ => hA.le) (km1_psd B hB.le) 0
  have hcons : ∀ t s, E t = E s :=
    km1_energy_conserved hψ hwave (fun t0 => ⟨Ks, hKs, fun t _ y hy => hsl t y hy⟩)
  -- a bound for |y|^2 on Ks
  obtain ⟨M, hM⟩ := hKs.bddAbove_image continuous_sq3.continuousOn
  set S := Real.sqrt (max M 0 + 1) with hSdef
  have hS : 0 < S := Real.sqrt_pos.2 (by positivity)
  set c0 := 1 / (2 * S * (S + 1) ^ 2) with hc0def
  have hc0 : 0 < c0 := by positivity
  -- the energy density integrand
  set f : ℝ → (Fin 3 → ℝ) → ℝ := fun t y => A * pdi ψ 0 (emb t y) ^ 2 + B * sgrad2 ψ (emb t y) with hfdef
  have hp : ∀ μ, Continuous (pdi ψ μ) := fun μ => continuous_pdi (hψ.of_le (by norm_num)) μ
  have hS2 : SuppK Ks (fun z => A * pdi ψ 0 z ^ 2 + B * sgrad2 ψ z) := fun z hz => by
    simp [sgrad2, fun μ => hψS.pdi hKs μ z hz]
  have hfc : Continuous (fun z => A * pdi ψ 0 z ^ 2 + B * sgrad2 ψ z) := by
    unfold sgrad2; fun_prop
  have hfi : ∀ t, Integrable (f t) := fun t => integrable_slice hKs hfc hS2 t
  have hfnn : ∀ t y, 0 ≤ f t y := fun t y => by
    have : 0 ≤ sgrad2 ψ (emb t y) := Finset.sum_nonneg fun _ _ => sq_nonneg _
    simp only [f]; positivity
  have hEf : ∀ t, E t = (1 / 2) * ∫ y, f t y := by
    intro t
    simp only [hEdef, energy, eDen_km1]
    rw [integral_const_mul]
  -- pointwise lower bound for the smoothed bulk
  have hpt : ∀ t y, c0 * f t y ≤ bulk A B (aE 1 1) (bE 1 1) ψ (emb t y) := by
    intro t y
    have hx : 0 < rsq (emb t y) + (1 : ℝ) ^ 2 := qE_pos hε _
    by_cases hy : y ∈ Ks
    · rw [bulk_closed A B hR ψ hx]
      have hlow := bulkF_lower (pt := pdi ψ 0 (emb t y)) (p0 := ψ (emb t y)) hA hB hR (sE_pos hx)
        (rsq_nonneg _) (sE_sq 1 _) (Finset.sum_nonneg fun _ _ => sq_nonneg _)
        (cs3 (fun i => (emb t y) i.succ) (fun i => pdi ψ i.succ (emb t y)))
      have hsS : sE 1 (emb t y) ≤ S := by
        unfold sE; rw [rsq_emb]
        have h1 := hM ⟨y, hy, rfl⟩
        have h2 := le_max_left M 0
        have h3 : sq3 y + (1 : ℝ) ^ 2 ≤ max M 0 + 1 := by
          have : (1 : ℝ) ^ 2 = 1 := by norm_num
          linarith
        exact Real.sqrt_le_sqrt h3
      have hc := c_lower hR (sE_pos hx) hsS
      have hf0 := hfnn t y
      calc c0 * f t y ≤ ((1 : ℝ) ^ 2 + sE 1 (emb t y) * 1) / (2 * sE 1 (emb t y) * (sE 1 (emb t y) + 1) ^ 2) *
            f t y := mul_le_mul_of_nonneg_right hc hf0
        _ ≤ _ := hlow
    · have h0 : f t y = 0 := hS2.emb t hy
      rw [h0, mul_zero]
      exact bulkE_nonneg hA hB hR ψ hx
  -- integrate in y
  set Φ : ℝ → ℝ := fun t => ∫ y, bulk A B (aE 1 1) (bE 1 1) ψ (emb t y) with hΦdef
  have hbC := continuous_bulkE (A := A) (B := B) hR hε hψ
  have hbS := suppK_bulk (A := A) (B := B) hKs hψS (aE 1 1) (bE 1 1)
  have hΦc : Continuous Φ := continuous_sliceInt hKs hbC hbS
  have hΦlow : ∀ t, 2 * c0 * E 0 ≤ Φ t := by
    intro t
    have h1 : ∫ y, c0 * f t y ≤ Φ t :=
      integral_mono ((hfi t).const_mul c0) (integrable_slice hKs hbC hbS t) (hpt t)
    rw [integral_const_mul] at h1
    have h2 : E t = E 0 := hcons t 0
    rw [hEf t] at h2
    nlinarith
  -- integrate in t
  have hup : ∀ T, 0 ≤ T → 2 * c0 * E 0 * T ≤ 2 * κ * E 0 := by
    intro T hT
    have hftc := ftc_eps A B hR hε hψ hwave hKs hψS T
    have h0 := abs_le.1 (F_bound hA hB hR hε hψ hKs hψS 0)
    have h1 := abs_le.1 (F_bound hA hB hR hε hψ hKs hψS T)
    rw [← hEdef, hcons T 0] at h1
    rw [← hEdef] at h0
    have hI : ∫ t in (0 : ℝ)..T, Φ t ≤ 2 * κ * E 0 := by
      simp only [Φ]; rw [hftc]; linarith [h0.2, h1.1]
    have hL : ∫ t in (0 : ℝ)..T, (2 * c0 * E 0) ≤ ∫ t in (0 : ℝ)..T, Φ t :=
      intervalIntegral.integral_mono_on hT intervalIntegrable_const (hΦc.intervalIntegrable 0 T)
        (fun t _ => hΦlow t)
    rw [intervalIntegral.integral_const, smul_eq_mul, sub_zero] at hL
    nlinarith
  have hE00 : E 0 = 0 := by
    have h := hup (κ / c0 + 1) (by positivity)
    have e : 2 * c0 * E 0 * (κ / c0 + 1) = 2 * κ * E 0 + 2 * c0 * E 0 := by
      field_simp
    rw [e] at h
    nlinarith
  -- every slice has zero energy density, hence zero gradient
  have hzero : ∀ t y, f t y = 0 := by
    intro t y
    have h1 : ∫ y, f t y = 0 := by
      have := hEf t; rw [hcons t 0, hE00] at this; linarith
    have hae := (integral_eq_zero_iff_of_nonneg (fun y => hfnn t y) (hfi t)).1 h1
    have hcf : Continuous (f t) := continuous_slice hfc t
    have := (Continuous.ae_eq_iff_eq volume hcf continuous_const).1 hae
    exact congrFun this y
  have hgrad : ∀ t y (j : Fin 3), pdi ψ j.succ (emb t y) = 0 := by
    intro t y j
    have h := hzero t y
    have hs : 0 ≤ sgrad2 ψ (emb t y) := Finset.sum_nonneg fun _ _ => sq_nonneg _
    have hpt0 : 0 ≤ A * pdi ψ 0 (emb t y) ^ 2 := by positivity
    have hV : sgrad2 ψ (emb t y) = 0 := by
      simp only [f] at h; nlinarith
    have hj := (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => sq_nonneg (pdi ψ i.succ (emb t y)))).1 hV j
      (Finset.mem_univ j)
    exact pow_eq_zero_iff (two_ne_zero) |>.1 hj
  -- every slice is constant, and zero off Ks
  have hslice : ∀ t y, ψ (emb t y) = 0 := by
    intro t
    have hd : Differentiable ℝ (fun y => ψ (emb t y)) :=
      (hψ.differentiable (by norm_num)).comp (((contDiff_emb t).differentiable (by norm_num)))
    have hfd : ∀ y, fderiv ℝ (fun y => ψ (emb t y)) y = 0 := by
      intro y
      ext v
      have := ELV2.clm_eq_zero (n := 2) (fderiv ℝ (fun y => ψ (emb t y)) y) (fun i => by
        have e := pdi_slice (((hψ.differentiable (by norm_num))) (emb t y)) (t := t) (y := y) i
        unfold pdi at e
        rw [e]; exact hgrad t y i) v
      simpa using this
    obtain ⟨y0, hy0⟩ : ∃ y0, y0 ∉ Ks := by
      by_contra h
      push Not at h
      exact hKs.ne_univ (Set.eq_univ_of_forall h)
    intro y
    rw [is_const_of_fderiv_eq_zero hd hfd y y0]
    exact hsl t y0 hy0
  funext z
  have := hslice (z 0) (Fin.tail z)
  rwa [show emb (z 0) (Fin.tail z) = z from Fin.cons_self_tail z] at this

/-- the bulk and the energy of the zero field vanish -/
theorem bulk_zero (A B R : ℝ) (z : Fin 4 → ℝ) :
    bulk A B (aN R) (bN R) (fun _ => (0 : ℝ)) z = 0 := by
  simp [bulk, sgrad2, pdi_const]

theorem energy_zero (A B : ℝ) (t : ℝ) :
    energy (fun _ => A) (fun i j _ => if i = j then B else (0 : ℝ)) (fun _ => (0 : ℝ)) t = 0 := by
  simp [energy, eDen, pdi_const]

/-- CONSEQUENCE: the named Prop holds with EVERY constant C (C = -1 included), so it carries no information -/
theorem degenerate_MorawetzIntegration_any_C {A B R : ℝ} (hA : 0 < A) (hB : 0 < B) (C : ℝ) :
    ∀ (ψ : (Fin 4 → ℝ) → ℝ) (T : ℝ), ContDiff ℝ 2 ψ → 0 ≤ T →
      (∀ z, A * pdi (pdi ψ 0) 0 z = B * slap ψ z) →
      (∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧ ∀ t y, y ∉ Ks → ψ (emb t y) = 0) →
      ∫ t in (0 : ℝ)..T, ∫ y, bulk A B (aN R) (bN R) ψ (emb t y) ≤
        C * energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ 0 := by
  intro ψ T hψ _ hwave hsupp
  have h0 := degenerate_MorawetzIntegration_class hA hB ψ hψ hwave hsupp
  subst h0
  have e1 : (fun t => ∫ y, bulk A B (aN R) (bN R) (0 : (Fin 4 → ℝ) → ℝ) (emb t y)) = fun _ => 0 := by
    funext t; exact integral_eq_zero_of_ae (ae_of_all _ fun y => bulk_zero A B R _)
  simp only [e1, intervalIntegral.integral_zero]
  rw [show ((0 : (Fin 4 → ℝ) → ℝ)) = fun _ => (0 : ℝ) from rfl, energy_zero]
  simp

/-- in particular with C = -1 -/
theorem degenerate_MorawetzIntegration_negC {A B R : ℝ} (hA : 0 < A) (hB : 0 < B) :
    ∃ C : ℝ, C < 0 ∧ ∀ (ψ : (Fin 4 → ℝ) → ℝ) (T : ℝ), ContDiff ℝ 2 ψ → 0 ≤ T →
      (∀ z, A * pdi (pdi ψ 0) 0 z = B * slap ψ z) →
      (∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧ ∀ t y, y ∉ Ks → ψ (emb t y) = 0) →
      ∫ t in (0 : ℝ)..T, ∫ y, bulk A B (aN R) (bN R) ψ (emb t y) ≤
        C * energy (fun _ => A) (fun i j _ => if i = j then B else 0) ψ 0 :=
  ⟨-1, by norm_num, degenerate_MorawetzIntegration_any_C hA hB (-1)⟩

/-- and the Prop itself, with C = 0, without the A4 proof -/
theorem degenerate_MorawetzIntegration_trivial {A B R : ℝ} (hA : 0 < A) (hB : 0 < B) :
    MorawetzIntegration A B R :=
  ⟨0, degenerate_MorawetzIntegration_any_C hA hB 0⟩

/-- the class is not empty: psi = 0 meets every hypothesis (so the verdict is DEGENERATE, not EMPTY) -/
theorem MorawetzIntegration_class_has_zero (A B : ℝ) :
    ContDiff ℝ 2 (fun _ : Fin 4 → ℝ => (0 : ℝ)) ∧
      (∀ z, A * pdi (pdi (fun _ : Fin 4 → ℝ => (0 : ℝ)) 0) 0 z = B * slap (fun _ : Fin 4 → ℝ => (0 : ℝ)) z) ∧
      (∃ Ks : Set (Fin 3 → ℝ), IsCompact Ks ∧ ∀ t y, y ∉ Ks → (fun _ : Fin 4 → ℝ => (0 : ℝ)) (emb t y) = 0) :=
  ⟨contDiff_const, fun z => by
    have e : ∀ μ, pdi (fun _ : Fin 4 → ℝ => (0 : ℝ)) μ = fun _ => 0 := fun μ => funext fun x => pdi_const _ _
    simp [slap, e, pdi_const], ⟨∅, isCompact_empty, fun _ _ _ => rfl⟩⟩

end NVA1.C
