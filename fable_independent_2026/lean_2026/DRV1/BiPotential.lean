import ELV1.Domain3
import DRV1.Field

/-!
# DRV1 addendum A7: QUMOND's own (bi-potential) action

Lane DRV1, addendum A7 (criteria FROZEN_CRITERIA_A7.md, origin 3ae5a8e435). Uses ELV1's 3-D variation machinery
(`ELV1.D3`: pdi, gsq, divV, IsTestU, first_variationK, ibpU, fundamental_lemmaU) read-only, on any bounded open U
in R^(n+1). Milgrom's bi-potential Lagrangian with source sign - rho Phi:
  L = -(1/(8 pi G)) [2 grad Phi . grad psi - a0^2 Q(|grad psi|^2/a0^2)] - rho Phi.
* B1 `varPhi`: d/dt S[Phi + t eta, psi] = integral_U eta (lap psi/(4 pi G) - rho).
* B2 `varPsi` (Q C^1): d/dt S[Phi, psi + t eta] = integral_U eta div[(grad Phi - Q' grad psi)/(4 pi G)].
* B3 `statPhi_iff`, `statPsi_iff`, `bipotential_EL`: stationary in both <=> lap psi = 4 pi G rho and
  div(grad Phi - Q'(|grad psi|^2/a0^2) grad psi) = 0 at every point of U.
* B4 `qumond_EL`: with Q_eps (`Qe`, Q'_eps = nu(sqrt z) = the record's Q' for z >= eps), on a region where
  |grad psi| >= a0 sqrt(eps): the EL system is QUMOND's, lap psi = 4 pi G rho, lap Phi = div(nu(|grad psi|/a0) grad psi).
* B5 `spherical_qumond`, `spherical_qumond_law`: the radial Gauss form with regularity gives g = nu(g_N/a0) g_N and
  the law g^2/(a0 + g) = g_N.
NOT COVERED: nulls of grad psi for the record's Q (Q' ~ z^(-1/4) is not continuous at 0; only Q' grad psi is).
This is QUMOND's action. Form B's adopted action (QX17's (A), v3s) has an AQUAL static limit; this module does not
change P1.
-/

open Set Filter Topology MeasureTheory Finset

namespace DRV1.BP

open ELV1.D3 DRV1

variable {n : ℕ}

/-- Milgrom's bi-potential Lagrangian (source sign - rho Phi):
    -(1/(8 pi G)) [2 grad Phi . grad psi - a0^2 Q(|grad psi|^2/a0^2)] - rho Phi -/
noncomputable def biL (G a0 : ℝ) (Q : ℝ → ℝ) (ρ Φ ψ : (Fin (n + 1) → ℝ) → ℝ) (x : Fin (n + 1) → ℝ) : ℝ :=
  -(1 / (8 * Real.pi * G)) * (2 * ∑ i, pdi Φ i x * pdi ψ i x - a0 ^ 2 * Q (gsq ψ x / a0 ^ 2)) - ρ x * Φ x

/-- S_U[Phi, psi] -/
noncomputable def biS (G a0 : ℝ) (Q : ℝ → ℝ) (ρ : (Fin (n + 1) → ℝ) → ℝ) (U : Set (Fin (n + 1) → ℝ))
    (Φ ψ : (Fin (n + 1) → ℝ) → ℝ) : ℝ :=
  ∫ x in U, biL G a0 Q ρ Φ ψ x

/-- the psi-equation's flux (grad Phi - Q'(|grad psi|^2/a0^2) grad psi)/(4 pi G) -/
noncomputable def psiFlux (G a0 : ℝ) (Q' : ℝ → ℝ) (Φ ψ : (Fin (n + 1) → ℝ) → ℝ) (i : Fin (n + 1))
    (x : Fin (n + 1) → ℝ) : ℝ :=
  (pdi Φ i x - Q' (gsq ψ x / a0 ^ 2) * pdi ψ i x) / (4 * Real.pi * G)

theorem ionU {U : Set (Fin (n + 1) → ℝ)} (hUb : Bornology.IsBounded U) {f : (Fin (n + 1) → ℝ) → ℝ}
    (hf : ContinuousOn f (closure U)) : IntegrableOn f U :=
  (hf.integrableOn_compact hUb.isCompact_closure).mono_set subset_closure

theorem continuous_gsq {f : (Fin (n + 1) → ℝ) → ℝ} (hf : ContDiff ℝ 1 f) : Continuous (gsq f) := by
  unfold gsq; exact continuous_finset_sum _ fun i _ => (continuous_pdi hf i).pow 2

/-- B1: THE FIRST VARIATION IN Phi. d/dt S[Phi + t eta, psi] at 0 = integral_U eta (lap psi/(4 pi G) - rho) -/
theorem varPhi {G a0 : ℝ} {Q : ℝ → ℝ} {ρ Φ ψ η : (Fin (n + 1) → ℝ) → ℝ} {U V : Set (Fin (n + 1) → ℝ)}
    (hUb : Bornology.IsBounded U) (hQ : Continuous Q) (hρ : ContinuousOn ρ (closure U))
    (hΦ : ContDiff ℝ 1 Φ) (hψ : ContDiff ℝ 1 ψ) (hV : IsOpen V) (hUV : U ⊆ V)
    (hJ : ∀ i, ContDiffOn ℝ 1 (pdi ψ i) V) (hη : IsTestU U η) :
    HasDerivAt (fun t => biS G a0 Q ρ U (fun x => Φ x + t * η x) ψ)
      (∫ x in U, η x * (divV (pdi ψ) x / (4 * Real.pi * G) - ρ x)) 0 := by
  have hΦd := hΦ.differentiable one_ne_zero
  have hηd := hη.1.differentiable one_ne_zero
  have hgΦ := continuous_pdi hΦ
  have hgψ := continuous_pdi hψ
  have hgη := continuous_pdi hη.1
  have hηc := hη.1.continuous
  set B : (Fin (n + 1) → ℝ) → ℝ := fun x =>
    -(1 / (4 * Real.pi * G)) * ∑ i, pdi ψ i x * pdi η i x - ρ x * η x with hB
  have iA : IntegrableOn (biL G a0 Q ρ Φ ψ) U := by
    refine ionU hUb ?_
    unfold biL
    refine ContinuousOn.sub (Continuous.continuousOn ?_) (hρ.mul hΦ.continuous.continuousOn)
    exact continuous_const.mul ((continuous_const.mul (continuous_finset_sum _ fun i _ =>
      (hgΦ i).mul (hgψ i))).sub (continuous_const.mul (hQ.comp ((continuous_gsq hψ).div_const _))))
  have iS : IntegrableOn (fun x => ∑ i, pdi ψ i x * pdi η i x) U :=
    ionU hUb (continuous_finset_sum _ fun i _ => (hgψ i).mul (hgη i)).continuousOn
  have iR : IntegrableOn (fun x => ρ x * η x) U := ionU hUb (hρ.mul hηc.continuousOn)
  have iB : IntegrableOn B U := (iS.const_mul _).sub iR
  have hfun : (fun t => biS G a0 Q ρ U (fun x => Φ x + t * η x) ψ) =
      fun t => (∫ x in U, biL G a0 Q ρ Φ ψ x) + t * ∫ x in U, B x := by
    funext t
    rw [← integral_const_mul, ← integral_add iA (iB.const_mul t)]
    unfold biS
    congr 1; funext x
    have hc : (∑ i, pdi η i x * pdi ψ i x) = ∑ i, pdi ψ i x * pdi η i x :=
      Finset.sum_congr rfl fun i _ => mul_comm _ _
    simp only [biL, hB, pdi_var hΦd hηd, add_mul, Finset.sum_add_distrib, mul_assoc, ← Finset.mul_sum]
    field_simp
    rw [hc]; ring
  rw [hfun]
  have hd : HasDerivAt (fun t : ℝ => (∫ x in U, biL G a0 Q ρ Φ ψ x) + t * ∫ x in U, B x)
      (∫ x in U, B x) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).mul_const (∫ x in U, B x)).const_add (∫ x in U, biL G a0 Q ρ Φ ψ x)
  refine hd.congr_deriv ?_
  -- integral_U B = integral_U eta (lap psi/(4 pi G) - rho)
  set T := tsupport η
  have hT : IsCompact T := hη.2.1
  have hTV : T ⊆ V := hη.2.2.trans hUV
  have hDJ : ContinuousOn (divV (pdi ψ)) T := by
    unfold divV
    exact continuousOn_finsetSum _ fun i _ =>
      (((hJ i).continuousOn_fderiv_of_isOpen hV le_rfl).clm_apply continuousOn_const).mono hTV
  have iD : IntegrableOn (fun x => η x * divV (pdi ψ) x) U :=
    (integrable_of_zero_off hT (hηc.continuousOn.mul hDJ)
      (fun x hx => by simp [testU_zero_off hx])).integrableOn
  have hibp := ibpU hUV hV hη hJ
  have e1 : (∫ x in U, B x) = -(1 / (4 * Real.pi * G)) * (∫ x in U, ∑ i, pdi ψ i x * pdi η i x)
      - ∫ x in U, ρ x * η x := by
    rw [← integral_const_mul, ← integral_sub (iS.const_mul _) iR]
  have e2 : (∫ x in U, η x * (divV (pdi ψ) x / (4 * Real.pi * G) - ρ x)) =
      (1 / (4 * Real.pi * G)) * (∫ x in U, η x * divV (pdi ψ) x) - ∫ x in U, ρ x * η x := by
    rw [← integral_const_mul, ← integral_sub (iD.const_mul _) iR]
    congr 1; funext x; ring
  rw [e1, e2, hibp]; ring


/-- B2: THE FIRST VARIATION IN psi (Q C^1 with Q' continuous):
    d/dt S[Phi, psi + t eta] at 0 = integral_U eta div[(grad Phi - Q'(|grad psi|^2/a0^2) grad psi)/(4 pi G)] -/
theorem varPsi {G a0 : ℝ} (ha : a0 ≠ 0) {Q Q' : ℝ → ℝ} (hQ : ∀ s, HasDerivAt Q (Q' s) s) (hQ' : Continuous Q')
    {ρ Φ ψ η : (Fin (n + 1) → ℝ) → ℝ} {U V : Set (Fin (n + 1) → ℝ)}
    (hUo : IsOpen U) (hUb : Bornology.IsBounded U) (hρ : ContinuousOn ρ (closure U))
    (hΦ : ContDiff ℝ 1 Φ) (hψ : ContDiff ℝ 1 ψ) (hV : IsOpen V) (hUV : U ⊆ V)
    (hJ : ∀ i, ContDiffOn ℝ 1 (psiFlux G a0 Q' Φ ψ i) V) (hη : IsTestU U η) :
    HasDerivAt (fun t => biS G a0 Q ρ U Φ (fun x => ψ x + t * η x))
      (∫ x in U, η x * divV (psiFlux G a0 Q' Φ ψ) x) 0 := by
  have hψd := hψ.differentiable one_ne_zero
  have hηd := hη.1.differentiable one_ne_zero
  have hgΦ := continuous_pdi hΦ
  have hgψ := continuous_pdi hψ
  have hgη := continuous_pdi hη.1
  have hQc : Continuous Q := continuous_iff_continuousAt.2 fun s => (hQ s).continuousAt
  set Lq : ℝ → ℝ := fun s => a0 ^ 2 / (8 * Real.pi * G) * Q (s / a0 ^ 2) with hLqdef
  set Lq' : ℝ → ℝ := fun s => Q' (s / a0 ^ 2) / (8 * Real.pi * G) with hLq'def
  have hLq : ∀ s, HasDerivAt Lq (Lq' s) s := by
    intro s
    have h1 : HasDerivAt (fun s : ℝ => s / a0 ^ 2) (1 / a0 ^ 2) s := by
      simpa using (hasDerivAt_id s).div_const (a0 ^ 2)
    have h2 := ((hQ (s / a0 ^ 2)).comp s h1).const_mul (a0 ^ 2 / (8 * Real.pi * G))
    refine h2.congr_deriv ?_
    simp only [hLq'def]; field_simp
  have hLq' : Continuous Lq' := (hQ'.comp (continuous_id.div_const _)).div_const _
  have hK := hUb.isCompact_closure
  have hfv := first_variationK (ρ := fun _ => (0 : ℝ)) hUo.measurableSet hK subset_closure hLq hLq'
    continuousOn_const hψ hη.1
  set Aint : (Fin (n + 1) → ℝ) → ℝ := fun x =>
    -(1 / (4 * Real.pi * G)) * ∑ i, pdi Φ i x * pdi ψ i x - ρ x * Φ x with hA
  set Bint : (Fin (n + 1) → ℝ) → ℝ := fun x =>
    -(1 / (4 * Real.pi * G)) * ∑ i, pdi Φ i x * pdi η i x with hB
  have iA : IntegrableOn Aint U := ionU hUb
    (((continuous_const.mul (continuous_finset_sum _ fun i _ => (hgΦ i).mul (hgψ i)))).continuousOn.sub
      (hρ.mul hΦ.continuous.continuousOn))
  have iB : IntegrableOn Bint U := ionU hUb
    (continuous_const.mul (continuous_finset_sum _ fun i _ => (hgΦ i).mul (hgη i))).continuousOn
  have iL : ∀ t : ℝ, IntegrableOn (fun x => Lq (gsq (fun x => ψ x + t * η x) x) + 0 * (ψ x + t * η x)) U := by
    intro t
    have hc : ContDiff ℝ 1 (fun x => ψ x + t * η x) := hψ.add (contDiff_const.mul hη.1)
    refine ionU hUb (Continuous.continuousOn ?_)
    exact (continuous_const.mul (hQc.comp ((continuous_gsq hc).div_const _))).add
      (continuous_const.mul hc.continuous)
  have hfun : (fun t => biS G a0 Q ρ U Φ (fun x => ψ x + t * η x)) = fun t =>
      ((∫ x in U, Aint x) + t * ∫ x in U, Bint x) + actionU Lq (fun _ => 0) U (fun x => ψ x + t * η x) := by
    funext t
    unfold actionU biS
    rw [← integral_const_mul, ← integral_add iA (iB.const_mul t)]
    have iAB : IntegrableOn (fun x => Aint x + t * Bint x) U := iA.add (iB.const_mul t)
    rw [← integral_add iAB (iL t)]
    congr 1; funext x
    simp only [biL, hA, hB, hLqdef, pdi_var hψd hηd, mul_add, Finset.sum_add_distrib, zero_mul, add_zero]
    have hc : (∑ i, pdi Φ i x * (t * pdi η i x)) = t * ∑ i, pdi Φ i x * pdi η i x := by
      rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [hc]; field_simp; ring
  rw [hfun]
  have hd0 : HasDerivAt (fun t : ℝ => (∫ x in U, Aint x) + t * ∫ x in U, Bint x) (∫ x in U, Bint x) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).mul_const (∫ x in U, Bint x)).const_add (∫ x in U, Aint x)
  refine (hd0.add hfv).congr_deriv ?_
  -- the derivative is integral eta div psiFlux
  set T := tsupport η
  have hT : IsCompact T := hη.2.1
  have hTV : T ⊆ V := hη.2.2.trans hUV
  have hflc : ∀ i, Continuous (flux Lq' ψ i) := fun i => by
    unfold flux; exact (continuous_const.mul (hLq'.comp (continuous_gsq hψ))).mul (hgψ i)
  have iF : IntegrableOn (fun x => (∑ i, flux Lq' ψ i x * pdi η i x) + 0 * η x) U :=
    ionU hUb ((continuous_finset_sum _ fun i _ => (hflc i).mul (hgη i)).add
      (continuous_const.mul hη.1.continuous)).continuousOn
  have hibp := ibpU hUV hV hη hJ
  have hpt : ∀ x, Bint x + ((∑ i, flux Lq' ψ i x * pdi η i x) + 0 * η x)
      = -∑ i, psiFlux G a0 Q' Φ ψ i x * pdi η i x := by
    intro x
    simp only [hB, flux, psiFlux, hLq'def, zero_mul, add_zero, Finset.mul_sum, ← Finset.sum_neg_distrib,
      ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    field_simp; ring
  rw [← integral_add iB iF]
  simp_rw [hpt]
  rw [integral_neg, hibp, neg_neg]

/-- the two stationarity conditions -/
def StatPhi (G a0 : ℝ) (Q : ℝ → ℝ) (ρ : (Fin (n + 1) → ℝ) → ℝ) (U : Set (Fin (n + 1) → ℝ))
    (Φ ψ : (Fin (n + 1) → ℝ) → ℝ) : Prop :=
  ∀ η, IsTestU U η → HasDerivAt (fun t => biS G a0 Q ρ U (fun x => Φ x + t * η x) ψ) 0 0

def StatPsi (G a0 : ℝ) (Q : ℝ → ℝ) (ρ : (Fin (n + 1) → ℝ) → ℝ) (U : Set (Fin (n + 1) → ℝ))
    (Φ ψ : (Fin (n + 1) → ℝ) → ℝ) : Prop :=
  ∀ η, IsTestU U η → HasDerivAt (fun t => biS G a0 Q ρ U Φ (fun x => ψ x + t * η x)) 0 0

theorem divV_continuousOn {J : Fin (n + 1) → (Fin (n + 1) → ℝ) → ℝ} {V : Set (Fin (n + 1) → ℝ)}
    (hV : IsOpen V) (hJ : ∀ i, ContDiffOn ℝ 1 (J i) V) : ContinuousOn (divV J) V := by
  unfold divV
  exact continuousOn_finsetSum _ fun i _ =>
    ((hJ i).continuousOn_fderiv_of_isOpen hV le_rfl).clm_apply continuousOn_const

/-- B3a: STATIONARY IN Phi <=> lap psi = 4 pi G rho at every point of U -/
theorem statPhi_iff {G a0 : ℝ} (hG : G ≠ 0) {Q : ℝ → ℝ} (hQ : Continuous Q) {ρ Φ ψ : (Fin (n + 1) → ℝ) → ℝ}
    {U V : Set (Fin (n + 1) → ℝ)} (hUo : IsOpen U) (hUb : Bornology.IsBounded U)
    (hρ : ContinuousOn ρ (closure U)) (hΦ : ContDiff ℝ 1 Φ) (hψ : ContDiff ℝ 1 ψ) (hV : IsOpen V) (hUV : U ⊆ V)
    (hJ : ∀ i, ContDiffOn ℝ 1 (pdi ψ i) V) :
    StatPhi G a0 Q ρ U Φ ψ ↔ ∀ x ∈ U, divV (pdi ψ) x = 4 * Real.pi * G * ρ x := by
  have hc : (4 * Real.pi * G) ≠ 0 := by have := Real.pi_pos; positivity
  constructor
  · intro hst
    have hfc : ContinuousOn (fun x => divV (pdi ψ) x / (4 * Real.pi * G) - ρ x) U :=
      (((divV_continuousOn hV hJ).mono hUV).div_const _).sub (hρ.mono subset_closure)
    have h0 := fundamental_lemmaU hUo hfc (fun η hT =>
      (varPhi hUb hQ hρ hΦ hψ hV hUV hJ hT).unique (hst η hT))
    intro x hx; have := h0 x hx
    rw [sub_eq_zero, div_eq_iff hc] at this; rw [this]; ring
  · intro hEL η hT
    have h := varPhi (G := G) (a0 := a0) hUb hQ hρ hΦ hψ hV hUV hJ hT
    have h0 : (∫ x in U, η x * (divV (pdi ψ) x / (4 * Real.pi * G) - ρ x)) = 0 := by
      refine setIntegral_eq_zero_of_forall_eq_zero (fun x hx => ?_)
      rw [hEL x hx, mul_div_cancel_left₀ _ hc, sub_self, mul_zero]
    rwa [h0] at h

/-- B3b: STATIONARY IN psi <=> div[(grad Phi - Q' grad psi)/(4 pi G)] = 0 at every point of U -/
theorem statPsi_iff {G a0 : ℝ} (ha : a0 ≠ 0) {Q Q' : ℝ → ℝ} (hQ : ∀ s, HasDerivAt Q (Q' s) s)
    (hQ' : Continuous Q') {ρ Φ ψ : (Fin (n + 1) → ℝ) → ℝ} {U V : Set (Fin (n + 1) → ℝ)}
    (hUo : IsOpen U) (hUb : Bornology.IsBounded U) (hρ : ContinuousOn ρ (closure U))
    (hΦ : ContDiff ℝ 1 Φ) (hψ : ContDiff ℝ 1 ψ) (hV : IsOpen V) (hUV : U ⊆ V)
    (hJ : ∀ i, ContDiffOn ℝ 1 (psiFlux G a0 Q' Φ ψ i) V) :
    StatPsi G a0 Q ρ U Φ ψ ↔ ∀ x ∈ U, divV (psiFlux G a0 Q' Φ ψ) x = 0 := by
  constructor
  · intro hst
    exact fundamental_lemmaU hUo ((divV_continuousOn hV hJ).mono hUV) (fun η hT =>
      (varPsi ha hQ hQ' hUo hUb hρ hΦ hψ hV hUV hJ hT).unique (hst η hT))
  · intro hEL η hT
    have h := varPsi ha hQ hQ' hUo hUb hρ hΦ hψ hV hUV hJ hT
    have h0 : (∫ x in U, η x * divV (psiFlux G a0 Q' Φ ψ) x) = 0 := by
      refine setIntegral_eq_zero_of_forall_eq_zero (fun x hx => ?_)
      rw [hEL x hx, mul_zero]
    rwa [h0] at h

/-- B3: THE BI-POTENTIAL EL SYSTEM IS QUMOND'S. Stationary in both fields <=> lap psi = 4 pi G rho and
    div[grad Phi - Q'(|grad psi|^2/a0^2) grad psi] = 0 on U -/
theorem bipotential_EL {G a0 : ℝ} (hG : G ≠ 0) (ha : a0 ≠ 0) {Q Q' : ℝ → ℝ} (hQ : ∀ s, HasDerivAt Q (Q' s) s)
    (hQ' : Continuous Q') {ρ Φ ψ : (Fin (n + 1) → ℝ) → ℝ} {U V : Set (Fin (n + 1) → ℝ)}
    (hUo : IsOpen U) (hUb : Bornology.IsBounded U) (hρ : ContinuousOn ρ (closure U))
    (hΦ : ContDiff ℝ 1 Φ) (hψ : ContDiff ℝ 1 ψ) (hV : IsOpen V) (hUV : U ⊆ V)
    (hJ1 : ∀ i, ContDiffOn ℝ 1 (pdi ψ i) V) (hJ2 : ∀ i, ContDiffOn ℝ 1 (psiFlux G a0 Q' Φ ψ i) V) :
    (StatPhi G a0 Q ρ U Φ ψ ∧ StatPsi G a0 Q ρ U Φ ψ) ↔
      ∀ x ∈ U, divV (pdi ψ) x = 4 * Real.pi * G * ρ x ∧ divV (psiFlux G a0 Q' Φ ψ) x = 0 := by
  have hQc : Continuous Q := continuous_iff_continuousAt.2 fun s => (hQ s).continuousAt
  rw [statPhi_iff hG hQc hUo hUb hρ hΦ hψ hV hUV hJ1, statPsi_iff ha hQ hQ' hUo hUb hρ hΦ hψ hV hUV hJ2]
  exact ⟨fun h x hx => ⟨h.1 x hx, h.2 x hx⟩, fun h => ⟨fun x hx => (h x hx).1, fun x hx => (h x hx).2⟩⟩


/-! ## B4: the record's Q, Q'(z) = nu(sqrt z) -/

/-- Q'_eps(z) = nu(sqrt(max z eps)): equal to the record's Q'(z) = nu(sqrt z) for z >= eps -/
noncomputable def Qd (ε z : ℝ) : ℝ := nuB (Real.sqrt (max z ε))

/-- Q_eps(z) = integral_0^z Q'_eps -/
noncomputable def Qe (ε z : ℝ) : ℝ := ∫ s in (0 : ℝ)..z, Qd ε s

theorem Qd_continuous {ε : ℝ} (hε : 0 < ε) : Continuous (Qd ε) := by
  unfold Qd nuB
  have hs : Continuous (fun z : ℝ => Real.sqrt (max z ε)) := (continuous_id.max continuous_const).sqrt
  have hne : ∀ z : ℝ, Real.sqrt (max z ε) ≠ 0 := fun z =>
    (Real.sqrt_pos.mpr (lt_of_lt_of_le hε (le_max_right z ε))).ne'
  simp_rw [one_div]
  exact continuous_const.add (Real.continuous_sqrt.comp (continuous_const.add (hs.inv₀ hne)))

theorem Qe_hasDeriv {ε : ℝ} (hε : 0 < ε) (z : ℝ) : HasDerivAt (Qe ε) (Qd ε z) z :=
  ((Qd_continuous hε).integral_hasStrictDerivAt 0 z).hasDerivAt

theorem Qd_eq {ε z : ℝ} (h : ε ≤ z) : Qd ε z = nuB (Real.sqrt z) := by
  unfold Qd; rw [max_eq_left h]

/-- QUMOND's flux written with the law's nu: (grad Phi - nu(|grad psi|/a0) grad psi)/(4 pi G) -/
noncomputable def qumondFlux (G a0 : ℝ) (Φ ψ : (Fin (n + 1) → ℝ) → ℝ) (i : Fin (n + 1))
    (x : Fin (n + 1) → ℝ) : ℝ :=
  (pdi Φ i x - nuB (Real.sqrt (gsq ψ x) / a0) * pdi ψ i x) / (4 * Real.pi * G)

theorem gsq_nonneg (ψ : (Fin (n + 1) → ℝ) → ℝ) (x : Fin (n + 1) → ℝ) : 0 ≤ gsq ψ x :=
  Finset.sum_nonneg fun i _ => sq_nonneg _

theorem psiFlux_eq_qumond {G a0 ε : ℝ} (ha : 0 < a0) {Φ ψ : (Fin (n + 1) → ℝ) → ℝ} {x : Fin (n + 1) → ℝ}
    (hx : ε ≤ gsq ψ x / a0 ^ 2) (i : Fin (n + 1)) :
    psiFlux G a0 (Qd ε) Φ ψ i x = qumondFlux G a0 Φ ψ i x := by
  unfold psiFlux qumondFlux
  rw [Qd_eq hx, Real.sqrt_div (gsq_nonneg ψ x), Real.sqrt_sq ha.le]

/-- B4: THE RECORD'S Q GIVES QUMOND. On a region V where |grad psi| >= a0 sqrt(eps) > 0, the bi-potential
    action with Q_eps (Q'_eps = the record's Q' = nu(sqrt z) there) is stationary in both fields iff
    lap psi = 4 pi G rho and div[(grad Phi - nu(|grad psi|/a0) grad psi)/(4 pi G)] = 0 on U: QUMOND's two
    Poisson equations, with psi = Phi_N and lap Phi = div(nu(|g_N|/a0) g_N) -/
theorem qumond_EL {G a0 ε : ℝ} (hG : G ≠ 0) (ha : 0 < a0) (hε : 0 < ε) {ρ Φ ψ : (Fin (n + 1) → ℝ) → ℝ}
    {U V : Set (Fin (n + 1) → ℝ)} (hUo : IsOpen U) (hUb : Bornology.IsBounded U)
    (hρ : ContinuousOn ρ (closure U)) (hΦ : ContDiff ℝ 1 Φ) (hψ : ContDiff ℝ 1 ψ) (hV : IsOpen V)
    (hUV : U ⊆ V) (hfar : ∀ x ∈ V, ε ≤ gsq ψ x / a0 ^ 2)
    (hJ1 : ∀ i, ContDiffOn ℝ 1 (pdi ψ i) V) (hJ2 : ∀ i, ContDiffOn ℝ 1 (qumondFlux G a0 Φ ψ i) V) :
    (StatPhi G a0 (Qe ε) ρ U Φ ψ ∧ StatPsi G a0 (Qe ε) ρ U Φ ψ) ↔
      ∀ x ∈ U, divV (pdi ψ) x = 4 * Real.pi * G * ρ x ∧ divV (qumondFlux G a0 Φ ψ) x = 0 := by
  have heq : ∀ i, EqOn (psiFlux G a0 (Qd ε) Φ ψ i) (qumondFlux G a0 Φ ψ i) V :=
    fun i x hx => psiFlux_eq_qumond ha (hfar x hx) i
  have hJ2' : ∀ i, ContDiffOn ℝ 1 (psiFlux G a0 (Qd ε) Φ ψ i) V :=
    fun i => (hJ2 i).congr (heq i)
  have hdiv : ∀ x ∈ V, divV (psiFlux G a0 (Qd ε) Φ ψ) x = divV (qumondFlux G a0 Φ ψ) x := by
    intro x hx
    unfold divV
    refine Finset.sum_congr rfl fun i _ => ?_
    have he : psiFlux G a0 (Qd ε) Φ ψ i =ᶠ[𝓝 x] qumondFlux G a0 Φ ψ i :=
      Filter.eventually_of_mem (hV.mem_nhds hx) (heq i)
    rw [he.fderiv_eq]
  rw [bipotential_EL hG ha.ne' (Qe_hasDeriv hε) (Qd_continuous hε) hUo hUb hρ hΦ hψ hV hUV hJ1 hJ2']
  exact ⟨fun h x hx => ⟨(h x hx).1, (hdiv x (hUV hx)) ▸ (h x hx).2⟩,
    fun h x hx => ⟨(h x hx).1, (hdiv x (hUV hx)).symm ▸ (h x hx).2⟩⟩

/-- B5: SPHERICAL REDUCTION. Gauss form of lap Phi = div(nu(|g_N|/a0) g_N) with regularity at the centre gives
    g = nu(g_N/a0) g_N, i.e. the law g^2/(a0 + g) = g_N -/
theorem spherical_qumond {g gN : ℝ → ℝ} {a0 : ℝ}
    (hEL : ∀ r, 0 < r → HasDerivAt (fun s => s ^ 2 * (g s - nuB (gN s / a0) * gN s)) 0 r)
    (hreg : Tendsto (fun r => r ^ 2 * (g r - nuB (gN r / a0) * gN r)) (𝓝[>] 0) (𝓝 0)) :
    ∀ r, 0 < r → g r = nuB (gN r / a0) * gN r := by
  obtain ⟨C, hC⟩ := isOpen_Ioi.exists_is_const_of_deriv_eq_zero
    (f := fun r => r ^ 2 * (g r - nuB (gN r / a0) * gN r)) isPreconnected_Ioi
    (fun r hr => (hEL r hr).differentiableAt.differentiableWithinAt)
    (fun r hr => by simpa using (hEL r hr).deriv)
  have hlim : Tendsto (fun r => r ^ 2 * (g r - nuB (gN r / a0) * gN r)) (𝓝[>] 0) (𝓝 C) := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with r hr
    exact (hC r hr).symm
  have hC0 : C = 0 := tendsto_nhds_unique hlim hreg
  intro r hr
  have h0 := hC r hr
  rw [hC0] at h0
  have hr2 : r ^ 2 ≠ 0 := by positivity
  have := (mul_eq_zero.mp h0).resolve_left hr2
  linarith

theorem spherical_qumond_law {g gN : ℝ → ℝ} {a0 : ℝ} (ha : 0 < a0)
    (hEL : ∀ r, 0 < r → HasDerivAt (fun s => s ^ 2 * (g s - nuB (gN s / a0) * gN s)) 0 r)
    (hreg : Tendsto (fun r => r ^ 2 * (g r - nuB (gN r / a0) * gN r)) (𝓝[>] 0) (𝓝 0))
    (hgN : ∀ r, 0 < r → 0 < gN r) :
    ∀ r, 0 < r → g r ^ 2 / (a0 + g r) = gN r := by
  intro r hr
  have hq := spherical_qumond hEL hreg r hr
  have hy : 0 < gN r / a0 := div_pos (hgN r hr) ha
  have hx : g r / a0 = nuB (gN r / a0) * (gN r / a0) := by
    rw [hq]; field_simp
  have hxp : 0 < g r / a0 := by rw [hx]; exact (nuB_root hy).1
  have hm := (muB_inv_iff hxp hy).mpr hx
  have hg : 0 < g r := by
    have := mul_pos hxp ha; rwa [div_mul_cancel₀ _ ha.ne'] at this
  refine (gauss_iff_law ha hg).mp ?_
  have : muB (g r / a0) * g r = (g r / a0 * muB (g r / a0)) * a0 := by field_simp
  rw [this, hm]; field_simp

end DRV1.BP
