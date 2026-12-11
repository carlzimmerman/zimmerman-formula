import HIL1_SdS
import HIL1_RicSym
import GRAVCERT
import GCW1

/-!
# HIL1 block C: the certificate's Hilbert premise derived from the Lean-defined action

Lane HIL1 (Hilbert's variation, Carroll gr-qc/9712019v1 eqs. (4.65)-(4.66), in Lean).

* C2 `IsELDensity U Lam K Gf E`: `E` is continuous on `U`, symmetric, and is the Euler-Lagrange density of the
  Lean-defined action difference `dS` for every admissible `Variation`; `isELDensity_einstein`: the Einstein
  expression `sq * EinG / (4K)` is one (from `HIL1.hilbert_variation`).
* C3 `elDensity_unique`: two such densities agree at every point of `U` (uniqueness of derivatives and the
  fundamental lemma of the calculus of variations, Mathlib's `IsOpen.ae_eq_zero_of_integral_contDiff_smul_eq_zero`).
* C4 `hilbertVariationAll_of_isELDensity`: on GRAVCERT's chart `D6 Uall` (`0 < M`, `0 ≤ Lam`) an Euler-Lagrange
  density of the hole's inverse metric satisfies GRAVCERT's cited premise `HilbertVariationAll`.
* C5 `GravPremisesA`: GRAVCERT's `GravPremises` with the cited field `hilbert` replaced by `eld : IsELDensity ...`;
  `GravPremisesA.toGrav`, `gravity_certified_from_action` (the master theorem's seven blocks) and
  `gravPremisesA_nonempty` (a model on each footing).
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

noncomputable section
namespace HIL1
open BHS1.A5 BHS1.A6 GRAVCERT.Horizon MeasureTheory Real
open scoped ContDiff

/-- **C2** `E` is an Euler-Lagrange density of the Lean-defined action difference on `U`. -/
def IsELDensity (U : Set X) (Lam K : ℝ) (Gf : Field) (E : Fin 4 → Fin 4 → X → ℝ) : Prop :=
  (∀ m n, ContinuousOn (E m n) U) ∧ (∀ m n, ∀ x ∈ U, E m n x = E n m x) ∧
    ∀ dG Kc, Variation U dG Kc → HasDerivAt (dS Lam K Gf dG) (∫ x, ∑ m, ∑ n, E m n x * dG m n x) 0

lemma EinG_continuousOn {U : Set X} {Gf : Field} (hB : Background U Gf) (Lam : ℝ) (m n : Fin 4) :
    ContinuousOn (fun x => EinG Gf Lam m n x) U := by
  have hR : ∀ b c, ContinuousOn (RicG Gf b c) U := fun b c => (RicG_contDiffOn hB b c).continuousOn
  have hl : ∀ b c, ContinuousOn (low Gf b c) U := fun b c => (low_contDiffOn hB b c).continuousOn
  have hG : ∀ b c, ContinuousOn (Gf b c) U := fun b c => (hB.smooth b c).continuousOn
  have hRs : ContinuousOn (RsG Gf) U := by
    have : RsG Gf = fun x => ∑ b, ∑ c, Gf b c x * RicG Gf b c x := rfl
    rw [this]
    exact continuousOn_finsetSum _ fun b _ => continuousOn_finsetSum _ fun c _ => (hG b c).mul (hR b c)
  unfold EinG
  exact ((hR m n).sub ((hRs.mul (hl m n)).div_const 2)).add (continuousOn_const.mul (hl m n))

/-- **C2, existence** the Einstein expression `sq * EinG / (4K)` is an Euler-Lagrange density on every background. -/
theorem isELDensity_einstein {U : Set X} {Lam K : ℝ} {Gf : Field} (hB : Background U Gf) :
    IsELDensity U Lam K Gf (fun m n x => sq Gf x * EinG Gf Lam m n x / (4 * K)) := by
  refine ⟨fun m n => ?_, fun m n x hx => ?_, fun dG Kc hV => hilbert_variation hB hV Lam K⟩
  · exact ((sq_contDiffOn hB).continuousOn.mul (EinG_continuousOn hB Lam m n)).div_const _
  · simp only [EinG, RicG_symm hB hx m n, low_symm hB hx m n]

/-- the symmetric unit pattern on the pair (m, n), (n, m). -/
def upair (m n a b : Fin 4) : ℝ :=
  (if a = m then 1 else 0) * (if b = n then 1 else 0) + (if a = n then 1 else 0) * (if b = m then 1 else 0)

lemma upair_symm (m n a b : Fin 4) : upair m n a b = upair m n b a := by unfold upair; ring

lemma sum_upair (m n : Fin 4) (T : Fin 4 → Fin 4 → ℝ) : ∑ a, ∑ b, T a b * upair m n a b = T m n + T n m := by
  simp [upair, mul_add, Finset.sum_add_distrib, mul_ite]

/-- **C3, uniqueness** two Euler-Lagrange densities of the same action difference agree at every point of `U`. -/
theorem elDensity_unique {U : Set X} {Lam K : ℝ} {Gf : Field} {E E' : Fin 4 → Fin 4 → X → ℝ}
    (hB : Background U Gf) (h1 : IsELDensity U Lam K Gf E) (h2 : IsELDensity U Lam K Gf E') :
    ∀ x ∈ U, ∀ m n, E m n x = E' m n x := by
  intro x0 hx0 m n
  have hU := hB.hU
  set f : X → ℝ := fun x => (E m n x + E n m x) - (E' m n x + E' n m x) with hf
  have hfc : ContinuousOn f U :=
    ((h1.1 m n).add (h1.1 n m)).sub ((h2.1 m n).add (h2.1 n m))
  have key : ∀ φ : X → ℝ, ContDiff ℝ ∞ φ → HasCompactSupport φ → tsupport φ ⊆ U → ∫ x, φ x • f x = 0 := by
    intro φ hφ hcs hsU
    let dG : Field := fun a b x => φ x * upair m n a b
    have hV : Variation U dG (tsupport φ) :=
      { smooth := fun a b => hφ.mul contDiff_const
        symm := fun a b x => by simp only [dG, upair_symm m n a b]
        hK := hcs
        hKU := hsU
        supp := fun a b => tsupport_mul_subset_left }
    have heq := (h1.2.2 dG _ hV).unique (h2.2.2 dG _ hV)
    have hpt : ∀ (T : Fin 4 → Fin 4 → X → ℝ) x, ∑ a, ∑ b, T a b x * dG a b x = φ x * (T m n x + T n m x) := by
      intro T x
      rw [← sum_upair m n (fun a b => T a b x), Finset.mul_sum]
      refine Finset.sum_congr rfl fun a _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun b _ => ?_
      simp only [dG]; ring
    simp only [hpt] at heq
    have hint : ∀ T : Fin 4 → Fin 4 → X → ℝ, (∀ a b, ContinuousOn (T a b) U) →
        Integrable (fun x => φ x * (T m n x + T n m x)) := by
      intro T hT
      have hts : tsupport (fun x => φ x * (T m n x + T n m x)) ⊆ tsupport φ := tsupport_mul_subset_left
      have hc : Continuous (fun x => φ x * (T m n x + T n m x)) :=
        (hφ.continuous.continuousOn.mul ((hT m n).add (hT n m))).continuous_of_tsupport_subset hU
          (hts.trans hsU)
      exact hc.integrable_of_hasCompactSupport (hcs.of_isClosed_subset (isClosed_tsupport _) hts)
    have e : (fun x => φ x • f x) = fun x => φ x * (E m n x + E n m x) - φ x * (E' m n x + E' n m x) := by
      funext x; simp only [hf, smul_eq_mul]; ring
    rw [e, integral_sub (hint E h1.1) (hint E' h2.1), heq, sub_self]
  have hae := hU.ae_eq_zero_of_integral_contDiff_smul_eq_zero (μ := volume)
    (hfc.locallyIntegrableOn hU.measurableSet) key
  have hres : f =ᵐ[volume.restrict U] 0 := (ae_restrict_iff' hU.measurableSet).mpr hae
  have hEq := Measure.eqOn_open_of_ae_eq hres hU hfc continuousOn_const
  have h0 : f x0 = 0 := hEq hx0
  have s1 := h1.2.1 m n x0 hx0
  have s2 := h2.2.1 m n x0 hx0
  simp only [hf] at h0
  linarith

/-- the hole's inverse metric is a background on GRAVCERT's horizon-inclusive chart `D6 Uall`. -/
theorem sds_background_all {s M Lam : ℝ} (hM : 0 < M) (hL : 0 ≤ Lam) : Background (D6 Uall) (giS s M Lam) :=
  sds_background_on isOpen_Uall (fun _ hr => hr) (fun r hr => Uall_w M Lam r hM hL hr)

/-- S2 on `D6 Uall`. -/
theorem EinG_sds_all {s M Lam : ℝ} {x : X} (hx : x ∈ D6 Uall) (m n : Fin 4) :
    EinG (giS s M Lam) Lam m n x = Ein (vS s M Lam) Lam m n x :=
  EinG_sds_on isOpen_Uall (fun _ hr => hr) hx m n

/-- **C4** an Euler-Lagrange density of the Lean-defined action at the hole satisfies GRAVCERT's cited premise. -/
theorem hilbertVariationAll_of_isELDensity {s M Lam K : ℝ} {E : Fin 4 → Fin 4 → X → ℝ} (hM : 0 < M)
    (hL : 0 ≤ Lam) (hE : IsELDensity (D6 Uall) Lam K (giS s M Lam) E) : HilbertVariationAll s M Lam K E := by
  intro x hx m n
  have hB := sds_background_all (s := s) hM hL
  rw [elDensity_unique hB hE (isELDensity_einstein hB) x hx m n]
  show sq (giS s M Lam) x * EinG (giS s M Lam) Lam m n x / (4 * K) = _
  rw [EinG_sds_all hx]
  rfl

/-- **C5** GRAVCERT's premise structure with the cited field `hilbert` replaced by `eld`: the gravitational
Euler-Lagrange expression is an Euler-Lagrange density of the Lean-defined action difference on `D6 Uall`. -/
structure GravPremisesA extends FPC1Full.FullPremises where
  Mbh : ℝ
  Mbh_pos : 0 < Mbh
  Lam : ℝ
  Lam_nonneg : 0 ≤ Lam
  s : ℝ
  s_sq : s ^ 2 = 1
  muK : ℝ
  muK_nonneg : 0 ≤ muK
  gam : ℝ
  W : ℝ → ℝ
  F : ℝ → ℝ
  dF0 : ℝ
  W_deriv : HasDerivAt W 0 0
  W_zero : W 0 = 0
  F_deriv : HasDerivAt F dF0 0
  F_zero : F 0 = 0
  ELgrav : Fin 4 → Fin 4 → BHS1.A5.X → ℝ
  /-- the field replacing GRAVCERT's cited `hilbert`: derived, not cited. -/
  eld : IsELDensity (D6 Uall) Lam (4 * π * G) (giS s Mbh Lam) ELgrav

/-- **C5** every `GravPremisesA` gives a `GravPremises` (its `hilbert` field proved by C4). -/
def GravPremisesA.toGrav (P : GravPremisesA) : GRAVCERT.GravPremises where
  toFullPremises := P.toFullPremises
  Mbh := P.Mbh
  Mbh_pos := P.Mbh_pos
  Lam := P.Lam
  Lam_nonneg := P.Lam_nonneg
  s := P.s
  s_sq := P.s_sq
  muK := P.muK
  muK_nonneg := P.muK_nonneg
  gam := P.gam
  W := P.W
  F := P.F
  dF0 := P.dF0
  W_deriv := P.W_deriv
  W_zero := P.W_zero
  F_deriv := P.F_deriv
  F_zero := P.F_zero
  ELgrav := P.ELgrav
  hilbert := hilbertVariationAll_of_isELDensity P.Mbh_pos P.Lam_nonneg P.eld

/-- **C5** the master theorem's seven blocks, from the premise structure without the cited field. -/
theorem gravity_certified_from_action (P : GravPremisesA) :
    GRAVCERT.PremiseList P.toGrav ∧ GRAVCERT.ClassicalAnchors P.toGrav ∧ GRAVCERT.BHChart P.toGrav ∧
      GRAVCERT.BHObservables P.toGrav ∧ GRAVCERT.WeakFieldLaw P.toGrav ∧ GRAVCERT.HorizonChart P.toGrav ∧
      GRAVCERT.Boundary P.toGrav :=
  GRAVCERT.gravity_certified P.toGrav

/-- a `GravPremisesA` over any full premises with free hole data; `ELgrav` is the Lean-defined Einstein expression. -/
def mkGravA (F : FPC1Full.FullPremises) (Mbh : ℝ) (hM : 0 < Mbh) (Lam : ℝ) (hL : 0 ≤ Lam) (s : ℝ)
    (hs : s ^ 2 = 1) (muK : ℝ) (hmu : 0 ≤ muK) (gam : ℝ) (W Fl : ℝ → ℝ) (dF0 : ℝ) (hW0 : W 0 = 0)
    (hW : HasDerivAt W 0 0) (hF0 : Fl 0 = 0) (hF : HasDerivAt Fl dF0 0) : GravPremisesA where
  toFullPremises := F
  Mbh := Mbh
  Mbh_pos := hM
  Lam := Lam
  Lam_nonneg := hL
  s := s
  s_sq := hs
  muK := muK
  muK_nonneg := hmu
  gam := gam
  W := W
  F := Fl
  dF0 := dF0
  W_deriv := hW
  W_zero := hW0
  F_deriv := hF
  F_zero := hF0
  ELgrav := fun m n x => sq (giS s Mbh Lam) x * EinG (giS s Mbh Lam) Lam m n x / (4 * (4 * π * F.G))
  eld := isELDensity_einstein (sds_background_all hM hL)

/-- **C5, a model on each footing** (GCW1's model: FPC1 A16's `fullWitness`, Mbh = 1, Lambda = 0, s = 1,
muK = 0, gam = 0, W = F = 0), with `eld` proved, not cited. -/
theorem gravPremisesA_nonempty (f : DRV1.Footing) :
    ∃ P : GravPremisesA, P.footing = f ∧ P.X = 541 / 100 ∧ 0 < P.Mbh ∧ 0 ≤ P.Lam := by
  obtain ⟨SP, hf⟩ := FPC1FS.static_consistent f
  exact ⟨mkGravA (FPC1Full.fullWitness SP (ρ := 1) (m := 1) (μ := 1) one_pos one_pos one_pos)
    1 one_pos 0 le_rfl 1 (by norm_num) 0 le_rfl 0 (fun _ => 0) (fun _ => 0) 0 rfl (hasDerivAt_const _ _) rfl
    (hasDerivAt_const _ _), hf, SP.X_measured, one_pos, le_rfl⟩

/-- the model's certificate: on each footing a `GravPremisesA` for which the master theorem's conclusion holds. -/
theorem gravity_certified_from_action_nonvacuous (f : DRV1.Footing) :
    ∃ P : GravPremisesA, P.footing = f ∧
      (GRAVCERT.PremiseList P.toGrav ∧ GRAVCERT.ClassicalAnchors P.toGrav ∧ GRAVCERT.BHChart P.toGrav ∧
        GRAVCERT.BHObservables P.toGrav ∧ GRAVCERT.WeakFieldLaw P.toGrav ∧ GRAVCERT.HorizonChart P.toGrav ∧
        GRAVCERT.Boundary P.toGrav) := by
  obtain ⟨P, hf, -⟩ := gravPremisesA_nonempty f
  exact ⟨P, hf, gravity_certified_from_action P⟩

end HIL1
end
