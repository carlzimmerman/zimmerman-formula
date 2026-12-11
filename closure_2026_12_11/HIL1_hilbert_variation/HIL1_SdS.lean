import HIL1_Main
import HIL1_Matter

/-!
# HIL1 block S: Hilbert's variation at the black-hole background (PG Schwarzschild-de Sitter chart), smooth class

Lane HIL1 (Hilbert's variation, Carroll gr-qc/9712019v1 eqs. (4.65)-(4.66), in Lean). The general chart theorem
`HIL1.hilbert_variation` is applied to the inverse metric of the stealth hole, `giS s M Lam = gi (vS s M Lam)`
(BHS1 A5), on the chart domain `D6 (US M Lam)` (BHS1 A6), for the smooth class `VarOKs` of `HIL1_Matter.lean`.

* S1 `sds_background`: the hole's inverse metric is an admissible `Background` on `D6 (US M Lam)`.
* S2 `EinG_sds`: there the Lean-defined `EinG` equals BHS1 A5's `Ein`.
* S3 `hilbert_sds`: BHS1 A7's `HilbertIntegrated` equation for the Lean-defined variation `dS`.
* S4 `gravity_first_variation_zero`, S5 `total_action_stationary`: the gravity and the total first variation vanish.
* `varOKs_nontrivial`: the class is not empty of non-zero variations.

S1 and S2 are proved once for any radius set `U` of positive radii with `0 < wS M Lam` on it (`sds_background_on`,
`EinG_sds_on`); `HIL1_Cert.lean` uses them on GRAVCERT's chart `Uall`.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

noncomputable section
namespace HIL1
open BHS1.A5 BHS1.A6 HIL1.A7s
open scoped ContDiff

/-- the inverse metric of the PG Schwarzschild-de Sitter hole as a field. -/
def giS (s M Lam : ℝ) : Field := fun a b x => gi (vS s M Lam) a b x

section general
variable {s M Lam : ℝ} {U : Set ℝ}

lemma vS_contDiffAt_of {r : ℝ} (h0 : r ≠ 0) (hw : 0 < wS M Lam r) {n : WithTop ℕ∞} :
    ContDiffAt ℝ n (vS s M Lam) r := by
  have hw' : ContDiffAt ℝ n (wS M Lam) r := by unfold wS; fun_prop (disch := assumption)
  exact contDiffAt_const.mul (hw'.sqrt hw.ne')

lemma mat_giS (x : X) : mat (giS s M Lam) x = (j0 (vS s M Lam) x).G := rfl

lemma giS_contDiffOn (hU0 : ∀ r ∈ U, 0 < r) (hUw : ∀ r ∈ U, 0 < wS M Lam r) (a b : Fin 4) :
    ContDiffOn ℝ ∞ (giS s M Lam a b) (D6 U) := by
  intro y hy
  refine ContDiffAt.contDiffWithinAt ?_
  have hr : y 1 ≠ 0 := (hU0 _ hy.1).ne'
  have hv : ContDiffAt ℝ ∞ (fun y : X => vS s M Lam (y 1)) y :=
    ContDiffAt.comp (g := vS s M Lam) (f := fun y : X => y 1) y (vS_contDiffAt_of (s := s) hr (hUw _ hy.1))
      (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hs : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have h2 : ContDiffAt ℝ ∞ (fun y : X => y 2) y := (contDiff_apply ℝ ℝ (2 : Fin 4)).contDiffAt
  have h1 : ContDiffAt ℝ ∞ (fun y : X => y 1) y := (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hsin : ContDiffAt ℝ ∞ (fun y : X => Real.sin (y 2)) y := Real.contDiff_sin.contDiffAt.comp y h2
  have hr2 : ContDiffAt ℝ ∞ (fun y : X => (y 1 ^ 2)⁻¹) y := (h1.pow 2).inv (pow_ne_zero 2 hr)
  have hrs : ContDiffAt ℝ ∞ (fun y : X => (y 1 ^ 2 * Real.sin (y 2) ^ 2)⁻¹) y :=
    ((h1.pow 2).mul (hsin.pow 2)).inv (mul_ne_zero (pow_ne_zero 2 hr) (pow_ne_zero 2 hs))
  have hs2 : Real.sin (y 2) ^ 2 ≠ 0 := pow_ne_zero 2 hs
  have hr2' : y 1 ^ 2 ≠ 0 := pow_ne_zero 2 hr
  show ContDiffAt ℝ ∞ (gi (vS s M Lam) a b) y
  rw [gi_eq]
  fin_cases a <;> fin_cases b <;> simp only [gicf, Matrix.cons_val, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk] <;>
    norm_num <;> fun_prop (disch := assumption)

/-- S1 on a general radius set. -/
theorem sds_background_on (hUo : IsOpen U) (hU0 : ∀ r ∈ U, 0 < r) (hUw : ∀ r ∈ U, 0 < wS M Lam r) :
    Background (D6 U) (giS s M Lam) where
  hU := isOpen_D6 hUo
  smooth := giS_contDiffOn hU0 hUw
  symm := by
    intro a b x _
    fin_cases a <;> fin_cases b <;> simp [giS, gi, gicf, Matrix.cons_val]
  det := by
    intro x hx
    rw [mat_giS, det_j0 _ x (hU0 _ hx.1).ne' hx.2.ne']
    have hp : 0 < x 1 ^ 2 * Real.sin (x 2) := mul_pos (pow_pos (hU0 _ hx.1) 2) hx.2
    have : 0 < ((x 1 ^ 2 * Real.sin (x 2))⁻¹) ^ 2 := pow_pos (inv_pos.mpr hp) 2
    linarith

lemma low_giS (hU0 : ∀ r ∈ U, 0 < r) {y : X} (hy : y ∈ D6 U) (a b : Fin 4) :
    low (giS s M Lam) a b y = g (vS s M Lam) a b y := by
  unfold low
  rw [mat_giS, gl_j0 _ y (hU0 _ hy.1).ne' hy.2.ne']

lemma GamG_giS (hUo : IsOpen U) (hU0 : ∀ r ∈ U, 0 < r) {y : X} (hy : y ∈ D6 U) (a b c : Fin 4) :
    GamG (giS s M Lam) a b c y = Gam (vS s M Lam) a b c y := by
  unfold GamG Gam
  refine Finset.sum_congr rfl fun d _ => ?_
  have hO := isOpen_D6 hUo
  rw [pd_congr hO (fun z hz => low_giS hU0 hz d c) hy, pd_congr hO (fun z hz => low_giS hU0 hz d b) hy,
    pd_congr hO (fun z hz => low_giS hU0 hz b c) hy]
  rfl

lemma RicG_giS (hUo : IsOpen U) (hU0 : ∀ r ∈ U, 0 < r) {y : X} (hy : y ∈ D6 U) (b c : Fin 4) :
    RicG (giS s M Lam) b c y = Ric (vS s M Lam) b c y := by
  unfold RicG Ric
  have hO := isOpen_D6 hUo
  congr 1
  · refine Finset.sum_congr rfl fun a _ => ?_
    rw [pd_congr hO (fun z hz => GamG_giS hUo hU0 hz a b c) hy, pd_congr hO (fun z hz => GamG_giS hUo hU0 hz a b a) hy]
  · refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun e _ => ?_
    simp only [GamG_giS hUo hU0 hy]

lemma RsG_giS (hUo : IsOpen U) (hU0 : ∀ r ∈ U, 0 < r) {y : X} (hy : y ∈ D6 U) :
    RsG (giS s M Lam) y = Rs (vS s M Lam) y := by
  unfold RsG Rs
  refine Finset.sum_congr rfl fun b _ => Finset.sum_congr rfl fun c _ => ?_
  rw [RicG_giS hUo hU0 hy]; rfl

/-- S2 on a general radius set. -/
theorem EinG_sds_on (hUo : IsOpen U) (hU0 : ∀ r ∈ U, 0 < r) {x : X} (hx : x ∈ D6 U) (m n : Fin 4) :
    EinG (giS s M Lam) Lam m n x = Ein (vS s M Lam) Lam m n x := by
  unfold EinG Ein
  rw [RicG_giS hUo hU0 hx, RsG_giS hUo hU0 hx, low_giS hU0 hx]

end general

section chart
variable {s M Lam : ℝ}

lemma US_pos : ∀ r ∈ US M Lam, 0 < r := fun _ hr => hr.1

/-- **S1** the hole's inverse metric is an admissible background on the chart domain `D6 (US M Lam)`. -/
theorem sds_background : Background (D6 (US M Lam)) (giS s M Lam) :=
  sds_background_on isOpen_US US_pos (fun _ hr => US_w hr)

/-- **S2** on `D6 (US M Lam)` the Lean-defined Einstein expression is BHS1 A5's `Ein`. -/
theorem EinG_sds {x : X} (hx : x ∈ D6 (US M Lam)) (m n : Fin 4) :
    EinG (giS s M Lam) Lam m n x = Ein (vS s M Lam) Lam m n x :=
  EinG_sds_on isOpen_US US_pos hx m n

/-- an admissible `VarOKs` variation with symmetric `δ.G` gives an HIL1 `Variation` of the hole's inverse metric. -/
lemma variation_of_varOKs {δ : BHS1.A7.Var} {Kc : Set X} (hok : VarOKs M Lam δ Kc)
    (hsym : ∀ a b x, δ.G a b x = δ.G b a x) : Variation (D6 (US M Lam)) δ.G Kc where
  smooth := hok.cG
  symm := hsym
  hK := hok.hK
  hKU := hok.hKD
  supp := hok.sG

/-- **S3** BHS1 A7's `HilbertIntegrated` equation, for the Lean-defined action difference `dS`, on the smooth class. -/
theorem hilbert_sds (K : ℝ) {δ : BHS1.A7.Var} {Kc : Set X} (hok : VarOKs M Lam δ Kc)
    (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    HasDerivAt (dS Lam K (giS s M Lam) δ.G)
      (∫ x, ∑ m, ∑ n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K) * δ.G m n x) 0 := by
  have h := hilbert_variation (sds_background (s := s)) (variation_of_varOKs hok hsym) Lam K
  have he : (fun x => ∑ m, ∑ n, sq (giS s M Lam) x * EinG (giS s M Lam) Lam m n x / (4 * K) * δ.G m n x) =
      fun x => ∑ m, ∑ n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K) * δ.G m n x := by
    funext x
    by_cases hx : x ∈ D6 (US M Lam)
    · refine Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun n _ => ?_
      rw [EinG_sds hx]; rfl
    · have hxK : x ∉ Kc := fun h => hx (hok.hKD h)
      have hz : ∀ m n, δ.G m n x = 0 := fun m n => (BHS1.A7.ev_zero (hok.sG m n) hxK).self_of_nhds
      simp [hz]
  rw [he] at h
  exact h

/-- **S4** with `s ^ 2 = 1` (the stealth hole), the gravity first variation vanishes. -/
theorem gravity_first_variation_zero (hs : s ^ 2 = 1) (K : ℝ) {δ : BHS1.A7.Var} {Kc : Set X}
    (hok : VarOKs M Lam δ Kc) (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    HasDerivAt (dS Lam K (giS s M Lam) δ.G) 0 0 := by
  have h := hilbert_sds (s := s) K hok hsym
  have hz : (fun x => ∑ m, ∑ n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K) * δ.G m n x) =
      fun _ => 0 := by
    funext x
    by_cases hx : x ∈ D6 (US M Lam)
    · simp [sds_einstein hs (D6_sub hx)]
    · have hxK : x ∉ Kc := fun h => hx (hok.hKD h)
      simp [(BHS1.A7.ev_zero (hok.sG _ _) hxK).self_of_nhds]
  rw [hz, MeasureTheory.integral_zero] at h
  exact h

/-- **S5** with `s ^ 2 = 1` and A7's hypotheses on `W`, `F`: the total first variation (Lean-defined gravity action
difference plus the matter action of (A)) vanishes for every `VarOKs` variation with symmetric `δ.G`. -/
theorem total_action_stationary (hs : s ^ 2 = 1) (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hWc : Continuous W)
    (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    {δ : BHS1.A7.Var} {Kc : Set X} (hok : VarOKs M Lam δ Kc) (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    HasDerivAt (fun ε => dS Lam K (giS s M Lam) δ.G ε + ∫ x, BHS1.A7.Phi mu gam K W F (vS s M Lam) δ (ε, x)) 0 0 := by
  have hg := gravity_first_variation_zero hs K hok hsym
  have hm := action_hasDeriv (gam := gam) (dF0 := dF0) hs mu K hWc hFc hW hW0 hF hF0 hok
  rw [matter_first_variation_zero hs mu K W F hW hW0 hF hF0 hok] at hm
  have h := hg.add hm
  rw [add_zero] at h
  exact h

/-- the smooth class is not empty of non-zero variations: a smooth bump in the chart domain. -/
theorem varOKs_nontrivial (hne : (D6 (US M Lam)).Nonempty) :
    ∃ (δ : BHS1.A7.Var) (Kc : Set X), VarOKs M Lam δ Kc ∧ (∀ a b x, δ.G a b x = δ.G b a x) ∧
      ∃ x, δ.G 0 0 x ≠ 0 := by
  obtain ⟨x0, hx0⟩ := hne
  obtain ⟨e, he, hball⟩ := Metric.isOpen_iff.mp (isOpen_D6 (isOpen_US (M := M) (Lam := Lam))) x0 hx0
  let φ : ContDiffBump x0 := ⟨e / 4, e / 2, by positivity, by linarith⟩
  have hKc : Metric.closedBall x0 (e / 2) ⊆ D6 (US M Lam) :=
    (Metric.closedBall_subset_ball (by linarith)).trans hball
  have hsupp : tsupport (φ : X → ℝ) ⊆ Metric.closedBall x0 (e / 2) := by rw [φ.tsupport_eq]
  have h0 : ∀ {f : X → ℝ}, f = 0 → tsupport f ⊆ Metric.closedBall x0 (e / 2) := by
    intro f hf; subst hf; simp
  refine ⟨⟨fun _ _ => φ, 0, fun _ => 0, 0⟩, Metric.closedBall x0 (e / 2), ?_, fun _ _ _ => rfl, x0, ?_⟩
  · exact
      { cG := fun _ _ => φ.contDiff
        cT := contDiff_const
        cP := fun _ => contDiff_const
        cl := contDiff_const
        hK := isCompact_closedBall x0 (e / 2)
        hKD := hKc
        sG := fun _ _ => hsupp
        sT := h0 rfl
        sP := fun _ => h0 rfl
        sl := h0 rfl }
  · show φ x0 ≠ 0
    rw [φ.one_of_mem_closedBall (Metric.mem_closedBall_self (by positivity))]
    exact one_ne_zero

end chart
end HIL1
end
