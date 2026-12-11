import FEQ1_MainAux

/-!
# FEQ1_Main: matter and total first variation, field equations, non-triviality (blocks M, T, E, N)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
-/

noncomputable section
namespace FEQ1
open BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff

variable {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

/-! ## M, T, E -/

/-- **M** the matter first variation on every smooth background of the P = 0 sector. -/
theorem matter_variation (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) :
    HasDerivAt (dSm mu gam K W F Gf tau lam δ) (∫ x, DmVal mu gam K W F dF0 Gf tau lam δ x) 0 :=
  matter_variation_aux mu gam K hWc hFc hW hW0 hF hF0 hbg hV

/-- **T** the total first variation (HIL1's gravity plus the matter part). -/
theorem total_variation (Lam mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) :
    HasDerivAt (dStot Lam mu gam K W F Gf tau lam δ) (∫ x, DVal Lam mu gam K W F dF0 Gf tau lam δ x) 0 := by
  have hG := hilbert_variation hbg.bg hV.hG Lam K
  have hM := matter_variation mu gam K hWc hFc hW hW0 hF hF0 hbg hV
  have hEint : MeasureTheory.Integrable
      (fun x => ∑ m, ∑ n, sq Gf x * EinG Gf Lam m n x / (4 * K) * δ.G m n x) :=
    (ein_cont hbg.bg hV.hG Lam K).integrable_of_hasCompactSupport
      (hV.hG.hK.of_isClosed_subset (isClosed_tsupport _) (ein_supp hV.hG Lam K))
  have hDint := integrable_of_cont_off (DmVal_cont mu gam K W F dF0 hbg hV) hV.hG.hK
    fun x hx => DmVal_off mu gam K W F dF0 hV hx
  refine (hG.add hM).congr_deriv ?_
  rw [← MeasureTheory.integral_add hEint hDint]
  congr 1
  funext x
  exact (DVal_split Lam mu gam K W F dF0 Gf tau lam δ x).symm


/-- **E** the field equations: the total first variation vanishes for every admissible variation iff, at every
point of the chart, the symmetrised metric density, the clock density and the P density vanish. -/
theorem field_equations (Lam mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    (hbg : MBg U Gf tau lam) :
    (∀ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc → HasDerivAt (dStot Lam mu gam K W F Gf tau lam δ) 0 0) ↔
      ∀ x ∈ U, (∀ m n, EG Lam mu gam K W F Gf tau lam m n x + EG Lam mu gam K W F Gf tau lam n m x = 0) ∧
        Etau mu K Gf tau x = 0 ∧ ∀ c, EP gam dF0 Gf tau lam c x = 0 := by
  constructor
  · intro hstat x0 hx0
    have hU := hbg.bg.hU
    have hd := densities_continuousOn Lam mu gam K W F dF0 hbg
    have hint0 : ∀ δ Kc, MVar U δ Kc → ∫ x, DVal Lam mu gam K W F dF0 Gf tau lam δ x = 0 := fun δ Kc hV =>
      (total_variation Lam mu gam K hWc hFc hW hW0 hF hF0 hbg hV).unique (hstat δ Kc hV)
    refine ⟨fun m n => ?_, ?_, fun c => ?_⟩
    · refine fund_lemma (g := fun x => EG Lam mu gam K W F Gf tau lam m n x + EG Lam mu gam K W F Gf tau lam n m x)
        hU ((hd.1 m n).add (hd.1 n m)) (fun φ hφ hcs hsU => ?_) x0 hx0
      have h1 := hint0 _ _ (mvar_varG hφ hcs hsU m n)
      simp only [DVal_varG] at h1
      exact h1
    · refine fund_lemma (g := fun x => Etau mu K Gf tau x) hU hd.2.1 (fun φ hφ hcs hsU => ?_) x0 hx0
      have h1 := hint0 _ _ (mvar_varT hφ hcs hsU)
      simp only [DVal_varT] at h1
      exact h1
    · refine fund_lemma (g := fun x => EP gam dF0 Gf tau lam c x) hU (hd.2.2 c) (fun φ hφ hcs hsU => ?_) x0 hx0
      have h1 := hint0 _ _ (mvar_varP hφ hcs hsU c)
      simp only [DVal_varP] at h1
      exact h1
  · intro h δ Kc hV
    have hT := total_variation Lam mu gam K hWc hFc hW hW0 hF hF0 hbg hV
    have hz : ∀ x, DVal Lam mu gam K W F dF0 Gf tau lam δ x = 0 := by
      intro x
      by_cases hx : x ∈ U
      · obtain ⟨hG, hTt, hP⟩ := h x hx
        have hG' : ∀ m n, EG Lam mu gam K W F Gf tau lam m n x = 0 := fun m n => by
          have h1 := hG m n
          rw [EG_symm Lam mu gam K W F hbg hx n m] at h1
          linarith
        simp [DVal, hG', hTt, hP]
      · exact DVal_off Lam mu gam K W F dF0 hV (fun h' => hx (hV.hG.hKU h'))
    simp only [hz, MeasureTheory.integral_zero] at hT
    exact hT


/-! ## N: non-triviality -/

/-- N1 the class `MVar` holds, at every point of every open chart domain, a variation non-zero in every field. -/
theorem mvar_nontrivial (hU : IsOpen U) {x0 : X} (hx0 : x0 ∈ U) :
    ∃ (δ : BHS1.A7.Var) (Kc : Set X), MVar U δ Kc ∧ δ.G 0 0 x0 ≠ 0 ∧ δ.T x0 ≠ 0 ∧ (∀ c, δ.P c x0 ≠ 0) ∧
      δ.lam x0 ≠ 0 := by
  obtain ⟨f, hfs, hfc, hfd, -, hf1⟩ := exists_contDiff_tsupport_subset (n := ⊤) (hU.mem_nhds hx0)
  refine ⟨⟨fun _ _ => f, f, fun _ => f, f⟩, tsupport f, ?_, ?_, ?_, ?_, ?_⟩
  · exact
      { hG := { smooth := fun _ _ => hfd
                symm := fun _ _ _ => rfl
                hK := hfc.isCompact
                hKU := hfs
                supp := fun _ _ => subset_rfl }
        cT := hfd
        cP := fun _ => hfd
        cl := hfd
        sT := subset_rfl
        sP := fun _ => subset_rfl
        sl := subset_rfl }
  all_goals simp [hf1]

/-- the flat background with a clock running at twice the coordinate rate (Q = 2). -/
def tau2 : X → ℝ := fun x => 2 * x 0

lemma pd_tau2 (a : Fin 4) (x : X) : pd a tau2 x = if a = 0 then 2 else 0 := by
  unfold pd tau2
  fin_cases a
  · simp [Function.update_self]
  all_goals simp [Function.update_of_ne]

lemma flat2_background : MBg Set.univ etaF tau2 lam0 where
  bg := etaF_background
  tau_smooth := (contDiff_const.mul (contDiff_apply ℝ ℝ (0 : Fin 4))).contDiffOn
  lam_smooth := contDiffOn_const
  timelike := fun x _ => by simp [etaF, pd_tau2]

lemma Q_flat2 (x : X) : (bj etaF tau2 lam0 x).Q = 2 := by
  unfold Jet.Q Qf
  simp [bj, cj, mat, etaF, pd_tau2]

lemma EG_flat2 (mu gam K : ℝ) {W F : ℝ → ℝ} (hK : K ≠ 0) (hW0 : W 0 = 0) (hF0 : F 0 = 0) (x : X) :
    EG 0 mu gam K W F etaF tau2 lam0 0 0 x = -(3 * mu ^ 2 / (4 * K)) := by
  unfold EG TmF Tm
  have hT : (bj etaF tau2 lam0 x).T1 0 = 2 := by simp [bj, cj, pd_tau2]
  have hg : gl (bj etaF tau2 lam0 x).G 0 0 = -1 := by
    have := etaF_low 0 0 x
    exact this
  have hs : sq etaF x = 1 := by simp [HIL1.sq, Sg, det4, mat, etaF]
  rw [Q_flat2, hT, hg, hs, etaF_einstein, hW0, hF0]
  field_simp
  ring

/-- N2 the value of T is not zero for some background and variation: flat space, Lam = 0, Q = 2 (not a solution),
mu != 0, K != 0. -/
theorem total_value_ne_zero (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hmu : mu ≠ 0) (hK : K ≠ 0)
    (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0)
    (hF0 : F 0 = 0) :
    MBg Set.univ etaF tau2 lam0 ∧ ∃ (δ : BHS1.A7.Var) (Kc : Set X), MVar Set.univ δ Kc ∧
      ∃ d : ℝ, d ≠ 0 ∧ HasDerivAt (dStot 0 mu gam K W F etaF tau2 lam0 δ) d 0 := by
  refine ⟨flat2_background, ?_⟩
  obtain ⟨f, -, hfc, hfd, hfr, hf1⟩ :=
    exists_contDiff_tsupport_subset (n := ⊤) (Filter.univ_mem (f := nhds (0 : X)))
  have hV := mvar_varG (U := Set.univ) hfd hfc (Set.subset_univ _) 0 0
  have hT := total_variation 0 mu gam K hWc hFc hW hW0 hF hF0 flat2_background hV
  simp only [DVal_varG, EG_flat2 mu gam K hK hW0 hF0] at hT
  rw [MeasureTheory.integral_mul_const] at hT
  refine ⟨varG f 0 0, tsupport f, hV, _, ?_, hT⟩
  have hpos : 0 < ∫ x, f x :=
    hfd.continuous.integral_pos_of_hasCompactSupport_nonneg_nonzero hfc
      (fun x => (hfr ⟨x, rfl⟩).1) (x := 0) (by rw [hf1]; norm_num)
  have hc : -(3 * mu ^ 2 / (4 * K)) + -(3 * mu ^ 2 / (4 * K)) ≠ 0 := by
    have h4 : (4 * K) ≠ 0 := mul_ne_zero (by norm_num) hK
    have : 3 * mu ^ 2 / (4 * K) ≠ 0 := div_ne_zero (mul_ne_zero (by norm_num) (pow_ne_zero 2 hmu)) h4
    intro h; apply this; linarith
  exact mul_ne_zero hpos.ne' hc


end FEQ1
end
