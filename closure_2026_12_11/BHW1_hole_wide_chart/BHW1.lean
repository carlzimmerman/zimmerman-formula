import FEQ1_Hole

/-!
# BHW1: the stealth hole on the wide chart (through the horizon and in the interior), on the smooth class

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

The Painleve-Gullstrand chart of the Schwarzschild-de Sitter hole is regular wherever r > 0 and f < 1. The record's
integrated statement on that wide domain (`BHS1H.A9.stationary_on_wide_domain`) quantifies over a class that holds
only the zero variation (NVA1). Here the statement is made on the smooth class `FEQ1.MVar`, through
`FEQ1.total_variation` / `FEQ1.field_equations`.
-/

noncomputable section
namespace BHW1
open BHS1.A5 BHS1.A6 HIL1 FEQ1
open scoped ContDiff

/-- the wide radial domain: r > 0 and f < 1 (no condition f > 0). -/
def UW (M Lam : ℝ) : Set ℝ := {r | 0 < r ∧ fS M Lam r < 1}

variable {s M Lam : ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

/-! ## Helpers: the wide radial domain and the hole's geometry on it -/

lemma isOpen_UW : IsOpen (UW M Lam) := by
  have hf : fS M Lam = fun t => 1 - wS M Lam t := funext fS_eq
  have hc : ContinuousOn (fS M Lam) (Set.Ioi 0) := fun r hr => by
    rw [hf]
    exact (continuousAt_const.sub (w_hasDeriv (M := M) (Lam := Lam) (ne_of_gt hr)).continuousAt).continuousWithinAt
  have := hc.isOpen_inter_preimage isOpen_Ioi (isOpen_Iio (a := (1:ℝ)))
  convert this using 1
  ext r
  simp only [UW, Set.mem_ofPred_eq, Set.mem_inter_iff, Set.mem_Ioi, Set.mem_preimage, Set.mem_Iio]

lemma UW_pos : ∀ r ∈ UW M Lam, 0 < r := fun _ hr => hr.1
lemma UW_ne {r : ℝ} (hr : r ∈ UW M Lam) : r ≠ 0 := ne_of_gt hr.1
lemma UW_w {r : ℝ} (hr : r ∈ UW M Lam) : 0 < wS M Lam r := by
  have := hr.2; rw [fS_eq] at this; linarith

lemma vW_hasDeriv {r : ℝ} (hr : r ∈ UW M Lam) : HasDerivAt (vS s M Lam) (v1S s M Lam r) r := by
  have hw := w_hasDeriv (M := M) (Lam := Lam) (UW_ne hr)
  have hpos := UW_w hr
  have hsq : Real.sqrt (wS M Lam r) ≠ 0 := (Real.sqrt_pos.mpr hpos).ne'
  have := (hw.sqrt hpos.ne').const_mul s
  unfold vS v1S
  exact this.congr_deriv (by field_simp)

lemma v1W_hasDeriv {r : ℝ} (hr : r ∈ UW M Lam) : HasDerivAt (v1S s M Lam) (v2S s M Lam r) r := by
  have hw := w_hasDeriv (M := M) (Lam := Lam) (UW_ne hr)
  have hw1 := w1_hasDeriv (M := M) (Lam := Lam) (UW_ne hr)
  have hpos := UW_w hr
  have hsq : Real.sqrt (wS M Lam r) ≠ 0 := (Real.sqrt_pos.mpr hpos).ne'
  have hd : HasDerivAt (fun t => s * w1S M Lam t / (2 * Real.sqrt (wS M Lam t)))
      (((0 * w1S M Lam r + s * w2S M Lam r) * (2 * Real.sqrt (wS M Lam r)) -
        s * w1S M Lam r * (0 * Real.sqrt (wS M Lam r) + 2 * (w1S M Lam r / (2 * Real.sqrt (wS M Lam r))))) /
          (2 * Real.sqrt (wS M Lam r)) ^ 2) r :=
    ((hasDerivAt_const r s).mul hw1).div ((hasDerivAt_const r 2).mul (hw.sqrt hpos.ne')) (by positivity)
  unfold v2S
  exact hd.differentiableAt.hasDerivAt

lemma I1W {r : ℝ} (hs : s ^ 2 = 1) (hr : r ∈ UW M Lam) : vS s M Lam r ^ 2 = wS M Lam r := by
  unfold vS; rw [mul_pow, hs, Real.sq_sqrt (UW_w hr).le, one_mul]

lemma I2W {r : ℝ} (hs : s ^ 2 = 1) (hr : r ∈ UW M Lam) : vS s M Lam r * v1S s M Lam r = w1S M Lam r / 2 := by
  have hsq : Real.sqrt (wS M Lam r) ≠ 0 := (Real.sqrt_pos.mpr (UW_w hr)).ne'
  unfold vS v1S; field_simp; rw [hs]; ring

lemma I3W {r : ℝ} (hs : s ^ 2 = 1) (hr : r ∈ UW M Lam) :
    v1S s M Lam r ^ 2 + vS s M Lam r * v2S s M Lam r = w2S M Lam r / 2 := by
  have h1 : HasDerivAt (fun t => vS s M Lam t * v1S s M Lam t)
      (v1S s M Lam r * v1S s M Lam r + vS s M Lam r * v2S s M Lam r) r := (vW_hasDeriv hr).mul (v1W_hasDeriv hr)
  have h2 : HasDerivAt (fun t => w1S M Lam t / 2) (w2S M Lam r / 2) r := (w1_hasDeriv (UW_ne hr)).div_const 2
  have hev : (fun t => vS s M Lam t * v1S s M Lam t) =ᶠ[nhds r] (fun t => w1S M Lam t / 2) := by
    filter_upwards [isOpen_UW.mem_nhds hr] with t ht using I2W hs ht
  have := h1.unique (h2.congr_of_eventuallyEq hev)
  rw [← this]; ring

/-- G_bc + Lam g_bc = 0 for the hole on the wide chart (A5's `sds_einstein`, re-derived with f > 0 dropped). -/
theorem sdsW_einstein (hs : s ^ 2 = 1) {x : X} (hx : x ∈ D (UW M Lam)) (b c : Fin 4) :
    Ein (vS s M Lam) Lam b c x = 0 := by
  rw [Ein_cf (v1 := v1S s M Lam) (v2 := v2S s M Lam) isOpen_UW (fun r hr => UW_ne hr) (fun r hr => vW_hasDeriv hr)
    (fun r hr => v1W_hasDeriv hr) Lam hx]
  have hr := UW_ne hx.1
  have h1 := I1W hs hx.1
  have h2 := I2W hs hx.1
  have h3 := I3W hs hx.1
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

/-! ## Helpers for W6: the hole's metric with the clock 2 T -/

lemma pd_two (a : Fin 4) (x : X) : pd a (fun y : X => 2 * y 0) x = if a = 0 then 2 else 0 := pd_tau2 a x

lemma quad_wide2 (x : X) :
    -∑ a, ∑ b, giS 1 1 0 a b x * pd a (fun y : X => 2 * y 0) x * pd b (fun y : X => 2 * y 0) x = 4 := by
  simp [pd_two, giS, gi, gicf]
  norm_num

lemma wide2_background : MBg (D6 (UW 1 0)) (giS 1 1 0) (fun x => 2 * x 0) lam0 := by
  refine ⟨sds_background_on isOpen_UW UW_pos (fun _ hr => UW_w hr), ?_, contDiffOn_const, ?_⟩
  · exact (contDiff_const.mul (contDiff_apply ℝ ℝ (0 : Fin 4))).contDiffOn
  · intro x _
    rw [quad_wide2]; norm_num

lemma Q_wide2 (x : X) : (bj (giS 1 1 0) (fun y => 2 * y 0) lam0 x).Q = 2 := by
  unfold Jet.Q Qf
  have h := quad_wide2 x
  have h' : -∑ a, ∑ b, (bj (giS 1 1 0) (fun y => 2 * y 0) lam0 x).G a b *
      (bj (giS 1 1 0) (fun y => 2 * y 0) lam0 x).T1 a * (bj (giS 1 1 0) (fun y => 2 * y 0) lam0 x).T1 b = 4 := h
  rw [h', show (4:ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]

/-- K times the (0,0) metric density at the hole with the clock 2 T, on the wide chart (M = 1, Lam = 0). -/
lemma KEG_wide2 (mu gam K : ℝ) {W F : ℝ → ℝ} (hK : K ≠ 0) (hW0 : W 0 = 0) (hF0 : F 0 = 0) {x : X}
    (hx : x ∈ D6 (UW 1 0)) :
    K * EG 0 mu gam K W F (giS 1 1 0) (fun y => 2 * y 0) lam0 0 0 x =
      -(x 1 ^ 2 * Real.sin (x 2) * mu ^ 2 * (3 + 2 / x 1)) / 4 := by
  have hr : x 1 ≠ 0 := UW_ne hx.1
  have hE : EinG (giS 1 1 0) 0 0 0 x = 0 := by
    rw [EinG_sds_on isOpen_UW UW_pos hx, sdsW_einstein (s := 1) (by norm_num) (D6_sub hx)]
  have hsq : HIL1.sq (giS 1 1 0) x = x 1 ^ 2 * Real.sin (x 2) := by
    unfold HIL1.sq; rw [mat_giS]; exact Sg_j0 _ x hr hx.2
  have hT : (bj (giS 1 1 0) (fun y => 2 * y 0) lam0 x).T1 0 = 2 := by simp [bj, cj, pd_two]
  have hg : gl (bj (giS 1 1 0) (fun y => 2 * y 0) lam0 x).G 0 0 = 2 / x 1 - 1 := by
    show gl (mat (giS 1 1 0) x) 0 0 = _
    rw [mat_giS, gl_j0 _ x hr hx.2.ne']
    have h1 := I1W (s := 1) (M := 1) (Lam := 0) (by norm_num) hx.1
    simp only [g, gcf, Matrix.cons_val_zero]
    unfold wS at h1
    linear_combination h1
  unfold EG TmF Tm
  rw [hE, hsq, Q_wide2, hT, hg, hW0, hF0]
  field_simp
  ring

lemma KEG_wide2_neg (mu gam K : ℝ) {W F : ℝ → ℝ} (hmu : mu ≠ 0) (hK : K ≠ 0) (hW0 : W 0 = 0) (hF0 : F 0 = 0)
    {x : X} (hx : x ∈ D6 (UW 1 0)) :
    K * EG 0 mu gam K W F (giS 1 1 0) (fun y => 2 * y 0) lam0 0 0 x < 0 := by
  rw [KEG_wide2 mu gam K hK hW0 hF0 hx]
  have hr : 0 < x 1 := hx.1.1
  have h3 : 0 < 3 + 2 / x 1 := by positivity
  have hm : 0 < mu ^ 2 := by positivity
  have : 0 < x 1 ^ 2 * Real.sin (x 2) * mu ^ 2 * (3 + 2 / x 1) := by
    have := hx.2; positivity
  linarith

lemma pt_mem {r : ℝ} (hr : 0 < r) (hf : fS 1 0 r < 1) :
    (fun i : Fin 4 => if i = 1 then r else if i = 2 then Real.pi / 2 else 0) ∈ D6 (UW 1 0) := by
  refine ⟨⟨?_, ?_⟩, ?_⟩
  · simpa using hr
  · simpa using hf
  · simp


/-- W0 the old chart is inside the wide one. -/
theorem old_sub_wide : D6 (US M Lam) ⊆ D6 (UW M Lam) := by
  intro y hy
  exact ⟨⟨hy.1.1, hy.1.2.2⟩, hy.2⟩

/-- W0' every radius with f <= 0 (a horizon, or the interior) is in the wide radial domain. -/
theorem nonpos_in_wide {r : ℝ} (hr : 0 < r) (hf : fS M Lam r ≤ 0) : r ∈ UW M Lam := by
  exact ⟨hr, by linarith⟩

/-- W1 the hole is an admissible P = 0 background on the wide chart. -/
theorem wide_background : MBg (D6 (UW M Lam)) (giS s M Lam) Tc lam0 := by
  refine ⟨sds_background_on isOpen_UW UW_pos (fun _ hr => UW_w hr), ?_, ?_, ?_⟩
  · exact (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffOn
  · exact contDiffOn_const
  · intro x _
    rw [quad_hole]; norm_num

/-- W2 the three field-equation densities vanish at every point of the wide chart. -/
theorem wide_densities_zero (hs : s ^ 2 = 1) (mu gam K : ℝ) {W F : ℝ → ℝ} (dF0 : ℝ) (hW0 : W 0 = 0) (hF0 : F 0 = 0)
    {x : X} (hx : x ∈ D6 (UW M Lam)) :
    (∀ m n, EG Lam mu gam K W F (giS s M Lam) Tc lam0 m n x = 0) ∧ Etau mu K (giS s M Lam) Tc x = 0 ∧
      ∀ c, EP gam dF0 (giS s M Lam) Tc lam0 c x = 0 := by
  refine ⟨fun m n => ?_, ?_, fun c => ?_⟩
  · have hE : EinG (giS s M Lam) Lam m n x = 0 := by
      rw [EinG_sds_on isOpen_UW UW_pos hx, sdsW_einstein hs (D6_sub hx)]
    have hT : TmF mu gam K W F (giS s M Lam) Tc lam0 m n x = 0 := by
      unfold TmF
      rw [bj_hole]
      simp only [Tm, Q_j0, hW0, hF0]
      ring
    unfold EG
    rw [hE, hT]; ring
  · have hcur : ∀ m, clockCur mu K (giS s M Lam) Tc m = fun _ => 0 := by
      intro m; funext y
      unfold clockCur
      rw [Qc_hole]; ring
    unfold Etau
    simp only [hcur, pd_const, Finset.sum_const_zero]
  · have hA : ∀ b, (bj (giS s M Lam) Tc lam0 x).A b = 0 := by
      intro b
      rw [bj_hole]
      exact A_j0 (fun r hr => UW_ne hr) (fun r hr => vW_hasDeriv (s := s) hr) (D6_sub hx) b
    unfold FEQ1.EP
    simp only [hA, lam0, mul_zero, Finset.sum_const_zero, zero_mul, add_zero]

/-- **W3** on the wide chart the total action of (A) is stationary at the hole for every smooth compactly supported
variation of all fields (supports may cross the horizon and lie in the interior). -/
theorem wide_total_stationary (hs : s ^ 2 = 1) (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hWc : Continuous W)
    (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    (hV : MVar (D6 (UW M Lam)) δ Kc) :
    HasDerivAt (dStot Lam mu gam K W F (giS s M Lam) Tc lam0 δ) 0 0 := by
  have hT := total_variation Lam mu gam K hWc hFc hW hW0 hF hF0 (wide_background (s := s)) hV
  have hD : (fun x => DVal Lam mu gam K W F dF0 (giS s M Lam) Tc lam0 δ x) = fun _ => 0 := by
    funext x
    by_cases hx : x ∈ D6 (UW M Lam)
    · obtain ⟨h1, h2, h3⟩ := wide_densities_zero hs mu gam K dF0 hW0 hF0 hx
      unfold DVal
      simp only [h1, h2, h3, zero_mul, Finset.sum_const_zero, add_zero]
    · exact DVal_off Lam mu gam K W F dF0 hV (fun h => hx (hV.hG.hKU h))
  rw [hD, MeasureTheory.integral_zero] at hT
  exact hT

/-- W4 (the class has content at the horizon) M = 1, Lam = 0: the point r = 2, theta = pi/2 is on the horizon
(f = 0), lies in the wide chart and not in the old one, and an admissible variation is non-zero there in every
field. -/
theorem horizon_variation :
    fS 1 0 2 = 0 ∧ (fun i : Fin 4 => if i = 1 then (2 : ℝ) else if i = 2 then Real.pi / 2 else 0) ∈ D6 (UW 1 0) ∧
      (fun i : Fin 4 => if i = 1 then (2 : ℝ) else if i = 2 then Real.pi / 2 else 0) ∉ D6 (US 1 0) ∧
      ∃ (δ : BHS1.A7.Var) (Kc : Set X), MVar (D6 (UW 1 0)) δ Kc ∧
        δ.G 0 0 (fun i : Fin 4 => if i = 1 then (2 : ℝ) else if i = 2 then Real.pi / 2 else 0) ≠ 0 ∧
        δ.T (fun i : Fin 4 => if i = 1 then (2 : ℝ) else if i = 2 then Real.pi / 2 else 0) ≠ 0 := by
  have hf : fS 1 0 2 = 0 := by unfold fS; norm_num
  have hmem := pt_mem (r := 2) (by norm_num) (by rw [hf]; norm_num)
  obtain ⟨δ, Kc, hV, h1, h2, -⟩ := mvar_nontrivial (isOpen_D6 isOpen_UW) hmem
  refine ⟨hf, hmem, ?_, δ, Kc, hV, h1, h2⟩
  intro h
  have h0 : 0 < fS 1 0 2 := h.1.2.1
  rw [hf] at h0
  exact lt_irrefl 0 h0

/-- W5 (and in the interior) M = 1, Lam = 0: the point r = 1, theta = pi/2 has f = -1 < 0, lies in the wide chart,
and an admissible variation is non-zero there. -/
theorem interior_variation :
    fS 1 0 1 = -1 ∧ (fun i : Fin 4 => if i = 1 then (1 : ℝ) else if i = 2 then Real.pi / 2 else 0) ∈ D6 (UW 1 0) ∧
      ∃ (δ : BHS1.A7.Var) (Kc : Set X), MVar (D6 (UW 1 0)) δ Kc ∧
        δ.G 0 0 (fun i : Fin 4 => if i = 1 then (1 : ℝ) else if i = 2 then Real.pi / 2 else 0) ≠ 0 ∧
        δ.T (fun i : Fin 4 => if i = 1 then (1 : ℝ) else if i = 2 then Real.pi / 2 else 0) ≠ 0 := by
  have hf : fS 1 0 1 = -1 := by unfold fS; norm_num
  have hmem := pt_mem (r := 1) (by norm_num) (by rw [hf]; norm_num)
  obtain ⟨δ, Kc, hV, h1, h2, -⟩ := mvar_nontrivial (isOpen_D6 isOpen_UW) hmem
  exact ⟨hf, hmem, δ, Kc, hV, h1, h2⟩

/-- W6 (the statement is not about zero) on the wide chart the value of the total first variation at a
non-solution is not zero: the same chart and class with the clock 2 T in place of T (so Q = 2), Lam = 0, M = 1,
mu != 0, K != 0. -/
theorem wide_value_ne_zero (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hmu : mu ≠ 0) (hK : K ≠ 0)
    (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0)
    (hF0 : F 0 = 0) :
    MBg (D6 (UW 1 0)) (giS 1 1 0) (fun x => 2 * x 0) lam0 ∧ ∃ (δ : BHS1.A7.Var) (Kc : Set X),
      MVar (D6 (UW 1 0)) δ Kc ∧ ∃ d : ℝ, d ≠ 0 ∧
        HasDerivAt (dStot 0 mu gam K W F (giS 1 1 0) (fun x => 2 * x 0) lam0 δ) d 0 := by
  refine ⟨wide2_background, ?_⟩
  have hx0 := pt_mem (r := 1) (by norm_num) (by unfold fS; norm_num)
  obtain ⟨f, hfs, hfc, hfd, hfr, hf1⟩ :=
    exists_contDiff_tsupport_subset (n := ⊤) ((isOpen_D6 isOpen_UW).mem_nhds hx0)
  have hV := mvar_varG (U := D6 (UW 1 0)) hfd hfc hfs 0 0
  have hT := total_variation 0 mu gam K hWc hFc hW hW0 hF hF0 wide2_background hV
  refine ⟨varG f 0 0, tsupport f, hV, _, ?_, hT⟩
  have hDc : Continuous (DVal 0 mu gam K W F dF0 (giS 1 1 0) (fun x => 2 * x 0) lam0 (varG f 0 0)) :=
    DVal_cont 0 mu gam K W F dF0 wide2_background hV
  have hnn : ∀ x, 0 ≤ -(K * DVal 0 mu gam K W F dF0 (giS 1 1 0) (fun x => 2 * x 0) lam0 (varG f 0 0) x) := by
    intro x
    rw [DVal_varG]
    by_cases hx : x ∈ D6 (UW 1 0)
    · have hE := KEG_wide2_neg mu gam K hmu hK hW0 hF0 hx
      have hf0 : 0 ≤ f x := (hfr ⟨x, rfl⟩).1
      have hp := mul_nonpos_of_nonneg_of_nonpos hf0 hE.le
      linarith
    · have : f x = 0 := zero_off (subset_refl (tsupport f)) (fun h => hx (hfs h))
      simp [this]
  have hne : -(K * DVal 0 mu gam K W F dF0 (giS 1 1 0) (fun x => 2 * x 0) lam0 (varG f 0 0)
      (fun i : Fin 4 => if i = 1 then (1 : ℝ) else if i = 2 then Real.pi / 2 else 0)) ≠ 0 := by
    rw [DVal_varG, hf1]
    have hE := KEG_wide2_neg mu gam K hmu hK hW0 hF0 hx0
    intro h
    linarith
  have hcs : HasCompactSupport
      (fun x => -(K * DVal 0 mu gam K W F dF0 (giS 1 1 0) (fun x => 2 * x 0) lam0 (varG f 0 0) x)) :=
    HasCompactSupport.intro hV.hG.hK (fun x hx => by
      rw [DVal_off 0 mu gam K W F dF0 hV hx]; simp)
  have hcont : Continuous
      (fun x => -(K * DVal 0 mu gam K W F dF0 (giS 1 1 0) (fun x => 2 * x 0) lam0 (varG f 0 0) x)) :=
    (continuous_const.mul hDc).neg
  have hpos := hcont.integral_pos_of_hasCompactSupport_nonneg_nonzero (μ := MeasureTheory.volume) hcs hnn hne
  rw [MeasureTheory.integral_neg, MeasureTheory.integral_const_mul] at hpos
  intro h0
  rw [h0] at hpos
  simp at hpos

end BHW1
