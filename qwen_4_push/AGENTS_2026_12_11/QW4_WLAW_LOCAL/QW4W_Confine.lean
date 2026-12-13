import QW4W_Trunc
import FEQ1_FRW
import HIL1_SdS
import BHW1

/-!
# QW4W_Confine: the confinement of the P-norm and the germ transfer from W to Wbar

Lane QW4W_WLAW_LOCAL (Claude B4). Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate
word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

Every one of the record's four stationarity theorems differentiates, at `eps = 0`, an action difference whose only
dependence on `W` is through `W (K * Pn)` inside `BHS1.A6.Ldens`, where `Pn = sqrt (G^ab P_a P_b)` (record: A6's
`Ldens`, A7's `Jp`/`jline`, FEQ1's `vj`). Two facts replace the record's global `Continuous W`:

* **Confinement.** Along a variation supported in a compact `Kc`, the P-norm is `O (|eps|)` uniformly over the
  support: `(jline j k eps).Pn = sqrt (eps^2 * cL j k eps)` (A7's own identity, re-proved here as
  `Pn_jline_eq`), and `cL` is bounded on the compact slab `Icc (-e) e × Kc`. So there is a window on which
  `|K * Pn| <= r`; the record's `lip_bound` uses exactly this estimate (`FEQ1_MainAux.lean:299-314`), here it is
  isolated as a statement about the argument of `W`.
* **Germ transfer.** `Wbar W r` agrees with `W` on `Set.Icc (-r) r`, so on that window the densities — hence the
  action-difference functionals — agree pointwise, and `HasDerivAt` transfers.

Nothing here uses `Continuous W` anywhere: continuity of the carriers is continuity of the metric, the clock and the
variation fields, all of which the record's classes provide.
-/

noncomputable section
namespace QW4W
open BHS1.A5 BHS1.A6 BHS1.A7 HIL1 FEQ1
open scoped ContDiff

/-! ## 1. The P-norm along a jet line, and the pointwise Wbar substitution -/

/-- A6's own identity (`Stationary.lean`, `Ldens_line` step `e2`): along a jet line through a jet with `P = 0`, the
P-norm is `sqrt (eps^2 * cL)`. In particular it is `O (|eps|)`. -/
lemma Pn_jline_eq (j k : Jet) (hP : j.P = 0) (ε : ℝ) :
    (jline j k ε).Pn = Real.sqrt (ε ^ 2 * cL j k ε) := by
  have hP' : (jline j k ε).P = fun x => ε * k.P x := by funext x; simp [jline, hP]
  simp only [Jet.Pn, cL, hP']
  congr 1
  simp only [Fin.sum_univ_four]
  ring

/-- the P-norm of the background jet of the `P = 0` sector is zero. -/
lemma bj_Pn (Gf : Field) (tau lam : X → ℝ) (x : X) : (bj Gf tau lam x).Pn = 0 := by
  simp [bj, cj, Jet.Pn]

/-- **Pointwise Wbar substitution**: if the argument of `W` lies in `Set.Icc (-r) r`, the matter density is the same
whether `W` or its truncation `Wbar W r` is used. -/
lemma Ldens_Wbar {mu gam K : ℝ} {W F : ℝ → ℝ} {r : ℝ} (hr : 0 < r) {j : Jet}
    (h : |K * j.Pn| ≤ r) :
    Ldens mu gam K W F j = Ldens mu gam K (Wbar W r) F j := by
  have hmem : K * j.Pn ∈ Set.Icc (-r) r := Set.mem_Icc.mpr (abs_le.mp h)
  unfold Ldens Wbar
  rw [clamp_eq_self hmem]

/-! ## 2. Continuity of the carrier `cL` (no continuity of `W` enters) -/

/-- the carrier `cL` along the `Jq` jet family is continuous at every slab point: it is a finite sum of products of
metric entries (continuous on the chart) and variation entries. -/
lemma cL_cont_Jq {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : Var} {Kc : Set X}
    (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) {p : ℝ × X} (hp : p.2 ∈ U) :
    ContinuousAt (fun q : ℝ × X => cL (bj Gf tau lam q.2) (kj δ q.2) q.1) p := by
  obtain ⟨cG, -, -, -, -, -, -⟩ := Jq_cont hbg hV (p := p) hp
  have cP : ∀ a, ContinuousAt (fun q : ℝ × X => δ.P a q.2) p := fun a =>
    ((hV.cP a).continuous.continuousAt).comp continuousAt_snd
  have hfun : (fun q : ℝ × X => cL (bj Gf tau lam q.2) (kj δ q.2) q.1) =
      fun q => ∑ x, ∑ y, (Jq Gf tau lam δ q).G x y * δ.P x q.2 * δ.P y q.2 := by
    funext q
    rfl
  rw [hfun]
  exact cfs fun x _ => cfs fun y _ => ((cG x y).mul (cP x)).mul (cP y)

/-- the same carrier along the `BHS1.A7.Jp` family of the hole chart (A7's `Jp_cont`, smooth class). -/
lemma cL_cont_Jp {s M Lam : ℝ} {δ : Var} {Kc : Set X} (hok : HIL1.A7s.VarOKs M Lam δ Kc)
    {p : ℝ × X} (hp : p.2 ∈ D6 (US M Lam)) :
    ContinuousAt (fun q : ℝ × X => cL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p := by
  obtain ⟨cG, -, -, -, -, -, -⟩ := HIL1.A7s.Jp_cont (s := s) (M := M) (Lam := Lam) hok (p := p) hp
  have cP : ∀ a, ContinuousAt (fun q : ℝ × X => δ.P a q.2) p := fun a =>
    ((hok.cP a).continuous.continuousAt).comp continuousAt_snd
  have hfun : (fun q : ℝ × X => cL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) =
      fun q => ∑ x, ∑ y, (Jp (vS s M Lam) δ q).G x y * δ.P x q.2 * δ.P y q.2 := by
    funext q
    rfl
  rw [hfun]
  exact cfs fun x _ => cfs fun y _ => ((cG x y).mul (cP x)).mul (cP y)

/-! ## 3. Confinement: a window on which the argument of `W` stays inside `Set.Icc (-r) r` -/

/-- `sqrt (eps^2 c) <= |eps| sqrt B` when `c <= B`, `0 <= B`. -/
lemma sqrt_sq_mul_le {ε c B : ℝ} (hc : c ≤ B) (hB : 0 ≤ B) :
    Real.sqrt (ε ^ 2 * c) ≤ |ε| * Real.sqrt B := by
  calc Real.sqrt (ε ^ 2 * c) ≤ Real.sqrt (ε ^ 2 * B) :=
        Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left hc (sq_nonneg ε))
    _ = |ε| * Real.sqrt B := by rw [Real.sqrt_mul (sq_nonneg ε), Real.sqrt_sq_eq_abs]

/-- **Confinement, `Jq` family.** For every variation of the smooth class supported in a compact `Kc` inside `U`,
there is a window `|eps| < e` on which `|K * Pn| <= r` at every point of the whole space. -/
lemma confine_Jq {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : Var} {Kc : Set X}
    (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) {K r : ℝ} (hr : 0 < r) :
    ∃ e : ℝ, 0 < e ∧ ∀ ε : ℝ, |ε| < e → ∀ x : X,
      |K * (Jq Gf tau lam δ (ε, x)).Pn| ≤ r := by
  have hS : IsCompact (Set.Icc (-1 : ℝ) 1 ×ˢ Kc) := isCompact_Icc.prod hV.hG.hK
  obtain ⟨Bc, hBc⟩ := hS.exists_bound_of_continuousOn
    (fun p hp => (cL_cont_Jq hbg hV (U := U) (hV.hG.hKU hp.2)).continuousWithinAt)
  set B := |Bc| with hB
  have hB0 : 0 ≤ B := abs_nonneg Bc
  have hBle : Bc ≤ B := le_abs_self Bc
  refine ⟨min 1 (r / (|K| * Real.sqrt B + 1)), lt_min one_pos (div_pos hr (by positivity)), ?_⟩
  intro ε hε x
  have hε1 : |ε| ≤ 1 := by
    have h1 : |ε| < min 1 (r / (|K| * Real.sqrt B + 1)) := hε
    have h2 : min 1 (r / (|K| * Real.sqrt B + 1)) ≤ 1 := min_le_left _ _
    linarith
  have hεe : |ε| < r / (|K| * Real.sqrt B + 1) := lt_of_lt_of_le hε (min_le_right _ _)
  have hPn : (Jq Gf tau lam δ (ε, x)).Pn = Real.sqrt (ε ^ 2 * cL (bj Gf tau lam x) (kj δ x) ε) :=
    Pn_jline_eq (bj Gf tau lam x) (kj δ x) (bj_P Gf tau lam x) ε
  by_cases hx : x ∈ Kc
  · have hmemS : ((ε, x) : ℝ × X) ∈ Set.Icc (-1 : ℝ) 1 ×ˢ Kc :=
      ⟨Set.mem_Icc.mpr ⟨by linarith [neg_abs_le ε], by linarith [le_abs_self ε]⟩, hx⟩
    have hcle : cL (bj Gf tau lam x) (kj δ x) ε ≤ B := by
      have h1 : ‖cL (bj Gf tau lam x) (kj δ x) ε‖ ≤ Bc := hBc (ε, x) hmemS
      rw [Real.norm_eq_abs] at h1
      exact (le_abs_self _).trans (h1.trans hBle)
    rw [hPn, abs_mul, abs_of_nonneg (Real.sqrt_nonneg _)]
    have h1 : Real.sqrt (ε ^ 2 * cL (bj Gf tau lam x) (kj δ x) ε) ≤ |ε| * Real.sqrt B :=
      sqrt_sq_mul_le hcle hB0
    have h2 : |K| * (|ε| * Real.sqrt B) ≤ r := by
      have hpos : 0 < |K| * Real.sqrt B + 1 := by positivity
      have h3 : |ε| * (|K| * Real.sqrt B + 1) < r := by
        rw [lt_div_iff₀ hpos] at hεe
        linarith
      nlinarith [abs_nonneg K, Real.sqrt_nonneg B, abs_nonneg ε]
    calc |K| * Real.sqrt (ε ^ 2 * cL (bj Gf tau lam x) (kj δ x) ε)
        ≤ |K| * (|ε| * Real.sqrt B) := mul_le_mul_of_nonneg_left h1 (abs_nonneg K)
      _ ≤ r := h2
  · have hPx : ∀ c : Fin 4, δ.P c x = 0 := fun c => (ev_zero (hV.sP c) hx).self_of_nhds
    have hzero : cL (bj Gf tau lam x) (kj δ x) ε = 0 := by
      simp only [cL, jline, kj]
      simp [hPx]
    rw [hPn, hzero]
    simp only [mul_zero, Real.sqrt_zero, abs_zero]
    exact hr.le

/-- **Confinement, `Phi`/`Jp` family** (the hole chart and its variation class `HIL1.A7s.VarOKs`). -/
lemma confine_Jp {s M Lam : ℝ} {δ : Var} {Kc : Set X} (hok : HIL1.A7s.VarOKs M Lam δ Kc)
    {K r : ℝ} (hr : 0 < r) :
    ∃ e : ℝ, 0 < e ∧ ∀ ε : ℝ, |ε| < e → ∀ x : X,
      |K * (Jp (vS s M Lam) δ (ε, x)).Pn| ≤ r := by
  have hS : IsCompact (Set.Icc (-1 : ℝ) 1 ×ˢ Kc) := isCompact_Icc.prod hok.hK
  obtain ⟨Bc, hBc⟩ := hS.exists_bound_of_continuousOn
    (fun p hp => (cL_cont_Jp (s := s) hok (p := p) (hok.hKD hp.2)).continuousWithinAt)
  set B := |Bc| with hB
  have hB0 : 0 ≤ B := abs_nonneg Bc
  have hBle : Bc ≤ B := le_abs_self Bc
  refine ⟨min 1 (r / (|K| * Real.sqrt B + 1)), lt_min one_pos (div_pos hr (by positivity)), ?_⟩
  intro ε hε x
  have hε1 : |ε| ≤ 1 := by
    have h1 : |ε| < min 1 (r / (|K| * Real.sqrt B + 1)) := hε
    have h2 : min 1 (r / (|K| * Real.sqrt B + 1)) ≤ 1 := min_le_left _ _
    linarith
  have hεe : |ε| < r / (|K| * Real.sqrt B + 1) := lt_of_lt_of_le hε (min_le_right _ _)
  have hPn : (Jp (vS s M Lam) δ (ε, x)).Pn = Real.sqrt (ε ^ 2 * cL (j0 (vS s M Lam) x) (kj δ x) ε) :=
    Pn_jline_eq (j0 (vS s M Lam) x) (kj δ x) rfl ε
  by_cases hx : x ∈ Kc
  · have hmemS : ((ε, x) : ℝ × X) ∈ Set.Icc (-1 : ℝ) 1 ×ˢ Kc :=
      ⟨Set.mem_Icc.mpr ⟨by linarith [neg_abs_le ε], by linarith [le_abs_self ε]⟩, hx⟩
    have hcle : cL (j0 (vS s M Lam) x) (kj δ x) ε ≤ B := by
      have h1 : ‖cL (j0 (vS s M Lam) x) (kj δ x) ε‖ ≤ Bc := hBc (ε, x) hmemS
      rw [Real.norm_eq_abs] at h1
      exact (le_abs_self _).trans (h1.trans hBle)
    rw [hPn, abs_mul, abs_of_nonneg (Real.sqrt_nonneg _)]
    have h1 : Real.sqrt (ε ^ 2 * cL (j0 (vS s M Lam) x) (kj δ x) ε) ≤ |ε| * Real.sqrt B :=
      sqrt_sq_mul_le hcle hB0
    have h2 : |K| * (|ε| * Real.sqrt B) ≤ r := by
      have hpos : 0 < |K| * Real.sqrt B + 1 := by positivity
      have h3 : |ε| * (|K| * Real.sqrt B + 1) < r := by
        rw [lt_div_iff₀ hpos] at hεe
        linarith
      nlinarith [abs_nonneg K, Real.sqrt_nonneg B, abs_nonneg ε]
    calc |K| * Real.sqrt (ε ^ 2 * cL (j0 (vS s M Lam) x) (kj δ x) ε)
        ≤ |K| * (|ε| * Real.sqrt B) := mul_le_mul_of_nonneg_left h1 (abs_nonneg K)
      _ ≤ r := h2
  · have hPx : ∀ c : Fin 4, δ.P c x = 0 := fun c => (ev_zero (hok.sP c) hx).self_of_nhds
    have hzero : cL (j0 (vS s M Lam) x) (kj δ x) ε = 0 := by
      simp only [cL, jline, kj]
      simp [hPx]
    rw [hPn, hzero]
    simp only [mul_zero, Real.sqrt_zero, abs_zero]
    exact hr.le

/-! ## 4. Germ transfer of the two action-difference functionals -/

/-- **Germ transfer, `vj`/`dSm` form.** The matter action difference of the `P = 0` sector computed with `W` and with
`Wbar W r` agree on a neighbourhood of `eps = 0`, for every variation of the smooth class. -/
lemma dSm_eventuallyEq {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : Var} {Kc : Set X}
    (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) (mu gam K : ℝ) {W F : ℝ → ℝ} {r : ℝ} (hr : 0 < r) :
    (fun ε => dSm mu gam K W F Gf tau lam δ ε) =ᶠ[nhds 0]
      (fun ε => dSm mu gam K (Wbar W r) F Gf tau lam δ ε) := by
  obtain ⟨e, he, hconf⟩ := confine_Jq hbg hV (K := K) (r := r) hr
  have hmem : Set.Ioo (-e) e ∈ nhds (0 : ℝ) := isOpen_Ioo.mem_nhds ⟨by linarith, he⟩
  filter_upwards [hmem] with ε hε
  have hε' : |ε| < e := abs_lt.mpr ⟨hε.1, hε.2⟩
  unfold dSm
  refine MeasureTheory.integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
  by_cases hx : x ∈ U
  · have hvj : vj Gf tau lam δ ε x = Jq Gf tau lam δ (ε, x) := by
      rw [vj_line hbg hV hx ε]
      rfl
    have hbj : |K * (bj Gf tau lam x).Pn| ≤ r := by
      rw [bj_Pn]
      simp only [mul_zero, abs_zero]
      exact hr.le
    simp only [hvj, Ldens_Wbar (mu := mu) (gam := gam) (K := K) (W := W) (F := F) hr (hconf ε hε' x),
      Ldens_Wbar (mu := mu) (gam := gam) (K := K) (W := W) (F := F) hr hbj]
  · have hxK : x ∉ Kc := fun h => hx (hV.hG.hKU h)
    simp only [vj_off Gf tau lam hV hxK ε]
    ring

/-- **Germ transfer of the total action difference** (Hilbert part plus matter part). -/
lemma dStot_eventuallyEq {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : Var} {Kc : Set X}
    (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) {Lam mu gam K : ℝ} {W F : ℝ → ℝ} {r : ℝ} (hr : 0 < r) :
    (fun ε => dStot Lam mu gam K W F Gf tau lam δ ε) =ᶠ[nhds 0]
      (fun ε => dStot Lam mu gam K (Wbar W r) F Gf tau lam δ ε) := by
  have h := dSm_eventuallyEq hbg hV mu gam K (W := W) (F := F) hr
  filter_upwards [h] with ε hε
  simp only [dStot, hε]

/-- **Germ transfer, `Phi` form** (the hole chart's `BHS1.A7.Phi`, the functional of
`HIL1.total_action_stationary` and `FEQ1.hole_total_stationary`). -/
lemma Phi_eventuallyEq {s M Lam : ℝ} {δ : Var} {Kc : Set X} {mu gam K : ℝ} {W F : ℝ → ℝ} {r : ℝ}
    (hok : HIL1.A7s.VarOKs M Lam δ Kc) (hr : 0 < r) :
    (fun ε => ∫ x, Phi mu gam K W F (vS s M Lam) δ (ε, x)) =ᶠ[nhds 0]
      (fun ε => ∫ x, Phi mu gam K (Wbar W r) F (vS s M Lam) δ (ε, x)) := by
  obtain ⟨e, he, hconf⟩ := confine_Jp (s := s) (M := M) (Lam := Lam) (K := K) (r := r) hok hr
  have hmem : Set.Ioo (-e) e ∈ nhds (0 : ℝ) := isOpen_Ioo.mem_nhds ⟨by linarith, he⟩
  filter_upwards [hmem] with ε hε
  have hε' : |ε| < e := abs_lt.mpr ⟨hε.1, hε.2⟩
  exact MeasureTheory.integral_congr_ae
    (Filter.Eventually.of_forall fun x => Ldens_Wbar (mu := mu) (gam := gam) (K := K) (W := W) (F := F) hr
      (hconf ε hε' x))

/-- **Germ transfer, `Phi` form with the Hilbert term** (the exact functional of
`HIL1.total_action_stationary` / `FEQ1.hole_total_stationary`). -/
lemma dS_Phi_eventuallyEq {s M Lam : ℝ} (hs : s ^ 2 = 1) {δ : Var} {Kc : Set X} {mu gam K : ℝ}
    {W F : ℝ → ℝ} {r : ℝ} (hok : HIL1.A7s.VarOKs M Lam δ Kc) (hr : 0 < r) :
    (fun ε => dS Lam K (giS s M Lam) δ.G ε + ∫ x, Phi mu gam K W F (vS s M Lam) δ (ε, x)) =ᶠ[nhds 0]
      (fun ε => dS Lam K (giS s M Lam) δ.G ε + ∫ x, Phi mu gam K (Wbar W r) F (vS s M Lam) δ (ε, x)) := by
  have h := Phi_eventuallyEq (s := s) (M := M) (Lam := Lam) (Kc := Kc) (mu := mu) (gam := gam) (K := K)
    (W := W) (F := F) hok hr
  filter_upwards [h] with ε hε
  rw [hε]

end QW4W

-- qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
-- pooled; adopts nothing; changes no gate word.
