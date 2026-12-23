import OPR2_Statement

/-!
# OPR2_Local: P1 (field equations with W and F continuous only near 0), P2 (the theory's own W), and the unit clock

`unit_clock_stationary`: on ANY vacuum background a clock of unit rate (Q = 1), with P = 0 and lambda = 0, makes the
total action of (A) stationary. Information only; adopts nothing; moves no gate word.
-/

noncomputable section
namespace OPR2
open BHS1.A5 BHS1.A6 HIL1 FEQ1
open scoped ContDiff

variable {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

/-! ## P1: only the values of W and F near 0 matter -/

/-- along a variation the arguments of W and F are small, uniformly in space. -/
lemma args_small (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) (K : ℝ) {r : ℝ} (hr : 0 < r) :
    ∀ᶠ ε in nhds (0:ℝ), ∀ x ∈ Kc,
      |K * Real.sqrt (ε ^ 2 * BHS1.A7.cL (bj Gf tau lam x) (BHS1.A7.kj δ x) ε)| < r ∧
        |ε * BHS1.A7.pL (bj Gf tau lam x) (BHS1.A7.kj δ x) ε| < r := by
  refine hV.hG.hK.eventually_forall_of_forall_eventually fun x hx => ?_
  have hxU := hV.hG.hKU hx
  have h0 := Jq_zero Gf tau lam δ x
  have hc := carriers_cont hbg hV (W := fun _ => 0) (F := fun _ => 0) continuous_const continuous_const
    (mu := 0) (gam := 0) (K := 0) (p := (0, x)) hxU (by rw [h0]; exact hbg.bg.det x hxU)
    (by rw [h0]; exact hbg.timelike x hxU)
  have c1 : ContinuousAt (fun q : ℝ × X =>
      |K * Real.sqrt (q.1 ^ 2 * BHS1.A7.cL (bj Gf tau lam q.2) (BHS1.A7.kj δ q.2) q.1)|) (0, x) :=
    (continuousAt_const.mul ((continuousAt_fst.pow 2).mul hc.2.2.1).sqrt).abs
  have c2 : ContinuousAt (fun q : ℝ × X =>
      |q.1 * BHS1.A7.pL (bj Gf tau lam q.2) (BHS1.A7.kj δ q.2) q.1|) (0, x) :=
    (continuousAt_fst.mul hc.2.2.2.1).abs
  exact (c1.eventually (gt_mem_nhds (by simpa using hr))).and (c2.eventually (gt_mem_nhds (by simpa using hr)))

/-- the matter density along the variation is the same for two pairs (W, F) that agree near 0. -/
lemma dSm_germ (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) (mu gam K : ℝ) {W1 W2 F1 F2 : ℝ → ℝ} {r : ℝ}
    (hr : 0 < r) (hW : ∀ y, |y| < r → W1 y = W2 y) (hF : ∀ y, |y| < r → F1 y = F2 y) :
    dSm mu gam K W1 F1 Gf tau lam δ =ᶠ[nhds 0] dSm mu gam K W2 F2 Gf tau lam δ := by
  have hs := args_small hbg hV K hr
  have h00 := hs.self_of_nhds
  filter_upwards [hs] with ε hε
  unfold dSm
  congr 1
  funext x
  by_cases hx : x ∈ Kc
  · have hxU := hV.hG.hKU hx
    have e1 : vj Gf tau lam δ ε x = Jq Gf tau lam δ (ε, x) := vj_line hbg hV hxU ε
    have e2 : bj Gf tau lam x = Jq Gf tau lam δ (0, x) := (Jq_zero Gf tau lam δ x).symm
    have a1 := hε x hx
    have a2 := h00 x hx
    have key : ∀ e, |K * Real.sqrt (e ^ 2 * BHS1.A7.cL (bj Gf tau lam x) (BHS1.A7.kj δ x) e)| < r →
        |e * BHS1.A7.pL (bj Gf tau lam x) (BHS1.A7.kj δ x) e| < r →
        Ldens mu gam K W1 F1 (Jq Gf tau lam δ (e, x)) = Ldens mu gam K W2 F2 (Jq Gf tau lam δ (e, x)) := by
      intro e h1 h2
      rw [Ldens_Jq_split, Ldens_Jq_split, hW _ h1, hF _ h2]
    rw [e1, key ε a1.1 a1.2]
    conv_lhs => rw [e2, key 0 a2.1 a2.2]
    conv_rhs => rw [e2]
  · rw [vj_off Gf tau lam hV hx ε]; simp

lemma dStot_germ (hbg : MBg U Gf tau lam) (hV : MVar U δ Kc) (Lam mu gam K : ℝ) {W1 W2 F1 F2 : ℝ → ℝ} {r : ℝ}
    (hr : 0 < r) (hW : ∀ y, |y| < r → W1 y = W2 y) (hF : ∀ y, |y| < r → F1 y = F2 y) :
    dStot Lam mu gam K W1 F1 Gf tau lam δ =ᶠ[nhds 0] dStot Lam mu gam K W2 F2 Gf tau lam δ := by
  filter_upwards [dSm_germ hbg hV mu gam K hr hW hF] with ε hε
  unfold dStot; rw [hε]

/-- a function continuous near 0 agrees near 0 with one continuous everywhere. -/
lemma clamp_exists {W : ℝ → ℝ} (h : ∀ᶠ y in nhds 0, ContinuousAt W y) :
    ∃ r > 0, ∃ W' : ℝ → ℝ, Continuous W' ∧ ∀ y, |y| < r → W y = W' y := by
  obtain ⟨e, he, hc⟩ := Metric.eventually_nhds_iff.mp h
  refine ⟨e / 2, by linarith, fun y => W (max (-(e / 2)) (min (e / 2) y)), ?_, ?_⟩
  · refine ContinuousOn.comp_continuous (s := Set.Icc (-(e / 2)) (e / 2)) (g := W) ?_ (by fun_prop) ?_
    · intro y hy
      refine (hc ?_).continuousWithinAt
      rw [Real.dist_eq, sub_zero]
      exact lt_of_le_of_lt (abs_le.mpr ⟨hy.1, hy.2⟩) (by linarith)
    · intro y
      exact ⟨le_max_left _ _, max_le (by linarith) (min_le_left _ _)⟩
  · intro y hy
    have := abs_lt.mp hy
    simp only
    rw [min_eq_right this.2.le, max_eq_right this.1.le]

/-- **P1.** -/
theorem local_field_equations : LocalFieldEquations := by
  intro Lam mu gam K W F dF0 h U Gf tau hbg
  obtain ⟨r1, hr1, W', hW'c, hW'⟩ := clamp_exists h.cW
  obtain ⟨r2, hr2, F', hF'c, hF'⟩ := clamp_exists h.cF
  have hr : 0 < min r1 r2 := lt_min hr1 hr2
  have hWr : ∀ y, |y| < min r1 r2 → W y = W' y := fun y hy => hW' y (lt_of_lt_of_le hy (min_le_left _ _))
  have hFr : ∀ y, |y| < min r1 r2 → F y = F' y := fun y hy => hF' y (lt_of_lt_of_le hy (min_le_right _ _))
  have near : ∀ {r : ℝ}, 0 < r → ∀ᶠ y : ℝ in nhds 0, |y| < r := fun {r} hr => by
    filter_upwards [Metric.ball_mem_nhds (0:ℝ) hr] with y hy
    simpa [Real.dist_eq] using hy
  have hW0 : W' 0 = 0 := by rw [← hW' 0 (by simpa using hr1)]; exact h.W0
  have hF0 : F' 0 = 0 := by rw [← hF' 0 (by simpa using hr2)]; exact h.F0
  have hdW : HasDerivAt W' 0 0 := h.dW.congr_of_eventuallyEq (by
    filter_upwards [near hr1] with y hy using (hW' y hy).symm)
  have hdF : HasDerivAt F' dF0 0 := h.dF.congr_of_eventuallyEq (by
    filter_upwards [near hr2] with y hy using (hF' y hy).symm)
  have hfe := field_equations Lam mu gam K hW'c hF'c hdW hW0 hdF hF0 hbg
  have hst : Stationary Lam mu gam K W F U Gf tau ↔ Stationary Lam mu gam K W' F' U Gf tau := by
    constructor
    · intro hS δ Kc hV
      exact (hS δ Kc hV).congr_of_eventuallyEq (dStot_germ hbg hV Lam mu gam K hr hWr hFr).symm
    · intro hS δ Kc hV
      exact (hS δ Kc hV).congr_of_eventuallyEq (dStot_germ hbg hV Lam mu gam K hr hWr hFr)
  have hEG : ∀ m n x, EG Lam mu gam K W' F' Gf tau lam0 m n x = EG Lam mu gam K W F Gf tau lam0 m n x := by
    intro m n x
    unfold EG TmF Tm
    rw [hW0, hF0, h.W0, h.F0]
  rw [hst]
  refine hfe.trans (forall_congr' fun x => forall_congr' fun hx => ?_)
  refine and_congr_left fun _ => forall_congr' fun m => forall_congr' fun n => ?_
  rw [hEG m n x, hEG n m x, EG_symm Lam mu gam K W F hbg hx n m]
  constructor
  · intro h; linarith
  · intro h; linarith

/-! ## P2: the theory's own W -/

lemma lawW_deriv (a0 K : ℝ) : HasDerivAt (lawW a0 K) 0 0 := by
  have h1 : HasDerivAt (fun p : ℝ => 1 - p / a0) (-(1 / a0)) 0 := by
    simpa using ((hasDerivAt_id (0:ℝ)).div_const a0).const_sub 1
  have h2 := h1.log (by simp)
  have h3 : HasDerivAt (fun p : ℝ => -p / a0) (-1 / a0) 0 := (hasDerivAt_id (0:ℝ)).neg.div_const a0
  have h := (h3.sub h2).const_mul (a0 ^ 2 / K)
  refine h.congr_deriv ?_
  simp only [zero_div, sub_zero, div_one]
  ring

lemma lawW_not_continuous {a0 K : ℝ} (ha : 0 < a0) (hK : K ≠ 0) : ¬ Continuous (lawW a0 K) := by
  intro hc
  have hlog : Real.log = fun u => -(K / a0 ^ 2 * lawW a0 K (a0 * (1 - u))) - (1 - u) := by
    funext u
    unfold lawW
    have e : 1 - a0 * (1 - u) / a0 = u := by field_simp; ring
    have e' : -(a0 * (1 - u)) / a0 = -(1 - u) := by field_simp
    rw [e, e']
    field_simp
    ring
  have hcl : Continuous Real.log := by
    rw [hlog]
    exact ((continuous_const.mul (hc.comp (by fun_prop))).neg).sub (by fun_prop)
  have h1 : Filter.Tendsto Real.log (nhdsWithin 0 (Set.Ioi 0)) (nhds (Real.log 0)) :=
    (hcl.tendsto 0).mono_left nhdsWithin_le_nhds
  exact not_tendsto_nhds_of_tendsto_atBot Real.tendsto_log_nhdsGT_zero _ h1

/-- **P2.** -/
theorem law_qualifies : LawQualifies := by
  intro a0 K ha hK
  refine ⟨⟨by simp [lawW], lawW_deriv a0 K, ?_, by simp [rawF], BHS1.raw_deriv_zero, ?_⟩, lawW_not_continuous ha hK⟩
  · have hopen : ∀ᶠ y : ℝ in nhds 0, 1 - y / a0 ≠ 0 :=
      (by fun_prop : ContinuousAt (fun y : ℝ => 1 - y / a0) 0).eventually_ne (by simp)
    filter_upwards [hopen] with y hy
    unfold lawW
    exact continuousAt_const.mul (((continuousAt_id.neg).div_const a0).sub
      ((by fun_prop : ContinuousAt (fun y : ℝ => 1 - y / a0) y).log hy))
  · refine Filter.Eventually.of_forall fun y => ?_
    unfold rawF
    fun_prop

/-! ## a clock of unit rate on a vacuum background -/

lemma pd_quad (hbg : MBg U Gf tau lam) {x : X} (hx : x ∈ U) (m : Fin 4) :
    pd m (fun y => ∑ a, ∑ b, Gf a b y * pd a tau y * pd b tau y) x =
      ∑ a, ∑ b, ((pd m (Gf a b) x * pd a tau x + Gf a b x * pd m (fun y => pd a tau y) x) * pd b tau x +
        Gf a b x * pd a tau x * pd m (fun y => pd b tau y) x) := by
  refine pd_of_hasDerivAt ?_
  refine HasDerivAt.fun_sum fun a _ => HasDerivAt.fun_sum fun b _ => ?_
  have h := ((line_hasDerivAt (bg_dG hbg hx a b) m).mul (line_hasDerivAt (bg_dptau hbg hx a) m)).mul
    (line_hasDerivAt (bg_dptau hbg hx b) m)
  simp only [Function.update_eq_self, Pi.mul_apply] at h
  exact h

/-- the algebra: metric compatibility and a constant norm give no acceleration. -/
lemma acc_alg (G Γ dG : M4) (T S : Fin 4 → ℝ) (hG : ∀ a b, G a b = G b a)
    (hq : ∑ a, ∑ b, ((dG a b * T a + G a b * S a) * T b + G a b * T a * S b) = 0)
    (hc : ∀ b c, dG b c = -∑ d, (Γ b d * G d c + Γ c d * G b d)) :
    ∑ a, (∑ b, G a b * T b) * (S a - ∑ c, Γ c a * T c) = 0 := by
  simp only [hc] at hq
  simp only [Fin.sum_univ_four] at hq ⊢
  rw [hG 1 0, hG 2 0, hG 3 0, hG 2 1, hG 3 1, hG 3 2] at hq ⊢
  linear_combination hq / 2

variable (hbg : MBg U Gf tau lam) (h1 : ∀ x ∈ U, ∑ a, ∑ b, Gf a b x * pd a tau x * pd b tau x = -1)
include hbg h1

omit hbg in
lemma unit_Q {x : X} (hx : x ∈ U) : (bj Gf tau lam x).Q = 1 := by
  show Real.sqrt (-∑ a, ∑ b, Gf a b x * pd a tau x * pd b tau x) = 1
  rw [h1 x hx]; simp

/-- a clock of unit rate does not accelerate. -/
theorem unit_A {x : X} (hx : x ∈ U) (m : Fin 4) : (bj Gf tau lam x).A m = 0 := by
  have hU := hbg.bg.hU
  have hQ := unit_Q (lam := lam) h1 hx
  have hq : ∀ m, ∑ a, ∑ b, ((pd m (Gf a b) x * pd a tau x + Gf a b x * pd m (fun y => pd a tau y) x) * pd b tau x +
        Gf a b x * pd a tau x * pd m (fun y => pd b tau y) x) = 0 := fun m => by
    rw [← pd_quad hbg hx m, pd_congr hU h1 hx m]; exact pd_const _ m x
  have hdQ : ∀ a, (bj Gf tau lam x).dQ a = 0 := by
    intro a
    have h := hq a
    unfold Jet.dQ
    have e : ∑ c, ∑ d, (bj Gf tau lam x).dG a c d * (bj Gf tau lam x).T1 c * (bj Gf tau lam x).T1 d +
        ∑ c, ∑ d, (bj Gf tau lam x).G c d * ((bj Gf tau lam x).T2 a c * (bj Gf tau lam x).T1 d +
          (bj Gf tau lam x).T1 c * (bj Gf tau lam x).T2 a d) = 0 := by
      rw [← h]
      simp only [← Finset.sum_add_distrib, bj, cj, mat]
      exact Finset.sum_congr rfl fun c _ => Finset.sum_congr rfl fun d _ => by ring
    rw [e]; simp
  have hG : ∀ a b, mat Gf x a b = mat Gf x b a := fun a b => hbg.bg.symm a b x hx
  have hdg : ∀ c a b, pd c (low Gf a b) x = pd c (low Gf b a) x := fun c a b =>
    pd_congr hU (fun y hy => low_symm' hbg.bg hy a b) hx c
  have hcomp : ∀ b c, pd m (Gf b c) x = -∑ d, (GamG Gf b m d x * mat Gf x d c + GamG Gf c m d x * mat Gf x b d) :=
    fun b c => compat (mat Gf x) (fun e a b => pd e (low Gf a b) x) (fun e a b => pd e (Gf a b) x) hG hdg
      (dG_formula hbg.bg hx) m b c
  have key := acc_alg (mat Gf x) (fun c a => GamG Gf c m a x) (fun a b => pd m (Gf a b) x) (fun a => pd a tau x)
    (fun a => pd m (fun y => pd a tau y) x) hG (hq m) hcomp
  unfold Jet.A
  rw [← key]
  refine Finset.sum_congr rfl fun a _ => ?_
  have e1 : (bj Gf tau lam x).nu a = -∑ b, mat Gf x a b * pd b tau x := by
    unfold Jet.nu Jet.nl
    rw [hQ, ← Finset.sum_neg_distrib]
    exact Finset.sum_congr rfl fun b _ => by simp [bj, cj]
  have e2 : (bj Gf tau lam x).dnl a m = -pd m (fun y => pd a tau y) x := by
    unfold Jet.dnl
    rw [hQ, hdQ]
    have := pd_pd_comm hU hbg.tau_smooth hx a m
    simp [bj, cj, this]
  have e3 : ∀ c, (bj Gf tau lam x).Gm c a m * (bj Gf tau lam x).nl c = -(GamG Gf c m a x * pd c tau x) := by
    intro c
    rw [Gm_bj hbg hx, GamG_symm_on hU (fun y hy a b => hbg.bg.symm a b y hy) hx c a m]
    unfold Jet.nl
    rw [hQ]; simp [bj, cj]
  rw [e1, e2, Finset.sum_congr rfl fun c _ => e3 c, Finset.sum_neg_distrib]
  ring

omit hbg in
lemma unit_Qc {x : X} (hx : x ∈ U) : FEQ1.Qc Gf tau x = 1 := unit_Q (lam := lam0) h1 hx

omit hbg in
lemma unit_Tm (mu gam K : ℝ) {W F : ℝ → ℝ} (hW0 : W 0 = 0) (hF0 : F 0 = 0) {x : X} (hx : x ∈ U) (m n : Fin 4) :
    TmF mu gam K W F Gf tau lam m n x = 0 := by
  unfold TmF Tm
  rw [unit_Q h1 hx, hW0, hF0]; ring

omit hbg in
lemma unit_clockCur (mu K : ℝ) {x : X} (hx : x ∈ U) (m : Fin 4) : clockCur mu K Gf tau m x = 0 := by
  unfold clockCur
  rw [unit_Qc h1 hx]; ring

lemma unit_Etau (mu K : ℝ) {x : X} (hx : x ∈ U) : Etau mu K Gf tau x = 0 := by
  unfold Etau
  refine Finset.sum_eq_zero fun m _ => ?_
  rw [pd_congr hbg.bg.hU (fun y hy => unit_clockCur h1 mu K hy m) hx m]
  exact pd_const 0 m x

omit hbg h1 in
/-- with a clock of unit rate the action is stationary exactly when the metric is vacuum (K ≠ 0 only for "only if"). -/
theorem unit_clock_iff {Lam mu gam K : ℝ} (hK : K ≠ 0) {W F : ℝ → ℝ} {dF0 : ℝ} (hWF : WF W F dF0)
    (hbg : MBg U Gf tau lam0) (h1 : ∀ x ∈ U, ∑ a, ∑ b, Gf a b x * pd a tau x * pd b tau x = -1) :
    Stationary Lam mu gam K W F U Gf tau ↔ ∀ x ∈ U, ∀ m n, EinG Gf Lam m n x = 0 := by
  rw [local_field_equations Lam mu gam K W F dF0 hWF U Gf tau hbg]
  refine forall_congr' fun x => forall_congr' fun hx => ?_
  have hS : sq Gf x ≠ 0 := (Sg_pos (hbg.bg.det x hx)).ne'
  constructor
  · rintro ⟨h, -⟩ m n
    have := h m n
    unfold EG at this
    rw [unit_Tm h1 mu gam K hWF.W0 hWF.F0 hx, add_zero] at this
    rcases mul_eq_zero.mp this with h | h
    · exact absurd h hS
    · rcases div_eq_zero_iff.mp h with h | h
      · exact h
      · exact absurd h (by positivity)
  · intro h
    refine ⟨fun m n => ?_, unit_Etau hbg h1 mu K hx, fun c => ?_⟩
    · unfold EG
      rw [unit_Tm h1 mu gam K hWF.W0 hWF.F0 hx, h m n]; ring
    · unfold FEQ1.EP
      simp only [unit_A hbg h1 hx, lam0, mul_zero, Finset.sum_const_zero, zero_mul, add_zero]

omit hbg h1 in
/-- the "if" half for every K. -/
theorem unit_clock_stationary {Lam mu gam K : ℝ} {W F : ℝ → ℝ} {dF0 : ℝ} (hWF : WF W F dF0)
    (hbg : MBg U Gf tau lam0) (h1 : ∀ x ∈ U, ∑ a, ∑ b, Gf a b x * pd a tau x * pd b tau x = -1)
    (hE : ∀ x ∈ U, ∀ m n, EinG Gf Lam m n x = 0) : Stationary Lam mu gam K W F U Gf tau := by
  rw [local_field_equations Lam mu gam K W F dF0 hWF U Gf tau hbg]
  intro x hx
  refine ⟨fun m n => ?_, unit_Etau hbg h1 mu K hx, fun c => ?_⟩
  · unfold EG
    rw [unit_Tm h1 mu gam K hWF.W0 hWF.F0 hx, hE x hx m n]; ring
  · unfold FEQ1.EP
    simp only [unit_A hbg h1 hx, lam0, mul_zero, Finset.sum_const_zero, zero_mul, add_zero]

end OPR2
end
