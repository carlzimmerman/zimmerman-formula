import BHS1.Stationary
import BHS1.H.Stationary
import HIL1_Vacuity

/-!
# NVA1 part D, file 2: the controls of `BHS1/Stationary.lean` (A7)

Lane NVA1, part D. Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED.

* An explicit point `x0` of the black-hole chart domain `D6 (US 1 0)` (M = 1, Lambda = 0): SC3 for every A7 theorem
  that restricts a point to the chart.
* One witness per A7 theorem that does not mention `VarOK`: the theorem applied to explicit arguments meeting every
  hypothesis at once, with a non-zero, non-constant variation, jet direction or function where one is quantified.
* `VarOK`: the class holds the zero variation (`varOK_zero_mem`) and nothing else (`varOK_degenerate`, which is
  `HIL1.varOK_trivial` restated against `BHS1.A7.VarOK`), so every theorem taking `VarOK` is DEGENERATE. Each such
  theorem is also applied to the zero variation (`d_*`), which shows its hypotheses are met only there.
* `BHS1H.A7.VarOK` (the copy in `BHS1/H/Stationary.lean`, SC1 hit) is trivial by the same argument (`varOKH_trivial`).
-/

noncomputable section
namespace NVA1.D
open BHS1.A5 BHS1.A6 BHS1.A7

/-! ## the chart point and the chart domain -/

/-- the point (t, r, theta, phi) = (0, 4, 1, 0). -/
def x0 : X := ![0, 4, 1, 0]

theorem r4_mem : (4:ℝ) ∈ US 1 0 := by
  refine ⟨by norm_num, ?_, ?_⟩ <;> norm_num [fS]

theorem x0_1 : x0 1 = 4 := rfl
theorem x0_2 : x0 2 = 1 := rfl

theorem x0_mem : x0 ∈ D6 (US 1 0) := by
  refine ⟨?_, ?_⟩
  · rw [x0_1]; exact r4_mem
  · rw [x0_2]; exact Real.sin_pos_of_pos_of_lt_pi one_pos (by linarith [Real.pi_gt_three])

/-- SC3: the black-hole chart domain is not empty (M = 1, Lambda = 0). -/
theorem D6_US_nonempty : (D6 (US 1 0)).Nonempty := ⟨x0, x0_mem⟩

/-! ## explicit objects -/

/-- a jet direction with every slot equal to 1 (not zero). -/
def k1 : Jet := ⟨fun _ _ => 1, fun _ _ _ => 1, fun _ => 1, fun _ _ => 1, fun _ => 1, fun _ _ => 1, 1⟩

/-- the hole's background jet at x0 (s = 1). -/
def j00 : Jet := j0 (vS 1 1 0) x0

/-- a variation with every field equal to 1 (not zero; no support condition is asked where it is used). -/
def δ1 : Var := ⟨fun _ _ _ => 1, fun _ => 1, fun _ _ => 1, fun _ => 1⟩

/-- the zero variation. -/
def zeroVar : Var := ⟨fun _ _ _ => 0, fun _ => 0, fun _ _ => 0, fun _ => 0⟩

theorem hW2 : HasDerivAt (fun x : ℝ => x ^ 2) 0 0 := by simpa using hasDerivAt_pow 2 (0:ℝ)
theorem hF1 : HasDerivAt (fun x : ℝ => x) 1 0 := hasDerivAt_id' 0

theorem j00_det : det4 j00.G < 0 := det_neg x0_mem _
theorem j00_q : 0 < -∑ a, ∑ b, j00.G a b * j00.T1 a * j00.T1 b := by
  have := q_j0 (vS 1 1 0) x0
  simp only [j00]; linarith
theorem j00_Q : j00.Q ≠ 0 := by simp only [j00, Q_j0]; norm_num

theorem lcP : ∀ a, ContinuousAt (fun ε => (jline j00 k1 ε).P a) 0 := fun a => by simp only [jline]; fun_prop
theorem lcdP : ∀ a b, ContinuousAt (fun ε => (jline j00 k1 ε).dP a b) 0 := fun a b => by
  simp only [jline]; fun_prop
theorem lcl : ContinuousAt (fun ε => (jline j00 k1 ε).lam) 0 := by simp only [jline]; fun_prop
theorem ld : det4 (jline j00 k1 0).G ≠ 0 := by rw [jline_zero]; exact j00_det.ne
theorem ldn : det4 (jline j00 k1 0).G < 0 := by rw [jline_zero]; exact j00_det
theorem lQ : (jline j00 k1 0).Q ≠ 0 := by rw [jline_zero]; exact j00_Q

/-- a non-zero function with support in the closed unit ball. -/
def ind1 : X → ℝ := Set.indicator (Metric.closedBall (0:X) 1) (fun _ => 1)
theorem ind1_supp : tsupport ind1 ⊆ Metric.closedBall (0:X) 1 :=
  closure_minimal Set.support_indicator_subset Metric.isClosed_closedBall
theorem ind1_ne : ind1 0 ≠ 0 := by
  simp [ind1]
def xfar : X := fun _ => 2
theorem xfar_not : xfar ∉ Metric.closedBall (0:X) 1 := by
  rw [Metric.mem_closedBall, dist_zero_right]
  have : ‖xfar‖ = 2 := by
    show ‖(fun _ : Fin 4 => (2:ℝ))‖ = 2
    rw [pi_norm_const]; norm_num
  rw [this]; norm_num

theorem coord_diff : Differentiable ℝ (fun y : X => y 0) := by fun_prop

/-! ## A7 theorems that do not mention `VarOK`: witnesses -/

theorem w_cfs : ContinuousAt (fun ε : ℝ => ∑ _i : Fin 4, ε) 0 :=
  cfs (f := fun _ y => y) (fun _ _ => continuousAt_id)
theorem w_cont_det : True := by have := cont_det (jline j00 k1) 0 (line_cont j00 k1).1; trivial
theorem w_cont_gl : True := by have := cont_gl (jline j00 k1) 0 (line_cont j00 k1).1 ld; trivial
theorem w_cont_dgl : True := by have := cont_dgl (jline j00 k1) 0 (line_cont j00 k1).1 (line_cont j00 k1).2.1 ld; trivial
theorem w_cont_Gm : True := by have := cont_Gm (jline j00 k1) 0 (line_cont j00 k1).1 (line_cont j00 k1).2.1 ld; trivial
theorem w_cont_Q : True := by have := cont_Q (jline j00 k1) 0 (line_cont j00 k1).1 (line_cont j00 k1).2.2.1; trivial
theorem w_cont_nl : True := by have := cont_nl (jline j00 k1) 0 (line_cont j00 k1).1 (line_cont j00 k1).2.2.1 lQ; trivial
theorem w_cont_nu : True := by have := cont_nu (jline j00 k1) 0 (line_cont j00 k1).1 (line_cont j00 k1).2.2.1 lQ; trivial
theorem w_cont_dQ : True := by have := cont_dQ (jline j00 k1) 0 (line_cont j00 k1).1 (line_cont j00 k1).2.1 (line_cont j00 k1).2.2.1 (line_cont j00 k1).2.2.2 lQ; trivial
theorem w_cont_dnl : True := by have := cont_dnl (jline j00 k1) 0 (line_cont j00 k1).1 (line_cont j00 k1).2.1 (line_cont j00 k1).2.2.1 (line_cont j00 k1).2.2.2 lQ; trivial
theorem w_cont_A : True := by have := cont_A (jline j00 k1) 0 (line_cont j00 k1).1 (line_cont j00 k1).2.1 (line_cont j00 k1).2.2.1 (line_cont j00 k1).2.2.2 ld lQ; trivial
theorem w_cont_Ldens : True := by
  have := cont_Ldens (jline j00 k1) 0 (line_cont j00 k1).1 (line_cont j00 k1).2.1 (line_cont j00 k1).2.2.1 (line_cont j00 k1).2.2.2 ld lQ 1 1 1 (W := fun x => x ^ 2)
    (F := fun x => x) (continuous_pow 2) continuous_id lcP lcdP lcl ldn
  trivial
theorem w_jline_zero : jline j00 k1 0 = j00 := jline_zero j00 k1
theorem w_hasDerivAt_mul_cont : HasDerivAt (fun ε : ℝ => ε * ε) 0 0 :=
  hasDerivAt_mul_cont (g := fun x => x) continuousAt_id
theorem w_W_line : True := by have := W_line hW2 1 (c := fun x => x) continuousAt_id; trivial
theorem w_quad_line : True := by have := quad_line j00.G k1.G j00.T1 k1.T1; trivial
theorem w_line_cont : True := by have := line_cont j00 k1; trivial
theorem w_first_var_line :
    HasDerivAt (fun ε => Ldens 1 1 1 (fun x => x ^ 2) (fun x => x) (jline j00 k1 ε))
      (Dline 1 1 1 (fun x => x ^ 2) (fun x => x) 1 j00 k1) 0 :=
  first_var_line j00 k1 1 1 1 _ _ 1 hW2 hF1 rfl rfl j00_det j00_q
theorem w_pd_mul' : True := by
  have := pd_mul' (fun y : X => y 0) (fun y : X => y 0) 0 x0 (dline coord_diff 0 x0 _) (dline coord_diff 0 x0 _)
  trivial
theorem w_pd_sum' : True := by
  have := pd_sum' (fun _ (y : X) => y 0) 0 x0 (fun _ => dline coord_diff 0 x0 _)
  trivial
theorem w_dline : True := by have := dline coord_diff 1 x0 3; trivial
theorem w_dline_sgcf : True := by have := dline_sgcf (s := 1) x0_mem 0 1 2; trivial
theorem w_sg_cong : True := by have := sg_cong (s := 1) (M := 1) (Lam := 0) 0 0 x0 x0_mem; trivial
theorem w_chart_identity : True := by
  have := chart_identity (s := 1) (M := 1) (Lam := 0) 1 1 1 (fun x => x ^ 2) (fun x => x) 1 hW2 hF1 (by norm_num)
    δ1 (fun _ => differentiable_const _) x0_mem
  trivial
theorem w_ev_zero : ind1 =ᶠ[nhds xfar] 0 := ev_zero ind1_supp xfar_not
theorem w_pd_ev_zero : pd 2 ind1 xfar = 0 := pd_ev_zero (ev_zero ind1_supp xfar_not) 2
theorem w_pd_ev_zero' : (fun y => pd 2 ind1 y) =ᶠ[nhds xfar] 0 := pd_ev_zero' (ev_zero ind1_supp xfar_not) 2
theorem w_pd_eq_fderiv : True := by
  have := pd_eq_fderiv (f := fun y : X => y 0) (y := x0) (coord_diff x0) 1
  trivial
theorem w_wS_pos : 0 < wS 1 0 4 := wS_pos r4_mem
theorem w_vS_contDiffAt : ContDiffAt ℝ 1 (vS 1 1 0) 4 := vS_contDiffAt r4_mem
/-- `Jfl_contDiffOn` asks the analytic level of `δ.P`, without a support condition: a constant field meets it. -/
theorem w_Jfl_contDiffOn : True := by
  have := Jfl_contDiffOn (s := 1) (M := 1) (Lam := 0) 1 1 δ1 (fun _ => contDiff_const) 0
  trivial
theorem w_Jfl_supp : True := by
  have := Jfl_supp (s := 1) (M := 1) (Lam := 0) 1 1 (δ := δ1) isClosed_univ (fun _ => Set.subset_univ _) 0
  trivial
theorem w_pd_contAt_of_contDiffOn : True := by
  have := pd_contAt_of_contDiffOn (f := fun y : X => y 0) isOpen_univ (contDiff_apply ℝ ℝ 0).contDiffOn 0
    (Set.mem_univ x0)
  trivial
/-- `pd_smooth`, `pd_cont` ask the analytic level, without a support condition: a coordinate function meets it. -/
theorem w_pd_smooth : True := by
  have := pd_smooth (f := fun y : X => y 0) (contDiff_apply ℝ ℝ 0) 1
  trivial
theorem w_pd_cont : True := by
  have := pd_cont (f := fun y : X => y 0) (contDiff_apply ℝ ℝ 0) 1
  trivial
theorem w_gi_contDiffOn : True := by have := gi_contDiffOn (s := 1) (M := 1) (Lam := 0) 0 0; trivial
theorem w_abs_add_five : |(1:ℝ) + 2 + 3 + 4 + 5| ≤ |1| + |2| + |3| + |4| + |5| := abs_add_five 1 2 3 4 5
theorem w_Ldens_line : True := by
  have := Ldens_line 1 1 1 (fun x => x ^ 2) (fun x => x) j00 k1 rfl rfl 1
  trivial
theorem w_q_line : True := by have := q_line j00 k1 1; trivial
theorem w_sqrt_sub_one_le : |Real.sqrt 2 - 1| ≤ |2 - 1| := sqrt_sub_one_le (by norm_num)
theorem w_small_W : True := by have := small_W hW2 (by norm_num); trivial
theorem w_small_F : True := by have := small_F hF1 (by norm_num); trivial
theorem w_Phi_zero : True := by
  have := Phi_zero (s := 1) (M := 1) (Lam := 0) (δ := δ1) 1 1 1 (W := fun x => x ^ 2) (F := fun x => x)
    (by norm_num) (by norm_num) x0
  trivial

/-! ## `VarOK`: the class is the zero variation -/

/-- the zero variation is admissible, with the empty compact set. -/
theorem varOK_zero_mem (M Lam : ℝ) : VarOK M Lam zeroVar ∅ where
  cG := fun _ _ => contDiff_const
  cT := contDiff_const
  cP := fun _ => contDiff_const
  cl := contDiff_const
  hK := isCompact_empty
  hKD := Set.empty_subset _
  sG := fun _ _ => by simp [zeroVar]
  sT := by simp [zeroVar]
  sP := fun _ => by simp [zeroVar]
  sl := by simp [zeroVar]

/-- **DEGENERATE**: every admissible variation of A7 is zero (HIL1 `varOK_trivial`, checked to apply to
`BHS1.A7.VarOK`). -/
theorem varOK_degenerate {M Lam : ℝ} {δ : Var} {K : Set X} (h : BHS1.A7.VarOK M Lam δ K) :
    (∀ a b x, δ.G a b x = 0) ∧ (∀ x, δ.T x = 0) ∧ (∀ c x, δ.P c x = 0) ∧ ∀ x, δ.lam x = 0 :=
  HIL1.varOK_trivial h

/-- so `VarOK` holds exactly the zero variation's fields: any two admissible variations have equal fields. -/
theorem varOK_unique {M Lam : ℝ} {δ δ' : Var} {K K' : Set X} (h : VarOK M Lam δ K) (h' : VarOK M Lam δ' K') :
    δ = δ' := by
  obtain ⟨g, t, p, l⟩ := varOK_degenerate h
  obtain ⟨g', t', p', l'⟩ := varOK_degenerate h'
  cases δ; cases δ'
  simp only [Var.mk.injEq]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> funext <;> simp_all

/-- the cited premise `HilbertIntegrated` holds for the zero functional (HIL1). -/
theorem hilbertIntegrated_zero' : HilbertIntegrated 1 1 0 1 (fun _ => 0) := HIL1.hilbertIntegrated_zero 1 1 0 1

theorem zero_off {x : X} : x ∉ (∅ : Set X) := fun h => h

/-! the `VarOK` theorems applied at the zero variation (their only admissible element) -/

theorem d_Jfl_ev_zero : True := by
  have := Jfl_ev_zero (s := 1) (gam := 1) (dF0 := 1) (varOK_zero_mem 1 0) 0 (zero_off (x := x0)); trivial
theorem d_Jfl_diff : True := by
  have := Jfl_diff (s := 1) (gam := 1) (dF0 := 1) (varOK_zero_mem 1 0) 0 x0_mem; trivial
theorem d_pdJ_supp : True := by have := pdJ_supp (s := 1) (gam := 1) (dF0 := 1) (varOK_zero_mem 1 0) 0; trivial
theorem d_pdJ_cont : True := by have := pdJ_cont (s := 1) (gam := 1) (dF0 := 1) (varOK_zero_mem 1 0) 0; trivial
theorem d_J_cont : True := by have := J_cont (s := 1) (gam := 1) (dF0 := 1) (varOK_zero_mem 1 0) 0; trivial
theorem d_J_line : True := by have := J_line (s := 1) (gam := 1) (dF0 := 1) (varOK_zero_mem 1 0) 0 x0; trivial
theorem d_div_integral_zero : True := by
  have := div_integral_zero (s := 1) (gam := 1) (dF0 := 1) (varOK_zero_mem 1 0) 0; trivial
theorem d_Dfv_off : True := by
  have := Dfv_off (s := 1) 1 1 1 (fun x => x ^ 2) (fun x => x) (varOK_zero_mem 1 0) (zero_off (x := x0)); trivial
theorem d_matter_first_variation_zero : True := by
  have := matter_first_variation_zero (s := 1) (gam := 1) (dF0 := 1) (by norm_num) 1 1 (fun x => x ^ 2)
    (fun x => x) hW2 (by norm_num) hF1 (by norm_num) (varOK_zero_mem 1 0)
  trivial
theorem d_stealth_stationary : True := by
  have := stealth_stationary (s := 1) (gam := 1) (dF0 := 1) (by norm_num) 1 1 (fun x => x ^ 2) (fun x => x)
    hW2 (by norm_num) hF1 (by norm_num) (fun _ => 0) hilbertIntegrated_zero' (varOK_zero_mem 1 0)
    (fun _ _ _ => rfl)
  trivial
theorem d_Jp_cont : True := by
  have := Jp_cont (s := 1) (varOK_zero_mem 1 0) (p := ((0:ℝ), x0)) x0_mem; trivial
theorem d_window : True := by have := window (s := 1) (varOK_zero_mem 1 0); trivial
theorem Jp_zero : Jp (vS 1 1 0) zeroVar ((0:ℝ), x0) = j00 := jline_zero _ _
theorem d_carriers_cont : True := by
  have := carriers_cont (s := 1) (varOK_zero_mem 1 0) (p := ((0:ℝ), x0)) x0_mem (by rw [Jp_zero]; exact j00_det)
    (by rw [Jp_zero]; exact j00_q)
  trivial
theorem d_lip_bound : True := by
  have := lip_bound (s := 1) (varOK_zero_mem 1 0) 1 1 1 hW2 (by norm_num) hF1 (by norm_num); trivial
theorem d_jline_off : True := by
  have := jline_off (s := 1) (varOK_zero_mem 1 0) (zero_off (x := x0)) 1; trivial
theorem d_Phi_off : True := by
  have := Phi_off (s := 1) 1 1 1 (W := fun x => x ^ 2) (F := fun x => x) (varOK_zero_mem 1 0)
    (zero_off (x := x0)) 1
  trivial
theorem d_Dfv_eq : True := by
  have := Dfv_eq (s := 1) (gam := 1) (dF0 := 1) (by norm_num) 1 1 (fun x => x ^ 2) (fun x => x) hW2 (by norm_num)
    hF1 (by norm_num) (varOK_zero_mem 1 0)
  trivial
theorem d_Dfv_cont : True := by
  have := Dfv_cont (s := 1) (gam := 1) (dF0 := 1) (by norm_num) 1 1 (fun x => x ^ 2) (fun x => x) hW2
    (by norm_num) hF1 (by norm_num) (varOK_zero_mem 1 0)
  trivial
theorem d_Phi_hasDeriv : True := by
  have := Phi_hasDeriv (s := 1) (gam := 1) 1 1 hW2 hF1 (varOK_zero_mem 1 0) x0; trivial
theorem d_Phi_cont : True := by
  have := Phi_cont (s := 1) (gam := 1) (ε := 1) 1 1 (continuous_pow 2) continuous_id (by norm_num) (by norm_num)
    (varOK_zero_mem 1 0) (fun x hx => absurd hx (zero_off (x := x)))
  trivial
theorem d_action_hasDeriv : True := by
  have := action_hasDeriv (s := 1) (gam := 1) (dF0 := 1) (by norm_num) 1 1 (continuous_pow 2) continuous_id hW2
    (by norm_num) hF1 (by norm_num) (varOK_zero_mem 1 0)
  trivial
theorem d_stealth_action_stationary : True := by
  have := stealth_action_stationary (s := 1) (gam := 1) (dF0 := 1) (by norm_num) 1 1 (continuous_pow 2)
    continuous_id hW2 (by norm_num) hF1 (by norm_num) (fun _ => 0) hilbertIntegrated_zero' (varOK_zero_mem 1 0)
    (fun _ _ _ => rfl)
  trivial

/-! ## the copy `BHS1/H/Stationary.lean` (namespace `BHS1H.A7`) -/

theorem varOKH_field_zero {K : Set BHS1H.A5.X} {f : BHS1H.A5.X → ℝ} (hf : ContDiff ℝ ⊤ f) (hs : tsupport f ⊆ K)
    {U : Set ℝ} (hKD : K ⊆ BHS1H.A6.D6 U) (x : BHS1H.A5.X) : f x = 0 := by
  have ha : AnalyticOnNhd ℝ f Set.univ := hf.analyticOnNhd
  have h0 : (0 : BHS1H.A5.X) ∉ K := fun hk => by
    have h2 := (hKD hk).2
    simp at h2
  have hev : f =ᶠ[nhds (0 : BHS1H.A5.X)] 0 := BHS1H.A7.ev_zero hs h0
  exact ha.eqOn_zero_of_preconnected_of_eventuallyEq_zero isPreconnected_univ (Set.mem_univ 0) hev
    (Set.mem_univ x)

/-- **DEGENERATE**: every admissible variation of the copy `BHS1H.A7.VarOK` is zero. -/
theorem varOKH_trivial {M Lam : ℝ} {δ : BHS1H.A7.Var} {K : Set BHS1H.A5.X} (h : BHS1H.A7.VarOK M Lam δ K) :
    (∀ a b x, δ.G a b x = 0) ∧ (∀ x, δ.T x = 0) ∧ (∀ c x, δ.P c x = 0) ∧ ∀ x, δ.lam x = 0 :=
  ⟨fun a b x => varOKH_field_zero (h.cG a b) (h.sG a b) h.hKD x, fun x => varOKH_field_zero h.cT h.sT h.hKD x,
    fun c x => varOKH_field_zero (h.cP c) (h.sP c) h.hKD x, fun x => varOKH_field_zero h.cl h.sl h.hKD x⟩

end NVA1.D
end
