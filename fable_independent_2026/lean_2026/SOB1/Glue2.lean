import SOB1.Glue
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension

/-!
# SOB1.Glue2 — A9 L2: the step-3 limit over the shifted box exhaustion

Criteria FROZEN_CRITERIA_A9.md (target L2; module split from `SOB1/Glue.lean`, D-list).

Physical cubes Om k = ball 0 (k+1) (sup norm), boxes Bx k = (0, 2(k+1))^d, shifts cs k = (k+1, ..., k+1):
x in Om k iff x + cs k in (Bx k).Q.
* `box_flux`: on every box, the renormalised problem in flux form,
  int <Df(Grad a + g) - Df(g), Grad z> = int <R, Grad z> for all z in H^1_0, has a solution (direct method).
* `phys_EL`: in the physical frame the box solution satisfies the EL against every compactly supported weak pair
  inside the cube (G4b).
-/

open MeasureTheory Real Set Filter Topology

namespace SOB1.GL

variable {n : ℕ}

open SOB1 (Pt Vec Box Coef)
open ELV1.D3 (pdi IsTestU)

/-! ## Cubes, boxes, shifts -/

/-- the physical cube of index k -/
noncomputable def Om (k : ℕ) : Set (Pt n) := Metric.ball 0 ((k : ℝ) + 1)

/-- the box of index k -/
noncomputable def Bx (k : ℕ) : Box n := ⟨fun _ => 2 * ((k : ℝ) + 1), fun _ => by positivity⟩

/-- the shift of index k -/
noncomputable def cs (k : ℕ) : Pt n := fun _ => (k : ℝ) + 1

theorem mem_Om_iff (k : ℕ) (x : Pt n) : x ∈ Om k ↔ x + cs k ∈ (Bx k).Q := by
  have hk : (0 : ℝ) < (k : ℝ) + 1 := by positivity
  simp only [Om, Metric.mem_ball, dist_zero_right, Box.Q, Bx, cs, Set.mem_pi, Set.mem_univ, Set.mem_Ioo,
    Pi.add_apply, true_implies, pi_norm_lt_iff hk, Real.norm_eq_abs, abs_lt]
  constructor
  · intro h i; constructor <;> linarith [(h i).1, (h i).2]
  · intro h i; constructor <;> linarith [(h i).1, (h i).2]

theorem Om_open (k : ℕ) : IsOpen (Om (n := n) k) := Metric.isOpen_ball

theorem Om_meas (k : ℕ) : MeasurableSet (Om (n := n) k) := (Om_open k).measurableSet

theorem Om_mono {k m : ℕ} (h : k ≤ m) : Om (n := n) k ⊆ Om m :=
  Metric.ball_subset_ball (by exact_mod_cast Nat.add_le_add_right h 1)

theorem preimage_Q (k : ℕ) : (· + cs k) ⁻¹' (Bx k).Q = Om (n := n) k := by
  ext x; exact (mem_Om_iff k x).symm

/-! ## The box problem in flux form -/

/-- `box_flux`: existence for the renormalised box problem in flux form -/
theorem box_flux (B : Box n) (K : Coef) (g Rl : B.Y) :
    ∃ a : Box.V n, ∀ z : Box.V n,
      ∫ x, inner ℝ (K.Df ((B.Grad a) x + g x) - K.Df (g x)) ((B.Grad z) x) ∂B.μ =
        ∫ x, inner ℝ (Rl x) ((B.Grad z) x) ∂B.μ := by
  set r : Box.V n := -(ContinuousLinearMap.adjoint B.Grad) (B.Dfield K g + Rl)
  have hα : 0 < K.c / K.a0 ^ 2 / 4 := by have := K.c_pos; have := K.a0_pos; positivity
  obtain ⟨a, ha⟩ := exists_min B.Grad (B.Phi K g) r (B.Phi_subgrad K g) hα (B.Phi_coercive K g)
  refine ⟨a, fun z => ?_⟩
  have h := EL_of_min B.Grad (B.Phi K g) r ha z (B.Phi_line K g (B.Grad a) (B.Grad z))
  have hr : inner ℝ r z = -(inner ℝ (B.Dfield K g) (B.Grad z) + inner ℝ Rl (B.Grad z)) := by
    simp only [r, inner_neg_left, ContinuousLinearMap.adjoint_inner_left, inner_add_left]
  have e1 : ∫ x, inner ℝ (K.Df ((B.Grad a) x + g x) - K.Df (g x)) ((B.Grad z) x) ∂B.μ =
      inner ℝ (B.Dfield K (B.Grad a + g) - B.Dfield K g) (B.Grad z) := by
    rw [L2.inner_def]; refine integral_congr_ae ?_
    filter_upwards [Lp.coeFn_sub (B.Dfield K (B.Grad a + g)) (B.Dfield K g), B.Dfield_ae K (B.Grad a + g),
      B.Dfield_ae K g, Lp.coeFn_add (B.Grad a) g] with x h1 h2 h3 h4
    rw [h1, Pi.sub_apply, h2, h3, h4, Pi.add_apply]
  have e2 : ∫ x, inner ℝ (Rl x) ((B.Grad z) x) ∂B.μ = inner ℝ Rl (B.Grad z) := by
    rw [L2.inner_def]
  rw [e1, e2, inner_sub_left]
  rw [hr] at h
  linarith

/-! ## The data and the physical-frame box solutions -/

/-- form B data: coefficients, a continuous background g = grad Phi_0, and the residual flux R (L^2 on cubes) -/
structure Data (n : ℕ) where
  K : Coef
  g : Pt n → Vec n
  R : Pt n → Vec n
  g_cont : Continuous g
  R_loc : ∀ k : ℕ, MemLp R 2 (volume.restrict (Om (n := n) k))

namespace Data

variable (D : Data n)

theorem preimage_Om (k : ℕ) : (· + -cs k) ⁻¹' Om k = (Bx (n := n) k).Q := by
  ext y; simp only [Set.mem_preimage]; rw [mem_Om_iff, neg_add_cancel_right]

/-- the shifted background on box k -/
noncomputable def gk (k : ℕ) : (Bx (n := n) k).Y :=
  ((Bx k).memLp_of_continuous (D.g_cont.comp (continuous_id.add continuous_const) :
    Continuous fun y : Pt n => D.g (y + -cs k)) 2).toLp _

theorem memLp_Rk (k : ℕ) : MemLp (fun y => D.R (y + -cs k)) 2 (Bx (n := n) k).μ := by
  have hmp := (measurePreserving_add_right (volume : Measure (Pt n)) (-cs k)).restrict_preimage (Om_meas k)
  rw [preimage_Om] at hmp
  exact (D.R_loc k).comp_measurePreserving hmp

/-- the shifted residual flux on box k -/
noncomputable def Rk (k : ℕ) : (Bx (n := n) k).Y := (D.memLp_Rk k).toLp _

/-- the box solution of index k -/
noncomputable def a (k : ℕ) : Box.V n := Classical.choose (box_flux (Bx k) D.K (D.gk k) (D.Rk k))

theorem a_EL (k : ℕ) (z : Box.V n) :
    ∫ x, inner ℝ (D.K.Df (((Bx k).Grad (D.a k)) x + D.gk k x) - D.K.Df (D.gk k x)) (((Bx k).Grad z) x)
      ∂(Bx k).μ = ∫ x, inner ℝ (D.Rk k x) (((Bx k).Grad z) x) ∂(Bx k).μ :=
  Classical.choose_spec (box_flux (Bx k) D.K (D.gk k) (D.Rk k)) z

/-- the renormalised flux T x p = Df(g x + p) - Df(g x) -/
noncomputable def T (x : Pt n) (p : Vec n) : Vec n := D.K.Df (D.g x + p) - D.K.Df (D.g x)

/-- the physical potential of index k -/
noncomputable def up (k : ℕ) (x : Pt n) : ℝ := ((Bx k).U (D.a k) : Pt n → ℝ) (x + cs k)

/-- the physical gradient of index k (zero outside the cube) -/
noncomputable def Gp (k : ℕ) (x : Pt n) : Vec n :=
  (Om k).indicator (fun x => ((Bx k).Grad (D.a k) : Pt n → Vec n) (x + cs k)) x

theorem IsH1.congr_G {Ω : Set (Pt n)} (hΩ : MeasurableSet Ω) {u : Pt n → ℝ} {G G' : Pt n → Vec n}
    (h : IsH1 Ω u G) (he : ∀ x ∈ Ω, G x = G' x) : IsH1 Ω u G' := by
  refine ⟨h.1, h.2.1.ae_eq ((ae_restrict_iff' hΩ).2 (Eventually.of_forall he)), fun ψ hψ i => ?_⟩
  rw [h.2.2 ψ hψ i]
  congr 1; refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  by_cases hx : x ∈ Ω
  · simp [he x hx]
  · simp [(vanish_off hψ.2.2 hx).1]

/-- F1: the physical pair is a weak pair on its cube -/
theorem isH1_phys (k : ℕ) : IsH1 (Om k) (D.up k) (D.Gp k) := by
  have h := box_isH1 (Bx k) (D.a k) (cs k)
  rw [preimage_Q] at h
  exact IsH1.congr_G (Om_meas k) h fun x hx => by simp [Gp, hx]

/-- F2: the physical EL against compactly supported weak pairs inside the cube -/
theorem phys_EL (k : ℕ) {w : Pt n → ℝ} {H : Pt n → Vec n} (hH : IsH1c (Om k) w H) :
    ∫ x, inner ℝ (D.T x (D.Gp k x)) (H x) = ∫ x, inner ℝ (D.R x) (H x) := by
  obtain ⟨z, -, hz⟩ := isH1c_mem (Bx k) (cs k) hH (fun x hx => (mem_Om_iff k x).1 hx)
  have hEL := D.a_EL k z
  have hg : (D.gk k : Pt n → Vec n) =ᵐ[(Bx k).μ] fun y => D.g (y + -cs k) := MemLp.coeFn_toLp _
  have hR : (D.Rk k : Pt n → Vec n) =ᵐ[(Bx k).μ] fun y => D.R (y + -cs k) := MemLp.coeFn_toLp _
  have hoff : ∀ y ∉ (Bx k).Q, H (y + -cs k) = 0 := fun y hy =>
    (hH.2.2.1 _ (fun h' => hy (by simpa using (mem_Om_iff k _).1 h'))).2
  have l1 : ∫ x, inner ℝ (D.K.Df (((Bx k).Grad (D.a k)) x + D.gk k x) - D.K.Df (D.gk k x)) (((Bx k).Grad z) x)
      ∂(Bx k).μ = ∫ y, inner ℝ (D.K.Df (((Bx k).Grad (D.a k)) y + D.g (y + -cs k)) - D.K.Df (D.g (y + -cs k)))
        (H (y + -cs k)) := by
    rw [← (Bx k).integral_mu_eq (fun y hy => by simp [hoff y hy])]
    refine integral_congr_ae ?_
    filter_upwards [hg, hz] with y h1 h2
    rw [h1, h2]
  have l2 : ∫ x, inner ℝ (D.Rk k x) (((Bx k).Grad z) x) ∂(Bx k).μ =
      ∫ y, inner ℝ (D.R (y + -cs k)) (H (y + -cs k)) := by
    rw [← (Bx k).integral_mu_eq (fun y hy => by simp [hoff y hy])]
    refine integral_congr_ae ?_
    filter_upwards [hR, hz] with y h1 h2
    rw [h1, h2]
  rw [l1, l2] at hEL
  rw [← integral_add_right_eq_self (μ := volume) (fun y => inner ℝ (D.K.Df (((Bx k).Grad (D.a k)) y +
    D.g (y + -cs k)) - D.K.Df (D.g (y + -cs k))) (H (y + -cs k))) (cs k),
    ← integral_add_right_eq_self (μ := volume) (fun y => inner ℝ (D.R (y + -cs k)) (H (y + -cs k))) (cs k)] at hEL
  simp only [add_neg_cancel_right] at hEL
  rw [← hEL]
  refine integral_congr_ae (Eventually.of_forall fun x => ?_)
  by_cases hx : x ∈ Om k
  · simp only [T, Gp, Set.indicator_of_mem hx]; rw [add_comm (D.g x)]
  · simp [(hH.2.2.1 x hx).2]

/-! ## Stage C: the uniform energy bound, in the physical frame -/

/-- kappa of the coefficients -/
noncomputable def κ : ℝ := 2 * D.K.c / D.K.a0 ^ 2

theorem κ_pos : 0 < D.κ := by have := D.K.c_pos; have := D.K.a0_pos; unfold κ; positivity

theorem Df_eq' (w : Vec n) : D.K.Df w = D.κ • SOB1.gB D.K.a0 w := SOB1.Df_eq D.K w

theorem T_eq (x : Pt n) (p : Vec n) :
    D.T x p = D.κ • (SOB1.gB D.K.a0 (D.g x + p) - SOB1.gB D.K.a0 (D.g x)) := by
  simp only [T, Df_eq', smul_sub]

/-- the energy density kappa <gB(g + b) - gB(g), b> = <T b, b> -/
theorem T_inner (x : Pt n) (p : Vec n) :
    inner ℝ (D.T x p) p = D.κ * inner ℝ (SOB1.gB D.K.a0 (D.g x + p) - SOB1.gB D.K.a0 (D.g x)) p := by
  rw [T_eq, real_inner_smul_left]

theorem gB_lip1 (p q : Vec n) : ‖SOB1.gB D.K.a0 p - SOB1.gB D.K.a0 q‖ ≤ ‖p - q‖ := by
  have h := SOB1.formB_coco (E := Vec n) D.K.a0_pos p q
  rw [one_mul] at h
  have h3 := h.trans (real_inner_le_norm _ _)
  rcases eq_or_lt_of_le (norm_nonneg (SOB1.gB D.K.a0 p - SOB1.gB D.K.a0 q)) with h0 | h0
  · rw [← h0]; exact norm_nonneg _
  · nlinarith

theorem gB_cont : Continuous (SOB1.gB (E := Vec n) D.K.a0) :=
  (LipschitzWith.of_dist_le_mul fun p q => by
    rw [dist_eq_norm, dist_eq_norm, NNReal.coe_one, one_mul]; exact D.gB_lip1 p q).continuous

theorem T_lip (x : Pt n) (p q : Vec n) : ‖D.T x p - D.T x q‖ ≤ D.κ * ‖p - q‖ := by
  have h := SOB1.formB_coco (E := Vec n) D.K.a0_pos (D.g x + p) (D.g x + q)
  rw [one_mul, add_sub_add_left_eq_sub] at h
  have h2 : ‖SOB1.gB D.K.a0 (D.g x + p) - SOB1.gB D.K.a0 (D.g x + q)‖ ≤ ‖p - q‖ := by
    have h3 := h.trans (real_inner_le_norm _ _)
    rcases eq_or_lt_of_le (norm_nonneg (SOB1.gB D.K.a0 (D.g x + p) - SOB1.gB D.K.a0 (D.g x + q))) with h0 | h0
    · rw [← h0]; exact norm_nonneg _
    · nlinarith
  rw [T_eq, T_eq, ← smul_sub, sub_sub_sub_cancel_right, norm_smul, Real.norm_eq_abs, abs_of_pos D.κ_pos]
  exact mul_le_mul_of_nonneg_left h2 D.κ_pos.le

theorem T_zero (x : Pt n) : D.T x 0 = 0 := by simp [T]

theorem T_mono (x : Pt n) (p q : Vec n) : 0 ≤ inner ℝ (D.T x p - D.T x q) (p - q) := by
  have h := SOB1.formB_coco (E := Vec n) D.K.a0_pos (D.g x + p) (D.g x + q)
  rw [one_mul, add_sub_add_left_eq_sub] at h
  rw [T_eq, T_eq, ← smul_sub, sub_sub_sub_cancel_right, real_inner_smul_left]
  exact mul_nonneg D.κ_pos.le ((sq_nonneg _).trans h)

theorem T_inner_nonneg (x : Pt n) (p : Vec n) : 0 ≤ inner ℝ (D.T x p) p := by
  simpa [T_zero] using D.T_mono x p 0

/-- the shift of box integrals to the physical frame -/
theorem integral_box (k : ℕ) (F : Pt n → ℝ) :
    ∫ y, F y ∂(Bx k).μ = ∫ x, (Om k).indicator (fun x => F (x + cs k)) x := by
  rw [show (Bx (n := n) k).μ = volume.restrict (Bx k).Q from rfl, ← integral_indicator (Bx k).Q_meas,
    ← integral_add_right_eq_self (μ := volume) ((Bx k).Q.indicator F) (cs k)]
  congr 1; funext x
  by_cases hx : x ∈ Om k
  · rw [Set.indicator_of_mem hx, Set.indicator_of_mem ((mem_Om_iff k x).1 hx)]
  · rw [Set.indicator_of_notMem hx, Set.indicator_of_notMem (fun h => hx ((mem_Om_iff k x).2 h))]

theorem integrable_box (k : ℕ) {F : Pt n → ℝ} (hF : Integrable F (Bx k).μ) :
    Integrable (fun x => (Om k).indicator (fun x => F (x + cs k)) x) := by
  have h1 : Integrable ((Bx k).Q.indicator F) := (integrable_indicator_iff (Bx k).Q_meas).2 hF
  have h2 := h1.comp_add_right (cs k)
  refine h2.congr (Eventually.of_forall fun x => ?_)
  by_cases hx : x ∈ Om k
  · simp only
    rw [Set.indicator_of_mem hx, Set.indicator_of_mem ((mem_Om_iff k x).1 hx)]
  · simp only
    rw [Set.indicator_of_notMem hx, Set.indicator_of_notMem (fun h => hx ((mem_Om_iff k x).2 h))]

theorem Gp_apply (k : ℕ) (x : Pt n) :
    D.Gp k x = (Om k).indicator (fun x => ((Bx k).Grad (D.a k) : Pt n → Vec n) (x + cs k)) x := rfl

theorem energy_phys_eq (k : ℕ) :
    ∫ y, inner ℝ (D.K.Df (((Bx k).Grad (D.a k)) y + D.g (y + -cs k)) - D.K.Df (D.g (y + -cs k)))
      (((Bx k).Grad (D.a k)) y) ∂(Bx k).μ = ∫ x, inner ℝ (D.T x (D.Gp k x)) (D.Gp k x) := by
  rw [integral_box]
  congr 1; funext x
  by_cases hx : x ∈ Om k
  · simp only [Set.indicator_of_mem hx, add_neg_cancel_right, Gp, T]; rw [add_comm (D.g x)]
  · simp [Set.indicator_of_notMem hx, Gp]

/-- C1: the uniform energy bound (B2 on the box, shifted to R^d): int <T G_k, G_k> <= int |R|^2 / w -/
theorem energy_le (hRw : Integrable (fun x => ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x)))
    (hw : ∀ᵐ x, 0 < wt D.κ D.K.a0 (D.g x)) (k : ℕ) :
    ∫ x, inner ℝ (D.T x (D.Gp k x)) (D.Gp k x) ≤ ∫ x, ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x) := by
  set B := Bx (n := n) k
  set b : Pt n → Vec n := (B.Grad (D.a k) : Pt n → Vec n)
  set ga : Pt n → Vec n := fun y => D.g (y + -cs k)
  set Ra : Pt n → Vec n := fun y => D.R (y + -cs k)
  have hg : (D.gk k : Pt n → Vec n) =ᵐ[B.μ] ga := MemLp.coeFn_toLp _
  have hR : (D.Rk k : Pt n → Vec n) =ᵐ[B.μ] Ra := MemLp.coeFn_toLp _
  have hb2 : Integrable (fun y => ‖b y‖ ^ 2) B.μ := (Lp.memLp (B.Grad (D.a k))).integrable_norm_pow two_ne_zero
  have hR2 : Integrable (fun y => ‖Ra y‖ ^ 2) B.μ := (D.memLp_Rk k).integrable_norm_pow two_ne_zero
  have hmeasD : AEStronglyMeasurable (fun y => D.κ * inner ℝ (SOB1.gB D.K.a0 (ga y + b y) - SOB1.gB D.K.a0 (ga y)) (b y))
      B.μ := by
    have hcB := D.gB_cont
    have hga : AEStronglyMeasurable ga B.μ := (D.g_cont.comp (continuous_id.add continuous_const)).aestronglyMeasurable
    have hbm : AEStronglyMeasurable b B.μ := (Lp.aestronglyMeasurable _)
    exact (((hcB.comp_aestronglyMeasurable (hga.add hbm)).sub (hcB.comp_aestronglyMeasurable hga)).inner hbm).const_mul _
  have hD : Integrable (fun y => D.κ * inner ℝ (SOB1.gB D.K.a0 (ga y + b y) - SOB1.gB D.K.a0 (ga y)) (b y)) B.μ := by
    refine (hb2.const_mul D.κ).mono' hmeasD (Eventually.of_forall fun y => ?_)
    have := D.T_lip (y + -cs k) (b y) 0
    rw [T_zero, sub_zero, sub_zero, T_eq] at this
    rw [Real.norm_eq_abs, abs_mul, abs_of_pos D.κ_pos, sq]
    have h3 := abs_real_inner_le_norm (SOB1.gB D.K.a0 (ga y + b y) - SOB1.gB D.K.a0 (ga y)) (b y)
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos D.κ_pos] at this
    have h4 : ‖SOB1.gB D.K.a0 (ga y + b y) - SOB1.gB D.K.a0 (ga y)‖ ≤ ‖b y‖ :=
      le_of_mul_le_mul_left this D.κ_pos
    have h5 := h3.trans (mul_le_mul_of_nonneg_right h4 (norm_nonneg _))
    exact mul_le_mul_of_nonneg_left h5 D.κ_pos.le
  have hRb : Integrable (fun y => inner ℝ (Ra y) (b y)) B.μ := by
    refine ((hR2.add hb2).div_const 2).mono' ((D.memLp_Rk k).1.inner (Lp.aestronglyMeasurable _))
      (Eventually.of_forall fun y => ?_)
    rw [Real.norm_eq_abs]
    have := abs_real_inner_le_norm (Ra y) (b y)
    simp only [Pi.add_apply]
    nlinarith [sq_nonneg (‖Ra y‖ - ‖b y‖)]
  have hmp := measurePreserving_add_right (volume : Measure (Pt n)) (-cs k)
  have hRw' : Integrable (fun y => ‖Ra y‖ ^ 2 / wt D.κ D.K.a0 (ga y)) B.μ :=
    (hRw.comp_add_right (-cs k)).restrict
  have hw' : ∀ᵐ y ∂B.μ, 0 < wt D.κ D.K.a0 (ga y) :=
    ae_restrict_of_ae (hmp.quasiMeasurePreserving.ae hw)
  have hE : ∫ y, D.κ * inner ℝ (SOB1.gB D.K.a0 (ga y + b y) - SOB1.gB D.K.a0 (ga y)) (b y) ∂B.μ =
      ∫ y, inner ℝ (Ra y) (b y) ∂B.μ := by
    have h := D.a_EL k (D.a k)
    have l1 : ∫ x, inner ℝ (D.K.Df ((B.Grad (D.a k)) x + D.gk k x) - D.K.Df (D.gk k x)) ((B.Grad (D.a k)) x) ∂B.μ =
        ∫ y, D.κ * inner ℝ (SOB1.gB D.K.a0 (ga y + b y) - SOB1.gB D.K.a0 (ga y)) (b y) ∂B.μ := by
      refine integral_congr_ae ?_
      filter_upwards [hg] with y h1
      rw [h1, Df_eq', Df_eq', ← smul_sub, real_inner_smul_left, add_comm (b y)]
    have l2 : ∫ x, inner ℝ (D.Rk k x) ((B.Grad (D.a k)) x) ∂B.μ = ∫ y, inner ℝ (Ra y) (b y) ∂B.μ := by
      refine integral_congr_ae ?_
      filter_upwards [hR] with y h1
      rw [h1]
    rw [← l1, ← l2, h]
  have hB := bound3 D.κ_pos D.K.a0_pos hD hRb hRw' hE hw'
  have hle : ∫ y, ‖Ra y‖ ^ 2 / wt D.κ D.K.a0 (ga y) ∂B.μ ≤ ∫ x, ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x) := by
    calc ∫ y, ‖Ra y‖ ^ 2 / wt D.κ D.K.a0 (ga y) ∂B.μ ≤ ∫ y, ‖Ra y‖ ^ 2 / wt D.κ D.K.a0 (ga y) := by
          refine setIntegral_le_integral (hRw.comp_add_right (-cs k)) ?_
          filter_upwards [hmp.quasiMeasurePreserving.ae hw] with y hy
          exact div_nonneg (sq_nonneg _) hy.le
      _ = ∫ x, ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x) :=
          integral_add_right_eq_self (μ := volume) (fun x => ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x)) (-cs k)
  have e : ∫ y, D.κ * inner ℝ (SOB1.gB D.K.a0 (ga y + b y) - SOB1.gB D.K.a0 (ga y)) (b y) ∂B.μ =
      ∫ x, inner ℝ (D.T x (D.Gp k x)) (D.Gp k x) := by
    rw [← energy_phys_eq]
    refine integral_congr_ae (Eventually.of_forall fun y => ?_)
    show _ = inner ℝ (D.K.Df (b y + ga y) - D.K.Df (ga y)) (b y)
    rw [Df_eq', Df_eq', ← smul_sub, real_inner_smul_left, add_comm (b y)]
  rw [← e]
  linarith

/-! ## Stage D: global bounds -/

theorem memLp_Gp (k : ℕ) : MemLp (D.Gp k) 2 volume := by
  have h := (box_isH1 (Bx (n := n) k) (D.a k) (cs k)).2.1
  rw [preimage_Q] at h
  exact (memLp_indicator_iff_restrict (Om_meas k)).2 h

theorem T_norm_le (x : Pt n) (p : Vec n) : ‖D.T x p‖ ≤ D.κ * ‖p‖ := by
  simpa [T_zero] using D.T_lip x p 0

theorem T_meas {f : Pt n → Vec n} (hf : AEStronglyMeasurable f volume) :
    AEStronglyMeasurable (fun x => D.T x (f x)) volume := by
  have hc := D.gB_cont
  have hg : AEStronglyMeasurable D.g volume := D.g_cont.aestronglyMeasurable
  have e : (fun x => D.T x (f x)) = fun x => D.κ • (SOB1.gB D.K.a0 (D.g x + f x) - SOB1.gB D.K.a0 (D.g x)) :=
    funext fun x => D.T_eq x (f x)
  rw [e]
  exact AEStronglyMeasurable.const_smul
    ((hc.comp_aestronglyMeasurable (hg.add hf)).sub (hc.comp_aestronglyMeasurable hg)) D.κ

theorem memLp_TG (k : ℕ) : MemLp (fun x => D.T x (D.Gp k x)) 2 volume :=
  (D.memLp_Gp k).of_le_mul (c := D.κ) (D.T_meas (D.memLp_Gp k).1)
    (Eventually.of_forall fun x => D.T_norm_le x _)

theorem energy_int (k : ℕ) : Integrable (fun x => inner ℝ (D.T x (D.Gp k x)) (D.Gp k x)) := by
  have h2 := (D.memLp_Gp k).integrable_norm_pow two_ne_zero
  refine (h2.const_mul D.κ).mono' ((D.T_meas (D.memLp_Gp k).1).inner (D.memLp_Gp k).1)
    (Eventually.of_forall fun x => ?_)
  rw [Real.norm_eq_abs, sq, ← mul_assoc]
  exact (abs_real_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_right (D.T_norm_le x _) (norm_nonneg _))

/-- pointwise: |b|^2 <= (4/kappa) <T b, b> + 16 a0^2 (B3 with A7's modulus) -/
theorem sq_le_energy (x : Pt n) (p : Vec n) : ‖p‖ ^ 2 ≤ 4 / D.κ * inner ℝ (D.T x p) p + 16 * D.K.a0 ^ 2 := by
  have h3 := local_L2 D.κ_pos D.K.a0_pos (D.g x) p
  have hl := SOB1.RN.formB_lower D.K.a0_pos (D.g x) p
  rw [T_inner]
  have : D.κ / 2 * min ((‖D.g x‖ + ‖p‖) / (8 * D.K.a0)) (1 / 2) * ‖p‖ ^ 2 ≤
      D.κ * inner ℝ (SOB1.gB D.K.a0 (D.g x + p) - SOB1.gB D.K.a0 (D.g x)) p := by
    nlinarith [D.κ_pos]
  have h4 : 0 < 4 / D.κ := by have := D.κ_pos; positivity
  nlinarith [mul_le_mul_of_nonneg_left this h4.le]

/-- B4 in the physical frame -/
theorem T_sq_le (x : Pt n) (p : Vec n) : ‖D.T x p‖ ^ 2 ≤ D.κ * inner ℝ (D.T x p) p := by
  rw [T_eq, real_inner_smul_left]
  exact flux_L2 D.κ_pos D.K.a0_pos (D.g x) p

end Data

/-! ## The weight varpi -/

/-- varpi(x) = prod_j (1 + x_j^2)^-1: continuous, in (0, 1], integrable -/
noncomputable def wv (x : Pt n) : ℝ := ∏ j, (1 + x j ^ 2)⁻¹

theorem wv_pos (x : Pt n) : 0 < wv x := Finset.prod_pos fun j _ => by positivity

theorem wv_le_one (x : Pt n) : wv x ≤ 1 :=
  Finset.prod_le_one (fun j _ => by positivity) fun j _ => inv_le_one_of_one_le₀ (by nlinarith [sq_nonneg (x j)])

theorem wv_cont : Continuous (wv (n := n)) :=
  continuous_finset_prod _ fun j _ => ((continuous_const.add ((continuous_apply j).pow 2)).inv₀ fun x => by dsimp; positivity)

theorem wv_int : Integrable (wv (n := n)) := by
  have h := Integrable.fintype_prod (μ := fun _ : Fin (n + 1) => (volume : Measure ℝ))
    (f := fun _ (t : ℝ) => (1 + t ^ 2)⁻¹) fun _ => integrable_inv_one_add_sq
  rw [← volume_pi] at h
  exact h

theorem wv_lower (r : ℝ) : ∃ c > 0, ∀ x ∈ Metric.ball (0 : Pt n) r, c ≤ wv x := by
  refine ⟨∏ _j : Fin (n + 1), (1 + r ^ 2)⁻¹, Finset.prod_pos fun _ _ => by positivity, fun x hx => ?_⟩
  refine Finset.prod_le_prod (fun _ _ => by positivity) fun j _ => ?_
  have hj : |x j| < r := by
    have := (pi_norm_lt_iff (lt_of_le_of_lt (norm_nonneg x) (by simpa using hx))).1 (by simpa using hx) j
    simpa [Real.norm_eq_abs] using this
  have : x j ^ 2 ≤ r ^ 2 := by nlinarith [abs_nonneg (x j), sq_abs (x j)]
  exact inv_anti₀ (by positivity) (by linarith)

/-! ## Stage D2: one weak extraction (no diagonal) -/

theorem L2_inner_toLp {f h : Pt n → Vec n} (hf : MemLp f 2 volume) (hh : MemLp h 2 volume) :
    inner ℝ (hf.toLp f) (hh.toLp h) = ∫ x, inner ℝ (f x) (h x) := by
  rw [L2.inner_def]; refine integral_congr_ae ?_
  filter_upwards [hf.coeFn_toLp, hh.coeFn_toLp] with x h1 h2
  rw [h1, h2]

theorem L2_norm_sq_toLp {f : Pt n → Vec n} (hf : MemLp f 2 volume) :
    ‖hf.toLp f‖ ^ 2 = ∫ x, ‖f x‖ ^ 2 := by
  rw [← real_inner_self_eq_norm_sq, L2_inner_toLp hf hf]
  simp only [real_inner_self_eq_norm_sq]

/-- the limit objects along one subsequence -/
structure Lim (D : Data n) where
  φ : ℕ → ℕ
  mono : StrictMono φ
  G : Pt n → Vec n
  χ : Pt n → Vec n
  χ_L2 : MemLp χ 2 volume
  G_loc : ∀ r : ℝ, MemLp G 2 (volume.restrict (Metric.ball 0 r))
  G_w : ∀ z : Pt n → Vec n, MemLp z 2 volume → ∀ r : ℝ, (∀ x ∉ Metric.ball (0 : Pt n) r, z x = 0) →
    Tendsto (fun j => ∫ x, inner ℝ (D.Gp (φ j) x) (z x)) atTop (𝓝 (∫ x, inner ℝ (G x) (z x)))
  χ_w : ∀ z : Pt n → Vec n, MemLp z 2 volume →
    Tendsto (fun j => ∫ x, inner ℝ (D.T x (D.Gp (φ j) x)) (z x)) atTop (𝓝 (∫ x, inner ℝ (χ x) (z x)))

namespace Data

variable (D : Data n)

/-- D2: the extraction -/
theorem exists_lim (hRw : Integrable (fun x => ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x)))
    (hw : ∀ᵐ x, 0 < wt D.κ D.K.a0 (D.g x)) : Nonempty (Lim D) := by
  set I := ∫ x, ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x)
  set M1 := 4 / D.κ * I + 16 * D.K.a0 ^ 2 * ∫ x, wv (n := n) x
  have hκ := D.κ_pos
  have sw : ∀ x : Pt n, Real.sqrt (wv x) ≤ 1 := fun x => by
    rw [Real.sqrt_le_one]; exact wv_le_one x
  have sw0 : ∀ x : Pt n, 0 < Real.sqrt (wv x) := fun x => Real.sqrt_pos.2 (wv_pos x)
  have swc : Continuous fun x : Pt n => Real.sqrt (wv x) := wv_cont.sqrt
  -- the weighted gradients
  have hHm : ∀ k, MemLp (fun x => Real.sqrt (wv x) • D.Gp k x) 2 volume := fun k =>
    (D.memLp_Gp k).of_le_mul (c := 1) (swc.aestronglyMeasurable.smul (D.memLp_Gp k).1)
      (Eventually.of_forall fun x => by
        rw [norm_smul, Real.norm_eq_abs, abs_of_pos (sw0 x), one_mul]
        exact mul_le_of_le_one_left (norm_nonneg _) (sw x))
  have hHb : ∀ k, ‖(hHm k).toLp _‖ ≤ Real.sqrt M1 := by
    intro k
    rw [← Real.sqrt_sq (norm_nonneg _), L2_norm_sq_toLp]
    refine Real.sqrt_le_sqrt ?_
    have e : ∀ x, ‖Real.sqrt (wv x) • D.Gp k x‖ ^ 2 = wv x * ‖D.Gp k x‖ ^ 2 := fun x => by
      rw [norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, Real.sq_sqrt (wv_pos x).le]
    simp only [e]
    have hpt : ∀ x, wv x * ‖D.Gp k x‖ ^ 2 ≤ 4 / D.κ * inner ℝ (D.T x (D.Gp k x)) (D.Gp k x) +
        16 * D.K.a0 ^ 2 * wv x := by
      intro x
      have h1 := D.sq_le_energy x (D.Gp k x)
      have h2 := D.T_inner_nonneg x (D.Gp k x)
      have h3 := wv_le_one x
      have h4 := wv_pos x
      have h5 : 0 ≤ 4 / D.κ * inner ℝ (D.T x (D.Gp k x)) (D.Gp k x) := by positivity
      nlinarith [mul_le_mul_of_nonneg_left h1 h4.le]
    have hi1 : Integrable fun x => wv x * ‖D.Gp k x‖ ^ 2 :=
      ((D.memLp_Gp k).integrable_norm_pow two_ne_zero).bdd_mul (c := 1) wv_cont.aestronglyMeasurable
        (Eventually.of_forall fun x => by rw [Real.norm_eq_abs, abs_of_pos (wv_pos x)]; exact wv_le_one x)
    have hi2 : Integrable fun x => 4 / D.κ * inner ℝ (D.T x (D.Gp k x)) (D.Gp k x) + 16 * D.K.a0 ^ 2 * wv x :=
      ((D.energy_int k).const_mul _).add (wv_int.const_mul _)
    refine (integral_mono hi1 hi2 hpt).trans ?_
    rw [integral_add ((D.energy_int k).const_mul _) (wv_int.const_mul _), integral_const_mul, integral_const_mul]
    have := D.energy_le hRw hw k
    have h4 : 0 ≤ 4 / D.κ := by positivity
    nlinarith [mul_le_mul_of_nonneg_left this h4]
  have hχb : ∀ k, ‖(D.memLp_TG k).toLp _‖ ≤ Real.sqrt (D.κ * I) := by
    intro k
    rw [← Real.sqrt_sq (norm_nonneg _), L2_norm_sq_toLp]
    refine Real.sqrt_le_sqrt ?_
    have hi1 := (D.memLp_TG k).integrable_norm_pow two_ne_zero
    refine (integral_mono hi1 ((D.energy_int k).const_mul D.κ) fun x => D.T_sq_le x _).trans ?_
    rw [integral_const_mul]
    exact mul_le_mul_of_nonneg_left (D.energy_le hRw hw k) hκ.le
  obtain ⟨Hl, φ1, hφ1, hH⟩ := weak_extract_H (fun k => (hHm k).toLp _) hHb
  obtain ⟨χl, φ2, hφ2, hχ⟩ := weak_extract_H (fun j => (D.memLp_TG (φ1 j)).toLp _) (fun j => hχb (φ1 j))
  refine ⟨⟨φ1 ∘ φ2, hφ1.comp hφ2, fun x => (Real.sqrt (wv x))⁻¹ • Hl x, χl, Lp.memLp χl, ?_, ?_, ?_⟩⟩
  · intro r
    obtain ⟨c, hc, hcr⟩ := wv_lower (n := n) r
    refine ((Lp.memLp Hl).restrict _).of_le_mul (c := (Real.sqrt c)⁻¹)
      ((swc.inv₀ fun x => (sw0 x).ne').aestronglyMeasurable.smul (Lp.aestronglyMeasurable Hl).restrict) ?_
    refine (ae_restrict_iff' measurableSet_ball).2 (Eventually.of_forall fun x hx => ?_)
    rw [norm_smul, norm_inv, Real.norm_eq_abs, abs_of_pos (sw0 x)]
    exact mul_le_mul_of_nonneg_right (inv_anti₀ (Real.sqrt_pos.2 hc) (Real.sqrt_le_sqrt (hcr x hx)))
      (norm_nonneg _)
  · intro z hz r hzr
    obtain ⟨c, hc, hcr⟩ := wv_lower (n := n) r
    have hz' : MemLp (fun x => (Real.sqrt (wv x))⁻¹ • z x) 2 volume := by
      refine hz.of_le_mul (c := (Real.sqrt c)⁻¹)
        ((swc.inv₀ fun x => (sw0 x).ne').aestronglyMeasurable.smul hz.1) (Eventually.of_forall fun x => ?_)
      by_cases hx : x ∈ Metric.ball (0 : Pt n) r
      · rw [norm_smul, norm_inv, Real.norm_eq_abs, abs_of_pos (sw0 x)]
        exact mul_le_mul_of_nonneg_right (inv_anti₀ (Real.sqrt_pos.2 hc) (Real.sqrt_le_sqrt (hcr x hx)))
          (norm_nonneg _)
      · simp [hzr x hx]
    have h := (hH (hz'.toLp _)).comp hφ2.tendsto_atTop
    have e1 : ∀ k, inner ℝ ((hHm k).toLp _) (hz'.toLp _) = ∫ x, inner ℝ (D.Gp k x) (z x) := by
      intro k
      rw [L2_inner_toLp]
      refine integral_congr_ae (Eventually.of_forall fun x => ?_)
      show inner ℝ (Real.sqrt (wv x) • D.Gp k x) ((Real.sqrt (wv x))⁻¹ • z x) = _
      rw [real_inner_smul_left, real_inner_smul_right, ← mul_assoc, mul_inv_cancel₀ (sw0 x).ne', one_mul]
    have e2 : inner ℝ Hl (hz'.toLp _) = ∫ x, inner ℝ ((Real.sqrt (wv x))⁻¹ • Hl x) (z x) := by
      rw [L2.inner_def]; refine integral_congr_ae ?_
      filter_upwards [hz'.coeFn_toLp] with x h1
      rw [h1, real_inner_smul_left, real_inner_smul_right]
    simp only [Function.comp_def, e1, e2] at h
    exact h
  · intro z hz
    have h := hχ (hz.toLp _)
    have e1 : ∀ j, inner ℝ ((D.memLp_TG (φ1 j)).toLp _) (hz.toLp _) =
        ∫ x, inner ℝ (D.T x (D.Gp (φ1 j) x)) (z x) := fun j => L2_inner_toLp _ _
    have e2 : inner ℝ χl (hz.toLp _) = ∫ x, inner ℝ (χl x) (z x) := by
      rw [L2.inner_def]; refine integral_congr_ae ?_
      filter_upwards [hz.coeFn_toLp] with x h1
      rw [h1]
    simp only [e1, e2] at h
    exact h

end Data

/-! ## Stage E1: Minty with a weight, in integral form -/

theorem integrable_inner_L2 {f h : Pt n → Vec n} (hf : MemLp f 2 volume) (hh : MemLp h 2 volume) :
    Integrable (fun x => inner ℝ (f x) (h x)) := by
  refine (((hf.integrable_norm_pow two_ne_zero).add (hh.integrable_norm_pow two_ne_zero)).div_const 2).mono'
    (hf.1.inner hh.1) (Eventually.of_forall fun x => ?_)
  rw [Real.norm_eq_abs]
  have := abs_real_inner_le_norm (f x) (h x)
  simp only [Pi.add_apply]
  nlinarith [sq_nonneg (‖f x‖ - ‖h x‖)]

theorem memLp_smul_bdd {μ : Measure (Pt n)} {f : Pt n → Vec n} (hf : MemLp f 2 μ) {ψ : Pt n → ℝ}
    (hψc : Continuous ψ) (hψ0 : ∀ x, 0 ≤ ψ x) (hψ1 : ∀ x, ψ x ≤ 1) : MemLp (fun x => ψ x • f x) 2 μ :=
  hf.of_le_mul (c := 1) (hψc.aestronglyMeasurable.smul hf.1) (Eventually.of_forall fun x => by
    rw [norm_smul, Real.norm_eq_abs, abs_of_nonneg (hψ0 x), one_mul]
    exact mul_le_of_le_one_left (norm_nonneg _) (hψ1 x))

namespace Data

variable (D : Data n)

theorem memLp_T {f : Pt n → Vec n} (hf : MemLp f 2 volume) : MemLp (fun x => D.T x (f x)) 2 volume :=
  hf.of_le_mul (c := D.κ) (D.T_meas hf.1) (Eventually.of_forall fun x => D.T_norm_le x _)

/-- E1 `minty_weighted` -/
theorem minty_weighted {ψ : Pt n → ℝ} (hψc : Continuous ψ) (hψ0 : ∀ x, 0 ≤ ψ x) (hψ1 : ∀ x, ψ x ≤ 1)
    {r : ℝ} (hψs : ∀ x ∉ Metric.ball (0 : Pt n) r, ψ x = 0)
    {G χ : Pt n → Vec n} (hG : MemLp G 2 volume) (hχ : MemLp χ 2 volume)
    {Gs : ℕ → Pt n → Vec n} (hGs : ∀ j, MemLp (Gs j) 2 volume)
    (hw : ∀ z : Pt n → Vec n, MemLp z 2 volume → (∀ x ∉ Metric.ball (0 : Pt n) r, z x = 0) →
      Tendsto (fun j => ∫ x, inner ℝ (Gs j x) (z x)) atTop (𝓝 (∫ x, inner ℝ (G x) (z x))))
    (hTw : ∀ z : Pt n → Vec n, MemLp z 2 volume →
      Tendsto (fun j => ∫ x, inner ℝ (D.T x (Gs j x)) (z x)) atTop (𝓝 (∫ x, inner ℝ (χ x) (z x))))
    (hlim : Tendsto (fun j => ∫ x, ψ x * inner ℝ (D.T x (Gs j x)) (Gs j x)) atTop
      (𝓝 (∫ x, ψ x * inner ℝ (χ x) (G x)))) :
    ∀ᵐ x, ψ x ≠ 0 → D.T x (G x) = χ x := by
  have hκ := D.κ_pos
  set W : Pt n → Vec n := fun x => D.T x (G x) - χ x
  have hW : MemLp W 2 volume := (D.memLp_T hG).sub hχ
  set t : ℝ := 1 / (2 * D.κ)
  have ht : 0 < t := by positivity
  set V : Pt n → Vec n := fun x => G x - t • W x
  have hV : MemLp V 2 volume := hG.sub (hW.const_smul t)
  have hTV : MemLp (fun x => D.T x (V x)) 2 volume := D.memLp_T hV
  have sm := fun {f : Pt n → Vec n} (hf : MemLp f 2 volume) => memLp_smul_bdd hf hψc hψ0 hψ1
  have hψI : ∀ {f h : Pt n → Vec n}, MemLp f 2 volume → MemLp h 2 volume →
      Integrable (fun x => ψ x * inner ℝ (f x) (h x)) := fun hf hh => by
    have := integrable_inner_L2 hf (sm hh)
    refine this.congr (Eventually.of_forall fun x => ?_)
    simp only [real_inner_smul_right]
  -- step 1: the limit of the monotone integrals
  have hsupp : ∀ {f : Pt n → Vec n}, ∀ x ∉ Metric.ball (0 : Pt n) r, ψ x • f x = 0 := fun x hx => by
    simp [hψs x hx]
  have hL : 0 ≤ (∫ x, ψ x * inner ℝ (χ x) (G x)) - (∫ x, inner ℝ (χ x) (ψ x • V x)) -
      (∫ x, inner ℝ (G x) (ψ x • D.T x (V x))) + ∫ x, ψ x * inner ℝ (D.T x (V x)) (V x) := by
    have h1 := ((hlim.sub (hTw _ (sm hV))).sub (hw _ (sm hTV) fun x hx => hsupp (f := fun x => D.T x (V x)) x hx)).add
      (tendsto_const_nhds (x := ∫ x, ψ x * inner ℝ (D.T x (V x)) (V x)))
    refine ge_of_tendsto h1 (Eventually.of_forall fun j => ?_)
    have hpos : 0 ≤ ∫ x, ψ x * inner ℝ (D.T x (Gs j x) - D.T x (V x)) (Gs j x - V x) :=
      integral_nonneg fun x => mul_nonneg (hψ0 x) (D.T_mono x _ _)
    have e : ∫ x, ψ x * inner ℝ (D.T x (Gs j x) - D.T x (V x)) (Gs j x - V x) =
        (∫ x, ψ x * inner ℝ (D.T x (Gs j x)) (Gs j x)) - (∫ x, inner ℝ (D.T x (Gs j x)) (ψ x • V x)) -
          (∫ x, inner ℝ (Gs j x) (ψ x • D.T x (V x))) + ∫ x, ψ x * inner ℝ (D.T x (V x)) (V x) := by
      have i1 := hψI (D.memLp_T (hGs j)) (hGs j)
      have i2 := integrable_inner_L2 (D.memLp_T (hGs j)) (sm hV)
      have i3 := integrable_inner_L2 (hGs j) (sm hTV)
      have i4 := hψI hTV hV
      have hf : (fun x => ψ x * inner ℝ (D.T x (Gs j x) - D.T x (V x)) (Gs j x - V x)) =
          fun x => ((ψ x * inner ℝ (D.T x (Gs j x)) (Gs j x) - inner ℝ (D.T x (Gs j x)) (ψ x • V x)) -
            inner ℝ (Gs j x) (ψ x • D.T x (V x))) + ψ x * inner ℝ (D.T x (V x)) (V x) := by
        funext x
        simp only [inner_sub_left, inner_sub_right, real_inner_smul_right,
          real_inner_comm (D.T x (V x)) (Gs j x)]
        ring
      have i12 : Integrable (fun x => ψ x * inner ℝ (D.T x (Gs j x)) (Gs j x) -
          inner ℝ (D.T x (Gs j x)) (ψ x • V x)) := i1.sub i2
      have i123 : Integrable (fun x => (ψ x * inner ℝ (D.T x (Gs j x)) (Gs j x) -
          inner ℝ (D.T x (Gs j x)) (ψ x • V x)) - inner ℝ (Gs j x) (ψ x • D.T x (V x))) := i12.sub i3
      rw [hf, integral_add i123 i4, integral_sub i12 i3, integral_sub i1 i2]
    linarith
  -- step 2: the combination is t int psi <chi - T V, W>
  have e2 : (∫ x, ψ x * inner ℝ (χ x) (G x)) - (∫ x, inner ℝ (χ x) (ψ x • V x)) -
      (∫ x, inner ℝ (G x) (ψ x • D.T x (V x))) + ∫ x, ψ x * inner ℝ (D.T x (V x)) (V x) =
        t * ∫ x, ψ x * inner ℝ (χ x - D.T x (V x)) (W x) := by
    have i1 := hψI hχ hG
    have i2 := integrable_inner_L2 hχ (sm hV)
    have i3 := integrable_inner_L2 hG (sm hTV)
    have i4 := hψI hTV hV
    have i12 : Integrable (fun x => ψ x * inner ℝ (χ x) (G x) - inner ℝ (χ x) (ψ x • V x)) := i1.sub i2
    have i123 : Integrable (fun x => (ψ x * inner ℝ (χ x) (G x) - inner ℝ (χ x) (ψ x • V x)) -
        inner ℝ (G x) (ψ x • D.T x (V x))) := i12.sub i3
    rw [← integral_sub i1 i2, ← integral_sub i12 i3, ← integral_add i123 i4, ← integral_const_mul]
    congr 1; funext x
    simp only [V, inner_sub_left, inner_sub_right, real_inner_smul_right,
      real_inner_comm (D.T x (G x - t • W x)) (G x)]
    ring
  rw [e2] at hL
  have hL' : 0 ≤ ∫ x, ψ x * inner ℝ (χ x - D.T x (V x)) (W x) := nonneg_of_mul_nonneg_right
    (by linarith) ht
  -- step 3: compare T V with T G
  set Qd := ∫ x, ψ x * ‖W x‖ ^ 2
  have hQi : Integrable (fun x => ψ x * ‖W x‖ ^ 2) := by
    refine (hψI hW hW).congr (Eventually.of_forall fun x => ?_)
    simp only [real_inner_self_eq_norm_sq]
  have hcmp : ∫ x, ψ x * inner ℝ (χ x - D.T x (V x)) (W x) ≤ -Qd + D.κ * t * Qd := by
    have hpt : ∀ x, ψ x * inner ℝ (χ x - D.T x (V x)) (W x) ≤ -(ψ x * ‖W x‖ ^ 2) + D.κ * t * (ψ x * ‖W x‖ ^ 2) := by
      intro x
      have hl := D.T_lip x (V x) (G x)
      have hVG : V x - G x = -(t • W x) := by simp [V]
      rw [hVG, norm_neg, norm_smul, Real.norm_eq_abs, abs_of_pos ht] at hl
      have hsplit : χ x - D.T x (V x) = -W x - (D.T x (V x) - D.T x (G x)) := by simp [W]
      rw [hsplit, inner_sub_left, inner_neg_left, real_inner_self_eq_norm_sq]
      have hc := real_inner_le_norm (D.T x (V x) - D.T x (G x)) (W x)
      have hc2 := neg_le_of_abs_le (abs_real_inner_le_norm (D.T x (V x) - D.T x (G x)) (W x))
      have hb : ‖D.T x (V x) - D.T x (G x)‖ * ‖W x‖ ≤ D.κ * (t * ‖W x‖) * ‖W x‖ :=
        mul_le_mul_of_nonneg_right hl (norm_nonneg _)
      have := hψ0 x
      nlinarith [mul_le_mul_of_nonneg_left (show -inner ℝ (D.T x (V x) - D.T x (G x)) (W x) ≤
        D.κ * (t * ‖W x‖) * ‖W x‖ by linarith) this]
    have hi1 := hψI ((hχ.sub (D.memLp_T hV))) hW
    have hn : Integrable (fun x => -(ψ x * ‖W x‖ ^ 2)) := hQi.neg
    have hc : Integrable (fun x => D.κ * t * (ψ x * ‖W x‖ ^ 2)) := hQi.const_mul _
    have hnc : Integrable (fun x => -(ψ x * ‖W x‖ ^ 2) + D.κ * t * (ψ x * ‖W x‖ ^ 2)) := hn.add hc
    refine (integral_mono hi1 hnc hpt).trans_eq ?_
    rw [integral_add hn hc, integral_neg, integral_const_mul]
  have hQ0 : 0 ≤ Qd := integral_nonneg fun x => mul_nonneg (hψ0 x) (sq_nonneg _)
  have hκt : D.κ * t = 1 / 2 := by simp only [t]; field_simp
  rw [hκt] at hcmp
  have hQ : Qd = 0 := by linarith
  have hae := (integral_eq_zero_iff_of_nonneg (fun x => mul_nonneg (hψ0 x) (sq_nonneg _)) hQi).1 hQ
  filter_upwards [hae] with x hx hψx
  have : ‖W x‖ ^ 2 = 0 := by
    rcases mul_eq_zero.1 hx with h | h
    · exact absurd h hψx
    · exact h
  have : W x = 0 := by simpa using this
  exact sub_eq_zero.1 this

end Data

/-! ## Stage E2a: helpers -/

theorem integral_pdi_zero {ψ : Pt n → ℝ} (hψ : ContDiff ℝ 1 ψ) (hc : HasCompactSupport ψ) (i : Fin (n + 1)) :
    ∫ x, pdi ψ i x = 0 := by
  have h := ELV1.D3.ibpU (U := univ) (V := univ) subset_rfl isOpen_univ (η := ψ)
    ⟨hψ, hc, subset_univ _⟩ (J := fun j _ => if j = i then (1 : ℝ) else 0)
    (fun j => by split_ifs <;> exact contDiffOn_const)
  simp only [Measure.restrict_univ] at h
  have e1 : ∀ x, ∑ j, (if j = i then (1 : ℝ) else 0) * pdi ψ j x = pdi ψ i x := fun x => by
    simp [ite_mul]
  have e2 : ∀ x, ELV1.D3.divV (fun j (_ : Pt n) => if j = i then (1 : ℝ) else 0) x = 0 := fun x => by
    unfold ELV1.D3.divV
    refine Finset.sum_eq_zero fun j _ => ?_
    by_cases hj : j = i <;> simp [hj]
  simp only [e1, e2, mul_zero, integral_zero, neg_zero] at h
  exact h

theorem isH1c_test {S : Set (Pt n)} {φ : Pt n → ℝ} (hφ : ContDiff ℝ 1 φ) (hc : HasCompactSupport φ)
    (hs : tsupport φ ⊆ S) : IsH1c S φ (Box.gradVec φ) := by
  have hgc : HasCompactSupport (Box.gradVec φ) :=
    HasCompactSupport.intro' hc (isClosed_tsupport φ) fun x hx => by
      ext j; simp [Box.gradVec, pdi_zero_of_notMem hx j]
  refine ⟨hφ.continuous.memLp_of_hasCompactSupport hc, (Box.gradVec_continuous hφ).memLp_of_hasCompactSupport hgc,
    fun x hx => ⟨(vanish_off hs hx).1, by ext j; simp [Box.gradVec, (vanish_off hs hx).2 j]⟩, ?_⟩
  intro ψ hψ i
  have h := ELV1.D3.ibpU (U := univ) (V := univ) subset_rfl isOpen_univ (η := φ)
    ⟨hφ, hc, subset_univ _⟩ (J := fun j => if j = i then ψ else fun _ => 0)
    (fun j => by split_ifs; exacts [hψ.contDiffOn, contDiffOn_const])
  simp only [Measure.restrict_univ] at h
  have e1 : ∀ x, ∑ j, (if j = i then ψ else fun _ => (0 : ℝ)) x * pdi φ j x = ψ x * pdi φ i x := fun x => by
    rw [Finset.sum_eq_single i (fun j _ hj => by simp [hj]) (by simp)]; simp
  have e2 : ∀ x, ELV1.D3.divV (fun j => if j = i then ψ else fun _ => (0 : ℝ)) x = pdi ψ i x := fun x => by
    unfold ELV1.D3.divV
    rw [Finset.sum_eq_single i (fun j _ hj => by simp [hj]) (by simp)]
    simp [pdi]
  simp only [e1, e2] at h
  have e3 : ∫ x, (Box.gradVec φ x) i * ψ x = ∫ x, ψ x * pdi φ i x := by
    congr 1; funext x; simp [Box.gradVec, mul_comm]
  rw [e3, h, neg_neg]

theorem Om_finite (k : ℕ) : volume (Om (n := n) k) < ⊤ := measure_ball_lt_top

theorem isH1_sub_const {k : ℕ} {u : Pt n → ℝ} {G : Pt n → Vec n} (h : IsH1 (Om k) u G) (c : ℝ) :
    IsH1 (Om k) (fun x => u x - c) G := by
  have : IsFiniteMeasure (volume.restrict (Om (n := n) k)) := isFiniteMeasure_restrict.2 (Om_finite k).ne
  refine ⟨h.1.sub (memLp_const c), h.2.1, fun ψ hψ i => ?_⟩
  have i1 := integrable_mul_test (Om_meas k) h.1 (pdi_continuous' hψ.1 i) (pdi_hasCompactSupport hψ.2.1 i)
    ((tsupport_pdi i).trans hψ.2.2)
  have i2 : Integrable (fun x => c * pdi ψ i x) :=
    ((pdi_continuous' hψ.1 i).integrable_of_hasCompactSupport (pdi_hasCompactSupport hψ.2.1 i)).const_mul c
  have e : (fun x => (u x - c) * pdi ψ i x) = fun x => u x * pdi ψ i x - c * pdi ψ i x := by
    funext x; ring
  rw [e, integral_sub i1 i2, integral_const_mul, integral_pdi_zero hψ.1 hψ.2.1, mul_zero, sub_zero]
  exact h.2.2 ψ hψ i

/-- the mean over a cube -/
noncomputable def mean (k : ℕ) (u : Pt n → ℝ) : ℝ := (volume.real (Om (n := n) k))⁻¹ * ∫ x in Om k, u x

/-- the named Prop: Poincare-Wirtinger on the cubes (Evans, PDE 2nd ed., Section 5.8.1, Theorem 1; UNREAD) -/
def PoincareWirtinger (n : ℕ) : Prop :=
  ∀ k : ℕ, ∃ C : ℝ, 0 ≤ C ∧ ∀ (u : Pt n → ℝ) (G : Pt n → Vec n), IsH1 (Om k) u G →
    ∫ x in Om k, (u x - mean k u) ^ 2 ≤ C * ∫ x in Om k, ‖G x‖ ^ 2

namespace Data

variable (D : Data n)

/-- the local L^2 bound on a cube, uniform in the box index -/
theorem local_sq (hRw : Integrable (fun x => ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x)))
    (hw : ∀ᵐ x, 0 < wt D.κ D.K.a0 (D.g x)) (k m : ℕ) :
    ∫ x in Om k, ‖D.Gp m x‖ ^ 2 ≤
      4 / D.κ * (∫ x, ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x)) + 16 * D.K.a0 ^ 2 * volume.real (Om (n := n) k) := by
  have : IsFiniteMeasure (volume.restrict (Om (n := n) k)) := isFiniteMeasure_restrict.2 (Om_finite k).ne
  have hκ := D.κ_pos
  have hi1 : Integrable (fun x => ‖D.Gp m x‖ ^ 2) (volume.restrict (Om k)) :=
    ((D.memLp_Gp m).integrable_norm_pow two_ne_zero).restrict
  have hE : Integrable (fun x => inner ℝ (D.T x (D.Gp m x)) (D.Gp m x)) (volume.restrict (Om k)) :=
    (D.energy_int m).restrict
  have hi2 : Integrable (fun x => 4 / D.κ * inner ℝ (D.T x (D.Gp m x)) (D.Gp m x) + 16 * D.K.a0 ^ 2)
      (volume.restrict (Om k)) := (hE.const_mul _).add (integrable_const _)
  refine (integral_mono hi1 hi2 fun x => D.sq_le_energy x _).trans ?_
  rw [integral_add (hE.const_mul _) (integrable_const _), integral_const_mul, integral_const,
    smul_eq_mul, Measure.real, Measure.restrict_apply_univ]
  have h1 : ∫ x in Om k, inner ℝ (D.T x (D.Gp m x)) (D.Gp m x) ≤ ∫ x, inner ℝ (D.T x (D.Gp m x)) (D.Gp m x) :=
    setIntegral_le_integral (D.energy_int m) (Eventually.of_forall fun x => D.T_inner_nonneg x _)
  have h2 := D.energy_le hRw hw m
  have h4 : 0 ≤ 4 / D.κ := by positivity
  have e : volume.real (Om (n := n) k) = (volume (Om (n := n) k)).toReal := rfl
  rw [e]
  nlinarith [mul_le_mul_of_nonneg_left (h1.trans h2) h4]

end Data

/-! ## Stage E2b: strong-times-weak convergence -/

theorem sq_integral_eq_norm {μ : Measure (Pt n)} {f : Pt n → ℝ} (hf : MemLp f 2 μ) :
    ‖hf.toLp f‖ ^ 2 = ∫ x, f x ^ 2 ∂μ := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def]
  refine integral_congr_ae ?_
  filter_upwards [hf.coeFn_toLp] with x h1
  rw [h1, Box.inner_real, sq]

theorem abs_integral_mul_le {μ : Measure (Pt n)} {f g : Pt n → ℝ} (hf : MemLp f 2 μ) (hg : MemLp g 2 μ) :
    |∫ x, f x * g x ∂μ| ≤ Real.sqrt (∫ x, f x ^ 2 ∂μ) * Real.sqrt (∫ x, g x ^ 2 ∂μ) := by
  have e : ∫ x, f x * g x ∂μ = inner ℝ (hf.toLp f) (hg.toLp g) := by
    rw [L2.inner_def]; refine integral_congr_ae ?_
    filter_upwards [hf.coeFn_toLp, hg.coeFn_toLp] with x h1 h2
    rw [h1, h2, Box.inner_real]
  rw [e, ← sq_integral_eq_norm hf, ← sq_integral_eq_norm hg, Real.sqrt_sq (norm_nonneg _),
    Real.sqrt_sq (norm_nonneg _)]
  exact abs_real_inner_le_norm _ _

/-- E2b `sc_pair`: strong L^2 convergence of a_i against a bounded sequence b_i -/
theorem sc_pair {μ : Measure (Pt n)} {a : ℕ → Pt n → ℝ} {a0 : Pt n → ℝ} (ha : ∀ i, MemLp (a i) 2 μ)
    (ha0 : MemLp a0 2 μ) (hδ : Tendsto (fun i => ∫ x, (a i x - a0 x) ^ 2 ∂μ) atTop (𝓝 0))
    {b : ℕ → Pt n → ℝ} (hb : ∀ i, MemLp (b i) 2 μ) {M : ℝ} (hM : ∀ i, ∫ x, b i x ^ 2 ∂μ ≤ M)
    {L0 : ℝ} (hw : Tendsto (fun i => ∫ x, a0 x * b i x ∂μ) atTop (𝓝 L0)) :
    Tendsto (fun i => ∫ x, a i x * b i x ∂μ) atTop (𝓝 L0) := by
  have hsplit : ∀ i, ∫ x, a i x * b i x ∂μ = ∫ x, (a i x - a0 x) * b i x ∂μ + ∫ x, a0 x * b i x ∂μ := by
    intro i
    have h1 : Integrable (fun x => (a i x - a0 x) * b i x) μ := ((ha i).sub ha0).integrable_mul (hb i)
    have h2 : Integrable (fun x => a0 x * b i x) μ := ha0.integrable_mul (hb i)
    have e : (fun x => a i x * b i x) = fun x => (a i x - a0 x) * b i x + a0 x * b i x := by
      funext x; ring
    rw [e, integral_add h1 h2]
  simp only [hsplit]
  rw [show L0 = 0 + L0 by ring]
  refine Tendsto.add ?_ hw
  refine squeeze_zero_norm (a := fun i => Real.sqrt (∫ x, (a i x - a0 x) ^ 2 ∂μ) * Real.sqrt M) ?_ ?_
  · intro i
    rw [Real.norm_eq_abs]
    refine (abs_integral_mul_le ((ha i).sub ha0) (hb i)).trans ?_
    exact mul_le_mul_of_nonneg_left (Real.sqrt_le_sqrt (hM i)) (Real.sqrt_nonneg _)
  · have := (Real.continuous_sqrt.tendsto 0).comp hδ
    simpa using this.mul_const (Real.sqrt M)

/-! ## Stage E2c: the Rellich step on cube k+2 -/

/-- a bump on Pt n: 1 on closedBall 0 r1, support closedBall 0 r2 -/
noncomputable def bump (r1 r2 : ℝ) (h1 : 0 < r1) (h2 : r1 < r2) : ContDiffBump (0 : Pt n) := ⟨r1, r2, h1, h2⟩

theorem bump_test {r1 r2 : ℝ} (h1 : 0 < r1) (h2 : r1 < r2) {k : ℕ} (hk : r2 < (k : ℝ) + 1) :
    IsTestU (Om (n := n) k) (bump r1 r2 h1 h2) := by
  refine ⟨(bump r1 r2 h1 h2).contDiff, (bump r1 r2 h1 h2).hasCompactSupport, ?_⟩
  rw [ContDiffBump.tsupport_eq]
  exact Metric.closedBall_subset_ball hk

theorem L2Q_norm_sq (B : Box n) (f : B.L2Q) : ‖f‖ ^ 2 = ∫ x, (f x) ^ 2 ∂B.μ := by
  rw [← real_inner_self_eq_norm_sq, L2.inner_def]
  simp [Box.inner_real, sq]

/-- integrals over a box of index k, in the physical cube -/
theorem integral_box_set (k : ℕ) (F : Pt n → ℝ) :
    ∫ y, F y ∂(Bx k).μ = ∫ x in Om k, F (x + cs k) := by
  rw [Data.integral_box, integral_indicator (Om_meas k)]

theorem mp_box (k : ℕ) : MeasurePreserving (· + cs k) (volume.restrict (Om (n := n) k)) (Bx k).μ := by
  have h := (measurePreserving_add_right (volume : Measure (Pt n)) (cs k)).restrict_preimage (Bx k).Q_meas
  rw [preimage_Q] at h
  exact h

/-- the output of the Rellich step on cube k + 2 -/
structure Strong (D : Data n) (L : Lim D) (k : ℕ) where
  θ : ℕ → ℕ
  θmono : StrictMono θ
  θge : ∀ i, k + 2 ≤ θ i
  c : ℕ → ℝ
  u : Pt n → ℝ
  hu : ∀ i, IsH1 (Om (k + 2)) (fun x => D.up (L.φ (θ i)) x - c i) (D.Gp (L.φ (θ i)))
  u_L2 : MemLp u 2 (volume.restrict (Om (k + 1)))
  sc : Tendsto (fun i => ∫ x in Om (k + 1), (D.up (L.φ (θ i)) x - c i - u x) ^ 2) atTop (𝓝 0)


/-- E2c `exists_strong`: the Rellich step on cube k + 2, modulo Poincare-Wirtinger -/
theorem exists_strong (hPW : PoincareWirtinger n) (D : Data n)
    (hRw : Integrable (fun x => ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x)))
    (hw : ∀ᵐ x, 0 < wt D.κ D.K.a0 (D.g x)) (L : Lim D) (k : ℕ) : Nonempty (Strong D L k) := by
  set K := k + 2 with hK
  set B : Box n := Bx K
  set c : Pt n := cs K
  set M := 4 / D.κ * (∫ x, ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x)) + 16 * D.K.a0 ^ 2 * volume.real (Om (n := n) K)
  have hM : ∀ m, ∫ x in Om K, ‖D.Gp m x‖ ^ 2 ≤ M := fun m => D.local_sq hRw hw K m
  obtain ⟨Cp, hCp0, hCp⟩ := hPW K
  have h1 : (0 : ℝ) < (k : ℝ) + 2 := by positivity
  have h2 : (k : ℝ) + 2 < (k : ℝ) + 5 / 2 := by linarith
  set ψ : Pt n → ℝ := ⇑(bump (n := n) ((k : ℝ) + 2) ((k : ℝ) + 5 / 2) h1 h2)
  have hψ : IsTestU (Om (n := n) K) ψ := bump_test h1 h2 (by simp only [hK]; push_cast; linarith)
  obtain ⟨Cψ, hCψ0, hCψ⟩ := bound_of_test hψ
  have hfin : IsFiniteMeasure (volume.restrict (Om (n := n) K)) := isFiniteMeasure_restrict.2 (Om_finite K).ne
  -- the index sequence
  set m : ℕ → ℕ := fun i => L.φ (i + K)
  have hmK : ∀ i, K ≤ m i := fun i => le_trans (Nat.le_add_left K i) (L.mono.id_le _)
  set cc : ℕ → ℝ := fun i => mean K (D.up (m i))
  have hH : ∀ i, IsH1 (Om K) (fun x => D.up (m i) x - cc i) (D.Gp (m i)) := fun i =>
    isH1_sub_const ((D.isH1_phys (m i)).mono (Om_mono (hmK i))) _
  have hsub : ∀ x ∈ Om (n := n) K, x + c ∈ B.Q := fun x hx => (mem_Om_iff K x).1 hx
  have hz := fun i => cutoff_mem B c (Om_meas K) (hH i) hψ hsub
  choose z hzU hzG using hz
  -- the uniform bound
  set Rb := Real.sqrt (2 * Cψ ^ 2 * (M + Cp * M))
  have hbd : ∀ i, ‖z i‖ ≤ Rb := by
    intro i
    refine Real.le_sqrt_of_sq_le ?_
    have hc := cutoff_isH1c (Om_meas K) (hH i) hψ
    set F : Pt n → Vec n := fun x => ψ x • D.Gp (m i) x + (D.up (m i) x - cc i) • Box.gradVec ψ x
    have e1 : ‖z i‖ ^ 2 = ∫ x in Om K, ‖F x‖ ^ 2 := by
      rw [← B.Grad_norm, B.norm_sq_eq_integral]
      have hae : (fun x => ‖((B.Grad (z i) : B.Y) : Pt n → Vec n) x‖ ^ 2) =ᵐ[B.μ]
          fun y => ‖F (y + -c)‖ ^ 2 := by
        filter_upwards [hzG i] with y hy
        rw [hy]
      rw [integral_congr_ae hae]
      rw [integral_box_set K (fun y => ‖F (y + -c)‖ ^ 2)]
      congr 1; funext x; simp [c]
    rw [e1]
    have hG2 : Integrable (fun x => ‖D.Gp (m i) x‖ ^ 2) (volume.restrict (Om K)) :=
      ((D.memLp_Gp (m i)).integrable_norm_pow two_ne_zero).restrict
    have hu2 : Integrable (fun x => (D.up (m i) x - cc i) ^ 2) (volume.restrict (Om K)) := by
      have := (hH i).1.integrable_norm_pow two_ne_zero
      simpa [Real.norm_eq_abs, sq_abs] using this
    have hpt : ∀ x, ‖F x‖ ^ 2 ≤ 2 * Cψ ^ 2 * ‖D.Gp (m i) x‖ ^ 2 + 2 * Cψ ^ 2 * (D.up (m i) x - cc i) ^ 2 := by
      intro x
      have a1 : ‖F x‖ ≤ Cψ * ‖D.Gp (m i) x‖ + Cψ * |D.up (m i) x - cc i| := by
        refine (norm_add_le _ _).trans (add_le_add ?_ ?_)
        · rw [norm_smul]; exact mul_le_mul_of_nonneg_right (hCψ x).1 (norm_nonneg _)
        · rw [norm_smul, Real.norm_eq_abs, mul_comm]
          exact mul_le_mul_of_nonneg_right (hCψ x).2 (abs_nonneg _)
      have a2 : 0 ≤ ‖F x‖ := norm_nonneg _
      have a3 := sq_abs (D.up (m i) x - cc i)
      nlinarith [sq_nonneg (Cψ * ‖D.Gp (m i) x‖ - Cψ * |D.up (m i) x - cc i|), abs_nonneg (D.up (m i) x - cc i),
        mul_le_mul a1 a1 a2 (by positivity)]
    have hR : Integrable (fun x => 2 * Cψ ^ 2 * ‖D.Gp (m i) x‖ ^ 2 + 2 * Cψ ^ 2 * (D.up (m i) x - cc i) ^ 2)
        (volume.restrict (Om K)) := (hG2.const_mul _).add (hu2.const_mul _)
    refine (integral_mono_of_nonneg (Eventually.of_forall fun x => sq_nonneg _) hR
      (Eventually.of_forall hpt)).trans ?_
    rw [integral_add (hG2.const_mul _) (hu2.const_mul _), integral_const_mul, integral_const_mul]
    have hpw := hCp _ _ (hH i)
    have e2 : mean K (fun x => D.up (m i) x - cc i) = 0 := by
      simp only [mean, cc]
      rw [integral_sub (((D.isH1_phys (m i)).mono (Om_mono (hmK i))).1.integrable one_le_two) (integrable_const _),
        integral_const, smul_eq_mul]
      have e3 : (volume.restrict (Om (n := n) K)).real univ = volume.real (Om (n := n) K) := by
        simp [Measure.real]
      have hv : volume.real (Om (n := n) K) ≠ 0 :=
        ENNReal.toReal_ne_zero.2 ⟨(Metric.measure_ball_pos volume _ (by positivity)).ne', (Om_finite K).ne⟩
      rw [e3]
      field_simp; ring
    simp only [e2, sub_zero] at hpw
    have hMi := hM (m i)
    have hG0 : 0 ≤ ∫ x in Om K, ‖D.Gp (m i) x‖ ^ 2 := integral_nonneg fun _ => sq_nonneg _
    have hc2 : 0 ≤ 2 * Cψ ^ 2 := by positivity
    nlinarith [mul_le_mul_of_nonneg_left hMi hc2, mul_le_mul_of_nonneg_left hpw hc2,
      mul_le_mul_of_nonneg_left hMi hCp0, mul_le_mul_of_nonneg_left (mul_le_mul_of_nonneg_left hMi hCp0) hc2]
  -- Rellich
  have hcpt := IsCompactOperator.isCompact_closure_image_closedBall (f := (B.U : Box.V n →ₗ[ℝ] B.L2Q))
    B.rellich Rb
  obtain ⟨f, -, θ1, hθ1, hlim⟩ := hcpt.tendsto_subseq (x := fun i => B.U (z i))
    (fun i => subset_closure ⟨z i, mem_closedBall_zero_iff.2 (hbd i), rfl⟩)
  -- the strong statement on cube k + 1
  have hfm : MemLp (fun x => (f : Pt n → ℝ) (x + c)) 2 (volume.restrict (Om K)) := by
    have := (Lp.memLp f).comp_measurePreserving (mp_box K)
    exact this
  have hsq : ∀ i, ∫ x in Om (k + 1), (D.up (m i) x - cc i - (f : Pt n → ℝ) (x + c)) ^ 2 ≤
      ‖B.U (z i) - f‖ ^ 2 := by
    intro i
    have hc := cutoff_isH1c (Om_meas K) (hH i) hψ
    rw [L2Q_norm_sq]
    have hae : (fun y => ((B.U (z i) - f : B.L2Q) : Pt n → ℝ) y ^ 2) =ᵐ[B.μ]
        fun y => (ψ (y + -c) * (D.up (m i) (y + -c) - cc i) - (f : Pt n → ℝ) (y + -c + c)) ^ 2 := by
      filter_upwards [Lp.coeFn_sub (B.U (z i)) f, hzU i] with y h1 h2
      rw [h1, Pi.sub_apply, h2, neg_add_cancel_right]
    rw [integral_congr_ae hae, integral_box_set K]
    simp only [c, add_neg_cancel_right]
    have hint : Integrable (fun x => (ψ x * (D.up (m i) x - cc i) - (f : Pt n → ℝ) (x + c)) ^ 2)
        (volume.restrict (Om K)) := by
      have h3 : MemLp (fun x => ψ x * (D.up (m i) x - cc i) - (f : Pt n → ℝ) (x + c)) 2
          (volume.restrict (Om K)) := (hc.1.restrict _).sub hfm
      exact (memLp_two_iff_integrable_sq h3.1).1 h3
    have hS : Om (n := n) (k + 1) ⊆ Om K := Om_mono (by omega)
    calc ∫ x in Om (k + 1), (D.up (m i) x - cc i - (f : Pt n → ℝ) (x + c)) ^ 2
        = ∫ x in Om (k + 1), (ψ x * (D.up (m i) x - cc i) - (f : Pt n → ℝ) (x + c)) ^ 2 := by
          refine setIntegral_congr_fun (Om_meas _) fun x hx => ?_
          have : ψ x = 1 := by
            refine ContDiffBump.one_of_mem_closedBall _ ?_
            have h5 : dist x 0 < ((k + 1 : ℕ) : ℝ) + 1 := Metric.mem_ball.1 hx
            rw [Metric.mem_closedBall]
            push_cast at h5
            show dist x 0 ≤ (k : ℝ) + 2
            linarith
          simp only [this, one_mul]
      _ ≤ ∫ x in Om K, (ψ x * (D.up (m i) x - cc i) - (f : Pt n → ℝ) (x + c)) ^ 2 :=
          setIntegral_mono_set hint (Eventually.of_forall fun x => sq_nonneg _) (Eventually.of_forall hS)
  have hθm : StrictMono (fun i => θ1 i + K) := fun a b h => by simpa using hθ1 h
  refine ⟨⟨fun i => θ1 i + K, hθm, fun i => Nat.le_add_left K _, fun i => cc (θ1 i),
    fun x => (f : Pt n → ℝ) (x + c), fun i => ?_,
    hfm.mono_measure (Measure.restrict_mono (Om_mono (by omega)) le_rfl), ?_⟩⟩
  · exact hH (θ1 i)
  · have h0 : Tendsto (fun i => ‖B.U (z (θ1 i)) - f‖ ^ 2) atTop (𝓝 0) := by
      have := (tendsto_iff_norm_sub_tendsto_zero.1 hlim).pow 2
      simpa using this
    exact squeeze_zero (fun i => integral_nonneg fun _ => sq_nonneg _) (fun i => hsq (θ1 i)) h0


/-! ## Stage E3: the limit on cube k + 1 -/

theorem memLp_of_vanish {S : Set (Pt n)} (hS : MeasurableSet S) {F : Pt n → Vec n}
    (h : MemLp F 2 (volume.restrict S)) (h0 : ∀ x ∉ S, F x = 0) : MemLp F 2 volume := by
  have e : S.indicator F = F := by
    funext x; by_cases hx : x ∈ S
    · simp [hx]
    · simp [hx, h0 x hx]
  rw [← e]; exact (memLp_indicator_iff_restrict hS).2 h

theorem Om_ball (k : ℕ) : Om (n := n) k = Metric.ball 0 ((k : ℝ) + 1) := rfl

namespace Lim

variable {D : Data n} (L : Lim D)

/-- E3a: the limit equation for every compactly supported weak pair -/
theorem limit_EL {k : ℕ} {w : Pt n → ℝ} {H : Pt n → Vec n} (hH : IsH1c (Om k) w H) :
    ∫ x, inner ℝ (L.χ x) (H x) = ∫ x, inner ℝ (D.R x) (H x) := by
  refine tendsto_nhds_unique (L.χ_w H hH.2.1) (tendsto_const_nhds.congr' ?_)
  refine eventually_atTop.2 ⟨k, fun j hj => ?_⟩
  exact (D.phys_EL (L.φ j) (hH.mono (Om_mono (hj.trans (L.mono.id_le j))))).symm

theorem G_Om (k : ℕ) : MemLp L.G 2 (volume.restrict (Om k)) := L.G_loc _

theorem G_w' (S : Strong D L k) {z : Pt n → Vec n} (hz : MemLp z 2 volume) {r : ℝ}
    (h0 : ∀ x ∉ Metric.ball (0 : Pt n) r, z x = 0) :
    Tendsto (fun i => ∫ x, inner ℝ (D.Gp (L.φ (S.θ i)) x) (z x)) atTop (𝓝 (∫ x, inner ℝ (L.G x) (z x))) :=
  (L.G_w z hz r h0).comp S.θmono.tendsto_atTop

theorem χ_w' (S : Strong D L k) {z : Pt n → Vec n} (hz : MemLp z 2 volume) :
    Tendsto (fun i => ∫ x, inner ℝ (D.T x (D.Gp (L.φ (S.θ i)) x)) (z x)) atTop (𝓝 (∫ x, inner ℝ (L.χ x) (z x))) :=
  (L.χ_w z hz).comp S.θmono.tendsto_atTop

theorem ge_k (S : Strong D L k) (i : ℕ) : k + 2 ≤ L.φ (S.θ i) := (S.θge i).trans (L.mono.id_le _)

/-- E3b: the limit potential is a weak H^1 pair with the limit gradient on cube k + 1 -/
theorem isH1_lim (S : Strong D L k) : IsH1 (Om (k + 1)) S.u L.G := by
  refine ⟨S.u_L2, L.G_Om _, fun ψ hψ i => ?_⟩
  have hOm := Om_meas (n := n) (k + 1)
  have hsub : Om (n := n) (k + 1) ⊆ Om (k + 2) := Om_mono (by omega)
  have hb : MemLp (fun x => pdi ψ i x) 2 (volume.restrict (Om (k + 1))) :=
    memLp_test (pdi_continuous' hψ.1 i) (pdi_hasCompactSupport hψ.2.1 i)
  have hoff : ∀ x ∉ Om (n := n) (k + 1), ψ x = 0 ∧ ∀ j, pdi ψ j x = 0 := fun x hx => vanish_off hψ.2.2 hx
  -- left side
  have hL : Tendsto (fun j => ∫ x in Om (k + 1), (D.up (L.φ (S.θ j)) x - S.c j) * pdi ψ i x) atTop
      (𝓝 (∫ x in Om (k + 1), S.u x * pdi ψ i x)) :=
    sc_pair (fun j => ((S.hu j).mono hsub).1) S.u_L2 S.sc (fun _ => hb) (fun _ => le_rfl) tendsto_const_nhds
  -- right side
  set z : Pt n → Vec n := fun x => ψ x • EuclideanSpace.single i (1 : ℝ)
  have hz : MemLp z 2 volume := by
    have hc : Continuous z := hψ.1.continuous.smul continuous_const
    refine hc.memLp_of_hasCompactSupport (HasCompactSupport.intro' hψ.2.1 (isClosed_tsupport ψ) fun x hx => ?_)
    simp [z, image_eq_zero_of_notMem_tsupport hx]
  have hR := L.G_w' S hz (r := (k + 1 : ℕ) + 1) fun x hx => by simp [z, (hoff x hx).1]
  have einner : ∀ (G : Pt n → Vec n) x, inner ℝ (G x) (z x) = G x i * ψ x := fun G x => by
    simp [z, real_inner_smul_right, EuclideanSpace.inner_single_right, mul_comm]
  simp only [einner] at hR
  have e1 : ∀ j, ∫ x in Om (k + 1), (D.up (L.φ (S.θ j)) x - S.c j) * pdi ψ i x =
      -∫ x, D.Gp (L.φ (S.θ j)) x i * ψ x := fun j => by
    rw [setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by simp [(hoff x hx).2 i]]
    exact ((S.hu j).mono hsub).2.2 ψ hψ i
  simp only [e1] at hL
  rw [setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by simp [(hoff x hx).2 i]] at hL
  exact tendsto_nhds_unique hL hR.neg


/-- E3c `minty_cube`: on cube k the limit flux is T of the limit gradient -/
theorem minty_cube (hRw : Integrable (fun x => ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x)))
    (hw : ∀ᵐ x, 0 < wt D.κ D.K.a0 (D.g x)) (S : Strong D L k) :
    ∀ᵐ x, x ∈ Om k → D.T x (L.G x) = L.χ x := by
  set Ω := Om (n := n) (k + 1)
  have hΩ : MeasurableSet Ω := Om_meas _
  have hsub : Ω ⊆ Om (k + 2) := Om_mono (by omega)
  have h1 : (0 : ℝ) < (k : ℝ) + 1 := by positivity
  have h2 : (k : ℝ) + 1 < (k : ℝ) + 3 / 2 := by linarith
  set ψ : Pt n → ℝ := ⇑(bump (n := n) ((k : ℝ) + 1) ((k : ℝ) + 3 / 2) h1 h2)
  have hψ : IsTestU Ω ψ := bump_test h1 h2 (by push_cast; linarith)
  have hψc : Continuous ψ := hψ.1.continuous
  have hψ0 : ∀ x, 0 ≤ ψ x := fun x => ContDiffBump.nonneg' _ x
  have hψ1 : ∀ x, ψ x ≤ 1 := fun x => ContDiffBump.le_one _
  obtain ⟨Cψ, hCψ0, hCψ⟩ := bound_of_test hψ
  have hoff : ∀ x ∉ Ω, ψ x = 0 ∧ ∀ j, pdi ψ j x = 0 := fun x hx => vanish_off hψ.2.2 hx
  have hgoff : ∀ x ∉ Ω, Box.gradVec ψ x = 0 := fun x hx => by
    ext j; simp [Box.gradVec, (hoff x hx).2 j]
  set Gs : ℕ → Pt n → Vec n := fun i => D.Gp (L.φ (S.θ i))
  set ut : ℕ → Pt n → ℝ := fun i x => D.up (L.φ (S.θ i)) x - S.c i
  set R1 : Pt n → Vec n := Ω.indicator D.R
  set G1 : Pt n → Vec n := Ω.indicator L.G
  have hR1 : MemLp R1 2 volume := (memLp_indicator_iff_restrict hΩ).2 (D.R_loc _)
  have hG1 : MemLp G1 2 volume := (memLp_indicator_iff_restrict hΩ).2 (L.G_Om _)
  have hGs : ∀ i, MemLp (Gs i) 2 volume := fun i => D.memLp_Gp _
  have hTGs : ∀ i, MemLp (fun x => D.T x (Gs i x)) 2 volume := fun i => D.memLp_T (hGs i)
  have hψR : MemLp (fun x => ψ x • R1 x) 2 volume := memLp_smul_bdd hR1 hψc hψ0 hψ1
  have hψR0 : ∀ x ∉ Metric.ball (0 : Pt n) (((k + 1 : ℕ) : ℝ) + 1), ψ x • R1 x = 0 := fun x hx => by
    simp [(hoff x hx).1]
  -- the box pairs
  have pair : ∀ i, IsH1c Ω (fun x => ψ x * ut i x) (fun x => ψ x • Gs i x + ut i x • Box.gradVec ψ x) :=
    fun i => cutoff_isH1c hΩ ((S.hu i).mono hsub) hψ
  set V : ℕ → Pt n → Vec n := fun i x => ut i x • Box.gradVec ψ x
  have hψGs : ∀ i, MemLp (fun x => ψ x • Gs i x) 2 volume := fun i => memLp_smul_bdd (hGs i) hψc hψ0 hψ1
  have hV : ∀ i, MemLp (V i) 2 volume := fun i => by
    have e : V i = (fun x => ψ x • Gs i x + ut i x • Box.gradVec ψ x) - fun x => ψ x • Gs i x := by
      funext x; simp [V]
    rw [e]; exact (pair i).2.1.sub (hψGs i)
  have hgc : Continuous (Box.gradVec ψ) := Box.gradVec_continuous hψ.1
  have hφk : ∀ i, k + 1 ≤ L.φ (S.θ i) := fun i => le_trans (by omega) (L.ge_k S i)
  -- step A: the box identity
  have hA : ∀ i, ∫ x, ψ x * inner ℝ (D.T x (Gs i x)) (Gs i x) =
      (∫ x, inner ℝ (Gs i x) (ψ x • R1 x)) + ((∫ x, inner ℝ (R1 x) (V i x)) - ∫ x, inner ℝ (D.T x (Gs i x)) (V i x)) := by
    intro i
    have hEL := D.phys_EL (L.φ (S.θ i)) ((pair i).mono (Om_mono (hφk i)))
    have eR : ∫ x, inner ℝ (D.R x) (ψ x • Gs i x + ut i x • Box.gradVec ψ x) =
        ∫ x, inner ℝ (R1 x) (ψ x • Gs i x + ut i x • Box.gradVec ψ x) := by
      congr 1; funext x
      by_cases hx : x ∈ Ω
      · simp [R1, hx]
      · have h0 := ((pair i).2.2.1 x hx).2
        simp only at h0
        rw [h0]; simp
    rw [eR] at hEL
    have i1 := integrable_inner_L2 (hTGs i) (hψGs i)
    have i2 := integrable_inner_L2 (hTGs i) (hV i)
    have i3 := integrable_inner_L2 hR1 (hψGs i)
    have i4 := integrable_inner_L2 hR1 (hV i)
    have e1 : ∫ x, inner ℝ (D.T x (Gs i x)) (ψ x • Gs i x + ut i x • Box.gradVec ψ x) =
        (∫ x, inner ℝ (D.T x (Gs i x)) (ψ x • Gs i x)) + ∫ x, inner ℝ (D.T x (Gs i x)) (V i x) := by
      rw [← integral_add i1 i2]; congr 1; funext x; simp [V, inner_add_right]
    have e2 : ∫ x, inner ℝ (R1 x) (ψ x • Gs i x + ut i x • Box.gradVec ψ x) =
        (∫ x, inner ℝ (R1 x) (ψ x • Gs i x)) + ∫ x, inner ℝ (R1 x) (V i x) := by
      rw [← integral_add i3 i4]; congr 1; funext x; simp [V, inner_add_right]
    have e3 : ∫ x, ψ x * inner ℝ (D.T x (Gs i x)) (Gs i x) = ∫ x, inner ℝ (D.T x (Gs i x)) (ψ x • Gs i x) := by
      congr 1; funext x; rw [real_inner_smul_right]
    have e4 : ∫ x, inner ℝ (R1 x) (ψ x • Gs i x) = ∫ x, inner ℝ (Gs i x) (ψ x • R1 x) := by
      congr 1; funext x; rw [real_inner_smul_right, real_inner_smul_right, real_inner_comm]
    rw [e1, e2] at hEL
    rw [e3, ← e4]; linarith
  -- step B1
  have hB1 := L.G_w' S hψR hψR0
  -- step B2
  set Z : Pt n → Vec n := fun x => S.u x • Box.gradVec ψ x
  have hZ : MemLp Z 2 volume := by
    refine memLp_of_vanish hΩ ?_ fun x hx => by simp [Z, hgoff x hx]
    refine S.u_L2.of_le_mul (c := Cψ) (S.u_L2.1.smul hgc.aestronglyMeasurable)
      (Eventually.of_forall fun x => ?_)
    rw [norm_smul, mul_comm]
    exact mul_le_mul_of_nonneg_right (hCψ x).2 (norm_nonneg _)
  set b : ℕ → Pt n → ℝ := fun i x => inner ℝ (R1 x - D.T x (Gs i x)) (Box.gradVec ψ x)
  have hb : ∀ i, MemLp (b i) 2 (volume.restrict Ω) := fun i => by
    have hf := (hR1.sub (hTGs i)).restrict Ω
    refine hf.of_le_mul (c := Cψ) (hf.1.inner hgc.aestronglyMeasurable) (Eventually.of_forall fun x => ?_)
    rw [Real.norm_eq_abs]
    refine (abs_real_inner_le_norm _ _).trans ?_
    simp only [Pi.sub_apply]
    rw [mul_comm Cψ]
    exact mul_le_mul_of_nonneg_left (hCψ x).2 (norm_nonneg (R1 x - D.T x (Gs i x)))
  set I := ∫ x, ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x)
  set Mb := Cψ ^ 2 * ((2 * ∫ x, ‖R1 x‖ ^ 2) + 2 * (D.κ * I))
  have hMb : ∀ i, ∫ x in Ω, b i x ^ 2 ≤ Mb := by
    intro i
    have hn : Integrable (fun x => ‖R1 x - D.T x (Gs i x)‖ ^ 2) :=
      (hR1.sub (hTGs i)).integrable_norm_pow two_ne_zero
    have hn1 : Integrable (fun x => ‖R1 x‖ ^ 2) := hR1.integrable_norm_pow two_ne_zero
    have hn2 : Integrable (fun x => ‖D.T x (Gs i x)‖ ^ 2) := (hTGs i).integrable_norm_pow two_ne_zero
    have hE := D.energy_int (L.φ (S.θ i))
    have s1 : ∫ x in Ω, b i x ^ 2 ≤ ∫ x in Ω, Cψ ^ 2 * ‖R1 x - D.T x (Gs i x)‖ ^ 2 := by
      refine integral_mono_of_nonneg (Eventually.of_forall fun x => sq_nonneg _) (hn.const_mul _).restrict
        (Eventually.of_forall fun x => ?_)
      have := abs_real_inner_le_norm (R1 x - D.T x (Gs i x)) (Box.gradVec ψ x)
      have h3 : |b i x| ≤ Cψ * ‖R1 x - D.T x (Gs i x)‖ := this.trans (by
        rw [mul_comm Cψ]; exact mul_le_mul_of_nonneg_left (hCψ x).2 (norm_nonneg _))
      have h4 := sq_le_sq' (neg_le_of_abs_le h3) (le_of_abs_le h3)
      simpa [mul_pow] using h4
    have s2 : ∫ x in Ω, Cψ ^ 2 * ‖R1 x - D.T x (Gs i x)‖ ^ 2 ≤ ∫ x, Cψ ^ 2 * ‖R1 x - D.T x (Gs i x)‖ ^ 2 :=
      setIntegral_le_integral (hn.const_mul _) (Eventually.of_forall fun x => by positivity)
    have s3 : ∫ x, ‖R1 x - D.T x (Gs i x)‖ ^ 2 ≤ ∫ x, (2 * ‖R1 x‖ ^ 2 + 2 * ‖D.T x (Gs i x)‖ ^ 2) := by
      refine integral_mono hn ((hn1.const_mul 2).add (hn2.const_mul 2)) fun x => ?_
      have := norm_sub_le (R1 x) (D.T x (Gs i x))
      nlinarith [norm_nonneg (R1 x - D.T x (Gs i x)), norm_nonneg (R1 x), norm_nonneg (D.T x (Gs i x)),
        sq_nonneg (‖R1 x‖ - ‖D.T x (Gs i x)‖)]
    have s4 : ∫ x, ‖D.T x (Gs i x)‖ ^ 2 ≤ D.κ * I := by
      refine (integral_mono hn2 (hE.const_mul D.κ) fun x => D.T_sq_le x _).trans ?_
      rw [integral_const_mul]
      exact mul_le_mul_of_nonneg_left (D.energy_le hRw hw _) D.κ_pos.le
    rw [integral_add (hn1.const_mul 2) (hn2.const_mul 2), integral_const_mul, integral_const_mul] at s3
    have hC2 : 0 ≤ Cψ ^ 2 := sq_nonneg _
    calc ∫ x in Ω, b i x ^ 2 ≤ ∫ x, Cψ ^ 2 * ‖R1 x - D.T x (Gs i x)‖ ^ 2 := s1.trans s2
      _ = Cψ ^ 2 * ∫ x, ‖R1 x - D.T x (Gs i x)‖ ^ 2 := integral_const_mul _ _
      _ ≤ Mb := mul_le_mul_of_nonneg_left (by linarith) hC2
  have hseq : ∀ i, (∫ x, inner ℝ (R1 x) (V i x)) - ∫ x, inner ℝ (D.T x (Gs i x)) (V i x) =
      ∫ x in Ω, ut i x * b i x := by
    intro i
    rw [← integral_sub (integrable_inner_L2 hR1 (hV i)) (integrable_inner_L2 (hTGs i) (hV i)),
      setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by simp [b, hgoff x hx]]
    congr 1; funext x; simp only [V, b, real_inner_smul_right, inner_sub_left]; ring
  have hlimZ : Tendsto (fun i => ∫ x in Ω, S.u x * b i x) atTop
      (𝓝 ((∫ x, inner ℝ (R1 x) (Z x)) - ∫ x, inner ℝ (L.χ x) (Z x))) := by
    have e : ∀ i, ∫ x in Ω, S.u x * b i x = (∫ x, inner ℝ (R1 x) (Z x)) - ∫ x, inner ℝ (D.T x (Gs i x)) (Z x) := by
      intro i
      rw [← integral_sub (integrable_inner_L2 hR1 hZ) (integrable_inner_L2 (hTGs i) hZ),
        setIntegral_eq_integral_of_forall_compl_eq_zero fun x hx => by simp [b, hgoff x hx]]
      congr 1; funext x; simp only [Z, b, real_inner_smul_right, inner_sub_left]; ring
    simp only [e]
    exact tendsto_const_nhds.sub (L.χ_w' S hZ)
  have hB2 := sc_pair (μ := volume.restrict Ω) (a := ut) (fun i => ((S.hu i).mono hsub).1) S.u_L2 S.sc hb hMb hlimZ
  simp only [← hseq] at hB2
  -- step C: the limit identity
  have pinf := cutoff_isH1c hΩ (L.isH1_lim S) hψ
  have hELi := L.limit_EL pinf
  have eH : ∀ x, ψ x • L.G x + S.u x • Box.gradVec ψ x = ψ x • G1 x + Z x := fun x => by
    by_cases hx : x ∈ Ω
    · simp [G1, Z, hx]
    · simp [G1, Z, hx, (hoff x hx).1]
  have hψG1 : MemLp (fun x => ψ x • G1 x) 2 volume := memLp_smul_bdd hG1 hψc hψ0 hψ1
  have eR : ∫ x, inner ℝ (D.R x) (ψ x • L.G x + S.u x • Box.gradVec ψ x) =
      (∫ x, inner ℝ (R1 x) (ψ x • G1 x)) + ∫ x, inner ℝ (R1 x) (Z x) := by
    rw [← integral_add (integrable_inner_L2 hR1 hψG1) (integrable_inner_L2 hR1 hZ)]
    congr 1; funext x
    by_cases hx : x ∈ Ω
    · simp [R1, hx, eH x, inner_add_right]
    · simp [R1, hx, G1, Z, hgoff x hx, (hoff x hx).1]
  have eχ : ∫ x, inner ℝ (L.χ x) (ψ x • L.G x + S.u x • Box.gradVec ψ x) =
      (∫ x, inner ℝ (L.χ x) (ψ x • G1 x)) + ∫ x, inner ℝ (L.χ x) (Z x) := by
    rw [← integral_add (integrable_inner_L2 L.χ_L2 hψG1) (integrable_inner_L2 L.χ_L2 hZ)]
    congr 1; funext x; rw [eH x, inner_add_right]
  rw [eR, eχ] at hELi
  have eRG : ∫ x, inner ℝ (R1 x) (ψ x • G1 x) = ∫ x, inner ℝ (L.G x) (ψ x • R1 x) := by
    congr 1; funext x
    by_cases hx : x ∈ Ω
    · simp [R1, G1, hx, real_inner_smul_right, real_inner_comm]
    · simp [R1, G1, hx]
  have hlim : Tendsto (fun i => ∫ x, ψ x * inner ℝ (D.T x (Gs i x)) (Gs i x)) atTop
      (𝓝 (∫ x, ψ x * inner ℝ (L.χ x) (G1 x))) := by
    simp only [hA]
    have e5 : ∫ x, ψ x * inner ℝ (L.χ x) (G1 x) =
        (∫ x, inner ℝ (L.G x) (ψ x • R1 x)) + ((∫ x, inner ℝ (R1 x) (Z x)) - ∫ x, inner ℝ (L.χ x) (Z x)) := by
      have : ∫ x, ψ x * inner ℝ (L.χ x) (G1 x) = ∫ x, inner ℝ (L.χ x) (ψ x • G1 x) := by
        congr 1; funext x; rw [real_inner_smul_right]
      rw [this, ← eRG]; linarith
    rw [e5]
    exact hB1.add hB2
  -- step D: Minty
  have hw' : ∀ z : Pt n → Vec n, MemLp z 2 volume → (∀ x ∉ Metric.ball (0 : Pt n) (((k + 1 : ℕ) : ℝ) + 1), z x = 0) →
      Tendsto (fun i => ∫ x, inner ℝ (Gs i x) (z x)) atTop (𝓝 (∫ x, inner ℝ (G1 x) (z x))) := by
    intro z hz h0
    have e : ∫ x, inner ℝ (L.G x) (z x) = ∫ x, inner ℝ (G1 x) (z x) := by
      congr 1; funext x
      by_cases hx : x ∈ Ω
      · simp [G1, hx]
      · simp [G1, hx, h0 x hx]
    rw [← e]; exact L.G_w' S hz h0
  have hm := D.minty_weighted hψc hψ0 hψ1 (r := ((k + 1 : ℕ) : ℝ) + 1) (fun x hx => (hoff x hx).1) hG1 L.χ_L2
    hGs hw' (fun z hz => L.χ_w' S hz) hlim
  filter_upwards [hm] with x hx hxk
  have hψx : ψ x = 1 := by
    refine ContDiffBump.one_of_mem_closedBall _ ?_
    exact Metric.ball_subset_closedBall hxk
  have hxΩ : x ∈ Ω := Om_mono (by omega) hxk
  have := hx (by rw [hψx]; exact one_ne_zero)
  simpa [G1, hxΩ] using this

end Lim


/-! ## Stage F: weak local existence, modulo Poincare-Wirtinger -/

/-- the named Prop for the decay step (the A6 class for the weak local solution; research-level, no locator).
Stated only; no theorem of this file assumes it. -/
def DeepMONDDecay (D : Data n) (G : Pt n → Vec n) : Prop :=
  ∃ u : Pt n → ℝ, ContDiff ℝ 1 u ∧ (Box.gradVec u =ᵐ[volume] G) ∧
    Tendsto u (Filter.cocompact (Pt n)) (𝓝 0) ∧
    ∃ C ε r0 : ℝ, 0 < ε ∧ ∀ x : Pt n, r0 ≤ ‖x‖ → |u x| * ‖D.T x (G x)‖ ≤ C * ‖x‖ ^ (-(2 + ε))

theorem test_in_Om {φ : Pt n → ℝ} (hc : HasCompactSupport φ) : ∃ k : ℕ, tsupport φ ⊆ Om k := by
  obtain ⟨r, hr⟩ := (Metric.isBounded_iff_subset_ball (0 : Pt n)).1 hc.isCompact.isBounded
  obtain ⟨k, hk⟩ := exists_nat_gt r
  exact ⟨k, hr.trans (Metric.ball_subset_ball (by linarith))⟩

/-- L2 `exists_weak_local`: S2b EXISTENCE (weak, local) MODULO PoincareWirtinger.
`D.T x p = kappa (gB(g x + p) - gB(g x))` (`Data.T_eq`). -/
theorem exists_weak_local (hPW : PoincareWirtinger n) (D : Data n)
    (hRw : Integrable (fun x => ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x)))
    (hw : ∀ᵐ x, 0 < wt D.κ D.K.a0 (D.g x)) :
    ∃ G : Pt n → Vec n, (∀ k, MemLp G 2 (volume.restrict (Om k))) ∧
      (∀ k, ∃ u : Pt n → ℝ, IsH1 (Om k) u G) ∧
      ∀ φ : Pt n → ℝ, ContDiff ℝ 1 φ → HasCompactSupport φ →
        Integrable (fun x => inner ℝ (D.T x (G x)) (Box.gradVec φ x)) ∧
        ∫ x, inner ℝ (D.T x (G x)) (Box.gradVec φ x) = ∫ x, inner ℝ (D.R x) (Box.gradVec φ x) := by
  obtain ⟨L⟩ := D.exists_lim hRw hw
  have hS : ∀ k, Strong D L k := fun k => (exists_strong hPW D hRw hw L k).some
  have hall : ∀ᵐ x, D.T x (L.G x) = L.χ x := by
    have h := ae_all_iff.2 fun k => L.minty_cube hRw hw (hS k)
    filter_upwards [h] with x hx
    obtain ⟨k, hk⟩ := exists_nat_gt ‖x‖
    exact hx k (by
      show x ∈ Metric.ball 0 ((k : ℝ) + 1)
      rw [Metric.mem_ball, dist_zero_right]; linarith)
  refine ⟨L.G, fun k => L.G_Om k, fun k => ⟨(hS k).u, (L.isH1_lim (hS k)).mono (Om_mono (by omega))⟩,
    fun φ hφ hc => ?_⟩
  obtain ⟨k, hk⟩ := test_in_Om hc
  have hp := isH1c_test hφ hc hk
  have hae : (fun x => inner ℝ (D.T x (L.G x)) (Box.gradVec φ x)) =ᵐ[volume]
      fun x => inner ℝ (L.χ x) (Box.gradVec φ x) := by
    filter_upwards [hall] with x hx; rw [hx]
  refine ⟨(integrable_inner_L2 L.χ_L2 hp.2.1).congr hae.symm, ?_⟩
  rw [integral_congr_ae hae]
  exact L.limit_EL hp


/-- non-vacuity: a Data with a non-zero source meets every hypothesis of `exists_weak_local` except the named Prop -/
theorem witness : ∃ D : Data n, (∃ x, D.R x ≠ 0) ∧
    Integrable (fun x => ‖D.R x‖ ^ 2 / wt D.κ D.K.a0 (D.g x)) ∧ ∀ᵐ x, 0 < wt D.κ D.K.a0 (D.g x) := by
  set v : Vec n := EuclideanSpace.single 0 (1 : ℝ)
  have hv : ‖v‖ = 1 := by simp [v]
  set φ : ContDiffBump (0 : Pt n) := ⟨1, 2, one_pos, one_lt_two⟩
  have hφc : Continuous (fun x => φ x • v) := φ.continuous.smul continuous_const
  have hφs : HasCompactSupport (fun x => φ x • v) := φ.hasCompactSupport.smul_right
  let D : Data n := ⟨⟨1, 1, one_pos, one_pos⟩, fun _ => v, fun x => φ x • v, continuous_const,
    fun k => hφc.memLp_of_hasCompactSupport hφs⟩
  have hwt : 0 < wt D.κ D.K.a0 v := by
    have := D.κ_pos
    simp only [wt, hv]
    have : D.K.a0 = 1 := rfl
    rw [this]; norm_num; positivity
  refine ⟨D, ⟨0, ?_⟩, ?_, Eventually.of_forall fun _ => hwt⟩
  · show φ 0 • v ≠ 0
    rw [φ.one_of_mem_closedBall (Metric.mem_closedBall_self (by norm_num)), one_smul]
    intro h; rw [h, norm_zero] at hv; exact zero_ne_one hv
  · have hc : Continuous (fun x => ‖φ x • v‖ ^ 2 / wt D.κ D.K.a0 v) :=
      ((hφc.norm.pow 2).div_const _)
    have hs : HasCompactSupport (fun x => ‖φ x • v‖ ^ 2 / wt D.κ D.K.a0 v) :=
      HasCompactSupport.intro' hφs (isClosed_tsupport _) fun x hx => by
        simp [image_eq_zero_of_notMem_tsupport hx]
    exact hc.integrable_of_hasCompactSupport hs

end SOB1.GL
