import FEX6_Statement
import FEX5_Main

/-! FEX6 part B: the flux of every solution settles to a constant around every point, with one constant for all laws, bodies, solutions and places (`unitDecay`),
and so bodies with edges and jumps have a C^1 potential too (`edges`). FEX5 did this for continuous densities; continuity was used only for "bounded and square integrable". -/
noncomputable section
open MeasureTheory Metric Filter Topology
open scoped ContDiff NNReal
namespace FEX6.B
open Astra63.Gap (Space)
open FEX1 (Test Potential Solves)
open FEX5 (H1 SolvesOn)

section reg
open FEX5.L2
/-- near any solution on a ball there is a solution of the equation with a little extra stiffness: FEX5's L2 for a square integrable density -/
lemma regularised (K : SOB1.Coef) {f u : Space → ℝ} {g : Space → Space} (mf : MemLp f 2 volume) (hu : Potential u g) (hg : Solves K f g)
    (R η : ℝ) (hR : 0 < R) (hη : 0 < η) : ∃ (ε : ℝ) (w : Space → ℝ) (G : Space → Space) (F : Space → ℝ), 0 < ε ∧ H1 w G ∧ MemLp F 2 volume ∧ SolvesOn K ε (ball 0 R) G F ∧
    (∫ x in ball (0 : Space) R, ‖K.Df (G x) + ε • G x - K.Df (g x)‖ ^ 2) ≤ η ∧ (∫ x in ball (0 : Space) R, (F x - f x) ^ 2) ≤ η := by
  have hd := dd_pos K
  obtain ⟨C0, hC0, hcut⟩ := FEX2.U.cutoff
  obtain ⟨χ, tχ, c0, c1, cin, gin, gle, out⟩ := hcut R hR
  have hv := cut_h1 hu tχ c0 c1 gle out
  set v := fun x => χ x * u x with hvd
  set Gv := fun x => χ x • g x + u x • gradient χ x with hGd
  have Gin : ∀ x ∈ ball (0 : Space) R, Gv x = g x := fun x hx => by
    change χ x • g x + u x • gradient χ x = g x
    rw [cin x hx, gin x hx]; simp
  set z : HH := pr hv.mem_w.toLp hv.mem_G.toLp with hz
  have zM : z ∈ MM := mem_of_h1 hv
  have z1 : z.fst =ᵐ[volume] v := MemLp.coeFn_toLp hv.mem_w
  have z2 : z.snd =ᵐ[volume] Gv := MemLp.coeFn_toLp hv.mem_G
  set B := (2 * dd K + 2) * ‖z.snd‖ ^ 2 with hB
  have B0 : 0 ≤ B := by positivity
  have hB1 : ‖z.snd‖ ^ 2 ≤ B := by nlinarith [mul_nonneg hd.le (sq_nonneg ‖z.snd‖), sq_nonneg ‖z.snd‖]
  set ε := min 1 (η / (B + 1)) with hε
  have ε0 : 0 < ε := by positivity
  have εB : ε * B ≤ η := by
    have h1 : ε ≤ η / (B + 1) := min_le_right _ _
    rw [le_div_iff₀ (by positivity)] at h1
    linarith
  obtain ⟨x, xM, eqn, b1, b2⟩ := solve K ε0 (min_le_left _ _) z zM
  have hx := h1_of_mem xM
  -- the two differences as functions
  have d1 : (x.fst - z.fst : LR) =ᵐ[volume] fun y => x.fst y - v y := by
    filter_upwards [Lp.coeFn_sub x.fst z.fst, z1] with y h1 h2
    rw [h1, Pi.sub_apply, h2]
  have d2 : (DL K x.snd + ε • x.snd - DL K z.snd : LV) =ᵐ[volume] fun y => K.Df (x.snd y) + ε • x.snd y - K.Df (Gv y) := by
    filter_upwards [Lp.coeFn_sub (DL K x.snd + ε • x.snd) (DL K z.snd), Lp.coeFn_add (DL K x.snd) (ε • x.snd), Lp.coeFn_smul ε x.snd,
      DL_ae K x.snd, DL_ae K z.snd, z2] with y h1 h2 h3 h4 h5 h6
    rw [h1, Pi.sub_apply, h2, Pi.add_apply, h3, Pi.smul_apply, h4, h5, h6]
  have m1 : MemLp (fun y => x.fst y - v y) 2 volume := (memLp_congr_ae d1).1 (Lp.memLp _)
  have m2 : MemLp (fun y => K.Df (x.snd y) + ε • x.snd y - K.Df (Gv y)) 2 volume := (memLp_congr_ae d2).1 (Lp.memLp _)
  have m3 : MemLp (fun y => K.Df (Gv y)) 2 volume := (flux_lipW K).comp_memLp (Df_zero K) hv.mem_G
  have n1 := norm_int _ d1
  have n2 := norm_int _ d2
  refine ⟨ε, x.fst, x.snd, fun y => f y + (x.fst y - v y), ε0, hx, mf.add m1, ?_, ?_, ?_⟩
  · intro φ t ht
    have mp := test_mem t
    have h := eqn _ (test_in t)
    change inner ℝ (x.fst - z.fst) mp.1.toLp + inner ℝ (DL K x.snd + ε • x.snd - DL K z.snd) mp.2.toLp = 0 at h
    rw [inner_int _ _ d1 (MemLp.coeFn_toLp mp.1), inner_int _ _ d2 (MemLp.coeFn_toLp mp.2)] at h
    have s := (hg φ t).2
    have e : ∀ y, inner ℝ (K.Df (Gv y)) (gradient φ y) = inner ℝ (K.Df (g y)) (gradient φ y) := fun y => by
      by_cases hy : y ∈ ball (0 : Space) R
      · rw [Gin y hy]
      · have h0 : fderiv ℝ φ y = 0 := by
          by_contra h0
          exact hy (ht (support_fderiv_subset ℝ h0))
        have : gradient φ y = 0 := by simp [gradient, h0]
        rw [this, inner_zero_right, inner_zero_right]
    have i1 : Integrable (fun y => inner ℝ (K.Df (x.snd y) + ε • x.snd y - K.Df (Gv y)) (gradient φ y)) volume := inner_integrable m2 mp.2
    have i2 : Integrable (fun y => inner ℝ (K.Df (Gv y)) (gradient φ y)) volume := inner_integrable m3 mp.2
    have i3 : Integrable (fun y => (x.fst y - v y) * φ y) volume := m1.integrable_mul mp.1
    have i4 : Integrable (fun y => f y * φ y) volume := mf.integrable_mul mp.1
    have e1 : (∫ y, inner ℝ (K.Df (x.snd y) + ε • x.snd y) (gradient φ y)) =
        (∫ y, inner ℝ (K.Df (x.snd y) + ε • x.snd y - K.Df (Gv y)) (gradient φ y)) + ∫ y, inner ℝ (K.Df (Gv y)) (gradient φ y) := by
      rw [← integral_add i1 i2]
      refine integral_congr_ae (Eventually.of_forall fun y => ?_)
      change _ = inner ℝ _ _ + inner ℝ _ _
      rw [← inner_add_left, sub_add_cancel]
    have e2 : (∫ y, inner ℝ (x.fst y - v y) (φ y)) = ∫ y, (x.fst y - v y) * φ y :=
      integral_congr_ae (Eventually.of_forall fun y => by simp [mul_comm])
    have e3 : (∫ y, (f y + (x.fst y - v y)) * φ y) = (∫ y, f y * φ y) + ∫ y, (x.fst y - v y) * φ y := by
      rw [← integral_add i4 i3]
      exact integral_congr_ae (Eventually.of_forall fun y => by simp only [add_mul])
    rw [e1, e3, integral_congr_ae (Eventually.of_forall e), s]
    rw [e2] at h
    linarith
  · have h1 : (∫ y in ball (0 : Space) R, ‖K.Df (x.snd y) + ε • x.snd y - K.Df (g y)‖ ^ 2) =
        ∫ y in ball (0 : Space) R, ‖K.Df (x.snd y) + ε • x.snd y - K.Df (Gv y)‖ ^ 2 :=
      setIntegral_congr_fun measurableSet_ball fun y hy => by simp only [Gin y hy]
    rw [h1]
    refine (setIntegral_le_integral ((memLp_two_iff_integrable_sq_norm m2.1).1 m2) (Eventually.of_forall fun y => sq_nonneg _)).trans ?_
    rw [← n2]; exact b2.trans εB
  · have h1 : ∀ y, (f y + (x.fst y - v y) - f y) ^ 2 = ‖x.fst y - v y‖ ^ 2 := fun y => by simp
    simp only [h1]
    refine (setIntegral_le_integral ((memLp_two_iff_integrable_sq_norm m1.1).1 m1) (Eventually.of_forall fun y => sq_nonneg _)).trans ?_
    rw [← n1]; exact (b1.trans (mul_le_mul_of_nonneg_left hB1 ε0.le)).trans εB
end reg

/-- a body is square integrable -/
lemma body_mem {f : Space → ℝ} (h : Body f) : MemLp f 2 volume := by
  obtain ⟨h1, h2, m, h3⟩ := h
  have h4 : MemLp f 2 (volume.restrict (tsupport f)) := by
    have : IsFiniteMeasure (volume.restrict (tsupport f)) := ⟨by rw [Measure.restrict_apply_univ]; exact h2.isCompact.measure_lt_top⟩
    exact MemLp.of_bound h1.aestronglyMeasurable m (Eventually.of_forall fun x => by rw [Real.norm_eq_abs]; exact h3 x)
  have h5 := (memLp_indicator_iff_restrict (isClosed_tsupport f).measurableSet).2 h4
  rwa [Set.indicator_eq_self.2 (subset_tsupport f)] at h5

/-- the size of the flux with a little extra stiffness -/
lemma flux_le (K : SOB1.Coef) {ε : ℝ} (h0 : 0 ≤ ε) (w : Space) : ‖K.Df w + ε • w‖ ^ 2 ≤ (2 * K.c / K.a0 ^ 2 + ε) ^ 2 * ‖w‖ ^ 2 := by
  have ha := K.a0_pos
  have hcp := K.c_pos
  have h1 : ‖K.Df w + ε • w‖ ≤ (2 * K.c / K.a0 ^ 2 + ε) * ‖w‖ := by
    refine (norm_add_le _ _).trans ?_
    rw [FEX2.U.Df_eq, norm_smul, norm_smul, Real.norm_of_nonneg (mul_nonneg (by positivity) (FEX2.U.mu_nn ha (norm_nonneg _))), Real.norm_of_nonneg h0, add_mul]
    exact add_le_add (mul_le_mul_of_nonneg_right (mul_le_of_le_one_right (by positivity) (FEX2.U.mu_le_one ha (norm_nonneg _))) (norm_nonneg _)) le_rfl
  rw [← mul_pow]
  exact pow_le_pow_left₀ (norm_nonneg _) h1 2

/-- the flux is square integrable on every ball -/
lemma flux_sq (K : SOB1.Coef) {u : Space → ℝ} {g : Space → Space} (hu : Potential u g) (S : ℝ) : IntegrableOn (fun x => ‖K.Df (g x)‖ ^ 2) (ball 0 S) volume := by
  refine Integrable.mono' ((hu.sq_g S).const_mul ((2 * K.c / K.a0 ^ 2 + 0) ^ 2)) ((K.Df_continuous.comp_aestronglyMeasurable hu.meas_g).norm.pow 2).restrict
    (Eventually.of_forall fun x => ?_)
  rw [Real.norm_of_nonneg (by positivity)]
  simpa using flux_le K le_rfl (g x)

/-- a ball around z sits in a ball around the origin -/
lemma ball_in (z : Space) {s t : ℝ} (h : ‖z‖ + s ≤ t) : ball z s ⊆ ball 0 t := fun x hx => by
  rw [mem_ball, dist_eq_norm] at hx
  rw [mem_ball_zero_iff]
  have := norm_add_le (x - z) z
  rw [sub_add_cancel] at this
  linarith

/-- the volume of a ball does not depend on its centre -/
lemma vol4 (z : Space) : volume.real (ball z 4) = volume.real (ball (0 : Space) 4) := by
  rw [measureReal_def, measureReal_def, Measure.addHaar_ball_center]

end FEX6.B

open Astra63.Gap (Space)

open FEX6.B FEX5.L4 in
/-- B1. the flux settles to a constant around every point, with one constant for all laws, bodies, solutions and places -/
theorem FEX6.unitDecay : FEX6.UnitDecay := by
  obtain ⟨A, A0, hA⟩ := decay (FEX5.radialFlux (FEX5.radialFluxSmooth FEX5.sphereGap) FEX5.smoothPair) FEX5.fluxIdentity
  obtain ⟨B, B0, hB⟩ := FEX5.ballPoincare
  set vo := volume.real (ball (0 : Space) 4) with hvo
  have vo0 : 0 ≤ vo := measureReal_nonneg
  refine ⟨2 + 2 * (B * (A * (7 + 2 * vo))), by positivity, fun K f u g m z hf hu hs hm r r0 r1 => ?_⟩
  have m0 : 0 ≤ m := (abs_nonneg _).trans (hm z (mem_ball_self (by norm_num)))
  have mf := body_mem hf
  have mv : AEStronglyMeasurable (fun x => K.Df (g x)) volume := K.Df_continuous.comp_aestronglyMeasurable hu.meas_g
  have hS4 : ball z 4 ⊆ ball 0 (‖z‖ + 4) := ball_in z le_rfl
  have hS5 : ball z 4 ⊆ ball 0 (‖z‖ + 5) := ball_in z (by linarith)
  have iv : IntegrableOn (fun x => ‖K.Df (g x)‖ ^ 2) (ball z 4) volume := (flux_sq K hu _).mono_set hS4
  have hzr : ball z r ⊆ ball z 4 := ball_subset_ball (by linarith)
  set a := ∫ x in ball z 4, ‖K.Df (g x)‖ ^ 2 with hav
  have a0 : 0 ≤ a := integral_nonneg fun x => by positivity
  have e0 : 0 < r ^ (25 / 8 : ℝ) := by positivity
  have q0 : 0 < r ^ (9 / 8 : ℝ) := by positivity
  have e1 : r ^ (25 / 8 : ℝ) ≤ 1 := Real.rpow_le_one r0.le r1 (by norm_num)
  have e2 : r ^ (25 / 8 : ℝ) ≤ r ^ (9 / 8 : ℝ) := Real.rpow_le_rpow_of_exponent_ge r0 r1 (by norm_num)
  have e3 : r ^ 2 * r ^ (9 / 8 : ℝ) = r ^ (25 / 8 : ℝ) := by rw [← Real.rpow_natCast, ← Real.rpow_add r0]; norm_num
  rcases (show 0 ≤ m ^ 2 + a by positivity).eq_or_lt with hN | hN
  · -- no matter and no flux on the large ball: the constant is 0
    refine ⟨0, ?_⟩
    simp only [sub_zero]
    rw [← hN, mul_zero]
    have := setIntegral_mono_set iv (Eventually.of_forall fun x => by positivity) hzr.eventuallyLE
    nlinarith [sq_nonneg m]
  set N := m ^ 2 + a with hNd
  have η0 : 0 < r ^ (25 / 8 : ℝ) * N := by positivity
  have ηN : r ^ (25 / 8 : ℝ) * N ≤ N := mul_le_of_le_one_left hN.le e1
  obtain ⟨ε, w, G, F, h0, h1, h2, h3, h4, h5⟩ := regularised K mf hu hs (‖z‖ + 5) (r ^ (25 / 8 : ℝ) * N) (by positivity) η0
  obtain ⟨P, hS', hG⟩ := FEX5.secondDerivatives FEX5.stiffnessAlgebra FEX5.smoothPair K ε (‖z‖ + 5) w G F h0 h1 h2 h3 (‖z‖ + 4) (by positivity) (by linarith)
  have hS : FEX5.SobolevOn (ball z 4) (fun x => K.Df (G x) + ε • G x) P :=
    ⟨hS'.memV.mono_measure (Measure.restrict_mono hS4 le_rfl), fun i => (hS'.memP i).mono_measure (Measure.restrict_mono hS4 le_rfl),
      fun φ t ht => hS'.weak φ t (ht.trans hS4)⟩
  have mV : AEStronglyMeasurable (fun x => K.Df (G x) + ε • G x) volume :=
    (K.Df_continuous.comp_aestronglyMeasurable h1.mem_G.1).add (h1.mem_G.1.const_smul ε)
  have iG : Integrable (fun x => ‖G x‖ ^ 2) volume := h1.mem_G.integrable_norm_pow (by norm_num)
  have iV : Integrable (fun x => ‖K.Df (G x) + ε • G x‖ ^ 2) volume := by
    refine (iG.const_mul ((2 * K.c / K.a0 ^ 2 + ε) ^ 2)).mono' (mV.norm.pow 2) (Eventually.of_forall fun x => ?_)
    rw [Real.norm_of_nonneg (by positivity)]
    exact flux_le K h0.le (G x)
  have iF : Integrable (fun x => ‖F x‖ ^ 2) volume := h2.integrable_norm_pow (by norm_num)
  have if' : Integrable (fun x => ‖f x‖ ^ 2) volume := mf.integrable_norm_pow (by norm_num)
  have iVd : IntegrableOn (fun x => ‖K.Df (G x) + ε • G x - K.Df (g x)‖ ^ 2) (ball 0 (‖z‖ + 5)) volume := FEX2.U.sq_sub mV mv iV.integrableOn (flux_sq K hu _)
  have iFd : IntegrableOn (fun x => ‖F x - f x‖ ^ 2) (ball 0 (‖z‖ + 5)) volume := FEX2.U.sq_sub h2.1 mf.1 iF.integrableOn if'.integrableOn
  have nn : ∀ (x : Space), ‖F x - f x‖ ^ 2 = (F x - f x) ^ 2 := fun x => by rw [Real.norm_eq_abs, sq_abs]
  have nF : ∀ (x : Space), ‖F x‖ ^ 2 = F x ^ 2 := fun x => by rw [Real.norm_eq_abs, sq_abs]
  have dV : (∫ x in ball z 4, ‖K.Df (G x) + ε • G x - K.Df (g x)‖ ^ 2) ≤ r ^ (25 / 8 : ℝ) * N :=
    (setIntegral_mono_set iVd (Eventually.of_forall fun x => by positivity) hS5.eventuallyLE).trans h4
  have dF : (∫ x in ball z 4, ‖F x - f x‖ ^ 2) ≤ r ^ (25 / 8 : ℝ) * N := by
    refine (setIntegral_mono_set iFd (Eventually.of_forall fun x => by positivity) hS5.eventuallyLE).trans ?_
    simp only [nn]; exact h5
  have sV := (sq_two iv (iVd.mono_set hS5) mV.restrict).2
  have sF := (sq_two if'.integrableOn (iFd.mono_set hS5) h2.1.restrict).2
  -- the matter on the large ball
  have sf : (∫ x in ball z 4, ‖f x‖ ^ 2) ≤ vo * m ^ 2 := by
    have cm : IntegrableOn (fun _ : Space => m ^ 2) (ball z 4) volume := integrableOn_const (by exact measure_ball_lt_top.ne)
    have := setIntegral_mono_on if'.integrableOn cm measurableSet_ball
      (fun x hx => (pow_le_pow_left₀ (norm_nonneg _) (by rw [Real.norm_eq_abs]; exact hm x hx) 2 : ‖f x‖ ^ 2 ≤ m ^ 2))
    rwa [setIntegral_const, smul_eq_mul, vol4 z] at this
  -- only the density near z enters
  have fi : ∀ x ∈ ball z 4, (ball z 4).indicator f x = f x := fun x hx => Set.indicator_of_mem hx _
  have ff : ∀ x, |(ball z 4).indicator f x| ≤ m := fun x => by
    by_cases hx : x ∈ ball z 4
    · rw [fi x hx]; exact hm x hx
    · rw [Set.indicator_of_notMem hx, abs_zero]; exact m0
  have iFi : IntegrableOn (fun x => (F x - (ball z 4).indicator f x) ^ 2) (ball z 4) volume :=
    (iFd.mono_set hS5).congr_fun (fun x hx => by simp only [fi x hx, nn]) measurableSet_ball
  have eFi : (∫ x in ball z 4, (F x - (ball z 4).indicator f x) ^ 2) = ∫ x in ball z 4, ‖F x - f x‖ ^ 2 :=
    setIntegral_congr_fun measurableSet_ball fun x hx => by simp only [fi x hx, nn]
  have k1 := hA (ball z 4) _ P F ((ball z 4).indicator f) m z r isOpen_ball hS h2.1 (by simpa only [nF] using iF.integrableOn) iFi ff
    (hG.mono fun x hx h => hx (hS4 h)) (closedBall_subset_ball (by norm_num)) r0 r1
  rw [eFi] at k1
  simp only [nF] at sF
  rw [← hav] at sV
  obtain ⟨c, hc⟩ := hB _ _ P isOpen_ball hS z r r0 (closedBall_subset_ball (by linarith))
  refine ⟨c, ?_⟩
  have k2 : (∫ x in ball z r, FEX5.hs (P x)) ≤ A * (7 + 2 * vo) * N * r ^ (9 / 8 : ℝ) := by
    refine k1.trans ?_
    rw [mul_assoc, mul_assoc]
    refine mul_le_mul_of_nonneg_left ?_ A0
    have t1 : m ^ 2 + (∫ x in ball z 4, ‖K.Df (G x) + ε • G x‖ ^ 2) + (∫ x in ball z 4, F x ^ 2) ≤ (6 + 2 * vo) * N := by
      have : 0 ≤ vo * a := by positivity
      have : vo * N = vo * m ^ 2 + vo * a := by rw [hNd]; ring
      have : N = m ^ 2 + a := hNd
      nlinarith [sq_nonneg m]
    have t2 := mul_le_mul_of_nonneg_left t1 q0.le
    have t3 := mul_le_mul_of_nonneg_right e2 hN.le
    linarith
  have k3 : (∫ x in ball z r, ‖K.Df (G x) + ε • G x - c‖ ^ 2) ≤ B * (A * (7 + 2 * vo)) * (r ^ (25 / 8 : ℝ) * N) := by
    refine hc.trans ((mul_le_mul_of_nonneg_left k2 (by positivity)).trans (le_of_eq ?_))
    rw [← e3]; ring
  have cc : IntegrableOn (fun _ : Space => ‖c‖ ^ 2) (ball z r) volume := integrableOn_const (by exact measure_ball_lt_top.ne)
  have j1 : IntegrableOn (fun x => ‖K.Df (G x) + ε • G x - c‖ ^ 2) (ball z r) volume := FEX2.U.sq_sub mV aestronglyMeasurable_const iV.integrableOn cc
  have j2 : IntegrableOn (fun x => ‖(K.Df (g x) - c) - (K.Df (G x) + ε • G x - c)‖ ^ 2) (ball z r) volume := by
    refine ((iVd.mono_set hS5).mono_set hzr).congr_fun (fun x _ => ?_) measurableSet_ball
    simp only [sub_sub_sub_cancel_right]; rw [norm_sub_rev]
  have k4 := (sq_two j1 j2 (mv.sub aestronglyMeasurable_const).restrict).2
  have k5 : (∫ x in ball z r, ‖(K.Df (g x) - c) - (K.Df (G x) + ε • G x - c)‖ ^ 2) ≤ r ^ (25 / 8 : ℝ) * N := by
    refine le_trans (le_of_eq ?_) ((setIntegral_mono_set (iVd.mono_set hS5) (Eventually.of_forall fun x => by positivity) hzr.eventuallyLE).trans dV)
    refine setIntegral_congr_fun measurableSet_ball fun x _ => ?_
    simp only [sub_sub_sub_cancel_right]; rw [norm_sub_rev]
  have k6 : (2 + 2 * (B * (A * (7 + 2 * vo)))) * r ^ (25 / 8 : ℝ) * N = 2 * (B * (A * (7 + 2 * vo)) * (r ^ (25 / 8 : ℝ) * N)) + 2 * (r ^ (25 / 8 : ℝ) * N) := by ring
  rw [k6]
  linarith

open FEX6.B in
/-- target 1: edges and jumps are allowed, every weak solution on all of space has a C^1 potential whose gradient is the field -/
theorem FEX6.edges (hU : FEX6.UnitDecay) (K : SOB1.Coef) : FEX6.Edges K := by
  intro f u g hf hu hs
  obtain ⟨C, C0, hC⟩ := hU
  obtain ⟨m, hm⟩ := hf.2.2
  obtain ⟨W, W1, W2⟩ := FEX5.continuousVersion (fun x => K.Df (g x)) (K.Df_continuous.comp_aestronglyMeasurable hu.meas_g) (flux_sq K hu) (fun R _ => by
    have a0 : 0 ≤ ∫ x in ball (0 : Space) (R + 4), ‖K.Df (g x)‖ ^ 2 := integral_nonneg fun x => by positivity
    refine ⟨C * (m ^ 2 + ∫ x in ball (0 : Space) (R + 4), ‖K.Df (g x)‖ ^ 2), by positivity, fun z hz r r0 r1 => ?_⟩
    obtain ⟨c, hc⟩ := hC K f u g m z hf hu hs (fun x _ => hm x) r r0 r1
    refine ⟨c, hc.trans ?_⟩
    rw [mem_ball_zero_iff] at hz
    have h1 := setIntegral_mono_set (flux_sq K hu (R + 4)) (Eventually.of_forall fun x => by positivity) (ball_in z (s := 4) (t := R + 4) (by linarith)).eventuallyLE
    have e0 : 0 < r ^ (25 / 8 : ℝ) := by positivity
    have h2 := mul_le_mul_of_nonneg_left (add_le_add (le_refl (m ^ 2)) h1) (mul_pos C0 e0).le
    refine h2.trans (le_of_eq (by ring)))
  obtain ⟨B, B1, B2⟩ := FEX5.readBack K
  obtain ⟨φ, p1, p2, p3⟩ := FEX5.classicalPotential u g (fun x => B (W x)) hu (B1.comp W1) (W2.mono fun x hx => by simp only [hx, B2])
  refine ⟨φ, p1, p2, ?_⟩
  filter_upwards [W2] with x h3
  rw [p3 x, h3, B2]

#print axioms FEX6.unitDecay
#print axioms FEX6.edges
