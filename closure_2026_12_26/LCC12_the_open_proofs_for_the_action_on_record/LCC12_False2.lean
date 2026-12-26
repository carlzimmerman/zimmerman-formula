import LCC12_Helper
import LCC12_Slow
import LCC12_Expand
import LCC1_False
import LCC3_False
/-! F2, F3 and F4 are false. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff RealInnerProductSpace
namespace LCC12
open LCC1 LCC2 LCC3

/-! ### F2: a helper that runs outwards everywhere, in flat space -/
lemma vent_out (x : Space) : vent (fun x : Space => x) x = 3 := by
  unfold vent
  have : ∀ i : Fin 3, fderiv ℝ (fun z : Space => z i) x (EuclideanSpace.single i 1) = 1 := fun i => by
    have : (fun z : Space => z i) = (EuclideanSpace.proj i : Space →L[ℝ] ℝ) := rfl
    rw [this, ContinuousLinearMap.fderiv]; simp
  simp [this]

lemma vent_none {V : Space → Space} (hV : Par.Test V) : ∫ x, vent V x = 0 := by
  have n := fun i : Fin 3 => no_net_slope (F := fun x => V x i) (coord_cd (hV.1.of_le (show (1 : WithTop ℕ∞) ≤ ∞ by norm_cast)) i) (hV.2.comp_left (g := fun v : Space => v i) rfl) (EuclideanSpace.single i 1)
  unfold vent
  rw [integral_finset_sum _ fun i _ => (n i).1]
  exact Finset.sum_eq_zero fun i _ => (n i).2

theorem not_f2 : ¬ F2 := fun h => by
  have s0 : ∀ i : Fin 3, eta 0 i.succ = 0 := fun i => by rw [eta_apply, if_neg (Fin.succ_ne_zero i).symm]
  have sy : eta.IsSymm := Matrix.isSymm_diagonal _
  have d0 : eta.det < 0 := by rw [eta_det]; norm_num
  have H := h LCC1.ex ⟨0, 0, 0, 0⟩ 0 (fun _ => 0) (fun _ => 0) (fun _ => 0) (fun x => x) ⟨fun _ => eta, fun _ => 0, fun _ => 0, id⟩ (fun _ => sy) (fun _ _ => contDiff_const) (fun _ => d0) (fun _ => eta_neg)
    (fun _ => s0) ⟨1, one_pos, fun _ => eta_vol.ge⟩ contDiff_id (fun V hV => ?_) 0
  · rw [vent_out] at H; norm_num at H
  · have L := helper_line (c := LCC1.ex) (n := ⟨0, 0, 0, 0⟩) (mu := 0) (rb := fun _ => 0) (rc := fun _ => 0) (u := fun _ => 0) (l := fun x => x) (F := ⟨fun _ => eta, fun _ => 0, fun _ => 0, id⟩) (fun _ => sy) (fun _ _ => contDiff_const) (fun _ => d0) (fun _ => eta_neg)
      (fun _ => s0) contDiff_id hV
    have z : ∫ x, vent (fun x : Space => x) x / vol eta * vent V x = 0 := by simp only [vent_out]; rw [integral_const_mul, vent_none hV, mul_zero]
    exact L.congr_deriv (by rw [z, mul_zero])

/-! ### F3: the body of E6 (b), and calm charge beside its centre -/
theorem not_f3 : ¬ F3 := fun h => by
  have h1 : LCC1.ex.D0 < 1 := by norm_num [LCC1.ex]
  obtain ⟨rb, rc, phi, y, P, hc, A, all⟩ := e6.2 LCC1.ex 0 0 0 1 h1 ex_edge.le (by norm_num [LCC1.ex])
  have e : (fun x => pot ((-2 * phi x) • (1 : Tab))) = phi := funext fun x => pot_unit _
  have hs : ∀ x, ((-2 * phi x) • (1 : Tab)).IsSymm := fun x => by unfold Matrix.IsSymm; simp
  have hl : ∀ a b, ∃ K, LipschitzWith K fun x => ((-2 * phi x) • (1 : Tab)) a b := fun a b => by
    obtain ⟨K, hK⟩ := hc.phi
    have e2 : (fun x => ((-2 * phi x) • (1 : Tab)) a b) = (fun w : ℝ => (-2 * (1 : Tab) a b) • w) ∘ phi := funext fun x => by
      simp only [Function.comp_apply, Matrix.smul_apply, smul_eq_mul]; ring
    rw [e2]; exact ⟨_, (lipschitzWith_smul _).comp hK⟩
  have hc' : Par.Class rb rc (fun x => pot ((-2 * phi x) • (1 : Tab))) y P := by rw [e]; exact hc
  have hu : LocallyIntegrable (fun x : Space => rc x * (0 : ℝ)) := by simp only [mul_zero]; exact locallyIntegrable_zero
  let x0 : Space := EuclideanSpace.single 0 1
  let b : ContDiffBump x0 := ⟨1 / 4, 1 / 2, by norm_num, by norm_num⟩
  have tb : Par.Test b := ⟨b.contDiff, b.hasCompactSupport⟩
  have n0 : ∀ x : Space, dist x x0 ≤ 1 / 2 → x ≠ 0 := fun x hx h0 => by
    rw [h0, dist_zero_left, show ‖x0‖ = 1 by simp [x0]] at hx; norm_num at hx
  have sub : tsupport b ⊆ ({0}ᶜ : Set Space) := by rw [b.tsupport_eq]; exact fun x hx => n0 x (Metric.mem_closedBall.1 hx)
  have ae : ∀ᵐ x : Space, x ∈ ({0}ᶜ : Set Space) → rc x ≠ 0 ∧ LCC1.ex.edge ≤ ‖gradient (fun z => pot ((-2 * phi z) • (1 : Tab))) x‖ := ae_of_all _ fun x hx => by
    rw [e]; exact ⟨(all x hx).2.1.ne', by rw [(all x hx).2.2, ex_edge]⟩
  have a3 := h LCC1.ex 0 0 rb rc (fun _ => 0) (fun _ => 0) _ y P h1 hs hl hc' hu soft_zero A _ isOpen_compl_singleton ae b tb sub
  have a5 := e5 LCC1.ex 0 0 rb rc (fun _ => 0) (fun _ => 0) _ y P h1 hs hl hc' hu soft_zero A _ isOpen_compl_singleton ae b tb sub
  have i1 : Integrable fun x => rb x * b x := by simpa only [smul_eq_mul, mul_comm] using hc.rb.integrable_smul_left_of_hasCompactSupport b.continuous b.hasCompactSupport
  have i2 : Integrable fun x => rc x * b x := by simpa only [smul_eq_mul, mul_comm] using hc.rc.integrable_smul_left_of_hasCompactSupport b.continuous b.hasCompactSupport
  have s : ∫ x, (rb x + rc x) * b x = (∫ x, rb x * b x) + ∫ x, rc x * b x := by rw [← integral_add i1 i2]; simp only [add_mul]
  have pos : 0 < ∫ x, rc x * b x := by
    have nn : ∀ x, 0 ≤ rc x * b x := fun x => by
      by_cases hx : x = 0
      · have : b x = 0 := image_eq_zero_of_notMem_tsupport fun hx' => sub hx' hx
        rw [this, mul_zero]
      · exact mul_nonneg (all x hx).2.1.le b.nonneg
    rw [integral_pos_iff_support_of_nonneg nn i2]
    refine lt_of_lt_of_le (Metric.measure_ball_pos volume x0 one_half_pos) (measure_mono fun x hx => ?_)
    have bx : b x ≠ 0 := by have : x ∈ Function.support b := by rw [b.support_eq]; exact hx
                            exact this
    exact mul_ne_zero (all x (n0 x (Metric.mem_ball.1 hx).le)).2.1.ne' bx
  rw [a3, s] at a5
  have g : 0 < 4 * Real.pi * LCC1.ex.G := mul_pos (mul_pos four_pos Real.pi_pos) LCC1.ex.hG
  nlinarith [mul_pos g pos]

/-! ### F4: the action on record does not know lam -/
lemma steady_lam {k : ℕ} {w : Law} {K : Fin k → Kind} {T : Set ℝ} {F : World k} {L : Event → Space} (S : Steady w K T F L) (x : ℝ) : Steady { w with lam := x } K T F L :=
  ⟨S.metric, S.y, S.nu, S.kap, S.mu, S.P, S.Q, S.Z, S.Xi, S.v, S.helper⟩

theorem not_f4 : ¬ F4 := fun h => by
  let w0 : Law := { ones with lam := 0 }
  obtain ⟨h1, h2, h3⟩ := ones_all
  have k0 : 0 < 1 + 3 * w0.lam / 2 := by change 0 < 1 + 3 * (0 : ℝ) / 2; norm_num
  have hF : Fine (Ioi 0) (fun _ => 1) (size w0 (∑ j, I1 j)) := size_fine k0 h2 h3
  have cc : ∀ c : ℝ, ContinuousOn (fun t => c / size w0 (∑ j, I1 j) t ^ 3) (Ioi 0) := fun c =>
    continuousOn_const.div (ContinuousOn.pow (fun t ht => (hF.a2 t ht).continuousAt.continuousWithinAt) 3) fun t ht => (pow_pos (hF.a0 t ht) 3).ne'
  have S0 := (e8 1 w0 I1 I1 I1 rfl h2 h3).2.1
  have S1 := steady_lam S0 1
  have E1 := (h 1 { w0 with lam := 1 } I1 I1 I1 (Ioi 0) _ _ _ _ _ _ isOpen_Ioi hF continuousOn_const (cc _) continuousOn_const (cc _) S1).first 1 (mem_Ioi.2 one_pos)
  have E0 := ((e7 1 w0 I1 I1 I1 (Ioi 0) _ _ _ _ _ _ _ rfl isOpen_Ioi hF continuousOn_const (cc _) continuousOn_const (cc _) (held_zero _)).1 S0).1.first 1 (mem_Ioi.2 one_pos)
  have p := pow_pos (hF.a0 1 (mem_Ioi.2 one_pos)) 3
  have q : 0 < 8 * Real.pi * w0.c.G * ((∑ j, I1 j) / size w0 (∑ j, I1 j) 1 ^ 3) := mul_pos (mul_pos (mul_pos (by norm_num) Real.pi_pos) w0.c.hG) (div_pos h3 p)
  have L : w0.Lam = 1 := rfl
  have l0 : w0.lam = 0 := rfl
  rw [l0, L] at E0
  simp only [L] at E1
  nlinarith
end LCC12
