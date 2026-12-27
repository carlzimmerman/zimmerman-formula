import GRD1_B4
import SOB1.DQ

/-! GRD1, target 3, file 5: the cube lattice on the boxes of SOB1 goes to the law, given the abstract limit theorem (part A). -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PB
variable {n : ℕ} (B : SOB1.Box n) (m : ℕ)

/-- U b and Grad b are a C^1 function that vanishes on the faces, and its gradient -/
def Nice (b : SOB1.Box.V n) : Prop := ∃ S : SOB1.Pt n → ℝ, ContDiff ℝ 1 S ∧ (∀ (x : SOB1.Pt n) i, x i = 0 ∨ x i = B.L i → S x = 0) ∧
  (B.U b : SOB1.Pt n → ℝ) =ᵐ[B.μ] S ∧ (B.Grad b : SOB1.Pt n → SOB1.Vec n) =ᵐ[B.μ] SOB1.Box.gradVec S

theorem nice_zero : Nice B 0 := by
  refine ⟨fun _ => 0, contDiff_const, fun _ _ _ => rfl, ?_, ?_⟩
  · rw [map_zero]; exact Lp.coeFn_zero _ _ _
  · rw [map_zero]
    filter_upwards [Lp.coeFn_zero (SOB1.Vec n) 2 B.μ] with x hx
    rw [hx]
    unfold SOB1.Box.gradVec ELV1.D3.pdi
    ext i; simp

theorem nice_add {b c : SOB1.Box.V n} (hb : Nice B b) (hc : Nice B c) : Nice B (b + c) := by
  obtain ⟨S, hS, hS0, hU, hG⟩ := hb
  obtain ⟨T, hT, hT0, hU', hG'⟩ := hc
  refine ⟨fun x => S x + T x, hS.add hT, fun x i h => by show S x + T x = 0; rw [hS0 x i h, hT0 x i h, add_zero], ?_, ?_⟩
  · rw [map_add]
    filter_upwards [Lp.coeFn_add (B.U b) (B.U c), hU, hU'] with x h1 h2 h3
    rw [h1, Pi.add_apply, h2, h3]
  · rw [map_add]
    filter_upwards [Lp.coeFn_add (B.Grad b) (B.Grad c), hG, hG'] with x h1 h2 h3
    rw [h1, Pi.add_apply, h2, h3, SOB1.Box.gradVec_add (hS.differentiable one_ne_zero) (hT.differentiable one_ne_zero)]

theorem nice_single (k : SOB1.Mode n) (c : ℝ) : Nice B (lp.single 2 k c) := by
  refine ⟨fun x => c / √(B.lam k) * B.phi k x, contDiff_const.mul ((B.phi_contDiff k).of_le (by norm_num)),
    fun x i h => by show c / √(B.lam k) * B.phi k x = 0; rw [B.phi_face_zero k x i h, mul_zero], ?_, ?_⟩
  · rw [B.U_single]
    filter_upwards [Lp.coeFn_smul (c / √(B.lam k)) (B.phiL k),
      MemLp.coeFn_toLp (B.memLp_of_continuous (B.phi_continuous k) 2)] with x h1 h2
    rw [h1, Pi.smul_apply, smul_eq_mul]
    unfold SOB1.Box.phiL at *
    rw [h2]
  · rw [B.Grad_single]
    filter_upwards [Lp.coeFn_smul c (B.gradL k),
      MemLp.coeFn_toLp (B.memLp_of_continuous (B.evec_continuous k) 2)] with x h1 h2
    rw [h1, Pi.smul_apply]
    unfold SOB1.Box.gradL at *
    rw [h2, SOB1.Box.gradVec_const_mul (((B.phi_contDiff k).differentiable (by norm_num))) _ x]
    unfold SOB1.Box.gradVec SOB1.Box.evec
    ext i
    simp [B.pdi_phi]
    ring

theorem nice_sum (b : SOB1.Box.V n) (F : Finset (SOB1.Mode n)) : Nice B (∑ k ∈ F, lp.single 2 k (b k)) := by
  classical
  induction F using Finset.induction_on with
  | empty => simpa using nice_zero B
  | insert k F hk ih =>
    rw [Finset.sum_insert hk]
    exact nice_add B (nice_single B k _) ih

/-- every pair (U a, Grad a) is reached by lattice states -/
theorem reach (a : SOB1.Box.V n) {δ : ℝ} (hδ : 0 < δ) : ∃ ψ : SOB1.Pt n → ℝ, ∀ᶠ m : ℕ in atTop,
    ‖st B m (cut m fun k => ψ (nd B m k)) - B.U a‖ ≤ δ ∧ ‖st B m (boxDiff B m (cut m fun k => ψ (nd B m k))) - B.Grad a‖ ≤ δ := by
  have hs := lp.hasSum_single (p := 2) (by simp) a
  have hU := (B.U.continuous.tendsto a).comp hs
  have hG := (B.Grad.continuous.tendsto a).comp hs
  obtain ⟨F, h1, h2⟩ := ((hU.eventually (Metric.closedBall_mem_nhds _ (half_pos hδ))).and
    (hG.eventually (Metric.closedBall_mem_nhds _ (half_pos hδ)))).exists
  have h1 : ‖B.U (∑ k ∈ F, lp.single 2 k (a k)) - B.U a‖ ≤ δ / 2 := (dist_eq_norm _ _).symm.trans_le h1
  have h2 : ‖B.Grad (∑ k ∈ F, lp.single 2 k (a k)) - B.Grad a‖ ≤ δ / 2 := (dist_eq_norm _ _).symm.trans_le h2
  obtain ⟨S, hS, hS0, e1, e2⟩ := nice_sum B a F
  have e1' : (B.memLp_of_continuous hS.continuous 2).toLp S = B.U (∑ k ∈ F, lp.single 2 k (a k)) :=
    Lp.ext ((MemLp.coeFn_toLp _).trans e1.symm)
  have e2' : (B.memLp_of_continuous (SOB1.Box.gradVec_continuous hS) 2).toLp (SOB1.Box.gradVec S)
      = B.Grad (∑ k ∈ F, lp.single 2 k (a k)) := Lp.ext ((MemLp.coeFn_toLp _).trans e2.symm)
  refine ⟨S, ?_⟩
  filter_upwards [sample B hS hS0 (half_pos hδ)] with m hm
  rw [e1', e2'] at hm
  constructor
  · refine (norm_sub_le_norm_sub_add_norm_sub _ _ _).trans ((add_le_add hm.1 h1).trans (by linarith))
  · refine (norm_sub_le_norm_sub_add_norm_sub _ _ _).trans ((add_le_add hm.2 h2).trans (by linarith))

theorem eLp {F : Type} [NormedAddCommGroup F] (q : Nd n → F) (y : Lp F 2 B.μ) :
    eLpNorm (fun x => boxStep B m q x - (y : SOB1.Pt n → F) x) 2 B.μ = ENNReal.ofReal ‖st B m q - y‖ := by
  rw [Lp.norm_def, ENNReal.ofReal_toReal (Lp.eLpNorm_ne_top _)]
  refine eLpNorm_congr_ae ?_
  filter_upwards [st_ae B m q, Lp.coeFn_sub (st B m q) y] with x h1 h2
  rw [h2, Pi.sub_apply, h1]

/-- potential and gradient together -/
def pair : SOB1.Box.V n →L[ℝ] Lp ℝ 2 B.μ × Lp (Ve (n + 1)) 2 B.μ := B.U.prod B.Grad

/-- the class X0 -/
def X0 : Submodule ℝ (Lp ℝ 2 B.μ × Lp (Ve (n + 1)) 2 B.μ) := (pair B).toLinearMap.range

theorem mem_X0 {x} : x ∈ X0 B ↔ ∃ b, (B.U b, B.Grad b) = x := Iff.rfl

theorem X0_closed : IsClosed (X0 B : Set (Lp ℝ 2 B.μ × Lp (Ve (n + 1)) 2 B.μ)) := by
  have h : AntilipschitzWith 1 (pair B) := (pair B).antilipschitz_of_bound fun x => by
    rw [NNReal.coe_one, one_mul]
    calc ‖x‖ = ‖B.Grad x‖ := (B.Grad_norm x).symm
      _ ≤ ‖pair B x‖ := norm_snd_le (pair B x)
  exact h.isClosed_range (pair B).uniformContinuous

theorem X0_bound : ∃ C : ℝ, ∀ x ∈ X0 B, ‖x.1‖ ≤ C * ‖x.2‖ := by
  refine ⟨√(B.lmin⁻¹), fun x hx => ?_⟩
  obtain ⟨b, rfl⟩ := (mem_X0 B).1 hx
  have h0 := inv_pos.2 B.lmin_pos
  refine le_of_sq_le_sq ?_ (by positivity)
  rw [mul_pow, Real.sq_sqrt h0.le]
  exact B.poincare b

end GRD1.PB

open GRD1.PB in
/-- TARGET 3, from part A -/
theorem GRD1.boxLattice_of_abstract (K : SOB1.Coef) (hA : GRD1.AbstractLimit K) : GRD1.BoxLatticeGoesToLaw K := by
  intro n B g ρ a ha ε hε
  by_contra hcon
  have hbad : ∀ j : ℕ, ∃ M, j + 1 ≤ M ∧ ∃ γ : Nd n → SOB1.Vec n,
      eLpNorm (fun x => boxStep B M γ x - g x) 2 B.μ ≤ ENNReal.ofReal (1 / ((j : ℝ) + 1)) ∧
      ∃ v, Walls M v ∧ (∀ v', Walls M v' → boxEnergy B M K γ ρ v ≤ boxEnergy B M K γ ρ v' + 1 / ((j : ℝ) + 1)) ∧
        ¬ (|boxEnergy B M K γ ρ v - B.Saq K g ρ a| ≤ ε ∧
          eLpNorm (fun x => boxStep B M v x - B.U a x) 2 B.μ ≤ ENNReal.ofReal ε ∧
          eLpNorm (fun x => boxStep B M (boxDiff B M v) x - B.Grad a x) 2 B.μ ≤ ENNReal.ofReal ε) := by
    intro j
    by_contra hc
    refine hcon ⟨1 / ((j : ℝ) + 1), by positivity, j + 1, by omega, fun m hm γ hγ =>
      ⟨lattice_exists B m (by omega) K γ ρ, fun v hv hv' => ?_⟩⟩
    by_contra h3
    exact hc ⟨m, hm, γ, hγ, v, hv, hv', h3⟩
  choose M hM γ hγ v hv hmin hbad using hbad
  have hMp : ∀ j, 0 < M j := fun j => by have := hM j; omega
  have hMt : Tendsto M atTop atTop := tendsto_atTop_mono (fun j => (Nat.le_succ j).trans (hM j)) tendsto_id
  have hη : Tendsto (fun j : ℕ => 1 / ((j : ℝ) + 1)) atTop (𝓝 0) := tendsto_one_div_add_atTop_nhds_zero_nat
  have hγt : Tendsto (fun j => st B (M j) (γ j)) atTop (𝓝 g) := by
    rw [tendsto_iff_norm_sub_tendsto_zero]
    refine squeeze_zero (fun _ => norm_nonneg _) (fun j => ?_) hη
    have h := hγ j
    rw [eLp] at h
    exact (ENNReal.ofReal_le_ofReal_iff (by positivity)).1 h
  have hSaq : ∀ b, (∫ t, K.Pf ((g + B.Grad b : Lp (Ve (n + 1)) 2 B.μ) t) ∂B.μ) + inner ℝ ρ (0 + B.U b) = B.Saq K g ρ b := by
    intro b
    unfold SOB1.Box.Saq
    rw [zero_add, add_comm g (B.Grad b)]
  obtain ⟨x, hx, hxmin, -, -, hconv, -⟩ := hA (SOB1.Pt n) B.μ (n + 1) Unit (fun _ => 1) (fun _ => one_pos) (by simp) (X0 B)
    (X0_closed B) (X0_bound B) 0 g ρ (Nd n → ℝ) (fun j v => st B (M j) (cut (M j) v))
    (fun j _ v => st B (M j) (boxDiff B (M j) (cut (M j) v) + γ j)) (fun j v => boxEnergy B (M j) K (γ j) ρ (cut (M j) v))
    (fun _ => 0) tendsto_const_nhds
    (by
      intro j u
      rw [energy_eq B (M j) (hMp j)]
      simp)
    (by
      intro x hx δ hδ
      obtain ⟨b, rfl⟩ := (mem_X0 B).1 hx
      obtain ⟨ψ, hψ⟩ := reach B b (half_pos hδ)
      refine ⟨fun j k => ψ (nd B (M j) k), ?_⟩
      filter_upwards [hMt.eventually hψ, hγt.eventually (Metric.closedBall_mem_nhds _ (half_pos hδ))] with j h1 h2
      have h2 : ‖st B (M j) (γ j) - g‖ ≤ δ / 2 := (dist_eq_norm _ _).symm.trans_le h2
      refine ⟨by rw [zero_add]; exact h1.1.trans (by linarith), fun _ => ?_⟩
      show ‖st B (M j) (boxDiff B (M j) (cut (M j) fun k => ψ (nd B (M j) k)) + γ j) - (g + B.Grad b)‖ ≤ δ
      rw [st_add, add_comm g (B.Grad b), add_sub_add_comm]
      exact (norm_add_le _ _).trans (by linarith [h1.2]))
    (by
      intro 𝒰 h𝒰 u hu
      obtain ⟨C, hC⟩ := hu
      have hC' : ∀ᶠ j in (𝒰 : Filter ℕ), ‖st B (M j) (boxDiff B (M j) (cut (M j) (u j)))‖ ≤ C + (‖g‖ + 1) := by
        filter_upwards [hC, (hγt.mono_left h𝒰).norm.eventually (eventually_le_nhds (lt_add_one ‖g‖))] with j h1 h2
        have h3 := h1 ()
        have e : st B (M j) (boxDiff B (M j) (cut (M j) (u j)))
            = st B (M j) (boxDiff B (M j) (cut (M j) (u j)) + γ j) - st B (M j) (γ j) := by rw [st_add, add_sub_cancel_right]
        rw [e]
        exact (norm_sub_le _ _).trans (add_le_add h3 h2)
      obtain ⟨b, h1, h2⟩ := weak_closed B 𝒰 h𝒰 M hM (fun j => cut (M j) (u j)) (fun j => cut_walls (M j) (u j)) hC'
      refine ⟨(B.U b, B.Grad b), (mem_X0 B).2 ⟨b, rfl⟩, fun y => by rw [zero_add]; exact h1 y, fun _ y => ?_⟩
      have h3 : Tendsto (fun j => inner ℝ y (st B (M j) (γ j))) 𝒰 (𝓝 (inner ℝ y g)) :=
        ((innerSL ℝ y).continuous.tendsto g).comp (hγt.mono_left h𝒰)
      have h4 := h3.add (h2 y)
      rw [← inner_add_right] at h4
      refine h4.congr fun j => ?_
      rw [← inner_add_right, st_add]
      exact congrArg (inner ℝ y) (add_comm _ _))
    (by
      refine ⟨B.L 0, fun j u u' => ?_⟩
      rw [Finset.univ_unique, Finset.sum_singleton]
      rw [← st_sub, ← st_sub, add_sub_add_right_eq_sub, ← diff_sub, ← cut_sub]
      exact poinc B (M j) (hMp j) (walls_zero (M j) (cut_walls (M j) _)))
  obtain ⟨b, rfl⟩ := (mem_X0 B).1 hx
  have hba : b = a := by
    refine B.aqual_unique K g ρ (fun c => ?_) ha
    have := hxmin (B.U c, B.Grad c) ((mem_X0 B).2 ⟨c, rfl⟩)
    rw [← hSaq, ← hSaq]
    exact this
  subst hba
  obtain ⟨c1, c2, c3⟩ := hconv v _ hη (Eventually.of_forall fun j v' => by
    show boxEnergy B (M j) K (γ j) ρ (cut (M j) (v j)) ≤ boxEnergy B (M j) K (γ j) ρ (cut (M j) v') + 1 / ((j : ℝ) + 1)
    rw [cut_of_walls (M j) (hv j)]
    exact hmin j _ (cut_walls (M j) v'))
  have c3 := c3 ()
  simp only [cut_of_walls (M _) (hv _)] at c1 c2 c3
  rw [hSaq] at c1
  rw [zero_add] at c2
  have c4 : Tendsto (fun j => st B (M j) (boxDiff B (M j) (v j))) atTop (𝓝 (B.Grad b)) := by
    have h := c3.sub hγt
    rw [add_sub_cancel_left] at h
    refine h.congr fun j => ?_
    rw [st_add, add_sub_cancel_right]
  obtain ⟨j, h1, h2, h3⟩ := ((c1.eventually (Metric.closedBall_mem_nhds _ hε)).and
    ((c2.eventually (Metric.closedBall_mem_nhds _ hε)).and (c4.eventually (Metric.closedBall_mem_nhds _ hε)))).exists
  refine hbad j ⟨(Real.dist_eq _ _).symm.trans_le h1, ?_, ?_⟩
  · rw [eLp]; exact ENNReal.ofReal_le_ofReal ((dist_eq_norm _ _).symm.trans_le h2)
  · rw [eLp]; exact ENNReal.ofReal_le_ofReal ((dist_eq_norm _ _).symm.trans_le h3)

#print axioms GRD1.boxLattice_of_abstract
