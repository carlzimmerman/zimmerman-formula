import LCC1_Body
import LCC1_Slice
import LCC1_Meet
/-! F1 to F5: five altered statements, each proved false. They show that the targets say something. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace ENNReal
namespace LCC1
open Par

/-- F1. T4 with eps left out of the law -/
def F1 : Prop := ∀ (c : Par) (rb rc phi y : Space → ℝ) (P : Space → Space), c.D0 < 1 → Par.Class rb rc phi y P → c.Stationary rb rc phi y P →
  Radial (gradient phi) → Radial P → (∀ᵐ x, 0 ≤ rb x + rc x) →
  ∀ᵐ x, rc x ≠ 0 → c.edge ≤ ‖gradient phi x‖ →
    c.G * (∫ z in Metric.ball 0 ‖x‖, rb z) / ‖x‖ ^ 2 = ‖gradient phi x‖ ^ 2 / (c.a0 + ‖gradient phi x‖)

/-- F2. T4 without the edge -/
def F2 : Prop := ∀ (c : Par) (rb rc phi y : Space → ℝ) (P : Space → Space), c.D0 < 1 → Par.Class rb rc phi y P → c.Stationary rb rc phi y P →
  Radial (gradient phi) → Radial P → (∀ᵐ x, 0 ≤ rb x + rc x) →
  ∀ᵐ x, rc x ≠ 0 →
    c.G * (∫ z in Metric.ball 0 ‖x‖, rb z) / ‖x‖ ^ 2 = ‖gradient phi x‖ ^ 2 / (c.a0 + ‖gradient phi x‖) - c.eps * ‖gradient phi x‖ ∧
    c.G * (∫ z in Metric.ball 0 ‖x‖, rc z) / ‖x‖ ^ 2 = c.a0 * ‖gradient phi x‖ / (c.a0 + ‖gradient phi x‖) + c.eps * ‖gradient phi x‖

/-- F3. T7 with the flux unique everywhere -/
def F3 : Prop := ∀ (c : Par) (L : ℝ) [Fact (0 < L)] (r : Slice L → ℝ), MemLp r 2 → ∃ nu y z P, c.Solves L r nu y z P ∧ nu * L ^ 3 = ∫ x, r x ∧
  ∀ nu' y' z' P', c.Solves L r nu' y' z' P' → nu' = nu ∧ y' =ᵐ[volume] y ∧ z' =ᵐ[volume] z ∧ P' =ᵐ[volume] P

/-- F4. A touch that leaves no warmth -/
def F4 : Prop := ∀ (q m1 M1 m2 M2 : ℝ) (U1 U2 : Four), 0 < q → q ≤ 1 → 0 < m1 → 0 < M1 → 0 < m2 → 0 < M2 → Vel U1 → Vel U2 →
  ∃ V1 V2, IsTouch q m1 M1 m2 M2 U1 U2 0 V1 V2

/-- the pair's own direction -/
noncomputable def own (M1 M2 : ℝ) (U1 U2 : Four) : Four := (√(-dot (M1 • U1 + M2 • U2) (M1 • U1 + M2 • U2)))⁻¹ • (M1 • U1 + M2 • U2)

/-- F5. T9's kept momentum, with the energy of the push handed over along the pair's own motion in place of the clock's direction n -/
def F5 : Prop := ∀ (m1 M1 f1 m2 M2 f2 y : ℝ) (n U1 U2 : Four), 0 < m1 → 0 < M1 → 0 < m2 → 0 < M2 → (f1 = 0 ∨ f1 = 1) → (f2 = 0 ∨ f2 = 1) → f1 + f2 ≠ 0 →
  0 < y → Vel n → Vel U1 → Vel U2 → U1 ≠ U2 →
  ∀ s V1 V2, IsBreak m1 M1 f1 m2 M2 f2 y (own M1 M2 U1 U2) U1 U2 s V1 V2 →
    ∀ kap : ℝ, mom kap y n m1 (M1 + m1 * (s * f1 * y)) 0 V1 + mom kap y n m2 (M2 + m2 * (s * f2 * y)) 0 V2 = mom kap y n m1 M1 f1 U1 + mom kap y n m2 M2 f2 U2

/-- plain numbers for the examples: G = a0 = 1, D0 = 1/2, eps = 1/10, so the edge is 1 -/
noncomputable def ex : Par := ⟨1, 1, 1 / 2, 1 / 10, one_pos, one_pos, by norm_num, by norm_num⟩

lemma ex_edge : ex.edge = 1 := by norm_num [edge, ex]

theorem not_f1 : ¬ F1 := fun h => by
  have h1 : ex.D0 < 1 := by norm_num [ex]
  obtain ⟨rb, rc, phi, y, P, hc, hs, r1, r2, all⟩ := t6 ex 1 h1 ex_edge.le (by norm_num [ex])
  have pos : ∀ᵐ x : Space, 0 ≤ rb x + rc x := by
    filter_upwards [Round.off_zero] with x hx; linarith [(all x hx).1, (all x hx).2.1]
  obtain ⟨x, a, b, hx⟩ := ((h ex rb rc phi y P h1 hc hs r1 r2 pos).and ((t4 ex rb rc phi y P h1 hc hs r1 r2 pos).and Round.off_zero)).exists
  obtain ⟨-, q, g⟩ := all x hx
  have e : ex.edge ≤ ‖gradient phi x‖ := by rw [g, ex_edge]
  have := (a q.ne' e).symm.trans (b q.ne' e).1
  rw [g] at this; norm_num [ex] at this

theorem not_f2 : ¬ F2 := fun h => by
  have h1 : ex.D0 < 1 := by norm_num [ex]
  have g0 : (0 : ℝ) < 1 / 2 := by norm_num
  have hc := Body.cls (c := ex) g0
  have hs := (t2 _ _ _ _ _ _ hc).2 (Body.field g0)
  have r1 : Radial (gradient fun x : Space => (1 / 2 : ℝ) * ‖x‖) := Body.radial_cone (1 / 2) fun x hx => Body.grad_cone _ hx
  have r2 : Radial (Body.P ex (1 / 2)) := Body.radial_cone (-Body.p0 ex (1 / 2)) fun x _ => rfl
  have pi0 := Real.pi_pos
  have pos : ∀ᵐ x : Space, 0 ≤ Body.rb ex (1 / 2) x + Body.rc ex (1 / 2) x := ae_of_all _ fun x => by
    have e : Body.rb ex (1 / 2) x + Body.rc ex (1 / 2) x = 2 * ((1 / 2) / (4 * Real.pi * ex.G)) * ‖x‖⁻¹ := by simp only [Body.rb, Body.rc, Body.p0]; ring
    rw [e]; have := ex.hG; positivity
  obtain ⟨B, hB⟩ := hc.P_bound
  have ga := Round.gauss (V := Body.P ex (1 / 2)) (v := fun _ => -Body.p0 ex (1 / 2)) measurable_const hB
    (ae_of_all _ fun x => by rw [Body.P, smul_smul, div_eq_mul_inv (-Body.p0 ex (1 / 2))]) hc.rc (Body.field g0).source
  obtain ⟨x, a, b, hx⟩ := ((h ex _ _ _ _ _ h1 hc hs r1 r2 pos).and (ga.and Round.off_zero)).exists
  have n : 0 < ‖x‖ := norm_pos_iff.2 hx
  have rn : Body.rc ex (1 / 2) x ≠ 0 := by have := Body.p0_pos (c := ex) g0; unfold Body.rc; positivity
  have g : ‖gradient (fun x : Space => (1 / 2 : ℝ) * ‖x‖) x‖ = 1 / 2 := by
    rw [Body.grad_cone _ hx, norm_smul, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ n.ne']; norm_num
  have t := (a rn).2
  rw [g] at t
  have m : (∫ z in Metric.ball (0 : Space) ‖x‖, Body.rc ex (1 / 2) z) = 4 * Real.pi * ‖x‖ ^ 2 * Body.p0 ex (1 / 2) := by linarith
  have q : 4 * Real.pi * Body.p0 ex (1 / 2) = 11 / 20 := by
    have : Body.p0 ex (1 / 2) = (11 / 20) / (4 * Real.pi) := by norm_num [Body.p0, Body.q, flux, ex]
    rw [this]; field_simp
  have t2 : ex.G * (∫ z in Metric.ball (0 : Space) ‖x‖, Body.rc ex (1 / 2) z) / ‖x‖ ^ 2 = 11 / 20 := by
    rw [m, ← q]; simp only [ex]; field_simp
  rw [t2] at t; norm_num [ex] at t

/-! ### F3 -/
section
open Box
variable {L : ℝ} [hL : Fact (0 < L)]

/-- the slope of any smooth potential adds up to nothing over the closed slice -/
lemma no_net {u : Slice L → ℝ} {v : Slice L → Space} (h : Grad L u v) (a : Space) : ∫ p, ⟪a, v p⟫ = 0 := by
  have cu := h.1
  have cv := h.2.1
  have line : ∀ p : Slice L, ∫ t in Ioc (0 : ℝ) 1, ⟪v (p + proj L (t • a)), a⟫ = u (p + proj L a) - u p := fun p => by
    obtain ⟨x, rfl, -⟩ := proj_onto p
    have cg : Continuous fun t : ℝ => v (proj L x + proj L (t • a)) := cv.comp (continuous_const.add (proj_cont.comp (by fun_prop)))
    have d : ∀ t : ℝ, HasDerivAt (fun t : ℝ => u (proj L (x + t • a))) ⟪v (proj L x + proj L (t • a)), a⟫ t := fun t => by
      have hl : HasDerivAt (fun t : ℝ => x + t • a) a t := by simpa using ((hasDerivAt_id t).smul_const a).const_add x
      have := (h.2.2 (x + t • a)).hasFDerivAt.comp_hasDerivAt t hl
      rw [InnerProductSpace.toDual_apply_apply, proj_add] at this; exact this
    have f := intervalIntegral.integral_eq_sub_of_hasDerivAt (a := 0) (b := 1) (fun t _ => d t) ((cg.inner continuous_const).intervalIntegrable _ _)
    simp only [one_smul, zero_smul, add_zero] at f
    rw [← intervalIntegral.integral_of_le zero_le_one, f, proj_add]
  obtain ⟨C, hC⟩ : ∃ C, ∀ p, ‖v p‖ ≤ C := by
    obtain ⟨C, hC⟩ := (isCompact_range cv.norm).bddAbove; exact ⟨C, fun p => hC ⟨p, rfl⟩⟩
  have cj : Continuous fun q : Slice L × ℝ => ⟪v (q.1 + proj L (q.2 • a)), a⟫ :=
    (cv.comp (continuous_fst.add (proj_cont.comp (continuous_snd.smul continuous_const)))).inner continuous_const
  have ij : Integrable (Function.uncurry fun (p : Slice L) (t : ℝ) => ⟪v (p + proj L (t • a)), a⟫) (volume.prod (volume.restrict (Ioc (0 : ℝ) 1))) := by
    refine Integrable.of_bound cj.aestronglyMeasurable (C * ‖a‖) (ae_of_all _ fun q => ?_)
    exact (norm_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_right (hC _) (norm_nonneg _))
  have s := integral_integral_swap ij
  simp only [line] at s
  have inv : ∀ t : ℝ, ∫ p, ⟪v (p + proj L (t • a)), a⟫ = ∫ p, ⟪v p, a⟫ := fun t =>
    integral_add_right_eq_self (μ := (volume : Measure (Slice L))) (fun p => ⟪v p, a⟫) (proj L (t • a))
  simp only [inv] at s
  rw [integral_sub (cint (by fun_prop)) (cint cu), integral_add_right_eq_self (μ := (volume : Measure (Slice L))) u, sub_self, integral_const] at s
  simp only [real_inner_comm] at s ⊢
  simpa using s.symm

/-- below the threshold any even flux is a solution for no charge at all -/
lemma idle (c : Par) {a : Space} (ha : c.k * ‖a‖ ≤ c.D0) : c.Solves L (fun _ => 0) 0 (fun _ => 0) (fun _ => 0) fun _ => a where
  flux_sq := memLp_const a
  pot := ⟨memLp_const 0, memLp_const 0, fun d hd => ⟨_, _, grad_zero, by simpa using hd, by simpa using hd⟩⟩
  mean := by simp
  slope_eq := ae_of_all _ fun _ => by simp [w, c.slope_low ha]
  source u v g := by rw [no_net g a]; simp
end

theorem not_f3 : ¬ F3 := fun h => by
  have : Fact ((0 : ℝ) < 1) := ⟨one_pos⟩
  obtain ⟨nu, y, z, P, -, -, all⟩ := h ex 1 (fun _ => 0) (memLp_const 0)
  let e : Space := EuclideanSpace.single 0 1
  have k0 := ex.k_pos
  have h0 := ex.h0
  let a : Space := (ex.D0 / ex.k) • e
  have na : ‖a‖ = ex.D0 / ex.k := by simp only [a, e]; rw [norm_smul, PiLp.norm_single, Real.norm_of_nonneg (by positivity)]; simp
  have h1 := (all _ _ _ _ (idle ex (a := 0) (by simpa using h0.le))).2.2.2
  have h2 := (all _ _ _ _ (idle ex (a := a) (by rw [na]; field_simp; exact le_rfl))).2.2.2
  have ne : (volume : Measure (Slice 1)) ≠ 0 := fun z => by
    have := Box.vol (L := 1); rw [z] at this; simp at this
  have : NeBot (ae (volume : Measure (Slice 1))) := ae_neBot.2 ne
  obtain ⟨x, q1, q2⟩ := (h1.and h2).exists
  have : a = 0 := q2.trans q1.symm
  rw [← norm_eq_zero, na] at this
  exact (div_pos h0 k0).ne' this

/-! ### F4 and F5 -/

/-- the direction of the everyday clock, and one bit at 3/5 of light's speed -/
noncomputable def U0 : Four := (1, 0)
noncomputable def Uf : Four := (5 / 4, EuclideanSpace.single 0 (3 / 4))
lemma vel0 : Vel U0 := by simp [Vel, dot, U0]
lemma velf : Vel Uf := by
  constructor
  · simp only [dot, Uf]; rw [real_inner_self_eq_norm_sq, PiLp.norm_single]; norm_num
  · norm_num [Uf]
lemma differ : Uf ≠ U0 := fun h => by have := congrArg Prod.fst h; norm_num [Uf, U0] at this

/-- in fact no touch between bits that move against each other leaves none -/
theorem not_f4 : ¬ F4 := fun h => by
  obtain ⟨V1, V2, t⟩ := h 1 1 1 1 1 Uf U0 one_pos le_rfl one_pos one_pos one_pos one_pos velf vel0
  have := ((t8 1 1 1 1 1 Uf U0 zero_le_one le_rfl one_pos one_pos one_pos one_pos velf vel0).2 0 V1 V2 t).2.1 one_pos differ
  exact lt_irrefl _ this

theorem not_f5 : ¬ F5 := fun h => by
  have st := sum_time (A := 1) (B := 1) one_pos one_pos velf vel0
  have vo : Vel (own 1 1 Uf U0) := by
    have r : 0 < √(-dot ((1 : ℝ) • Uf + (1 : ℝ) • U0) ((1 : ℝ) • Uf + (1 : ℝ) • U0)) := Real.sqrt_pos.2 (by linarith [st.2.1])
    refine ⟨?_, ?_⟩
    · rw [own, dot_smul_left, dot_smul_right, ← mul_assoc, ← mul_inv, Real.mul_self_sqrt (by linarith [st.2.1])]
      have := st.2.1.ne; field_simp
    · change (0 : ℝ) < _ * _; exact mul_pos (inv_pos.2 r) st.2.2
  obtain ⟨⟨⟨s, V1, V2⟩, b, -⟩, -⟩ := t9 1 1 1 1 1 1 1 (own 1 1 Uf U0) Uf U0 one_pos one_pos one_pos one_pos (Or.inr rfl) (Or.inr rfl) (by norm_num) one_pos vo velf vel0 differ
  have k := h 1 1 1 1 1 1 1 U0 Uf U0 one_pos one_pos one_pos one_pos (Or.inr rfl) (Or.inr rfl) (by norm_num) one_pos vel0 velf vel0 differ s V1 V2 b 0
  have t := b.total
  simp only [mom] at k
  have e : (2 : ℝ) • own 1 1 Uf U0 = (2 : ℝ) • U0 := by
    have h1 := congrArg (fun q => q - ((1 : ℝ) • Uf + (1 : ℝ) • U0)) t
    have h2 := congrArg (fun q => q - ((1 : ℝ) • Uf + (1 : ℝ) • U0)) k
    simp only at h1 h2
    have e1 : (1 : ℝ) • Uf + (1 : ℝ) • U0 + ((1 * 1 + 1 * 1) * 1 : ℝ) • own 1 1 Uf U0 - ((1 : ℝ) • Uf + (1 : ℝ) • U0) = (2 : ℝ) • own 1 1 Uf U0 := by module
    have e2 : (1 : ℝ) • Uf + (1 * (1 * 1 + 0) : ℝ) • U0 + ((1 : ℝ) • U0 + (1 * (1 * 1 + 0) : ℝ) • U0) - ((1 : ℝ) • Uf + (1 : ℝ) • U0) = (2 : ℝ) • U0 := by module
    rw [e1] at h1; rw [e2] at h2; rw [← h1, ← h2]; module
  have e3 := cancel two_ne_zero e
  have r : 0 < √(-dot ((1 : ℝ) • Uf + (1 : ℝ) • U0) ((1 : ℝ) • Uf + (1 : ℝ) • U0)) := Real.sqrt_pos.2 (by linarith [st.2.1])
  have e4 : (√(-dot ((1 : ℝ) • Uf + (1 : ℝ) • U0) ((1 : ℝ) • Uf + (1 : ℝ) • U0)))⁻¹ • ((1 : ℝ) • Uf + (1 : ℝ) • U0).2 = 0 := congrArg Prod.snd e3
  have e5 := (smul_eq_zero.1 e4).resolve_left (inv_pos.2 r).ne'
  simp [Uf, U0] at e5
end LCC1
