import LCC1_Action
import LCC1_Round
/-! T4 and T6: the law for a round body with eps, and a body that meets its premises. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC1
open Par

theorem t4 : T4 := by
  rintro c rb rc phi y P h1 hc hs ⟨v, mv, hv⟩ ⟨p, mp, hp⟩ pos
  have hF := (t2 c rb rc phi y P hc).1 hs
  obtain ⟨K1, k1⟩ := hc.phi
  obtain ⟨B, hB⟩ := hc.P_bound
  have G0 := c.four_pi
  have hG := c.hG
  have ha := c.ha
  have pi0 := Real.pi_pos
  have g1 := Round.gauss (r := fun x => -(4 * Real.pi * c.G) * (rb x + rc x)) mv (grad_bound k1) hv ((hc.rb.add hc.rc).smul (-(4 * Real.pi * c.G))) fun f hf => by
    rw [hF.gravity f hf, ← integral_const_mul]; exact integral_congr_ae (ae_of_all _ fun x => by ring)
  have g2 := Round.gauss mp hB hp hc.rc hF.source
  filter_upwards [g1, g2, hv, hp, hF.slope_eq, hF.rest, Round.off_zero] with x a1 a2 a3 a4 a5 a6 a7 hr he
  have n : 0 < ‖x‖ := norm_pos_iff.2 a7
  have w : c.w (P x) = -gradient phi x := by rw [← a5]; exact (neg_eq_of_add_eq_zero_right (a6 hr)).symm
  obtain ⟨b1, b2⟩ := c.at_rest h1 he w
  have g0 : 0 < ‖gradient phi x‖ := (c.edge_pos h1).trans_le he
  rw [integral_const_mul, integral_add (Round.ball_int hc.rb _) (Round.ball_int hc.rc _)] at a1
  have tot : 0 ≤ (∫ z in Metric.ball (0 : Space) ‖x‖, rb z) + ∫ z in Metric.ball (0 : Space) ‖x‖, rc z := by
    rw [← integral_add (Round.ball_int hc.rb _) (Round.ball_int hc.rc _)]
    exact integral_nonneg_of_ae (ae_restrict_of_ae pos)
  generalize (∫ z in Metric.ball (0 : Space) ‖x‖, rb z) = Mb at *
  generalize (∫ z in Metric.ball (0 : Space) ‖x‖, rc z) = Mc at *
  have ev : v ‖x‖ * ‖x‖ ^ 2 = c.G * (Mb + Mc) := by
    have : 4 * Real.pi * (v ‖x‖ * ‖x‖ ^ 2 - c.G * (Mb + Mc)) = 0 := by linarith
    rcases mul_eq_zero.1 this with q | q
    · linarith
    · linarith
  have v0 : 0 ≤ v ‖x‖ := by
    by_contra bad; push Not at bad
    have := mul_neg_of_neg_of_pos bad (pow_pos n 2); have := mul_nonneg hG.le tot; linarith
  have gv : ‖gradient phi x‖ = v ‖x‖ := by
    rw [a3, norm_smul, norm_div, norm_norm, div_mul_cancel₀ _ n.ne', Real.norm_of_nonneg v0]
  have pp : p ‖x‖ = -‖P x‖ := by
    have e : (p ‖x‖ / ‖x‖) • x = -((‖P x‖ / ‖x‖) • x) := by
      rw [← a4]; conv_lhs => rw [b2, a3, smul_smul]
      rw [← a3, gv]; congr 2; rw [gv] at g0; field_simp
    have e2 : (p ‖x‖ / ‖x‖ + ‖P x‖ / ‖x‖) • x = 0 := by rw [add_smul, e]; simp
    have := (smul_eq_zero.1 e2).resolve_right a7
    rw [← add_div, div_eq_zero_iff] at this; linarith [this.resolve_right n.ne']
  have ec : Mc = 4 * Real.pi * ‖x‖ ^ 2 * ‖P x‖ := by rw [pp] at a2; linarith
  have two : c.G * Mc / ‖x‖ ^ 2 = c.a0 * ‖gradient phi x‖ / (c.a0 + ‖gradient phi x‖) + c.eps * ‖gradient phi x‖ := by
    rw [← b1, ec]; field_simp
  refine ⟨?_, two⟩
  have sum : c.G * Mb / ‖x‖ ^ 2 + c.G * Mc / ‖x‖ ^ 2 = ‖gradient phi x‖ := by
    rw [gv, ← add_div, ← mul_add, ← ev]; field_simp
  rw [two] at sum
  have : ‖gradient phi x‖ ^ 2 / (c.a0 + ‖gradient phi x‖) = ‖gradient phi x‖ - c.a0 * ‖gradient phi x‖ / (c.a0 + ‖gradient phi x‖) := by field_simp; ring
  rw [this]; linarith

/-! ### one body with calm charge at rest everywhere -/
namespace Body
variable (c : Par) (g : ℝ)

/-- 4 pi G times the flux that holds the pull g -/
noncomputable def q : ℝ := c.a0 * flux c.D0 c.eps (g / c.a0)
noncomputable def p0 : ℝ := q c g / (4 * Real.pi * c.G)
noncomputable def rb (x : Space) : ℝ := 2 * ((g - q c g) / (4 * Real.pi * c.G)) * ‖x‖⁻¹
noncomputable def rc (x : Space) : ℝ := 2 * p0 c g * ‖x‖⁻¹
noncomputable def P (x : Space) : Space := (-p0 c g) • (‖x‖⁻¹ • x)
variable {c g}

lemma q_pos (g0 : 0 < g) : 0 < q c g := by
  have := c.ha; have := c.he; have := c.h0
  have : 0 < flux c.D0 c.eps (g / c.a0) := by have := le_max_left c.D0 (g / c.a0 / (1 + g / c.a0)); unfold flux; positivity
  exact mul_pos c.ha this

lemma p0_pos (g0 : 0 < g) : 0 < p0 c g := div_pos (q_pos g0) c.four_pi

lemma slope_p0 (g0 : 0 < g) : c.slope (p0 c g) = g := by
  have ha := c.ha; have hG := c.hG; have := Real.pi_pos
  have e : c.k * p0 c g = flux c.D0 c.eps (g / c.a0) := by rw [k, p0, q]; field_simp
  have u : Push c.D0 c.eps (flux c.D0 c.eps (g / c.a0)) (g / c.a0) := ⟨(div_pos g0 ha).le, fun h => absurd h (div_pos g0 ha).ne', fun _ => rfl⟩
  rw [slope_def, e, push_unique c.he (push_spec c.h0 c.he _) u]; field_simp

lemma norm_P (h : 0 ≤ p0 c g) {x : Space} (hx : x ≠ 0) : ‖P c g x‖ = p0 c g := by
  have n : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 hx
  rw [P, norm_smul, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ n, mul_one, norm_neg, Real.norm_of_nonneg h]

lemma grad_cone (a : ℝ) {x : Space} (hx : x ≠ 0) : gradient (fun z : Space => a * ‖z‖) x = a • (‖x‖⁻¹ • x) := by
  have := (Round.grad_rad (h := fun s => a * s) hx (by simpa using (hasDerivAt_id ‖x‖).const_mul a)).gradient
  rw [this, smul_smul, div_eq_mul_inv]

lemma cone_lip (a : ℝ) : LipschitzWith (Real.toNNReal |a|) fun z : Space => a * ‖z‖ := by
  refine LipschitzWith.of_dist_le_mul fun x z => ?_
  rw [Real.coe_toNNReal _ (abs_nonneg a), Real.dist_eq, ← mul_sub, abs_mul, dist_eq_norm]
  exact mul_le_mul_of_nonneg_left (abs_norm_sub_norm_le x z) (abs_nonneg a)

lemma cone_weak (a : ℝ) {f : Space → ℝ} (hf : Test f) : ∫ x : Space, ⟪a • (‖x‖⁻¹ • x), gradient f x⟫ = -∫ x, 2 * a * ‖x‖⁻¹ * f x := by
  have e : ∀ x : Space, ⟪a • (‖x‖⁻¹ • x), gradient f x⟫ = a * ⟪‖x‖⁻¹ • x, gradient f x⟫ := fun x => real_inner_smul_left _ _ _
  simp only [e]
  rw [integral_const_mul, Round.unit_field hf, mul_neg, ← integral_const_mul]
  congr 1; exact integral_congr_ae (ae_of_all _ fun x => by ring)

lemma cls (g0 : 0 < g) : Class (rb c g) (rc c g) (fun x => g * ‖x‖) (fun x => -g * ‖x‖) (P c g) where
  rb := Round.inv_loc.smul (2 * ((g - q c g) / (4 * Real.pi * c.G)))
  rc := Round.inv_loc.smul (2 * p0 c g)
  phi := ⟨_, cone_lip g⟩
  y := ⟨_, cone_lip (-g)⟩
  P_meas := by unfold P; fun_prop
  P_bound := ⟨p0 c g, fun x => by
    by_cases hx : x = 0
    · subst hx; simp [P, (p0_pos g0).le]
    · exact (norm_P (p0_pos g0).le hx).le⟩

lemma field (g0 : 0 < g) : c.Field (rb c g) (rc c g) (fun x => g * ‖x‖) (fun x => -g * ‖x‖) (P c g) where
  gravity f hf := by
    have e : ∫ x, ⟪gradient (fun x : Space => g * ‖x‖) x, gradient f x⟫ = ∫ x : Space, ⟪g • (‖x‖⁻¹ • x), gradient f x⟫ :=
      integral_congr_ae (by filter_upwards [Round.off_zero] with x hx; rw [grad_cone g hx])
    have G0 := c.four_pi
    rw [e, cone_weak g hf, neg_mul, ← integral_const_mul]
    congr 1; refine integral_congr_ae (ae_of_all _ fun x => ?_)
    have : 4 * Real.pi * c.G * ((rb c g x + rc c g x) * f x) = (4 * Real.pi * c.G * ((g - q c g) / (4 * Real.pi * c.G) + q c g / (4 * Real.pi * c.G))) * (2 * ‖x‖⁻¹ * f x) := by
      simp only [rb, rc, p0]; ring
    simp only; rw [this, ← add_div, sub_add_cancel, mul_div_cancel₀ _ G0.ne']; ring
  source f hf := by
    simp only [P]; rw [cone_weak _ hf, ← integral_neg]
    exact integral_congr_ae (ae_of_all _ fun x => by simp only [rc]; ring)
  slope_eq := by
    filter_upwards [Round.off_zero] with x hx
    have := p0_pos (c := c) g0
    rw [grad_cone _ hx, Par.w, norm_P this.le hx, slope_p0 g0, P, smul_smul (g / p0 c g)]
    congr 1; field_simp
  rest := by
    filter_upwards [Round.off_zero] with x hx _
    rw [grad_cone _ hx, grad_cone _ hx, ← add_smul]; simp

lemma radial_cone (a : ℝ) {V : Space → Space} (h : ∀ x, x ≠ 0 → V x = a • (‖x‖⁻¹ • x)) : Radial V :=
  ⟨fun _ => a, measurable_const, by filter_upwards [Round.off_zero] with x hx; rw [h x hx, smul_smul, div_eq_mul_inv]⟩
end Body

theorem t6 : T6 := by
  intro c g h1 hg he
  have g0 := (c.edge_pos h1).trans_le hg
  have ha := c.ha
  have hc := Body.cls (c := c) g0
  refine ⟨_, _, _, _, _, hc, (t2 _ _ _ _ _ _ hc).2 (Body.field g0), Body.radial_cone g fun x hx => Body.grad_cone g hx,
    Body.radial_cone (-Body.p0 c g) fun x _ => rfl, fun x hx => ⟨?_, ?_, ?_⟩⟩
  · have n : 0 < ‖x‖ := norm_pos_iff.2 hx
    have ql : Body.q c g < g := by
      rw [Body.q, c.flux_law h1 hg]
      have : c.eps < g / (c.a0 + g) := by rwa [lt_div_iff₀ (by linarith)]
      have e : c.a0 * g / (c.a0 + g) = g - g / (c.a0 + g) * g := by field_simp; ring
      rw [e]; have := mul_lt_mul_of_pos_right this g0; linarith
    have := c.four_pi
    have : 0 < (g - Body.q c g) / (4 * Real.pi * c.G) := div_pos (by linarith) this
    unfold Body.rb; positivity
  · have n : 0 < ‖x‖ := norm_pos_iff.2 hx
    have := Body.p0_pos (c := c) g0
    unfold Body.rc; positivity
  · have n : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 hx
    rw [Body.grad_cone g hx, norm_smul, norm_smul, norm_inv, norm_norm, inv_mul_cancel₀ n, mul_one, Real.norm_of_nonneg g0.le]
end LCC1
