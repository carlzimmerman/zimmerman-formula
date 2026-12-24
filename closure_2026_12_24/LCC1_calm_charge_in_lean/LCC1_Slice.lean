import LCC1_Box
/-! T7: one push for any calm charge on a closed slice. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace ENNReal
set_option linter.unusedSectionVars false
namespace LCC1.Box
variable {L : ℝ} [hL : Fact (0 < L)] (c : Par)

/-- the push as a map on square integrable fluxes -/
noncomputable def F (P : Vec L) : Vec L := c.w_lip.compLp c.w_zero P

lemma F_ae (P : Vec L) : (F c P : Slice L → Space) =ᵐ[volume] fun x => c.w (P x) := c.w_lip.coeFn_compLp c.w_zero P

lemma F_lip : LipschitzWith (Real.toNNReal c.K) (F c : Vec L → Vec L) := c.w_lip.lipschitzWith_compLp c.w_zero

lemma int_sq (f : Vec L) : Integrable fun x => ‖f x‖ ^ 2 :=
  (L2.integrable_inner (𝕜 := ℝ) f f).congr (ae_of_all _ fun _ => real_inner_self_eq_norm_sq _)

lemma F_coco (a b : Vec L) : ‖F c a - F c b‖ ^ 2 ≤ c.K * ⟪F c a - F c b, a - b⟫ := by
  rw [normsq, L2.inner_def, ← integral_const_mul]
  refine integral_mono_ae (int_sq _) ((L2.integrable_inner (𝕜 := ℝ) _ _).const_mul _) ?_
  filter_upwards [Lp.coeFn_sub (F c a) (F c b), Lp.coeFn_sub a b, F_ae c a, F_ae c b] with x h1 h2 h3 h4
  simp only [h1, h2, Pi.sub_apply, h3, h4]; exact c.w_coco _ _

lemma F_coer (a : Vec L) : c.K / 2 * ‖a‖ ^ 2 - L ^ 3 * ((c.a0 * max c.D0 1 / c.eps) ^ 2 / (2 * c.K)) ≤ ⟪F c a, a⟫ := by
  have K0 := c.K_pos
  set m := c.a0 * max c.D0 1 / c.eps
  have e : L ^ 3 * (m ^ 2 / (2 * c.K)) = ∫ _ : Slice L, m ^ 2 / (2 * c.K) := by rw [integral_const, vol, smul_eq_mul]
  rw [normsq, L2.inner_def, ← integral_const_mul, e, ← integral_sub ((int_sq a).const_mul _) (integrable_const _)]
  refine integral_mono_ae (((int_sq a).const_mul _).sub (integrable_const _)) (L2.integrable_inner (𝕜 := ℝ) _ _) ?_
  filter_upwards [F_ae c a] with x hx
  simp only [hx]; rw [c.inner_w_self]
  have h := mul_le_mul_of_nonneg_right (c.slope_ge ‖a x‖) (norm_nonneg (a x))
  have s : 0 ≤ (c.K * ‖a x‖ - m) ^ 2 / (2 * c.K) := by positivity
  have e2 : (c.K * ‖a x‖ - m) ^ 2 / (2 * c.K) = (c.K * ‖a x‖ - m) * ‖a x‖ - (c.K / 2 * ‖a x‖ ^ 2 - m ^ 2 / (2 * c.K)) := by field_simp; ring
  rw [e2] at s; linarith

lemma pot_of_mem {Y : Num L} {Z : Vec L} (h : (Y, Z) ∈ (pairs L).topologicalClosure) {z : Slice L → Space} (hz : (Z : Slice L → Space) =ᵐ[volume] z) :
    Pot L Y z := by
  refine ⟨Lp.memLp Y, (memLp_congr_ae hz).1 (Lp.memLp Z), fun d hd => ?_⟩
  obtain ⟨⟨U, V⟩, ⟨u, v, g, a, b⟩, near⟩ := EMetric.mem_closure_iff.1 h d hd
  rw [Prod.edist_eq, max_lt_iff, Lp.edist_def, Lp.edist_def] at near
  refine ⟨u, v, g, ?_, ?_⟩
  · refine lt_of_eq_of_lt (eLpNorm_congr_ae ?_) near.1
    filter_upwards [a] with x hx; simp only [Pi.sub_apply, hx]
  · refine lt_of_eq_of_lt (eLpNorm_congr_ae ?_) near.2
    filter_upwards [b, hz] with x hx hx'; simp only [Pi.sub_apply, hx, hx']

lemma mem_of_pot {y : Slice L → ℝ} {z : Slice L → Space} (h : Pot L y z) : (h.1.toLp y, h.2.1.toLp z) ∈ (pairs L).topologicalClosure := by
  refine EMetric.mem_closure_iff.2 fun d hd => ?_
  obtain ⟨u, v, g, a, b⟩ := h.2.2 d hd
  refine ⟨_, pair_mem g, ?_⟩
  rw [Prod.edist_eq, max_lt_iff, Lp.edist_toLp_toLp, Lp.edist_toLp_toLp]; exact ⟨a, b⟩

lemma int_prod {r : Slice L → ℝ} (hr : MemLp r 2) {u : Slice L → ℝ} (hu : Continuous u) : Integrable fun x => r x * u x :=
  MemLp.integrable_mul (p := 2) (q := 2) hr (cmem hu)

/-- the source equation in the space of square integrable fluxes -/
lemma source_iff {r : Slice L → ℝ} (hr : MemLp r 2) {u : Slice L → ℝ} (hu : Continuous u) (nu : ℝ) :
    ∫ x, (r x - nu) * u x = (∫ x, r x * u x) - nu * ∫ x, u x := by
  have : ∀ x, (r x - nu) * u x = r x * u x - nu * u x := fun x => by ring
  simp only [this]; rw [integral_sub (int_prod hr hu) ((cint hu).const_mul nu), integral_const_mul]

/-- any solution has the same mean, potential, slope, and flux wherever the push acts -/
lemma only {r : Slice L → ℝ} (hr : MemLp r 2) {nu nu' : ℝ} {y y' : Slice L → ℝ} {z z' P P' : Slice L → Space}
    (s : c.Solves L r nu y z P) (s' : c.Solves L r nu' y' z' P') :
    nu' = nu ∧ y' =ᵐ[volume] y ∧ z' =ᵐ[volume] z ∧ ∀ᵐ x, z x ≠ 0 → P' x = P x := by
  have l3 : (L : ℝ) ^ 3 ≠ 0 := pow_ne_zero _ hL.out.ne'
  have m : ∀ {n : ℝ} {y z P}, c.Solves L r n y z P → n * L ^ 3 = ∫ x, r x := fun {n y z P} h => by
    have := h.source _ _ grad_one
    rw [source_iff hr continuous_const, integral_const, vol] at this
    simp at this; linarith
  have en : nu' = nu := mul_right_cancel₀ l3 ((m s').trans (m s).symm)
  subst en
  set p := s.flux_sq.toLp P
  set p' := s'.flux_sq.toLp P'
  set Y := s.pot.1.toLp y
  set Y' := s'.pot.1.toLp y'
  set Z := s.pot.2.1.toLp z
  set Z' := s'.pot.2.1.toLp z'
  have ap : (p : Slice L → Space) =ᵐ[volume] P := MemLp.coeFn_toLp _
  have ap' : (p' : Slice L → Space) =ᵐ[volume] P' := MemLp.coeFn_toLp _
  have aY : (Y : Slice L → ℝ) =ᵐ[volume] y := MemLp.coeFn_toLp _
  have aY' : (Y' : Slice L → ℝ) =ᵐ[volume] y' := MemLp.coeFn_toLp _
  have aZ : (Z : Slice L → Space) =ᵐ[volume] z := MemLp.coeFn_toLp _
  have aZ' : (Z' : Slice L → Space) =ᵐ[volume] z' := MemLp.coeFn_toLp _
  have fZ : F c p = Z := Lp.ext (by filter_upwards [F_ae c p, ap, aZ, s.slope_eq] with x h1 h2 h3 h4; rw [h1, h2, h3, h4])
  have fZ' : F c p' = Z' := Lp.ext (by filter_upwards [F_ae c p', ap', aZ', s'.slope_eq] with x h1 h2 h3 h4; rw [h1, h2, h3, h4])
  have mem : (Y - Y', Z - Z') ∈ (pairs L).topologicalClosure := (pairs L).topologicalClosure.sub_mem (mem_of_pot s.pot) (mem_of_pot s'.pot)
  -- the two fluxes differ only across all slopes
  have orth : ⟪p - p', Z - Z'⟫ = 0 := by
    have cl : IsClosed {q : Num L × Vec L | ⟪p - p', q.2⟫ = 0} := isClosed_eq (continuous_const.inner continuous_snd) continuous_const
    refine closure_minimal ?_ cl mem
    rintro ⟨U, V⟩ ⟨u, v, g, -, b⟩
    change ⟪p - p', V⟫ = 0
    have b' : (V : Slice L → Space) =ᵐ[volume] v := b
    have e1 : ⟪p, V⟫ = ∫ x, ⟪P x, v x⟫ := by
      rw [L2.inner_def]; exact integral_congr_ae (by filter_upwards [ap, b'] with x h1 h2; rw [h1, h2])
    have e2 : ⟪p', V⟫ = ∫ x, ⟪P' x, v x⟫ := by
      rw [L2.inner_def]; exact integral_congr_ae (by filter_upwards [ap', b'] with x h1 h2; rw [h1, h2])
    rw [inner_sub_left, e1, e2, s.source u v g, s'.source u v g, sub_self]
  have zz : Z = Z' := by
    have := F_coco c p p'
    rw [fZ, fZ', real_inner_comm, orth, mul_zero] at this
    exact sub_eq_zero.1 (norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 (le_antisymm this (sq_nonneg _))))
  have yy : Y = Y' := by
    have a : (Y - Y', Z - Z') ∈ zero L := mem_zero.2 ⟨mem, by
      rw [inner_sub_right, unit_inner, unit_inner, integral_congr_ae aY, integral_congr_ae aY', s.mean, s'.mean, sub_self]⟩
    have := zero_bound a
    rw [zz, sub_self, norm_zero, mul_zero] at this
    exact sub_eq_zero.1 (norm_eq_zero.1 (le_antisymm this (norm_nonneg _)))
  have hz : z' =ᵐ[volume] z := by rw [← zz] at aZ'; exact aZ'.symm.trans aZ
  refine ⟨rfl, by rw [← yy] at aY'; exact aY'.symm.trans aY, hz, ?_⟩
  filter_upwards [hz, s.slope_eq, s'.slope_eq] with x h1 h2 h3 h4
  exact c.w_inj (by rw [← h2]; exact h4) (by rw [← h2, ← h3, h1])
end LCC1.Box

namespace LCC1
open Box

theorem t7 : T7 := by
  intro c L hL r hr
  have l3 : (L : ℝ) ^ 3 ≠ 0 := pow_ne_zero _ hL.out.ne'
  have cS : CompleteSpace (slopes L) := (slopes_closed (L := L)).completeSpace_coe
  obtain ⟨N, hN⟩ := start_flux (hr.toLp r)
  obtain ⟨P, hP, hS⟩ := Hil.solve c.K_pos (half_pos c.K_pos) (F_coco c) (F_lip c) (F_coer c) (slopes L) N
  obtain ⟨Y, hY⟩ := slopes_mem.1 hS
  have aR : (hr.toLp r : Slice L → ℝ) =ᵐ[volume] r := MemLp.coeFn_toLp _
  have sol : c.Solves L r ((∫ x, r x) / L ^ 3) Y (fun x => c.w (P x)) P := by
    refine ⟨Lp.memLp P, pot_of_mem (mem_zero.1 hY).1 (F_ae c P), ?_, ae_of_all _ fun _ => rfl, fun u v g => ?_⟩
    · rw [← unit_inner]; exact (mem_zero.1 hY).2
    · have pm := pair_mem g
      set U := (cmem g.1).toLp u
      set V := (cmem g.2.1).toLp v
      have aU : (U : Slice L → ℝ) =ᵐ[volume] u := MemLp.coeFn_toLp _
      have aV : (V : Slice L → Space) =ᵐ[volume] v := MemLp.coeFn_toLp _
      have ce := center ((pairs L).le_topologicalClosure pm)
      have e1 : ⟪P, V⟫ = ⟪N, V⟫ := by
        have := (Submodule.mem_orthogonal _ _).1 hP V (slopes_mem.2 ⟨_, ce⟩)
        rw [real_inner_comm, inner_sub_left] at this; linarith
      have e2 := hN _ _ ce
      have e3 : ⟪P, V⟫ = ∫ x, ⟪P x, v x⟫ := by
        rw [L2.inner_def]; exact integral_congr_ae (by filter_upwards [aV] with x h; rw [h])
      have e4 : ⟪hr.toLp r, U⟫ = ∫ x, r x * u x := by
        rw [L2.inner_def]; exact integral_congr_ae (by filter_upwards [aR, aU] with x h h'; rw [h, h']; simp [mul_comm])
      have e5 : ⟪hr.toLp r, unit L⟫ = ∫ x, r x := by rw [real_inner_comm, unit_inner, integral_congr_ae aR]
      have e6 : ⟪unit L, U⟫ = ∫ x, u x := by rw [unit_inner, integral_congr_ae aU]
      simp only [inner_sub_right, real_inner_smul_right] at e2
      rw [e4, e5, e6] at e2
      rw [← e3, e1, e2, source_iff hr g.1]; ring
  exact ⟨_, _, _, _, sol, div_mul_cancel₀ _ l3, fun _ _ _ _ s' => only c hr sol s'⟩
end LCC1
