import GRD1_A1

/-! GRD1, part A, file 2. The continuum minimiser, for any functional with the properties `Nice`: it exists, solves the weak equation, and there is only one. -/
noncomputable section
open Set Filter Topology
namespace GRD1.PA
variable {H₁ H₂ : Type*} [NormedAddCommGroup H₁] [InnerProductSpace ℝ H₁] [NormedAddCommGroup H₂] [InnerProductSpace ℝ H₂]
  {F : H₂ → ℝ} {D : H₂ → H₂} {gap : H₂ → ℝ}

theorem Nice.continuous (hN : Nice F D gap) : Continuous F := by
  obtain ⟨C, -, hC⟩ := hN.upper
  refine continuous_iff_continuousAt.2 fun y => ?_
  have hs : Tendsto (fun z => z - y) (𝓝 y) (𝓝 0) := by
    have : Continuous fun z : H₂ => z - y := by fun_prop
    simpa using this.tendsto y
  have hi : Tendsto (fun z => inner ℝ (D y) (z - y)) (𝓝 y) (𝓝 0) := by
    simpa using (tendsto_const_nhds (x := D y)).inner (𝕜 := ℝ) hs
  have h1 : Tendsto (fun z => F y + inner ℝ (D y) (z - y)) (𝓝 y) (𝓝 (F y)) := by
    simpa using tendsto_const_nhds.add hi
  have h2 : Tendsto (fun z => F y + inner ℝ (D y) (z - y) + C * ‖z - y‖ ^ 2) (𝓝 y) (𝓝 (F y)) := by
    simpa using h1.add ((hs.norm.pow 2).const_mul C)
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le h1 h2
    (fun z => by have := hN.lower y z; have := hN.gap_nonneg (z - y); show _ ≤ F z; linarith) (fun z => hC y z)

/-- the law's energy of a pair (potential, field) relative to (w0, G0) -/
def Af (F : H₂ → ℝ) (w0 ρ : H₁) (G0 : H₂) (x : H₁ × H₂) : ℝ := F (G0 + x.2) + inner ℝ ρ (w0 + x.1)

theorem Af_continuous (hN : Nice F D gap) (w0 ρ : H₁) (G0 : H₂) : Continuous (Af F w0 ρ G0) := by
  unfold Af
  exact (hN.continuous.comp (by fun_prop)).add (Continuous.inner continuous_const (by fun_prop))

theorem Af_mid (hN : Nice F D gap) (w0 ρ : H₁) (G0 : H₂) (x y : H₁ × H₂) :
    2 * Af F w0 ρ G0 ((1 / 2 : ℝ) • (x + y)) + gap ((1 / 2 : ℝ) • (x.2 - y.2)) ≤ Af F w0 ρ G0 x + Af F w0 ρ G0 y := by
  set m := (1 / 2 : ℝ) • (x + y) with hm
  have e1 : G0 + x.2 - (G0 + m.2) = (1 / 2 : ℝ) • (x.2 - y.2) := by
    simp only [hm, Prod.smul_snd, Prod.snd_add]; module
  have e2 : G0 + y.2 - (G0 + m.2) = -((1 / 2 : ℝ) • (x.2 - y.2)) := by
    simp only [hm, Prod.smul_snd, Prod.snd_add]; module
  have h1 := hN.lower (G0 + m.2) (G0 + x.2)
  have h2 := hN.lower (G0 + m.2) (G0 + y.2)
  have h3 := hN.gap_nonneg (G0 + y.2 - (G0 + m.2))
  rw [e1] at h1
  rw [e2, inner_neg_right] at h2
  rw [e2] at h3
  have e3 : inner ℝ ρ (w0 + x.1) + inner ℝ ρ (w0 + y.1) = 2 * inner ℝ ρ (w0 + m.1) := by
    simp only [hm, Prod.smul_fst, Prod.fst_add, inner_add_right, real_inner_smul_right]; ring
  unfold Af
  linarith

theorem Af_bdd (hN : Nice F D gap) (w0 ρ : H₁) (G0 : H₂) {C : ℝ} (hC0 : 0 ≤ C) :
    ∃ m : ℝ, ∀ x : H₁ × H₂, ‖x.1‖ ≤ C * ‖x.2‖ → m ≤ Af F w0 ρ G0 x := by
  obtain ⟨c₁, h1, c₂, -, hc⟩ := hN.coer
  refine ⟨-c₂ - ‖ρ‖ * (‖w0‖ + C * ‖G0‖) - (‖ρ‖ * C) ^ 2 / (4 * c₁), fun x hx => ?_⟩
  have h2 := hc (G0 + x.2)
  have h3 : ‖x.2‖ ≤ ‖G0 + x.2‖ + ‖G0‖ := by
    have := norm_sub_le (G0 + x.2) G0
    rwa [add_sub_cancel_left] at this
  have h4 : -(‖ρ‖ * (‖w0‖ + C * (‖G0 + x.2‖ + ‖G0‖))) ≤ inner ℝ ρ (w0 + x.1) := by
    have h5 := neg_le_of_abs_le (abs_real_inner_le_norm ρ (w0 + x.1))
    have h6 : ‖w0 + x.1‖ ≤ ‖w0‖ + C * (‖G0 + x.2‖ + ‖G0‖) :=
      (norm_add_le _ _).trans (by have := mul_le_mul_of_nonneg_left h3 hC0; linarith)
    have := mul_le_mul_of_nonneg_left h6 (norm_nonneg ρ)
    linarith
  have h7 : 0 ≤ c₁ * ‖G0 + x.2‖ ^ 2 - ‖ρ‖ * C * ‖G0 + x.2‖ + (‖ρ‖ * C) ^ 2 / (4 * c₁) := by
    have : c₁ * ‖G0 + x.2‖ ^ 2 - ‖ρ‖ * C * ‖G0 + x.2‖ + (‖ρ‖ * C) ^ 2 / (4 * c₁) =
        c₁ * (‖G0 + x.2‖ - ‖ρ‖ * C / (2 * c₁)) ^ 2 := by field_simp; ring
    rw [this]; positivity
  unfold Af
  linarith

theorem exists_min [CompleteSpace H₁] [CompleteSpace H₂] (hN : Nice F D gap) (w0 ρ : H₁) (G0 : H₂)
    (X0 : Submodule ℝ (H₁ × H₂)) (hX : IsClosed (X0 : Set (H₁ × H₂))) {C : ℝ} (hC0 : 0 ≤ C) (hC : ∀ x ∈ X0, ‖x.1‖ ≤ C * ‖x.2‖) :
    ∃ x ∈ X0, ∀ y ∈ X0, Af F w0 ρ G0 x ≤ Af F w0 ρ G0 y := by
  obtain ⟨m, hm⟩ := Af_bdd hN w0 ρ G0 hC0
  set A := Af F w0 ρ G0
  have hbdd : BddBelow (A '' X0) := ⟨m, by rintro _ ⟨x, hx, rfl⟩; exact hm x (hC x hx)⟩
  obtain ⟨u, -, hu, huV⟩ := exists_seq_tendsto_sInf (S := A '' X0) ⟨A 0, 0, X0.zero_mem, rfl⟩ hbdd
  choose x hx hxu using huV
  set I := sInf (A '' X0)
  have hI : ∀ y ∈ X0, I ≤ A y := fun y hy => csInf_le hbdd ⟨y, hy, rfl⟩
  have hcau : CauchySeq x := by
    refine Metric.cauchySeq_iff.2 fun δ hδ => ?_
    obtain ⟨θ, hθ, hs⟩ := hN.small (δ / (C + 1) / 2) (by positivity)
    obtain ⟨N, hNN⟩ := eventually_atTop.1 (hu.eventually (gt_mem_nhds (show I < I + θ / 2 by linarith)))
    refine ⟨N, fun p hp q hq => ?_⟩
    have h1 := Af_mid hN w0 ρ G0 (x p) (x q)
    have h2 := hI _ (X0.smul_mem (1 / 2 : ℝ) (X0.add_mem (hx p) (hx q)))
    have h3 := hNN p hp
    have h4 := hNN q hq
    rw [← hxu] at h3 h4
    have h5 := hs ((1 / 2 : ℝ) • ((x p).2 - (x q).2)) (by linarith)
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos (by norm_num : (0:ℝ) < 1 / 2)] at h5
    have h6 : ‖(x p - x q).2‖ < δ / (C + 1) := by rw [Prod.snd_sub]; linarith
    have h7 := hC _ (X0.sub_mem (hx p) (hx q))
    have h8 : ‖(x p - x q).2‖ * (C + 1) < δ := (lt_div_iff₀ (by positivity)).1 h6
    have h9 := norm_nonneg (x p - x q).2
    have h10 := mul_nonneg h9 hC0
    rw [dist_eq_norm, Prod.norm_def]
    exact max_lt (by linarith) (by linarith)
  obtain ⟨z, hz⟩ := cauchySeq_tendsto_of_complete hcau
  refine ⟨z, hX.mem_of_tendsto hz (Eventually.of_forall hx), fun y hy => ?_⟩
  have h1 : Tendsto (fun n => A (x n)) atTop (𝓝 (A z)) := ((Af_continuous hN w0 ρ G0).tendsto z).comp hz
  rw [show (fun n => A (x n)) = u from funext hxu] at h1
  rw [tendsto_nhds_unique h1 hu]
  exact hI y hy

theorem weak_eq (hN : Nice F D gap) {w0 ρ : H₁} {G0 : H₂} {X0 : Submodule ℝ (H₁ × H₂)} {x : H₁ × H₂} (hx : x ∈ X0)
    (hmin : ∀ y ∈ X0, Af F w0 ρ G0 x ≤ Af F w0 ρ G0 y) (y : H₁ × H₂) (hy : y ∈ X0) :
    inner ℝ (D (G0 + x.2)) y.2 + inner ℝ ρ y.1 = 0 := by
  obtain ⟨C, -, hC⟩ := hN.upper
  set L := inner ℝ (D (G0 + x.2)) y.2 + inner ℝ ρ y.1 with hL
  have h : ∀ t : ℝ, 0 ≤ C * ‖y.2‖ ^ 2 * (t * t) + L * t + 0 := by
    intro t
    have h1 := hmin (x + t • y) (X0.add_mem hx (X0.smul_mem t hy))
    have h2 := hC (G0 + x.2) (G0 + (x + t • y).2)
    have e : G0 + (x + t • y).2 - (G0 + x.2) = t • y.2 := by
      simp only [Prod.snd_add, Prod.smul_snd]; abel
    rw [e, real_inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs] at h2
    have e2 : inner ℝ ρ (w0 + (x + t • y).1) = inner ℝ ρ (w0 + x.1) + t * inner ℝ ρ y.1 := by
      simp only [Prod.fst_add, Prod.smul_fst, inner_add_right, real_inner_smul_right]; ring
    unfold Af at h1
    rw [e2] at h1
    rw [hL]
    linarith
  have h3 := discrim_le_zero h
  unfold discrim at h3
  have : L ^ 2 ≤ 0 := by linarith
  exact pow_eq_zero_iff (two_ne_zero) |>.1 (le_antisymm this (sq_nonneg _))

/-- the weak equation gives back the gap: only one minimiser -/
theorem unique_min (hN : Nice F D gap) {w0 ρ : H₁} {G0 : H₂} {X0 : Submodule ℝ (H₁ × H₂)} {C : ℝ}
    (hC : ∀ x ∈ X0, ‖x.1‖ ≤ C * ‖x.2‖) {x : H₁ × H₂} (hx : x ∈ X0)
    (hw : ∀ y ∈ X0, inner ℝ (D (G0 + x.2)) y.2 + inner ℝ ρ y.1 = 0) (y : H₁ × H₂) (hy : y ∈ X0)
    (hle : Af F w0 ρ G0 y ≤ Af F w0 ρ G0 x) : y = x := by
  have h1 := hN.lower (G0 + x.2) (G0 + y.2)
  rw [show G0 + y.2 - (G0 + x.2) = (y - x).2 by rw [Prod.snd_sub]; abel] at h1
  have h2 := hw _ (X0.sub_mem hy hx)
  have h3 : inner ℝ ρ (w0 + y.1) = inner ℝ ρ (w0 + x.1) + inner ℝ ρ (y - x).1 := by
    rw [← inner_add_right, Prod.fst_sub]; congr 1; abel
  unfold Af at hle
  have h4 : gap (y - x).2 ≤ 0 := by linarith
  have h5 : ‖(y - x).2‖ ≤ 0 := le_of_forall_pos_lt_add fun δ hδ => by
    obtain ⟨θ, hθ, hs⟩ := hN.small δ hδ
    simpa using hs _ (h4.trans_lt hθ)
  have h6 : ‖(y - x).2‖ = 0 := le_antisymm h5 (norm_nonneg _)
  have h7 := hC _ (X0.sub_mem hy hx)
  rw [h6, mul_zero] at h7
  refine sub_eq_zero.1 (Prod.ext ?_ ?_)
  · exact norm_le_zero_iff.1 h7
  · exact norm_le_zero_iff.1 h5

end GRD1.PA
