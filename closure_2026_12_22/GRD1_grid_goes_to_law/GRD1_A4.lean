import GRD1_A3

/-! GRD1, part A, file 4. Convergence of nearly least states, Gamma-convergence, and the main theorem `GRD1.abstractLimit`. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PA
variable {H₁ H₂ : Type*} [NormedAddCommGroup H₁] [InnerProductSpace ℝ H₁] [NormedAddCommGroup H₂] [InnerProductSpace ℝ H₂]
  {F : H₂ → ℝ} {D : H₂ → H₂} {gap : H₂ → ℝ} {σ S : Type*} [Fintype σ] {α : σ → ℝ} {ρ w0 : H₁} {G0 : H₂}
  {P : ℕ → S → H₁} {T : ℕ → σ → S → H₂} {En : ℕ → S → ℝ} {ε : ℕ → ℝ} {X0 : Submodule ℝ (H₁ × H₂)}

/-- weak limits of bounded states stay in the class -/
def WeakIn (X0 : Submodule ℝ (H₁ × H₂)) (w0 : H₁) (G0 : H₂) (P : ℕ → S → H₁) (T : ℕ → σ → S → H₂) : Prop :=
  ∀ 𝒰 : Ultrafilter ℕ, (𝒰 : Filter ℕ) ≤ atTop → ∀ v : ℕ → S, (∃ C : ℝ, ∀ᶠ n in (𝒰 : Filter ℕ), ∀ s, ‖T n s (v n)‖ ≤ C) → ∃ x ∈ X0,
    (∀ y, Tendsto (fun n => inner ℝ y (P n (v n))) 𝒰 (𝓝 (inner ℝ y (w0 + x.1)))) ∧
    ∀ s y, Tendsto (fun n => inner ℝ y (T n s (v n))) 𝒰 (𝓝 (inner ℝ y (G0 + x.2)))

theorem near_min [Nonempty σ] (hN : Nice F D gap) (hα : ∀ s, 0 < α s) (hα1 : ∑ s, α s = 1) (hε : Tendsto ε atTop (𝓝 0))
    (hE : Close F α ρ P T En ε) (hW : WeakIn X0 w0 G0 P T) {C : ℝ} (hC0 : 0 ≤ C)
    (hC : ∀ n v v', ‖P n v - P n v'‖ ≤ C * ∑ s, ‖T n s v - T n s v'‖)
    {x : H₁ × H₂} (hx : x ∈ X0) (hw : ∀ y ∈ X0, inner ℝ (D (G0 + x.2)) y.2 + inner ℝ ρ y.1 = 0)
    {r : ℕ → S} (hrP : Tendsto (fun n => P n (r n)) atTop (𝓝 (w0 + x.1))) (hrT : ∀ s, Tendsto (fun n => T n s (r n)) atTop (𝓝 (G0 + x.2)))
    {v : ℕ → S} {η : ℕ → ℝ} (hη : Tendsto η atTop (𝓝 0)) (hv : ∀ᶠ n in atTop, ∀ v', En n (v n) ≤ En n v' + η n) :
    Tendsto (fun n => En n (v n)) atTop (𝓝 (Af F w0 ρ G0 x)) ∧ Tendsto (fun n => P n (v n)) atTop (𝓝 (w0 + x.1)) ∧
      ∀ s, Tendsto (fun n => T n s (v n)) atTop (𝓝 (G0 + x.2)) := by
  have hup : Tendsto (fun n => En n (r n) + η n) atTop (𝓝 (Af F w0 ρ G0 x)) := by
    simpa [Af] using (energy_lim hN hα1 hε hE hrP hrT).add hη
  -- the potential is controlled by the fields
  have hPB : ∃ B, 0 ≤ B ∧ ∀ᶠ n in atTop, ‖P n (v n)‖ ≤ B * (1 + ∑ s, ‖T n s (v n)‖) := by
    have h1 : Tendsto (fun n => ‖P n (r n)‖ + C * ∑ s, ‖T n s (r n)‖) atTop (𝓝 (‖w0 + x.1‖ + C * ∑ _s : σ, ‖G0 + x.2‖)) :=
      hrP.norm.add ((tendsto_finsetSum _ fun s _ => (hrT s).norm).const_mul C)
    set b := ‖w0 + x.1‖ + C * ∑ _s : σ, ‖G0 + x.2‖ with hb
    have hb0 : 0 ≤ b := by positivity
    refine ⟨b + 1 + C, by positivity, ?_⟩
    filter_upwards [h1.eventually (gt_mem_nhds (lt_add_one b))] with n h2
    have h3 : ‖P n (v n)‖ ≤ ‖P n (r n)‖ + ‖P n (v n) - P n (r n)‖ := by
      have := norm_add_le (P n (r n)) (P n (v n) - P n (r n)); rwa [add_sub_cancel] at this
    have h4 : ∑ s, ‖T n s (v n) - T n s (r n)‖ ≤ ∑ s, ‖T n s (v n)‖ + ∑ s, ‖T n s (r n)‖ := by
      rw [← Finset.sum_add_distrib]; exact Finset.sum_le_sum fun s _ => norm_sub_le _ _
    have h5 := mul_le_mul_of_nonneg_left h4 hC0
    have h6 : 0 ≤ ∑ s, ‖T n s (v n)‖ := Finset.sum_nonneg fun _ _ => norm_nonneg _
    have h7 := hC n (v n) (r n)
    have h8 := mul_nonneg (show 0 ≤ b + 1 by positivity) h6
    linarith
  obtain ⟨B, hB, hPB⟩ := hPB
  obtain ⟨M, hM⟩ := field_bound hN hα hα1 hε hE hB (Af F w0 ρ G0 x + 1)
  have hTb : ∀ᶠ n in atTop, ∀ s, ‖T n s (v n)‖ ≤ M := by
    filter_upwards [hM, hPB, hv, hup.eventually (gt_mem_nhds (lt_add_one _))] with n h1 h2 h3 h4
    exact h1 (v n) h2 ((h3 (r n)).trans h4.le)
  have hPb : ∀ᶠ n in atTop, ‖P n (v n)‖ ≤ B * (1 + ∑ _s : σ, M) := by
    filter_upwards [hPB, hTb] with n h1 h2
    exact h1.trans (mul_le_mul_of_nonneg_left (by have := Finset.sum_le_sum fun s (_ : s ∈ Finset.univ) => h2 s; linarith) hB)
  have key : ∀ 𝒰 : Ultrafilter ℕ, (𝒰 : Filter ℕ) ≤ atTop →
      Tendsto (fun n => En n (v n)) 𝒰 (𝓝 (Af F w0 ρ G0 x)) ∧ ∀ s, Tendsto (fun n => T n s (v n)) 𝒰 (𝓝 (G0 + x.2)) := by
    intro 𝒰 h𝒰
    obtain ⟨x', hx', hwP, hwT⟩ := hW 𝒰 h𝒰 v ⟨M, h𝒰 hTb⟩
    obtain ⟨L, hL, hLE⟩ := lower_lim hN hα hα1 hε hE h𝒰 (h𝒰 hTb) (h𝒰 hPb) (G0 + x.2) (hwP ρ) (fun s => hwT s _)
    have e : F (G0 + x.2) + inner ℝ (D (G0 + x.2)) (G0 + x'.2 - (G0 + x.2)) + inner ℝ ρ (w0 + x'.1) = Af F w0 ρ G0 x := by
      have h1 := hw _ (X0.sub_mem hx' hx)
      rw [show G0 + x'.2 - (G0 + x.2) = (x' - x).2 by rw [Prod.snd_sub]; abel,
        show w0 + x'.1 = w0 + x.1 + (x' - x).1 by rw [Prod.fst_sub]; abel, inner_add_right ρ (w0 + x.1)]
      unfold Af; linarith
    rw [e] at hL
    have hup' := hup.mono_left h𝒰
    have hg0 : ∀ n s, 0 ≤ α s * gap (T n s (v n) - (G0 + x.2)) := fun n s => mul_nonneg (hα s).le (hN.gap_nonneg _)
    have hEn : Tendsto (fun n => En n (v n)) 𝒰 (𝓝 (Af F w0 ρ G0 x)) := by
      refine tendsto_of_tendsto_of_tendsto_of_le_of_le' hL hup' (Eventually.of_forall fun n => ?_) ?_
      · have := Finset.sum_nonneg fun s (_ : s ∈ Finset.univ) => hg0 n s
        linarith [hLE n]
      · filter_upwards [h𝒰 hv] with n h1 using h1 (r n)
    refine ⟨hEn, fun s => ?_⟩
    have h1 : Tendsto (fun n => En n (v n) - L n) 𝒰 (𝓝 0) := by simpa using hEn.sub hL
    refine Metric.tendsto_nhds.2 fun δ hδ => ?_
    obtain ⟨θ, hθ, hs⟩ := hN.small δ hδ
    filter_upwards [h1.eventually (gt_mem_nhds (mul_pos (hα s) hθ))] with n h2
    rw [dist_eq_norm]
    refine hs _ (lt_of_mul_lt_mul_left ?_ (hα s).le)
    have h3 := Finset.single_le_sum (f := fun s => α s * gap (T n s (v n) - (G0 + x.2))) (fun s _ => hg0 n s) (Finset.mem_univ s)
    exact lt_of_le_of_lt h3 (by linarith [hLE n])
  have hT : ∀ s, Tendsto (fun n => T n s (v n)) atTop (𝓝 (G0 + x.2)) := fun s =>
    (tendsto_iff_ultrafilter _ _ _).2 fun 𝒰 h𝒰 => (key 𝒰 h𝒰).2 s
  refine ⟨(tendsto_iff_ultrafilter _ _ _).2 fun 𝒰 h𝒰 => (key 𝒰 h𝒰).1, ?_, hT⟩
  have h1 : Tendsto (fun n => C * ∑ s, ‖T n s (v n) - T n s (r n)‖) atTop (𝓝 0) := by
    have h2 : Tendsto (fun n => ∑ s, ‖T n s (v n) - T n s (r n)‖) atTop (𝓝 (∑ _s : σ, ‖G0 + x.2 - (G0 + x.2)‖)) :=
      tendsto_finsetSum _ fun s _ => ((hT s).sub (hrT s)).norm
    simpa using h2.const_mul C
  have h3 := squeeze_zero_norm (fun n => hC n (v n) (r n)) h1
  simpa using h3.add hrP

theorem gamma_lower [Nonempty σ] (hN : Nice F D gap) (hα : ∀ s, 0 < α s) (hα1 : ∑ s, α s = 1) (hε : Tendsto ε atTop (𝓝 0))
    (hE : Close F α ρ P T En ε) (hW : WeakIn X0 w0 G0 P T) {w' : H₁} {v : ℕ → S} (hP : Tendsto (fun n => P n (v n)) atTop (𝓝 w'))
    {c : ℝ} (hc : ∃ᶠ n in atTop, En n (v n) ≤ c) : ∃ x' ∈ X0, w0 + x'.1 = w' ∧ Af F w0 ρ G0 x' ≤ c := by
  have hPb : ∀ᶠ n in atTop, ‖P n (v n)‖ ≤ ‖w'‖ + 1 :=
    (hP.norm.eventually (gt_mem_nhds (lt_add_one _))).mono fun _ h => h.le
  obtain ⟨M, hM⟩ := field_bound hN hα hα1 hε hE (show 0 ≤ ‖w'‖ + 1 by positivity) c
  have hne : NeBot (atTop ⊓ 𝓟 {n | En n (v n) ≤ c}) := frequently_mem_iff_neBot.1 hc
  set 𝒰 := Ultrafilter.of (atTop ⊓ 𝓟 {n | En n (v n) ≤ c})
  have h0 : (𝒰 : Filter ℕ) ≤ atTop ⊓ 𝓟 {n | En n (v n) ≤ c} := Ultrafilter.of_le _
  have h𝒰 : (𝒰 : Filter ℕ) ≤ atTop := h0.trans inf_le_left
  have hcU : ∀ᶠ n in (𝒰 : Filter ℕ), En n (v n) ≤ c := le_principal_iff.1 (h0.trans inf_le_right)
  have hTb : ∀ᶠ n in (𝒰 : Filter ℕ), ∀ s, ‖T n s (v n)‖ ≤ M := by
    filter_upwards [h𝒰 hM, h𝒰 hPb, hcU] with n h1 h2 h3
    refine h1 (v n) (h2.trans (le_mul_of_one_le_right (by positivity) ?_)) h3
    exact le_add_of_nonneg_right (Finset.sum_nonneg fun _ _ => norm_nonneg _)
  obtain ⟨x', hx', hwP, hwT⟩ := hW 𝒰 h𝒰 v ⟨M, hTb⟩
  refine ⟨x', hx', ?_, ?_⟩
  · refine ext_inner_left ℝ fun y => ?_
    exact tendsto_nhds_unique (hwP y) (tendsto_const_nhds.inner (hP.mono_left h𝒰))
  · obtain ⟨L, hL, hLE⟩ := lower_lim hN hα hα1 hε hE h𝒰 hTb (h𝒰 hPb) (G0 + x'.2) (hwP ρ) (fun s => hwT s _)
    rw [sub_self, inner_zero_right, add_zero] at hL
    refine le_of_tendsto hL ?_
    filter_upwards [hcU] with n h1
    have := Finset.sum_nonneg fun s (_ : s ∈ Finset.univ) => mul_nonneg (hα s).le (hN.gap_nonneg (T n s (v n) - (G0 + x'.2)))
    linarith [hLE n]

end GRD1.PA

open GRD1.PA in
/-- PART A -/
theorem GRD1.abstractLimit (K : SOB1.Coef) : GRD1.AbstractLimit K := by
  intro Ω _ μ _ d σ _ _ α hα hα1 X0 hX hC w0 G0 ρ S P T En ε hε hE hR hW hPT A
  have hN : Nice (Fi (E := GRD1.Ve d) μ K) (Di K) (gapi μ K) := nice K
  obtain ⟨C, hC⟩ := hC
  obtain ⟨C', hC'⟩ := hPT
  have hC1 : ∀ x ∈ X0, ‖x.1‖ ≤ |C| * ‖x.2‖ := fun x hx =>
    (hC x hx).trans (mul_le_mul_of_nonneg_right (le_abs_self C) (norm_nonneg _))
  have hC2 : ∀ n v v', ‖P n v - P n v'‖ ≤ |C'| * ∑ s, ‖T n s v - T n s v'‖ := fun n v v' =>
    (hC' n v v').trans (mul_le_mul_of_nonneg_right (le_abs_self C') (Finset.sum_nonneg fun _ _ => norm_nonneg _))
  have hE' : Close (Fi (E := GRD1.Ve d) μ K) α ρ P T En ε := hE
  have hW' : WeakIn X0 w0 G0 P T := hW
  obtain ⟨x, hx, hmin⟩ := exists_min hN w0 ρ G0 X0 hX (abs_nonneg C) hC1
  have hw := weak_eq hN hx hmin
  obtain ⟨r, hrP, hrT⟩ := recovery (hR x hx)
  refine ⟨x, hx, hmin, fun x' hx' h => unique_min hN hC1 hx hw x' hx' h, fun y hy => ?_, fun v η hη hv => ?_,
    fun w' v hP c hc => gamma_lower hN hα hα1 hε hE' hW' hP hc, fun x' hx' => ?_⟩
  · have hae : (fun t => inner ℝ ((Di K (G0 + x.2)) t) (y.2 t)) =ᵐ[μ] fun t => inner ℝ (K.Df ((G0 + x.2 : Lp (GRD1.Ve d) 2 μ) t)) (y.2 t) := by
      filter_upwards [Di_ae K (G0 + x.2)] with t ht
      rw [ht]
    refine ⟨(L2.integrable_inner (𝕜 := ℝ) (Di K (G0 + x.2)) y.2).congr hae, ?_⟩
    rw [← integral_congr_ae hae, ← L2.inner_def]
    exact hw y hy
  · exact near_min hN hα hα1 hε hE' hW' (abs_nonneg C') hC2 hx hw hrP hrT hη hv
  · obtain ⟨r', h1, h2⟩ := recovery (hR x' hx')
    exact ⟨r', h1, h2, energy_lim hN hα1 hε hE' h1 h2⟩

#print axioms GRD1.abstractLimit
