import GRD1_G1

/-! GRD1, the solver's own cell masses, second part: bounded densities that are continuous at almost every point, in the mean square. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1
namespace PG
variable {X Z : ℝ} (g : Grid X Z)
/-- the mass error per volume in each cell -/
def err (ρ : ℝ × ℝ → ℝ) (i j : ℕ) : ℝ := (g.gauss ρ i j - ∫ p in g.R.cell i ×ˢ g.z.cell j, ρ p ∂mu X Z) / (g.ring i * g.z.d j)
theorem err_sq (ρ : ℝ × ℝ → ℝ) : ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N,
    (g.gauss ρ i j - ∫ p in g.R.cell i ×ˢ g.z.cell j, ρ p ∂mu X Z) ^ 2 / (g.ring i * g.z.d j) = ∫ p, g.pot (err g ρ) p ^ 2 ∂mu X Z := by
  rw [g.int_pot_sq]
  refine Finset.sum_congr rfl fun i hi => Finset.sum_congr rfl fun j hj => ?_
  have hV := (vol_pos g (Finset.mem_range.1 hi) (Finset.mem_range.1 hj)).ne'
  unfold err
  generalize g.ring i * g.z.d j = V at hV ⊢
  field_simp
theorem err_le {ρ : ℝ × ℝ → ℝ} (hρ : Integrable ρ (mu X Z)) {i j : ℕ} (hi : i < g.R.N) (hj : j < g.z.N) {r η : ℝ}
    (h : ∀ p ∈ g.R.cell i ×ˢ g.z.cell j, |ρ p - r| ≤ η) : |err g ρ i j| ≤ 2 * η := by
  have hV := vol_pos g hi hj
  unfold err
  rw [abs_div, abs_of_pos hV, div_le_iff₀ hV]
  exact gauss_err g hρ hi hj h
theorem pot_of_mem (v : ℕ → ℕ → ℝ) {i j : ℕ} (hi : i < g.R.N) (hj : j < g.z.N) {p : ℝ × ℝ} (hp : p ∈ g.R.cell i ×ˢ g.z.cell j) :
    g.pot v p = v i j := step_of_mem g.R.disj_cell g.z.disj_cell hi hj hp
end PG

theorem gaussMassL2 : GaussMassL2 := by
  intro X Z _ _ ρ hm hB hc ε hε
  obtain ⟨B, hB⟩ := hB
  have hρ : Integrable ρ (mu X Z) := Integrable.of_bound hm.aestronglyMeasurable B (Eventually.of_forall hB)
  by_contra hno
  push Not at hno
  choose g hg hbad using fun n : ℕ => hno (1 / ((n : ℝ) + 1)) Nat.one_div_pos_of_nat
  have hcell : ∀ᵐ p ∂mu X Z, ∀ n, (∃ i < (g n).R.N, p.1 ∈ (g n).R.cell i) ∧ ∃ j < (g n).z.N, p.2 ∈ (g n).z.cell j :=
    ae_all_iff.2 fun n => ae_prod (g n).R.ae_cell (g n).z.ae_cell
  have hlim : Tendsto (fun n => ∫ p, (g n).pot (PG.err (g n) ρ) p ^ 2 ∂mu X Z) atTop (𝓝 (∫ _, (0 : ℝ) ∂mu X Z)) := by
    refine tendsto_integral_of_dominated_convergence (fun _ => (2 * B) ^ 2)
      (fun n => ((g n).memLp_pot _ 2).aestronglyMeasurable.pow 2) (integrable_const _) (fun n => ?_) ?_
    · filter_upwards [hcell] with p hp
      obtain ⟨⟨i, hi, h1⟩, j, hj, h2⟩ := hp n
      rw [PG.pot_of_mem (g n) _ hi hj ⟨h1, h2⟩, norm_pow, Real.norm_eq_abs]
      exact pow_le_pow_left₀ (abs_nonneg _) (PG.err_le (g n) hρ hi hj (r := 0) fun q _ => by rw [sub_zero]; exact hB q) 2
    · filter_upwards [hcell, hc] with p hp hcp
      have key : Tendsto (fun n => (g n).pot (PG.err (g n) ρ) p) atTop (𝓝 0) := by
        rw [Metric.tendsto_atTop]
        intro η hη
        obtain ⟨δ, hδ, H⟩ := Metric.continuousAt_iff.1 hcp (η / 4) (by positivity)
        obtain ⟨n₀, hn₀⟩ := exists_nat_one_div_lt hδ
        refine ⟨n₀, fun n hn => ?_⟩
        have hnδ : 1 / ((n : ℝ) + 1) < δ := (Nat.one_div_le_one_div hn).trans_lt hn₀
        obtain ⟨⟨i, hi, h1⟩, j, hj, h2⟩ := hp n
        rw [PG.pot_of_mem (g n) _ hi hj ⟨h1, h2⟩, Real.dist_eq, sub_zero]
        have h := PG.err_le (g n) hρ hi hj (r := ρ p) (η := η / 4) fun q hq => by
          have h3 : dist q p < δ := by
            rw [Prod.dist_eq]
            exact max_lt ((PG.cell_dist _ hq.1 h1).trans_le (((hg n).1.1 i hi).trans hnδ.le))
              ((PG.cell_dist _ hq.2 h2).trans_le (((hg n).2.1 j hj).trans hnδ.le))
          have h4 := H h3
          rw [Real.dist_eq] at h4; exact h4.le
        linarith
      simpa using key.pow 2
  rw [integral_zero] at hlim
  obtain ⟨n, hn⟩ := (hlim.eventually (gt_mem_nhds (show (0 : ℝ) < ε ^ 2 by positivity))).exists
  refine hbad n ?_
  unfold Grid.MassL2
  rw [PG.err_sq]; exact hn.le
end GRD1
#print axioms GRD1.gaussMassL2
