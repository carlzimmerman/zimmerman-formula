import GRD1_J2
import Mathlib.Analysis.Calculus.BumpFunction.FiniteDimension

/-! GRD1: the altered statements M1, M2 and M4 of FROZEN_CRITERIA.md are false. Each refutation uses the true target for the true lattice: one lattice cannot go to two laws.
(M3, the grid without the neighbour condition, is tested in numbers: grd1_twin.py.) -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.Alt
open PJ
variable {X Z : ℝ}

/-- the last clause of target 1: the lattice with energy El goes to (A, w, G), the fields taken with the wall values b -/
def Lim (X Z : ℝ) (ρ : ℝ × ℝ → ℝ) (El : Grid X Z → (ℕ → ℕ → ℝ) → (ℕ → ℕ → ℝ) → ℝ) (b : ℝ × ℝ → ℝ) (A : ℝ) (w : ℝ × ℝ → ℝ) (G : ℝ × ℝ → Ve 2) : Prop :=
  ∀ ε > 0, ∃ e > 0, ∀ g : Grid X Z, g.Fine e → ∀ M, g.Mass ρ M e →
    (∃ v, ∀ v', El g M v ≤ El g M v') ∧
    (∀ v₁ v₂, (∀ v', El g M v₁ ≤ El g M v') → (∀ v', El g M v₂ ≤ El g M v') → ∀ i < g.R.N, ∀ j < g.z.N, v₁ i j = v₂ i j) ∧
    ∀ v, (∀ v', El g M v ≤ El g M v' + e) →
      |El g M v - A| ≤ ε ∧
      eLpNorm (fun p => g.pot v p - w p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
      eLpNorm (fun p => g.fieldR b v p - G p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
      eLpNorm (fun p => g.fieldz b v p - G p) 2 (mu X Z) ≤ ENNReal.ofReal ε

/-- target 1 with four things open: the lattice's energy El, the wall values bl that the lattice uses, the law's energy Al, and the source τ ρ of the law's equation -/
def Shape (K : SOB1.Coef) (El : ∀ X Z : ℝ, (ℝ × ℝ → ℝ) → Grid X Z → (ℕ → ℕ → ℝ) → (ℕ → ℕ → ℝ) → ℝ) (bl : (ℝ × ℝ → ℝ) → ℝ × ℝ → ℝ)
    (Al : ∀ _ _ : ℝ, (ℝ × ℝ → ℝ) → (ℝ × ℝ → ℝ) → (ℝ × ℝ → Ve 2) → ℝ) (τ : (ℝ × ℝ → ℝ) → ℝ × ℝ → ℝ) : Prop :=
  ∀ X Z : ℝ, 0 < X → 0 < Z → ∀ ρ : ℝ × ℝ → ℝ, Continuous ρ → ∀ b : ℝ × ℝ → ℝ, ContDiff ℝ 1 b →
  ∃ (w : ℝ × ℝ → ℝ) (G : ℝ × ℝ → Ve 2), Potential X Z b w G ∧
    (∀ w' G', Potential X Z b w' G' → Al X Z ρ w G ≤ Al X Z ρ w' G') ∧
    (∀ w' G', Potential X Z b w' G' → Al X Z ρ w' G' ≤ Al X Z ρ w G → w' =ᵐ[mu X Z] w ∧ G' =ᵐ[mu X Z] G) ∧
    (∀ φ, Test X Z φ → Integrable (fun p => inner ℝ (K.Df (G p)) (grad φ p)) (mu X Z) ∧
      (∫ p, inner ℝ (K.Df (G p)) (grad φ p) ∂mu X Z) = - ∫ p, τ ρ p * φ p ∂mu X Z) ∧
    Lim X Z ρ (El X Z b) (bl b) (Al X Z ρ w G) w G

/-- with nothing altered this is the frozen target 1, letter for letter -/
theorem shape_frozen (K : SOB1.Coef) :
    Shape K (fun _ _ b g M v => g.energy K b M v) (fun b => b) (fun X Z ρ w G => aqual K X Z ρ w G) (fun ρ => ρ) = SolverGoesToLaw K := rfl

/-- the solver's energy with every face carrying its full volume -/
def full {X Z : ℝ} (g : Grid X Z) (K : SOB1.Coef) (b : ℝ × ℝ → ℝ) (M v : ℕ → ℕ → ℝ) : ℝ :=
  (∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.R.f (i + 1) * g.z.d j * g.R.gap i * K.Pf (g.faceR b v i j))
  + (∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, g.ring i * g.z.gap j * K.Pf (g.facez b v i j))
  + (∑ i ∈ Finset.range g.R.N, g.ring i * g.z.c 0 * K.Pf (g.plane v i))
  + ∑ i ∈ Finset.range g.R.N, ∑ j ∈ Finset.range g.z.N, M i j * v i j

/-- M1: every face carries its full volume instead of half -/
def M1 (K : SOB1.Coef) : Prop := Shape K (fun _ _ b g M v => full g K b M v) (fun b => b) (fun X Z ρ w G => aqual K X Z ρ w G) (fun ρ => ρ)
/-- M2: the wall values are left out of the lattice (0 in place of b) -/
def M2 (K : SOB1.Coef) : Prop :=
  Shape K (fun _ _ _ g M v => g.energy K (fun _ => 0) M v) (fun _ _ => 0) (fun X Z ρ w G => aqual K X Z ρ w G) (fun ρ => ρ)
/-- M4: the mass term of the law's energy has the other sign -/
def M4 (K : SOB1.Coef) : Prop :=
  Shape K (fun _ _ b g M v => g.energy K b M v) (fun b => b) (fun X Z ρ w G => (∫ p, K.Pf (G p) ∂mu X Z) - ∫ p, ρ p * w p ∂mu X Z) (fun ρ => ρ)
/-- M4b: the other sign in the law's energy and in the law's equation, so that the law's side is sound by itself -/
def M4b (K : SOB1.Coef) : Prop :=
  Shape K (fun _ _ b g M v => g.energy K b M v) (fun b => b) (fun X Z ρ w G => aqual K X Z (fun p => - ρ p) w G) (fun ρ p => - ρ p)

/-! ### Tools -/
section Close
variable {E : Type} [NormedAddCommGroup E]
theorem ae_eq_of_close {f k : ℝ × ℝ → E} (hf : MemLp f 2 (mu X Z)) (hk : MemLp k 2 (mu X Z))
    (h : ∀ ε > 0, ∃ q : ℝ × ℝ → E, MemLp q 2 (mu X Z) ∧ eLpNorm (fun p => q p - f p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
      eLpNorm (fun p => q p - k p) 2 (mu X Z) ≤ ENNReal.ofReal ε) : f =ᵐ[mu X Z] k := by
  have h0 : eLpNorm (f - k) 2 (mu X Z) = 0 := by
    refine le_antisymm (ENNReal.le_of_forall_pos_le_add fun ε hε _ => ?_) bot_le
    obtain ⟨q, hq, h1, h2⟩ := h (ε / 2 : ℝ) (by have : (0 : ℝ) < ε := hε; positivity)
    have e : f - k = (fun p => q p - k p) - fun p => q p - f p := by funext p; simp only [Pi.sub_apply]; abel
    rw [zero_add, e]
    refine (eLpNorm_sub_le (hq.sub hk).1 (hq.sub hf).1 (by norm_num)).trans ((add_le_add h2 h1).trans ?_)
    rw [← ENNReal.ofReal_add (by positivity) (by positivity), add_halves, ENNReal.ofReal_coe_nnreal]
  have := (eLpNorm_eq_zero_iff (hf.sub hk).1 (by norm_num)).1 h0
  filter_upwards [this] with p hp
  exact sub_eq_zero.1 hp
end Close

/-- one lattice does not go to two limits -/
theorem lim_unique (hX : 0 < X) (hZ : 0 < Z) {ρ : ℝ × ℝ → ℝ} {El : Grid X Z → (ℕ → ℕ → ℝ) → (ℕ → ℕ → ℝ) → ℝ} {b : ℝ × ℝ → ℝ} {A₁ A₂ : ℝ}
    {w₁ w₂ : ℝ × ℝ → ℝ} {G₁ G₂ : ℝ × ℝ → Ve 2} (h₁ : Lim X Z ρ El b A₁ w₁ G₁) (h₂ : Lim X Z ρ El b A₂ w₂ G₂)
    (hw₁ : MemLp w₁ 2 (mu X Z)) (hw₂ : MemLp w₂ 2 (mu X Z)) (hG₁ : MemLp G₁ 2 (mu X Z)) (hG₂ : MemLp G₂ 2 (mu X Z)) :
    w₁ =ᵐ[mu X Z] w₂ ∧ G₁ =ᵐ[mu X Z] G₂ := by
  obtain ⟨g, e, he, hg⟩ := exists_grids hX hZ
  have key : ∀ ε > 0, ∃ (g : Grid X Z) (v : ℕ → ℕ → ℝ), (eLpNorm (fun p => g.pot v p - w₁ p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
      eLpNorm (fun p => g.pot v p - w₂ p) 2 (mu X Z) ≤ ENNReal.ofReal ε) ∧ eLpNorm (fun p => g.fieldR b v p - G₁ p) 2 (mu X Z) ≤ ENNReal.ofReal ε ∧
      eLpNorm (fun p => g.fieldR b v p - G₂ p) 2 (mu X Z) ≤ ENNReal.ofReal ε := by
    intro ε hε
    obtain ⟨e₁, p₁, H₁⟩ := h₁ ε hε
    obtain ⟨e₂, p₂, H₂⟩ := h₂ ε hε
    obtain ⟨n, n₁, n₂⟩ := ((fine_ev he hg p₁).and (fine_ev he hg p₂)).exists
    have mass : ∀ e' : ℝ, 0 < e' → (g n).Mass ρ (fun i j => ∫ p in (g n).R.cell i ×ˢ (g n).z.cell j, ρ p ∂mu X Z) e' := by
      intro e' h' i hi j hj
      rw [sub_self, abs_zero]; exact mul_nonneg h'.le (mul_nonneg ((g n).ring_pos hi).le ((g n).z.d_pos hj).le)
    obtain ⟨⟨v, hv⟩, -, c₁⟩ := H₁ (g n) n₁ _ (mass e₁ p₁)
    obtain ⟨-, -, c₂⟩ := H₂ (g n) n₂ _ (mass e₂ p₂)
    have a₁ := c₁ v fun v' => (hv v').trans (by linarith)
    have a₂ := c₂ v fun v' => (hv v').trans (by linarith)
    exact ⟨g n, v, ⟨a₁.2.1, a₂.2.1⟩, a₁.2.2.1, a₂.2.2.1⟩
  constructor
  · refine ae_eq_of_close hw₁ hw₂ fun ε hε => ?_
    obtain ⟨g, v, h, -⟩ := key ε hε
    exact ⟨g.pot v, g.memLp_pot v 2, h⟩
  · refine ae_eq_of_close hG₁ hG₂ fun ε hε => ?_
    obtain ⟨g, v, -, h⟩ := key ε hε
    exact ⟨g.fieldR b v, g.memLp_fieldR b v 2, h⟩

/-- a test function with a positive integral -/
theorem exists_test (hX : 0 < X) (hZ : 0 < Z) : ∃ φ, Test X Z φ ∧ 0 < ∫ p, φ p ∂mu X Z := by
  set m := min X Z with hm
  have m0 : 0 < m := lt_min hX hZ
  have mX : m ≤ X := min_le_left _ _
  have mZ : m ≤ Z := min_le_right _ _
  let f : ContDiffBump ((X / 2, Z / 2) : ℝ × ℝ) := ⟨m / 8, m / 4, by positivity, by linarith⟩
  have hc : ContDiff ℝ 1 f := f.contDiff
  refine ⟨f, ⟨hc, m / 4, by positivity, fun p hp => f.zero_of_le_dist ?_⟩, ?_⟩
  · show m / 4 ≤ dist p (X / 2, Z / 2)
    rw [Prod.dist_eq, le_max_iff, Real.dist_eq, Real.dist_eq]
    rcases hp with h | h
    · left; exact le_trans (by simp only; linarith) (le_abs_self _)
    · right; exact le_trans (by simp only; linarith) (le_abs_self _)
  · rw [integral_pos_iff_support_of_nonneg (fun p => f.nonneg) (integrable_mu hc.continuous), f.support_eq]
    have hb : Metric.ball ((X / 2, Z / 2) : ℝ × ℝ) f.rOut = Ioo (X / 2 - m / 4) (X / 2 + m / 4) ×ˢ Ioo (Z / 2 - m / 4) (Z / 2 + m / 4) := by
      rw [← ball_prod_same, Real.ball_eq_Ioo, Real.ball_eq_Ioo]
    have hr := mu_block (X := X) (Z := Z) (a := X / 2 - m / 4) (b := X / 2 + m / 4) (a' := Z / 2 - m / 4) (b' := Z / 2 + m / 4)
      (by linarith) (by linarith) (by linarith) (by linarith) (by linarith) (by linarith)
    have hp : 0 < (mu X Z).real (Metric.ball ((X / 2, Z / 2) : ℝ × ℝ) f.rOut) := by
      rw [hb, hr]
      have : ((X / 2 + m / 4) ^ 2 - (X / 2 - m / 4) ^ 2) / 2 * (Z / 2 + m / 4 - (Z / 2 - m / 4)) = X * m / 4 * (m / 2) := by ring
      rw [this]; positivity
    exact (ENNReal.toReal_pos_iff.1 hp).1

/-- the law with twice the coupling -/
def dbl (K : SOB1.Coef) : SOB1.Coef := ⟨2 * K.c, K.a0, by have := K.c_pos; positivity, K.a0_pos⟩
theorem Pf_dbl (K : SOB1.Coef) (x : Ve 2) : (dbl K).Pf x = 2 * K.Pf x := by simp only [SOB1.Coef.Pf, dbl]; ring
theorem Df_dbl (K : SOB1.Coef) (x : Ve 2) : (dbl K).Df x = (2 : ℝ) • K.Df x := by
  simp only [SOB1.Coef.Df, dbl, smul_smul]; congr 1; ring
theorem full_eq (g : Grid X Z) (K : SOB1.Coef) (b : ℝ × ℝ → ℝ) (M v : ℕ → ℕ → ℝ) : full g K b M v = g.energy (dbl K) b M v := by
  simp only [full, Grid.energy, Pf_dbl]
  congr 1; congr 1; congr 1
  · exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  · exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
  · exact Finset.sum_congr rfl fun i _ => by ring

/-! ### The refutations -/
theorem m1_false (K : SOB1.Coef) (hT : SolverGoesToLaw (dbl K)) : ¬ M1 K := by
  intro h
  obtain ⟨w₁, G₁, p₁, -, -, q₁, l₁⟩ := h 1 1 one_pos one_pos (fun _ => 1) continuous_const (fun _ => 0) contDiff_const
  obtain ⟨w₂, G₂, p₂, -, -, q₂, l₂⟩ := hT 1 1 one_pos one_pos (fun _ => 1) continuous_const (fun _ => 0) contDiff_const
  have e : (fun (g : Grid 1 1) M v => full g K (fun _ => 0) M v) = fun g M v => g.energy (dbl K) (fun _ => 0) M v := by
    funext g M v; exact full_eq g K _ M v
  have l₁' : Lim 1 1 (fun _ => 1) (fun (g : Grid 1 1) M v => full g K (fun _ => 0) M v) (fun _ => 0) (aqual K 1 1 (fun _ => 1) w₁ G₁) w₁ G₁ := l₁
  rw [e] at l₁'
  have hG := (lim_unique one_pos one_pos l₁' l₂ p₁.1 p₂.1 p₁.2.1 p₂.2.1).2
  obtain ⟨φ, hφ, pos⟩ := exists_test (X := 1) (Z := 1) one_pos one_pos
  have a₁ := (q₁ φ hφ).2
  have a₂ := (q₂ φ hφ).2
  have h2 : ∫ p, inner ℝ ((dbl K).Df (G₂ p)) (grad φ p) ∂mu 1 1 = 2 * ∫ p, inner ℝ (K.Df (G₁ p)) (grad φ p) ∂mu 1 1 := by
    rw [← integral_const_mul]
    refine integral_congr_ae ?_
    filter_upwards [hG] with p hp
    rw [hp, Df_dbl, real_inner_smul_left]
  rw [h2, a₁] at a₂
  simp only [one_mul] at a₂
  linarith

theorem m4_false (K : SOB1.Coef) (hT : SolverGoesToLaw K) : ¬ M4 K := by
  intro h
  obtain ⟨w₁, G₁, p₁, m₁, -, q₁, -⟩ := h 1 1 one_pos one_pos (fun _ => 1) continuous_const (fun _ => 0) contDiff_const
  obtain ⟨w₂, G₂, p₂, -, u₂, q₂, -⟩ := hT 1 1 one_pos one_pos (fun _ => -1) continuous_const (fun _ => 0) contDiff_const
  have e : ∀ w G, aqual K 1 1 (fun _ => -1) w G = (∫ p, K.Pf (G p) ∂mu 1 1) - ∫ p, (1 : ℝ) * w p ∂mu 1 1 := by
    intro w G
    unfold aqual
    rw [show (fun p => (-1 : ℝ) * w p) = fun p => -((1 : ℝ) * w p) from funext fun p => by ring, integral_neg]; ring
  have hG := (u₂ w₁ G₁ p₁ (by rw [e, e]; exact m₁ w₂ G₂ p₂)).2
  obtain ⟨φ, hφ, pos⟩ := exists_test (X := 1) (Z := 1) one_pos one_pos
  have a₁ := (q₁ φ hφ).2
  have a₂ := (q₂ φ hφ).2
  have h2 : ∫ p, inner ℝ (K.Df (G₂ p)) (grad φ p) ∂mu 1 1 = ∫ p, inner ℝ (K.Df (G₁ p)) (grad φ p) ∂mu 1 1 := by
    refine integral_congr_ae ?_
    filter_upwards [hG] with p hp
    rw [hp]
  have h3 : ∫ p, (-1 : ℝ) * φ p ∂mu 1 1 = - ∫ p, φ p ∂mu 1 1 := by
    rw [← integral_neg]; exact integral_congr_ae (Eventually.of_forall fun p => by ring)
  rw [h2, a₁, h3] at a₂
  simp only [one_mul] at a₂
  linarith

theorem m4b_false (K : SOB1.Coef) (hT : SolverGoesToLaw K) : ¬ M4b K := by
  intro h
  obtain ⟨w₁, G₁, p₁, -, -, q₁, l₁⟩ := h 1 1 one_pos one_pos (fun _ => 1) continuous_const (fun _ => 0) contDiff_const
  obtain ⟨w₂, G₂, p₂, -, -, q₂, l₂⟩ := hT 1 1 one_pos one_pos (fun _ => 1) continuous_const (fun _ => 0) contDiff_const
  have hG := (lim_unique one_pos one_pos l₁ l₂ p₁.1 p₂.1 p₁.2.1 p₂.2.1).2
  obtain ⟨φ, hφ, pos⟩ := exists_test (X := 1) (Z := 1) one_pos one_pos
  have a₁ := (q₁ φ hφ).2
  have a₂ := (q₂ φ hφ).2
  have h2 : ∫ p, inner ℝ (K.Df (G₂ p)) (grad φ p) ∂mu 1 1 = ∫ p, inner ℝ (K.Df (G₁ p)) (grad φ p) ∂mu 1 1 := by
    refine integral_congr_ae ?_
    filter_upwards [hG] with p hp
    rw [hp]
  have h3 : ∫ p, (-1 : ℝ) * φ p ∂mu 1 1 = - ∫ p, φ p ∂mu 1 1 := by
    rw [← integral_neg]; exact integral_congr_ae (Eventually.of_forall fun p => by ring)
  rw [h2, a₁, h3] at a₂
  simp only [one_mul] at a₂
  linarith

theorem m2_false (K : SOB1.Coef) (hT : SolverGoesToLaw K) (hD : Sampling) (hP : Poincare) : ¬ M2 K := by
  intro h
  have c1 : ContDiff ℝ 1 fun _ : ℝ × ℝ => (1 : ℝ) := contDiff_const
  have c0 : ContDiff ℝ 1 fun _ : ℝ × ℝ => (0 : ℝ) := contDiff_const
  obtain ⟨w₁, G₁, p₁, -, -, -, l₁⟩ := h 1 1 one_pos one_pos (fun _ => 1) continuous_const (fun _ => 1) c1
  obtain ⟨w₂, G₂, p₂, -, -, -, l₂⟩ := hT 1 1 one_pos one_pos (fun _ => 1) continuous_const (fun _ => 0) c0
  obtain ⟨hw, hG⟩ := lim_unique one_pos one_pos l₁ l₂ p₁.1 p₂.1 p₁.2.1 p₂.2.1
  obtain ⟨x, hx, x1, x2⟩ := (potential_iff c1).1 p₁
  obtain ⟨y, hy, y1, y2⟩ := (potential_iff c0).1 p₂
  -- the class would then hold (1, 0), but there the field controls the potential
  have g0 : ∀ c : ℝ, ∀ p : ℝ × ℝ, grad (fun _ => c) p = 0 := by
    intro c p; ext i; fin_cases i <;> simp [grad, vec]
  have e1 : (y - x).1 = cl 1 1 c1.continuous := by
    refine Lp.ext ?_
    filter_upwards [x1, y1, hw, Lp.coeFn_add (cl 1 1 c1.continuous) x.1, Lp.coeFn_add (cl 1 1 c0.continuous) y.1, Lp.coeFn_sub y.1 x.1,
      cl_ae (X := 1) (Z := 1) c1.continuous, cl_ae (X := 1) (Z := 1) c0.continuous] with p a1 a2 a3 a4 a5 a6 a7 a8
    rw [Prod.fst_sub, a6, Pi.sub_apply]
    rw [a1, a2, a4, a5, Pi.add_apply, Pi.add_apply, a7, a8] at a3
    rw [a7]; linarith
  have e2 : (y - x).2 = 0 := by
    refine Lp.ext ?_
    filter_upwards [x2, y2, hG, Lp.coeFn_add (cl 1 1 (grad_continuous c1)) x.2, Lp.coeFn_add (cl 1 1 (grad_continuous c0)) y.2, Lp.coeFn_sub y.2 x.2,
      cl_ae (X := 1) (Z := 1) (grad_continuous c1), cl_ae (X := 1) (Z := 1) (grad_continuous c0), Lp.coeFn_zero (Ve 2) 2 (mu 1 1)]
      with p a1 a2 a3 a4 a5 a6 a7 a8 a9
    rw [Prod.snd_sub, a6, Pi.sub_apply, a9]
    rw [a1, a2, a4, a5, Pi.add_apply, Pi.add_apply, a7, a8, g0, g0, zero_add, zero_add] at a3
    rw [a3, sub_self]; rfl
  have hb := X0_bound hD hP one_pos one_pos (y - x) (Submodule.sub_mem _ hy hx)
  rw [e2, norm_zero, mul_zero, e1] at hb
  have hn : ‖cl 1 1 c1.continuous‖ ^ 2 = 1 / 2 := by
    rw [norm_sq_ae (cl_ae (X := 1) (Z := 1) c1.continuous)]
    have hs := mu_block (X := 1) (Z := 1) (a := 0) (b := 1) (a' := 0) (b' := 1) le_rfl zero_le_one le_rfl le_rfl zero_le_one le_rfl
    have hu : (mu 1 1).real univ = 1 / 2 := by
      have : (mu 1 1).real univ = (mu 1 1).real (Ioo 0 1 ×ˢ Ioo 0 1) := measureReal_congr (eventuallyEq_univ.2 ae_mu).symm
      rw [this, hs]; norm_num
    simp only [norm_one, one_pow, integral_const, smul_eq_mul, mul_one, hu]
  have := le_antisymm hb (norm_nonneg _)
  rw [this] at hn; norm_num at hn

end GRD1.Alt
