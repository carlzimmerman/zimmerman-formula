import GRD1_J2
import GRD1_Statement2

/-! GRD1, the join, file 3. Part A applied to a sequence of grids; targets 1 and 1b for every square integrable density, and from them the frozen targets. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PJ
variable {X Z : ℝ}

theorem inner_real_ae {f k : ℝ × ℝ → ℝ} {x y : Lp ℝ 2 (mu X Z)} (h : x =ᵐ[mu X Z] f) (h' : y =ᵐ[mu X Z] k) :
    inner ℝ x y = ∫ p, f p * k p ∂mu X Z := by
  rw [inner_ae h h']
  exact integral_congr_ae (Eventually.of_forall fun p => by simp [mul_comm])
theorem eL_eq {E : Type} [NormedAddCommGroup E] {f : ℝ × ℝ → E} {x : Lp E 2 (mu X Z)} (h : f =ᵐ[mu X Z] x) :
    eLpNorm f 2 (mu X Z) = ENNReal.ofReal ‖x‖ := by
  rw [eLpNorm_congr_ae h, Lp.norm_def, ENNReal.ofReal_toReal (Lp.eLpNorm_ne_top x)]

/-- the energy of the law on the class X0 -/
def Ac (K : SOB1.Coef) (ρc w0 : Lp ℝ 2 (mu X Z)) (G0 : Lp (Ve 2) 2 (mu X Z)) (x : Lp ℝ 2 (mu X Z) × Lp (Ve 2) 2 (mu X Z)) : ℝ :=
  (∫ t, K.Pf ((G0 + x.2 : Lp (Ve 2) 2 (mu X Z)) t) ∂mu X Z) + inner ℝ ρc (w0 + x.1)
theorem aqual_eq (K : SOB1.Coef) {ρ : ℝ × ℝ → ℝ} (hρ : MemLp ρ 2 (mu X Z)) {w0 : Lp ℝ 2 (mu X Z)} {G0 : Lp (Ve 2) 2 (mu X Z)}
    {x : Lp ℝ 2 (mu X Z) × Lp (Ve 2) 2 (mu X Z)} {w : ℝ × ℝ → ℝ} {G : ℝ × ℝ → Ve 2} (h1 : w =ᵐ[mu X Z] (w0 + x.1 : Lp ℝ 2 (mu X Z)))
    (h2 : G =ᵐ[mu X Z] (G0 + x.2 : Lp (Ve 2) 2 (mu X Z))) : aqual K X Z ρ w G = Ac K (hρ.toLp ρ) w0 G0 x := by
  unfold aqual Ac
  rw [inner_real_ae hρ.coeFn_toLp h1.symm]
  congr 1
  refine integral_congr_ae ?_
  filter_upwards [h2] with p hp
  rw [hp]

/-- part A for a sequence of grids -/
theorem limit_seq {K : SOB1.Coef} (hA : AbstractLimit K) (hD : Sampling) (hP : Poincare) (hW : WeightsL2 K) (hN : SmoothState) (hI : SameWeakLimit)
    (hX : 0 < X) (hZ : 0 < Z) {ρ : ℝ × ℝ → ℝ} (hρ : MemLp ρ 2 (mu X Z)) {b : ℝ × ℝ → ℝ} (hb : ContDiff ℝ 1 b)
    {g : ℕ → Grid X Z} {M : ℕ → ℕ → ℕ → ℝ} {e : ℕ → ℝ} (he : Tendsto e atTop (𝓝 0)) (hg : ∀ n, (g n).Fine (e n)) (hM : ∀ n, (g n).MassL2 ρ (M n) (e n)) :
    let w0 := cl X Z hb.continuous
    let G0 := cl X Z (grad_continuous hb)
    let A := Ac K (hρ.toLp ρ) w0 G0
    ∃ x ∈ X0 X Z, (∀ x' ∈ X0 X Z, A x ≤ A x') ∧ (∀ x' ∈ X0 X Z, A x' ≤ A x → x' = x) ∧
      (∀ y ∈ X0 X Z, Integrable (fun t => inner ℝ (K.Df ((G0 + x.2 : Lp (Ve 2) 2 (mu X Z)) t)) (y.2 t)) (mu X Z) ∧
        (∫ t, inner ℝ (K.Df ((G0 + x.2 : Lp (Ve 2) 2 (mu X Z)) t)) (y.2 t) ∂mu X Z) + inner ℝ (hρ.toLp ρ) y.1 = 0) ∧
      (∀ (v : ℕ → ℕ → ℕ → ℝ) (η : ℕ → ℝ), Tendsto η atTop (𝓝 0) →
        (∀ᶠ n in atTop, ∀ v', (g n).energy K b (M n) (v n) ≤ (g n).energy K b (M n) v' + η n) →
        Tendsto (fun n => (g n).energy K b (M n) (v n)) atTop (𝓝 (A x)) ∧ Tendsto (fun n => cP (g n) (v n)) atTop (𝓝 (w0 + x.1)) ∧
        Tendsto (fun n => cR (g n) b (v n)) atTop (𝓝 (G0 + x.2)) ∧ Tendsto (fun n => cz (g n) b (v n)) atTop (𝓝 (G0 + x.2))) ∧
      (∀ (w' : Lp ℝ 2 (mu X Z)) (v : ℕ → ℕ → ℕ → ℝ), Tendsto (fun n => cP (g n) (v n)) atTop (𝓝 w') → ∀ c : ℝ,
        (∃ᶠ n in atTop, (g n).energy K b (M n) (v n) ≤ c) → ∃ x' ∈ X0 X Z, w0 + x'.1 = w' ∧ A x' ≤ c) ∧
      ∀ x' ∈ X0 X Z, ∃ v : ℕ → ℕ → ℕ → ℝ, Tendsto (fun n => cP (g n) (v n)) atTop (𝓝 (w0 + x'.1)) ∧
        Tendsto (fun n => (g n).energy K b (M n) (v n)) atTop (𝓝 (A x')) := by
  intro w0 G0 A
  obtain ⟨C, hC⟩ := hW X Z hX hZ ρ hρ
  obtain ⟨sP, sR, sz⟩ := sampling_lim hD hX hZ he hg hb
  let T : ℕ → Fin 2 → (ℕ → ℕ → ℝ) → Lp (Ve 2) 2 (mu X Z) := fun n s v => ![cR (g n) b v, cz (g n) b v] s
  have hT0 : ∀ n v, T n 0 v = cR (g n) b v := fun _ _ => rfl
  have hT1 : ∀ n v, T n 1 v = cz (g n) b v := fun _ _ => rfl
  have h := hA (ℝ × ℝ) (mu X Z) 2 (Fin 2) (fun _ => 1 / 2) (fun _ => by norm_num) (by simp) (X0 X Z) X0_closed ⟨Z, X0_bound hD hP hX hZ⟩
    w0 G0 (hρ.toLp ρ) (ℕ → ℕ → ℝ) (fun n v => cP (g n) v) T (fun n v => (g n).energy K b (M n) v) (fun n => |C| * e n)
    (by simpa using he.const_mul |C|) ?_ ?_ ?_ ?_
  · obtain ⟨x, hx, h1, h2, h3, h4, h5, h6⟩ := h
    refine ⟨x, hx, h1, h2, h3, fun v η hη hv => ?_, h5, fun x' hx' => ?_⟩
    · obtain ⟨a1, a2, a3⟩ := h4 v η hη hv
      exact ⟨a1, a2, a3 0, a3 1⟩
    · obtain ⟨v, a1, -, a3⟩ := h6 x' hx'
      exact ⟨v, a1, a3⟩
  -- the energy is the law's up to a vanishing fraction
  · intro n v
    have h1 := hC (e n) (hg n).1.pos.le (g n) (hg n) (M n) (hM n) b v
    have i1 : ∫ t, K.Pf (cR (g n) b v t) ∂mu X Z = ∫ p, K.Pf ((g n).fieldR b v p) ∂mu X Z :=
      integral_congr_ae (by filter_upwards [cR_ae (g n) b v] with p hp; rw [hp])
    have i2 : ∫ t, K.Pf (cz (g n) b v t) ∂mu X Z = ∫ p, K.Pf ((g n).fieldz b v p) ∂mu X Z :=
      integral_congr_ae (by filter_upwards [cz_ae (g n) b v] with p hp; rw [hp])
    rw [Fin.sum_univ_two, Fin.sum_univ_two, hT0, hT1, i1, i2, inner_real_ae hρ.coeFn_toLp (cP_ae (g n) v)]
    rw [← cP_sq, ← cR_sq] at h1
    refine le_trans (le_of_eq ?_) (h1.trans ?_)
    · congr 1; ring
    · have h2 : C * e n ≤ |C| * e n := mul_le_mul_of_nonneg_right (le_abs_self C) (hg n).1.pos.le
      have h3 : 0 ≤ |C| * e n := mul_nonneg (abs_nonneg _) (hg n).1.pos.le
      refine (mul_le_mul_of_nonneg_right h2 (by positivity)).trans (mul_le_mul_of_nonneg_left ?_ h3)
      nlinarith [sq_nonneg ‖cz (g n) b v‖]
  -- every pair of the class is reached
  · intro x hx δ hδ
    obtain ⟨φ, hφ, h1, h2⟩ := mem_X0.1 hx (δ / 2) (by positivity)
    have hs : ContDiff ℝ 1 fun p => b p + φ p := hb.add hφ.1
    obtain ⟨l1, l2, l3⟩ := sampling_lim hD hX hZ he hg hs
    have e1 : cl X Z hs.continuous = w0 + cl X Z hφ.1.continuous :=
      ext_ae (cl_ae _) (add_ae (cl_ae hb.continuous) (cl_ae hφ.1.continuous)) fun _ => rfl
    have e2 : cl X Z (grad_continuous hs) = G0 + cl X Z (grad_continuous hφ.1) :=
      ext_ae (cl_ae _) (add_ae (cl_ae (grad_continuous hb)) (cl_ae (grad_continuous hφ.1))) fun p => by
        have := grad_comb hb hφ.1 1 1 p
        simpa only [one_mul, one_smul] using this
    rw [e1] at l1
    rw [e2] at l2 l3
    refine ⟨fun n => (g n).sample fun p => b p + φ p, ?_⟩
    have near : ∀ {H : Type} [NormedAddCommGroup H] {q : ℕ → H} {c d y : H}, Tendsto q atTop (𝓝 (c + d)) → ‖y - d‖ ≤ δ / 2 →
        ∀ᶠ n in atTop, ‖q n - (c + y)‖ ≤ δ := by
      intro H _ q c d y hq hy
      filter_upwards [(Metric.tendsto_nhds.1 hq) (δ / 2) (by positivity)] with n hn
      rw [dist_eq_norm] at hn
      have : q n - (c + y) = (q n - (c + d)) - (y - d) := by abel
      rw [this]; exact (norm_sub_le _ _).trans (by linarith)
    filter_upwards [near l1 h1, near l2 h2, near l3 h2] with n a1 a2 a3
    refine ⟨a1, fun s => ?_⟩
    fin_cases s
    · show ‖cR (g n) b _ - _‖ ≤ δ
      rw [cR_wall (g n) (b' := fun p => b p + φ p) fun t => by simp only [test_wallR hφ, add_zero]]; exact a2
    · show ‖cz (g n) b _ - _‖ ≤ δ
      rw [cz_wall (g n) (b' := fun p => b p + φ p) fun t => by simp only [test_wallz hφ, add_zero]]; exact a3
  -- weak limits stay in the class
  · rintro 𝒰 h𝒰 v ⟨B, hB⟩
    let u : ℕ → ℕ → ℕ → ℝ := fun n k l => v n k l - (g n).sample b k l
    have uP : ∀ n, cP (g n) (v n) = cP (g n) ((g n).sample b) + cP (g n) (u n) := fun n => by rw [← cP_sub]; abel
    have uR : ∀ n, cR (g n) b (v n) = cR (g n) b ((g n).sample b) + cR (g n) 0 (u n) := fun n => by rw [← cR_sub _ b]; abel
    have uz : ∀ n, cz (g n) b (v n) = cz (g n) b ((g n).sample b) + cz (g n) 0 (u n) := fun n => by rw [← cz_sub _ b]; abel
    have hub : ∀ᶠ n in (𝒰 : Filter ℕ), ‖cR (g n) 0 (u n)‖ ≤ B + (‖G0‖ + 1) ∧ ‖cz (g n) 0 (u n)‖ ≤ B + (‖G0‖ + 1) := by
      filter_upwards [hB, h𝒰 (sR.norm.eventually (gt_mem_nhds (lt_add_one _))), h𝒰 (sz.norm.eventually (gt_mem_nhds (lt_add_one _)))]
        with n a1 a2 a3
      constructor
      · rw [show cR (g n) 0 (u n) = cR (g n) b (v n) - cR (g n) b ((g n).sample b) from (cR_sub _ b _ _).symm]
        exact (norm_sub_le _ _).trans (add_le_add (a1 0) a2.le)
      · rw [show cz (g n) 0 (u n) = cz (g n) b (v n) - cz (g n) b ((g n).sample b) from (cz_sub _ b _ _).symm]
        exact (norm_sub_le _ _).trans (add_le_add (a1 1) a3.le)
    obtain ⟨x, hx, k1, k2, k3⟩ := weak_zero hP hN hI hX hZ he hg h𝒰 hub
    refine ⟨x, hx, fun y => ?_, fun s y => ?_⟩
    · simp only [uP, inner_add_right]
      exact ((tendsto_const_nhds.inner sP).mono_left h𝒰).add (k1 y)
    · fin_cases s
      · show Tendsto (fun n => inner ℝ y (cR (g n) b (v n))) _ _
        simp only [uR, inner_add_right]
        exact ((tendsto_const_nhds.inner sR).mono_left h𝒰).add (k2 y)
      · show Tendsto (fun n => inner ℝ y (cz (g n) b (v n))) _ _
        simp only [uz, inner_add_right]
        exact ((tendsto_const_nhds.inner sz).mono_left h𝒰).add (k3 y)
  -- the field controls the potential
  · refine ⟨Z, fun n v v' => (poincare hP hX hZ (g n) b v v').trans (mul_le_mul_of_nonneg_left ?_ hZ.le)⟩
    rw [Fin.sum_univ_two, hT0, hT0, hT1, hT1]
    exact le_add_of_nonneg_left (norm_nonneg _)

theorem exact_mass (g : Grid X Z) (ρ : ℝ × ℝ → ℝ) (e : ℝ) : g.MassL2 ρ (fun i j => ∫ p in g.R.cell i ×ˢ g.z.cell j, ρ p ∂mu X Z) e := by
  unfold Grid.MassL2
  simp only [sub_self, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, zero_div, Finset.sum_const_zero]
  exact sq_nonneg e
end GRD1.PJ
