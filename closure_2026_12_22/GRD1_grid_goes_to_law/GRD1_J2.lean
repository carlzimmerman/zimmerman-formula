import GRD1_J1
import Mathlib.Analysis.Distribution.AEEqOfIntegralContDiff

/-! GRD1, the join, file 2. The classes of the lattice potential and fields; sampling, control by the z-field, windows, and weak limits of states with zero wall values. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PJ
variable {X Z : ℝ}

/-! ## The classes of a lattice state -/
def cP (g : Grid X Z) (v : ℕ → ℕ → ℝ) : Lp ℝ 2 (mu X Z) := (g.memLp_pot v 2).toLp _
def cR (g : Grid X Z) (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) : Lp (Ve 2) 2 (mu X Z) := (g.memLp_fieldR b v 2).toLp _
def cz (g : Grid X Z) (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) : Lp (Ve 2) 2 (mu X Z) := (g.memLp_fieldz b v 2).toLp _
theorem cP_ae (g : Grid X Z) (v : ℕ → ℕ → ℝ) : cP g v =ᵐ[mu X Z] g.pot v := MemLp.coeFn_toLp _
theorem cR_ae (g : Grid X Z) (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) : cR g b v =ᵐ[mu X Z] g.fieldR b v := MemLp.coeFn_toLp _
theorem cz_ae (g : Grid X Z) (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) : cz g b v =ᵐ[mu X Z] g.fieldz b v := MemLp.coeFn_toLp _
theorem cP_sub (g : Grid X Z) (v v' : ℕ → ℕ → ℝ) : cP g v - cP g v' = cP g fun k l => v k l - v' k l :=
  ext_ae (sub_ae (cP_ae g v) (cP_ae g v')) (cP_ae g _) fun p => g.pot_sub v v' p
theorem cR_sub (g : Grid X Z) (b : ℝ × ℝ → ℝ) (v v' : ℕ → ℕ → ℝ) : cR g b v - cR g b v' = cR g 0 fun k l => v k l - v' k l :=
  ext_ae (sub_ae (cR_ae g b v) (cR_ae g b v')) (cR_ae g 0 _) fun p => g.fieldR_sub_same b v v' p
theorem cz_sub (g : Grid X Z) (b : ℝ × ℝ → ℝ) (v v' : ℕ → ℕ → ℝ) : cz g b v - cz g b v' = cz g 0 fun k l => v k l - v' k l :=
  ext_ae (sub_ae (cz_ae g b v) (cz_ae g b v')) (cz_ae g 0 _) fun p => g.fieldz_sub_same b v v' p
theorem cP_sq (g : Grid X Z) (v : ℕ → ℕ → ℝ) : ‖cP g v‖ ^ 2 = ∫ p, g.pot v p ^ 2 ∂mu X Z := by
  rw [norm_sq_ae (cP_ae g v)]; simp only [Real.norm_eq_abs, sq_abs]
theorem cR_sq (g : Grid X Z) (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) : ‖cR g b v‖ ^ 2 = ∫ p, ‖g.fieldR b v p‖ ^ 2 ∂mu X Z := norm_sq_ae (cR_ae g b v)
theorem cz_sq (g : Grid X Z) (b : ℝ × ℝ → ℝ) (v : ℕ → ℕ → ℝ) : ‖cz g b v‖ ^ 2 = ∫ p, ‖g.fieldz b v p‖ ^ 2 ∂mu X Z := norm_sq_ae (cz_ae g b v)

/-- only the values on the outer walls enter -/
theorem fieldR_wall (g : Grid X Z) {b b' : ℝ × ℝ → ℝ} (h : ∀ t, b (X, t) = b' (X, t)) (v : ℕ → ℕ → ℝ) : g.fieldR b v = g.fieldR b' v := by
  unfold Grid.fieldR
  refine step_congr fun i _ j _ => ?_
  unfold Grid.faceR; rw [h]
theorem fieldz_wall (g : Grid X Z) {b b' : ℝ × ℝ → ℝ} (h : ∀ s, b (s, Z) = b' (s, Z)) (v : ℕ → ℕ → ℝ) : g.fieldz b v = g.fieldz b' v := by
  have e : g.facez b v = g.facez b' v := by funext i j; unfold Grid.facez; rw [h]
  funext p; unfold Grid.fieldz; rw [e]
theorem cR_wall (g : Grid X Z) {b b' : ℝ × ℝ → ℝ} (h : ∀ t, b (X, t) = b' (X, t)) (v : ℕ → ℕ → ℝ) : cR g b v = cR g b' v :=
  ext_ae (cR_ae g b v) (cR_ae g b' v) fun p => by rw [fieldR_wall g h]
theorem cz_wall (g : Grid X Z) {b b' : ℝ × ℝ → ℝ} (h : ∀ s, b (s, Z) = b' (s, Z)) (v : ℕ → ℕ → ℝ) : cz g b v = cz g b' v :=
  ext_ae (cz_ae g b v) (cz_ae g b' v) fun p => by rw [fieldz_wall g h]
theorem test_wallR {φ : ℝ × ℝ → ℝ} (h : Test X Z φ) (t : ℝ) : φ (X, t) = 0 := by
  obtain ⟨-, δ, hδ, h2⟩ := h; exact h2 _ (Or.inl (by simp only; linarith))
theorem test_wallz {φ : ℝ × ℝ → ℝ} (h : Test X Z φ) (s : ℝ) : φ (s, Z) = 0 := by
  obtain ⟨-, δ, hδ, h2⟩ := h; exact h2 _ (Or.inr (by simp only; linarith))

/-- PART P for the classes -/
theorem poincare (hP : Poincare) (hX : 0 < X) (hZ : 0 < Z) (g : Grid X Z) (b : ℝ × ℝ → ℝ) (v v' : ℕ → ℕ → ℝ) :
    ‖cP g v - cP g v'‖ ≤ Z * ‖cz g b v - cz g b v'‖ := by
  have h := hP X Z hX hZ g b v v'
  refine norm_le_ae (sub_ae (cP_ae g v) (cP_ae g v')) (by positivity) ?_
  rw [mul_pow, norm_sq_ae (sub_ae (cz_ae g b v) (cz_ae g b v'))]
  simpa only [Real.norm_eq_abs, sq_abs] using h
theorem poincare0 (hP : Poincare) (hX : 0 < X) (hZ : 0 < Z) (g : Grid X Z) (u : ℕ → ℕ → ℝ) : ‖cP g u‖ ≤ Z * ‖cz g 0 u‖ := by
  have h := poincare hP hX hZ g 0 u (fun _ _ => 0)
  rw [cP_sub, cz_sub] at h
  simpa only [sub_zero] using h

/-! ## A sequence of grids -/
variable {g : ℕ → Grid X Z} {e : ℕ → ℝ}

theorem fine_ev (he : Tendsto e atTop (𝓝 0)) (hg : ∀ n, (g n).Fine (e n)) {e0 : ℝ} (h0 : 0 < e0) : ∀ᶠ n in atTop, (g n).Fine e0 := by
  filter_upwards [he.eventually (gt_mem_nhds h0)] with n hn
  exact ⟨(hg n).1.mono hn.le, (hg n).2.mono hn.le⟩

/-- PART D for the classes -/
theorem sampling_lim (hD : Sampling) (hX : 0 < X) (hZ : 0 < Z) (he : Tendsto e atTop (𝓝 0)) (hg : ∀ n, (g n).Fine (e n))
    {φ : ℝ × ℝ → ℝ} (hφ : ContDiff ℝ 1 φ) :
    Tendsto (fun n => cP (g n) ((g n).sample φ)) atTop (𝓝 (cl X Z hφ.continuous)) ∧
    Tendsto (fun n => cR (g n) φ ((g n).sample φ)) atTop (𝓝 (cl X Z (grad_continuous hφ))) ∧
    Tendsto (fun n => cz (g n) φ ((g n).sample φ)) atTop (𝓝 (cl X Z (grad_continuous hφ))) := by
  refine ⟨tendsto_sq fun ε hε => ?_, tendsto_sq fun ε hε => ?_, tendsto_sq fun ε hε => ?_⟩ <;>
    obtain ⟨e0, h0, H⟩ := hD X Z hX hZ φ hφ ε hε <;> filter_upwards [fine_ev he hg h0] with n hn
  · rw [norm_sq_ae (sub_ae (cP_ae _ _) (cl_ae hφ.continuous))]
    simpa only [Real.norm_eq_abs, sq_abs] using (H _ hn).1
  · rw [norm_sq_ae (sub_ae (cR_ae _ _ _) (cl_ae (grad_continuous hφ)))]; exact (H _ hn).2.1
  · rw [norm_sq_ae (sub_ae (cz_ae _ _ _) (cl_ae (grad_continuous hφ)))]; exact (H _ hn).2.2

/-- on X0 the field controls the potential -/
theorem X0_bound (hD : Sampling) (hP : Poincare) (hX : 0 < X) (hZ : 0 < Z) : ∀ x ∈ X0 X Z, ‖x.1‖ ≤ Z * ‖x.2‖ := by
  intro x hx
  obtain ⟨g, e, he, hg⟩ := exists_grids hX hZ
  have hT : ∀ y ∈ T0 X Z, ‖y.1‖ ≤ Z * ‖y.2‖ := by
    rintro y ⟨φ, h, h1, h2⟩
    obtain ⟨l1, -, l3⟩ := sampling_lim hD hX hZ he hg h.1
    rw [ext_ae h1 (cl_ae h.1.continuous) fun _ => rfl, ext_ae h2 (cl_ae (grad_continuous h.1)) fun _ => rfl]
    refine le_of_tendsto_of_tendsto' l1.norm (l3.norm.const_mul Z) fun n => ?_
    rw [cz_wall (g n) (b' := 0) fun s => test_wallz h s]
    exact poincare0 hP hX hZ _ _
  have hc : IsClosed {y : Lp ℝ 2 (mu X Z) × Lp (Ve 2) 2 (mu X Z) | ‖y.1‖ ≤ Z * ‖y.2‖} :=
    isClosed_le continuous_fst.norm (continuous_const.mul continuous_snd.norm)
  exact closure_minimal hT hc hx

/-! ## Windows -/
theorem inner_win {ψ : ℝ × ℝ → ℝ} (hψ : Continuous ψ) {h : Lp ℝ 2 (mu X Z)} {k : ℝ × ℝ → ℝ} (hk : h =ᵐ[mu X Z] k) :
    inner ℝ (cl X Z hψ) h = ∫ p, ψ p * k p ∂mu X Z := by
  rw [inner_ae (cl_ae hψ) hk]
  exact integral_congr_ae (Eventually.of_forall fun p => by simp [mul_comm])
theorem wv_cont {ψ : ℝ × ℝ → ℝ} (hψ : Continuous ψ) (i : Fin 2) : Continuous fun p => ψ p • (EuclideanSpace.single i (1 : ℝ) : Ve 2) :=
  hψ.smul continuous_const
theorem inner_winV {ψ : ℝ × ℝ → ℝ} (hψ : Continuous ψ) (i : Fin 2) {h : Lp (Ve 2) 2 (mu X Z)} {k : ℝ × ℝ → Ve 2} (hk : h =ᵐ[mu X Z] k) :
    inner ℝ (cl X Z (wv_cont hψ i)) h = ∫ p, ψ p * k p i ∂mu X Z := by
  rw [inner_ae (cl_ae (wv_cont hψ i)) hk]
  exact integral_congr_ae (Eventually.of_forall fun p => by
    simp only [real_inner_smul_left, EuclideanSpace.inner_single_left, map_one, one_mul])

/-- a window: smooth, of compact support inside the open rectangle -/
def Win (X Z : ℝ) (ψ : ℝ × ℝ → ℝ) : Prop := ContDiff ℝ 1 ψ ∧ HasCompactSupport ψ ∧ tsupport ψ ⊆ Ioo 0 X ×ˢ Ioo 0 Z

theorem ae_zero_of_win {k : ℝ × ℝ → ℝ} (hk : Integrable k (mu X Z)) (h : ∀ ψ, Win X Z ψ → ∫ p, ψ p * k p ∂mu X Z = 0) : ∀ᵐ p ∂mu X Z, k p = 0 := by
  have h1 := (isOpen_Ioo.prod isOpen_Ioo : IsOpen (Ioo 0 X ×ˢ Ioo 0 Z)).ae_eq_zero_of_integral_contDiff_smul_eq_zero (μ := mu X Z)
    (f := k) (hk.locallyIntegrable.locallyIntegrableOn _) fun ψ h1 h2 h3 => h ψ ⟨h1.of_le (by exact_mod_cast le_top), h2, h3⟩
  filter_upwards [h1, ae_mu] with p hp hq
  exact hp hq
theorem zero_of_win {h : Lp ℝ 2 (mu X Z)} (H : ∀ ψ, ∀ hψ : Win X Z ψ, inner ℝ (cl X Z hψ.1.continuous) h = 0) : h = 0 := by
  have h1 := ae_zero_of_win (k := h) ((Lp.memLp h).integrable one_le_two) fun ψ hψ => by
    rw [← inner_win hψ.1.continuous (EventuallyEq.refl _ _)]; exact H ψ hψ
  refine Lp.ext ?_
  filter_upwards [h1, Lp.coeFn_zero ℝ 2 (mu X Z)] with p e1 e2
  rw [e1, e2]; rfl
theorem zero_of_winV {h : Lp (Ve 2) 2 (mu X Z)} (H : ∀ ψ, ∀ hψ : Win X Z ψ, ∀ i, inner ℝ (cl X Z (wv_cont hψ.1.continuous i)) h = 0) : h = 0 := by
  have hi : Integrable (h : ℝ × ℝ → Ve 2) (mu X Z) := (Lp.memLp h).integrable one_le_two
  have h1 : ∀ i : Fin 2, ∀ᵐ p ∂mu X Z, (h p : Ve 2) i = 0 := fun i => by
    refine ae_zero_of_win (k := fun p => (h p : Ve 2) i) ?_ fun ψ hψ => ?_
    · exact (EuclideanSpace.proj i : Ve 2 →L[ℝ] ℝ).integrable_comp hi
    · rw [← inner_winV hψ.1.continuous i (EventuallyEq.refl _ _)]; exact H ψ hψ i
  refine Lp.ext ?_
  filter_upwards [ae_all_iff.2 h1, Lp.coeFn_zero (Ve 2) 2 (mu X Z)] with p e1 e2
  rw [e2]; ext i; exact e1 i

/-! ## Weak limits of states with zero wall values -/
theorem small_of_bound {l : Filter ℕ} {a B : ℕ → ℝ} {C : ℝ} (hC : 0 ≤ C) (hB : ∀ᶠ n in l, B n ≤ C)
    (h : ∀ ε > 0, ∀ᶠ n in l, |a n| ≤ ε * B n) : Tendsto a l (𝓝 0) := by
  rw [Metric.tendsto_nhds]
  intro ε hε
  filter_upwards [hB, h (ε / (2 * (C + 1))) (by positivity)] with n h1 h2
  rw [Real.dist_eq, sub_zero]
  have h3 : ε / (2 * (C + 1)) * B n ≤ ε / (2 * (C + 1)) * (C + 1) := mul_le_mul_of_nonneg_left (by linarith) (by positivity)
  have h4 : ε / (2 * (C + 1)) * (C + 1) = ε / 2 := by field_simp
  linarith

theorem weak_zero (hP : Poincare) (hN : SmoothState) (hI : SameWeakLimit) (hX : 0 < X) (hZ : 0 < Z) (he : Tendsto e atTop (𝓝 0))
    (hg : ∀ n, (g n).Fine (e n)) {𝒰 : Ultrafilter ℕ} (h𝒰 : (𝒰 : Filter ℕ) ≤ atTop) {u : ℕ → ℕ → ℕ → ℝ} {C : ℝ}
    (hb : ∀ᶠ n in (𝒰 : Filter ℕ), ‖cR (g n) 0 (u n)‖ ≤ C ∧ ‖cz (g n) 0 (u n)‖ ≤ C) :
    ∃ x ∈ X0 X Z, (∀ y, Tendsto (fun n => inner ℝ y (cP (g n) (u n))) 𝒰 (𝓝 (inner ℝ y x.1))) ∧
      (∀ y, Tendsto (fun n => inner ℝ y (cR (g n) 0 (u n))) 𝒰 (𝓝 (inner ℝ y x.2))) ∧
      ∀ y, Tendsto (fun n => inner ℝ y (cz (g n) 0 (u n))) 𝒰 (𝓝 (inner ℝ y x.2)) := by
  have hC : 0 ≤ C := by obtain ⟨n, hn⟩ := hb.exists; exact (norm_nonneg _).trans hn.1
  have hbP : ∀ᶠ n in (𝒰 : Filter ℕ), ‖cP (g n) (u n)‖ ≤ Z * C := by
    filter_upwards [hb] with n hn
    exact (poincare0 hP hX hZ _ _).trans (mul_le_mul_of_nonneg_left hn.2 hZ.le)
  -- the size of the two fields together
  have hbF : ∀ᶠ n in (𝒰 : Filter ℕ), √((∫ p, ‖(g n).fieldR 0 (u n) p‖ ^ 2 ∂mu X Z) + ∫ p, ‖(g n).fieldz 0 (u n) p‖ ^ 2 ∂mu X Z) ≤ 2 * C := by
    filter_upwards [hb] with n hn
    rw [← cR_sq, ← cz_sq]
    refine Real.sqrt_le_iff.2 ⟨by positivity, ?_⟩
    have h1 := pow_le_pow_left₀ (norm_nonneg _) hn.1 2
    have h2 := pow_le_pow_left₀ (norm_nonneg _) hn.2 2
    nlinarith [sq_nonneg C]
  -- the smooth functions through the states
  obtain ⟨C1, hN⟩ := hN
  have hp : ∀ᶠ n in (𝒰 : Filter ℕ), ∃ p : Lp ℝ 2 (mu X Z) × Lp (Ve 2) 2 (mu X Z), p ∈ T0 X Z ∧ p.1 =ᵐ[mu X Z] (g n).smooth (u n) ∧
      p.2 =ᵐ[mu X Z] grad ((g n).smooth (u n)) ∧ ‖p.1‖ ≤ (|C1| + 1) * (Z * C) ∧ ‖p.2‖ ≤ (|C1| + 1) * (2 * C) := by
    filter_upwards [h𝒰 (fine_ev he hg (e0 := 1 / 2) (by norm_num)), hbP, hbF] with n h1 h2 h3
    obtain ⟨hT, h4, h5⟩ := hN X Z hX hZ (g n) h1 (u n)
    have hc : C1 ≤ (|C1| + 1) ^ 2 := by nlinarith [abs_nonneg C1, le_abs_self C1]
    refine ⟨_, test_mem hT, cl_ae hT.1.continuous, cl_ae (grad_continuous hT.1), norm_le_ae (cl_ae hT.1.continuous) (by positivity) ?_,
      norm_le_ae (cl_ae (grad_continuous hT.1)) (by positivity) ?_⟩
    · simp only [Real.norm_eq_abs, sq_abs]
      rw [← cP_sq] at h4
      rw [mul_pow]
      exact h4.trans ((mul_le_mul_of_nonneg_right hc (sq_nonneg _)).trans
        (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (norm_nonneg _) h2 2) (sq_nonneg _)))
    · rw [mul_pow]
      have h6 := (Real.sqrt_le_left (by positivity)).1 h3
      have h7 : 0 ≤ (∫ p, ‖(g n).fieldR 0 (u n) p‖ ^ 2 ∂mu X Z) + ∫ p, ‖(g n).fieldz 0 (u n) p‖ ^ 2 ∂mu X Z := by
        rw [← cR_sq, ← cz_sq]; positivity
      exact h5.trans ((mul_le_mul_of_nonneg_right hc h7).trans (mul_le_mul_of_nonneg_left h6 (sq_nonneg _)))
  obtain ⟨p, hp⟩ := hp.choice
  obtain ⟨s, hs⟩ := weak_limit 𝒰 (hp.mono fun n hn => hn.2.2.2.1)
  obtain ⟨S, hS⟩ := weak_limit 𝒰 (hp.mono fun n hn => hn.2.2.2.2)
  obtain ⟨a, ha⟩ := weak_limit 𝒰 hbP
  obtain ⟨A1, hA1⟩ := weak_limit 𝒰 (hb.mono fun n hn => hn.1)
  obtain ⟨A2, hA2⟩ := weak_limit 𝒰 (hb.mono fun n hn => hn.2)
  have hx : (s, S) ∈ X0 X Z := weak_mem X0_closed (hp.mono fun n hn => T0_le hn.1) hs hS
  -- through every window they look like the lattice states
  have hw : ∀ ψ, Win X Z ψ → ∀ ε > 0, ∀ᶠ n in (𝒰 : Filter ℕ),
      |∫ q, ψ q * ((g n).pot (u n) q - (g n).smooth (u n) q) ∂mu X Z| ≤ ε * √(∫ q, (g n).pot (u n) q ^ 2 ∂mu X Z) ∧ ∀ k : Fin 2,
      |∫ q, ψ q * ((g n).fieldR 0 (u n) q k - grad ((g n).smooth (u n)) q k) ∂mu X Z|
        ≤ ε * √((∫ p, ‖(g n).fieldR 0 (u n) p‖ ^ 2 ∂mu X Z) + ∫ p, ‖(g n).fieldz 0 (u n) p‖ ^ 2 ∂mu X Z) ∧
      |∫ q, ψ q * ((g n).fieldz 0 (u n) q k - grad ((g n).smooth (u n)) q k) ∂mu X Z|
        ≤ ε * √((∫ p, ‖(g n).fieldR 0 (u n) p‖ ^ 2 ∂mu X Z) + ∫ p, ‖(g n).fieldz 0 (u n) p‖ ^ 2 ∂mu X Z) := by
    intro ψ hψ ε hε
    obtain ⟨e0, h0, H⟩ := hI X Z hX hZ ψ hψ.1 hψ.2.1 hψ.2.2 ε hε
    filter_upwards [h𝒰 (fine_ev he hg h0)] with n hn
    exact H _ hn _
  have e1 : a - s = 0 := zero_of_win fun ψ hψ => by
    refine window_eq (ha _) (hs _) (small_of_bound (by positivity) (B := fun n => √(∫ q, (g n).pot (u n) q ^ 2 ∂mu X Z)) (C := Z * C) ?_ fun ε hε => ?_)
    · filter_upwards [hbP] with n hn
      rw [← cP_sq, Real.sqrt_sq (norm_nonneg _)]; exact hn
    · filter_upwards [hw ψ hψ ε hε, hp] with n h1 h2
      rw [inner_win hψ.1.continuous (sub_ae (cP_ae _ _) h2.2.1)]; exact h1.1
  have e2 : A1 - S = 0 := zero_of_winV fun ψ hψ i => by
    refine window_eq (hA1 _) (hS _) (small_of_bound (by positivity) hbF fun ε hε => ?_)
    filter_upwards [hw ψ hψ ε hε, hp] with n h1 h2
    rw [inner_winV hψ.1.continuous i (sub_ae (cR_ae _ _ _) h2.2.2.1)]; exact (h1.2 i).1
  have e3 : A2 - S = 0 := zero_of_winV fun ψ hψ i => by
    refine window_eq (hA2 _) (hS _) (small_of_bound (by positivity) hbF fun ε hε => ?_)
    filter_upwards [hw ψ hψ ε hε, hp] with n h1 h2
    rw [inner_winV hψ.1.continuous i (sub_ae (cz_ae _ _ _) h2.2.2.1)]; exact (h1.2 i).2
  rw [sub_eq_zero] at e1 e2 e3
  subst e1 e2
  exact ⟨_, hx, ha, hA1, e3 ▸ hA2⟩
end GRD1.PJ
