import GRD1_D1
import GRD1_Basic2

/-! GRD1, part D: sampling a C^1 function gives back the function and its gradient. -/
noncomputable section
open MeasureTheory Set Filter Topology
namespace GRD1.PD
variable {X Z : ℝ}

/-- the closed rectangle -/
def Q (X Z : ℝ) : Set (ℝ × ℝ) := Icc 0 X ×ˢ Icc 0 Z
/-- h varies by at most η over distances 3 e -/
def Near (X Z e η : ℝ) (h : ℝ × ℝ → ℝ) : Prop :=
  ∀ p ∈ Q X Z, ∀ q ∈ Q X Z, |p.1 - q.1| ≤ 3 * e → |p.2 - q.2| ≤ 3 * e → |h p - h q| ≤ η

theorem exists_near {h : ℝ × ℝ → ℝ} (hh : Continuous h) {η : ℝ} (hη : 0 < η) : ∃ δ > 0, ∀ e, e ≤ δ → Near X Z e η h := by
  have hK : IsCompact (Q X Z) := isCompact_Icc.prod isCompact_Icc
  obtain ⟨δ, hδ, H⟩ := Metric.uniformContinuousOn_iff.1 (hK.uniformContinuousOn_of_continuous hh.continuousOn) η hη
  refine ⟨δ / 6, by positivity, fun e he p hp q hq h1 h2 => ?_⟩
  have := H p hp q hq (by rw [Prod.dist_eq, Real.dist_eq, Real.dist_eq]; exact max_lt (by linarith) (by linarith))
  rw [Real.dist_eq] at this
  exact this.le

theorem exists_bd {h : ℝ × ℝ → ℝ} (hh : Continuous h) : ∃ B, ∀ p ∈ Q X Z, |h p| ≤ B :=
  (isCompact_Icc.prod isCompact_Icc : IsCompact (Icc 0 X ×ˢ Icc 0 Z)).exists_bound_of_continuousOn hh.continuousOn

/-- a function at most C, and at most a away from the axis and the plane, has a small integral -/
theorem int_le {f : ℝ × ℝ → ℝ} {a C e : ℝ} (ha : 0 ≤ a) (hC : 0 ≤ C) (he : 0 < e) (he1 : e ≤ 1) (heX : e ≤ X) (heZ : e ≤ Z)
    (h0 : ∀ p, 0 ≤ f p) (hf : ∀ᵐ p ∂mu X Z, f p ≤ C ∧ (e ≤ p.1 → e ≤ p.2 → f p ≤ a)) :
    ∫ p, f p ∂mu X Z ≤ a * (mu X Z).real univ + C * (e * (Z + X ^ 2)) := by
  have m1 : MeasurableSet (Ioo 0 e ×ˢ Ioo 0 Z : Set (ℝ × ℝ)) := measurableSet_Ioo.prod measurableSet_Ioo
  have m2 : MeasurableSet (Ioo 0 X ×ˢ Ioo 0 e : Set (ℝ × ℝ)) := measurableSet_Ioo.prod measurableSet_Ioo
  have i1 : Integrable ((Ioo 0 e ×ˢ Ioo 0 Z : Set (ℝ × ℝ)).indicator fun _ => C) (mu X Z) := (integrable_const C).indicator m1
  have i2 : Integrable ((Ioo 0 X ×ˢ Ioo 0 e : Set (ℝ × ℝ)).indicator fun _ => C) (mu X Z) := (integrable_const C).indicator m2
  have i0 : Integrable (fun _ : ℝ × ℝ => a) (mu X Z) := integrable_const a
  have key : ∫ p, f p ∂mu X Z ≤ ∫ p, (a + ((Ioo 0 e ×ˢ Ioo 0 Z : Set (ℝ × ℝ)).indicator (fun _ => C) p
      + (Ioo 0 X ×ˢ Ioo 0 e : Set (ℝ × ℝ)).indicator (fun _ => C) p)) ∂mu X Z := by
    refine integral_mono_of_nonneg (Eventually.of_forall h0) (i0.add (i1.add i2)) ?_
    filter_upwards [hf, ae_mu] with p hp hm
    have n1 : 0 ≤ (Ioo 0 e ×ˢ Ioo 0 Z : Set (ℝ × ℝ)).indicator (fun _ => C) p := indicator_nonneg (fun _ _ => hC) p
    have n2 : 0 ≤ (Ioo 0 X ×ˢ Ioo 0 e : Set (ℝ × ℝ)).indicator (fun _ => C) p := indicator_nonneg (fun _ _ => hC) p
    by_cases h1 : e ≤ p.1
    · by_cases h2 : e ≤ p.2
      · linarith [hp.2 h1 h2]
      · have : (Ioo 0 X ×ˢ Ioo 0 e : Set (ℝ × ℝ)).indicator (fun _ => C) p = C :=
          indicator_of_mem (show p ∈ (Ioo 0 X ×ˢ Ioo 0 e : Set (ℝ × ℝ)) from ⟨hm.1, hm.2.1, not_le.1 h2⟩) _
        linarith [hp.1]
    · have : (Ioo 0 e ×ˢ Ioo 0 Z : Set (ℝ × ℝ)).indicator (fun _ => C) p = C :=
        indicator_of_mem (show p ∈ (Ioo 0 e ×ˢ Ioo 0 Z : Set (ℝ × ℝ)) from ⟨⟨hm.1.1, not_le.1 h1⟩, hm.2⟩) _
      linarith [hp.1]
  refine key.trans ?_
  have s1 := integral_add i0 (i1.add i2)
  simp only [Pi.add_apply] at s1
  rw [s1, integral_add i1 i2, integral_const, integral_indicator_const _ m1, integral_indicator_const _ m2,
    mu_block le_rfl he.le heX le_rfl (he.le.trans heZ) le_rfl, mu_block le_rfl (he.le.trans heX) le_rfl le_rfl he.le heZ]
  simp only [smul_eq_mul]
  have hZ : 0 < Z := he.trans_le heZ
  have e2 : e ^ 2 * Z ≤ e * Z := mul_le_mul_of_nonneg_right (by nlinarith) hZ.le
  have e3 : 0 ≤ X ^ 2 * e := by positivity
  have e4 : 0 ≤ e * Z := by positivity
  have : (e ^ 2 - 0 ^ 2) / 2 * (Z - 0) * C + (X ^ 2 - 0 ^ 2) / 2 * (e - 0) * C ≤ C * (e * (Z + X ^ 2)) := by
    have := mul_le_mul_of_nonneg_left (show (e ^ 2 - 0 ^ 2) / 2 * (Z - 0) + (X ^ 2 - 0 ^ 2) / 2 * (e - 0) ≤ e * (Z + X ^ 2) by nlinarith) hC
    linarith
  linarith [mul_comm a ((mu X Z).real univ)]

section Field
variable {φ : ℝ × ℝ → ℝ}
/-- the two partial derivatives -/
def dR (φ : ℝ × ℝ → ℝ) (p : ℝ × ℝ) : ℝ := fderiv ℝ φ p (1, 0)
def dz (φ : ℝ × ℝ → ℝ) (p : ℝ × ℝ) : ℝ := fderiv ℝ φ p (0, 1)
theorem hasR (hφ : ContDiff ℝ 1 φ) (t s : ℝ) : HasDerivAt (fun x => φ (x, t)) (dR φ (s, t)) s :=
  ((hφ.differentiable one_ne_zero) (s, t)).hasFDerivAt.comp_hasDerivAt s ((hasDerivAt_id s).prodMk (hasDerivAt_const s t))
theorem hasz (hφ : ContDiff ℝ 1 φ) (s t : ℝ) : HasDerivAt (fun x => φ (s, x)) (dz φ (s, t)) t :=
  ((hφ.differentiable one_ne_zero) (s, t)).hasFDerivAt.comp_hasDerivAt t ((hasDerivAt_const t s).prodMk (hasDerivAt_id t))
theorem dR_cont (hφ : ContDiff ℝ 1 φ) : Continuous (dR φ) := by
  have h : Continuous (fderiv ℝ φ) := hφ.continuous_fderiv one_ne_zero
  unfold dR; fun_prop
theorem dz_cont (hφ : ContDiff ℝ 1 φ) : Continuous (dz φ) := by
  have h : Continuous (fderiv ℝ φ) := hφ.continuous_fderiv one_ne_zero
  unfold dz; fun_prop

theorem sq_near {w : Ve 2} {a b η : ℝ} (h1 : |w 0 - a| ≤ η) (h2 : |w 1 - b| ≤ η) : ‖w - vec a b‖ ^ 2 ≤ 2 * η ^ 2 := by
  rw [norm_sq_two]
  have e1 : (w 0 - a) ^ 2 ≤ η ^ 2 := sq_le_sq' (abs_le.1 h1).1 (abs_le.1 h1).2
  have e2 : (w 1 - b) ^ 2 ≤ η ^ 2 := sq_le_sq' (abs_le.1 h2).1 (abs_le.1 h2).2
  change (w 0 - a) ^ 2 + (w 1 - b) ^ 2 ≤ _
  linarith
theorem sq_bound {w : Ve 2} {a b B : ℝ} (h1 : |w 0| ≤ B) (h2 : |w 1| ≤ B) (h3 : |a| ≤ B) (h4 : |b| ≤ B) : ‖w - vec a b‖ ^ 2 ≤ 8 * B ^ 2 := by
  have := sq_near (w := w) (a := a) (b := b) (η := 2 * B) ((abs_sub _ _).trans (by linarith)) ((abs_sub _ _).trans (by linarith))
  linarith

variable {g : Grid X Z} {e η B : ℝ}
theorem pot_near (hg : g.Fine e) (h : Near X Z e η φ) : ∀ᵐ p ∂mu X Z, |g.pot (g.sample φ) p - φ p| ≤ η := by
  filter_upwards [ae_mu, ae_prod g.R.ae_cell g.z.ae_cell] with p hp hc
  obtain ⟨⟨i, hi, h1⟩, j, hj, h2⟩ := hc
  unfold Grid.pot
  rw [step_of_mem g.R.disj_cell g.z.disj_cell hi hj (show p ∈ _ from ⟨h1, h2⟩)]
  exact h (g.R.c i, g.z.c j) ⟨c_mem hi, c_mem hj⟩ p ⟨Ioo_subset_Icc_self hp.1, Ioo_subset_Icc_self hp.2⟩ (c_near_cell hg.1 hi h1) (c_near_cell hg.2 hj h2)

theorem fieldR_near (hφ : ContDiff ℝ 1 φ) (hg : g.Fine e) (h1 : Near X Z e η (dR φ)) (h2 : Near X Z e η (dz φ))
    (b1 : ∀ p ∈ Q X Z, |dR φ p| ≤ B) (b2 : ∀ p ∈ Q X Z, |dz φ p| ≤ B) :
    ∀ᵐ p ∂mu X Z, ‖g.fieldR φ (g.sample φ) p - grad φ p‖ ^ 2 ≤ 8 * B ^ 2 ∧
      (e ≤ p.1 → e ≤ p.2 → ‖g.fieldR φ (g.sample φ) p - grad φ p‖ ^ 2 ≤ 2 * η ^ 2) := by
  filter_upwards [ae_mu, ae_prod g.R.ae_dual g.z.ae_cell] with p hp hc
  have hQ : p ∈ Q X Z := ⟨Ioo_subset_Icc_self hp.1, Ioo_subset_Icc_self hp.2⟩
  have hB : 0 ≤ B := (abs_nonneg _).trans (b1 p hQ)
  obtain ⟨hR, j, hj, hz⟩ := hc
  rcases hR with hR | ⟨i, hi, hR⟩
  · have h0 : g.fieldR φ (g.sample φ) p = 0 := step_of_notMem fun i hi _ _ hq => g.R.strip_dual hi hR hq.1
    rw [h0]
    exact ⟨sq_bound (by simpa using hB) (by simpa using hB) (b1 p hQ) (b2 p hQ), fun h => absurd (hR.2.trans (c_zero_lt hg.1)) (not_lt.2 h)⟩
  · have h0 : g.fieldR φ (g.sample φ) p = g.faceR φ (g.sample φ) i j := step_of_mem g.R.disj_dual g.z.disj_cell hi hj ⟨hR, hz⟩
    rw [h0]
    constructor
    · refine sq_bound ?_ ?_ (b1 p hQ) (b2 p hQ)
      · exact slope_bound (r := g.R) (hasR hφ (g.z.c j)) hi fun ξ hξ => b1 _ ⟨hξ, c_mem hj⟩
      · have := toFace_near (r := g.R) (v := fun k => g.z.mid (g.sample φ k) j) (a := 0) (η := B) hi fun k hk _ => by
          rw [sub_zero]
          exact mid_bound (r := g.z) (hasz hφ (g.R.c k)) hj fun ξ hξ => b2 _ ⟨c_mem hk, hξ⟩
        rwa [sub_zero] at this
    · intro _ hz0
      refine sq_near ?_ ?_
      · exact slope_near (r := g.R) (hasR hφ (g.z.c j)) hg.1 hi hR fun ξ hξ hd => h1 (ξ, g.z.c j) ⟨hξ, c_mem hj⟩ p hQ hd (c_near_cell hg.2 hj hz)
      · exact toFace_near (r := g.R) (v := fun k => g.z.mid (g.sample φ k) j) hi fun k hk hki =>
          mid_near (r := g.z) (hasz hφ (g.R.c k)) hg.2 hj (cell_ne_zero hg.2 hz0 hz) hz fun ξ hξ hd =>
            h2 (g.R.c k, ξ) ⟨c_mem hk, hξ⟩ p hQ (c_near_dual hg.1 hi hR hk hki) hd

theorem fieldz_near (hφ : ContDiff ℝ 1 φ) (hg : g.Fine e) (h1 : Near X Z e η (dR φ)) (h2 : Near X Z e η (dz φ))
    (b1 : ∀ p ∈ Q X Z, |dR φ p| ≤ B) (b2 : ∀ p ∈ Q X Z, |dz φ p| ≤ B) :
    ∀ᵐ p ∂mu X Z, ‖g.fieldz φ (g.sample φ) p - grad φ p‖ ^ 2 ≤ 8 * B ^ 2 ∧
      (e ≤ p.1 → e ≤ p.2 → ‖g.fieldz φ (g.sample φ) p - grad φ p‖ ^ 2 ≤ 2 * η ^ 2) := by
  filter_upwards [ae_mu, ae_prod g.R.ae_cell g.z.ae_dual] with p hp hc
  have hQ : p ∈ Q X Z := ⟨Ioo_subset_Icc_self hp.1, Ioo_subset_Icc_self hp.2⟩
  have hB : 0 ≤ B := (abs_nonneg _).trans (b1 p hQ)
  obtain ⟨⟨i, hi, hR⟩, hz⟩ := hc
  rcases hz with hz | ⟨j, hj, hz⟩
  · have h0 : g.fieldz φ (g.sample φ) p = g.plane (g.sample φ) i := by
      unfold Grid.fieldz
      rw [step_of_notMem fun i _ j hj hq => g.z.strip_dual hj hz hq.2, zero_add]
      exact step_of_mem (j := 0) g.R.disj_cell (disj_one _) hi Nat.zero_lt_one ⟨hR, hz⟩
    rw [h0]
    refine ⟨sq_bound ?_ ?_ (b1 p hQ) (b2 p hQ), fun _ h => absurd (hz.2.trans (c_zero_lt hg.2)) (not_lt.2 h)⟩
    · exact mid_bound (r := g.R) (hasR hφ (g.z.c 0)) hi fun ξ hξ => b1 _ ⟨hξ, c_mem g.z.N_pos⟩
    · change |(0 : ℝ)| ≤ B
      rwa [abs_zero]
  · have h0 : g.fieldz φ (g.sample φ) p = g.facez φ (g.sample φ) i j := by
      unfold Grid.fieldz
      rw [step_of_mem g.R.disj_cell g.z.disj_dual hi hj (show p ∈ _ from ⟨hR, hz⟩),
        step_of_notMem (N := g.R.N) (M := 1) fun i _ _ _ hq => g.z.strip_dual hj hq.2 hz, add_zero]
    rw [h0]
    constructor
    · refine sq_bound ?_ ?_ (b1 p hQ) (b2 p hQ)
      · have := toFace_near (r := g.z) (v := fun k => g.R.mid (fun l => g.sample φ l k) i) (a := 0) (η := B) hj fun k hk _ => by
          rw [sub_zero]
          exact mid_bound (r := g.R) (hasR hφ (g.z.c k)) hi fun ξ hξ => b1 _ ⟨hξ, c_mem hk⟩
        rwa [sub_zero] at this
      · exact slope_bound (r := g.z) (hasz hφ (g.R.c i)) hj fun ξ hξ => b2 _ ⟨c_mem hi, hξ⟩
    · intro hR0 _
      refine sq_near ?_ ?_
      · exact toFace_near (r := g.z) (v := fun k => g.R.mid (fun l => g.sample φ l k) i) hj fun k hk hkj =>
          mid_near (r := g.R) (hasR hφ (g.z.c k)) hg.1 hi (cell_ne_zero hg.1 hR0 hR) hR fun ξ hξ hd =>
            h1 (ξ, g.z.c k) ⟨hξ, c_mem hk⟩ p hQ hd (c_near_dual hg.2 hj hz hk hkj)
      · exact slope_near (r := g.z) (hasz hφ (g.R.c i)) hg.2 hj hz fun ξ hξ hd => h2 (g.R.c i, ξ) ⟨c_mem hi, hξ⟩ p hQ (c_near_cell hg.1 hi hR) hd
end Field
end GRD1.PD

open GRD1.PD in
/-- PART D -/
theorem GRD1.sampling : GRD1.Sampling := by
  intro X Z hX hZ φ hφ ε hε
  obtain ⟨B1, hB1⟩ := exists_bd (X := X) (Z := Z) (dR_cont hφ)
  obtain ⟨B2, hB2⟩ := exists_bd (X := X) (Z := Z) (dz_cont hφ)
  set B := max B1 B2
  set m := (mu X Z).real univ
  have hm : 0 ≤ m := measureReal_nonneg
  set η := √(ε / (4 * (m + 1)))
  have hq : 0 < ε / (4 * (m + 1)) := by positivity
  have hη : 0 < η := Real.sqrt_pos.2 hq
  have hη2 : η ^ 2 = ε / (4 * (m + 1)) := Real.sq_sqrt hq.le
  have ha : 2 * η ^ 2 * m ≤ ε / 2 := by
    rw [hη2, show 2 * (ε / (4 * (m + 1))) * m = ε / 2 * (m / (m + 1)) by field_simp; ring]
    exact mul_le_of_le_one_right (by positivity) ((div_le_one (by positivity)).2 (by linarith))
  obtain ⟨δ0, d0, H0⟩ := exists_near (X := X) (Z := Z) hφ.continuous hη
  obtain ⟨δ1, d1, H1⟩ := exists_near (X := X) (Z := Z) (dR_cont hφ) hη
  obtain ⟨δ2, d2, H2⟩ := exists_near (X := X) (Z := Z) (dz_cont hφ) hη
  set C := 8 * B ^ 2 + 2 * η ^ 2
  have hC : 0 < C := by positivity
  set W := Z + X ^ 2
  have hW : 0 < W := by positivity
  set e := min (min (min 1 X) (min Z δ0)) (min (min δ1 δ2) (ε / (2 * (C * W))))
  have he : 0 < e := by
    have : 0 < ε / (2 * (C * W)) := by positivity
    simp only [e, lt_min_iff]; exact ⟨⟨⟨one_pos, hX⟩, hZ, d0⟩, ⟨d1, d2⟩, this⟩
  have hle : ((e ≤ 1 ∧ e ≤ X) ∧ e ≤ Z ∧ e ≤ δ0) ∧ (e ≤ δ1 ∧ e ≤ δ2) ∧ e ≤ ε / (2 * (C * W)) := by
    simp only [← le_min_iff]; exact le_rfl
  obtain ⟨⟨⟨l1, lX⟩, lZ, l0⟩, ⟨l3, l4⟩, l5⟩ := hle
  have hCe : C * (e * W) ≤ ε / 2 := by
    rw [le_div_iff₀ (by positivity)] at l5; linarith
  have fin : ∀ f : ℝ × ℝ → ℝ, (∀ p, 0 ≤ f p) → (∀ᵐ p ∂mu X Z, f p ≤ C ∧ (e ≤ p.1 → e ≤ p.2 → f p ≤ 2 * η ^ 2)) →
      ∫ p, f p ∂mu X Z ≤ ε := fun f h0 hf => by
    have := int_le (a := 2 * η ^ 2) (by positivity) hC.le he l1 lX lZ h0 hf
    linarith
  refine ⟨e, he, fun g hg => ⟨fin _ (fun p => sq_nonneg _) ?_, fin _ (fun p => sq_nonneg _) ?_, fin _ (fun p => sq_nonneg _) ?_⟩⟩
  · filter_upwards [pot_near hg (H0 e l0)] with p hp
    have h1 : (g.pot (g.sample φ) p - φ p) ^ 2 ≤ η ^ 2 := sq_le_sq' (abs_le.1 hp).1 (abs_le.1 hp).2
    exact ⟨by nlinarith [sq_nonneg B, sq_nonneg η], fun _ _ => by nlinarith [sq_nonneg η]⟩
  · filter_upwards [fieldR_near hφ hg (H1 e l3) (H2 e l4) (fun p hp => (hB1 p hp).trans (le_max_left B1 B2)) (fun p hp => (hB2 p hp).trans (le_max_right B1 B2))] with p hp
    exact ⟨hp.1.trans (by linarith [sq_nonneg η] : 8 * B ^ 2 ≤ C), hp.2⟩
  · filter_upwards [fieldz_near hφ hg (H1 e l3) (H2 e l4) (fun p hp => (hB1 p hp).trans (le_max_left B1 B2)) (fun p hp => (hB2 p hp).trans (le_max_right B1 B2))] with p hp
    exact ⟨hp.1.trans (by linarith [sq_nonneg η] : 8 * B ^ 2 ≤ C), hp.2⟩

#print axioms GRD1.sampling
