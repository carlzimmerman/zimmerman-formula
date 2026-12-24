import LCC4_Soft
import LCC5_Tide
/-! To first order two bendings add up: the second change of gravity's part of the action, once by the sum of two bendings and once by H, is the sum of the two second changes. -/
open Set Filter Topology
open scoped ContDiff
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

/-- the last number of a jet is settled by the function -/
lemma jet_uniq {f : ℝ → ℝ → ℝ} {x a b c x' a' b' c' : ℝ} (h : Jet f x a b c) (h' : Jet f x' a' b' c') : c = c' := by
  obtain ⟨d, d1, -, d3⟩ := h.col
  obtain ⟨e, e1, -, e3⟩ := h'.col
  have : d =ᶠ[𝓝 0] e := by filter_upwards [d1, e1] with r h1 h2 using h1.unique h2
  exact d3.unique (e3.congr_of_eventuallyEq this)

/-- the jet of a smooth function along two straight lines -/
lemma jet_lines {ι : Type*} [Fintype ι] {Φ : (ι → ℝ) → ℝ} {x : ι → ℝ} (hΦ : ContDiffAt ℝ 2 Φ x) (a b : ι → ℝ) :
    Jet (fun r s => Φ (x + r • a + s • b)) (Φ x) (fderiv ℝ Φ x a) (fderiv ℝ Φ x b) (fderiv ℝ (fderiv ℝ Φ) x a b) := by
  have dF := ((hΦ.fderiv_right (m := 1) (by norm_num)).differentiableAt (by simp)).hasFDerivAt
  have g1 : HasDerivAt (fun r : ℝ => x + r • a) a 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const a).const_add x
  have g0 : x + (0 : ℝ) • a = x := by simp
  have near : ∀ᶠ r : ℝ in 𝓝 0, ContDiffAt ℝ 2 Φ (x + r • a) := g1.continuousAt.eventually (by simp only [g0]; exact hΦ.eventually (by simp))
  refine ⟨by simp, ?_, fun r => fderiv ℝ Φ (x + r • a) b, ?_, by simp only [g0], ?_⟩
  · have := HasFDerivAt.comp_hasDerivAt (f := fun r : ℝ => x + r • a) (0 : ℝ) (by rw [g0]; exact (hΦ.differentiableAt (by simp)).hasFDerivAt) g1
    simp only [zero_smul, add_zero]; exact this
  · filter_upwards [near] with r u
    have g2 : HasDerivAt (fun s : ℝ => x + r • a + s • b) b 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const b).const_add (x + r • a)
    exact HasFDerivAt.comp_hasDerivAt (f := fun s : ℝ => x + r • a + s • b) (0 : ℝ) (by simp only [zero_smul, add_zero]; exact (u.differentiableAt (by simp)).hasFDerivAt) g2
  · have k1 : HasDerivAt (fun r : ℝ => fderiv ℝ Φ (x + r • a)) (fderiv ℝ (fderiv ℝ Φ) x a) 0 := by
      have := HasFDerivAt.comp_hasDerivAt (f := fun r : ℝ => x + r • a) (0 : ℝ) (by rw [g0]; exact dF) g1; exact this
    simpa using k1.clm_apply (hasDerivAt_const (0 : ℝ) b)

lemma jet_both {ι : Type*} [Fintype ι] {Φ : (ι → ℝ) → ℝ} {x : ι → ℝ} (hΦ : ContDiffAt ℝ 2 Φ x) {a a' b : ι → ℝ} {x1 y1 z1 c1 x2 y2 z2 c2 : ℝ}
    (h1 : Jet (fun r s => Φ (x + r • a + s • b)) x1 y1 z1 c1) (h2 : Jet (fun r s => Φ (x + r • a' + s • b)) x2 y2 z2 c2) :
    ∃ x3 y3 z3, Jet (fun r s => Φ (x + r • (a + a') + s • b)) x3 y3 z3 (c1 + c2) := by
  refine ⟨_, _, _, (jet_lines hΦ (a + a') b).vals rfl rfl rfl ?_⟩
  rw [map_add, ContinuousLinearMap.add_apply, jet_uniq (jet_lines hΦ a b) h1, jet_uniq (jet_lines hΦ a' b) h2]

/-- places of a metric and of its slopes in one list -/
abbrev Spots := (Fin 4 × Fin 4) ⊕ (Fin 4 × Fin 4 × Fin 4)
def pack (g : Tab) (k : Slopes) : Spots → ℝ := Sum.elim (fun q => g q.1 q.2) fun q => k q.1 q.2.1 q.2.2
def tabOf (x : Spots → ℝ) : Tab := Matrix.of fun i j => x (Sum.inl (i, j))
def sloOf (x : Spots → ℝ) : Slopes := fun c => Matrix.of fun i j => x (Sum.inr (c, i, j))
lemma tab_pack (g : Tab) (k : Slopes) : tabOf (pack g k) = g := by ext i j; rfl
lemma slo_pack (g : Tab) (k : Slopes) : sloOf (pack g k) = k := by funext c; ext i j; rfl

/-- gravity's part per volume and time, times 16 pi G -/
noncomputable def gra (lam Lam : ℝ) (g : Tab) (k : Slopes) : ℝ := Lag g k - lam * (vol g * Theta g k ^ 2) - 2 * Lam * vol g

lemma gra_cd (lam Lam : ℝ) {a : ℝ} (ha : 0 < a) (k : Slopes) : ContDiffAt ℝ 2 (fun x : Spots → ℝ => gra lam Lam (tabOf x) (sloOf x)) (pack (even 1 a) k) := by
  have g1 : ∀ i j, ContDiffAt ℝ 2 (fun x : Spots → ℝ => tabOf x i j) (pack (even 1 a) k) := fun i j => (contDiff_apply ℝ ℝ (Sum.inl (i, j) : Spots)).contDiffAt
  have k1 : ∀ c i j, ContDiffAt ℝ 2 (fun x : Spots → ℝ => sloOf x c i j) (pack (even 1 a) k) := fun c i j => (contDiff_apply ℝ ℝ (Sum.inr (c, i, j) : Spots)).contDiffAt
  have d1 : (tabOf (pack (even 1 a) k)).det < 0 := by rw [tab_pack]; exact even_neg one_pos ha
  have d2 : (tabOf (pack (even 1 a) k))⁻¹ 0 0 < 0 := by rw [tab_pack]; exact even_i00 one_pos ha
  have V := cd_vol (g := tabOf) g1 d1
  exact ((cd_lag (g := tabOf) g1 d1 k1).sub (contDiffAt_const.mul (V.mul ((cd_theta (g := tabOf) g1 d1.ne d2 k1).pow 2)))).sub (contDiffAt_const.mul V)

lemma gra_both (lam Lam : ℝ) {a : ℝ} (ha : 0 < a) (p : ℝ) {G G' H : Tab} {K K' KH : Slopes} {x1 y1 z1 c1 x2 y2 z2 c2 : ℝ}
    (h1 : Jet (fun r s => gra lam Lam (met a G H r s) (slo a p K KH r s)) x1 y1 z1 c1) (h2 : Jet (fun r s => gra lam Lam (met a G' H r s) (slo a p K' KH r s)) x2 y2 z2 c2) :
    ∃ x3 y3 z3, Jet (fun r s => gra lam Lam (met a (G + G') H r s) (slo a p (K + K') KH r s)) x3 y3 z3 (c1 + c2) := by
  have e : ∀ (G : Tab) (K : Slopes) (r s : ℝ), gra lam Lam (met a G H r s) (slo a p K KH r s) =
      (fun x : Spots → ℝ => gra lam Lam (tabOf x) (sloOf x)) (pack (even 1 a) (evk 1 a 0 p) + r • pack G K + s • pack H KH) := fun G K r s => by
    have : pack (even 1 a) (evk 1 a 0 p) + r • pack G K + s • pack H KH = pack (met a G H r s) (slo a p K KH r s) := by
      funext q; rcases q with q | q <;> rfl
    simp only [this, tab_pack, slo_pack]
  have e' : pack G K + pack G' K' = pack (G + G') (K + K') := by funext q; rcases q with q | q <;> rfl
  obtain ⟨x3, y3, z3, J⟩ := jet_both (gra_cd lam Lam ha (evk 1 a 0 p)) (h1.same fun r s => (e G K r s).symm) (h2.same fun r s => (e G' K' r s).symm)
  rw [e'] at J
  exact ⟨x3, y3, z3, J.same fun r s => e _ _ r s⟩

end LCC5
