import SOB1.H1c

/-!
# SOB1.Flux — A2: the flux hypotheses (Lip), (Mon_S) and the fluxes they cover

* `mono_ineq`: <a(|p|) p - a(|q|) q, p - q> >= min(a(|p|), a(|q|)) |p - q|^2 for a nondecreasing on [0, infinity).
* `gB` (form B's flux muB(|w|/a0) w): (Lip) with Lambda = 2 (`gB_lip`).
* R2-T3 `eps_flux`: (muB(|w|/a0) + eps) w satisfies (Lip) with 2 + eps and (Mon) on all of R^d with eps.
* R3-T1 `formB_mon_delta`: gB satisfies (Mon) on S_delta = {|w| >= delta} with muB(delta/a0).
* `Df_lip`, `Df_mon_delta`: the same for SOB1's flux K.Df = (2c/a0^2) gB (= gB/(4 pi G) for form B's coefficients).
-/

open Real Set

namespace SOB1

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- (Lip) -/
def FluxLip (A : E → E) (Λ : ℝ) : Prop := ∀ p q, ‖A p - A q‖ ≤ Λ * ‖p - q‖

/-- (Mon_S) -/
def FluxMon (A : E → E) (S : Set E) (lam : ℝ) : Prop :=
  ∀ p ∈ S, ∀ q ∈ S, lam * ‖p - q‖ ^ 2 ≤ inner ℝ (A p - A q) (p - q)

theorem mono_ineq_le (a : ℝ → ℝ) (ha : MonotoneOn a (Ici 0)) (p q : E) (hpq : ‖q‖ ≤ ‖p‖) :
    a ‖q‖ * ‖p - q‖ ^ 2 ≤ inner ℝ (a ‖p‖ • p - a ‖q‖ • q) (p - q) := by
  have e : a ‖p‖ • p - a ‖q‖ • q = a ‖q‖ • (p - q) + (a ‖p‖ - a ‖q‖) • p := by
    rw [smul_sub, sub_smul]; abel
  rw [e, inner_add_left, inner_smul_left, inner_smul_left, real_inner_self_eq_norm_sq]
  simp only [conj_trivial]
  have h1 : 0 ≤ a ‖p‖ - a ‖q‖ := sub_nonneg.2 (ha (norm_nonneg q) (norm_nonneg p) hpq)
  have h2 : 0 ≤ inner ℝ p (p - q) := by
    rw [inner_sub_right, real_inner_self_eq_norm_sq]
    have := real_inner_le_norm p q
    nlinarith [norm_nonneg p, norm_nonneg q]
  nlinarith [mul_nonneg h1 h2]

theorem mono_ineq (a : ℝ → ℝ) (ha : MonotoneOn a (Ici 0)) (p q : E) :
    min (a ‖p‖) (a ‖q‖) * ‖p - q‖ ^ 2 ≤ inner ℝ (a ‖p‖ • p - a ‖q‖ • q) (p - q) := by
  rcases le_total ‖q‖ ‖p‖ with h | h
  · refine le_trans ?_ (mono_ineq_le a ha p q h)
    exact mul_le_mul_of_nonneg_right (min_le_right _ _) (sq_nonneg _)
  · have h' := mono_ineq_le a ha q p h
    have e1 : inner ℝ (a ‖q‖ • q - a ‖p‖ • p) (q - p) = inner ℝ (a ‖p‖ • p - a ‖q‖ • q) (p - q) := by
      rw [← neg_sub (a ‖p‖ • p), ← neg_sub p, inner_neg_neg]
    rw [e1, norm_sub_rev] at h'
    refine le_trans ?_ h'
    exact mul_le_mul_of_nonneg_right (min_le_left _ _) (sq_nonneg _)

theorem muB_mono : MonotoneOn DRV1.muB (Ici 0) := by
  intro x hx y hy hxy
  simp only [mem_Ici] at hx hy
  unfold DRV1.muB
  rw [div_le_div_iff₀ (by linarith) (by linarith)]
  nlinarith

theorem muB_nonneg' {x : ℝ} (hx : 0 ≤ x) : 0 ≤ DRV1.muB x := by unfold DRV1.muB; positivity

theorem muB_le_one' {x : ℝ} (hx : 0 ≤ x) : DRV1.muB x ≤ 1 := by
  unfold DRV1.muB; rw [div_le_one (by linarith)]; linarith

/-- form B's flux, up to the constant -/
noncomputable def gB (a0 : ℝ) (w : E) : E := DRV1.muB (‖w‖ / a0) • w

theorem muB_sub {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) :
    DRV1.muB x - DRV1.muB y = (x - y) / ((1 + x) * (1 + y)) := by
  unfold DRV1.muB; field_simp; ring

theorem gB_lip {a0 : ℝ} (ha : 0 < a0) : FluxLip (gB (E := E) a0) 2 := by
  intro p q
  set x := ‖p‖ / a0
  set y := ‖q‖ / a0
  have hx : 0 ≤ x := by positivity
  have hy : 0 ≤ y := by positivity
  have e : gB a0 p - gB a0 q = DRV1.muB x • (p - q) + (DRV1.muB x - DRV1.muB y) • q := by
    unfold gB; rw [smul_sub, sub_smul]; abel
  rw [e]
  refine (norm_add_le _ _).trans ?_
  rw [norm_smul, norm_smul, Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg (muB_nonneg' hx)]
  have h1 : DRV1.muB x * ‖p - q‖ ≤ ‖p - q‖ :=
    mul_le_of_le_one_left (norm_nonneg _) (muB_le_one' hx)
  have h2 : |DRV1.muB x - DRV1.muB y| * ‖q‖ ≤ ‖p - q‖ := by
    rw [muB_sub hx hy, abs_div, abs_of_pos (by positivity : (0:ℝ) < (1 + x) * (1 + y))]
    have hq : ‖q‖ = a0 * y := by simp only [y]; field_simp
    have hxy : |x - y| * a0 ≤ ‖p - q‖ := by
      have : x - y = (‖p‖ - ‖q‖) / a0 := by simp only [x, y]; ring
      rw [this, abs_div, abs_of_pos ha, div_mul_cancel₀ _ ha.ne']
      exact abs_norm_sub_norm_le p q
    rw [hq, div_mul_eq_mul_div, div_le_iff₀ (by positivity)]
    have hy1 : y ≤ (1 + x) * (1 + y) := by nlinarith
    calc |x - y| * (a0 * y) = (|x - y| * a0) * y := by ring
      _ ≤ ‖p - q‖ * y := mul_le_mul_of_nonneg_right hxy hy
      _ ≤ ‖p - q‖ * ((1 + x) * (1 + y)) := mul_le_mul_of_nonneg_left hy1 (norm_nonneg _)
  linarith

theorem gB_mon_aux {a0 : ℝ} (ha : 0 < a0) (p q : E) :
    min (DRV1.muB (‖p‖ / a0)) (DRV1.muB (‖q‖ / a0)) * ‖p - q‖ ^ 2 ≤ inner ℝ (gB a0 p - gB a0 q) (p - q) :=
  mono_ineq (fun t => DRV1.muB (t / a0)) (fun s hs t ht hst => muB_mono (div_nonneg hs ha.le)
    (div_nonneg ht ha.le) (div_le_div_of_nonneg_right hst ha.le)) p q

/-- R3-T1 -/
theorem formB_mon_delta {a0 δ : ℝ} (ha : 0 < a0) (hδ : 0 < δ) :
    FluxLip (gB (E := E) a0) 2 ∧ FluxMon (gB (E := E) a0) {w | δ ≤ ‖w‖} (DRV1.muB (δ / a0)) ∧
      0 < DRV1.muB (δ / a0) := by
  refine ⟨gB_lip ha, fun p hp q hq => ?_, by unfold DRV1.muB; positivity⟩
  refine le_trans (mul_le_mul_of_nonneg_right ?_ (sq_nonneg _)) (gB_mon_aux ha p q)
  have hd : 0 ≤ δ / a0 := by positivity
  exact le_min (muB_mono hd (show (0:ℝ) ≤ ‖p‖ / a0 by positivity) (div_le_div_of_nonneg_right hp ha.le))
    (muB_mono hd (show (0:ℝ) ≤ ‖q‖ / a0 by positivity) (div_le_div_of_nonneg_right hq ha.le))

/-- the eps-regularised flux -/
noncomputable def gEps (a0 ε : ℝ) (w : E) : E := gB a0 w + ε • w

/-- R2-T3 -/
theorem eps_flux {a0 ε : ℝ} (ha : 0 < a0) (hε : 0 < ε) :
    FluxLip (gEps (E := E) a0 ε) (2 + ε) ∧ FluxMon (gEps (E := E) a0 ε) univ ε := by
  constructor
  · intro p q
    have e : gEps a0 ε p - gEps a0 ε q = (gB a0 p - gB a0 q) + ε • (p - q) := by
      unfold gEps; rw [smul_sub]; abel
    rw [e]
    refine (norm_add_le _ _).trans ?_
    rw [norm_smul, Real.norm_eq_abs, abs_of_pos hε]
    have := gB_lip (E := E) ha p q
    linarith
  · intro p _ q _
    have e : gEps a0 ε p - gEps a0 ε q = (gB a0 p - gB a0 q) + ε • (p - q) := by
      unfold gEps; rw [smul_sub]; abel
    rw [e, inner_add_left, inner_smul_left, real_inner_self_eq_norm_sq]
    simp only [conj_trivial]
    have h := gB_mon_aux (E := E) ha p q
    have h0 : 0 ≤ min (DRV1.muB (‖p‖ / a0)) (DRV1.muB (‖q‖ / a0)) :=
      le_min (muB_nonneg' (by positivity)) (muB_nonneg' (by positivity))
    nlinarith [mul_nonneg h0 (sq_nonneg ‖p - q‖)]

/-- scaling -/
theorem lip_smul {A : E → E} {Λ κ : ℝ} (hκ : 0 ≤ κ) (h : FluxLip A Λ) : FluxLip (fun w => κ • A w) (κ * Λ) := by
  intro p q
  rw [← smul_sub, norm_smul, Real.norm_eq_abs, abs_of_nonneg hκ, mul_assoc]
  exact mul_le_mul_of_nonneg_left (h p q) hκ

theorem mon_smul {A : E → E} {S : Set E} {lam κ : ℝ} (hκ : 0 ≤ κ) (h : FluxMon A S lam) :
    FluxMon (fun w => κ • A w) S (κ * lam) := by
  intro p hp q hq
  rw [← smul_sub, inner_smul_left, conj_trivial, mul_assoc]
  exact mul_le_mul_of_nonneg_left (h p hp q hq) hκ

theorem Df_eq (K : Coef) (w : E) : K.Df w = (2 * K.c / K.a0 ^ 2) • gB K.a0 w := by
  unfold Coef.Df gB
  rw [K.norm_scale, smul_smul]

/-- SOB1's flux for form B's coefficients: (Lip) with 2/(4 pi G), (Mon) on S_delta with muB(delta/a0)/(4 pi G) -/
theorem formB_Df {G a0 δ : ℝ} (hG : 0 < G) (ha : 0 < a0) (hδ : 0 < δ) :
    FluxLip ((Box.formBCoef hG ha).Df (E := E)) (1 / (4 * π * G) * 2) ∧
      FluxMon ((Box.formBCoef hG ha).Df (E := E)) {w | δ ≤ ‖w‖} (1 / (4 * π * G) * DRV1.muB (δ / a0)) := by
  have hκ : 2 * (Box.formBCoef hG ha).c / (Box.formBCoef hG ha).a0 ^ 2 = 1 / (4 * π * G) := by
    simp only [Box.formBCoef]; field_simp; ring
  have hf : (Box.formBCoef hG ha).Df (E := E) = fun w => (1 / (4 * π * G)) • gB a0 w := by
    funext w; rw [Df_eq, hκ]; rfl
  have h0 : 0 ≤ 1 / (4 * π * G) := by have := Real.pi_pos; positivity
  obtain ⟨hl, hm, -⟩ := formB_mon_delta (E := E) ha hδ
  rw [hf]
  exact ⟨lip_smul h0 hl, mon_smul h0 hm⟩

end SOB1
