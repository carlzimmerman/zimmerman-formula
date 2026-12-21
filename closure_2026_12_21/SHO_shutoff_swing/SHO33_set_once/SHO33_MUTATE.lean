import Mathlib

/-!
# SHO33: can cosmic history tie the law's scale to the dark energy?

Units c = 1, 8 pi G = 1.  x is the clock's acceleration, a the law's scale, V the dark energy density, r = V/a^2 = 8 pi/kappa^2
(premises P2, Einstein equation, definition of kappa, as in SHO1).
Lean certifies that conclusions follow from premises.  It does not certify the premises.
-/

open Real Asymptotics Filter Topology

noncomputable section
namespace SHO33

/-- The adopted law's energy function, in units a^2. -/
def G2 (u : ℝ) : ℝ := 2 * (u - Real.log (1 + u))

/-- The law term of the action, up to its sign: scale a, clock acceleration x. -/
def W (a x : ℝ) : ℝ := a ^ 2 * G2 (|x| / a)

lemma G2_nonneg {u : ℝ} (hu : 0 ≤ u) : 0 ≤ G2 u := by
  have := Real.log_le_sub_one_of_pos (show (0:ℝ) < 1 + u by linarith)
  unfold G2; linarith

lemma G2_le_sq {u : ℝ} (hu : 0 ≤ u) : G2 u ≤ u ^ 2 := by
  have h := Real.le_log_one_add_of_nonneg hu
  have h2 : u - u ^ 2 / 2 ≤ 2 * u / (u + 2) := by
    rw [le_div_iff₀ (by linarith)]; nlinarith [pow_nonneg hu 3]
  unfold G2; linarith

/-! ## 1. The expanding background does not see the law's scale -/

/-- The law term is at most x^2, whatever the scale. -/
theorem law_term_bound {a : ℝ} (ha : 0 < a) (x : ℝ) : 0 ≤ W a x ∧ W a x ≤ x ^ 2 := by
  have hu : 0 ≤ |x| / a := by positivity
  refine ⟨mul_nonneg (sq_nonneg a) (G2_nonneg hu), ?_⟩
  have h := mul_le_mul_of_nonneg_left (G2_le_sq hu) (sq_nonneg a)
  have e : a ^ 2 * (|x| / a) ^ 2 = x ^ 2 := by rw [div_pow, sq_abs]; field_simp
  unfold W; linarith

/-- Second order is blind too: the scale first enters with the cube of x. -/
theorem second_order_blind {a : ℝ} (ha : 0 < a) (x : ℝ) : |W a x - x ^ 2| ≤ 2 * |x| ^ 3 / (3 * a) := by
  have hu : 0 ≤ |x| / a := by positivity
  have key : ∀ u : ℝ, 0 ≤ u → Real.log (1 + u) ≤ u - u ^ 2 / 2 + u ^ 3 / 3 := by
    have hd : ∀ u : ℝ, 0 ≤ u → HasDerivAt (fun u : ℝ => u - u ^ 2 / 2 + u ^ 3 / 3 - Real.log (1 + u))
        (u ^ 3 / (1 + u)) u := by
      intro u h0
      have h1 : (1 + u) ≠ 0 := by linarith
      have hl : HasDerivAt (fun u : ℝ => Real.log (1 + u)) (1 / (1 + u)) u :=
        ((hasDerivAt_id u).const_add 1).log h1
      have hp := (((hasDerivAt_id u).sub (((hasDerivAt_id u).pow 2).div_const 2)).add
        (((hasDerivAt_id u).pow 3).div_const 3)).sub hl
      refine HasDerivAt.congr_deriv (f := fun u : ℝ => u - u ^ 2 / 2 + u ^ 3 / 3 - Real.log (1 + u)) hp ?_
      simp only [id]; push_cast; field_simp; ring
    have hm : MonotoneOn (fun u : ℝ => u - u ^ 2 / 2 + u ^ 3 / 3 - Real.log (1 + u)) (Set.Ici 0) := by
      apply monotoneOn_of_deriv_nonneg (convex_Ici 0)
      · exact fun u h => (hd u h).continuousAt.continuousWithinAt
      · intro u h; rw [interior_Ici] at h; exact (hd u (le_of_lt h)).differentiableAt.differentiableWithinAt
      · intro u h; rw [interior_Ici] at h
        have h' : (0:ℝ) < u := h
        rw [(hd u h'.le).deriv]; positivity
    intro u h0
    have := hm (Set.mem_Ici.2 le_rfl) (Set.mem_Ici.2 h0) h0
    simp at this; linarith
  have h1 := (law_term_bound ha x).2
  have h2 := key _ hu
  have h3 : x ^ 2 - 2 * |x| ^ 3 / (3 * a) ≤ W a x := by
    have : a ^ 2 * ((|x| / a) ^ 2 - 2 / 3 * (|x| / a) ^ 3) ≤ a ^ 2 * G2 (|x| / a) := by
      apply mul_le_mul_of_nonneg_left _ (sq_nonneg a); unfold G2; linarith
    have e : a ^ 2 * ((|x| / a) ^ 2 - 2 / 3 * (|x| / a) ^ 3) = x ^ 2 - 2 * |x| ^ 3 / (3 * a) := by
      rw [← sq_abs x]; field_simp
    unfold W; linarith
  have h4 : 0 ≤ 2 * |x| ^ 3 / (3 * a) := by positivity
  rw [abs_le]; constructor <;> linarith

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]

/-- **T2.** E holds every other variable of the history (metric, lapse, fields, matter).  B is the rest of the action; y is a
solution (B is stationary there).  The law's scale is any positive function alpha of those variables, field-dependent included.
Then (y, x = 0) solves the full theory, whatever alpha is. -/
theorem background_blind (B : E → ℝ) (y : E) (hB : HasFDerivAt B (0 : E →L[ℝ] ℝ) y) (al : E → ℝ) (hal : ∀ p, 0 < al p) :
    HasFDerivAt (fun q : E × ℝ => B q.1 + W (al q.1) q.2) (0 : E × ℝ →L[ℝ] ℝ) (y, 0) := by
  have h1 : HasFDerivAt (fun q : E × ℝ => B q.1) (0 : E × ℝ →L[ℝ] ℝ) (y, 0) := by
    have h := HasFDerivAt.comp (y, (0:ℝ)) (f := Prod.fst) (g := B) hB hasFDerivAt_fst
    rw [ContinuousLinearMap.zero_comp] at h; exact h
  have h2 : HasFDerivAt (fun q : E × ℝ => W (al q.1) q.2) (0 : E × ℝ →L[ℝ] ℝ) (y, 0) := by
    apply IsBigO.hasFDerivAt (n := 2) _ (by norm_num)
    apply IsBigO.of_bound 1
    filter_upwards with q
    have hb := law_term_bound (hal q.1) q.2
    have hn : |q.2| ≤ ‖q - (y, 0)‖ := by
      have := norm_snd_le (q - (y, (0:ℝ))); simpa using this
    rw [Real.norm_of_nonneg hb.1, Real.norm_of_nonneg (by positivity), one_mul]
    calc W (al q.1) q.2 ≤ q.2 ^ 2 := hb.2
      _ = |q.2| ^ 2 := (sq_abs _).symm
      _ ≤ _ := pow_le_pow_left₀ (abs_nonneg _) hn 2
  have h := h1.add h2
  rw [add_zero] at h; exact h

/-- **No selection.** One and the same history, with the same dark energy V, is a solution for every kappa > 0: only the
normalisation s of the law's scale changes, and nothing in the history sees it. -/
theorem every_kappa_same_history (B : E → ℝ) (y : E) (hB : HasFDerivAt B (0 : E →L[ℝ] ℝ) y) (al : E → ℝ) (hal : ∀ p, 0 < al p)
    {V : ℝ} (hV : 0 < V) {k : ℝ} (hk : 0 < k) :
    ∃ s : ℝ, 0 < s ∧ HasFDerivAt (fun q : E × ℝ => B q.1 + W (s * al q.1) q.2) (0 : E × ℝ →L[ℝ] ℝ) (y, 0) ∧
      V = 8 * π / k ^ 2 * (s * al y) ^ 2 := by
  have hy := hal y
  have hs : 0 < Real.sqrt (V * k ^ 2 / (8 * π)) / al y := by positivity
  refine ⟨_, hs, background_blind B y hB (fun p => _ * al p) (fun p => mul_pos hs (hal p)), ?_⟩
  rw [div_mul_cancel₀ _ hy.ne', Real.sq_sqrt (by positivity)]
  field_simp

/-! ## 2. Rescaling families -/

/-- **T1.** D: initial data, F: final ratio.  If maps T s take data to data and multiply the final ratio by s, every positive
ratio is reached, as soon as one is. -/
theorem rescaling_reaches_all {D : Type*} (F : D → ℝ) (T : ℝ → D → D) (hT : ∀ s d, 0 < s → F (T s d) = s * F d)
    {d0 : D} (h0 : 0 < F d0) {r : ℝ} (hr : 0 < r) : ∃ d, F d = r :=
  ⟨T (r / F d0) d0, by rw [hT _ _ (div_pos hr h0), div_mul_cancel₀ _ h0.ne']⟩

/-- So a ratio that is the same for all initial data can only be zero. -/
theorem rescaling_blocks_selection {D : Type*} (F : D → ℝ) (T : ℝ → D → D) (hT : ∀ s d, 0 < s → F (T s d) = s * F d)
    {r : ℝ} (d0 : D) (hc : ∀ d, F d = r) : r = 0 := by
  have h := hT 2 d0 (by norm_num); rw [hc, hc] at h; linarith

/-! ## 3. Clock rate, scanner, friction, logarithm, structure -/

/-- a = al * theta in de Sitter space (3 H^2 = V): the end state gives r = 1/(3 al^2), and every kappa has its al. -/
theorem clock_rate_every_kappa {H k : ℝ} (hH : 0 < H) (hk : 0 < k) :
    (∀ al : ℝ, 0 < al → 3 * H ^ 2 / (al * (3 * H)) ^ 2 = 1 / (3 * al ^ 2)) ∧
      ∃ al : ℝ, 0 < al ∧ 1 / (3 * al ^ 2) = 8 * π / k ^ 2 := by
  constructor
  · intro al hal; field_simp
  · refine ⟨Real.sqrt (k ^ 2 / (24 * π)), by positivity, ?_⟩
    rw [Real.sq_sqrt (by positivity)]; field_simp; ring

/-- A scale that follows H drifts by more than 0.206 in log10 between z = 0 and 1 (Omega_m = 0.315, H^2 ratio 3.205). -/
theorem following_H_drifts : 0.206 * Real.log 10 < Real.log (Real.sqrt 3.205) := by
  rw [Real.log_sqrt (by norm_num)]
  have h : Real.log ((10:ℝ) ^ 103) < Real.log ((3.205:ℝ) ^ 250) := Real.log_lt_log (by positivity) (by norm_num)
  rw [Real.log_pow, Real.log_pow] at h; push_cast at h; linarith

/-- Scanner with the law's own function as bump height, a^2/(1 + y) = slope gf, y = theta/a, b = a^2/gf, V = theta^2/3.
It stops at y = b - 1, so 8 pi/kappa^2 = (b-1)^2/3, and every kappa has exactly one b > 1. -/
theorem scanner_every_kappa {k : ℝ} (hk : 0 < k) : ∃! b : ℝ, 1 < b ∧ (b - 1) ^ 2 / 3 = 8 * π / k ^ 2 := by
  have hp : 0 < 24 * π / k ^ 2 := by positivity
  refine ⟨1 + Real.sqrt (24 * π / k ^ 2), ⟨by have := Real.sqrt_pos.2 hp; linarith, ?_⟩, ?_⟩
  · rw [add_sub_cancel_left, Real.sq_sqrt hp.le]; ring
  · rintro b ⟨hb, h⟩
    have h2 : 24 * π / k ^ 2 = (b - 1) ^ 2 := by
      have : 24 * π / k ^ 2 = 3 * (8 * π / k ^ 2) := by ring
      rw [this, ← h]; ring
    rw [h2, Real.sqrt_sq (by linarith)]; ring

theorem scanner_stop {A gf y : ℝ} (hg : 0 < gf) (hy : 0 ≤ y) : A / (1 + y) = gf ↔ y = A / gf - 1 := by
  have : (1 + y) ≠ 0 := by linarith
  rw [div_eq_iff this, eq_sub_iff_add_eq, eq_div_iff hg.ne']; constructor <;> intro h <;> linarith

/-- Friction only lowers the energy.  If the energy was zero at time 0, the potential energy later is zero or negative. -/
theorem friction_only_lowers {ph v U U' H : ℝ → ℝ} (h1 : ∀ t, HasDerivAt ph (v t) t)
    (h2 : ∀ t, HasDerivAt v (-3 * H t * v t - U' (ph t)) t) (hU : ∀ p, HasDerivAt U (U' p) p) (hH : ∀ t, 0 ≤ H t)
    (h0 : v 0 ^ 2 / 2 + U (ph 0) = 0) {t : ℝ} (ht : 0 ≤ t) : U (ph t) ≤ 0 := by
  have hd : ∀ s, HasDerivAt (fun s => v s ^ 2 / 2 + U (ph s)) (-3 * H s * v s ^ 2) s := by
    intro s
    have := (((h2 s).pow 2).div_const 2).add ((hU (ph s)).comp s (h1 s))
    refine HasDerivAt.congr_deriv (f := fun s => v s ^ 2 / 2 + U (ph s)) this ?_
    push_cast; ring
  have ha : Antitone (fun s => v s ^ 2 / 2 + U (ph s)) := by
    apply antitone_of_deriv_nonpos (fun s => (hd s).differentiableAt)
    intro s; rw [(hd s).deriv]; nlinarith [mul_nonneg (hH s) (sq_nonneg (v s))]
  have h3 := ha ht
  simp only [h0] at h3; nlinarith [sq_nonneg (v t)]

/-- A potential whose scale comes from a logarithm has its stationary point below zero. -/
theorem logarithm_wrong_sign {B p0 : ℝ} (hB : 0 < B) (hp : 0 < p0) :
    HasDerivAt (fun p : ℝ => B * p ^ 4 * (2 * Real.log (p / p0) - 1 / 2)) 0 p0 ∧
      B * p0 ^ 4 * (2 * Real.log (p0 / p0) - 1 / 2) < 0 := by
  constructor
  · have hl : HasDerivAt (fun p : ℝ => Real.log (p / p0)) (1 / p0 / (p0 / p0)) p0 :=
      ((hasDerivAt_id p0).div_const p0).log (by simp [hp.ne'])
    have h := (((hasDerivAt_id p0).pow 4).const_mul B).mul ((hl.const_mul 2).sub_const (1 / 2))
    refine HasDerivAt.congr_deriv (f := fun p : ℝ => B * p ^ 4 * (2 * Real.log (p / p0) - 1 / 2)) h ?_
    simp only [id, Pi.pow_apply, div_self hp.ne', Real.log_one]; push_cast; field_simp; ring
  · rw [div_self hp.ne', Real.log_one]; have : 0 < B * p0 ^ 4 := by positivity
    linarith

/-- Set by the law's own energy in structure: r is an average of G2 u - u^2/(1+u), which is at most the average of u.
kappa <= 0.71 then needs an average field above 49 a0. -/
theorem structure_needs_strong_field {n : ℕ} (w u : Fin n → ℝ) (hw : ∀ i, 0 ≤ w i) (hu : ∀ i, 0 ≤ u i) {k : ℝ} (hk : 0 < k)
    (hk2 : k ≤ 0.71) (h : 8 * π / k ^ 2 = ∑ i, w i * (G2 (u i) - u i ^ 2 / (1 + u i))) : 49 < ∑ i, w i * u i := by
  have hle : ∀ x : ℝ, 0 ≤ x → G2 x - x ^ 2 / (1 + x) ≤ x := by
    intro x hx
    have h1 : 0 < 1 + x := by linarith
    have h2 := Real.one_sub_inv_le_log_of_pos h1
    have h3 : x - x ^ 2 / (1 + x) = 1 - (1 + x)⁻¹ := by field_simp; ring
    have h4 : 0 ≤ 1 - (1 + x)⁻¹ := by
      have : (1 + x)⁻¹ ≤ 1 := inv_le_one_of_one_le₀ (by linarith)
      linarith
    unfold G2; linarith
  have hs : ∑ i, w i * (G2 (u i) - u i ^ 2 / (1 + u i)) ≤ ∑ i, w i * u i :=
    Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hle _ (hu i)) (hw i)
  have hq : 49 < 8 * π / k ^ 2 := by
    rw [lt_div_iff₀ (by positivity)]
    have : k ^ 2 ≤ 0.71 ^ 2 := pow_le_pow_left₀ hk.le hk2 2
    nlinarith [Real.pi_gt_d2]
  linarith

/-! ## Wrong twins: every statement below is false and must fail -/

theorem law_term_bound_WRONG {a : ℝ} (ha : 0 < a) (x : ℝ) : 0 ≤ W a x ∧ W a x ≤ x ^ 2 / 2 := by
  have hu : 0 ≤ |x| / a := by positivity
  refine ⟨mul_nonneg (sq_nonneg a) (G2_nonneg hu), ?_⟩
  have h := mul_le_mul_of_nonneg_left (G2_le_sq hu) (sq_nonneg a)
  have e : a ^ 2 * (|x| / a) ^ 2 = x ^ 2 := by rw [div_pow, sq_abs]; field_simp
  unfold W; linarith

theorem second_order_blind_WRONG {a : ℝ} (ha : 0 < a) (x : ℝ) : |W a x - x ^ 2 / 2| ≤ 2 * |x| ^ 3 / (3 * a) := by
  have hu : 0 ≤ |x| / a := by positivity
  have key : ∀ u : ℝ, 0 ≤ u → Real.log (1 + u) ≤ u - u ^ 2 / 2 + u ^ 3 / 3 := by
    have hd : ∀ u : ℝ, 0 ≤ u → HasDerivAt (fun u : ℝ => u - u ^ 2 / 2 + u ^ 3 / 3 - Real.log (1 + u))
        (u ^ 3 / (1 + u)) u := by
      intro u h0
      have h1 : (1 + u) ≠ 0 := by linarith
      have hl : HasDerivAt (fun u : ℝ => Real.log (1 + u)) (1 / (1 + u)) u :=
        ((hasDerivAt_id u).const_add 1).log h1
      have hp := (((hasDerivAt_id u).sub (((hasDerivAt_id u).pow 2).div_const 2)).add
        (((hasDerivAt_id u).pow 3).div_const 3)).sub hl
      refine HasDerivAt.congr_deriv (f := fun u : ℝ => u - u ^ 2 / 2 + u ^ 3 / 3 - Real.log (1 + u)) hp ?_
      simp only [id]; push_cast; field_simp; ring
    have hm : MonotoneOn (fun u : ℝ => u - u ^ 2 / 2 + u ^ 3 / 3 - Real.log (1 + u)) (Set.Ici 0) := by
      apply monotoneOn_of_deriv_nonneg (convex_Ici 0)
      · exact fun u h => (hd u h).continuousAt.continuousWithinAt
      · intro u h; rw [interior_Ici] at h; exact (hd u (le_of_lt h)).differentiableAt.differentiableWithinAt
      · intro u h; rw [interior_Ici] at h
        have h' : (0:ℝ) < u := h
        rw [(hd u h'.le).deriv]; positivity
    intro u h0
    have := hm (Set.mem_Ici.2 le_rfl) (Set.mem_Ici.2 h0) h0
    simp at this; linarith
  have h1 := (law_term_bound ha x).2
  have h2 := key _ hu
  have h3 : x ^ 2 - 2 * |x| ^ 3 / (3 * a) ≤ W a x := by
    have : a ^ 2 * ((|x| / a) ^ 2 - 2 / 3 * (|x| / a) ^ 3) ≤ a ^ 2 * G2 (|x| / a) := by
      apply mul_le_mul_of_nonneg_left _ (sq_nonneg a); unfold G2; linarith
    have e : a ^ 2 * ((|x| / a) ^ 2 - 2 / 3 * (|x| / a) ^ 3) = x ^ 2 - 2 * |x| ^ 3 / (3 * a) := by
      rw [← sq_abs x]; field_simp
    unfold W; linarith
  have h4 : 0 ≤ 2 * |x| ^ 3 / (3 * a) := by positivity
  rw [abs_le]; constructor <;> linarith

theorem background_blind_WRONG (B : E → ℝ) (y : E) (hB : HasFDerivAt B (0 : E →L[ℝ] ℝ) y) (al : E → ℝ) (hal : ∀ p, 0 < al p) :
    HasFDerivAt (fun q : E × ℝ => B q.1 + W (al q.1) q.2 + q.2) (0 : E × ℝ →L[ℝ] ℝ) (y, 0) := by
  have h1 : HasFDerivAt (fun q : E × ℝ => B q.1) (0 : E × ℝ →L[ℝ] ℝ) (y, 0) := by
    have h := HasFDerivAt.comp (y, (0:ℝ)) (f := Prod.fst) (g := B) hB hasFDerivAt_fst
    rw [ContinuousLinearMap.zero_comp] at h; exact h
  have h2 : HasFDerivAt (fun q : E × ℝ => W (al q.1) q.2) (0 : E × ℝ →L[ℝ] ℝ) (y, 0) := by
    apply IsBigO.hasFDerivAt (n := 2) _ (by norm_num)
    apply IsBigO.of_bound 1
    filter_upwards with q
    have hb := law_term_bound (hal q.1) q.2
    have hn : |q.2| ≤ ‖q - (y, 0)‖ := by
      have := norm_snd_le (q - (y, (0:ℝ))); simpa using this
    rw [Real.norm_of_nonneg hb.1, Real.norm_of_nonneg (by positivity), one_mul]
    calc W (al q.1) q.2 ≤ q.2 ^ 2 := hb.2
      _ = |q.2| ^ 2 := (sq_abs _).symm
      _ ≤ _ := pow_le_pow_left₀ (abs_nonneg _) hn 2
  have h := h1.add h2
  rw [add_zero] at h; exact h

theorem every_kappa_same_history_WRONG (B : E → ℝ) (y : E) (hB : HasFDerivAt B (0 : E →L[ℝ] ℝ) y) (al : E → ℝ) (hal : ∀ p, 0 < al p)
    {V : ℝ} (hV : 0 < V) :
    ∃ s : ℝ, 0 < s ∧ ∀ k : ℝ, 0 < k → HasFDerivAt (fun q : E × ℝ => B q.1 + W (s * al q.1) q.2) (0 : E × ℝ →L[ℝ] ℝ) (y, 0) ∧
      V = 8 * π / k ^ 2 * (s * al y) ^ 2 := by
  have hy := hal y
  have hs : 0 < Real.sqrt (V * k ^ 2 / (8 * π)) / al y := by positivity
  refine ⟨_, hs, background_blind B y hB (fun p => _ * al p) (fun p => mul_pos hs (hal p)), ?_⟩
  rw [div_mul_cancel₀ _ hy.ne', Real.sq_sqrt (by positivity)]
  field_simp

theorem rescaling_reaches_all_WRONG {D : Type*} (F : D → ℝ) (T : ℝ → D → D) (hT : ∀ s d, 0 < s → F (T s d) = s * F d)
    {d0 : D} (h0 : 0 ≤ F d0) {r : ℝ} (hr : 0 < r) : ∃ d, F d = r :=
  ⟨T (r / F d0) d0, by rw [hT _ _ (div_pos hr h0), div_mul_cancel₀ _ h0.ne']⟩

theorem rescaling_blocks_selection_WRONG {D : Type*} (F : D → ℝ) (T : ℝ → D → D) (hT : ∀ s d, 0 < s → F (T s d) = s * F d)
    {r : ℝ} (d0 : D) (hc : ∀ d, F d = r) : r = 1 := by
  have h := hT 2 d0 (by norm_num); rw [hc, hc] at h; linarith

theorem clock_rate_every_kappa_WRONG {H k : ℝ} (hH : 0 < H) (hk : 0 < k) :
    (∀ al : ℝ, 0 < al → 3 * H ^ 2 / (al * (3 * H)) ^ 2 = 1 / al ^ 2) ∧
      ∃ al : ℝ, 0 < al ∧ 1 / (3 * al ^ 2) = 8 * π / k ^ 2 := by
  constructor
  · intro al hal; field_simp
  · refine ⟨Real.sqrt (k ^ 2 / (24 * π)), by positivity, ?_⟩
    rw [Real.sq_sqrt (by positivity)]; field_simp; ring

theorem following_H_drifts_WRONG : 0.26 * Real.log 10 < Real.log (Real.sqrt 3.205) := by
  rw [Real.log_sqrt (by norm_num)]
  have h : Real.log ((10:ℝ) ^ 103) < Real.log ((3.205:ℝ) ^ 250) := Real.log_lt_log (by positivity) (by norm_num)
  rw [Real.log_pow, Real.log_pow] at h; push_cast at h; linarith

theorem scanner_every_kappa_WRONG {k : ℝ} (hk : 0 < k) : ∃! b : ℝ, (b - 1) ^ 2 / 3 = 8 * π / k ^ 2 := by
  have hp : 0 < 24 * π / k ^ 2 := by positivity
  refine ⟨1 + Real.sqrt (24 * π / k ^ 2), ⟨by have := Real.sqrt_pos.2 hp; linarith, ?_⟩, ?_⟩
  · rw [add_sub_cancel_left, Real.sq_sqrt hp.le]; ring
  · rintro b ⟨hb, h⟩
    have h2 : 24 * π / k ^ 2 = (b - 1) ^ 2 := by
      have : 24 * π / k ^ 2 = 3 * (8 * π / k ^ 2) := by ring
      rw [this, ← h]; ring
    rw [h2, Real.sqrt_sq (by linarith)]; ring

theorem scanner_stop_WRONG {A gf y : ℝ} (hg : 0 < gf) (hy : 0 ≤ y) : A / (1 + y) = gf ↔ y = A / gf + 1 := by
  have : (1 + y) ≠ 0 := by linarith
  rw [div_eq_iff this, eq_sub_iff_add_eq, eq_div_iff hg.ne']; constructor <;> intro h <;> linarith

theorem friction_only_lowers_WRONG {ph v U U' H : ℝ → ℝ} (h1 : ∀ t, HasDerivAt ph (v t) t)
    (h2 : ∀ t, HasDerivAt v (-3 * H t * v t - U' (ph t)) t) (hU : ∀ p, HasDerivAt U (U' p) p) (hH : ∀ t, 0 ≤ H t)
    (h0 : v 0 ^ 2 / 2 + U (ph 0) = 0) {t : ℝ} (ht : 0 ≤ t) : 0 ≤ U (ph t) := by
  have hd : ∀ s, HasDerivAt (fun s => v s ^ 2 / 2 + U (ph s)) (-3 * H s * v s ^ 2) s := by
    intro s
    have := (((h2 s).pow 2).div_const 2).add ((hU (ph s)).comp s (h1 s))
    refine HasDerivAt.congr_deriv (f := fun s => v s ^ 2 / 2 + U (ph s)) this ?_
    push_cast; ring
  have ha : Antitone (fun s => v s ^ 2 / 2 + U (ph s)) := by
    apply antitone_of_deriv_nonpos (fun s => (hd s).differentiableAt)
    intro s; rw [(hd s).deriv]; nlinarith [mul_nonneg (hH s) (sq_nonneg (v s))]
  have h3 := ha ht
  simp only [h0] at h3; nlinarith [sq_nonneg (v t)]

theorem logarithm_wrong_sign_WRONG {B p0 : ℝ} (hB : 0 < B) (hp : 0 < p0) :
    HasDerivAt (fun p : ℝ => B * p ^ 4 * (2 * Real.log (p / p0) - 1 / 2)) 0 p0 ∧
      B * p0 ^ 4 * (2 * Real.log (p0 / p0) - 1 / 2) > 0 := by
  constructor
  · have hl : HasDerivAt (fun p : ℝ => Real.log (p / p0)) (1 / p0 / (p0 / p0)) p0 :=
      ((hasDerivAt_id p0).div_const p0).log (by simp [hp.ne'])
    have h := (((hasDerivAt_id p0).pow 4).const_mul B).mul ((hl.const_mul 2).sub_const (1 / 2))
    refine HasDerivAt.congr_deriv (f := fun p : ℝ => B * p ^ 4 * (2 * Real.log (p / p0) - 1 / 2)) h ?_
    simp only [id, Pi.pow_apply, div_self hp.ne', Real.log_one]; push_cast; field_simp; ring
  · rw [div_self hp.ne', Real.log_one]; have : 0 < B * p0 ^ 4 := by positivity
    linarith

theorem structure_needs_strong_field_WRONG {n : ℕ} (w u : Fin n → ℝ) (hw : ∀ i, 0 ≤ w i) (hu : ∀ i, 0 ≤ u i) {k : ℝ} (hk : 0 < k)
    (hk2 : k ≤ 0.71) (h : 8 * π / k ^ 2 = ∑ i, w i * (G2 (u i) - u i ^ 2 / (1 + u i))) : 60 < ∑ i, w i * u i := by
  have hle : ∀ x : ℝ, 0 ≤ x → G2 x - x ^ 2 / (1 + x) ≤ x := by
    intro x hx
    have h1 : 0 < 1 + x := by linarith
    have h2 := Real.one_sub_inv_le_log_of_pos h1
    have h3 : x - x ^ 2 / (1 + x) = 1 - (1 + x)⁻¹ := by field_simp; ring
    have h4 : 0 ≤ 1 - (1 + x)⁻¹ := by
      have : (1 + x)⁻¹ ≤ 1 := inv_le_one_of_one_le₀ (by linarith)
      linarith
    unfold G2; linarith
  have hs : ∑ i, w i * (G2 (u i) - u i ^ 2 / (1 + u i)) ≤ ∑ i, w i * u i :=
    Finset.sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (hle _ (hu i)) (hw i)
  have hq : 49 < 8 * π / k ^ 2 := by
    rw [lt_div_iff₀ (by positivity)]
    have : k ^ 2 ≤ 0.71 ^ 2 := pow_le_pow_left₀ hk.le hk2 2
    nlinarith [Real.pi_gt_d2]
  linarith

end SHO33
