import LCC10_Point
/-! The second order of the action at the place x0 itself, for ripples as short as you like. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC10
open LCC1 LCC2 LCC3
open LCC9 (dir stiff carry calm side phase spread grad lap Glued Fine cube)

/-- a flat shape -/
def id3 : Shape := fun i j => if i = j then 1 else 0
lemma id3_of : Matrix.of id3 = 1 := by ext i j; simp [id3, Matrix.one_apply]
lemma id3_det : (Matrix.of id3).det = 1 := by rw [id3_of]; simp
lemma id3_qi : qi id3 = id3 := by funext i j; simp only [qi, id3_of]; simp [id3, Matrix.one_apply]
lemma id3_up (E : Shape) : up id3 E = E := by funext i j; simp [up, id3]
lemma id3_sum (P : Fin 3 → ℝ) : ∑ i, ∑ j, id3 i j * P i * P j = ∑ i, P i ^ 2 := by simp [id3, sq]
lemma id3_Fl {s : Fin 3 → Shape} (ss : ∀ m i j, s m i j = s m j i) (k : Fin 3) : Fl id3 (Fin.cons 0 s) k = ∑ i, (s i k i - s k i i) := by
  have g : ∀ k i j, ga id3 (Fin.cons 0 s) k i j = 1 / 2 * (s i k j + s j k i - s k i j) := fun k i j => by simp [ga, id3]
  simp only [Fl, g]
  simp only [id3, Fin.sum_univ_three]
  have a := fun m => ss m 1 0; have b := fun m => ss m 2 0; have c := fun m => ss m 2 1
  fin_cases k <;> simp [a, b, c] <;> ring

lemma vec_sum (P : Space) : ∑ i, P i ^ 2 = ‖P‖ ^ 2 := by rw [EuclideanSpace.norm_sq_eq]; exact Finset.sum_congr rfl fun i _ => by rw [Real.norm_eq_abs, sq_abs]
lemma dot3 (x y : Space) : ⟪x, y⟫ = ∑ i : Fin 3, x i * y i := by simp [PiLp.inner_apply, mul_comm]

/-- the bending rate of a ripple, from its slopes -/
noncomputable def Er (bb st : Shape) : Shape := fun i j => (st i j - bb i j - bb j i) / 2

lemma nice {w : Law} {mu : ℝ} {b : Space} (h1 : (w.par mu).D0 < 1) (hb : b ≠ 0) (hne : ‖b‖ ≠ (w.par mu).edge) : Good w mu 1 id3 fun i => calm (w.par mu) b i := by
  have s : ∑ i, ∑ j, id3 i j * calm (w.par mu) b i * calm (w.par mu) b j = carry (w.par mu) ‖b‖ ^ 2 := by rw [id3_sum, vec_sum, LCC9.norm_calm _ hb]
  have C := LCC9.carry_pos (w.par mu) (LCC9.nb hb)
  exact ⟨one_pos, by rw [id3_det]; exact one_pos, by rw [s]; positivity, by rw [s, Real.sqrt_sq C.le]; exact W_two _ h1 (LCC9.nb hb) hne⟩

/-- the second order of all but the clock's slope, where the ripple's length is nothing -/
lemma sec1 {w : Law} {nu k mu : ℝ} {b : Space} (h1 : (w.par mu).D0 < 1) (hb : b ≠ 0) (hne : ‖b‖ ≠ (w.par mu).edge) (n y : Fin 3 → ℝ) (h' : Fin 3 → Shape) (Y : ℝ)
    (a : ℝ) (a' v : Fin 3 → ℝ) {bb s st : Shape} (hst : ∀ i j, st i j = st j i) (s' : Fin 3 → Shape) (u : ℝ) (u' p : Space) :
    sec (Phi1 w nu k mu) (0, (1, n, id3, h', Y, y, fun i => calm (w.par mu) b i), (a, a', v, bb, s, st, s', u, fun i => u' i, fun i => p i))
      = (∑ i, ∑ j, Er bb st i j ^ 2 - (1 + w.lam) * (∑ i, Er bb st i i) ^ 2) / (16 * Real.pi * w.c.G) + ⟪p, u'⟫ - a * ⟪p, b⟫ - toll (w.par mu) b p := by
  set c := w.par mu with hc
  have C := LCC9.carry_pos c (LCC9.nb hb)
  set P0 := calm c b with hP0
  set Q := ∑ i, ∑ j, Er bb st i j ^ 2 - (1 + w.lam) * (∑ i, Er bb st i i) ^ 2 with hQ
  let U : ℝ → ℝ := fun r => carry c ‖b‖ ^ 2 + r * (2 * ⟪P0, p⟫ + r * ‖p‖ ^ 2)
  let g : ℝ → ℝ := fun r => ‖b‖ / (2 * carry c ‖b‖) * ‖p‖ ^ 2 + LCC9.bendy c b (U r) * (2 * ⟪P0, p⟫ + r * ‖p‖ ^ 2) ^ 2
  have U0 : U 0 = carry c ‖b‖ ^ 2 := by simp [U]
  have gc : ContinuousAt g 0 := by
    have a1 : ContinuousAt U 0 := by fun_prop
    have a2 : ContinuousAt (fun r => LCC9.bendy c b (U r)) 0 := ContinuousAt.comp (g := LCC9.bendy c b) (f := U) (by rw [U0]; exact LCC9.bendy_cont c h1 hb hne) a1
    have a3 : ContinuousAt (fun r : ℝ => (2 * ⟪P0, p⟫ + r * ‖p‖ ^ 2) ^ 2) 0 := by fun_prop
    exact continuousAt_const.add (a2.mul a3)
  have pd : ⟪P0, p⟫ = carry c ‖b‖ * ⟪p, dir b⟫ := by rw [hP0, LCC9.calm_dir c hb, real_inner_smul_left, real_inner_comm]
  have pb : ⟪p, b⟫ = ‖b‖ * ⟪p, dir b⟫ := by rw [real_inner_comm, LCC9.inner_b hb]
  have g0 : g 0 = toll c b p := by
    simp only [g, U0, LCC9.bendy, ite_true, toll, pd, zero_mul, add_zero]; field_simp; ring
  have Wr : ∀ r, c.W √(∑ i, ∑ j, id3 i j * (P0 i + r * p i) * (P0 j + r * p j)) = c.W (carry c ‖b‖) + r * ⟪p, b⟫ + r ^ 2 * g r := fun r => by
    have e : ∑ i, ∑ j, id3 i j * (P0 i + r * p i) * (P0 j + r * p j) = U r := by
      rw [id3_sum]
      have e1 : ∑ i, (P0 i + r * p i) ^ 2 = ∑ i, P0 i ^ 2 + r * (2 * ∑ i, P0 i * p i + r * ∑ i, p i ^ 2) := by simp only [Fin.sum_univ_three]; ring
      rw [e1, vec_sum, vec_sum, ← dot3, LCC9.norm_calm c hb]
    rw [e]
    have k := LCC9.bendy_eq c b (U r)
    rw [(LCC9.V_at c hb).1, (LCC9.V_at c hb).2] at k
    change c.W √(U r) = _ at k
    rw [k, pb]; simp only [g, U, pd]; field_simp; ring
  have Es : ∀ i j, Er bb st i j = Er bb st j i := fun i j => by unfold Er; rw [hst i j]; ring
  refine (sec_eq (Phi1_cd (nice h1 hb hne) _) (f := fun r => 1 / (1 + r * a) * Q / (16 * Real.pi * w.c.G) + ⟪p, u'⟫ - (a * ⟪p, b⟫ + g r + r * a * g r))
    (d := (a * L3 id3 (Fin.cons 0 h') - 2 * w.Lam * a) / (16 * Real.pi * w.c.G) + ⟪P0, u'⟫ + ∑ i, p i * y i - a * c.W (carry c ‖b‖) - ⟪p, b⟫) ?_ ?_ (Eventually.of_forall fun r => ?_)).1
  · have a1 : ContinuousAt (fun r : ℝ => 1 / (1 + r * a)) 0 := by
      refine continuousAt_const.div (by fun_prop) (by simp)
    have a2 : ContinuousAt (fun r : ℝ => r * a) 0 := by fun_prop
    exact (((a1.mul continuousAt_const).div_const _).add continuousAt_const).sub ((continuousAt_const.add gc).add (a2.mul gc))
  · rw [g0]; simp [hQ]; ring
  · have E1 : (fun i j : Fin 3 => r / 2 * (st i j - ∑ m, (0 : ℝ) * v m * (h' m i j + r * 0 * s' m i j) - ∑ m, (id3 m j + r * 0 ^ 2 * s m j) * bb i m - ∑ m, (id3 i m + r * 0 ^ 2 * s i m) * bb j m)) = fun i j => r * Er bb st i j := by
      funext i j; simp [id3, Er]; ring
    have h0 : (fun i j : Fin 3 => id3 i j + r * 0 ^ 2 * s i j) = id3 := by funext i j; simp
    have s0 : (fun m i j => h' m i j + r * 0 * s' m i j) = h' := by funext m i j; simp
    have q1 : ∑ i, ∑ j, up id3 (fun i j => r * Er bb st i j) i j * up id3 (fun i j => r * Er bb st i j) j i - (1 + w.lam) * (∑ i, up id3 (fun i j => r * Er bb st i j) i i) ^ 2 = r ^ 2 * Q := by
      rw [id3_up, hQ]; have e1 := Es 1 0; have e2 := Es 2 0; have e3 := Es 2 1
      simp only [Fin.sum_univ_three, e1, e2, e3]; ring
    have p1 : ∑ i, (P0 i + r * p i) * (y i + r * u' i) = ∑ i, P0 i * y i + r * (⟪P0, u'⟫ + ∑ i, p i * y i) + r ^ 2 * ⟪p, u'⟫ := by
      simp only [dot3, Fin.sum_univ_three]; ring
    have W0 := Wr 0; simp only [zero_mul, add_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow] at W0
    unfold Phi1
    rw [xi_zero]
    simp only [xi, body, E1, h0, s0, id3_qi, id3_det, Real.sqrt_one, q1, p1, ← hc, Wr r, W0]
    have z : ∀ i j, up id3 (0 : Shape) i j = 0 := fun i j => by rw [id3_up]; rfl
    simp only [z]
    generalize L3 id3 (Fin.cons 0 h') = l3
    generalize ∑ i, n i * Fl id3 (Fin.cons 0 h') i = fl
    simp
    ring

/-- what the ripple's own slope of the clock brings to second order -/
lemma sec2 (n y P : Fin 3 → ℝ) (N : ℝ) {h' s' : Fin 3 → Shape} (Y : ℝ) (a : ℝ) (a' v : Fin 3 → ℝ) (bb s st : Shape) (hs : ∀ m i j, s' m i j = s' m j i) (u : ℝ) (u' p : Fin 3 → ℝ) :
    lin Phi2 (0, (N, n, id3, h', Y, y, P), (a, a', v, bb, s, st, s', u, u', p)) = ∑ k, a' k * ∑ i, (s' i k i - s' k i i) := by
  refine (sec_eq (Phi2_cd (by simp only; rw [id3_det]; exact one_pos) _) (f := fun _ => 0) (c := 0) continuousAt_const rfl (Eventually.of_forall fun r => ?_)).2
  have h0 : ∀ r : ℝ, (fun i j : Fin 3 => id3 i j + r * 0 * s i j) = id3 := fun r => by funext i j; simp
  have ad : ∀ k, Fl id3 (Fin.cons 0 fun m i j => h' m i j + r * s' m i j) k = Fl id3 (Fin.cons 0 fun m i j => h' m i j + 0 * s' m i j) k + r * ∑ i, (s' i k i - s' k i i) := fun k => by
    rw [← id3_Fl hs]
    simp only [Fl, ga, Fin.cons_succ, Fin.sum_univ_three]; ring
  simp only [Phi2, h0, FF, id3_det, id3_qi, Real.sqrt_one, one_mul, ad]
  simp only [Fin.sum_univ_three]; ring
end LCC10
