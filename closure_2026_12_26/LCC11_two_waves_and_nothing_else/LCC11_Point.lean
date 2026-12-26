import LCC11_Glass
/-! The action at one event, without matter, as a function of the ripple's height r, of its length and pace, of the state's values and slopes there and of the ripple's; and its second order in r where the length is nothing. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC11
open LCC1 LCC3
open LCC2 hiding one
open LCC4 (HasD D_near)
open LCC9 (spread dir stiff carry calm door grad lap Fine)
open LCC10

/-- the state at an event: LCC10's list, the shape's change in time, the helper's spreading, nu, and N kap times mu -/
abbrev HW := HV × Shape × ℝ × ℝ × ℝ
/-- a ripple at an event: LCC10's list and the helper's spreading -/
abbrev JW := JV × ℝ
abbrev PW := (ℝ × ℝ) × HW × JW

/-- all but matter, a sum of slopes, and the clock's slope that the ripple brings -/
noncomputable def most (w : Law) (mu : ℝ) : XX × ℝ × ℝ × ℝ → ℝ := fun (x, σ, n, q) =>
  body { w with lam := 0 } 0 0 mu x + help x.1 x.2.2.1 x.2.2.2.1 σ / (16 * Real.pi * w.c.G) + √(Matrix.of x.2.2.1).det * (x.2.2.2.2.2.1 * n + q)
/-- the fields that `most` reads, the ripple of height r on the state -/
noncomputable def xj : PW × ℝ → XX × ℝ × ℝ × ℝ := fun (((o, f), ((N, n, h, h', Y, y, P), ht, σ, nu, q), ((a, _, b, bb, s, st, s', u, u', p), σ')), r) =>
  ((N + r * (f * a), n, fun i j => h i j + r * (o ^ 2 * f) * s i j,
    fun i j => (ht i j + r * st i j - ∑ m, r * (o * f) * b m * (h' m i j + r * o * s' m i j) - ∑ m, (h m j + r * (o ^ 2 * f) * s m j) * (r * bb i m) - ∑ m, (h i m + r * (o ^ 2 * f) * s i m) * (r * bb j m)) / 2,
    fun m i j => h' m i j + r * o * s' m i j, Y + r * (o * f) * u, fun i => y i + r * u' i, fun i => P i + r * p i), σ + r * σ', nu, q)
lemma xj_cd : ContDiff ℝ ∞ xj := by
  unfold xj
  refine ContDiff.prodMk (ContDiff.prodMk ?_ (ContDiff.prodMk ?_ (ContDiff.prodMk ?_ (ContDiff.prodMk ?_ (ContDiff.prodMk ?_ (ContDiff.prodMk ?_ (ContDiff.prodMk ?_ ?_))))))) (ContDiff.prodMk ?_ (ContDiff.prodMk ?_ ?_)) <;> fun_prop
noncomputable def Psi (w : Law) (mu : ℝ) (q : PW × ℝ) : ℝ := most w mu (xj q)

/-- where the action can be taken to second order -/
structure Well (w : Law) (mu : ℝ) (N : ℝ) (h : Shape) (P : Fin 3 → ℝ) : Prop where
  n0 : 0 < N
  d0 : 0 < (Matrix.of h).det
  w2 : ContDiffAt ℝ 2 (fun x : Shape × (Fin 3 → ℝ) => (w.par mu).W √(∑ i, ∑ j, x.1 i j * x.2 i * x.2 j)) (h, P)

lemma most_cd {w : Law} {mu : ℝ} {x : XX × ℝ × ℝ × ℝ} (g : Well w mu x.1.1 x.1.2.2.1 x.1.2.2.2.2.2.2.2) : ContDiffAt ℝ 2 (most w mu) x := by
  have h1 : ∀ i j, ContDiffAt ℝ 2 (fun z : XX × ℝ × ℝ × ℝ => z.1.2.2.1 i j) x := fun i j => by fun_prop
  have h2 : ∀ i j, ContDiffAt ℝ 2 (fun z : XX × ℝ × ℝ × ℝ => z.1.2.2.2.1 i j) x := fun i j => by fun_prop
  have h3 : ∀ m i j, ContDiffAt ℝ 2 (fun z : XX × ℝ × ℝ × ℝ => z.1.2.2.2.2.1 m i j) x := fun m i j => by fun_prop
  have q := cd_qi h1 g.d0
  have r := cd_root h1 g.d0
  have u := cd_up q h2
  have l := cd_L3 q h3
  have f := cd_Fl q h3
  have n : ContDiffAt ℝ 2 (fun z : XX × ℝ × ℝ × ℝ => z.1.1) x := by fun_prop
  have W : ContDiffAt ℝ 2 (fun z : XX × ℝ × ℝ × ℝ => (w.par mu).W √(∑ i, ∑ j, z.1.2.2.1 i j * z.1.2.2.2.2.2.2.2 i * z.1.2.2.2.2.2.2.2 j)) x :=
    ContDiffAt.comp (g := fun x : Shape × (Fin 3 → ℝ) => (w.par mu).W √(∑ i, ∑ j, x.1 i j * x.2 i * x.2 j)) (f := fun z : XX × ℝ × ℝ × ℝ => (z.1.2.2.1, z.1.2.2.2.2.2.2.2)) x g.w2 (by fun_prop)
  have rn := r.div n g.n0.ne'
  have r0 := Real.sqrt_pos.2 g.d0
  have a1 : ContDiffAt ℝ 2 (fun z : XX × ℝ × ℝ × ℝ => ∑ i, ∑ j, up (qi z.1.2.2.1) z.1.2.2.2.1 i j * up (qi z.1.2.2.1) z.1.2.2.2.1 j i - (1 + (0 : ℝ)) * (∑ i, up (qi z.1.2.2.1) z.1.2.2.2.1 i i) ^ 2) x := by fun_prop
  have a2 : ContDiffAt ℝ 2 (fun z : XX × ℝ × ℝ × ℝ => z.1.1 * L3 (qi z.1.2.2.1) (Fin.cons 0 z.1.2.2.2.2.1) - ∑ i, z.1.2.1 i * Fl (qi z.1.2.2.1) (Fin.cons 0 z.1.2.2.2.2.1) i) x := by fun_prop
  have a3 : ContDiffAt ℝ 2 (fun z : XX × ℝ × ℝ × ℝ => ∑ i, z.1.2.2.2.2.2.2.2 i * z.1.2.2.2.2.2.2.1 i) x := by fun_prop
  have a4 : ContDiffAt ℝ 2 (fun z : XX × ℝ × ℝ × ℝ => z.1.2.2.2.2.2.1) x := by fun_prop
  have t : ContDiffAt ℝ 2 (fun z : XX × ℝ × ℝ × ℝ => ∑ i, up (qi z.1.2.2.1) z.1.2.2.2.1 i i) x := by fun_prop
  have s1 : ContDiffAt ℝ 2 (fun z : XX × ℝ × ℝ × ℝ => z.2.1) x := by fun_prop
  have s2 : ContDiffAt ℝ 2 (fun z : XX × ℝ × ℝ × ℝ => z.2.2.1) x := by fun_prop
  have s3 : ContDiffAt ℝ 2 (fun z : XX × ℝ × ℝ × ℝ => z.2.2.2) x := by fun_prop
  have b := (((rn.mul a1).add (r.mul a2)).sub ((contDiffAt_const (c := 2 * w.Lam)).mul (n.mul r))).div_const (16 * Real.pi * w.c.G)
  have b' := r.mul (((a3.sub (n.mul W)).add (a4.mul (contDiffAt_const (c := (0 : ℝ))))).add (contDiffAt_const (c := (0 : ℝ) * mu)))
  have hl := ((((contDiffAt_const (c := (4 : ℝ))).mul t).mul s1).div n g.n0.ne').sub (((contDiffAt_const (c := (6 : ℝ))).mul (s1.pow 2)).div (r.mul n) (mul_pos r0 g.n0).ne')
  exact ((b.add b').add (hl.div_const _)).add (r.mul ((a4.mul s2).add s3))

lemma xj_zero (c : ℝ × ℝ) (H : HV) (ht : Shape) (σ nu q : ℝ) (J : JW) : xj ((c, (H, ht, σ, nu, q), J), 0) = ((H.1, H.2.1, H.2.2.1, fun i j => ht i j / 2, H.2.2.2.1, H.2.2.2.2.1, H.2.2.2.2.2.1, H.2.2.2.2.2.2), σ, nu, q) := by
  obtain ⟨⟨a, a', b, bb, s, st, s', u, u', p⟩, σ'⟩ := J
  obtain ⟨N, n, h, h', Y, y, P⟩ := H
  simp [xj]
lemma Psi_cd {w : Law} {mu : ℝ} {c : ℝ × ℝ} {H : HW} (g : Well w mu H.1.1 H.1.2.2.1 H.1.2.2.2.2.2.2) (J : JW) : ContDiffAt ℝ 2 (Psi w mu) ((c, H, J), 0) := by
  obtain ⟨H, ht, σ, nu, q⟩ := H
  refine ContDiffAt.comp _ (g := most w mu) ?_ (xj_cd.of_le (by simp)).contDiffAt
  rw [xj_zero]; exact most_cd g
/-- with no height nothing of the ripple is read -/
lemma Psi_zero (w : Law) (mu : ℝ) (c : ℝ × ℝ) (H : HW) (J J' : JW) : Psi w mu ((c, H, J), 0) = Psi w mu ((c, H, J'), 0) := by
  obtain ⟨H, ht, σ, nu, q⟩ := H
  unfold Psi; rw [xj_zero, xj_zero]

/-! ### the push's cost along a line -/
section push
variable {w : Law} {mu : ℝ} {b P0 : Space}
/-- the push at z: off the edge, or none with the flux below the threshold -/
def Off (c : Par) (b P0 : Space) : Prop := (b ≠ 0 ∧ ‖b‖ ≠ c.edge ∧ P0 = calm c b) ∨ (b = 0 ∧ ‖P0‖ < door c)
lemma quad_id (P : Space) : ∑ i, ∑ j, id3 i j * P i * P j = ‖P‖ ^ 2 := by rw [id3_sum, vec_sum]
lemma well (h1 : (w.par mu).D0 < 1) (o : Off (w.par mu) b P0) : Well w mu 1 id3 fun i => P0 i := by
  refine ⟨one_pos, by rw [id3_det]; exact one_pos, ?_⟩
  have pp : ContDiff ℝ 2 fun x : Shape × (Fin 3 → ℝ) => ∑ i, ∑ j, x.1 i j * x.2 i * x.2 j := by fun_prop
  rcases o with ⟨hb, hne, rfl⟩ | ⟨-, hd⟩
  · have C := LCC9.carry_pos (w.par mu) (LCC9.nb hb)
    have s : ∑ i, ∑ j, id3 i j * calm (w.par mu) b i * calm (w.par mu) b j = carry (w.par mu) ‖b‖ ^ 2 := by rw [quad_id, LCC9.norm_calm _ hb]
    refine ContDiffAt.comp (g := (w.par mu).W) (f := fun x : Shape × (Fin 3 → ℝ) => √(∑ i, ∑ j, x.1 i j * x.2 i * x.2 j)) _ ?_ (pp.contDiffAt.sqrt ?_)
    · simp only [s, Real.sqrt_sq C.le]; exact W_two _ h1 (LCC9.nb hb) hne
    · simp only [s]; positivity
  · refine (contDiffAt_const (c := (0 : ℝ))).congr_of_eventuallyEq ?_
    have c : ContinuousAt (fun x : Shape × (Fin 3 → ℝ) => √(∑ i, ∑ j, x.1 i j * x.2 i * x.2 j)) (id3, fun i => P0 i) := pp.continuous.sqrt.continuousAt
    have l : ∀ᶠ x in 𝓝 ((id3, fun i => P0 i) : Shape × (Fin 3 → ℝ)), √(∑ i, ∑ j, x.1 i j * x.2 i * x.2 j) < door (w.par mu) := c.eventually_lt continuousAt_const (by simp only [quad_id, Real.sqrt_sq (norm_nonneg P0)]; exact hd)
    exact l.mono fun x hx => LCC9.W_flat _ hx.le
lemma toll_none (c : Par) (p : Space) : toll c 0 p = 0 := by simp [toll, dir]
lemma line (h1 : (w.par mu).D0 < 1) (o : Off (w.par mu) b P0) (p : Space) : ∃ g : ℝ → ℝ, ContinuousAt g 0 ∧ g 0 = toll (w.par mu) b p ∧
    ∀ᶠ r in 𝓝 (0 : ℝ), (w.par mu).W √(∑ i, ∑ j, id3 i j * (P0 i + r * p i) * (P0 j + r * p j)) = (w.par mu).W √(∑ i, ∑ j, id3 i j * P0 i * P0 j) + r * ⟪p, b⟫ + r ^ 2 * g r := by
  set c := w.par mu with hc
  have e : ∀ r : ℝ, ∑ i, ∑ j, id3 i j * (P0 i + r * p i) * (P0 j + r * p j) = ‖P0 + r • p‖ ^ 2 := fun r => by rw [← quad_id]; simp
  rcases o with ⟨hb, hne, rfl⟩ | ⟨rfl, hd⟩
  · have C := LCC9.carry_pos c (LCC9.nb hb)
    set P0 := calm c b with hP0
    let U : ℝ → ℝ := fun r => carry c ‖b‖ ^ 2 + r * (2 * ⟪P0, p⟫ + r * ‖p‖ ^ 2)
    have U0 : U 0 = carry c ‖b‖ ^ 2 := by simp [U]
    have pd : ⟪P0, p⟫ = carry c ‖b‖ * ⟪p, dir b⟫ := by rw [hP0, LCC9.calm_dir c hb, real_inner_smul_left, real_inner_comm]
    have pb : ⟪p, b⟫ = ‖b‖ * ⟪p, dir b⟫ := by rw [real_inner_comm, LCC9.inner_b hb]
    refine ⟨fun r => ‖b‖ / (2 * carry c ‖b‖) * ‖p‖ ^ 2 + LCC9.bendy c b (U r) * (2 * ⟪P0, p⟫ + r * ‖p‖ ^ 2) ^ 2, ?_, ?_, Eventually.of_forall fun r => ?_⟩
    · have a1 : ContinuousAt U 0 := by fun_prop
      have a2 : ContinuousAt (fun r => LCC9.bendy c b (U r)) 0 := ContinuousAt.comp (g := LCC9.bendy c b) (f := U) (by rw [U0]; exact LCC9.bendy_cont c h1 hb hne) a1
      have a3 : ContinuousAt (fun r : ℝ => (2 * ⟪P0, p⟫ + r * ‖p‖ ^ 2) ^ 2) 0 := by fun_prop
      exact continuousAt_const.add (a2.mul a3)
    · simp only [U0, LCC9.bendy, ite_true, toll, pd, zero_mul, add_zero]; field_simp; ring
    · have e' : ‖P0 + r • p‖ ^ 2 = U r := by
        rw [norm_add_sq_real, real_inner_smul_right, norm_smul, mul_pow, Real.norm_eq_abs, sq_abs, hP0, LCC9.norm_calm c hb]; simp only [U]; ring
      have k := LCC9.bendy_eq c b (U r)
      rw [(LCC9.V_at c hb).1, (LCC9.V_at c hb).2] at k
      change c.W √(U r) = _ at k
      rw [e, e', k, quad_id, hP0, LCC9.norm_calm c hb, Real.sqrt_sq C.le, pb, ← hP0]; simp only [U, pd]; field_simp; ring
  · refine ⟨fun _ => 0, continuousAt_const, (toll_none c p).symm, ?_⟩
    have cc : ContinuousAt (fun r : ℝ => ‖P0 + r • p‖) 0 := by fun_prop
    have l : ∀ᶠ r in 𝓝 (0 : ℝ), ‖P0 + r • p‖ < door c := cc.eventually_lt continuousAt_const (by simpa using hd)
    filter_upwards [l] with r hr
    rw [e, quad_id, Real.sqrt_sq (norm_nonneg _), Real.sqrt_sq (norm_nonneg _), LCC9.W_flat c hr.le, LCC9.W_flat c hd.le]; simp
end push

/-! ### the slice's curvature, by first slopes -/
lemma ga_line (q : Shape) (s s' : Fin 3 → Shape) (t : ℝ) (k i j : Fin 3) : ga q (Fin.cons 0 fun m i j => s m i j + t * s' m i j) k i j = ga q (Fin.cons 0 s) k i j + t * ga q (Fin.cons 0 s') k i j := by
  simp only [ga, Fin.cons_succ, Fin.sum_univ_three]; ring
lemma L3_line (q : Shape) (s s' : Fin 3 → Shape) : ∃ c, ∀ t : ℝ, L3 q (Fin.cons 0 fun m i j => s m i j + t * s' m i j) = L3 q (Fin.cons 0 s) + t * c + t ^ 2 * L3 q (Fin.cons 0 s') := by
  refine ⟨∑ i, ∑ j, ∑ k, ∑ l, q i j * (ga q (Fin.cons 0 s) k i l * ga q (Fin.cons 0 s') l j k + ga q (Fin.cons 0 s') k i l * ga q (Fin.cons 0 s) l j k - ga q (Fin.cons 0 s) k i j * ga q (Fin.cons 0 s') l k l - ga q (Fin.cons 0 s') k i j * ga q (Fin.cons 0 s) l k l), fun t => ?_⟩
  simp only [L3, ga_line, Finset.mul_sum, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => Finset.sum_congr rfl fun l _ => ?_
  ring
lemma Fl_line (q : Shape) (s s' : Fin 3 → Shape) (t : ℝ) (k : Fin 3) : Fl q (Fin.cons 0 fun m i j => s m i j + t * s' m i j) k = Fl q (Fin.cons 0 s) k + t * Fl q (Fin.cons 0 s') k := by
  simp only [Fl, ga_line, Fin.sum_univ_three]; ring
/-- `warp`, from the slopes -/
noncomputable def warpS (s : Fin 3 → Shape) : ℝ :=
  (∑ n : Fin 3, ∑ i : Fin 3, ∑ j : Fin 3, (-(s n i j ^ 2) / 4 + s n i j * s i n j / 2)) + ∑ n : Fin 3, ((∑ i, s n i i) ^ 2 / 4 - (∑ i, s n i i) * (∑ i : Fin 3, s i i n) / 2)
lemma L3_id {s : Fin 3 → Shape} (ss : ∀ m i j, s m i j = s m j i) : L3 id3 (Fin.cons 0 s) = warpS s := by
  have g : ∀ k i j, ga id3 (Fin.cons 0 s) k i j = 1 / 2 * (s i k j + s j k i - s k i j) := fun k i j => by simp [ga, id3]
  have a := fun m => ss m 1 0; have b := fun m => ss m 2 0; have c := fun m => ss m 2 1
  simp only [L3, g, warpS, id3, Fin.sum_univ_three]
  simp [a, b, c]; ring

/-! ### the second order -/
lemma bar_line (A B : Shape) (t : ℝ) : bar (fun i j => A i j + t * B i j) (fun i j => A i j + t * B i j) = bar A A + 2 * t * bar A B + t ^ 2 * bar B B := by
  simp only [bar, Fin.sum_univ_three]; ring
lemma bar_less (A B : Shape) (t : ℝ) : bar (fun i j => B i j - t * A i j) (fun i j => B i j - t * A i j) = bar B B - 2 * t * bar A B + t ^ 2 * bar A A := by
  simp only [bar, Fin.sum_univ_three]; ring
/-- gravity's bending part and the helper's two terms together -/
lemma bar_help {E : Shape} (es : ∀ i j, E i j = E j i) (σ : ℝ) :
    ∑ i, ∑ j, E i j * E j i - (∑ i, E i i) ^ 2 + (4 * (∑ i, E i i) * σ - 6 * σ ^ 2) = bar (fun i j => E i j - LCC10.one i j σ) (fun i j => E i j - LCC10.one i j σ) := by
  have a := es 1 0; have b := es 2 0; have c := es 2 1
  simp only [bar, LCC10.one, Fin.sum_univ_three]; simp [a, b, c]; ring

/-- the second order of all but matter and the clock's slope, where the ripple's length is nothing -/
lemma sec_Psi {w : Law} {mu o f : ℝ} {b P0 : Space} (h1 : (w.par mu).D0 < 1) (of0 : o * f = 0) (P : Off (w.par mu) b P0) (n y : Fin 3 → ℝ) (h' : Fin 3 → Shape) (Y : ℝ) {ht : Shape} (hs : ∀ i j, ht i j = ht j i) (σ nu q : ℝ)
    (a : ℝ) (a' v : Fin 3 → ℝ) {bb s st : Shape} (hst : ∀ i j, st i j = st j i) {s' : Fin 3 → Shape} (ss : ∀ m i j, s' m i j = s' m j i) (u : ℝ) (u' p : Space) (σ' : ℝ) :
    sec (Psi w mu) ((o, f), ((1, n, id3, h', Y, y, fun i => P0 i), ht, σ, nu, q), ((a, a', v, bb, s, st, s', u, fun i => u' i, fun i => p i), σ'))
      = (bar (fun i j => (st i j - bb i j - bb j i) / 2 - LCC10.one i j σ' - f * a * (ht i j / 2 - LCC10.one i j σ)) (fun i j => (st i j - bb i j - bb j i) / 2 - LCC10.one i j σ' - f * a * (ht i j / 2 - LCC10.one i j σ)) + o ^ 2 * warpS s') / (16 * Real.pi * w.c.G)
        + ⟪p, u'⟫ - f * a * ⟪p, b⟫ - toll (w.par mu) b p := by
  obtain ⟨g, gc, g0, gW⟩ := line h1 P p
  obtain ⟨c1, hL⟩ := L3_line id3 h' s'
  have of2 : o ^ 2 * f = 0 := by rw [sq, mul_assoc, of0, mul_zero]
  set α := f * a with hα
  have oa : o * α = 0 := by rw [hα, ← mul_assoc, of0, zero_mul]
  set A0 : Shape := fun i j => ht i j / 2 - LCC10.one i j σ with hA0
  set A1 : Shape := fun i j => (st i j - bb i j - bb j i) / 2 - LCC10.one i j σ' with hA1
  have T : (fun i j => (st i j - bb i j - bb j i) / 2 - LCC10.one i j σ' - α * (ht i j / 2 - LCC10.one i j σ)) = fun i j => A1 i j - α * A0 i j := rfl
  rw [T, bar_less]
  set W0 := (w.par mu).W √(∑ i, ∑ j, id3 i j * P0 i * P0 j) with hW0
  set X := bar A1 A1 - 2 * α * bar A0 A1 + α ^ 2 * bar A0 A0 with hX
  set l0 := L3 id3 (Fin.cons 0 h') with hl0
  set F0 := ∑ i, n i * Fl id3 (Fin.cons 0 h') i with hF0
  set F1 := ∑ i, n i * Fl id3 (Fin.cons 0 s') i with hF1
  have pg : 16 * Real.pi * w.c.G ≠ 0 := by have := w.c.hG; have := Real.pi_pos; positivity
  have key : ∀ r : ℝ, Psi w mu (((o, f), ((1, n, id3, h', Y, y, fun i => P0 i), ht, σ, nu, q), ((a, a', v, bb, s, st, s', u, fun i => u' i, fun i => p i), σ')), r)
      = (1 / (1 + r * α) * (bar A0 A0 + 2 * r * bar A0 A1 + r ^ 2 * bar A1 A1) + ((1 + r * α) * (l0 + (r * o) * c1 + (r * o) ^ 2 * warpS s') - (F0 + r * o * F1)) - 2 * w.Lam * (1 + r * α)) / (16 * Real.pi * w.c.G)
        + (∑ i, P0 i * y i + r * (⟪P0, u'⟫ + ∑ i, p i * y i) + r ^ 2 * ⟪p, u'⟫ - (1 + r * α) * (w.par mu).W √(∑ i, ∑ j, id3 i j * (P0 i + r * p i) * (P0 j + r * p j))) + (Y * nu + q) := fun r => by
    have h0 : (fun i j : Fin 3 => id3 i j + r * (o ^ 2 * f) * s i j) = id3 := by funext i j; rw [of2]; simp
    have e0 : (fun i j : Fin 3 => (ht i j + r * st i j - ∑ m, r * (o * f) * v m * (h' m i j + r * o * s' m i j) - ∑ m, (id3 m j + r * (o ^ 2 * f) * s m j) * (r * bb i m) - ∑ m, (id3 i m + r * (o ^ 2 * f) * s i m) * (r * bb j m)) / 2)
        = fun i j => ht i j / 2 + r * ((st i j - bb i j - bb j i) / 2) := by
      funext i j; rw [of2, of0]; simp [id3]; ring
    set E : Shape := fun i j => ht i j / 2 + r * ((st i j - bb i j - bb j i) / 2) with hE
    have es : ∀ i j, E i j = E j i := fun i j => by simp only [hE]; rw [hs i j, hst i j]; ring
    have bE := bar_help es (σ + r * σ')
    have bA : (fun i j => E i j - LCC10.one i j (σ + r * σ')) = fun i j => A0 i j + r * A1 i j := by
      funext i j; simp only [hE, hA0, hA1, LCC10.one]; split_ifs <;> ring
    rw [bA, bar_line] at bE
    have p1 : ∑ i, (P0 i + r * p i) * (y i + r * u' i) = ∑ i, P0 i * y i + r * (⟪P0, u'⟫ + ∑ i, p i * y i) + r ^ 2 * ⟪p, u'⟫ := by
      simp only [dot3, Fin.sum_univ_three]; ring
    have f1 : ∑ i, n i * Fl id3 (Fin.cons 0 fun m i j => h' m i j + r * o * s' m i j) i = F0 + r * o * F1 := by
      simp only [Fl_line, hF0, hF1, Fin.sum_univ_three]; ring
    have ex : xj (((o, f), ((1, n, id3, h', Y, y, fun i => P0 i), ht, σ, nu, q), ((a, a', v, bb, s, st, s', u, fun i => u' i, fun i => p i), σ')), r)
        = ((1 + r * α, n, id3, E, fun m i j => h' m i j + r * o * s' m i j, Y, fun i => y i + r * u' i, fun i => P0 i + r * p i), σ + r * σ', nu, q) :=
      Prod.ext (Prod.ext rfl (Prod.ext rfl (Prod.ext h0 (Prod.ext e0 (Prod.ext rfl (Prod.ext (show Y + r * (o * f) * u = Y by rw [of0]; ring) rfl)))))) rfl
    rw [← bE]
    unfold Psi
    rw [ex]
    simp only [most, body, help, id3_qi, id3_det, Real.sqrt_one, id3_up, p1, f1, hL, L3_id ss]
    rw [show ({ w with lam := 0 } : Law).par mu = w.par mu from rfl]
    generalize ∑ i, ∑ j, E i j * E j i = EE
    generalize ∑ i, E i i = tE
    generalize (w.par mu).W _ = WW
    ring
  have z0 := key 0
  simp only [zero_mul, mul_zero, add_zero, ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, div_one, one_mul] at z0
  rw [← hW0] at z0
  refine (sec_eq (Psi_cd (well h1 P) _) (f := fun r => (X / (1 + r * α) + o ^ 2 * warpS s') / (16 * Real.pi * w.c.G) + ⟪p, u'⟫ - (α * ⟪p, b⟫ + g r + r * α * g r))
    (d := ((2 * bar A0 A1 - α * bar A0 A0) + (α * l0 + o * c1 - o * F1) - 2 * w.Lam * α) / (16 * Real.pi * w.c.G) + (⟪P0, u'⟫ + ∑ i, p i * y i) - α * W0 - ⟪p, b⟫) ?_ ?_ ?_).1
  · have a1 : ContinuousAt (fun r : ℝ => X / (1 + r * α)) 0 := continuousAt_const.div (by fun_prop) (by simp)
    have a2 : ContinuousAt (fun r : ℝ => r * α) 0 := by fun_prop
    exact (((a1.add continuousAt_const).div_const _).add continuousAt_const).sub ((continuousAt_const.add gc).add (a2.mul gc))
  · rw [g0]; simp; ring
  · have nz : ∀ᶠ r in 𝓝 (0 : ℝ), 1 + r * α ≠ 0 := (by fun_prop : ContinuousAt (fun r : ℝ => 1 + r * α) 0).eventually_ne (by simp)
    filter_upwards [(gW.and nz).filter_mono nhdsWithin_le_nhds] with r ⟨hr, nr⟩
    rw [key r, z0, hr]
    have e1 : 1 / (1 + r * α) * (bar A0 A0 + 2 * r * bar A0 A1 + r ^ 2 * bar A1 A1) = bar A0 A0 + r * (2 * bar A0 A1 - α * bar A0 A0) + r ^ 2 * (X / (1 + r * α)) := by rw [hX]; field_simp; ring
    have e2 : (1 + r * α) * (l0 + (r * o) * c1 + (r * o) ^ 2 * warpS s') = l0 + r * (α * l0 + o * c1) + r ^ 2 * (o ^ 2 * warpS s') := by linear_combination (r ^ 2 * c1 + r ^ 3 * o * warpS s') * oa
    rw [e1, e2]; ring
end LCC11
