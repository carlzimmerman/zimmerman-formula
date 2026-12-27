import LCC13_Statement
import LCC12_Expand
import LCC10_Mix
/-! The expanding universe as a motion in the sense of the frozen file, also told by another time and with an even helper; and how far the two theorems reach there. The length of the slice is taken from G3 as a hypothesis here. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.World
open LCC1 LCC2 LCC3 LCC13
open LCC9 (Glued cube door)
open LCC10 (Shape mix Real3)

variable {k : ℕ}

noncomputable def uni (k : ℕ) (N a nu mu : ℝ → ℝ) (l : Event → Space) : Story k where
  N e := N (e 0)
  h e := fun i j => if i = j then a (e 0) ^ 2 else 0
  l := l
  F := uniform k N a (fun _ => 0) nu (fun _ => 0) mu

theorem cosmos_is (w : Law) (M m f : Fin k → ℝ) : cosmos w M m f = uni k (fun _ => 1) (size w (∑ j, M j)) (fun t => (∑ j, m j * f j) / size w (∑ j, M j) t ^ 3)
    (fun t => (∑ j, m j) / size w (∑ j, M j) t ^ 3) (fun _ => 0) := rfl

theorem told (N a nu mu : ℝ → ℝ) (l : Event → Space) (e : Event) :
    (uni k N a nu mu l).F.g e = mix ((uni k N a nu mu l).N e) 0 ((uni k N a nu mu l).h e) := by
  change even (N (e 0)) (a (e 0)) = mix (N (e 0)) 0 (fun i j => if i = j then a (e 0) ^ 2 else 0)
  refine LCC10.tab_ext ?_ (fun j => ?_) (fun i => ?_) fun i j => ?_
  · rw [LCC10.mix00, ev_apply]; simp
  · rw [LCC10.mix0s, ev_apply]; simp [(Fin.succ_ne_zero j).symm]
  · rw [LCC10.mixs0, ev_apply]; simp
  · rw [LCC10.mixss, ev_apply]; fin_cases i <;> fin_cases j <;> simp

lemma shape_diag (x : ℝ) : (Matrix.of fun i j : Fin 3 => if i = j then x else 0) = Matrix.diagonal fun _ => x := by
  ext i j; simp [Matrix.diagonal]

lemma root_uni (N a nu mu : ℝ → ℝ) (l : Event → Space) (e : Event) (h : 0 < a (e 0)) : (uni k N a nu mu l).root e = a (e 0) ^ 3 := by
  change √(Matrix.of fun i j : Fin 3 => if i = j then a (e 0) ^ 2 else 0).det = _
  rw [shape_diag, Matrix.det_diagonal, Fin.prod_univ_three, show a (e 0) ^ 2 * a (e 0) ^ 2 * a (e 0) ^ 2 = (a (e 0) ^ 3) ^ 2 by ring]
  exact Real.sqrt_sq (by positivity)

lemma bend_uni {N a nu mu : ℝ → ℝ} {l : Event → Space} {e : Event} (ha : DifferentiableAt ℝ a (e 0)) (hl : LCC9.spread l e = 0) (hN : N (e 0) ≠ 0) :
    (uni k N a nu mu l).bend e = fun i j => if i = j then a (e 0) * deriv a (e 0) / N (e 0) else 0 := by
  funext i j
  have z : ∀ (c : Fin 4) (m : Fin 3), D c (fun _ : Event => (0 : Space) m) e = 0 := fun c m => dD_const c (fun _ _ => rfl) e
  have d : D 0 (fun z : Event => if i = j then a (z 0) ^ 2 else 0) e = if i = j then 2 * a (e 0) * deriv a (e 0) else 0 := by
    by_cases h : i = j
    · simp only [h, ite_true]
      have := (ha.hasDerivAt.pow 2); rw [timeD (φ := fun t => a t ^ 2) this]; norm_num
    · simp only [h, ite_false]; exact dD_const 0 (fun _ _ => rfl) e
  change LCC11.bowk (fun e => N (e 0)) (fun _ => 0) (fun e i j => if i = j then a (e 0) ^ 2 else 0) l e i j = _
  unfold LCC11.bowk LCC11.bow
  rw [hl, d]
  simp only [z]
  by_cases h : i = j
  · simp [h]; field_simp
  · simp [h]

lemma grow_uni {N a nu mu : ℝ → ℝ} {l : Event → Space} {e : Event} (ha : DifferentiableAt ℝ a (e 0)) (h0 : 0 < a (e 0)) (hl : LCC9.spread l e = 0) (hN : N (e 0) ≠ 0) :
    (uni k N a nu mu l).grow e = 3 * rate N a (e 0) := by
  unfold Story.grow rate
  rw [bend_uni ha hl hN]
  change ∑ i, ((Matrix.of fun i j : Fin 3 => if i = j then a (e 0) ^ 2 else 0)⁻¹ * (Matrix.of fun i j : Fin 3 => if i = j then a (e 0) * deriv a (e 0) / N (e 0) else 0)) i i = _
  have : ((Matrix.diagonal fun _ : Fin 3 => a (e 0) ^ 2))⁻¹ = Matrix.diagonal fun _ => (a (e 0) ^ 2)⁻¹ := by
    refine Matrix.inv_eq_right_inv ?_
    rw [Matrix.diagonal_mul_diagonal, ← Matrix.diagonal_one]; congr 1; funext i; exact mul_inv_cancel₀ (by positivity)
  rw [shape_diag, shape_diag, this, Matrix.diagonal_mul_diagonal, Fin.sum_univ_three]
  simp only [Matrix.diagonal_apply_eq]; field_simp; ring

lemma glued_time {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (A : ℝ) (φ : ℝ → E) : Glued A fun e : Event => φ (e 0) := fun e i => by
  have : (e + A • (Pi.single i.succ 1 : Event)) 0 = e 0 := by simp [(Fin.succ_ne_zero i).symm]
  simp only [this]

lemma soft_time {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {n : WithTop ℕ∞} {φ : ℝ → E} {e : Event} (h : ContDiffAt ℝ n φ (e 0)) : ContDiffAt ℝ n (fun z : Event => φ (z 0)) e :=
  ContDiffAt.comp e h (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffAt

/-- a uniform world with clock n, size a and an even helper is a motion in the sense of the frozen file -/
theorem motion {w : Law} {M m f : Fin k → ℝ} {J : Set ℝ} {A n : ℝ} {a : ℝ → ℝ} (c : Space) (hlam : w.lam = 0) (hthr : ContDiff ℝ 1 w.thr) (hJ : IsOpen J) (hn : 0 < n)
    (hF : Fine J (fun _ => n) a)
    (hx : Expands w M m f J (fun _ => n) a (fun _ => 0) (fun t => (∑ j, m j * f j) / a t ^ 3) (fun _ => 0) fun t => (∑ j, m j) / a t ^ 3) :
    Motion w (LCC3.spread M m f) J A (uni k (fun _ => n) a (fun t => (∑ j, m j * f j) / a t ^ 3) (fun t => (∑ j, m j) / a t ^ 3) fun _ => c) := by
  have q : ∀ (x : ℝ) t, t ∈ J → ContDiffAt ℝ 1 (fun t => x / a t ^ 3) t := fun x t ht =>
    contDiffAt_const.div (((hF.a2 t ht).of_le (by norm_num)).pow 3) (by have := hF.a0 t ht; positivity)
  have div0 : ∀ e : Event, LCC4.div (fun _ => c) e = 0 := fun e => Finset.sum_eq_zero fun i _ => dD_const _ (fun _ _ => rfl) e
  have held : LCC12.Held J fun _ => c := ⟨fun _ _ => contDiffAt_const, fun _ _ => ⟨‖c‖, fun _ _ => le_rfl⟩⟩
  exact
  { told := told _ _ _ _ _
    N := ⟨fun e _ => contDiffAt_const, fun e _ => hn⟩
    h := by
      refine ⟨fun e he => ?_, fun e he => ?_⟩
      · refine contDiffAt_pi.2 fun i => contDiffAt_pi.2 fun j => ?_
        by_cases h : i = j
        · have := (soft_time (e := e) (hF.a2 (e 0) he)).pow 2
          simpa [uni, h] using this
        · simpa [uni, h] using (contDiffAt_const : ContDiffAt ℝ _ (fun _ : Event => (0 : ℝ)) e)
      · change (Matrix.of fun i j : Fin 3 => if i = j then a (e 0) ^ 2 else 0).PosDef
        rw [shape_diag]; exact Matrix.PosDef.diagonal fun _ => by have := hF.a0 _ he; positivity
    l := fun e _ => contDiffAt_const
    y := fun e _ => contDiffAt_const
    P := fun e _ => continuousAt_const
    even := ⟨fun e he => by rw [Nat.cast_one]; exact soft_time (q (∑ j, m j * f j) _ he), fun e _ => contDiffAt_const, fun e he => by rw [Nat.cast_one]; exact soft_time (q (∑ j, m j) _ he)⟩
    keep := ⟨fun e _ => contDiffAt_const, fun e _ => contDiffAt_const, fun e _ => contDiffAt_const⟩
    v := fun j => ⟨fun e _ => contDiffAt_const, fun i e _ => by
      have z : (D 0 fun z => (uni k (fun _ => n) a (fun t => (∑ j, m j * f j) / a t ^ 3) (fun t => (∑ j, m j) / a t ^ 3) fun _ => c).F.v j z i) = fun _ => 0 := funext fun e => dD_const 0 (fun _ _ => rfl) e
      rw [z]; exact contDiffAt_const⟩
    slow := fun j e _ => by
      have z : ∀ x : Fin 3, D 0 (fun z => (uni k (fun _ => n) a (fun t => (∑ j, m j * f j) / a t ^ 3) (fun t => (∑ j, m j) / a t ^ 3) fun _ => c).F.v j z x) e = 0 := fun x => dD_const 0 (fun _ _ => rfl) e
      simp only [z, mul_zero, Finset.sum_const_zero]; exact pow_pos hn 2
    glued := ⟨fun _ _ => rfl, glued_time A fun t => fun i j => if i = j then a t ^ 2 else 0, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, glued_time A fun t => (∑ j, m j * f j) / a t ^ 3, fun _ _ => rfl,
      glued_time A fun t => (∑ j, m j) / a t ^ 3, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ _ => rfl⟩
    thr := fun e _ => hthr.contDiffAt
    obeys := (LCC12.e7 k w M m f J (fun _ => n) a _ _ _ _ (fun _ => c) hlam hJ hF continuousOn_const (fun t ht => (q _ t ht).continuousAt.continuousWithinAt) continuousOn_const
      (fun t ht => (q _ t ht).continuousAt.continuousWithinAt) held).2 ⟨hx, fun e _ => div0 e⟩ }

/-- the universe told by another time: t -> b t + c, clock |b| -/
theorem retold {w : Law} {M m f : Fin k → ℝ} {a nu mu : ℝ → ℝ} (hF : Fine (Ioi 0) (fun _ => 1) a) (hx : Expands w M m f (Ioi 0) (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu)
    {b c : ℝ} (hb : b ≠ 0) {T : Set ℝ} (hT : IsOpen T) (hTc : ∀ t ∈ T, 0 < b * t + c) :
    Fine T (fun _ => |b|) (fun t => a (b * t + c)) ∧ Expands w M m f T (fun _ => |b|) (fun t => a (b * t + c)) (fun _ => 0) (fun t => (∑ j, m j * f j) / a (b * t + c) ^ 3) (fun _ => 0)
      (fun t => (∑ j, m j) / a (b * t + c) ^ 3) ∧ ∀ t ∈ T, deriv (fun t => a (b * t + c)) t = b * deriv a (b * t + c) := by
  have li : ∀ t, HasDerivAt (fun t : ℝ => b * t + c) b t := fun t => by simpa using ((hasDerivAt_id t).const_mul b).add_const c
  have da : ∀ t ∈ T, HasDerivAt (fun t => a (b * t + c)) (b * deriv a (b * t + c)) t := fun t ht => by
    have := (hF.da (hTc t ht)).comp t (li t); rw [mul_comm] at this; exact this
  have ab : |b| ≠ 0 := abs_ne_zero.2 hb
  have ra : ∀ t ∈ T, rate (fun _ => |b|) (fun t => a (b * t + c)) t = b / |b| * rate (fun _ => 1) a (b * t + c) := fun t ht => by
    unfold rate; rw [(da t ht).deriv]; have := (hF.a0 _ (hTc t ht)).ne'; field_simp
  have sq : (b / |b|) ^ 2 = 1 := by rw [div_pow, sq_abs]; exact div_self (pow_ne_zero 2 hb)
  have fine : Fine T (fun _ => |b|) fun t => a (b * t + c) :=
    ⟨fun _ _ => contDiffAt_const, fun t ht => ContDiffAt.comp t (hF.a2 _ (hTc t ht)) ((contDiff_const.mul contDiff_id).add contDiff_const).contDiffAt, fun _ _ => abs_pos.2 hb, fun t ht => hF.a0 _ (hTc t ht)⟩
  refine ⟨fine, ⟨fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun _ _ => rfl, fun t ht => ?_, fun t ht => ?_⟩, fun t ht => (da t ht).deriv⟩
  · rw [ra t ht, mul_pow, sq, one_mul]; exact hx.first _ (hTc t ht)
  · have e : (rate (fun _ => |b|) fun t => a (b * t + c)) =ᶠ[𝓝 t] fun t => b / |b| * rate (fun _ => 1) a (b * t + c) := Filter.eventuallyEq_of_mem (hT.mem_nhds ht) ra
    have dr : HasDerivAt (rate (fun _ => 1) a) (deriv (rate (fun _ => 1) a) (b * t + c)) (b * t + c) := (hF.drate (hTc t ht)).differentiableAt.hasDerivAt
    have d2 := (dr.comp t (li t)).const_mul (b / |b|)
    have : deriv (rate (fun _ => |b|) fun t => a (b * t + c)) t = b / |b| * (deriv (rate (fun _ => 1) a) (b * t + c) * b) := by rw [e.deriv_eq]; exact d2.deriv
    have s := hx.second _ (hTc t ht)
    simp only [div_one] at s
    rw [this, ← s]
    have : b / |b| * (deriv (rate (fun _ => 1) a) (b * t + c) * b) / |b| = (b / |b|) ^ 2 * deriv (rate (fun _ => 1) a) (b * t + c) := by field_simp
    rw [this, sq, one_mul]

lemma stuff {M m f : Fin k → ℝ} (h : ∀ j, 0 ≤ M j ∧ 0 ≤ m j * f j) (A : ℝ) : Stuff (LCC3.spread M m f) A :=
  ⟨fun _ => ⟨continuous_const, continuous_const⟩, fun _ => ⟨fun _ _ => rfl, fun _ _ => rfl⟩, fun j _ => h j⟩

lemma cube_vol {A : ℝ} (hA : 0 < A) (c : ℝ) : ∫ _x in cube A, c = A ^ 3 * c := by
  rw [setIntegral_const]
  have : (MeasureTheory.volume (cube A)).toReal = A ^ 3 := by
    unfold cube; rw [Real.volume_Icc_pi]; simp [ENNReal.toReal_ofReal hA.le]
  change (MeasureTheory.volume (cube A)).toReal • c = _
  rw [this]; rfl

lemma space_div (c : Space) (e : Event) : LCC9.spread (fun _ => c) e = 0 := Finset.sum_eq_zero fun _ _ => dD_const _ (fun _ _ => rfl) e

/-- both reaches at once for a uniform world with clock 1 -/
lemma reaches (h3 : G3) {w : Law} {M m f : Fin k → ℝ} {A : ℝ} {a : ℝ → ℝ} {J : Set ℝ} (hF : Fine J (fun _ => 1) a) (c : Space) (hlam : w.lam = 0) (heps : w.c.eps ≤ 1)
    (hx : Expands w M m f J (fun _ => 1) a (fun _ => 0) (fun t => (∑ j, m j * f j) / a t ^ 3) (fun _ => 0) fun t => (∑ j, m j) / a t ^ 3)
    (hM : 0 < ∑ j, M j) (hA : 0 < A) {t : ℝ} (ht : t ∈ J) :
    let S := uni k (fun _ => 1) a (fun t => (∑ j, m j * f j) / a t ^ 3) (fun t => (∑ j, m j) / a t ^ 3) fun _ => c
    Reach w (LCC3.spread M m f) A t S 1 1 0 √(3 / 2 * (a t * A) ^ 2) ∧ Shallow w (LCC3.spread M m f) A t S 1 1 0 := by
  intro S
  have ha := hF.a0 t ht
  have G := w.c.hG
  have hm : 0 < mass (LCC3.spread M m f) A t S := by
    have v : bulk A t S = A ^ 3 * a t ^ 3 := by
      unfold bulk; rw [← cube_vol hA]; refine setIntegral_congr_fun measurableSet_Icc fun x _ => ?_
      exact root_uni _ _ _ _ _ _ ha
    unfold mass; rw [v]
    refine div_pos ?_ (by positivity)
    have : ∀ j, ∫ x in cube A, (LCC3.spread M m f j).M (place (Fin.cons t x)) = A ^ 3 * M j := fun j => cube_vol hA (M j)
    rw [Finset.sum_congr rfl fun j _ => this j, ← Finset.mul_sum]; positivity
  constructor
  · refine ⟨⟨one_pos, fun _ _ => ⟨le_rfl, le_rfl⟩⟩, fun e e' _ _ => ?_, fun e he => ?_, ?_, ?_⟩
    · change (1 : ℝ) * 0 - 1 * 0 ≤ 0; norm_num
    · subst he
      rw [grow_uni (hF.da ht).differentiableAt ha (space_div c e) one_ne_zero]
      have q := hx.first _ ht; rw [hlam] at q
      have : 0 < 8 * Real.pi * w.c.G * ((∑ j, M j) / a (e 0) ^ 3) := by positivity
      nlinarith [q]
    · have := h3.1 k A t (a t) 1 S hA ha le_rfl (fun e he => ?_) (fun e he => ?_) (glued_time A fun t => fun i j => if i = j then a t ^ 2 else 0) fun e he u => ?_
      · simpa using this
      · subst he
        refine continuousAt_pi.2 fun i => continuousAt_pi.2 fun j => ?_
        by_cases h : i = j
        · have : ContinuousAt (fun z : Event => a (z 0) ^ 2) e := (soft_time (e := e) (hF.a2 (e 0) ht)).continuousAt.pow 2
          simpa [S, uni, h] using this
        · simpa [S, uni, h] using (continuousAt_const : ContinuousAt (fun _ : Event => (0 : ℝ)) e)
      · subst he
        change (Matrix.of fun i j : Fin 3 => if i = j then a (e 0) ^ 2 else 0).PosDef
        rw [shape_diag]; exact Matrix.PosDef.diagonal fun _ => by positivity
      · subst he
        have : ∑ i, ∑ j, S.h e i j * u i * u j = a (e 0) ^ 2 * ∑ i, u i ^ 2 := by
          rw [Finset.mul_sum]; refine Finset.sum_congr rfl fun i _ => ?_
          rw [Finset.sum_eq_single i (fun j _ h => by simp [S, uni, h.symm]) (by simp)]; simp [S, uni]; ring
        rw [this, one_mul]; exact ⟨le_rfl, le_rfl⟩
    · rw [mul_zero]; simpa using hm
  · refine ⟨heps, by norm_num, by norm_num, ?_⟩
    simpa using hm

end LCC13.World
