import LCC13_B11
/-! What is lost is of higher order: Er at one event. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.Lim
set_option linter.unusedVariables false
open LCC1 LCC2 LCC3
open LCC4 (D_near emb along_emb spot_emb emb_norm)
open LCC9 (Glued cube cube_compact door)
open LCC10 hiding Same Bump
open LCC11 (hold hold_self hold_cd hold_s hold_0)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ} {e : Event}
lemma sq_ca {h : Event → Shape} {P : Event → Space} (hh : ∀ i j, ContinuousAt (fun z => h z i j) e) (hP : ContinuousAt P e) : ContinuousAt (fun z => LCC13.sq (h z) (P z)) e := by
  have p : ∀ i, ContinuousAt (fun z => P z i) e := fun i => (EuclideanSpace.proj (𝕜 := ℝ) i).continuous.continuousAt.comp hP
  unfold LCC13.sq
  exact tendsto_finsetSum _ fun i _ => tendsto_finsetSum _ fun j _ => ((hh i j).mul (p i)).mul (p j)
lemma sq_ord {B : Event → Shape} {b : Shape} {P : Event → Space} (hB : ∀ i j, Ord 2 e (fun z => B z i j) (b i j)) (hP : ContinuousAt P e) : Ord 2 e (fun z => LCC13.sq (B z) (P z)) (LCC13.sq b (P e)) := by
  have p : ∀ i, Ord 0 e (fun z => P z i) (P e i) := fun i => ord0 (f := fun z => P z i) ((EuclideanSpace.proj (𝕜 := ℝ) i).continuous.continuousAt.comp hP)
  exact Ord.sum fun i _ => Ord.sum fun j _ => ((hB i j).mul (p i) (l := 2)).mul (p j)
lemma p_sq {S : Story k} (M : Motion w K J A S) {z : Event} (hz : z 0 ∈ J) : S.p z ^ 2 = LCC13.sq (S.h z) (S.F.P z) := Real.sq_sqrt (sq_nn (M.h.2 z hz) _)
/-- the difference of two shapes, as it stands in what is lost -/
noncomputable def BB (S S' : Story k) (t : ℝ) (z : Event) : Shape := fun i j => S'.h z i j - lam S S' t z ^ 2 * S.h z i j
lemma BB_sq (z : Event) (P : Space) : LCC13.sq (BB S S' t z) P = LCC13.sq (S'.h z) P - lam S S' t z ^ 2 * LCC13.sq (S.h z) P := by
  unfold LCC13.sq BB; simp only [Finset.mul_sum, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by ring
noncomputable def T1 (w : Law) (S S' : Story k) (t : ℝ) (e : Event) : ℝ := S.root e * S'.N e * S'.pull w e * (√(LCC13.sq (S'.h e) (S.F.P e)) - lam S S' t e * S.p e)
noncomputable def T2 (w : Law) (S S' : Story k) (t : ℝ) (e : Event) : ℝ := S'.root e * S.N e * S.pull w e * (√(LCC13.sq (S.h e) (S'.F.P e)) - S'.p e / lam S S' t e)
noncomputable def T3 (w : Law) (S S' : Story k) (t : ℝ) (e : Event) : ℝ := S'.N e * lam S S' t e * S.root e * (Wr w.c (w.thr (S'.F.mu e)) (S.p e) - Wr w.c (w.thr (S.F.mu e)) (S.p e)) + S.N e * (S'.root e / lam S S' t e) * (Wr w.c (w.thr (S.F.mu e)) (S'.p e) - Wr w.c (w.thr (S'.F.mu e)) (S'.p e))

namespace Pr
variable (P : Pr w K J A t S S') (he : e 0 = t)
include P he
/-- where the push pulls: the two losses cancel -/
lemma oA (h : S.pull w e ≠ 0) : Ord 2 e (fun e => T1 w S S' t e + T2 w S S' t e) 0 := by
  obtain ⟨fl, d⟩ := P.flux_same he h
  have p0 : 0 < S.p e := (LCC9.door_pos _).trans d
  have zJ := P.mem he
  choose b hb using P.oB he
  have ch := fun i j => (P.M.h2 zJ i j).continuousAt
  have ch' := fun i j => (P.M'.h2 zJ i j).continuousAt
  have pp : S'.p e = S.p e := by unfold Story.p; rw [fl, P.eh he]
  have pl : S'.pull w e = S.pull w e := by unfold Story.pull; rw [pp, P.emu he]
  have L := (P.tlam he).l'
  have q := (ord0 (p_ca P.M zJ)); have q' := (ord0 (p_ca P.M' zJ)).val pp
  have x := (ord0 (sq_ca ch' (P.M.P e zJ)).sqrt).val (show √(LCC13.sq (S'.h e) (S.F.P e)) = S.p e by rw [P.eh he]; rfl)
  have x' := (ord0 (sq_ca ch (P.M'.P e zJ)).sqrt).val (show √(LCC13.sq (S.h e) (S'.F.P e)) = S.p e by rw [fl]; rfl)
  have s := x.add (L.mul q (l := 0))
  have s' := x'.add (q'.div L one_ne_zero)
  have o := (sq_ord (B := BB S S' t) hb (P.M.P e zJ)).div s (by linarith)
  have o' := ((sq_ord (B := BB S S' t) hb (P.M'.P e zJ)).div (L.mul L (l := 0)) (by norm_num)).neg.div s' (by simp only [div_one]; linarith)
  have r := (((P.tr he).l.mul (P.tN he).l' (l := 0)).mul ((ord0 (pull_ca P.M' zJ)).val pl) (l := 0)).mul o (l := 2)
  have r' := (((P.tr he).l'.mul (P.tN he).l (l := 0)).mul (ord0 (pull_ca P.M zJ)) (l := 0)).mul o' (l := 2)
  refine ((r.add r').congr ?_).val (by rw [fl]; field_simp; ring)
  filter_upwards [P.good he, s.tends.eventually_ne (by linarith : S.p e + 1 * S.p e ≠ 0), s'.tends.eventually_ne (by simp only [div_one]; linarith : S.p e + S.p e / 1 ≠ 0)] with z hz n n'
  have l0 := hz.2
  have a := Real.sq_sqrt (sq_nn (P.M'.h.2 z hz.1) (S.F.P z)); have a' := Real.sq_sqrt (sq_nn (P.M.h.2 z hz.1) (S'.F.P z))
  have b1 := p_sq P.M hz.1; have b2 := p_sq P.M' hz.1
  have e1 : LCC13.sq (BB S S' t z) (S.F.P z) / (√(LCC13.sq (S'.h z) (S.F.P z)) + lam S S' t z * S.p z) = √(LCC13.sq (S'.h z) (S.F.P z)) - lam S S' t z * S.p z := by
    rw [div_eq_iff n, BB_sq, ← b1]; linear_combination -a
  have e2 : -(LCC13.sq (BB S S' t z) (S'.F.P z) / (lam S S' t z * lam S S' t z)) / (√(LCC13.sq (S.h z) (S'.F.P z)) + S'.p z / lam S S' t z) = √(LCC13.sq (S.h z) (S'.F.P z)) - S'.p z / lam S S' t z := by
    rw [div_eq_iff n', BB_sq, ← b2]; field_simp; linear_combination (-lam S S' t z ^ 2) * a'
  unfold T1 T2; rw [e1, e2]
/-- where it does not pull: each loss is small times a pull that goes to zero -/
lemma oZ (h : S.pull w e = 0) : Ord 2 e (fun e => T1 w S S' t e + T2 w S S' t e) 0 := by
  have h' := P.pull_none he h
  have zJ := P.mem he
  choose b hb using P.oB he
  set β := ∑ i, ∑ j, (|b i j| + 1)
  have β0 : 0 ≤ β := Finset.sum_nonneg fun i _ => Finset.sum_nonneg fun j _ => by positivity
  have hβ : ∀ᶠ z in nr e, ∀ i j, |BB S S' t z i j| ≤ β * |z 0 - e 0| ^ 2 := by
    refine eventually_all.2 fun i => eventually_all.2 fun j => (hb i j).bound.mono fun z hz => hz.trans (mul_le_mul_of_nonneg_right ?_ (by positivity))
    exact (Finset.single_le_sum (f := fun j => |b i j| + 1) (fun j _ => by positivity) (Finset.mem_univ j)).trans
      (Finset.single_le_sum (f := fun i => ∑ j, (|b i j| + 1)) (fun i _ => Finset.sum_nonneg fun j _ => by positivity) (Finset.mem_univ i))
  have hQ : ∀ {S : Story k}, Motion w K J A S → ∃ Q, 0 ≤ Q ∧ ∀ᶠ z in nr e, ∀ i, qi (S.h z) i i ≤ Q := fun {S} M => by
    refine ⟨∑ i, (|S.q e i i| + 1), Finset.sum_nonneg fun i _ => by positivity, eventually_all.2 fun i => ?_⟩
    have := (ord0 (q_c2 M zJ i i).continuousAt).tends.eventually_lt_const (lt_of_le_of_lt (le_abs_self _) (lt_add_one |S.q e i i|))
    exact this.mono fun z hz => (le_of_lt hz).trans (Finset.single_le_sum (f := fun i => |S.q e i i| + 1) (fun i _ => by positivity) (Finset.mem_univ i))
  obtain ⟨Q, Q0, hQ1⟩ := hQ P.M; obtain ⟨Q', Q0', hQ2⟩ := hQ P.M'
  have L := (P.tlam he).l'.tends
  have L1 := L.eventually_const_lt (show (1 / 2 : ℝ) < 1 by norm_num); have L2 := L.eventually_lt_const (show (1 : ℝ) < 2 by norm_num)
  have p1 := (ord0 (p_ca P.M zJ)).tends.eventually_lt_const (lt_add_one (S.p e)); have p2 := (ord0 (p_ca P.M' zJ)).tends.eventually_lt_const (lt_add_one (S'.p e))
  have r := (((P.tr he).l.mul (P.tN he).l' (l := 0)).mul ((ord0 (pull_ca P.M' zJ)).val h') (l := 0)).val (mul_zero _)
  have r' := (((P.tr he).l'.mul (P.tN he).l (l := 0)).mul ((ord0 (pull_ca P.M zJ)).val h) (l := 0)).val (mul_zero _)
  have o := ord_small (n := 2) (C := 36 * β * Q * (2 * (S.p e + 1))) (g := fun z => √(LCC13.sq (S'.h z) (S.F.P z)) - lam S S' t z * S.p z) r (by
    filter_upwards [P.near' he, hβ, hQ1, L1, L2, p1] with z hz b1 q1 l1 l2 p1
    have pn : 0 ≤ S.p z := Real.sqrt_nonneg _
    have s2 : 0 ≤ |z 0 - e 0| ^ 2 := by positivity
    have f := small_form (P.M.h.2 z hz) (S.F.P z) b1 q1
    rw [BB_sq, ← p_sq P.M hz] at f
    have a := Real.sq_sqrt (sq_nn (P.M'.h.2 z hz) (S.F.P z))
    have y0 : 0 ≤ lam S S' t z * S.p z := mul_nonneg (by linarith) pn
    have g := gap (K := 36 * β * Q * |z 0 - e 0| ^ 2) (Real.sqrt_nonneg _) y0 (by positivity) (by
      rw [a, mul_pow]; refine f.trans ?_
      have l4 : 1 ≤ 4 * lam S S' t z ^ 2 := by nlinarith
      have := mul_le_mul_of_nonneg_left l4 (by positivity : 0 ≤ 9 * β * |z 0 - e 0| ^ 2 * Q * S.p z ^ 2)
      nlinarith)
    refine g.trans ?_
    have : lam S S' t z * S.p z ≤ 2 * (S.p e + 1) := mul_le_mul l2.le p1.le pn (by norm_num)
    calc _ ≤ 36 * β * Q * |z 0 - e 0| ^ 2 * (2 * (S.p e + 1)) := mul_le_mul_of_nonneg_left this (by positivity)
      _ = _ := by ring)
  have o' := ord_small (n := 2) (C := 9 * β * Q' * (2 * (S'.p e + 1))) (g := fun z => √(LCC13.sq (S.h z) (S'.F.P z)) - S'.p z / lam S S' t z) r' (by
    filter_upwards [P.near' he, hβ, hQ2, L1, L2, p2] with z hz b1 q1 l1 l2 p1
    have pn : 0 ≤ S'.p z := Real.sqrt_nonneg _
    have l0 : 0 < lam S S' t z := by linarith
    have f := small_form (P.M'.h.2 z hz) (S'.F.P z) b1 q1
    rw [BB_sq, ← p_sq P.M' hz] at f
    have a := Real.sq_sqrt (sq_nn (P.M.h.2 z hz) (S'.F.P z))
    have y0 : 0 ≤ S'.p z / lam S S' t z := div_nonneg pn l0.le
    have g := gap (K := 9 * β * Q' * |z 0 - e 0| ^ 2) (Real.sqrt_nonneg _) y0 (by positivity) (by
      rw [a]
      have e1 : LCC13.sq (S.h z) (S'.F.P z) - (S'.p z / lam S S' t z) ^ 2 = -((S'.p z ^ 2 - lam S S' t z ^ 2 * LCC13.sq (S.h z) (S'.F.P z)) / lam S S' t z ^ 2) := by field_simp; ring
      rw [e1, abs_neg, abs_div, abs_of_pos (pow_pos l0 2), div_le_iff₀ (pow_pos l0 2)]
      refine f.trans_eq ?_; field_simp)
    refine g.trans ?_
    have : S'.p z / lam S S' t z ≤ 2 * (S'.p e + 1) := by rw [div_le_iff₀ l0]; nlinarith
    calc _ ≤ 9 * β * Q' * |z 0 - e 0| ^ 2 * (2 * (S'.p e + 1)) := mul_le_mul_of_nonneg_left this (by positivity)
      _ = _ := by ring)
  exact ((o.add o').eq fun z => rfl).val (add_zero 0)
/-- the thresholds part to the second order, and both fluxes feel that alike -/
lemma oT : Ord 2 e (T3 w S S' t) 0 := by
  have zJ := P.mem he
  obtain ⟨κ, hκ⟩ := P.omu he
  have m := (ord0 (P.M.even.2.2 e zJ).continuousAt).tends
  have m' := ((ord0 (P.M'.even.2.2 e zJ).continuousAt).val (P.emu he)).tends
  have th := ord_fst (Φ := fun q : ℝ × ℝ => w.thr q.1) (b := fun _ => 0) (b0 := 0) (ContDiffAt.comp (g := w.thr) (f := Prod.fst) _ (P.M.thr e zJ) contDiffAt_fst) m m' tendsto_const_nhds hκ
  set κ' := κ * fderiv ℝ (fun q : ℝ × ℝ => w.thr q.1) (S.F.mu e, 0) (1, 0)
  have ct := (P.M.thr e zJ).continuousAt
  have d := w.pos (S.F.mu e)
  have c := fun p => Wr_c1 w.c d p
  have q := (ord0 (p_ca P.M zJ)).tends; have q' := (ord0 (p_ca P.M' zJ)).tends
  have a := ord_fst (c (S.p e)) (ct.tendsto.comp m) (ct.tendsto.comp m') q th
  have a' := ord_fst (c (S'.p e)) (ct.tendsto.comp m) (ct.tendsto.comp m') q' th
  have same : fderiv ℝ (fun z : ℝ × ℝ => Wr w.c z.1 z.2) (w.thr (S.F.mu e), S'.p e) (1, 0) = fderiv ℝ (fun z : ℝ × ℝ => Wr w.c z.1 z.2) (w.thr (S.F.mu e), S.p e) (1, 0) := by
    by_cases h : S.pull w e = 0
    · have h' := P.pull_none he h
      have z : ∀ p, (w.par (S.F.mu e)).slope p = 0 → fderiv ℝ (fun z : ℝ × ℝ => Wr w.c z.1 z.2) (w.thr (S.F.mu e), p) (1, 0) = 0 := fun p hp => by
        have u : p ≤ door (w.par (S.F.mu e)) := by by_contra x; exact (slope_pos _ (not_le.1 x)).ne' hp
        obtain ⟨hG, ha, h0, hee, hpi⟩ := LCC9.pars w.c
        have l := Wr_low w.c d (p := p) (by
          have u : p ≤ w.c.a0 * w.thr (S.F.mu e) / (4 * Real.pi * w.c.G) := u
          rw [le_div_iff₀ (by positivity)] at u; rw [div_le_iff₀ ha]; linarith)
        have f := ((c p).differentiableAt (by simp)).hasFDerivAt.comp_hasDerivAt (w.thr (S.F.mu e)) ((hasDerivAt_id _).prodMk (hasDerivAt_const (w.thr (S.F.mu e)) p))
        exact f.unique l
      rw [z _ h, z _ (by unfold Story.pull at h'; rwa [P.emu he] at h')]
    · have : S'.p e = S.p e := by unfold Story.p; rw [(P.flux_same he h).1, P.eh he]
      rw [this]
  rw [same] at a'
  have r := (((P.tN he).l'.mul (P.tlam he).l' (l := 0)).mul (P.tr he).l (l := 0)).mul a (l := 2)
  have r' := ((P.tN he).l.mul ((P.tr he).l'.div (P.tlam he).l' one_ne_zero) (l := 0)).mul a'.neg (l := 2)
  refine ((r.add r').eq fun z => ?_).val (by ring)
  simp only [Function.comp_apply]; unfold T3; ring
lemma o9 : Ord 2 e (fun e => S.root e * S'.N e * S'.pull w e * (√(LCC13.sq (S'.h e) (S.F.P e)) - lam S S' t e * S.p e) + S'.root e * S.N e * S.pull w e * (√(LCC13.sq (S.h e) (S'.F.P e)) - S'.p e / lam S S' t e)
    + S'.N e * lam S S' t e * S.root e * (Wr w.c (w.thr (S'.F.mu e)) (S.p e) - Wr w.c (w.thr (S.F.mu e)) (S.p e)) + S.N e * (S'.root e / lam S S' t e) * (Wr w.c (w.thr (S.F.mu e)) (S'.p e) - Wr w.c (w.thr (S'.F.mu e)) (S'.p e))) 0 := by
  have a : Ord 2 e (fun e => T1 w S S' t e + T2 w S S' t e) 0 := by
    by_cases h : S.pull w e = 0
    · exact P.oZ he h
    · exact P.oA he h
  exact ((a.add (P.oT he)).eq fun z => by unfold T1 T2 T3; ring).val (add_zero 0)
end Pr
end LCC13.Lim
