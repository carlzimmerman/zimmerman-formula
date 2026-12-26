import OWH15_Rest
import OWH15_Statement_2
/-! OWH15, proofs, part 6: a push for each halo with OWH12's own clock equation (V6, H2). Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH15

variable {Ω : Type} [MeasurableSpace Ω]

lemma Good.sum {k : ℕ} {f : Fin k → Ω → ℝ} (h : ∀ i, Good (f i)) : Good fun x => ∑ i, f i x := by
  have : ∀ s : Finset (Fin k), Good fun x => ∑ i ∈ s, f i x := fun s => by
    induction s using Finset.induction_on with
    | empty => simpa using Good.const (Ω := Ω) 0
    | insert i s hi ih => simp only [Finset.sum_insert hi]; exact (h i).add ih
  exact this Finset.univ

theorem v6 : V6 := by
  intro Ω _ k S w q A B n b q0 A0 B0 n0 N N' Y Y' kap kap' hw iw iq hq mA mB hA hB hn hq0 hA0 hB0 hn0 hb X X' hm ht
  have one : ∀ {V : Fin k → Ω → Vec} {K : ℝ}, 0 ≤ K → (∀ x, ∑ i, ‖V i x‖ ^ 2 ≤ K ^ 2) → ∀ i x, ‖V i x‖ ≤ K := fun {V K} hK h i x =>
    pow_le_pow_iff_left₀ (norm_nonneg _) hK two_ne_zero |>.1 ((Finset.single_le_sum (f := fun i => ‖V i x‖ ^ 2) (fun i _ => sq_nonneg _) (Finset.mem_univ i)).trans (h x))
  have gA : ∀ i, GoodV (A i) := fun i => ⟨mA i, A0, one hA0 hA i⟩
  have gB : ∀ i, GoodV (B i) := fun i => ⟨mB i, B0, one hB0 hB i⟩
  let d : S.Fn := N - N'
  let e : Fin k → S.Fn := fun i => Y i - Y' i
  have dx : ∀ x, (d : Ω → ℝ) x = (N : Ω → ℝ) x - (N' : Ω → ℝ) x := fun x => rfl
  have ex : ∀ i x, (e i : Ω → ℝ) x = (Y i : Ω → ℝ) x - (Y' i : Ω → ℝ) x := fun i x => rfl
  have ge' : ∀ i x, S.grad (e i) x = S.grad (Y i) x - S.grad (Y' i) x := fun i x => S.grad_sub _ _ x
  have d0 : ∫ x, (d : Ω → ℝ) x ∂S.vol = 0 := by
    simp only [dx]; rw [integral_sub (S.good N).int (S.good N').int, hm, sub_self]
  have gd := S.good d
  have gdd := S.goodg d
  have gde := fun i => S.goodg (e i)
  set n2 := ∫ x, (d : Ω → ℝ) x ^ 2 ∂S.vol with hn2
  set G2 := ∫ x, ‖S.grad d x‖ ^ 2 ∂S.vol with hG2
  let H : Fin k → ℝ := fun i => ∫ x, ‖S.grad (e i) x‖ ^ 2 ∂S.vol
  have n20 : 0 ≤ n2 := integral_nonneg fun x => sq_nonneg _
  have G20 : 0 ≤ G2 := integral_nonneg fun x => sq_nonneg _
  have H0 : ∀ i, 0 ≤ H i := fun i => integral_nonneg fun x => sq_nonneg _
  have po : n2 ≤ S.C ^ 2 * G2 := S.poinc d d0
  -- each potential follows the clock
  have a3 : ∀ i, H i ≤ ∫ x, ‖B i x‖ ^ 2 * (d : Ω → ℝ) x ^ 2 ∂S.vol := fun i => by
    have a1 : H i = ∫ x, -((d : Ω → ℝ) x * ⟪B i x, S.grad (e i) x⟫) ∂S.vol := by
      have i1 := ((S.goodg (Y i)).add (GoodV.smul (S.good N) (gB i))).inner (gde i) |>.int (μ := S.vol)
      have i2 := ((S.goodg (Y' i)).add (GoodV.smul (S.good N') (gB i))).inner (gde i) |>.int (μ := S.vol)
      have v := integral_sub i1 i2
      rw [X.1 i (e i), X'.1 i (e i), sub_zero] at v
      have k : ∀ x, ⟪S.grad (Y i) x + (N : Ω → ℝ) x • B i x, S.grad (e i) x⟫ - ⟪S.grad (Y' i) x + (N' : Ω → ℝ) x • B i x, S.grad (e i) x⟫ = ‖S.grad (e i) x‖ ^ 2 + (d : Ω → ℝ) x * ⟪B i x, S.grad (e i) x⟫ := fun x => by
        rw [← inner_sub_left, ← real_inner_self_eq_norm_sq, ← real_inner_smul_left, ← inner_add_left]
        congr 1; rw [ge', dx, sub_smul]; abel
      simp only [k] at v
      rw [integral_add (gde i).norm.sq.int (gd.mul ((gB i).inner (gde i))).int] at v
      rw [integral_neg]; linarith
    have a2 := cs (μ := S.vol) ((gB i).norm.sq.mul gd.sq) (gde i).norm.sq (gd.mul ((gB i).inner (gde i))).neg (fun x => by positivity) (fun x => sq_nonneg _) fun x => by
      have h3 : ⟪B i x, S.grad (e i) x⟫ ^ 2 ≤ (‖B i x‖ * ‖S.grad (e i) x‖) ^ 2 := sq_le_sq' (abs_le.1 (abs_real_inner_le_norm _ _)).1 (abs_le.1 (abs_real_inner_le_norm _ _)).2
      have h4 := mul_le_mul_of_nonneg_left h3 (sq_nonneg ((d : Ω → ℝ) x))
      nlinarith
    rw [← a1] at a2
    rcases eq_or_lt_of_le (H0 i) with z | z
    · rw [← z]; exact integral_nonneg fun x => by positivity
    · exact le_of_mul_le_mul_right (by rw [← pow_two]; exact a2) z
  have a4 : ∑ i, H i ≤ B0 ^ 2 * n2 := by
    calc ∑ i, H i ≤ ∑ i, ∫ x, ‖B i x‖ ^ 2 * (d : Ω → ℝ) x ^ 2 ∂S.vol := Finset.sum_le_sum fun i _ => a3 i
      _ = ∫ x, ∑ i, ‖B i x‖ ^ 2 * (d : Ω → ℝ) x ^ 2 ∂S.vol := (integral_finsetSum _ fun i _ => ((gB i).norm.sq.mul gd.sq).int).symm
      _ ≤ ∫ x, B0 ^ 2 * (d : Ω → ℝ) x ^ 2 ∂S.vol := by
          refine integral_mono (Good.sum fun i => (gB i).norm.sq.mul gd.sq).int ((Good.const _).mul gd.sq).int fun x => ?_
          show ∑ i, ‖B i x‖ ^ 2 * (d : Ω → ℝ) x ^ 2 ≤ B0 ^ 2 * (d : Ω → ℝ) x ^ 2
          rw [← Finset.sum_mul]; exact mul_le_mul_of_nonneg_right (hB x) (sq_nonneg _)
      _ = _ := integral_const_mul _ _
  have gsum : Good fun x => ∑ i, ‖S.grad (e i) x‖ ^ 2 := Good.sum fun i => (gde i).norm.sq
  have sumH : ∫ x, ∑ i, ‖S.grad (e i) x‖ ^ 2 ∂S.vol = ∑ i, H i := integral_finsetSum _ fun i _ => (gde i).norm.sq.int
  -- what the fluxes add to the clock
  let T : Ω → ℝ := fun x => ∑ i, ⟪A i x, S.grad (e i) x⟫
  have gT : Good T := Good.sum fun i => (gA i).inner (gde i)
  have t1 : |∫ x, T x * (d : Ω → ℝ) x ∂S.vol| ≤ A0 * B0 * n2 := by
    have r := cs (μ := S.vol) ((Good.const (A0 ^ 2)).mul gd.sq) gsum (gT.mul gd) (fun x => by positivity) (fun x => Finset.sum_nonneg fun i _ => sq_nonneg _) fun x => by
      have c1 : |T x| ≤ ∑ i, ‖A i x‖ * ‖S.grad (e i) x‖ := (Finset.abs_sum_le_sum_abs _ _).trans (Finset.sum_le_sum fun i _ => abs_real_inner_le_norm _ _)
      have c2 := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun i => ‖A i x‖) fun i => ‖S.grad (e i) x‖
      have c3 : T x ^ 2 ≤ A0 ^ 2 * ∑ i, ‖S.grad (e i) x‖ ^ 2 := by
        rw [← sq_abs]
        exact (pow_le_pow_left₀ (abs_nonneg _) c1 2).trans (c2.trans (mul_le_mul_of_nonneg_right (hA x) (Finset.sum_nonneg fun i _ => sq_nonneg _)))
      calc (T x * (d : Ω → ℝ) x) ^ 2 = T x ^ 2 * (d : Ω → ℝ) x ^ 2 := by ring
        _ ≤ _ := mul_le_mul_of_nonneg_right c3 (sq_nonneg _)
        _ = _ := by ring
    rw [integral_const_mul, sumH] at r
    refine abs_le_of_sq_le_sq (r.trans ?_) (by positivity)
    calc A0 ^ 2 * n2 * ∑ i, H i ≤ A0 ^ 2 * n2 * (B0 ^ 2 * n2) := by gcongr
      _ = _ := by ring
  -- what the even charges add
  let E : S.Fn := ∑ i, n i • e i
  have Ex : ∀ x, (E : Ω → ℝ) x = ∑ i, n i * (e i : Ω → ℝ) x := fun x => by
    have : (E : Ω → ℝ) = ∑ i, ((n i • e i : S.Fn) : Ω → ℝ) := by simp only [E, AddSubmonoidClass.coe_finsetSum]
    rw [this, Finset.sum_apply]; rfl
  have gE : ∀ x, S.grad E x = ∑ i, n i • S.grad (e i) x := fun x => by
    simp only [E, map_sum, Finset.sum_apply, map_smul, Pi.smul_apply]
  have t2 : |∫ x, (E : Ω → ℝ) x * (d : Ω → ℝ) x ∂S.vol| ≤ S.C * n0 * B0 * n2 := by
    have r : ∫ x, ‖S.grad E x‖ ^ 2 ∂S.vol ≤ n0 ^ 2 * (B0 ^ 2 * n2) := by
      calc _ ≤ ∫ x, n0 ^ 2 * ∑ i, ‖S.grad (e i) x‖ ^ 2 ∂S.vol := by
            refine integral_mono (S.goodg E).norm.sq.int ((Good.const _).mul gsum).int fun x => ?_
            show ‖S.grad E x‖ ^ 2 ≤ n0 ^ 2 * ∑ i, ‖S.grad (e i) x‖ ^ 2
            have c1 : ‖S.grad E x‖ ≤ ∑ i, |n i| * ‖S.grad (e i) x‖ := by
              rw [gE]; exact (norm_sum_le _ _).trans (le_of_eq (Finset.sum_congr rfl fun i _ => by rw [norm_smul, Real.norm_eq_abs]))
            have c2 := Finset.sum_mul_sq_le_sq_mul_sq Finset.univ (fun i => |n i|) fun i => ‖S.grad (e i) x‖
            simp only [sq_abs] at c2
            exact (pow_le_pow_left₀ (norm_nonneg _) c1 2).trans (c2.trans (mul_le_mul_of_nonneg_right hn (Finset.sum_nonneg fun i _ => sq_nonneg _)))
        _ = n0 ^ 2 * ∑ i, H i := by rw [integral_const_mul, sumH]
        _ ≤ _ := by gcongr
    refine abs_le_of_sq_le_sq ((S.pair E d d0).trans ?_) (mul_nonneg (mul_nonneg (mul_nonneg S.hC hn0) hB0) n20)
    calc S.C ^ 2 * (∫ x, ‖S.grad E x‖ ^ 2 ∂S.vol) * n2 ≤ S.C ^ 2 * (n0 ^ 2 * (B0 ^ 2 * n2)) * n2 := by gcongr
      _ = _ := by ring
  -- the clock
  have c1 : G2 ≤ q0 * n2 + A0 * B0 * n2 + 3 * (S.C * n0 * B0 * n2) := by
    have u := X.2 d
    have u' := X'.2 d
    rw [d0, mul_zero] at u u'
    have wq := iw.add iq
    have t : ∀ (N : S.Fn) (Y : Fin k → S.Fn), Integrable (fun x => ((w x + q x) * (N : Ω → ℝ) x - ∑ i, ⟪A i x, S.grad (Y i) x⟫ + b * ∑ i, n i * (Y i : Ω → ℝ) x) * (d : Ω → ℝ) x) S.vol := fun N Y => by
      have := (((S.good N).mul gd).int_mul wq).add ((((Good.const b).mul (Good.sum fun i => (Good.const (n i)).mul (S.good (Y i)))).sub (Good.sum fun i => (gA i).inner (S.goodg (Y i)))).mul gd).int
      refine this.congr (ae_of_all _ fun x => ?_)
      simp only [Pi.add_apply]; ring
    have v := integral_sub (t N' Y') (t N Y)
    have v2 := integral_sub ((S.goodg N).inner gdd |>.int (μ := S.vol)) ((S.goodg N').inner gdd |>.int)
    have k : ∀ x, ⟪S.grad N x, S.grad d x⟫ - ⟪S.grad N' x, S.grad d x⟫ = ‖S.grad d x‖ ^ 2 := fun x => by
      rw [← inner_sub_left, ← real_inner_self_eq_norm_sq, show S.grad d x = S.grad N x - S.grad N' x from S.grad_sub N N' x]
    simp only [k] at v2
    have m1 := integral_mono ((t N' Y').sub (t N Y)) ((((Good.const q0).mul gd.sq).add (gT.mul gd)).add ((Good.const (-b)).mul ((S.good E).mul gd))).int fun x => by
      have p := mul_nonneg (show 0 ≤ w x + q x + q0 by linarith [hw x, hq x]) (sq_nonneg ((d : Ω → ℝ) x))
      have s1 : T x = ∑ i, ⟪A i x, S.grad (Y i) x⟫ - ∑ i, ⟪A i x, S.grad (Y' i) x⟫ := by
        simp only [T, ge', inner_sub_right, Finset.sum_sub_distrib]
      have s2 : (E : Ω → ℝ) x = ∑ i, n i * (Y i : Ω → ℝ) x - ∑ i, n i * (Y' i : Ω → ℝ) x := by
        rw [Ex, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by rw [ex]; ring
      show ((w x + q x) * (N' : Ω → ℝ) x - ∑ i, ⟪A i x, S.grad (Y' i) x⟫ + b * ∑ i, n i * (Y' i : Ω → ℝ) x) * (d : Ω → ℝ) x - ((w x + q x) * (N : Ω → ℝ) x - ∑ i, ⟪A i x, S.grad (Y i) x⟫ + b * ∑ i, n i * (Y i : Ω → ℝ) x) * (d : Ω → ℝ) x
        ≤ q0 * (d : Ω → ℝ) x ^ 2 + T x * (d : Ω → ℝ) x + -b * ((E : Ω → ℝ) x * (d : Ω → ℝ) x)
      have s3 : ((w x + q x) * (N' : Ω → ℝ) x - ∑ i, ⟪A i x, S.grad (Y' i) x⟫ + b * ∑ i, n i * (Y' i : Ω → ℝ) x) * (d : Ω → ℝ) x - ((w x + q x) * (N : Ω → ℝ) x - ∑ i, ⟪A i x, S.grad (Y i) x⟫ + b * ∑ i, n i * (Y i : Ω → ℝ) x) * (d : Ω → ℝ) x
        = -((w x + q x) * (d : Ω → ℝ) x ^ 2) + T x * (d : Ω → ℝ) x + -b * ((E : Ω → ℝ) x * (d : Ω → ℝ) x) := by rw [s1, s2, dx]; ring
      rw [s3]; linarith
    have m2 : ∫ x, (q0 * (d : Ω → ℝ) x ^ 2 + T x * (d : Ω → ℝ) x + -b * ((E : Ω → ℝ) x * (d : Ω → ℝ) x)) ∂S.vol = q0 * n2 + ∫ x, T x * (d : Ω → ℝ) x ∂S.vol + -b * ∫ x, (E : Ω → ℝ) x * (d : Ω → ℝ) x ∂S.vol := by
      rw [integral_add (((Good.const q0).mul gd.sq).add (gT.mul gd)).int ((Good.const (-b)).mul ((S.good E).mul gd)).int, integral_add ((Good.const q0).mul gd.sq).int (gT.mul gd).int, integral_const_mul, integral_const_mul]
    have m3 : -b * ∫ x, (E : Ω → ℝ) x * (d : Ω → ℝ) x ∂S.vol ≤ 3 * (S.C * n0 * B0 * n2) := by
      calc _ ≤ |-b * ∫ x, (E : Ω → ℝ) x * (d : Ω → ℝ) x ∂S.vol| := le_abs_self _
        _ = |b| * |∫ x, (E : Ω → ℝ) x * (d : Ω → ℝ) x ∂S.vol| := by rw [abs_mul, abs_neg]
        _ ≤ _ := mul_le_mul hb t2 (abs_nonneg _) (by norm_num)
    have m4 : G2 ≤ q0 * n2 + ∫ x, T x * (d : Ω → ℝ) x ∂S.vol + -b * ∫ x, (E : Ω → ℝ) x * (d : Ω → ℝ) x ∂S.vol := by
      rw [← m2]
      refine le_trans (le_of_eq ?_) m1
      calc G2 = (∫ x, ⟪S.grad N x, S.grad d x⟫ ∂S.vol) - ∫ x, ⟪S.grad N' x, S.grad d x⟫ ∂S.vol := v2
        _ = _ := by linarith
        _ = _ := v.symm
    have := le_abs_self (∫ x, T x * (d : Ω → ℝ) x ∂S.vol); linarith
  have c2 : G2 ≤ (q0 + (A0 + 3 * n0 * S.C) * B0) * S.C ^ 2 * G2 := by
    have p : 0 ≤ q0 + (A0 + 3 * n0 * S.C) * B0 := by have := S.hC; positivity
    calc G2 ≤ (q0 + (A0 + 3 * n0 * S.C) * B0) * n2 := by linarith
      _ ≤ (q0 + (A0 + 3 * n0 * S.C) * B0) * (S.C ^ 2 * G2) := mul_le_mul_of_nonneg_left po p
      _ = _ := by ring
  have c3 : G2 ≤ 0 := by
    by_contra c; push Not at c
    have := mul_lt_mul_of_pos_right ht c; linarith
  refine ⟨(S.nil d0 c3).mono fun x hx => by rw [dx] at hx; linarith, fun i => ?_⟩
  have h0 : H i = 0 := by
    have z : n2 ≤ 0 := po.trans (mul_nonpos_of_nonneg_of_nonpos (sq_nonneg _) c3)
    have := (Finset.single_le_sum (f := H) (fun i _ => H0 i) (Finset.mem_univ i)).trans a4
    exact le_antisymm (this.trans (mul_nonpos_of_nonneg_of_nonpos (sq_nonneg _) z)) (H0 i)
  rw [integral_eq_zero_iff_of_nonneg (fun x => sq_nonneg _) (gde i).norm.sq.int] at h0
  filter_upwards [h0] with x hx
  have : S.grad (e i) x = 0 := norm_eq_zero.1 (pow_eq_zero_iff two_ne_zero |>.1 hx)
  rw [ge'] at this; exact sub_eq_zero.1 this

theorem h2 : ¬ H2 := by
  intro h
  have conv : ∀ {N : ring.Fn} {q : ℝ → ℝ} {kap : ℝ}, Many ring 0 q 0 0 0 N 0 kap → Kinds (k := 0) ring 0 q (fun _ => 0) (fun _ => 0) 0 0 N (fun _ => 0) kap := fun {N q kap} m =>
    ⟨fun i => i.elim0, fun f => by have := m.2 f; simpa using this⟩
  exact wave_ne (h ℝ 0 ring 0 (fun _ => -(4 * Real.pi ^ 2)) (fun _ => 0) (fun _ => 0) 0 0 (4 * Real.pi ^ 2) 0 0 0 wave 1 (fun _ => 0) (fun _ => 0) _ _ (fun x => le_rfl) (integrable_zero _ _ _) (integrable_const _) (fun x => le_rfl)
    (fun i => i.elim0) (fun i => i.elim0) (fun x => by simp) (fun x => by simp) (by simp) (by positivity) le_rfl le_rfl le_rfl (by simp) (conv wave_many) (conv one_many) wave_mean)

end OWH15
