import LCC14_Near
import LCC14_Hardy
/-! What is asked of a weak galaxy, in numbers; and the squares fade, so they have sums. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb D_comm)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G G' : Rip k} {h : Space → ℝ} {ep lam t : ℝ} {x : Space} {e : Event}

lemma grad_sum (F : Space → ℝ) (x : Space) : ∑ i, sl F x i * sl F x i = ‖gradient F x‖ ^ 2 := by
  rw [nsq3]
  refine Finset.sum_congr rfl fun i _ => ?_
  have : gradient F x i = sl F x i := by
    have := InnerProductSpace.toDual_symm_apply (𝕜 := ℝ) (x := (EuclideanSpace.single i 1 : Space)) (y := fderiv ℝ F x)
    unfold sl; rw [← this, EuclideanSpace.inner_single_right]; simp [gradient]
  rw [this]
theorem Weak.wx (W : Weak c K S Z h ep lam) : Wx c K S x h lam := by
  have E := W.env
  have ep0 := W.ep0; have ep1 := W.ep1; have w0 := W.weight.2.1 x
  have G0 := c.hG; have e0 := c.he; have pi := Real.pi_pos
  have kp : kpi c = 4 * (4 * Real.pi * c.G) := by unfold kpi; ring
  have g0 : 0 < 4 * Real.pi * c.G := by positivity
  have k0 := kpi_pos c
  have f0 := E.f0 x
  have L0 := E.load0 x
  have ew : ep * h x ≤ h x / 1000 := by nlinarith
  have ew0 : 0 ≤ ep * h x := by positivity
  have sq1 : ∀ {u : ℝ}, 0 ≤ u → u ≤ ep * h x → u ^ 2 ≤ (h x / 1000) ^ 2 := fun h0 h1 => pow_le_pow_left₀ h0 (h1.trans ew) 2
  -- the flux in the slice
  have f4 : (996 / 1000 : ℝ) ≤ S.f x ^ 4 := by
    have a : (999 / 1000 : ℝ) ≤ S.f x := by have := (abs_le.1 (W.f x).1).1; linarith
    calc (996 / 1000 : ℝ) ≤ (999 / 1000) ^ 4 := by norm_num
      _ ≤ _ := pow_le_pow_left₀ (by norm_num) a 4
  have Lb : 4 * Real.pi * c.G * load S x ≤ 10041 / 10000 * (ep * h x) := by
    have : load S x ≤ 10041 / 10000 * ‖S.P x‖ := by
      unfold load; rw [div_le_iff₀ (by positivity)]
      have := norm_nonneg (S.P x); nlinarith
    calc _ ≤ 4 * Real.pi * c.G * (10041 / 10000 * ‖S.P x‖) := mul_le_mul_of_nonneg_left this g0.le
      _ = 10041 / 10000 * (4 * Real.pi * c.G * ‖S.P x‖) := by ring
      _ ≤ _ := mul_le_mul_of_nonneg_left (W.P x).1 (by norm_num)
  have s0 := c.slope_nonneg (load S x); have sb := (W.P x).2
  have door0 : 0 < door c := by have := c.ha; have := c.h0; unfold LCC9.door; positivity
  have r0 : 0 ≤ rise c S x := by unfold rise; split_ifs; exacts [le_rfl, (E.stiff_le _).1.le]
  refine
    { hn := (W.n x).1.trans ep1
      hf := (W.f x).1.trans ep1
      hdn := by rw [grad_sum]; exact sq1 (norm_nonneg _) (W.n x).2
      hdf := by rw [grad_sum]; exact sq1 (norm_nonneg _) (W.f x).2
      hv := ?_
      hw := w0
      hla := W.la0
      k0 := k0
      W0 := intervalIntegral.integral_nonneg L0 fun s _ => c.slope_nonneg s
      W1 := ?_
      hW := s0
      hP := L0
      hr := r0
      hq := ?_
      a1 := ?_
      a2 := ?_
      a3 := ?_
      hM := fun g => W.M g x
      M1 := ?_
      M2 := ?_ }
  · have := nsq3 (dir (S.P x)); rw [← this]
    have b : ‖dir (S.P x)‖ ≤ 1 := by unfold LCC9.dir; rw [norm_smul, norm_inv, norm_norm]; exact inv_mul_le_one
    calc _ ≤ (1 : ℝ) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) b 2
      _ = 1 := one_pow 2
  · have a := intervalIntegral.integral_mono_on (μ := volume) L0 (c.slope_cont.intervalIntegrable 0 (load S x)) (intervalIntegrable_const (c := c.slope (load S x))) fun s hs => c.slope_mono hs.2
    rw [intervalIntegral.integral_const, smul_eq_mul, sub_zero] at a; exact a
  · by_cases q : load S x = 0
    · rw [q, mul_zero]; exact E.slope_door door0.le
    · rw [div_mul_cancel₀ _ q]
  · rw [kp]
    calc _ = 4 * (c.slope (load S x) * (4 * Real.pi * c.G * load S x)) := by ring
      _ ≤ 4 * (ep * h x * (10041 / 10000 * (ep * h x))) := by
          have : 0 ≤ 4 * Real.pi * c.G * load S x := mul_nonneg g0.le L0
          exact mul_le_mul_of_nonneg_left (mul_le_mul sb Lb this ew0) (by norm_num)
      _ = 40164 / 10000 * (ep * h x) ^ 2 := by ring
      _ ≤ 40164 / 10000 * (h x / 1000) ^ 2 := mul_le_mul_of_nonneg_left (sq1 ew0 le_rfl) (by norm_num)
      _ ≤ _ := by nlinarith [sq_nonneg (h x)]
  · by_cases q : c.slope (load S x) = 0
    · rw [q]; have : 0 ≤ kpi c * rise c S x := mul_nonneg k0.le r0; rw [mul_zero, zero_pow two_ne_zero]; exact mul_nonneg (by positivity) this
    · have rb : 4 * Real.pi * c.G / 2 ≤ rise c S x := by
        unfold rise; rw [ite_eq_right q]; unfold LCC9.stiff
        have q1 : (if c.edge < c.slope (load S x) then (c.a0 / (c.a0 + c.slope (load S x))) ^ 2 else 0) ≤ 1 := by
          split_ifs
          · have := c.ha; refine pow_le_one₀ (by positivity) ?_; rw [div_le_one (by positivity)]; linarith
          · norm_num
        have q0 : 0 ≤ (if c.edge < c.slope (load S x) then (c.a0 / (c.a0 + c.slope (load S x))) ^ 2 else 0) := by split_ifs <;> positivity
        exact div_le_div_of_nonneg_left g0.le (by linarith) (by linarith [W.eps1])
      have s2 := sq1 s0 sb
      calc _ = kpi c ^ 2 * c.slope (load S x) ^ 2 := by ring
        _ ≤ kpi c ^ 2 * (h x / 1000) ^ 2 := mul_le_mul_of_nonneg_left s2 (sq_nonneg _)
        _ = 8 / 10 ^ 6 * h x ^ 2 * (kpi c * (4 * Real.pi * c.G / 2)) := by rw [kp]; ring
        _ ≤ _ := by gcongr
  · have rb : rise c S x ≤ 4 * Real.pi * c.G / c.eps := by unfold rise; split_ifs; exacts [by positivity, (E.stiff_le _).2]
    have a : (4 * Real.pi * c.G * load S x) ^ 2 ≤ (10041 / 10000 * (ep * h x)) ^ 2 := pow_le_pow_left₀ (mul_nonneg g0.le L0) Lb 2
    calc _ ≤ kpi c * (4 * Real.pi * c.G / c.eps * load S x ^ 2) := by gcongr
      _ = 4 * (4 * Real.pi * c.G * load S x) ^ 2 / c.eps := by rw [kp]; field_simp
      _ ≤ 4 * (10041 / 10000 * (ep * h x)) ^ 2 / c.eps := by gcongr
      _ = 4 * (10041 / 10000) ^ 2 * (ep ^ 2 / c.eps) * h x ^ 2 := by field_simp
      _ ≤ 4 * (10041 / 10000) ^ 2 * (1 / 1000) * h x ^ 2 := by
          have : ep ^ 2 / c.eps ≤ 1 / 1000 := by rw [div_le_iff₀ e0]; linarith [W.ep2]
          gcongr
      _ ≤ _ := by nlinarith [sq_nonneg (h x)]
  · have := (W.M1 x).1
    calc _ = 4 * (4 * Real.pi * c.G * ∑ g, (K g).M x) := by rw [kp]; ring
      _ ≤ 4 * (ep * h x ^ 2) := by linarith
      _ ≤ _ := by nlinarith [sq_nonneg (h x)]
  · have := (W.M1 x).2
    calc _ = 4 * (4 * Real.pi * c.G * ∑ g, (K g).M x) := by rw [kp]; ring
      _ ≤ _ := by linarith

/-! ### the squares fade -/
section
variable (E : Env c K S Z) {j : Event → Jt k} (f : Fad Z J j)
include f
lemma mT_De : De Z J 4 fun e => mT (j e) := De.sum (m := 4) _ fun i => De.sum _ fun l => (((((f.st i l).sub (f.db i l)).sub (f.db l i)).add ((De.one i l (De.sum _ fun m => f.db m m)).cmul _)).mul (((f.st i l).sub (f.db i l)).sub (f.db l i) |>.add ((De.one i l (De.sum _ fun m => f.db m m)).cmul _)))
lemma mS_De : De Z J 4 fun e => mS (j e) := De.sum (m := 4) _ fun m => De.sum _ fun i => De.sum _ fun l => (f.ds m i l).mul (f.ds m i l)
lemma mD_De : De Z J 4 fun e => mD (j e) := De.sum (m := 4) _ fun i => (f.dd i).mul (f.dd i)
lemma mA_De : De Z J 4 fun e => mA (j e) := De.sum (m := 4) _ fun i => (f.da i).mul (f.da i)
lemma mB_De : De Z J 4 fun e => ∑ i, ∑ l, Jdb (j e) i l * Jdb (j e) i l := De.sum (m := 4) _ fun i => De.sum _ fun l => (f.db i l).mul (f.db i l)
include E
lemma mZ_De : De Z J 4 fun e => mZ c S (place e) (j e) := ((((E.drise 4).mul ((E.pz_De f).mul (E.pz_De f))).mono (m' := 4) (by norm_num)).cmul (kpi c))
lemma mY_De : De Z J 4 fun e => mY c S (place e) (j e) := by
  have a := (((((E.dsol (J := J) 4).cmul 2)).mul (De.sum (m := 4) Finset.univ fun i => (E.py_De f i).mul (E.py_De f i))).mono (m' := 4) (by norm_num)).cmul (kpi c)
  refine a.congr fun e _ _ => ?_
  unfold mY; congr 2; rw [mul_comm 2, ← div_div]; ring
lemma mg_De : De Z J 4 fun e => mg c K (place e) (j e) := by
  have a := ((((E.dn (J := J)).cmul 2).mul (E.dfi.pow 5)).mul (E.mat_De f).1).cmul (kpi c)
  refine (a.mono (m' := 4) (by norm_num)).congr fun e _ _ => ?_
  have n0 := E.n0 (place e); have f0 := E.f0 (place e)
  unfold mg q2; congr 1; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun g _ => by field_simp
/-- matter's part, any two arrows that fade where matter is -/
lemma mm_De {u v : Event → Fin k → Fin 3 → ℝ} (hu : ∀ R g i, De Z J 0 fun e => bx R (place e) * u e g i) (hv : ∀ R g i, De Z J 0 fun e => bx R (place e) * v e g i) : De Z J 4 fun e => ∑ g, (K g).M (place e) * ∑ i, u e g i * v e g i := by
  obtain ⟨R, hR⟩ := E.home.ends
  refine De.sum _ fun g => ?_
  have a := ((E.dM (J := J) g 4).mul (De.sum (m := 0) Finset.univ fun i => (hu R g i).mul (hv R g i))).mono (m' := 4) (by norm_num)
  refine a.congr fun e _ _ => ?_
  unfold bx; split_ifs with q
  · simp only [one_mul]
  · rw [(hR g _ (not_lt.1 q)).1]; ring
lemma mX_De : De Z J 4 fun e => mX c K (place e) lam (j e) := by
  have a := ((mm_De E f (u := fun e g i => Jx (j e) g i) (v := fun e g i => Jx (j e) g i) (fun R g i => f.x R 0 g i) fun R g i => f.x R 0 g i).cmul (lam ^ 2)).cmul (kpi c)
  refine a.congr fun e _ _ => ?_
  unfold mX; congr 1; rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun g _ => by ring
end
end LCC14
