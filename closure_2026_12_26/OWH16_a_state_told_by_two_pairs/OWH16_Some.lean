import OWH16_Good
import OWH15_Rest
import OWH16_Statement_2
/-! OWH16, proofs, part 8: a box whose sides are glued is a shape; the altered statements are false (F1, F2, F3, and G1, G2 on the even box). Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH16
open OWH15

/-! ### the box: everything goes along one axis, all else is the same in the other two -/

/-- vector fields: three smooth functions, the same after one side -/
def fields : Submodule ℝ (ℝ → Vec) where
  carrier := {X | ∀ i, (fun x => X x i) ∈ loops}
  add_mem' := fun hX hY i => loops.add_mem (hX i) (hY i)
  zero_mem' := fun _ => loops.zero_mem
  smul_mem' := fun c _ hX i => loops.smul_mem (hX i) c

/-- D_i X_j + D_j X_i less its trace, for a field that changes along axis 0 only -/
noncomputable def pull (d : Fin 3 → ℝ) : Ten := WithLp.toLp 2 fun ij : Fin 3 × Fin 3 => (if ij.1 = 0 then d ij.2 else 0) + (if ij.2 = 0 then d ij.1 else 0) - (if ij.1 = ij.2 then 2 / 3 * d 0 else 0)

lemma pull_ap (d : Fin 3 → ℝ) (ij : Fin 3 × Fin 3) : pull d ij = (if ij.1 = 0 then d ij.2 else 0) + (if ij.2 = 0 then d ij.1 else 0) - (if ij.1 = ij.2 then 2 / 3 * d 0 else 0) := rfl

lemma pull_add (d e : Fin 3 → ℝ) : pull (fun i => d i + e i) = pull d + pull e := by
  ext ij; rw [PiLp.add_apply, pull_ap, pull_ap, pull_ap]; split_ifs <;> ring
lemma pull_smul (c : ℝ) (d : Fin 3 → ℝ) : pull (fun i => c * d i) = c • pull d := by
  ext ij; rw [PiLp.smul_apply, pull_ap, pull_ap, smul_eq_mul]; split_ifs <;> ring
lemma pull_cont : Continuous pull := by
  have h : Continuous fun d : Fin 3 → ℝ => fun ij : Fin 3 × Fin 3 => (if ij.1 = 0 then d ij.2 else 0) + (if ij.2 = 0 then d ij.1 else 0) - (if ij.1 = ij.2 then 2 / 3 * d 0 else 0) := by
    refine continuous_pi fun ij => ?_
    split_ifs <;> fun_prop
  exact (PiLp.continuous_toLp 2 (fun _ : Fin 3 × Fin 3 => ℝ)).comp h

lemma comp_diff {f F F' : ℝ → ℝ} {l u : ℝ} (hf : f ∈ loops) (h : ∀ x, f x ∈ Icc l u) (hF : ∀ t ∈ Icc l u, HasDerivAt F (F' t) t) (x : ℝ) : HasDerivAt (fun x => F (f x)) (F' (f x) * deriv f x) x :=
  (hF _ (h x)).comp x (hf.1.differentiable one_ne_zero x).hasDerivAt

noncomputable def strn : fields →ₗ[ℝ] (ℝ → Ten) :=
    { toFun := fun X x => pull fun i => deriv (fun x => (X : ℝ → Vec) x i) x
      map_add' := fun X Y => by
        funext x
        have h : ∀ i, deriv (fun x => ((X + Y : fields) : ℝ → Vec) x i) x = deriv (fun x => (X : ℝ → Vec) x i) x + deriv (fun x => (Y : ℝ → Vec) x i) x := fun i =>
          deriv_add ((X.2 i).1.differentiable one_ne_zero x) ((Y.2 i).1.differentiable one_ne_zero x)
        show pull (fun i => deriv (fun x => ((X + Y : fields) : ℝ → Vec) x i) x) = pull _ + pull _
        rw [funext h, pull_add]
      map_smul' := fun c X => by
        funext x
        have h : ∀ i, deriv (fun x => ((c • X : fields) : ℝ → Vec) x i) x = c * deriv (fun x => (X : ℝ → Vec) x i) x := fun i =>
          deriv_const_mul c ((X.2 i).1.differentiable one_ne_zero x)
        show pull (fun i => deriv (fun x => ((c • X : fields) : ℝ → Vec) x i) x) = c • pull _
        rw [funext h, pull_smul] }

lemma strn_meas (X : fields) : Measurable (strn X) := by
    have h : ∀ i, Measurable fun x => deriv (fun x => (X : ℝ → Vec) x i) x := fun i => ((X.2 i).1.continuous_deriv le_rfl).measurable
    have h2 : Measurable fun x => fun i => deriv (fun x => (X : ℝ → Vec) x i) x := measurable_pi_iff.2 h
    have h3 : Measurable pull := pull_cont.measurable
    exact h3.comp h2

lemma strn_ap (X : fields) (x : ℝ) : strn X x = pull fun i => deriv (fun x => (X : ℝ → Vec) x i) x := rfl

lemma strn_bdd (X : fields) : ∃ B, ∀ x, ‖strn X x‖ ≤ B := by
  have h : ∀ i : Fin 3, ∃ B, ∀ x, |deriv (fun x => (X : ℝ → Vec) x i) x| ≤ B := fun i => per_bdd ((X.2 i).1.continuous_deriv le_rfl) (der_per (X.2 i).2)
  choose B hB using h
  have k : IsCompact (Set.pi univ fun i : Fin 3 => Icc (-B i) (B i)) := isCompact_univ_pi fun i => isCompact_Icc
  obtain ⟨C, hC⟩ := k.exists_bound_of_continuousOn pull_cont.continuousOn
  refine ⟨C, fun x => ?_⟩
  rw [strn_ap]
  exact hC _ (Set.mem_univ_pi.2 fun i => abs_le.1 (hB i x))

noncomputable def box : Shape ℝ where
  toSlice := ring
  comp := fun f F F' l u h hF hc => by
    have d := comp_diff f.2 h hF
    have dd : deriv (fun x => F ((f : ℝ → ℝ) x)) = fun x => F' ((f : ℝ → ℝ) x) * deriv (f : ℝ → ℝ) x := funext fun x => (d x).deriv
    refine ⟨⟨fun x => F ((f : ℝ → ℝ) x), ?_, fun x => ?_⟩, fun x => rfl, fun x => ?_⟩
    · rw [contDiff_one_iff_deriv, dd]
      exact ⟨fun x => (d x).differentiableAt, (hc.comp_continuous f.2.1.continuous h).mul (f.2.1.continuous_deriv le_rfl)⟩
    · show F ((f : ℝ → ℝ) (x + 1)) = _; rw [f.2.2]
    · show deriv (fun x => F ((f : ℝ → ℝ) x)) x • ax = F' ((f : ℝ → ℝ) x) • (deriv (f : ℝ → ℝ) x • ax)
      rw [dd, smul_smul]
  Vf := fields
  strain := strn
  smeas := strn_meas
  sbdd := strn_bdd
  R := fun _ => 0
  Rmeas := measurable_const
  Rbdd := ⟨0, fun _ => by simp⟩

lemma box_even : EvenBox box where
  vol := rfl
  fn := fun _ => Iff.rfl
  grad := fun _ _ => rfl
  vf := fun _ => Iff.rfl
  strain := fun _ _ _ _ => rfl
  R := fun _ => rfl
lemma side_ne : (side : Measure ℝ) ≠ 0 := fun h => by have := side_one; rw [h] at this; simp at this
lemma side_int (c : ℝ) : ∫ _, c ∂side = c := by rw [integral_const, side_one]; simp
lemma never {c d : Vec} (h : c ≠ d) : ¬ ∀ᵐ _ ∂side, c = d := fun e => h (by
  have : ∃ _ : ℝ, c = d := by
    have : NeZero side := ⟨side_ne⟩
    exact e.exists
  exact this.choose_spec)
lemma never' {c d : ℝ} (h : c ≠ d) : ¬ ∀ᵐ _ ∂side, c = d := fun e => h (by
  have : ∃ _ : ℝ, c = d := by
    have : NeZero side := ⟨side_ne⟩
    exact e.exists
  exact this.choose_spec)

/-- no slope is left when a slope is summed around -/
lemma around (f : loops) : ∫ x, deriv (f : ℝ → ℝ) x ∂side = 0 := by
  have h := intervalIntegral.integral_deriv_eq_sub (a := (0 : ℝ)) (b := 1) (f := (f : ℝ → ℝ)) (fun x _ => f.2.1.differentiable one_ne_zero x) ((f.2.1.continuous_deriv le_rfl).intervalIntegrable _ _)
  have p := f.2.2 0
  rw [zero_add] at p
  rw [p, sub_self, intervalIntegral.integral_of_le zero_le_one] at h; exact h

/-! ### even states: size c everywhere, even bending be, K kinds of dust with n each, one push and one flux everywhere -/

noncomputable def dust (be : ℝ) (hb : 0 ≤ be) (K : ℕ) (n : ℝ) (hn : 0 ≤ n) : Given box K where
  be := be
  sig := fun _ => 0
  J := fun _ => 0
  s := fun _ => 0
  qa := 0
  n := fun _ _ => n
  m := fun _ => 1
  p := fun _ _ => 0
  hbe := hb
  hs := fun _ => le_rfl
  hq := le_rfl
  hn := fun _ _ => hn
  hm := fun _ => zero_le_one
  hp := fun _ _ => le_rfl
  sigm := measurable_const
  sm := measurable_const
  nm := fun _ => measurable_const
  pm := fun _ => measurable_const
  bdd := ⟨n, fun _ => ⟨by simpa using hn, hn, fun _ => ⟨le_rfl, hn⟩⟩⟩

lemma dust_rho {be : ℝ} (hb : 0 ≤ be) {K : ℕ} {n : ℝ} (hn : 0 ≤ n) (c x : ℝ) : (dust be hb K n hn).rho c x = K * (n / c ^ 6) := by
  show ∑ _ : Fin K, n / c ^ 6 * √(1 ^ 2 + 0 ^ 2 / c ^ 4) = _
  simp
lemma dust_str {be : ℝ} (hb : 0 ≤ be) {K : ℕ} {n : ℝ} (hn : 0 ≤ n) (c x : ℝ) : (dust be hb K n hn).str c x = 0 := by
  show ∑ _ : Fin K, n / c ^ 6 * (0 ^ 2 / c ^ 4 / √(1 ^ 2 + 0 ^ 2 / c ^ 4)) = _
  simp

noncomputable def cst (c : ℝ) : box.Fn := algebraMap ℝ box.Fn c
lemma cst_ap (c x : ℝ) : (cst c : ℝ → ℝ) x = c := rfl
lemma cst_room (c : ℝ) : room box (cst c) = c ^ 6 := side_int (c ^ 6)
lemma law0 (r : Rule) (v : ℝ) : r.law (0 / v) = r.law 0 := by rw [zero_div]

noncomputable def evenHeld (r : Rule) {be : ℝ} (hb : 0 ≤ be) {K : ℕ} {n : ℝ} (hn : 0 ≤ n) (c : ℝ) (hc : 0 < c) (F P : Vec) (hf : (r.law 0).Fits F ((c ^ 4)⁻¹ • P))
    (he : be * c ^ 5 - (4 * r.a ^ 2 * (‖(c ^ 4)⁻¹ • P‖ * ‖F‖ - (r.law 0).wt ‖F‖) + 2 * (K * (n / c ^ 6))) * c ^ 5 = 0) : Held box r (dust be hb K n hn) where
  phi := cst c
  X := 0
  F := fun _ => F
  P := fun _ => P
  low := ⟨c, hc, fun _ => le_rfl⟩
  mF := measurable_const
  mP := measurable_const
  bF := ⟨‖F‖, fun _ => le_rfl⟩
  fits := fun x => by show (r.law (0 / _)).Fits F ((c ^ 4)⁻¹ • P); rw [law0]; exact hf
  momentum := fun Z => by
    have : ∀ x, ⟪(dust be hb K n hn).sig x + box.strain 0 x, box.strain Z x⟫ = 0 := fun x => by
      rw [map_zero]; show ⟪(0 : Ten) + 0, _⟫ = 0; rw [add_zero, inner_zero_left]
    simp only [this]
    have : ∀ x, ⟪(dust be hb K n hn).J x, (Z : ℝ → Vec) x⟫ = 0 := fun x => inner_zero_left _
    simp only [this, integral_zero, mul_zero]
  gauss := fun f => by
    have e : ∀ x, ⟪P, box.grad f x⟫ = ⟪P, ax⟫ * deriv (f : ℝ → ℝ) x := fun x => by
      show ⟪P, deriv (f : ℝ → ℝ) x • ax⟫ = _; rw [real_inner_smul_right, mul_comm]
    have s0 : ∀ x, (dust be hb K n hn).s x = 0 := fun x => rfl
    simp only [e, s0, integral_zero, zero_div, zero_mul, sub_zero, neg_zero]
    rw [integral_const_mul]
    exact mul_eq_zero_of_right _ (around f)
  energy := fun f => by
    have g0 : ∀ x, box.grad (cst c) x = 0 := fun x => box.grad_const c x
    simp only [g0, inner_zero_left, integral_zero, mul_zero, zero_add]
    have : ∀ x, (box.R x * (cst c : ℝ → ℝ) x - ‖(dust be hb K n hn).sig x + box.strain 0 x‖ ^ 2 / (cst c : ℝ → ℝ) x ^ 7 + (dust be hb K n hn).be * (cst c : ℝ → ℝ) x ^ 5
        - (4 * r.a ^ 2 * (‖((cst c : ℝ → ℝ) x ^ 4)⁻¹ • P‖ * ‖F‖ - (r.law ((dust be hb K n hn).qa / room box (cst c))).wt ‖F‖) + 2 * (dust be hb K n hn).rho ((cst c : ℝ → ℝ) x) x) * (cst c : ℝ → ℝ) x ^ 5) * (f : ℝ → ℝ) x = 0 := fun x => by
      rw [map_zero, dust_rho, cst_ap]
      show (0 * c - ‖(0 : Ten) + 0‖ ^ 2 / c ^ 7 + be * c ^ 5 - (4 * r.a ^ 2 * (‖(c ^ 4)⁻¹ • P‖ * ‖F‖ - (r.law (0 / room box (cst c))).wt ‖F‖) + 2 * (K * (n / c ^ 6))) * c ^ 5) * _ = 0
      rw [law0, add_zero, norm_zero, zero_pow two_ne_zero, zero_div, zero_mul, sub_zero, zero_add, he, zero_mul]
    simp only [this, integral_zero]

noncomputable def evenState (r : Rule) {be : ℝ} (hb : 0 ≤ be) {K : ℕ} {n : ℝ} (hn : 0 ≤ n) (c : ℝ) (hc : 0 < c) (P : Vec) (hP : ‖(c ^ 4)⁻¹ • P‖ ≤ (r.law 0).D0) (he : be * c ^ 5 - 2 * (K * (n / c ^ 6)) * c ^ 5 = 0) : State box r (dust be hb K n hn) where
  toHeld := evenHeld r hb hn c hc 0 P (Or.inl ⟨rfl, hP⟩) (by rw [norm_zero, wt_zero, mul_zero, sub_zero, mul_zero, zero_add]; exact he)
  N := 1
  Y := 0
  c1 := be + K * (n / c ^ 6)
  slope := fun x => by rw [map_zero]; show (0 : Vec) = _ • (0 : Vec); rw [smul_zero]
  clock := fun f => by
    have g0 : ∀ x, box.grad 1 x = 0 := fun x => box.grad_one x
    simp only [g0, inner_zero_left, mul_zero, integral_zero, zero_add]
    rw [← integral_const_mul]
    refine integral_congr_ae (ae_of_all _ fun x => ?_)
    show (cst c : ℝ → ℝ) x ^ 6 * ((2 * ‖(dust be hb K n hn).sig x + box.strain 0 x‖ ^ 2 / (cst c : ℝ → ℝ) x ^ 12 + (dust be hb K n hn).be + (dust be hb K n hn).rho ((cst c : ℝ → ℝ) x) x + (dust be hb K n hn).str ((cst c : ℝ → ℝ) x) x
      + 4 * r.a ^ 2 * (r.law ((dust be hb K n hn).qa / room box (cst c))).wt ‖(0 : Vec)‖) * 1 + 6 * r.a * _ * 0) * (f : ℝ → ℝ) x = (be + K * (n / c ^ 6)) * ((cst c : ℝ → ℝ) x ^ 6 * (f : ℝ → ℝ) x)
    have z1 : ‖(dust be hb K n hn).sig x + box.strain 0 x‖ = 0 := by rw [map_zero]; show ‖(0 : Ten) + 0‖ = 0; rw [add_zero, norm_zero]
    have z2 : (r.law ((dust be hb K n hn).qa / room box (cst c))).wt ‖(0 : Vec)‖ = 0 := by rw [norm_zero, wt_zero]
    rw [z1, z2, dust_rho, dust_str, cst_ap]
    show c ^ 6 * ((2 * 0 ^ 2 / c ^ 12 + be + K * (n / c ^ 6) + 0 + 4 * r.a ^ 2 * 0) * 1 + 6 * r.a * _ * 0) * _ = _
    ring

lemma even_mean (r : Rule) {be : ℝ} (hb : 0 ≤ be) {K : ℕ} {n : ℝ} (hn : 0 ≤ n) (P : Vec) (hP) (he) : (evenState r hb (K := K) hn 1 one_pos P hP he).mean = K * n := by
  show (∫ x, (cst 1 : ℝ → ℝ) x ^ 6 * (dust be hb K n hn).rho ((cst 1 : ℝ → ℝ) x) x ∂side) / room box (cst 1) = _
  simp only [cst_room, dust_rho, cst_ap]
  rw [side_int]; norm_num

lemma even_calm (r : Rule) {be : ℝ} (hb : 0 ≤ be) {K : ℕ} {n : ℝ} (hn : 0 ≤ n) (c : ℝ) (hc) (P : Vec) (hP) (he) : (evenState r hb (K := K) hn c hc P hP he).Calm 1 1 0 :=
  ⟨fun _ => ⟨le_rfl, le_rfl⟩, 0, fun _ => ⟨le_rfl, by show (0 : ℝ) ≤ 0 + 0; norm_num⟩⟩

/-- a rule to try things with: nothing about it changes with the charge -/
noncomputable def rule1 : Rule := ⟨1, 1, fun _ => 1, one_pos, one_pos, le_rfl, fun _ _ => one_pos⟩
lemma rule1_slow : rule1.Slow 0 := ⟨le_rfl, fun μ μ' _ _ => by show ((1 : ℝ) - 1) * μ ≤ 0 * (μ' - μ) * 1; norm_num⟩

theorem f1 : ¬ F1 := fun h => by
  have n0 : (0 : ℝ) ≤ 0 := le_rfl
  let X := evenState rule1 n0 (K := 0) n0 1 one_pos 0 (by rw [smul_zero, norm_zero]; exact zero_le_one) (by norm_num)
  let Z := evenState rule1 n0 (K := 0) n0 2 two_pos 0 (by rw [smul_zero, norm_zero]; exact zero_le_one) (by norm_num)
  have m0 : X.mean = 0 := by simp only [X, even_mean]; norm_num
  have be0 : (dust 0 n0 0 0 n0).be = 0 := rfl
  have := h ℝ box rule1 (dust 0 n0 0 0 n0) X Z 1 1 0 4 0 side_ne one_pos le_rfl rule1_slow (even_calm _ _ _ _ _ _ _ _) (even_calm _ _ _ _ _ _ _ _)
    (fun x => by show (2 : ℝ) ^ 2 ≤ 4 * 1 ^ 2 ∧ (1 : ℝ) ^ 2 ≤ 4 * 2 ^ 2; norm_num) (by norm_num) (by rw [m0]; norm_num)
  exact never' (c := 1) (d := 2) (by norm_num) this

theorem g1 : ¬ G1 := fun h => by
  have n0 : (0 : ℝ) ≤ 1 := zero_le_one
  have ax0 : ax ≠ 0 := norm_ne_zero_iff.1 (by rw [ax_norm]; exact one_ne_zero)
  let X := evenState rule1 zero_le_two (K := 1) n0 1 one_pos 0 (by rw [smul_zero, norm_zero]; exact zero_le_one) (by norm_num)
  let Z := evenState rule1 zero_le_two (K := 1) n0 1 one_pos ax (by rw [norm_smul, ax_norm]; show ‖((1 : ℝ) ^ 4)⁻¹‖ * 1 ≤ 1; norm_num) (by norm_num)
  have mX : Mild X 1 1 0 1 0 := ⟨by norm_num, by simp only [X, even_mean]; norm_num⟩
  have mZ : Mild Z 1 1 0 1 0 := ⟨by norm_num, by simp only [Z, even_mean]; norm_num⟩
  have := h box rule1 (dust 2 zero_le_two 1 1 n0) X Z 1 1 0 1 0 box_even one_pos le_rfl rule1_slow (even_calm _ _ _ _ _ _ _ _) (even_calm _ _ _ _ _ _ _ _)
    (fun x => by show (1 : ℝ) ^ 2 ≤ 1 * 1 ^ 2 ∧ (1 : ℝ) ^ 2 ≤ 1 * 1 ^ 2; norm_num) mX mZ
  exact never (c := 0) (d := ax) ax0.symm this

theorem g2 : ¬ G2 := fun h => by
  set L := rule1.law 0 with hL
  have ax0 : ax ≠ 0 := norm_ne_zero_iff.1 (by rw [ax_norm]; exact one_ne_zero)
  let D := L.disp 1
  have D0 : 0 < D := disp_pos L zero_le_one
  have fz : L.Fits ax (D • ax) := Or.inr ⟨ax0, by rw [ax_norm, div_one]⟩
  -- the ring of flux has energy
  have en : 0 < D - L.wt 1 := by
    have l := disp_mono (L := L) (e := 1) (f := 1 / 2) (by norm_num) (by norm_num)
    have w2 := wt_sub_le L (e := 1 / 2) (f := 1) (by norm_num) (by norm_num)
    have w3 := wt_sub_le L (e := 0) (f := 1 / 2) le_rfl (by norm_num)
    rw [wt_zero, sub_zero, sub_zero] at w3
    have e1 : L.eps = 1 := rfl
    rw [e1] at l
    simp only [D]; linarith
  let n := 128 / 63 * (D - L.wt 1)
  have n0 : 0 < n := by simp only [n]; positivity
  have b0 : 0 ≤ 2 * n := by positivity
  let X := evenState rule1 b0 (K := 1) n0.le 1 one_pos 0 (by rw [smul_zero, norm_zero]; exact zero_le_one) (by push_cast; ring)
  have back : ((2 : ℝ) ^ 4)⁻¹ • ((16 * D) • ax) = D • ax := by rw [smul_smul]; congr 1; ring
  let Z := evenHeld rule1 b0 (K := 1) n0.le 2 two_pos ax ((16 * D) • ax) (by rw [back]; exact fz) (by
    rw [back, norm_smul, ax_norm, Real.norm_eq_abs, abs_of_pos D0, ← hL]
    show 2 * n * 2 ^ 5 - (4 * (1 : ℝ) ^ 2 * (D * 1 * 1 - L.wt 1) + 2 * (((1 : ℕ) : ℝ) * (n / 2 ^ 6))) * 2 ^ 5 = 0
    simp only [n]; push_cast; ring)
  have mX : Mild X 1 1 0 4 0 := ⟨by norm_num, by simp only [X, even_mean]; norm_num; exact n0⟩
  have := h box rule1 (dust (2 * n) b0 1 n n0.le) X Z 1 1 0 4 0 box_even one_pos le_rfl rule1_slow (even_calm _ _ _ _ _ _ _ _)
    (fun x => by show (2 : ℝ) ^ 2 ≤ 4 * 1 ^ 2 ∧ (1 : ℝ) ^ 2 ≤ 4 * 2 ^ 2; norm_num) mX
  exact never' (c := 1) (d := 2) (by norm_num) this

lemma EvenBox.ne {S : Shape ℝ} (h : EvenBox S) : S.vol ≠ 0 := by rw [h.vol]; exact side_ne

/-- what is false on the even box is false -/
theorem f2 : ¬ F2 := fun h => g1 fun S r G X Z m M y q tau e => h ℝ S r G X Z m M y q tau e.ne
theorem f3 : ¬ F3 := fun h => g2 fun S r G X Z m M y q tau e => h ℝ S r G X Z m M y q tau e.ne

end OWH16
