import OWH16_Some
import OWH15_Push
/-! OWH16, proofs, part 9: a state with a push on the even box meets all the conditions (A4, W7). Information only; adopts nothing; kappa = 1/2 and 5.41 are FITTED; footings never pooled. -/
open MeasureTheory Set
open scoped RealInnerProductSpace
namespace OWH16
open OWH15

/-- a table that a wave along the axis can have: one side out, the other in. What a vector field strains does not see it -/
noncomputable def cross : Ten := WithLp.toLp 2 fun ij : Fin 3 × Fin 3 => if ij = (1, 1) then 1 else if ij = (2, 2) then -1 else 0
lemma cross_norm : ‖cross‖ ^ 2 = 2 := by
  rw [EuclideanSpace.norm_sq_eq, Fintype.sum_prod_type]
  simp [cross, Fin.sum_univ_three, Prod.ext_iff]; norm_num
lemma cross_pull (d : Fin 3 → ℝ) : ⟪cross, pull d⟫ = 0 := by
  rw [PiLp.inner_apply, Fintype.sum_prod_type]
  simp [cross, pull_ap, Fin.sum_univ_three, Prod.ext_iff]

lemma cross_strn (Z : fields) (x : ℝ) : ⟪cross, strn Z x⟫ = 0 := by rw [strn_ap, cross_pull]

theorem a4 : A4 := by
  intro r q tau qa hs hq hqa
  set L := r.law qa with hL
  have hD := L.hD
  have he := L.he
  -- the flux along the box
  let p : ℝ → ℝ := fun x => L.D0 * th x + L.eps * (L.D0 * ph x)
  have ps : ContDiff ℝ 1 p := (contDiff_const.mul th_smooth).add (contDiff_const.mul (contDiff_const.mul ph_smooth))
  have pp : ∀ x, p (x + 1) = p x := fun x => by simp only [p, th_per, ph_per]
  have pd := ps.continuous_deriv le_rfl
  obtain ⟨B, hB⟩ := per_bdd pd (der_per pp)
  obtain ⟨B1, hB1⟩ := per_bdd po_smooth.continuous po_per
  have B0 : 0 ≤ B := (abs_nonneg _).trans (hB 0)
  have B10 : 0 ≤ B1 := (abs_nonneg _).trans (hB1 0)
  let nu := B + 1
  have nu0 : 0 < nu := by simp only [nu]; linarith
  let F : ℝ → Vec := fun x => (L.D0 * ph x) • ax
  have nF : ∀ x, ‖F x‖ = L.D0 * |ph x| := fun x => by simp only [F]; rw [norm_smul, ax_norm, mul_one, Real.norm_eq_abs, abs_mul, abs_of_pos hD]
  have nFle : ∀ x, ‖F x‖ ≤ L.D0 := fun x => by rw [nF]; nlinarith [ph_abs x]
  have gF : GoodV F := ⟨(ph_smooth.continuous.measurable.const_mul _).smul_const ax, L.D0, nFle⟩
  have gW : Good fun x => L.wt ‖F x‖ := good_wt gF
  obtain ⟨Kw, hKw⟩ := gW.2
  have Kw0 : 0 ≤ Kw := (abs_nonneg _).trans (hKw 0)
  have dF : ∀ x, L.disp ‖F x‖ = L.D0 + L.eps * ‖F x‖ := fun x => by
    have : ‖F x‖ / (1 + ‖F x‖) ≤ L.D0 := (div_le_self (norm_nonneg _) (by linarith [norm_nonneg (F x)])).trans (nFle x)
    rw [Law.disp, max_eq_left this]
  have gP : GoodV fun x => p x • ax := by
    obtain ⟨C, hC⟩ := per_bdd ps.continuous pp
    exact ⟨ps.continuous.measurable.smul_const ax, C, fun x => by rw [norm_smul, ax_norm, mul_one]; exact hC x⟩
  have k0 : 0 ≤ toll q tau := by rw [toll]; have := hs.1; positivity
  -- the box is made weak enough
  obtain ⟨a, a0, s1, s2⟩ : ∃ a : ℝ, 0 < a ∧ 64 * (2 * (a * L.D0 * B1)) ^ 2 * q ^ 2 * toll q tau < 1 ∧
      (6 + 8 * toll q tau) * (a * nu * (2 * (a * L.D0 * B1))) + 64 * a ^ 2 * (2 * (a * L.D0 * B1)) ^ 2 * q ^ 2 * toll q tau ^ 2 * L.D0 ^ 2 < 1 := by
    have c1 : Continuous fun a : ℝ => 64 * (2 * (a * L.D0 * B1)) ^ 2 * q ^ 2 * toll q tau := by fun_prop
    have c2 : Continuous fun a : ℝ => (6 + 8 * toll q tau) * (a * nu * (2 * (a * L.D0 * B1))) + 64 * a ^ 2 * (2 * (a * L.D0 * B1)) ^ 2 * q ^ 2 * toll q tau ^ 2 * L.D0 ^ 2 := by fun_prop
    have e1 := (c1.tendsto 0).eventually_lt_const (show 64 * (2 * (0 * L.D0 * B1)) ^ 2 * q ^ 2 * toll q tau < 1 by simp)
    have e2 := (c2.tendsto 0).eventually_lt_const (show (6 + 8 * toll q tau) * (0 * nu * (2 * (0 * L.D0 * B1))) + 64 * 0 ^ 2 * (2 * (0 * L.D0 * B1)) ^ 2 * q ^ 2 * toll q tau ^ 2 * L.D0 ^ 2 < 1 by simp)
    have e3 := (e1.and e2).filter_mono (nhdsWithin_le_nhds (s := Ioi 0))
    obtain ⟨a, ⟨h1, h2⟩, h3⟩ := (e3.and self_mem_nhdsWithin).exists
    exact ⟨a, h3, h1, h2⟩
  let r' : Rule := { r with a := a, ha := a0 }
  have lw : r'.law (qa / 1) = L := by rw [div_one]; rfl
  -- potential, matter, curvature
  let Y : loops := (a * L.D0) • poF
  have Yx : ∀ x, (Y : ℝ → ℝ) x = a * L.D0 * po x := fun x => rfl
  have gY : Good (Y : ℝ → ℝ) := ring.good Y
  have gdp : Good fun x => deriv p x := ⟨pd.measurable, B, hB⟩
  have sg : Good fun x => nu + deriv p x := (Good.const nu).add gdp
  have s0 : ∀ x, 0 < nu + deriv p x := fun x => by have := (abs_le.1 (hB x)).1; simp only [nu]; linarith
  let S : Shape ℝ := box
  -- the push's energy, and what energy and clock leave for the bending and for matter
  let en : ℝ → ℝ := fun x => ‖p x • ax‖ * ‖F x‖ - L.wt ‖F x‖
  have gen : Good en := by have h1 := gP.norm; have h2 := gF.norm; simp only [en]; good
  let h : ℝ → ℝ := fun x => 2 * a ^ 2 * en x - 4 * a ^ 2 * L.wt ‖F x‖ - 6 * a * nu * (Y : ℝ → ℝ) x
  have gh : Good h := by simp only [h]; good
  obtain ⟨Bh, hBh⟩ := gh.2
  obtain ⟨Be, hBe⟩ := gen.2
  obtain ⟨Bs, hBs⟩ := sg.2
  have Bh0 : 0 ≤ Bh := (abs_nonneg _).trans (hBh 0)
  have Be0 : 0 ≤ Be := (abs_nonneg _).trans (hBe 0)
  have Bs0 : 0 ≤ Bs := (abs_nonneg _).trans (hBs 0)
  let A : ℝ → ℝ := fun x => 2 / 3 * (Bh + 1 + h x)
  have gA' : Good A := by simp only [A]; good
  have A0 : ∀ x, 0 < A x := fun x => by have := (abs_le.1 (hBh x)).1; simp only [A]; linarith
  let be := 2 + 4 * a * Bs + 2 / 3 * (2 * Bh + 1) + 4 * a ^ 2 * Be
  have be0 : 0 < be := by simp only [be]; positivity
  let c1 := 3 / 2 * be + Bh + 1
  let n : ℝ → ℝ := fun x => (be - A x - 4 * a ^ 2 * en x) / 2
  have gn' : Good n := by
    have e : n = fun x => (be - A x - 4 * a ^ 2 * en x) * (1 / 2) := by funext x; simp only [n]; ring
    rw [e]; good
  have n2 : ∀ x, 1 + 2 * a * Bs ≤ n x := fun x => by
    have h1 := (abs_le.1 (hBh x)).2
    have h2 := mul_le_mul_of_nonneg_left (abs_le.1 (hBe x)).2 (show 0 ≤ 4 * a ^ 2 by positivity)
    simp only [n, A, be]; linarith
  have n1 : ∀ x, 1 ≤ n x := fun x => by have := n2 x; have : 0 ≤ 2 * a * Bs := by positivity
                                        linarith
  let b : ℝ → ℝ := fun x => √(A x / 2)
  have gb : Good b := by
    have e : (fun x => A x / 2) = fun x => A x * (1 / 2) := by funext x; ring
    exact good_sqrt (by rw [e]; good)
  have bb : ∀ x, b x ^ 2 = A x / 2 := fun x => Real.sq_sqrt (by have := A0 x; positivity)
  have b1 : ∀ x, 0 < b x := fun x => Real.sqrt_pos.2 (by have := A0 x; positivity)
  obtain ⟨Bn, hBn⟩ := gn'.2
  obtain ⟨Bb, hBb⟩ := gb.2
  let G : Given S 1 :=
    { be := be, sig := fun x => b x • cross, J := fun _ => 0, s := fun x => nu + deriv p x, qa := qa, n := fun _ => n, m := fun _ => 1, p := fun _ _ => 0
      hbe := be0.le, hs := fun x => (s0 x).le, hq := hqa, hn := fun _ x => zero_le_one.trans (n1 x), hm := fun _ => zero_le_one, hp := fun _ _ => le_rfl
      sigm := gb.1.smul_const cross, sm := sg.1, nm := fun _ => gn'.1, pm := fun _ => measurable_const
      bdd := ⟨Bs + Bn + Bb * ‖cross‖, fun x => by
        have h1 := (abs_nonneg _).trans (hBs x); have h2 := (abs_nonneg _).trans (hBn x)
        have h3 := (le_abs_self _).trans (hBs x); have h4 := (le_abs_self _).trans (hBn x)
        have h5 : ‖b x • cross‖ ≤ Bb * ‖cross‖ := by rw [norm_smul]; exact mul_le_mul_of_nonneg_right (hBb x) (norm_nonneg _)
        have h6 := (norm_nonneg _).trans h5
        exact ⟨by linarith, by linarith, fun _ => ⟨by linarith, by linarith⟩⟩⟩ }
  have rh : ∀ x, G.rho 1 x = n x := fun x => by
    show ∑ _ : Fin 1, n x / 1 ^ 6 * √(1 ^ 2 + 0 ^ 2 / 1 ^ 4) = _; simp
  have st : ∀ x, G.str 1 x = 0 := fun x => by
    show ∑ _ : Fin 1, n x / 1 ^ 6 * (0 ^ 2 / 1 ^ 4 / √(1 ^ 2 + 0 ^ 2 / 1 ^ 4)) = _; simp
  have one : ∀ x, ((1 : loops) : ℝ → ℝ) x = 1 := fun x => rfl
  have ro : room S ((1 : loops) : ℝ → ℝ) = 1 := by
    show ∫ x, ((1 : loops) : ℝ → ℝ) x ^ 6 ∂side = 1
    simp only [one, one_pow]; exact side_int 1
  have si : ∫ x, (nu + deriv p x) ∂side = nu := by
    rw [integral_add (Good.const nu).int gdp.int, side_int]
    have := around ⟨p, ps, pp⟩
    rw [this, add_zero]
  have g1 : ∀ x, S.grad 1 x = 0 := fun x => S.grad_one x
  have fr : ∀ x, ‖G.sig x + S.strain 0 x‖ ^ 2 = A x := fun x => by
    rw [map_zero]; show ‖b x • cross + 0‖ ^ 2 = _
    rw [add_zero, norm_smul, mul_pow, cross_norm, Real.norm_eq_abs, sq_abs, bb]; ring
  let X : State S r' G :=
    { phi := (1 : loops), X := 0, F := F, P := fun x => p x • ax, N := (1 : loops), Y := Y, c1 := c1
      low := ⟨1, one_pos, fun _ => le_rfl⟩
      mF := gF.1, mP := gP.1, bF := gF.2
      fits := fun x => by
        show (r'.law (qa / room S ((1 : loops) : ℝ → ℝ))).Fits (F x) (((1 : ℝ) ^ 4)⁻¹ • (p x • ax))
        rw [ro, lw, one_pow, inv_one, one_smul]
        rcases eq_or_ne (ph x) 0 with z | z
        · refine Or.inl ⟨by simp only [F, z, mul_zero, zero_smul], ?_⟩
          rw [norm_smul, ax_norm, mul_one, Real.norm_eq_abs]; simp only [p, z, mul_zero, add_zero]
          rw [abs_mul, abs_of_pos hD]; nlinarith [th_abs x]
        · have n0 : 0 < |ph x| := abs_pos.2 z
          refine Or.inr ⟨?_, ?_⟩
          · rw [← norm_ne_zero_iff, nF]; positivity
          · rw [dF, nF]; simp only [F, p]; rw [smul_smul]; congr 1
            have := th_ph x z
            field_simp
            nlinarith
      momentum := fun Z => by
        have h1 : ∀ x, ⟪G.sig x + S.strain 0 x, S.strain Z x⟫ = 0 := fun x => by
          rw [map_zero]; show ⟪b x • cross + 0, strn Z x⟫ = 0; rw [add_zero, real_inner_smul_left]; exact mul_eq_zero_of_right _ (cross_strn Z x)
        have h2 : ∀ x, ⟪G.J x, (Z : ℝ → Vec) x⟫ = 0 := fun x => inner_zero_left _
        simp only [h1, h2, integral_zero, mul_zero]
      gauss := fun f => by
        have hd := f.2.1.continuous_deriv le_rfl
        have e : ∀ x, ⟪p x • ax, S.grad f x⟫ = p x * deriv (f : ℝ → ℝ) x := fun x => by
          show ⟪p x • ax, deriv (f : ℝ → ℝ) x • ax⟫ = _
          rw [real_inner_smul_left, real_inner_smul_right, real_inner_self_eq_norm_sq, ax_norm]; ring
        have e' : ∀ x, (nu + deriv p x - (∫ z, (nu + deriv p z) ∂side) / room S ((1 : loops) : ℝ → ℝ) * ((1 : loops) : ℝ → ℝ) x ^ 6) * (f : ℝ → ℝ) x = deriv p x * (f : ℝ → ℝ) x := fun x => by rw [si, ro, one]; ring
        show ∫ x, ⟪p x • ax, S.grad f x⟫ ∂side = -∫ x, (nu + deriv p x - (∫ z, (nu + deriv p z) ∂side) / room S ((1 : loops) : ℝ → ℝ) * ((1 : loops) : ℝ → ℝ) x ^ 6) * (f : ℝ → ℝ) x ∂side
        simp only [e, e']
        have q := intervalIntegral.integral_mul_deriv_eq_deriv_mul (a := (0 : ℝ)) (b := 1) (u := p) (v := (f : ℝ → ℝ)) (u' := deriv p) (v' := deriv (f : ℝ → ℝ))
          (fun x _ => (ps.differentiable one_ne_zero x).hasDerivAt) (fun x _ => (f.2.1.differentiable one_ne_zero x).hasDerivAt) (pd.intervalIntegrable _ _) (hd.intervalIntegrable _ _)
        have r1 := pp 0
        have r2 := f.2.2 0
        rw [zero_add] at r1 r2
        rw [r1, r2, sub_self, zero_sub, intervalIntegral.integral_of_le zero_le_one, intervalIntegral.integral_of_le zero_le_one] at q
        exact q
      energy := fun f => by
        have h1 : ∀ x, ⟪S.grad (1 : loops) x, S.grad f x⟫ = 0 := fun x => by rw [show S.grad (1 : loops) x = 0 from g1 x, inner_zero_left]
        have h2 : ∀ x, (S.R x * ((1 : loops) : ℝ → ℝ) x - ‖G.sig x + S.strain 0 x‖ ^ 2 / ((1 : loops) : ℝ → ℝ) x ^ 7 + G.be * ((1 : loops) : ℝ → ℝ) x ^ 5
            - (4 * r'.a ^ 2 * (‖(((1 : loops) : ℝ → ℝ) x ^ 4)⁻¹ • (p x • ax)‖ * ‖F x‖ - (r'.law (G.qa / room S ((1 : loops) : ℝ → ℝ))).wt ‖F x‖) + 2 * G.rho (((1 : loops) : ℝ → ℝ) x) x) * ((1 : loops) : ℝ → ℝ) x ^ 5) * (f : ℝ → ℝ) x = 0 := fun x => by
          rw [fr, one, rh]
          show (0 * 1 - A x / 1 ^ 7 + be * 1 ^ 5 - (4 * a ^ 2 * (‖((1 : ℝ) ^ 4)⁻¹ • (p x • ax)‖ * ‖F x‖ - (r'.law (qa / room S ((1 : loops) : ℝ → ℝ))).wt ‖F x‖) + 2 * n x) * 1 ^ 5) * (f : ℝ → ℝ) x = 0
          have v : ((1 : ℝ) ^ 4)⁻¹ • (p x • ax) = p x • ax := by rw [one_pow, inv_one, one_smul]
          rw [ro, lw, v]; simp only [n, en]; ring
        simp only [h1, h2, integral_zero, mul_zero, add_zero]
      slope := fun x => by
        show deriv ((a * L.D0) • po) x • ax = -(a * 1 * 1 ^ 2) • ((L.D0 * ph x) • ax)
        rw [deriv_const_smul _ (po_der x).differentiableAt, (po_der x).deriv, smul_smul, smul_eq_mul]; congr 1; ring
      clock := fun f => by
        have h1 : ∀ x, ((1 : loops) : ℝ → ℝ) x ^ 2 * ⟪S.grad (1 : loops) x, S.grad f x⟫ = 0 := fun x => by rw [show S.grad (1 : loops) x = 0 from g1 x, inner_zero_left, mul_zero]
        have hn : (∫ x, G.s x ∂S.vol) / room S ((1 : loops) : ℝ → ℝ) = nu := by rw [ro, div_one]; exact si
        have h2 : ∀ x, ((1 : loops) : ℝ → ℝ) x ^ 6 * ((2 * ‖G.sig x + S.strain 0 x‖ ^ 2 / ((1 : loops) : ℝ → ℝ) x ^ 12 + G.be + G.rho (((1 : loops) : ℝ → ℝ) x) x + G.str (((1 : loops) : ℝ → ℝ) x) x
            + 4 * r'.a ^ 2 * (r'.law (G.qa / room S ((1 : loops) : ℝ → ℝ))).wt ‖F x‖) * ((1 : loops) : ℝ → ℝ) x + 6 * r'.a * ((∫ x, G.s x ∂S.vol) / room S ((1 : loops) : ℝ → ℝ)) * (Y : ℝ → ℝ) x) * (f : ℝ → ℝ) x
            = c1 * (((1 : loops) : ℝ → ℝ) x ^ 6 * (f : ℝ → ℝ) x) := fun x => by
          rw [hn, fr, one, rh, st]
          show 1 ^ 6 * ((2 * A x / 1 ^ 12 + be + n x + 0 + 4 * a ^ 2 * (r'.law (qa / room S ((1 : loops) : ℝ → ℝ))).wt ‖F x‖) * 1 + 6 * a * nu * (Y : ℝ → ℝ) x) * (f : ℝ → ℝ) x = _
          rw [ro, lw]; simp only [n, A, h, c1]; ring
        show 2 * ∫ x, ((1 : loops) : ℝ → ℝ) x ^ 2 * ⟪S.grad (1 : loops) x, S.grad f x⟫ ∂S.vol + ∫ x, ((1 : loops) : ℝ → ℝ) x ^ 6 * ((2 * ‖G.sig x + S.strain 0 x‖ ^ 2 / ((1 : loops) : ℝ → ℝ) x ^ 12 + G.be + G.rho (((1 : loops) : ℝ → ℝ) x) x + G.str (((1 : loops) : ℝ → ℝ) x) x
            + 4 * r'.a ^ 2 * (r'.law (G.qa / room S ((1 : loops) : ℝ → ℝ))).wt ‖F x‖) * ((1 : loops) : ℝ → ℝ) x + 6 * r'.a * ((∫ x, G.s x ∂S.vol) / room S ((1 : loops) : ℝ → ℝ)) * (Y : ℝ → ℝ) x) * (f : ℝ → ℝ) x ∂S.vol = _
        simp only [h1, h2, integral_zero, mul_zero, zero_add, integral_const_mul] }
  have hnu : X.nu = nu := by show (∫ x, G.s x ∂S.vol) / room S ((1 : loops) : ℝ → ℝ) = nu; rw [ro, div_one]; exact si
  have hmean : 1 ≤ X.mean := by
    show 1 ≤ (∫ x, ((1 : loops) : ℝ → ℝ) x ^ 6 * G.rho (((1 : loops) : ℝ → ℝ) x) x ∂side) / room S ((1 : loops) : ℝ → ℝ)
    rw [ro, div_one]; simp only [one, rh, one_pow, one_mul]
    calc (1 : ℝ) = ∫ _, (1 : ℝ) ∂side := (side_int 1).symm
      _ ≤ _ := integral_mono (Good.const 1).int gn'.int n1
  have hlaw : X.law = L := by show r'.law (qa / room S ((1 : loops) : ℝ → ℝ)) = L; rw [ro]; exact lw
  refine ⟨S, r', G, X, 2 * (a * L.D0 * B1), box_even, rfl, rfl, rfl, be0, by positivity, ⟨fun x => ⟨le_rfl, le_rfl⟩, -(a * L.D0 * B1), fun x => ?_⟩, ⟨?_, ?_⟩, one, fun x => ⟨s0 x, ?_⟩, fun x => ⟨by rw [show X.X = 0 from rfl, map_zero]; rfl, fun z => ?_⟩, fun h => ?_⟩
  · have h := abs_le.1 (hB1 x)
    have p1 := mul_pos a0 hD
    show -(a * L.D0 * B1) ≤ a * L.D0 * po x ∧ a * L.D0 * po x ≤ -(a * L.D0 * B1) + 2 * (a * L.D0 * B1)
    constructor <;> nlinarith
  · rw [one_pow]; exact s1.le
  · rw [hnu, hlaw, sub_self, mul_zero, zero_add, div_one, one_mul]
    exact s2.trans_le hmean
  · rw [rh]
    have h1 := mul_le_mul_of_nonneg_left ((le_abs_self _).trans (hBs x)) (show 0 ≤ 2 * a by positivity)
    have h2 := n2 x
    show 2 * a * (nu + deriv p x) ≤ n x
    linarith
  · have h1 := fr x
    have h2 : G.sig x + S.strain 0 x = 0 := z
    rw [h2, norm_zero] at h1
    have := A0 x; norm_num at h1; linarith
  · exact side_no (t := 1 / 6) (by norm_num) (by norm_num) (p := fun x => F x = 0) h fun x hx z => by
      have n := nF x
      rw [z, norm_zero] at n
      have := abs_pos.2 (ph_pos hx); have := mul_pos hD this; linarith

/-- W7 follows -/
theorem w7 : W7 := fun r q tau hs hq => by
  obtain ⟨S, r', G, X, y, h1, h2, h3, -, -, h4, h5, h6, -, -, -, h7⟩ := a4 r q tau 0 hs hq le_rfl
  exact ⟨S, r', G, X, y, h2, h3, h1.ne, h4, h5, h6, h7⟩

end OWH16
