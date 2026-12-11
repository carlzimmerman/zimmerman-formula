import BHS1.Stationary

/-! BHS1 A7 MUTATE twin: each statement below is FALSE and must fail to compile (exit 1). The proofs are A7's
own, copied verbatim with only the mutated definition substituted.
(M-a) the flux J_b with the wrong sign, +gam F'(0) sqrt(-g) g^bc dP_c, in the chart identity.
(M-b) the combined first variation with the dP (piK) term dropped. -/

noncomputable section
namespace BHS1.A7.Mutate
open Real BHS1.A5 BHS1.A6 BHS1.A7

def DlineM (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (j k : Jet) : ℝ :=
  (-(1 / 2) * Sg j.G * ∑ m, ∑ n, gl j.G n m * k.G m n) * (mu ^ 2 * (j.Q - 1) ^ 2 / (2 * K) - W 0 - gam * F 0) +
    Sg j.G * (mu ^ 2 * (2 * (j.Q - 1) * (sK j k / (2 * j.Q))) / (2 * K) +
      ∑ a, ∑ b, j.G a b * k.P a * j.A b + j.lam * ∑ a, j.nu a * k.P a)

def JflM (gam dF0 : ℝ) (v : ℝ → ℝ) (δ : Var) (b : Fin 4) (y : X) : ℝ :=
  (gam * dF0) * ∑ c, sgcf v v v (y 1) (y 2) b c * δ.P c y

section line
variable (j k : Jet)
/-- **(a)** the combined-line first variation of the matter density at P = 0, dP = 0. -/
theorem mutB (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hW : HasDerivAt W 0 0) (hF : HasDerivAt F dF0 0)
    (hjP : j.P = 0) (hjdP : j.dP = 0) (hd : det4 j.G < 0) (hq : 0 < -∑ a, ∑ b, j.G a b * j.T1 a * j.T1 b) :
    HasDerivAt (fun ε => Ldens mu gam K W F (jline j k ε)) (DlineM mu gam K W F dF0 j k) 0 := by
  obtain ⟨cG, cdG, cT1, cT2⟩ := line_cont j k
  have h0 := jline_zero j k
  have hd0 : det4 (jline j k 0).G ≠ 0 := by rw [h0]; exact hd.ne
  have hQpos : 0 < j.Q := Real.sqrt_pos.mpr hq
  have hQ0 : (jline j k 0).Q ≠ 0 := by rw [h0]; exact hQpos.ne'
  have cA := cont_A (jline j k) 0 cG cdG cT1 cT2 hd0 hQ0
  have cGm := cont_Gm (jline j k) 0 cG cdG hd0
  have cnu := cont_nu (jline j k) 0 cG cT1 hQ0
  -- the four continuous carriers
  set a : ℝ → ℝ := fun ε => ∑ x, ∑ y, (jline j k ε).G x y * k.P x * (jline j k ε).A y
  set c : ℝ → ℝ := fun ε => ∑ x, ∑ y, (jline j k ε).G x y * k.P x * k.P y
  set p : ℝ → ℝ := fun ε => (∑ x, ∑ y, (jline j k ε).G x y * (k.dP x y - ∑ d, (jline j k ε).Gm d x y * k.P d)) -
    ∑ x, ∑ y, (jline j k ε).G x y * k.P x * (jline j k ε).A y
  set b : ℝ → ℝ := fun ε => ∑ x, (jline j k ε).nu x * k.P x
  have ca : ContinuousAt a 0 := cfs fun x _ => cfs fun y _ => ((cG x y).mul continuousAt_const).mul (cA y)
  have cc : ContinuousAt c 0 := cfs fun x _ => cfs fun y _ => ((cG x y).mul continuousAt_const).mul continuousAt_const
  have cp : ContinuousAt p 0 := (cfs fun x _ => cfs fun y _ => (cG x y).mul (continuousAt_const.sub
    (cfs fun d _ => (cGm d x y).mul continuousAt_const))).sub
      (cfs fun x _ => cfs fun y _ => ((cG x y).mul continuousAt_const).mul (cA y))
  have cb : ContinuousAt b 0 := cfs fun x _ => (cnu x).mul continuousAt_const
  -- the density along the line
  have hfun : ∀ ε, Ldens mu gam K W F (jline j k ε) = Sg (lineM j.G k.G ε) *
      (mu ^ 2 * (Qf (lineM j.G k.G ε) (fun x => j.T1 x + ε * k.T1 x) - 1) ^ 2 / (2 * K) + ε * a ε -
        W (K * Real.sqrt (ε ^ 2 * c ε)) - gam * F (ε * p ε) + (j.lam + ε * k.lam) * (ε * b ε)) := by
    intro ε
    have hP : (jline j k ε).P = fun x => ε * k.P x := by funext x; simp [jline, hjP]
    have hdP : (jline j k ε).dP = fun x y => ε * k.dP x y := by funext x y; simp [jline, hjdP]
    have e1 : ∑ x, ∑ y, (jline j k ε).G x y * (jline j k ε).P x * (jline j k ε).A y = ε * a ε := by
      simp only [a, hP, Fin.sum_univ_four]; ring
    have e2 : (jline j k ε).Pn = Real.sqrt (ε ^ 2 * c ε) := by
      simp only [Jet.Pn, c, hP]; congr 1; simp only [Fin.sum_univ_four]; ring
    have e3 : (jline j k ε).Pi = ε * p ε := by
      simp only [Jet.Pi, p, hP, hdP, Fin.sum_univ_four]; ring
    have e4 : ∑ x, (jline j k ε).nu x * (jline j k ε).P x = ε * b ε := by
      simp only [b, hP, Fin.sum_univ_four]; ring
    unfold Ldens
    rw [e1, e2, e3, e4]
    rfl
  -- derivative pieces
  have hq0 : (fun ε => -∑ x, ∑ y, lineM j.G k.G ε x y * (j.T1 x + ε * k.T1 x) * (j.T1 y + ε * k.T1 y)) 0 ≠ 0 := by
    simp only [lineM, zero_mul, add_zero]; exact hq.ne'
  have hQd := (quad_line j.G k.G j.T1 k.T1).sqrt hq0
  have hmu := (((hQd.sub_const 1).pow 2).const_mul (mu ^ 2)).div_const (2 * K)
  have hFp := (by simpa using hF : HasDerivAt F dF0 ((0:ℝ) * p 0)).comp (0:ℝ) (hasDerivAt_mul_cont cp)
  have hlam := ((hasDerivAt_id' (0:ℝ)).mul_const k.lam |>.const_add j.lam).mul (hasDerivAt_mul_cont cb)
  have hB := ((((hmu.add (hasDerivAt_mul_cont ca)).sub (W_line hW K cc)).sub (hFp.const_mul gam)).add hlam)
  have h := (Sg_line j.G k.G hd).mul hB
  refine (h.congr_of_eventuallyEq (Filter.Eventually.of_forall fun ε => (hfun ε).trans (by
    simp only [Pi.mul_apply, Pi.add_apply, Pi.sub_apply, Function.comp_def]; rfl))).congr_deriv ?_
  have ha0 : a 0 = ∑ x, ∑ y, j.G x y * k.P x * j.A y := by simp only [a, h0]
  have hp0 : p 0 = piK j k := by simp only [p, h0, piK]
  have hb0 : b 0 = ∑ x, j.nu x * k.P x := by simp only [b, h0]
  have hL0 : lineM j.G k.G 0 = j.G := by funext x y; simp [lineM]
  have hsK : (-∑ a, ∑ b, (k.G a b * j.T1 a * j.T1 b + j.G a b * k.T1 a * j.T1 b + j.G a b * j.T1 a * k.T1 b)) =
    sK j k := rfl
  have hS : √(-∑ a, ∑ b, j.G a b * j.T1 a * j.T1 b) = j.Q := rfl
  have hz : ∀ y : ℝ, (0:ℝ) ^ 2 * y = 0 := fun y => by ring
  simp only [hL0, Pi.add_apply, Pi.sub_apply, Pi.mul_apply, Pi.pow_apply, Function.comp_def, zero_mul, add_zero, hsK, hS, hz,
    Real.sqrt_zero, mul_zero, ha0, hp0, hb0]
  simp only [DlineM]
  ring
end line

section chart
variable {s M Lam : ℝ}
set_option maxRecDepth 8000 in
theorem mutA (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hW : HasDerivAt W 0 0) (hF : HasDerivAt F dF0 0)
    (hs : s ^ 2 = 1) (δ : Var) (hδP : ∀ c, Differentiable ℝ (δ.P c)) {x : X} (hx : x ∈ D6 (US M Lam)) :
    Dfv mu gam K W F (vS s M Lam) δ x =
      (∑ m, ∑ n, ELg mu gam K W F (vS s M Lam) m n x * δ.G m n x) +
        (∑ c, ELP mu gam K W F (vS s M Lam) c x * δ.P c x) + ELlam mu gam K W F (vS s M Lam) x * δ.lam x +
          ∑ b, pd b (JflM gam dF0 (vS s M Lam) δ b) x := by
  have hq : 0 < -∑ a, ∑ b, (j0 (vS s M Lam) x).G a b * (j0 (vS s M Lam) x).T1 a * (j0 (vS s M Lam) x).T1 b := by
    rw [q_j0]; norm_num
  rw [Dfv, (first_var_line (j0 _ x) (kj δ x) mu gam K W F dF0 hW hF rfl rfl (det_neg hx _) hq).deriv]
  simp only [ELP_zero mu gam K W F dF0 hW hF hs hx, ELlam_zero, ELg_value mu gam K W F hx, zero_mul,
    Finset.sum_const_zero, add_zero]
  -- the flux divergence
  have hJ : ∀ b, pd b (JflM gam dF0 (vS s M Lam) δ b) x = (gam * dF0) * ∑ c,
      (pd b (fun y => Sg (j0 (vS s M Lam) y).G * gi (vS s M Lam) b c y) x * δ.P c x +
        Sg (j0 (vS s M Lam) x).G * gi (vS s M Lam) b c x * pd b (δ.P c) x) := by
    intro b
    unfold JflM
    rw [pd_const_mul, pd_sum' _ _ _ fun c => (dline_sgcf hx b b c).mul (dline (hδP c) b x _)]
    congr 1
    refine Finset.sum_congr rfl fun c _ => ?_
    rw [pd_mul' _ _ _ _ (dline_sgcf hx b b c) (dline (hδP c) b x _)]
    rw [pd_congr (isOpen_D6 isOpen_US) (sg_cong b c) hx, sg_cong b c x hx]
  have hdiv := fun c => div_identity (v2 := v2S s M Lam) isOpen_US (fun r hr => US_ne hr)
    (fun r hr => v_hasDeriv (s := s) hr) hx c
  have hA := A_j0 (fun r hr => US_ne hr) (fun r hr => v_hasDeriv (s := s) hr) (D6_sub hx)
  have GM := Gm_j0 (v_hasDeriv (s := s) hx.1) (US_ne hx.1) hx.2.ne'
  have hgl := gl_j0 (vS s M Lam) x (US_ne hx.1) hx.2.ne'
  simp only [hJ, Dline, piK, sK, Q_j0, hA, GM, hgl, sub_self, zero_pow two_ne_zero, mul_zero, zero_mul, zero_div,
    add_zero, zero_add, sub_zero, Finset.sum_const_zero]
  have hG0 : ∀ a b, (j0 (vS s M Lam) x).G a b = gi (vS s M Lam) a b x := fun _ _ => rfl
  have hl0 : (j0 (vS s M Lam) x).lam = 0 := rfl
  simp only [kj, hG0, hl0, zero_mul, Finset.sum_const_zero, add_zero]
  simp only [Fin.sum_univ_four] at hdiv ⊢
  linear_combination (gam * dF0 * δ.P 0 x) * hdiv 0 + (gam * dF0 * δ.P 1 x) * hdiv 1 +
    (gam * dF0 * δ.P 2 x) * hdiv 2 + (gam * dF0 * δ.P 3 x) * hdiv 3
end chart
end BHS1.A7.Mutate
end
