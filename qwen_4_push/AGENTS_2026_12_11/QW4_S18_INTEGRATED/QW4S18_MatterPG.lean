import QW4S18_Integrated

/-!
# QW4 S18: A7's matter first variation on the enlarged chart (chart identity + flux integration)

Extends BHS1 A7's compact-support integration by parts (its `chart_identity`, `div_integral_zero`,
`matter_first_variation_zero`) from the static chart `D6 (US M Lam)` to the enlarged PG chart
`D6 (pgRadii M Lam)`:

* `dline_sgcf_pg`, `sg_cong_pg`: the chart functions `sgcf` and `sqrt(-g) g^{bc}` are differentiable/equal on
  the enlarged chart (the private chart lemmas of PGHorizon restated here).
* `chart_identity_pg`: A7's identity `Dfv = sum EL . delta-phi + sum d_b J^b` on the enlarged chart, with the
  explicit matter Euler-Lagrange operators vanishing there (PGHorizon's `matter_action_EL_pg`).
* `Dfv_off_pg`, `matter_first_variation_zero_pg`: the first variation of the matter action of (A) vanishes on
  the enlarged chart for every smooth compactly supported variation of all fields.
* `total_first_variation_pg`: gravity's derived integrated first variation (`gravity_first_variation_zero_pg`)
  plus the matter one is zero on the enlarged chart.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
-/

noncomputable section
namespace QW4S18

open BHS1.A5 BHS1.A6 BHS1.A7
open Filter Topology
open scoped ContDiff

variable {s M Lam : ℝ} {gam dF0 : ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

/-! ## Private chart lemmas of PGHorizon, restated here (they are `private` in the record file) -/

lemma pgRadius_ne' {r : ℝ} (hr : r ∈ SPINE4.S18.pgRadii M Lam) : r ≠ 0 := hr.1.ne'

lemma shift_hasDeriv' {r : ℝ} (hr : r ∈ SPINE4.S18.pgRadii M Lam) :
    HasDerivAt (vS s M Lam) (v1S s M Lam r) r := by
  have hw := w_hasDeriv (M := M) (Lam := Lam) (pgRadius_ne' hr)
  have hroot := (Real.sqrt_pos.mpr hr.2).ne'
  unfold vS v1S
  exact ((hw.sqrt hr.2.ne').const_mul s).congr_deriv (by field_simp)

/-! ## The chart functions are differentiable on the enlarged chart -/

lemma dline_sgcf_pg {x : X} (hx : x ∈ pgChart M Lam) (i b c : Fin 4) :
    DifferentiableAt ℝ (fun t => sgcf (vS s M Lam) (vS s M Lam) (vS s M Lam)
      ((Function.update x i t) 1) ((Function.update x i t) 2) b c) (x i) := by
  have hv : DifferentiableAt ℝ (vS s M Lam) (x 1) := (shift_hasDeriv' hx.1).differentiableAt
  have hs : Real.sin (x 2) ≠ 0 := hx.2.ne'
  fin_cases i <;> simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Function.update_apply] <;>
    norm_num <;> fin_cases b <;> fin_cases c <;> simp [sgcf, Matrix.cons_val] <;>
    fun_prop (disch := assumption)

lemma sg_cong_pg (b c : Fin 4) : ∀ y ∈ pgChart M Lam,
    Sg (j0 (vS s M Lam) y).G * gi (vS s M Lam) b c y =
      (fun r θ => sgcf (vS s M Lam) (vS s M Lam) (vS s M Lam) r θ b c) (y 1) (y 2) := by
  intro y hy
  have hr : y 1 ≠ 0 := pgRadius_ne' hy.1
  have hs : Real.sin (y 2) ≠ 0 := hy.2.ne'
  rw [Sg_j0 _ y hr hy.2]
  fin_cases b <;> fin_cases c <;> simp [gi, gicf, sgcf, Matrix.cons_val] <;> fs_close

/-! ## The chart identity on the enlarged chart -/

set_option maxRecDepth 8000 in
/-- **A7's `chart_identity` on the enlarged chart**: the first-variation integrand of the matter density is
the Euler-Lagrange combination plus the explicit flux divergence. -/
theorem chart_identity_pg (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0)
    (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hs : s ^ 2 = 1) (δ : BHS1.A7.Var)
    (hδP : ∀ c, Differentiable ℝ (δ.P c)) {x : X} (hx : x ∈ pgChart M Lam) :
    Dfv mu gam K W F (vS s M Lam) δ x =
      (∑ m, ∑ n, ELg mu gam K W F (vS s M Lam) m n x * δ.G m n x) +
        (∑ c, ELP mu gam K W F (vS s M Lam) c x * δ.P c x) +
          ELlam mu gam K W F (vS s M Lam) x * δ.lam x +
            ∑ b, pd b (Jfl gam dF0 (vS s M Lam) δ b) x := by
  have hq : 0 < -∑ a, ∑ b, (j0 (vS s M Lam) x).G a b * (j0 (vS s M Lam) x).T1 a *
      (j0 (vS s M Lam) x).T1 b := by
    rw [q_j0]; norm_num
  rw [Dfv, (first_var_line (j0 _ x) (kj δ x) mu gam K W F dF0 hW hF rfl rfl
    (SPINE4.S18.det_inverse_neg_pg (M := M) (Lam := Lam) hx (vS s M Lam)) hq).deriv]
  obtain ⟨hELg, -, hELP, hELlam⟩ :=
    SPINE4.S18.matter_action_EL_pg (s := s) (M := M) (Lam := Lam) mu gam K W F dF0 hW hW0 hF hF0 hx
  simp only [hELP, hELlam, hELg, zero_mul, Finset.sum_const_zero, add_zero, zero_add]
  -- the flux divergence
  have hJ : ∀ b, pd b (Jfl gam dF0 (vS s M Lam) δ b) x = -(gam * dF0) * ∑ c,
      (pd b (fun y => Sg (j0 (vS s M Lam) y).G * gi (vS s M Lam) b c y) x * δ.P c x +
        Sg (j0 (vS s M Lam) x).G * gi (vS s M Lam) b c x * pd b (δ.P c) x) := by
    intro b
    unfold Jfl
    rw [pd_const_mul, pd_sum' _ _ _ fun c => (dline_sgcf_pg hx b b c).mul (dline (hδP c) b x _)]
    congr 1
    refine Finset.sum_congr rfl fun c _ => ?_
    rw [pd_mul' _ _ _ _ (dline_sgcf_pg hx b b c) (dline (hδP c) b x _)]
    rw [pd_congr (isOpen_pgChart (M := M) (Lam := Lam)) (fun y hy => sg_cong_pg b c y hy) hx,
      sg_cong_pg b c x hx]
  have hdiv := fun c => div_identity (v2 := v2S s M Lam) (U := SPINE4.S18.pgRadii M Lam)
    (SPINE4.S18.isOpen_pgRadii (M := M) (Lam := Lam)) (fun r hr => pgRadius_ne' hr)
    (fun r hr => shift_hasDeriv' (s := s) hr) hx c
  have hA := A_j0 (fun r hr => pgRadius_ne' hr) (fun r hr => shift_hasDeriv' (s := s) hr) (D6_sub hx)
  have GM := Gm_j0 (shift_hasDeriv' (s := s) hx.1) (pgRadius_ne' hx.1) hx.2.ne'
  have hgl := gl_j0 (vS s M Lam) x (pgRadius_ne' hx.1) hx.2.ne'
  simp only [hJ, Dline, piK, sK, Q_j0, hA, GM, hgl, hW0, hF0, sub_self, zero_pow two_ne_zero, mul_zero,
    zero_mul, zero_div, add_zero, zero_add, sub_zero, Finset.sum_const_zero]
  have hG0 : ∀ a b, (j0 (vS s M Lam) x).G a b = gi (vS s M Lam) a b x := fun _ _ => rfl
  have hl0 : (j0 (vS s M Lam) x).lam = 0 := rfl
  simp only [kj, hG0, hl0, zero_mul, Finset.sum_const_zero, add_zero]
  simp only [Fin.sum_univ_four] at hdiv ⊢
  linear_combination (gam * dF0 * δ.P 0 x) * hdiv 0 + (gam * dF0 * δ.P 1 x) * hdiv 1 +
    (gam * dF0 * δ.P 2 x) * hdiv 2 + (gam * dF0 * δ.P 3 x) * hdiv 3

/-! ## The matter first variation vanishes on the enlarged chart -/

lemma Dfv_off_pg (mu gam' K' : ℝ) (W F : ℝ → ℝ) (hV : VarPG M Lam δ Kc) {x : X} (hx : x ∉ Kc) :
    Dfv mu gam' K' W F (vS s M Lam) δ x = 0 := by
  have hG := fun a b => ev_zero (hV.sG a b) hx
  have hT := ev_zero hV.sT hx
  have hP := fun c => ev_zero (hV.sP c) hx
  have hl := ev_zero hV.sl hx
  have hk : ∀ ε, jline (j0 (vS s M Lam) x) (kj δ x) ε = jline (j0 (vS s M Lam) x) (kj δ x) 0 := by
    intro ε
    have e1 : ∀ a b, δ.G a b x = 0 := fun a b => (hG a b).self_of_nhds
    have e2 : ∀ c a b, pd c (δ.G a b) x = 0 := fun c a b => pd_ev_zero (hG a b) c
    have e3 : ∀ a, pd a δ.T x = 0 := fun a => pd_ev_zero hT a
    have e4 : ∀ a b, pd a (fun y => pd b δ.T y) x = 0 := fun a b => pd_ev_zero (pd_ev_zero' hT b) a
    have e5 : ∀ c, δ.P c x = 0 := fun c => (hP c).self_of_nhds
    have e6 : ∀ b c, pd b (δ.P c) x = 0 := fun b c => pd_ev_zero (hP c) b
    have e7 : δ.lam x = 0 := hl.self_of_nhds
    simp only [jline, kj, e1, e2, e3, e4, e5, e6, e7, mul_zero]
    congr 1
    funext a b; simp [lineM]
  unfold Dfv
  rw [show (fun ε => Ldens mu gam' K' W F (jline (j0 (vS s M Lam) x) (kj δ x) ε)) =
    fun _ => Ldens mu gam' K' W F (jline (j0 (vS s M Lam) x) (kj δ x) 0) from
      funext fun ε => by rw [hk ε]]
  simp

/-- **A7's matter first variation on the enlarged chart**: for every smooth compactly supported variation of
all fields on `D6 (pgRadii M Lam)`, the first variation of the matter action of (A) vanishes. -/
theorem matter_first_variation_zero_pg (hs : s ^ 2 = 1) (mu K' : ℝ) (W F : ℝ → ℝ) (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hV : VarPG M Lam δ Kc) :
    ∫ x, Dfv mu gam K' W F (vS s M Lam) δ x = 0 := by
  have hpt : (fun x => Dfv mu gam K' W F (vS s M Lam) δ x) =
      fun x => ∑ b, pd b (Jfl gam dF0 (vS s M Lam) δ b) x := by
    funext x
    by_cases hxD : x ∈ pgChart M Lam
    · rw [chart_identity_pg mu gam K' W F dF0 hW hW0 hF hF0 hs δ
        (fun c => (hV.cP c).differentiable (by simp)) hxD]
      obtain ⟨hELg, -, hELP, hELlam⟩ :=
        SPINE4.S18.matter_action_EL_pg (s := s) (M := M) (Lam := Lam) mu gam K' W F dF0 hW hW0 hF hF0 hxD
      simp only [hELg, hELP, hELlam, zero_mul, Finset.sum_const_zero, add_zero, zero_add]
    · have hxK : x ∉ Kc := fun h => hxD (hV.hKD h)
      rw [Dfv_off_pg mu gam K' W F hV hxK]
      exact (Finset.sum_eq_zero fun b _ => pd_ev_zero (Jfl_ev_zero_pg (gam := gam) (dF0 := dF0)
        (δ := δ) (Kc := Kc) hV b hxK) b).symm
  rw [hpt, MeasureTheory.integral_finsetSum _ fun b _ =>
    (pdJ_cont_pg (gam := gam) (dF0 := dF0) hV b).integrable_of_hasCompactSupport
      (hV.hK.of_isClosed_subset (isClosed_tsupport _) (pdJ_supp_pg hV b))]
  simp [div_integral_zero_pg (gam := gam) (dF0 := dF0) hV]

/-! ## The total first variation on the enlarged chart -/

/-- **the total first variation vanishes on the enlarged chart**: gravity's first variation, derived from
HIL1's action difference (`gravity_first_variation_zero_pg`), plus the matter first variation integrated by
parts (`matter_first_variation_zero_pg`), at the stealth hole.  The matter-interchange step is not used: both
terms are the values of the first variations, not derivatives of a summed action. -/
theorem total_first_variation_pg (hs : s ^ 2 = 1) (mu K' : ℝ) (W F : ℝ → ℝ) (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hV : VarPG M Lam δ Kc)
    (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    deriv (fun ε => HIL1.dS Lam K' (HIL1.giS s M Lam) δ.G ε) 0 +
      ∫ x, Dfv mu gam K' W F (vS s M Lam) δ x = 0 := by
  rw [(gravity_first_variation_zero_pg (s := s) (M := M) (Lam := Lam) hs hV hsym K').deriv,
    matter_first_variation_zero_pg (s := s) (M := M) (Lam := Lam) hs mu K' W F hW hW0 hF hF0 hV,
    add_zero]

#print axioms pgRadius_ne'
#print axioms shift_hasDeriv'
#print axioms dline_sgcf_pg
#print axioms sg_cong_pg
#print axioms chart_identity_pg
#print axioms Dfv_off_pg
#print axioms matter_first_variation_zero_pg
#print axioms total_first_variation_pg

end QW4S18
