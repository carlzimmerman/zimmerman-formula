import OPR2_Flow
import OPR2_Local

/-!
# OPR2_Cart: the hole on ONE chart with the axis inside: P3, P4, P5 (the missing piece), P7, P10

The Cartesian Painleve-Gullstrand chart holds every point of space but the centre. The vacuum equations are proved
there from first principles (through `OPR2_Flow`), then the total action of (A) is stationary for EVERY smooth
compactly supported variation, across the axis, the horizons and the inside.
Information only; adopts nothing; moves no gate word.
-/

noncomputable section
namespace OPR2
open BHS1.A5 BHS1.A6 HIL1 FEQ1
open scoped ContDiff

variable {s M Lam : ℝ}

/-! ## radial functions -/

/-- v/r -/
def aR (s M Lam r : ℝ) : ℝ := vS s M Lam r / r
/-- d(v/r)/d(r^2) -/
def a1R (s M Lam r : ℝ) : ℝ := (v1S s M Lam r * r - vS s M Lam r) / (2 * r ^ 3)
/-- d^2(v/r)/d(r^2)^2 -/
def a2R (s M Lam r : ℝ) : ℝ := (v2S s M Lam r * r ^ 2 - 3 * (v1S s M Lam r * r - vS s M Lam r)) / (4 * r ^ 5)

lemma aR_deriv {r : ℝ} (hr : r ∈ BHW1.UW M Lam) : HasDerivAt (aR s M Lam) (2 * r * a1R s M Lam r) r := by
  have h0 : r ≠ 0 := BHW1.UW_ne hr
  refine ((BHW1.vW_hasDeriv (s := s) hr).div (hasDerivAt_id r) h0).congr_deriv ?_
  unfold a1R; simp only [id]; field_simp

lemma a1R_deriv {r : ℝ} (hr : r ∈ BHW1.UW M Lam) : HasDerivAt (a1R s M Lam) (2 * r * a2R s M Lam r) r := by
  have h0 : r ≠ 0 := BHW1.UW_ne hr
  have h1 := ((BHW1.v1W_hasDeriv (s := s) hr).mul (hasDerivAt_id r)).sub (BHW1.vW_hasDeriv (s := s) hr)
  have h2 := ((hasDerivAt_id r).pow 3).const_mul 2
  have h3 : 2 * (id ^ 3 : ℝ → ℝ) r ≠ 0 := by simp [h0]
  refine (h1.div h2 h3).congr_deriv ?_
  unfold a2R; simp only [id, Pi.pow_apply, Pi.sub_apply, Pi.mul_apply]; field_simp; push_cast; ring

lemma H1R (hs : s ^ 2 = 1) {r : ℝ} (hr : r ∈ BHW1.UW M Lam) :
    3 * aR s M Lam r ^ 2 + 4 * aR s M Lam r * a1R s M Lam r * r ^ 2 = Lam := by
  have h0 : r ≠ 0 := BHW1.UW_ne hr
  have i1 := BHW1.I1W hs hr
  have i2 := BHW1.I2W hs hr
  have k0 := hw0 (M := M) (Lam := Lam) h0
  have e : 3 * aR s M Lam r ^ 2 + 4 * aR s M Lam r * a1R s M Lam r * r ^ 2 =
      (vS s M Lam r ^ 2 + 2 * r * (vS s M Lam r * v1S s M Lam r)) / r ^ 2 := by
    unfold aR a1R; field_simp; ring
  rw [e, i1, i2, div_eq_iff (pow_ne_zero 2 h0)]
  linarith

lemma H2R (hs : s ^ 2 = 1) {r : ℝ} (hr : r ∈ BHW1.UW M Lam) :
    10 * aR s M Lam r * a1R s M Lam r + 4 * r ^ 2 * (a1R s M Lam r ^ 2 + aR s M Lam r * a2R s M Lam r) = 0 := by
  have h0 : r ≠ 0 := BHW1.UW_ne hr
  have i1 := BHW1.I1W hs hr
  have i3 := BHW1.I3W hs hr
  have k0 := hw0 (M := M) (Lam := Lam) h0
  have k2 := hw2 (M := M) (Lam := Lam) h0
  have e : 10 * aR s M Lam r * a1R s M Lam r +
      4 * r ^ 2 * (a1R s M Lam r ^ 2 + aR s M Lam r * a2R s M Lam r) =
      (r ^ 2 * (v1S s M Lam r ^ 2 + vS s M Lam r * v2S s M Lam r) - vS s M Lam r ^ 2) / r ^ 4 := by
    unfold aR a1R a2R; field_simp; ring
  rw [e, i1, i3, div_eq_zero_iff]
  left
  linear_combination r / 2 * k2 + k0

/-! ## the flow -/

lemma rad_sq (x : X) : rad x ^ 2 = x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2 := Real.sq_sqrt (by positivity)

lemma continuous_rad : Continuous rad := by unfold rad; fun_prop

lemma isOpen_cU : IsOpen (cU M Lam) := BHW1.isOpen_UW.preimage continuous_rad

lemma coord_line (x : X) (i k : Fin 4) :
    HasDerivAt (fun t => Function.update x k t i) (if i = k then 1 else 0) (x k) := by
  have h := (hasDerivAt_pi.mp (hasDerivAt_update x k (x k))) i
  simpa [Pi.single_apply] using h

lemma rad_line {x : X} (hx : rad x ≠ 0) (k : Fin 4) :
    HasDerivAt (fun t => rad (Function.update x k t)) (if k = 0 then 0 else x k / rad x) (x k) := by
  have h := ((((coord_line x 1 k).pow 2).add ((coord_line x 2 k).pow 2)).add ((coord_line x 3 k).pow 2)).sqrt (by
    simp only [Function.update_eq_self, Pi.add_apply, Pi.pow_apply]
    rw [← rad_sq]; exact pow_ne_zero 2 hx)
  refine h.congr_deriv ?_
  simp only [Function.update_eq_self, Pi.add_apply, Pi.pow_apply]
  rw [show Real.sqrt (x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2) = rad x from rfl]
  fin_cases k <;> simp <;> field_simp

lemma radial_line {x : X} (hx : x ∈ cU M Lam) {A : ℝ → ℝ} {A' : ℝ} (hA : HasDerivAt A (2 * rad x * A') (rad x))
    (k : Fin 4) : HasDerivAt (fun t => A (rad (Function.update x k t))) (if k = 0 then 0 else 2 * A' * x k) (x k) := by
  have h0 : rad x ≠ 0 := BHW1.UW_ne hx
  have hA' : HasDerivAt A (2 * rad x * A') (rad (Function.update x k (x k))) := by
    rwa [Function.update_eq_self]
  refine (hA'.comp (x k) (rad_line h0 k)).congr_deriv ?_
  split_ifs
  · simp
  · field_simp

/-- d_j N_i -/
def fB (s M Lam : ℝ) (i j : Fin 4) (x : X) : ℝ :=
  if i = 0 ∨ j = 0 then 0 else aR s M Lam (rad x) * (if i = j then 1 else 0) + 2 * a1R s M Lam (rad x) * x i * x j

/-- d_k d_j N_i -/
def fC (s M Lam : ℝ) (i j k : Fin 4) (x : X) : ℝ :=
  if i = 0 ∨ j = 0 ∨ k = 0 then 0
  else 2 * a1R s M Lam (rad x) * ((if i = j then x k else 0) + (if i = k then x j else 0) + (if j = k then x i else 0)) +
    4 * a2R s M Lam (rad x) * x i * x j * x k

lemma hole_isFlow (s M Lam : ℝ) : IsFlow (cU M Lam) (flow s M Lam) (fB s M Lam) (fC s M Lam) where
  hU := isOpen_cU
  n0 := fun x => by simp [flow]
  dN := by
    intro x hx i k
    by_cases hi : i = 0
    · subst hi; simpa [flow, fB] using hasDerivAt_const (x k) (0:ℝ)
    · have h := (radial_line hx (aR_deriv (s := s) hx) k).mul (coord_line x i k)
      have e : (fun t => flow s M Lam i (Function.update x k t)) =
          (fun t => aR s M Lam (rad (Function.update x k t))) * fun t => Function.update x k t i := by
        funext t; simp [flow, hi, aR]
      rw [e]
      refine h.congr_deriv ?_
      simp only [Function.update_eq_self]
      by_cases hk : k = 0
      · subst hk; simp [fB, hi]
      · simp only [fB, hi, hk, or_self, ite_false]; ring
  dB := by
    intro x hx i j k
    by_cases hij : i = 0 ∨ j = 0
    · have e : (fun t => fB s M Lam i j (Function.update x k t)) = fun _ => 0 := by funext t; simp [fB, hij]
      have e' : fC s M Lam i j k x = 0 := by
        unfold fC; rw [ite_eq_left]; tauto
      rw [e, e']; exact hasDerivAt_const _ _
    · have h1 := (radial_line hx (aR_deriv (s := s) hx) k).mul_const (if i = j then (1:ℝ) else 0)
      have h2 := (((radial_line hx (a1R_deriv (s := s) hx) k).const_mul 2).mul (coord_line x i k)).mul
        (coord_line x j k)
      have e : (fun t => fB s M Lam i j (Function.update x k t)) = fun t =>
          aR s M Lam (rad (Function.update x k t)) * (if i = j then (1:ℝ) else 0) +
            2 * a1R s M Lam (rad (Function.update x k t)) * Function.update x k t i * Function.update x k t j := by
        funext t; simp only [fB, hij, ite_false]
      rw [e]
      refine (h1.add h2).congr_deriv ?_
      simp only [Function.update_eq_self, Pi.mul_apply]
      have hi : i ≠ 0 := fun h => hij (Or.inl h)
      have hj : j ≠ 0 := fun h => hij (Or.inr h)
      by_cases hk : k = 0
      · subst hk; simp [fC, hi, hj]
      · simp only [fC, hi, hj, hk, or_self, ite_false]
        split_ifs <;> ring
  b0 := fun x i => by simp [fB]
  bs := fun x i j => by
    unfold fB
    simp only [or_comm (a := i = 0), eq_comm (a := i) (b := j)]
    split_ifs <;> ring
  c0 := fun x i j => by simp [fC]
  cs := fun x i j k => by
    fin_cases i <;> fin_cases j <;> fin_cases k <;> simp [fC] <;>
      first
      | ring1
      | (ring_nf; simp)
  ct := fun x i j k => by
    fin_cases i <;> fin_cases j <;> fin_cases k <;> simp [fC] <;> ring

lemma flow_apply (i : Fin 4) (x : X) : flow s M Lam i x = if i = 0 then 0 else aR s M Lam (rad x) * x i := rfl

/-- G_bc + Lam g_bc = 0 on the Cartesian chart, axis, horizons and inside included. -/
theorem cart_einstein (hs : s ^ 2 = 1) {x : X} (hx : x ∈ cU M Lam) (m n : Fin 4) :
    EinG (cG s M Lam) Lam m n x = 0 := by
  rw [cG_eq]
  have h1 := H1R hs hx
  have h2 := H2R hs hx
  rw [rad_sq] at h1 h2
  refine einG_flow (hole_isFlow s M Lam) hx Lam ?_ ?_ m n
  · intro i j
    simp only [flow_apply]
    unfold cS fB fC
    generalize aR s M Lam (rad x) = a at *
    generalize a1R s M Lam (rad x) = a1 at *
    generalize a2R s M Lam (rad x) = a2 at *
    fin_cases i <;> fin_cases j <;> simp [Fin.sum_univ_four] <;>
      first
      | ring1
      | linear_combination h1 + x 1 * x 1 * h2
      | linear_combination h1 + x 2 * x 2 * h2
      | linear_combination h1 + x 3 * x 3 * h2
      | linear_combination x 1 * x 2 * h2
      | linear_combination x 1 * x 3 * h2
      | linear_combination x 2 * x 3 * h2
  · simp only [flow_apply]
    unfold cBB fB fC
    generalize aR s M Lam (rad x) = a at *
    generalize a1R s M Lam (rad x) = a1 at *
    generalize a2R s M Lam (rad x) = a2 at *
    simp [Fin.sum_univ_four]
    linear_combination h1 + (x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2) * h2

/-! ## the background and the clock -/

lemma flow_smooth (i : Fin 4) : ContDiffOn ℝ ∞ (flow s M Lam i) (cU M Lam) := by
  intro x hx
  refine ContDiffAt.contDiffWithinAt ?_
  have h0 : rad x ≠ 0 := BHW1.UW_ne hx
  have hc : ∀ j : Fin 4, ContDiffAt ℝ ∞ (fun y : X => y j) x := fun j => (contDiff_apply ℝ ℝ j).contDiffAt
  have hr : ContDiffAt ℝ ∞ rad x := by
    unfold rad
    refine ((((hc 1).pow 2).add ((hc 2).pow 2)).add ((hc 3).pow 2)).sqrt ?_
    rw [← rad_sq]; exact pow_ne_zero 2 h0
  have hv : ContDiffAt ℝ ∞ (fun y => vS s M Lam (rad y)) x :=
    ContDiffAt.comp (g := vS s M Lam) (f := rad) x (vS_contDiffAt_of h0 (BHW1.UW_w hx)) hr
  by_cases hi : i = 0
  · have : flow s M Lam i = fun _ => 0 := by funext y; simp [flow, hi]
    rw [this]; exact contDiffAt_const
  · have : flow s M Lam i = fun y => vS s M Lam (rad y) / rad y * y i := by funext y; simp [flow, hi]
    rw [this]; exact (hv.div hr h0).mul (hc i)

lemma cart_background : Background (cU M Lam) (cG s M Lam) where
  hU := isOpen_cU
  smooth := by
    intro a b
    unfold cG
    split_ifs
    · exact contDiffOn_const
    · exact flow_smooth b
    · exact flow_smooth a
    · exact contDiffOn_const.sub ((flow_smooth a).mul (flow_smooth b))
    · exact contDiffOn_const.sub ((flow_smooth a).mul (flow_smooth b))
  symm := by
    intro a b x _
    unfold cG
    by_cases ha : a = 0 <;> by_cases hb : b = 0 <;> simp [ha, hb, eq_comm (a := a) (b := b), mul_comm]
  det := fun x _ => by rw [cG_eq, det_nG]; norm_num

lemma cart_norm (x : X) : ∑ a, ∑ b, cG s M Lam a b x * pd a Tc x * pd b Tc x = -1 := by
  simp [pdT, cG]

theorem cart_mbg (s M Lam : ℝ) : MBg (cU M Lam) (cG s M Lam) Tc lam0 where
  bg := cart_background
  tau_smooth := (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffOn
  lam_smooth := contDiffOn_const
  timelike := fun x _ => by rw [cart_norm]; norm_num

/-! ## P5: the missing piece -/

/-- **P5.** -/
theorem hole_stationary : HoleStationary := by
  intro s M Lam mu gam K hs W F dF0 hWF
  exact ⟨fun x hx m n => cart_einstein hs hx m n,
    unit_clock_stationary hWF (cart_mbg s M Lam) (fun x _ => cart_norm x) fun x hx m n => cart_einstein hs hx m n⟩

/-! ## P3 -/

lemma rad_toCart {x : X} (h : 0 < x 1) : rad (toCart x) = x 1 := by
  unfold rad toCart
  have e : ((![x 0, x 1 * Real.sin (x 2) * Real.cos (x 3), x 1 * Real.sin (x 2) * Real.sin (x 3),
      x 1 * Real.cos (x 2)] : X) 1) ^ 2 + (![x 0, x 1 * Real.sin (x 2) * Real.cos (x 3),
      x 1 * Real.sin (x 2) * Real.sin (x 3), x 1 * Real.cos (x 2)] : X) 2 ^ 2 +
      (![x 0, x 1 * Real.sin (x 2) * Real.cos (x 3), x 1 * Real.sin (x 2) * Real.sin (x 3),
      x 1 * Real.cos (x 2)] : X) 3 ^ 2 = x 1 ^ 2 := by
    simp only [Matrix.cons_val]
    have h1 := Real.sin_sq_add_cos_sq (x 2)
    have h2 := Real.sin_sq_add_cos_sq (x 3)
    linear_combination x 1 ^ 2 * Real.sin (x 2) ^ 2 * h2 + x 1 ^ 2 * h1
  rw [e, Real.sqrt_sq h.le]

/-- the Jacobian of `toCart`. -/
def jac (x : X) (c a : Fin 4) : ℝ :=
  ![![1, 0, 0, 0],
    ![0, Real.sin (x 2) * Real.cos (x 3), Real.sin (x 2) * Real.sin (x 3), Real.cos (x 2)],
    ![0, x 1 * Real.cos (x 2) * Real.cos (x 3), x 1 * Real.cos (x 2) * Real.sin (x 3), -(x 1 * Real.sin (x 2))],
    ![0, -(x 1 * Real.sin (x 2) * Real.sin (x 3)), x 1 * Real.sin (x 2) * Real.cos (x 3), 0]] c a

lemma pd_toCart (x : X) (c a : Fin 4) : pd c (fun y => toCart y a) x = jac x c a := by
  refine pd_of_hasDerivAt ?_
  have h0 := coord_line x 0 c
  have h1 := coord_line x 1 c
  have h2 := coord_line x 2 c
  have h3 := coord_line x 3 c
  have k1 := (h1.mul h2.sin).mul h3.cos
  have k2 := (h1.mul h2.sin).mul h3.sin
  have k3 := h1.mul h2.cos
  simp only [Function.update_eq_self, Pi.mul_apply] at k1 k2 k3
  have g1 := k1.congr_deriv (g' := jac x c 1) (by fin_cases c <;> simp [jac])
  have g2 := k2.congr_deriv (g' := jac x c 2) (by fin_cases c <;> simp [jac])
  have g3 := k3.congr_deriv (g' := jac x c 3) (by fin_cases c <;> simp [jac])
  have g0 := h0.congr_deriv (g' := jac x c 0) (by fin_cases c <;> simp [jac])
  fin_cases a
  · exact g0
  · exact g1
  · exact g2
  · exact g3

/-- **P3.** -/
theorem cartesian_hole : CartesianHole := by
  intro s M Lam
  have hbg := cart_mbg s M Lam
  have h1 : ∀ x ∈ cU M Lam, ∑ a, ∑ b, cG s M Lam a b x * pd a Tc x * pd b Tc x = -1 := fun x _ => cart_norm x
  refine ⟨hbg, fun x hx => ⟨unit_Qc h1 hx, unit_A hbg h1 hx, fun mu K m => unit_clockCur h1 mu K hx m⟩, ?_⟩
  intro x hx
  have hr : 0 < x 1 := hx.1.1
  have hr0 := hr.ne'
  have hs0 := hx.2.ne'
  have hrad := rad_toCart hr
  refine ⟨by
    show 0 < rad (toCart x) ∧ fS M Lam (rad (toCart x)) < 1
    rw [hrad]; exact hx.1, fun a b => ?_⟩
  simp only [pd_toCart, cG, flow, hrad]
  have t1 := Real.sin_sq_add_cos_sq (x 2)
  have t2 := Real.sin_sq_add_cos_sq (x 3)
  have c2 : Real.cos (x 2) ^ 2 = 1 - Real.sin (x 2) ^ 2 := by linarith
  have c3 : Real.cos (x 3) ^ 2 = 1 - Real.sin (x 3) ^ 2 := by linarith
  fin_cases a <;> fin_cases b <;>
    simp [Fin.sum_univ_four, jac, giS, gi, gicf, toCart] <;> field_simp <;> ring_nf <;> simp only [c2, c3] <;> ring

/-! ## P4, P7, P10 -/

lemma mem_cU_iff (x : X) : x ∈ cU M Lam ↔ 0 < rad x ∧ 0 < wS M Lam (rad x) := by
  show (0 < rad x ∧ fS M Lam (rad x) < 1) ↔ _
  rw [fS_eq]
  constructor <;> rintro ⟨h, h'⟩ <;> exact ⟨h, by linarith⟩

/-- **P4.** -/
theorem chart_is_all_but_centre : ChartIsAllButCentre := by
  intro M Lam hM hL
  ext x
  rw [mem_cU_iff]
  constructor
  · rintro ⟨h, -⟩ ⟨h1, h2, h3⟩
    have : rad x = 0 := by unfold rad; simp [h1, h2, h3]
    linarith
  · intro h
    have hr : 0 < rad x := by
      unfold rad
      refine Real.sqrt_pos.mpr (lt_of_le_of_ne (by positivity) fun h0 => h ⟨?_, ?_, ?_⟩) <;>
        exact pow_eq_zero_iff (two_ne_zero) |>.mp (by nlinarith [sq_nonneg (x 1), sq_nonneg (x 2), sq_nonneg (x 3)])
    refine ⟨hr, ?_⟩
    unfold wS
    positivity

/-- **P7.** -/
theorem no_universal_horizon : NoUniversalHorizon := by
  intro s M Lam x hx
  constructor
  · intro a b
    refine pd_of_hasDerivAt ?_
    have hf : ∀ i t, flow s M Lam i (Function.update x 0 t) = flow s M Lam i x := by
      intro i t
      have hr : rad (Function.update x 0 t) = rad x := by simp [rad]
      by_cases hi : i = 0
      · simp [flow, hi]
      · simp [flow, hi, hr]
    have e : (fun t => cG s M Lam a b (Function.update x 0 t)) = fun _ => cG s M Lam a b x := by
      funext t; simp only [cG, hf]
    rw [e]; exact hasDerivAt_const _ _
  · have hQ := unit_Q (Gf := cG s M Lam) (tau := Tc) (lam := lam0) (U := cU M Lam) (fun y _ => cart_norm y) hx
    unfold Jet.nl
    rw [hQ]
    simp [bj, cj, pdT]

/-- **P10.** -/
theorem class_not_empty : ClassNotEmpty := by
  refine ⟨fun M Lam x hx => mvar_nontrivial isOpen_cU hx, ?_, ?_⟩
  · have hr : rad ![0, 0, 0, 2] = 2 := by
      unfold rad; simp [Matrix.cons_val]
    rw [mem_cU_iff, hr]; unfold wS; norm_num
  · have hr : rad ![0, 0, 0, 2] = 2 := by
      unfold rad; simp [Matrix.cons_val]
    rw [hr]; unfold fS; norm_num

end OPR2
end
