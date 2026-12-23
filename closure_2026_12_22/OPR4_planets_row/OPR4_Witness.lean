import OPR4_Action
import OPR4_PN
import OPR4_Radial
import OPR4_Quad
import FEQ1_FRWAux

/-!
# OPR4_Witness: non-zero examples of the hypotheses, and altered statements that are false

Information only; adopts nothing; moves no gate word. kappa = 1/2, 5.41 and L* are FITTED.
-/

noncomputable section
namespace OPR4
open BHS1.A5 BHS1.A6 HIL1 FEQ1 Filter Topology
open scoped ContDiff

/-! ## small tools -/

lemma cd_coord (i : Fin 4) : ContDiff ℝ ∞ (fun x : X => x i) := contDiff_apply ℝ ℝ i

lemma pd_coord (i j : Fin 4) (x : X) : pd i (fun y : X => y j) x = if i = j then 1 else 0 := by
  unfold pd
  by_cases h : i = j
  · subst h; simp
  · simp [Function.update_of_ne (Ne.symm h), h]

/-! ## T1 -/

lemma fluid_unit (U : Set X) (Gf : Field) (h : ∀ x ∈ U, 0 < vsq Gf vrest x) (c : ℝ) :
    FluidOK U Gf id (fun _ => c) vrest where
  he := contDiff_id
  hr := contDiffOn_const
  hv _ := contDiffOn_const
  tl := h

lemma static_of {n z : X → ℝ} (hn : ContDiff ℝ ∞ n) (hz : ContDiff ℝ ∞ z) (tn : ∀ x, pd 0 n x = 0)
    (tz : ∀ x, pd 0 z x = 0) : StaticOK Set.univ n z :=
  ⟨isOpen_univ, hn.contDiffOn, hz.contDiffOn, fun x _ => tn x, fun x _ => tz x⟩

lemma flat_static : StaticOK Set.univ (fun _ => 0) (fun _ => 0) :=
  static_of contDiff_const contDiff_const (fun x => pd_const 0 0 x) (fun x => pd_const 0 0 x)

lemma dust_static (n z : X → ℝ) : FluidOK Set.univ (stG n z) id (fun _ => 1) vrest :=
  fluid_unit _ _ (fun x _ => by rw [nn_pos]; positivity) 1

/-- T1.1 witness: unit dust at rest in flat space has a first variation that is not zero. -/
theorem fluid_variation_nonzero : ∃ (dG : Field) (Kc : Set X), Variation Set.univ dG Kc ∧ ∃ d : ℝ, d ≠ 0 ∧
    HasDerivAt (dSfl id (fun _ => 1) vrest (stG (fun _ => 0) (fun _ => 0)) dG) d 0 ∧
    d = ∫ x, ∑ m, ∑ n, -(1 / 2) * HIL1.sq (stG (fun _ => 0) (fun _ => 0)) x *
      Tfl id (fun _ => 1) vrest (stG (fun _ => 0) (fun _ => 0)) m n x * dG m n x := by
  obtain ⟨f, -, hfc, hfd, hfr, hf1⟩ :=
    exists_contDiff_tsupport_subset (n := ⊤) (Filter.univ_mem (f := nhds (0 : X)))
  have hV := (mvar_varG (U := Set.univ) hfd hfc (Set.subset_univ _) 0 0).hG
  have h := fluid_variation (st_background flat_static) hV (dust_static _ _)
  refine ⟨_, _, hV, _, ?_, h, rfl⟩
  have e : ∀ x, (∑ m, ∑ n, -(1 / 2) * HIL1.sq (stG (fun _ => 0) (fun _ => 0)) x *
      Tfl id (fun _ => 1) vrest (stG (fun _ => 0) (fun _ => 0)) m n x * (varG f 0 0).G m n x) =
      f x * (-(1 / 2) * upair 0 0 0 0) := by
    intro x
    have hT : ∀ m n, Tfl id (fun _ => 1) vrest (stG (fun _ => 0) (fun _ => 0)) m n x =
        if m = 0 ∧ n = 0 then 1 else 0 := by
      intro m n
      have hv := congrFun (nn_pos (n := fun _ => 0) (z := fun _ => 0)) x
      have hN : nF (stG (fun _ => 0) (fun _ => 0)) (fun _ => 1) vrest x = 1 := by
        unfold nF; rw [hv, sq_st]; simp
      rw [Tfl_rest]
      unfold rhoF prF
      rw [hN]
      fin_cases m <;> fin_cases n <;> simp
    simp only [hT, sq_st, varG]
    simp [Fin.sum_univ_four]; ring
  simp only [e]
  rw [MeasureTheory.integral_mul_const]
  have hpos : 0 < ∫ x, f x :=
    hfd.continuous.integral_pos_of_hasCompactSupport_nonneg_nonzero hfc
      (fun x => (hfr ⟨x, rfl⟩).1) (x := 0) (by rw [hf1]; norm_num)
  refine mul_ne_zero hpos.ne' ?_
  simp [upair]

/-- T1 twin: the matter term with the opposite sign is false. -/
theorem twin_fluid_sign : ¬ ∀ (U : Set X) (Gf : Field) (e : ℝ → ℝ) (r0 : X → ℝ) (v : Fin 4 → X → ℝ) (dG : Field)
    (Kc : Set X), Background U Gf → Variation U dG Kc → FluidOK U Gf e r0 v →
    HasDerivAt (dSfl e r0 v Gf dG)
      (∫ x, -(∑ m, ∑ n, -(1 / 2) * HIL1.sq Gf x * Tfl e r0 v Gf m n x * dG m n x)) 0 := by
  intro h
  obtain ⟨dG, Kc, hV, d, hd, h1, h2⟩ := fluid_variation_nonzero
  have h3 := h _ _ _ _ _ _ _ (st_background flat_static) hV (dust_static _ _)
  rw [MeasureTheory.integral_neg, ← h2] at h3
  have := h1.unique h3
  exact hd (by linarith)

section dust
/-- the scale factor t^(2/3) of a universe of dust. -/
def aD (t : ℝ) : ℝ := t ^ (2 / 3 : ℝ)

lemma aD_d1 {t : ℝ} (ht : 0 < t) : HasDerivAt aD (2 / 3 * t ^ (-(1 / 3) : ℝ)) t := by
  have h := Real.hasDerivAt_rpow_const (x := t) (p := 2 / 3) (Or.inl ht.ne')
  norm_num at h ⊢; exact h

lemma aD_deriv {t : ℝ} (ht : 0 < t) : deriv aD t = 2 / 3 * t ^ (-(1 / 3) : ℝ) := (aD_d1 ht).deriv

lemma aD_d2 {t : ℝ} (ht : 0 < t) : HasDerivAt (deriv aD) (-(2 / 9) * t ^ (-(4 / 3) : ℝ)) t := by
  have h := (Real.hasDerivAt_rpow_const (x := t) (p := -(1 / 3)) (Or.inl ht.ne')).const_mul (2 / 3 : ℝ)
  refine (h.congr_of_eventuallyEq ?_).congr_deriv ?_
  · filter_upwards [lt_mem_nhds ht] with s hs using aD_deriv hs
  · norm_num; ring

lemma dustData : FRWData (Set.Ioi 0) aD (fun t => t) where
  hI := isOpen_Ioi
  a_smooth := fun t ht => (Real.contDiffAt_rpow_const_of_ne (ne_of_gt ht)).contDiffWithinAt
  a_pos := fun t ht => Real.rpow_pos_of_pos ht _
  tau_smooth := contDiffOn_id
  tau_rate := fun t _ => by simp

/-- T1.5 witness: an expanding universe of dust (a = t^(2/3), clock tau = t, rest density 2/(3 K t^2)) satisfies every
hypothesis of `screened_is_einstein` and solves the equation. -/
theorem dust_universe {K : ℝ} (hK : 0 < K) :
    MBg (frwU (Set.Ioi 0)) (frwG aD) tauH lam0 ∧
    FluidOK (frwU (Set.Ioi 0)) (frwG aD) id (fun _ => 2 / (3 * K)) vrest ∧
    (∀ x ∈ frwU (Set.Ioi 0), FEQ1.Qc (frwG aD) tauH x = 1) ∧
    (∀ x ∈ frwU (Set.Ioi 0), rhoF id (fun _ => 2 / (3 * K)) vrest (frwG aD) x ≠ 0) ∧
    ∀ x ∈ frwU (Set.Ioi 0), ∀ m n, EinG (frwG aD) 0 m n x = 2 * K * Tfl id (fun _ => 2 / (3 * K)) vrest (frwG aD) m n x := by
  have hap : ∀ x ∈ frwU (Set.Ioi 0), 0 < aD (x 0) := fun x hx => dustData.a_pos _ hx
  have hq : ∀ x : X, -∑ a, ∑ b, frwG aD a b x * pd a tauH x * pd b tauH x = 1 := fun x => by
    simp [pd_tauH, frwG, ELV1.FRW.giT, Fin.sum_univ_four]
  have hv : ∀ x ∈ frwU (Set.Ioi 0), vsq (frwG aD) vrest x = 1 := fun x hx => by
    simp [vsq, vrest, low_frw (hap x hx).ne', ELV1.FRW.gT, Fin.sum_univ_four]
  have hb : Background (frwU (Set.Ioi 0)) (frwG aD) :=
    { hU := isOpen_frwU isOpen_Ioi
      smooth := fun a b => slab_smooth (giT_smooth dustData a b)
      symm := fun a b x _ => giT_symm aD (x 0) a b
      det := fun x hx => by rw [det_frw]; have := hap x hx; simp; positivity }
  have hN : ∀ x ∈ frwU (Set.Ioi 0), nF (frwG aD) (fun _ => 2 / (3 * K)) vrest x = 2 / (3 * K) / aD (x 0) ^ 3 := fun x hx => by
    unfold nF; rw [hv x hx, sq_frw (hap x hx)]; simp
  refine ⟨⟨hb, (cd_coord 0).contDiffOn, contDiffOn_const, fun x _ => by rw [hq]; exact one_pos⟩,
    fluid_unit _ _ (fun x hx => by rw [hv x hx]; exact one_pos) _, fun x _ => ?_, fun x hx => ?_, fun x hx m n => ?_⟩
  · unfold FEQ1.Qc Qf
    simp only [mat]; rw [hq]; simp
  · have := hap x hx
    unfold rhoF; rw [hN x hx, id]; positivity
  · have ht : 0 < x 0 := hx
    have ha := hap x hx
    have hρ : rhoF id (fun _ => 2 / (3 * K)) vrest (frwG aD) x = 2 / (3 * K) / aD (x 0) ^ 3 := by unfold rhoF; rw [hN x hx]; rfl
    have hp : prF id (fun _ => 2 / (3 * K)) vrest (frwG aD) x = 0 := by unfold prF; simp
    have hu : ∀ a, uF (frwG aD) vrest a x = if a = 0 then -1 else 0 := by
      intro a; unfold uF; rw [hv x hx]
      fin_cases a <;> simp [vrest, low_frw ha.ne', ELV1.FRW.gT]
    have p3 : aD (x 0) ^ 3 = x 0 ^ 2 := by
      unfold aD; rw [← Real.rpow_natCast, ← Real.rpow_mul ht.le, ← Real.rpow_natCast]; norm_num
    have r1 : deriv aD (x 0) = 2 / 3 * aD (x 0) / x 0 := by
      rw [aD_deriv ht]; unfold aD
      rw [show (-(1 / 3) : ℝ) = 2 / 3 - 1 by norm_num, Real.rpow_sub_one ht.ne']; ring
    have r2 : deriv (deriv aD) (x 0) = -(2 / 9) * aD (x 0) / x 0 ^ 2 := by
      rw [(aD_d2 ht).deriv]; unfold aD
      rw [show (-(4 / 3) : ℝ) = 2 / 3 - 1 - 1 by norm_num, Real.rpow_sub_one ht.ne', Real.rpow_sub_one ht.ne']
      field_simp
    rw [EinG_frw_closed (loc_of dustData) hx, r1, r2]
    unfold Tfl
    rw [hρ, hp, hu, hu, p3]
    have hx0 := ht.ne'
    fin_cases m <;> fin_cases n <;> simp <;> field_simp <;> ring

end dust

/-! ## T2 -/

/-- T2 witness: the non-constant static field n = x 1, z = 0 with unit dust at rest; its R_00 is not zero. -/
theorem static_witness : StaticOK Set.univ (fun x => x 1) (fun _ => 0) ∧
    FluidOK Set.univ (stG (fun x => x 1) (fun _ => 0)) id (fun _ => 1) vrest ∧
    ∀ x, RicG (stG (fun x => x 1) (fun _ => 0)) 0 0 x = Real.exp (2 * x 1) := by
  have hs : StaticOK Set.univ (fun x : X => x 1) (fun _ => 0) :=
    static_of (cd_coord 1) contDiff_const (fun x => by simp [pd_coord]) (fun x => pd_const 0 0 x)
  refine ⟨hs, dust_static _ _, fun x => ?_⟩
  rw [(ricci_static hs (Set.mem_univ x)).1]
  simp [lap_expand, dot_expand, pd_coord, pd_const]

/-- T2 twin: the 00 formula without its gradient term is false. -/
theorem twin_static_no_gradient : ¬ ∀ (U : Set X) (n z : X → ℝ), StaticOK U n z → ∀ x ∈ U,
    RicG (stG n z) 0 0 x = Real.exp (2 * n x - 2 * z x) * lap n x := by
  intro h
  obtain ⟨hs, -, h1⟩ := static_witness
  have h2 := h _ _ _ hs 0 (Set.mem_univ _)
  rw [h1] at h2
  have : lap (fun x : X => x 1) 0 = 0 := by simp [lap_expand, pd_coord, pd_const]
  rw [this, mul_zero] at h2
  exact (Real.exp_pos _).ne' h2

/-! ## T3 -/

/-- |x|^2 of the spatial position. -/
def rad2 (x : X) : ℝ := x 1 ^ 2 + x 2 ^ 2 + x 3 ^ 2

lemma rad2_cd : ContDiff ℝ ∞ rad2 := (((cd_coord 1).pow 2).add ((cd_coord 2).pow 2)).add ((cd_coord 3).pow 2)

lemma pd_rad2 (i : Fin 3) (x : X) : pd i.succ rad2 x = 2 * x i.succ := by
  unfold pd rad2
  fin_cases i <;> simp

lemma lap_rad2 (x : X) : lap rad2 x = 6 := by
  have h : ∀ i : Fin 3, pd i.succ (fun y => pd i.succ rad2 y) x = 2 := fun i => by
    rw [show (fun y => pd i.succ rad2 y) = fun y => 2 * y i.succ from funext fun y => pd_rad2 i y, pd_const_mul, pd_coord]
    simp
  unfold lap; simp only [h]; simp; norm_num

lemma dot_rad2 (x : X) : dot rad2 rad2 x = 4 * rad2 x := by
  unfold dot; simp only [pd_rad2, Fin.sum_univ_three, rad2]
  simp only [Fin.succ_zero_eq_one, show (Fin.succ 1 : Fin 4) = 2 from rfl, show (Fin.succ 2 : Fin 4) = 3 from rfl]; ring

/-- T3 witness: inside a ball of constant density r = 1 (K = 4 pi, mu = 0, gamma = 1, no pressure or internal energy)
U = -(2 pi/3)|x|^2 and N = -(4 pi^2/15)|x|^4 solve both orders. -/
theorem pn_ball : Pot Set.univ (fun x => -(2 * Real.pi / 3) * rad2 x) ∧
    Pot Set.univ (fun x => -(4 * Real.pi ^ 2 / 15) * rad2 x ^ 2) ∧
    ∀ x, A1 (4 * Real.pi) 0 (fun x => -(2 * Real.pi / 3) * rad2 x) (fun _ => 1) x = 0 ∧
      A2 (4 * Real.pi) 0 1 (fun x => -(2 * Real.pi / 3) * rad2 x) (fun x => -(4 * Real.pi ^ 2 / 15) * rad2 x ^ 2)
        (fun _ => 1) (fun _ => 0) (fun _ => 0) x = 0 := by
  have c1 : Pot Set.univ rad2 := rad2_cd.contDiffOn
  have c2 : Pot Set.univ (fun x => rad2 x ^ 2) := (rad2_cd.pow 2).contDiffOn
  refine ⟨contDiffOn_const.mul c1, contDiffOn_const.mul c2, fun x => ?_⟩
  have h1 : lap (fun x => -(2 * Real.pi / 3) * rad2 x) x = -(4 * Real.pi) := by
    have := lap_lin isOpen_univ c1 c1 (Set.mem_univ x) (-(2 * Real.pi / 3)) 0
    simp only [zero_mul, add_zero] at this
    rw [this, lap_rad2]; ring
  have h2 : lap (fun x => -(4 * Real.pi ^ 2 / 15) * rad2 x ^ 2) x = -(4 * Real.pi ^ 2 / 15) * (20 * rad2 x) := by
    have := lap_lin isOpen_univ c2 c2 (Set.mem_univ x) (-(4 * Real.pi ^ 2 / 15)) 0
    simp only [zero_mul, add_zero] at this
    rw [this, lap_sq isOpen_univ c1 (Set.mem_univ x), lap_rad2, dot_rad2]; ring
  unfold A1 A2
  rw [h1, h2]
  constructor <;> ring

/-- T3 witness with the held clock (mu = 1): U = cos(x 1) solves the empty-space first-order equation. -/
theorem pn_held_wave : Pot Set.univ (fun x => Real.cos (x 1)) ∧
    ∀ K x, A1 K 1 (fun x => Real.cos (x 1)) (fun _ => 0) x = 0 := by
  refine ⟨(Real.contDiff_cos.comp (cd_coord 1)).contDiffOn, fun K x => ?_⟩
  have h : ∀ (f : ℝ → ℝ) (i : Fin 4) (y : X), pd i (fun y : X => f (y 1)) y = if i = 1 then deriv f (y 1) else 0 := by
    intro f i y
    unfold pd
    by_cases h : i = 1
    · subst h; simp
    · simp [Function.update_of_ne (Ne.symm h), h]
  unfold A1
  simp only [lap_expand, h]
  simp [pd_const]
  have := h (fun t => -Real.sin t) 1 x
  simp at this
  rw [this]; ring

/-- T3 twin: gamma = 2 fails the off-diagonal equation on U = x 1 x 2; gamma = 1 passes. -/
theorem twin_gamma_two (K mu : ℝ) (x : X) :
    (¬ Tendsto (fun ε => Eij K mu (nE (fun y => y 1 * y 2) (fun _ => 0) ε) (zE 2 (fun y => y 1 * y 2) (fun _ => 0) ε)
      (rE (fun _ => 0) (fun _ => 0) ε) (pE (fun _ => 0) ε) 0 1 x / ε) (𝓝[≠] 0) (𝓝 0)) ∧
    Tendsto (fun ε => Eij K mu (nE (fun y => y 1 * y 2) (fun _ => 0) ε) (zE 1 (fun y => y 1 * y 2) (fun _ => 0) ε)
      (rE (fun _ => 0) (fun _ => 0) ε) (pE (fun _ => 0) ε) 0 1 x / ε) (𝓝[≠] 0) (𝓝 0) := by
  have c : Pot Set.univ (fun y : X => y 1 * y 2) := ((cd_coord 1).mul (cd_coord 2)).contDiffOn
  have c0 : Pot Set.univ (fun _ : X => (0 : ℝ)) := contDiffOn_const
  have hd : pd (Fin.succ 0) (fun y => pd (Fin.succ 1) (fun y : X => y 1 * y 2) y) x = 1 := by
    have e : (fun y : X => pd (Fin.succ 1) (fun y : X => y 1 * y 2) y) = fun y => y 1 := by
      funext y
      show pd 2 (fun y : X => y 1 * y 2) y = y 1
      rw [pdr_mul ((cd_coord 1).differentiable (by simp) y) ((cd_coord 2).differentiable (by simp) y), pd_coord, pd_coord]
      simp
    rw [e]; show pd 1 (fun y : X => y 1) x = 1
    rw [pd_coord]; simp
  constructor
  · rw [pn_ij K mu 2 isOpen_univ c c0 c0 (Set.mem_univ x) (by decide), hd]; norm_num
  · rw [pn_ij K mu 1 isOpen_univ c c0 c0 (Set.mem_univ x) (by decide)]; norm_num

/-! ## T4 -/

/-- Schwarzschild's field in isotropic coordinates (mass 2): n = ln((r-1)/(r+1)), z = 2 ln((r+1)/r). -/
def nS (r : ℝ) : ℝ := Real.log (r - 1) - Real.log (r + 1)
def zS (r : ℝ) : ℝ := 2 * (Real.log (r + 1) - Real.log r)

lemma nS_d {r : ℝ} (h : 1 < r) : HasDerivAt nS (1 / (r - 1) - 1 / (r + 1)) r :=
  (((hasDerivAt_id r).sub_const 1).log (by simp; linarith)).sub (((hasDerivAt_id r).add_const 1).log (by simp; linarith))

lemma zS_d {r : ℝ} (h : 1 < r) : HasDerivAt zS (2 * (1 / (r + 1) - 1 / r)) r :=
  ((((hasDerivAt_id r).add_const 1).log (by simp; linarith)).sub ((hasDerivAt_id r).log (by simp; linarith))).const_mul 2

lemma inv_d {r c : ℝ} (h : r + c ≠ 0) : HasDerivAt (fun s : ℝ => 1 / (s + c)) (-1 / (r + c) ^ 2) r := by
  have h1 : HasDerivAt (fun s : ℝ => (s + c)⁻¹) (-1 / (r + c) ^ 2) r := ((hasDerivAt_id r).add_const c).inv h
  simp only [one_div]; exact h1

lemma nS_d2 {r : ℝ} (h : 1 < r) : deriv (deriv nS) r = -1 / (r - 1) ^ 2 - -1 / (r + 1) ^ 2 := by
  have h1 : deriv nS =ᶠ[𝓝 r] fun s => 1 / (s + -1) - 1 / (s + 1) := by
    filter_upwards [lt_mem_nhds h] with s hs
    rw [(nS_d hs).deriv]; ring
  have h2 : HasDerivAt (fun s : ℝ => 1 / (s + -1) - 1 / (s + 1)) (-1 / (r + -1) ^ 2 - -1 / (r + 1) ^ 2) r :=
    (inv_d (by linarith)).sub (inv_d (by linarith))
  rw [h1.deriv_eq, h2.deriv]; ring

lemma zS_d2 {r : ℝ} (h : 1 < r) : deriv (deriv zS) r = 2 * (-1 / (r + 1) ^ 2 - -1 / r ^ 2) := by
  have h1 : deriv zS =ᶠ[𝓝 r] fun s => 2 * (1 / (s + 1) - 1 / (s + 0)) := by
    filter_upwards [lt_mem_nhds h] with s hs
    rw [(zS_d hs).deriv, add_zero]
  have h2 : HasDerivAt (fun s : ℝ => 2 * (1 / (s + 1) - 1 / (s + 0))) (2 * (-1 / (r + 1) ^ 2 - -1 / (r + 0) ^ 2)) r :=
    ((inv_d (by linarith)).sub (inv_d (by linarith))).const_mul 2
  rw [h1.deriv_eq, h2.deriv, add_zero]

lemma nS_cd : ContDiffOn ℝ 2 nS (Set.Ioi 1) := by
  intro r hr
  have hr : 1 < r := hr
  exact (((contDiffAt_id.sub contDiffAt_const).log (by simp; linarith)).sub
    ((contDiffAt_id.add contDiffAt_const).log (by simp; linarith))).contDiffWithinAt
lemma zS_cd : ContDiffOn ℝ 2 zS (Set.Ioi 1) := by
  intro r hr
  have hr : 1 < r := hr
  exact (contDiffAt_const.mul (((contDiffAt_id.add contDiffAt_const).log (by simp; linarith)).sub
    (contDiffAt_id.log (by simp; linarith)))).contDiffWithinAt

/-- T4 witness: at alpha = 0 Schwarzschild's field is stationary for KM3's radial action on [2, 3]. -/
theorem radial_schwarzschild : RStat (L1pair 0) 2 3 (fun r => (nS r, zS r)) := by
  rw [km3_stationary_iff 0 (by norm_num) isOpen_Ioi (V := Set.Ioi 1) (fun r hr => by
    have := hr.1; show (1:ℝ) < r; linarith) nS_cd zS_cd]
  intro r hr
  have h : 1 < r := by linarith [hr.1]
  have a1 : r - 1 ≠ 0 := by linarith
  have a2 : r + 1 ≠ 0 := by linarith
  have a3 : r ≠ 0 := by linarith
  rw [(nS_d h).deriv, (zS_d h).deriv, nS_d2 h, zS_d2 h]
  unfold DRV1.Bn DRV1.Bz
  constructor <;> field_simp <;> ring

/-- T4 witness: the field n = r, z = 0 is not stationary at alpha = 0. -/
theorem radial_not_stationary : ¬ RStat (L1pair 0) 2 3 (fun r => (r, (0:ℝ))) := by
  intro h0
  have h := (km3_stationary_iff 0 (n := fun r => r) (z := fun _ => 0) (by norm_num) isOpen_univ (Set.subset_univ _)
    contDiffOn_id contDiffOn_const).mp h0
  have h1 := (h (5 / 2) ⟨by norm_num, by norm_num⟩).2
  have e1 : deriv (id : ℝ → ℝ) = fun _ => 1 := by funext r; simp
  simp only [show (fun r : ℝ => r) = id from rfl, e1, deriv_const', deriv_const] at h1
  unfold DRV1.Bz at h1
  norm_num at h1

/-- T4 twin: the first bracket with its coefficient 2 z'^2 changed to 3 z'^2 is false. -/
theorem twin_bracket : ¬ ∀ (alpha a b : ℝ) (V : Set ℝ) (n z : ℝ → ℝ), a < b → IsOpen V → Set.Icc a b ⊆ V →
    ContDiffOn ℝ 2 n V → ContDiffOn ℝ 2 z V → (RStat (L1pair alpha) a b (fun r => (n r, z r)) →
      ∀ r ∈ Set.Ioo a b,
        DRV1.Bn alpha r (deriv n r) (deriv (deriv n) r) (deriv z r) (deriv (deriv z) r) - deriv z r ^ 2 * r ^ 2 = 0) := by
  intro h
  have hI : Set.Icc (2:ℝ) 3 ⊆ Set.Ioi 1 := fun r hr => by have := hr.1; show (1:ℝ) < r; linarith
  have h1 := h 0 2 3 _ nS zS (by norm_num) isOpen_Ioi hI nS_cd zS_cd radial_schwarzschild (5 / 2) ⟨by norm_num, by norm_num⟩
  have h2 := ((km3_stationary_iff 0 (by norm_num) isOpen_Ioi hI nS_cd zS_cd).mp radial_schwarzschild (5 / 2)
    ⟨by norm_num, by norm_num⟩).1
  rw [h2, (zS_d (by norm_num : (1:ℝ) < 5 / 2)).deriv] at h1
  norm_num at h1

/-! ## T5 -/

/-- T5 witness and twin: on KM3's own order-two solution (b = 0, d = (alpha-2)/8, alpha ≠ 2) the repaired hypothesis
holds and the hypothesis of `DRV1.coeff2_zero` (the equation holds exactly for all small e) is false. -/
theorem ansatz_meets_repaired_not_old (alpha m r : ℝ) (ha : alpha ≠ 2) (hm : m ≠ 0) (hr : r ≠ 0) (u : ℝ → ℝ)
    (hu : Continuous u) (hu0 : u 0 = 0) :
    Tendsto (fun e => Real.exp (u e) * DRV1.Bn alpha r (DRV1.aN1 e m r 0) (DRV1.aN2 e m r 0)
        (DRV1.aZ1 e m r 1 ((alpha - 2) / 8)) (DRV1.aZ2 e m r 1 ((alpha - 2) / 8)) / e ^ 2) (𝓝[≠] 0) (𝓝 0) ∧
    ¬ ∀ᶠ e in 𝓝[≠] (0:ℝ), Real.exp (u e) * DRV1.Bn alpha r (DRV1.aN1 e m r 0) (DRV1.aN2 e m r 0)
        (DRV1.aZ1 e m r 1 ((alpha - 2) / 8)) (DRV1.aZ2 e m r 1 ((alpha - 2) / 8)) = 0 := by
  refine ⟨((ansatz_order2_iff alpha 0 ((alpha - 2) / 8) m r ha hm hr u hu hu0).mpr ⟨rfl, rfl⟩).1, fun h => ?_⟩
  set C : ℝ := m ^ 3 * (alpha - 2) ^ 2 / (2 * r ^ 3) with hC
  set D : ℝ := -(m ^ 4 * (alpha - 2) ^ 2) / (8 * r ^ 4) with hD
  have hC0 : C ≠ 0 := div_ne_zero (mul_ne_zero (pow_ne_zero 3 hm) (pow_ne_zero 2 (sub_ne_zero.mpr ha)))
    (mul_ne_zero two_ne_zero (pow_ne_zero 3 hr))
  have hs : ∀ e, DRV1.Bn alpha r (DRV1.aN1 e m r 0) (DRV1.aN2 e m r 0) (DRV1.aZ1 e m r 1 ((alpha - 2) / 8))
      (DRV1.aZ2 e m r 1 ((alpha - 2) / 8)) = e ^ 3 * (C + e * D) := by
    intro e
    rw [DRV1.series_n _ _ _ _ _ _ _ hr, hC, hD]
    simp only [DRV1.eqN]; field_simp; ring
  have h1 : Tendsto (fun e : ℝ => C + e * D) (𝓝[≠] 0) (𝓝 C) := by
    have : Continuous fun e : ℝ => C + e * D := by fun_prop
    simpa using (this.tendsto 0).mono_left (nhdsWithin_le_nhds (s := {0}ᶜ))
  have h2 : Tendsto (fun e : ℝ => C + e * D) (𝓝[≠] 0) (𝓝 0) := by
    refine tendsto_const_nhds.congr' ?_
    filter_upwards [h, self_mem_nhdsWithin] with e he he0
    have he0 : e ≠ 0 := he0
    rw [hs, mul_eq_zero, mul_eq_zero] at he
    rcases he with he | he | he
    · exact absurd he (Real.exp_pos _).ne'
    · exact absurd he (pow_ne_zero 3 he0)
    · exact he.symm
  exact hC0 (tendsto_nhds_unique h1 h2)

/-! ## T6 -/

section quad
open ELV1.D3

/-- c |x|^2 on R^3. -/
def qpot (c : ℝ) (x : Fin 3 → ℝ) : ℝ := c * (x 0 ^ 2 + x 1 ^ 2 + x 2 ^ 2)

lemma qpot_cd (c : ℝ) : ContDiff ℝ 2 (qpot c) := by unfold qpot; fun_prop

lemma qpot_lap (c : ℝ) (x : Fin 3 → ℝ) : divV (fun i => pdi (qpot c) i) x = 6 * c := by
  have hp : ∀ (i : Fin 3) (y : Fin 3 → ℝ), HasFDerivAt (fun y : Fin 3 → ℝ => y i)
      (ContinuousLinearMap.proj i : (Fin 3 → ℝ) →L[ℝ] ℝ) y := fun i y =>
    (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 3 => ℝ) i).hasFDerivAt
  have h1 : ∀ i, pdi (qpot c) i = fun y => 2 * c * y i := by
    intro i; funext y
    have h : HasFDerivAt (qpot c) _ y := ((((hp 0 y).pow 2).add ((hp 1 y).pow 2)).add ((hp 2 y).pow 2)).const_mul c
    unfold pdi; rw [h.fderiv]
    fin_cases i <;> simp <;> ring
  have h2 : ∀ i : Fin 3, fderiv ℝ (fun y : Fin 3 → ℝ => 2 * c * y i) x (Pi.single i 1) = 2 * c := by
    intro i
    rw [((hp i x).const_mul (2 * c)).fderiv]; simp
  unfold divV
  simp only [h1]
  rw [sum3]
  have e0 := h2 0
  have e1 := h2 1
  have e2 := h2 2
  exact (congrArg₂ (· + ·) (congrArg₂ (· + ·) e0 e1) e2).trans (by ring)

/-- T6 witness: constant density 3/(2 pi), n = |x|^2, z = -|x|^2, alpha = 0, G = 1 is stationary. -/
theorem quad_witness : ∀ a b, IsTestU Set.univ a → IsTestU Set.univ b →
    HasDerivAt (dS3 1 0 (fun _ => 3 / (2 * Real.pi)) (qpot 1) (qpot (-1)) a b) 0 0 := by
  rw [quad3_stationary_iff 1 0 isOpen_univ continuousOn_const (qpot_cd 1) (qpot_cd (-1))]
  intro x _
  rw [qpot_lap, qpot_lap]
  have := Real.pi_pos.ne'
  constructor
  · field_simp; ring
  · ring

/-- T6 twin: with the cross coefficient 4 replaced by 3 the second equation is false. -/
theorem twin_cross_term : ¬ ∀ (G alpha : ℝ) (rho n z : (Fin 3 → ℝ) → ℝ), Continuous rho → ContDiff ℝ 2 n → ContDiff ℝ 2 z →
    (∀ a b, IsTestU Set.univ a → IsTestU Set.univ b → HasDerivAt (dS3 G alpha rho n z a b) 0 0) →
      ∀ x, 3 * divV (fun i => pdi n i) x + 4 * divV (fun i => pdi z i) x = 0 := by
  intro h
  have h1 := h 1 0 _ _ _ continuous_const (qpot_cd 1) (qpot_cd (-1)) quad_witness 0
  rw [qpot_lap, qpot_lap] at h1
  norm_num at h1

end quad

end OPR4
end
