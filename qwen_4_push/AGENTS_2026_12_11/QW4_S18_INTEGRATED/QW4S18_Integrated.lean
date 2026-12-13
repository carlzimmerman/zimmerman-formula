import BHS1.Stationary
import HIL1_SdS
import HIL1_Vacuity
import BHW1
import S18.PGHorizon
import BHS1.H.Bifurcation

/-!
# QW4 S18: the integrated gravitational first variation on the enlarged Painleve-Gullstrand chart

Row S18 of the gravity spine. The enlarged chart of `closure_2026_12_11/SPINE4_lean_foundations/S18/PGHorizon.lean`
is `D6 (pgRadii M Lam)`: `r > 0`, `w = 1 - f > 0`, `sin theta > 0`. It contains the horizon `f = 0` and the
interior `f < 0`; the static chart `D6 (US M Lam)` is a subset. On this chart:

* `pg_background`: the hole's inverse metric is an HIL1 `Background` (smooth, symmetric, det < 0).
* `EinG_pg`: HIL1's Einstein expression is A5's `Ein` there.
* `gravity_first_variation_pg` / `hilbertIntegrated_pg_derived`: the INTEGRATED gravitational first
  variation, derived from HIL1's Lean Einstein-Hilbert action difference `dS` (not supplied): for every smooth
  symmetric compactly supported variation of the inverse metric supported inside the chart, the derivative of
  `dS` at 0 is `int sqrt(-g) (G_mn + Lam g_mn) dG^mn / (4K)`. This is Carroll (4.66) with the (4.61)
  divergence dropped under compact support, on the enlarged chart.
* `hilbertIntegrated_A7_closed`: A7's `HilbertIntegrated` holds for that derived first variation, so its
  supplied function is now a theorem; `analytic_class_zero` records that A7's analytic `VarOK` class holds only
  the zero variation (HIL1's `varOK_trivial`), which is why the smooth class `VarPG` is used.
* `gravity_first_variation_zero_pg`: with `s^2 = 1` the gravity first variation vanishes.
* `sds_action_EL_pg_discharged`: PGHorizon's pointwise action equations with the pointwise Hilbert premise
  instantiated by the Lean expression `sqrt(-g) Ein / (4K)` and discharged.
* `div_integral_zero_pg`: A7's flux `J_b = -gam F'(0) sqrt(-g) g^{bc} dP_c` has `int d_b J_b = 0` on the
  enlarged chart (only the compact-support integration is needed; no boundary term survives).
* `bifurcation_excluded_from_pg_scope`: BHS1 A10's no-finite-limit theorem for the PG clock at the
  bifurcation sphere, and `pg_clock_no_continuous_extension`: the chart's clock cannot be extended
  continuously there. So every statement in this file is a black-hole-branch statement.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
-/

noncomputable section
namespace QW4S18

open BHS1.A5 BHS1.A6 BHS1.A7
open Filter Topology
open scoped ContDiff

variable {s M Lam : ℝ}

/-! ## 1. The atlas: the enlarged chart and what it excludes -/

/-- the enlarged PG chart: `r > 0`, `w = 1 - f > 0`, off the axis. -/
def pgChart (M Lam : ℝ) : Set X := D6 (SPINE4.S18.pgRadii M Lam)

/-- the static chart (A7's `US`): `0 < f < 1`, off the axis. -/
def staticChart (M Lam : ℝ) : Set X := D6 (US M Lam)

theorem pgRadii_eq_UW (M Lam : ℝ) : SPINE4.S18.pgRadii M Lam = BHW1.UW M Lam := by
  ext r
  constructor
  · intro hr
    refine ⟨hr.1, ?_⟩
    rw [fS_eq]
    linarith [hr.2]
  · intro hr
    refine ⟨hr.1, ?_⟩
    have h := hr.2
    rw [fS_eq] at h
    linarith

/-- the enlarged chart is BHW1's wide chart (the chart BHW1's stationarity theorem uses). -/
theorem pgChart_eq_wide (M Lam : ℝ) : pgChart M Lam = D6 (BHW1.UW M Lam) := by
  rw [pgChart, pgRadii_eq_UW]

theorem isOpen_pgChart (M Lam : ℝ) : IsOpen (pgChart M Lam) :=
  isOpen_D6 (SPINE4.S18.isOpen_pgRadii (M := M) (Lam := Lam))

theorem staticChart_subset_pgChart (M Lam : ℝ) : staticChart M Lam ⊆ pgChart M Lam :=
  fun _ hx => ⟨SPINE4.S18.static_subset_pgRadii hx.1, hx.2⟩

/-- for positive mass and nonnegative cosmological constant the chart covers every positive radius. -/
theorem pgChart_all_positive (hM : 0 < M) (hLam : 0 ≤ Lam) :
    SPINE4.S18.pgRadii M Lam = Set.Ioi 0 :=
  SPINE4.S18.pgRadii_eq_positive (M := M) (Lam := Lam) hM hLam

/-- a horizon point (`f = 0`, off the axis) is in the enlarged chart. -/
theorem horizon_in_pgChart {x : X} (hr : 0 < x 1) (hf : fS M Lam (x 1) = 0)
    (hθ : 0 < Real.sin (x 2)) : x ∈ pgChart M Lam :=
  ⟨SPINE4.S18.pgRadii_of_nonpos_f hr hf.le, hθ⟩

/-- an interior point (`f < 0`, off the axis) is in the enlarged chart. -/
theorem interior_in_pgChart {x : X} (hr : 0 < x 1) (hf : fS M Lam (x 1) < 0)
    (hθ : 0 < Real.sin (x 2)) : x ∈ pgChart M Lam :=
  ⟨SPINE4.S18.pgRadii_of_nonpos_f hr hf.le, hθ⟩

/-- a horizon point is NOT in the static chart: the enlargement is strict. -/
theorem horizon_not_in_staticChart {x : X} (hf : fS M Lam (x 1) = 0) :
    x ∉ staticChart M Lam := by
  intro hx
  have h := hx.1.2.1
  rw [hf] at h
  exact lt_irrefl 0 h

/-- the axis is excluded (`sin theta = 0`). -/
theorem axis_not_in_pgChart {x : X} (h : Real.sin (x 2) = 0) : x ∉ pgChart M Lam := by
  intro hx
  have h2 := hx.2
  rw [h] at h2
  exact lt_irrefl 0 h2

/-- the curvature singularity `r = 0` is excluded. -/
theorem origin_not_in_pgChart {x : X} (h : x 1 = 0) : x ∉ pgChart M Lam := by
  intro hx
  have h2 : 0 < x 1 := hx.1.1
  rw [h] at h2
  exact lt_irrefl 0 h2

/-- the degenerate radius where the PG shift stops being real (`w = 1 - f = 0`) is excluded. -/
theorem degenerate_radius_not_in_pgChart {x : X} (h : wS M Lam (x 1) = 0) :
    x ∉ pgChart M Lam := by
  intro hx
  have h2 : 0 < wS M Lam (x 1) := hx.1.2
  rw [h] at h2
  exact lt_irrefl 0 h2

theorem degenerate_radius_not_in_pgRadii {r : ℝ} (h : wS M Lam r = 0) :
    r ∉ SPINE4.S18.pgRadii M Lam := fun hr => by
  have h2 : 0 < wS M Lam r := hr.2
  rw [h] at h2
  exact lt_irrefl 0 h2

/-- the enlarged chart carries an admissible clock (FEQ1's `MBg`: smooth with timelike gradient):
the PG time `Tc = x 0`, with unit timelike gradient across `f = 0`.  Reused from BHW1's wide chart. -/
theorem pgChart_admissible_clock : FEQ1.MBg (pgChart M Lam) (HIL1.giS s M Lam) Tc FEQ1.lam0 := by
  rw [pgChart_eq_wide]
  exact BHW1.wide_background (s := s) (M := M) (Lam := Lam)

/-- the clock's gradient is timelike everywhere on the enlarged chart (from the `MBg` structure). -/
theorem pg_clock_timelike {x : X} (hx : x ∈ pgChart M Lam) :
    0 < -∑ a, ∑ b, HIL1.giS s M Lam a b x * pd a Tc x * pd b Tc x :=
  (pgChart_admissible_clock (s := s) (M := M) (Lam := Lam)).timelike x hx

/-! ## 2. The hole's geometry on the enlarged chart -/

/-- the hole's inverse metric is an HIL1 `Background` on the enlarged chart. -/
theorem pg_background : HIL1.Background (pgChart M Lam) (HIL1.giS s M Lam) :=
  HIL1.sds_background_on (s := s) (M := M) (Lam := Lam)
    (U := SPINE4.S18.pgRadii M Lam) (SPINE4.S18.isOpen_pgRadii (M := M) (Lam := Lam))
    (fun _ hr => hr.1) (fun _ hr => hr.2)

/-- on the enlarged chart HIL1's Einstein expression is A5's `Ein` (the record's closed form). -/
theorem EinG_pg {x : X} (hx : x ∈ pgChart M Lam) (m n : Fin 4) :
    HIL1.EinG (HIL1.giS s M Lam) Lam m n x = Ein (vS s M Lam) Lam m n x :=
  HIL1.EinG_sds_on (s := s) (M := M) (Lam := Lam) (U := SPINE4.S18.pgRadii M Lam)
    (SPINE4.S18.isOpen_pgRadii (M := M) (Lam := Lam)) (fun _ hr => hr.1) hx m n

/-! ## 3. The integrated gravitational first variation, derived from the action -/

/-- **the integrated gravitational first variation on the enlarged chart** (Carroll (4.66), divergence of
(4.61) dropped under compact support): for every smooth symmetric variation of the inverse metric supported
in a compact set inside `D6 (pgRadii)`, the derivative at 0 of HIL1's action difference `dS` is the integral
of `sqrt(-g) (G_mn + Lam g_mn) dG^mn / (4K)`. No first variation is supplied. -/
theorem gravity_first_variation_pg {δ : BHS1.A7.Var} {Kc : Set X}
    (hV : HIL1.Variation (pgChart M Lam) δ.G Kc) (K : ℝ) :
    HasDerivAt (HIL1.dS Lam K (HIL1.giS s M Lam) δ.G)
      (∫ x, ∑ m, ∑ n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K) *
        δ.G m n x) 0 := by
  have h := HIL1.hilbert_variation (Gf := HIL1.giS s M Lam) (U := pgChart M Lam) pg_background hV Lam K
  have he : (fun x => ∑ m, ∑ n, HIL1.sq (HIL1.giS s M Lam) x * HIL1.EinG (HIL1.giS s M Lam) Lam m n x /
        (4 * K) * δ.G m n x) =
      fun x => ∑ m, ∑ n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K) *
        δ.G m n x := by
    funext x
    by_cases hx : x ∈ pgChart M Lam
    · refine Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun n _ => ?_
      rw [EinG_pg hx]
      rfl
    · have hxK : x ∉ Kc := fun h => hx (hV.hKU h)
      have hz : ∀ m n, δ.G m n x = 0 := fun m n => (ev_zero (hV.supp m n) hxK).self_of_nhds
      simp [hz]
  rw [he] at h
  exact h

/-- a smooth, symmetric variation of all four fields, compactly supported inside the enlarged chart. -/
structure VarPG (M Lam : ℝ) (δ : BHS1.A7.Var) (Kc : Set X) : Prop where
  cG : ∀ a b, ContDiff ℝ ∞ (δ.G a b)
  cT : ContDiff ℝ ∞ δ.T
  cP : ∀ c, ContDiff ℝ ∞ (δ.P c)
  cl : ContDiff ℝ ∞ δ.lam
  hK : IsCompact Kc
  hKD : Kc ⊆ pgChart M Lam
  sG : ∀ a b, tsupport (δ.G a b) ⊆ Kc
  sT : tsupport δ.T ⊆ Kc
  sP : ∀ c, tsupport (δ.P c) ⊆ Kc
  sl : tsupport δ.lam ⊆ Kc

/-- the metric part of a `VarPG` is an HIL1 `Variation` on the enlarged chart. -/
theorem VarPG.toVariation {δ : BHS1.A7.Var} {Kc : Set X} (h : VarPG M Lam δ Kc)
    (hsym : ∀ a b x, δ.G a b x = δ.G b a x) : HIL1.Variation (pgChart M Lam) δ.G Kc where
  smooth := h.cG
  symm := hsym
  hK := h.hK
  hKU := h.hKD
  supp := h.sG

/-- A7's `HilbertIntegrated` shape, on the enlarged chart: the gravitational first variation `dSgrav` is
determined by the (4.66) integral for every smooth compactly supported symmetric variation. -/
def HilbertIntegratedPG (s M Lam K : ℝ) (dSgrav : BHS1.A7.Var → ℝ) : Prop :=
  ∀ (δ : BHS1.A7.Var) (Kc : Set X), VarPG M Lam δ Kc → (∀ a b x, δ.G a b x = δ.G b a x) →
    dSgrav δ = ∫ x, ∑ m, ∑ n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K) *
      δ.G m n x

/-- **the supplied hypothesis of `HilbertIntegrated` is now a theorem on the enlarged chart**: the
gravitational first variation is the derivative of HIL1's action difference. -/
theorem hilbertIntegrated_pg_derived (s M Lam K : ℝ) :
    HilbertIntegratedPG s M Lam K
      (fun δ => deriv (fun ε => HIL1.dS Lam K (HIL1.giS s M Lam) δ.G ε) 0) := by
  intro δ Kc hV hsym
  exact (gravity_first_variation_pg (s := s) (M := M) (Lam := Lam) (hV.toVariation hsym) K).deriv

/-- **A7's `HilbertIntegrated` holds for the derived first variation**: the analytic class `VarOK` is a
subclass of the smooth class (smoothness level weakened, static chart inside the enlarged chart), so the
premise A7 supplied is discharged at A7's own chart.  (See `analytic_class_zero` for what that class holds.) -/
theorem hilbertIntegrated_A7_closed (s M Lam K : ℝ) :
    BHS1.A7.HilbertIntegrated s M Lam K
      (fun δ => deriv (fun ε => HIL1.dS Lam K (HIL1.giS s M Lam) δ.G ε) 0) := by
  intro δ Kc hok hsym
  have hV : VarPG M Lam δ Kc :=
    { cG := fun a b => (hok.cG a b).of_le le_top
      cT := hok.cT.of_le le_top
      cP := fun c => (hok.cP c).of_le le_top
      cl := hok.cl.of_le le_top
      hK := hok.hK
      hKD := fun x hx => ⟨SPINE4.S18.static_subset_pgRadii (hok.hKD hx).1, (hok.hKD hx).2⟩
      sG := hok.sG
      sT := hok.sT
      sP := hok.sP
      sl := hok.sl }
  exact hilbertIntegrated_pg_derived s M Lam K δ Kc hV hsym

/-- A7's analytic `VarOK` class holds only the zero variation (HIL1's `varOK_trivial`): the reason the
statements above are made on the smooth class. -/
theorem analytic_class_zero {δ : BHS1.A7.Var} {Kc : Set X} (h : BHS1.A7.VarOK M Lam δ Kc) :
    (∀ a b x, δ.G a b x = 0) ∧ (∀ x, δ.T x = 0) ∧ (∀ c x, δ.P c x = 0) ∧
      ∀ x, δ.lam x = 0 :=
  HIL1.varOK_trivial h

/-- with `s^2 = 1` (the stealth hole) the gravitational first variation vanishes on the enlarged chart. -/
theorem gravity_first_variation_zero_pg (hs : s ^ 2 = 1) {δ : BHS1.A7.Var} {Kc : Set X}
    (hV : VarPG M Lam δ Kc) (hsym : ∀ a b x, δ.G a b x = δ.G b a x) (K : ℝ) :
    HasDerivAt (HIL1.dS Lam K (HIL1.giS s M Lam) δ.G) 0 0 := by
  have h := gravity_first_variation_pg (s := s) (M := M) (Lam := Lam) (hV.toVariation hsym) K
  have hz : (fun x => ∑ m, ∑ n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K) *
      δ.G m n x) = fun _ => 0 := by
    funext x
    by_cases hx : x ∈ pgChart M Lam
    · have hE : ∀ m n, Ein (vS s M Lam) Lam m n x = 0 :=
        fun m n => SPINE4.S18.sds_einstein_pg (s := s) (M := M) (Lam := Lam) hs (D6_sub hx) m n
      simp [hE]
    · have hxK : x ∉ Kc := fun h => hx (hV.hKD h)
      have hz' : ∀ m n, δ.G m n x = 0 := fun m n => (ev_zero (hV.sG m n) hxK).self_of_nhds
      simp [hz']
  rw [hz, MeasureTheory.integral_zero] at h
  exact h

/-- **the pointwise action equations on the enlarged chart with the pointwise Hilbert premise discharged.**
PGHorizon's `sds_action_EL_pg` is instantiated with the Lean expression `sqrt(-g) Ein / (4K)` for the
gravitational Euler-Lagrange density; its premise then holds by definition. -/
theorem sds_action_EL_pg_discharged (hs : s ^ 2 = 1) (mu gam K : ℝ) (W F : ℝ → ℝ) (dF0 : ℝ)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) :
    ∀ x ∈ D6 (SPINE4.S18.pgRadii M Lam),
      (∀ m n, Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K) +
          ELg mu gam K W F (vS s M Lam) m n x = 0) ∧
        ELT mu gam K W F (vS s M Lam) x = 0 ∧
          (∀ c, ELP mu gam K W F (vS s M Lam) c x = 0) ∧
            ELlam mu gam K W F (vS s M Lam) x = 0 :=
  SPINE4.S18.sds_action_EL_pg (s := s) (M := M) (Lam := Lam) hs mu gam K W F dF0 hW hW0 hF hF0
    (fun m n x => Sg (j0 (vS s M Lam) x).G * Ein (vS s M Lam) Lam m n x / (4 * K))
    (fun _ _ _ _ => rfl)

/-! ## 4. A7's compact-support flux integration on the enlarged chart -/

section flux
variable {gam dF0 : ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

lemma Jfl_contDiffOn_pg (gam dF0 : ℝ) (δ : BHS1.A7.Var) (hP : ∀ c, ContDiff ℝ ∞ (δ.P c))
    (b : Fin 4) : ContDiffOn ℝ 1 (Jfl gam dF0 (vS s M Lam) δ b) (pgChart M Lam) := by
  intro y hy
  refine ContDiffAt.contDiffWithinAt ?_
  have hv : ContDiffAt ℝ 1 (fun y : X => vS s M Lam (y 1)) y :=
    ContDiffAt.comp (g := vS s M Lam) (f := fun y : X => y 1) y
      ((SPINE4.S18.shift_contDiffAt (s := s) (M := M) (Lam := Lam) hy.1).of_le le_top)
      (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hs : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have hP1 : ∀ c, ContDiffAt ℝ 1 (δ.P c) y := fun c => ((hP c).of_le (by simp)).contDiffAt
  have h2 : ContDiffAt ℝ 1 (fun y : X => y 2) y := (contDiff_apply ℝ ℝ (2 : Fin 4)).contDiffAt
  have h1 : ContDiffAt ℝ 1 (fun y : X => y 1) y := (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hsin : ContDiffAt ℝ 1 (fun y : X => Real.sin (y 2)) y := Real.contDiff_sin.contDiffAt.comp y h2
  have hinv : ContDiffAt ℝ 1 (fun y : X => (Real.sin (y 2))⁻¹) y := hsin.inv hs
  unfold Jfl
  fin_cases b <;> simp only [Fin.sum_univ_four, sgcf, Matrix.cons_val, Fin.zero_eta, Fin.mk_one,
    Fin.reduceFinMk] <;> norm_num <;> fun_prop (disch := assumption)

lemma Jfl_supp_pg {K : Set X} (hKc : IsClosed K) (hP : ∀ c, tsupport (δ.P c) ⊆ K) (b : Fin 4) :
    tsupport (Jfl gam dF0 (vS s M Lam) δ b) ⊆ K :=
  BHS1.A7.Jfl_supp (s := s) (M := M) (Lam := Lam) gam dF0 hKc hP b

lemma Jfl_ev_zero_pg (hV : VarPG M Lam δ Kc) (b : Fin 4) {x : X} (hx : x ∉ Kc) :
    Jfl gam dF0 (vS s M Lam) δ b =ᶠ[nhds x] 0 :=
  ev_zero (Jfl_supp_pg hV.hK.isClosed hV.sP b) hx

lemma Jfl_diff_pg (hV : VarPG M Lam δ Kc) (b : Fin 4) {y : X} (hy : y ∈ pgChart M Lam) :
    DifferentiableAt ℝ (Jfl gam dF0 (vS s M Lam) δ b) y := by
  have hO : IsOpen (pgChart M Lam) := isOpen_pgChart (M := M) (Lam := Lam)
  exact ((Jfl_contDiffOn_pg gam dF0 δ hV.cP b).contDiffAt (hO.mem_nhds hy)).differentiableAt
    (by norm_num)

lemma pdJ_supp_pg (hV : VarPG M Lam δ Kc) (b : Fin 4) :
    tsupport (fun y => pd b (Jfl gam dF0 (vS s M Lam) δ b) y) ⊆ Kc := by
  refine closure_minimal (fun y hy => ?_) hV.hK.isClosed
  by_contra hyK
  exact hy (pd_ev_zero (f := Jfl gam dF0 (vS s M Lam) δ b) (Jfl_ev_zero_pg hV b hyK) b)

lemma pdJ_cont_pg (hV : VarPG M Lam δ Kc) (b : Fin 4) :
    Continuous (fun y => pd b (Jfl gam dF0 (vS s M Lam) δ b) y) := by
  have hO : IsOpen (pgChart M Lam) := isOpen_pgChart (M := M) (Lam := Lam)
  have hc : ContinuousOn (fun y => fderiv ℝ (Jfl gam dF0 (vS s M Lam) δ b) y (Pi.single b 1))
      (pgChart M Lam) :=
    ((Jfl_contDiffOn_pg gam dF0 δ hV.cP b).continuousOn_fderiv_of_isOpen hO le_rfl).clm_apply
      continuousOn_const
  refine (hc.congr fun y hy => pd_eq_fderiv (Jfl_diff_pg hV b hy) b).continuous_of_tsupport_subset hO
    ((pdJ_supp_pg hV b).trans hV.hKD)

lemma J_cont_pg (hV : VarPG M Lam δ Kc) (b : Fin 4) :
    Continuous (Jfl gam dF0 (vS s M Lam) δ b) :=
  (Jfl_contDiffOn_pg gam dF0 δ hV.cP b).continuousOn.continuous_of_tsupport_subset
    (isOpen_pgChart (M := M) (Lam := Lam)) ((Jfl_supp_pg hV.hK.isClosed hV.sP b).trans hV.hKD)

lemma J_line_pg (hV : VarPG M Lam δ Kc) (b : Fin 4) (x : X) :
    HasLineDerivAt ℝ (Jfl gam dF0 (vS s M Lam) δ b)
      (pd b (Jfl gam dF0 (vS s M Lam) δ b) x) x (Pi.single b 1) := by
  by_cases hx : x ∈ pgChart M Lam
  · rw [pd_eq_fderiv (Jfl_diff_pg hV b hx) b]
    exact (Jfl_diff_pg hV b hx).hasFDerivAt.hasLineDerivAt _
  · have hxK : x ∉ Kc := fun h => hx (hV.hKD h)
    have h0 : Jfl gam dF0 (vS s M Lam) δ b =ᶠ[nhds x] 0 := Jfl_ev_zero_pg hV b hxK
    rw [pd_ev_zero h0 b]
    have : HasFDerivAt (Jfl gam dF0 (vS s M Lam) δ b) (0 : X →L[ℝ] ℝ) x :=
      (hasFDerivAt_const (0 : ℝ) x).congr_of_eventuallyEq h0
    simpa using this.hasLineDerivAt (Pi.single b 1)

/-- **A7's flux integration extended to the enlarged chart**: the dropped total derivative of the matter
integration by parts integrates to zero.  Only compact support inside the chart is used; no boundary term
at `f = 0` survives because `f = 0` is interior to the chart. -/
theorem div_integral_zero_pg (hV : VarPG M Lam δ Kc) (b : Fin 4) :
    ∫ x, pd b (Jfl gam dF0 (vS s M Lam) δ b) x = 0 := by
  have hJc : HasCompactSupport (Jfl gam dF0 (vS s M Lam) δ b) :=
    hV.hK.of_isClosed_subset (isClosed_tsupport _) (Jfl_supp_pg hV.hK.isClosed hV.sP b)
  have hdc : HasCompactSupport (fun y => pd b (Jfl gam dF0 (vS s M Lam) δ b) y) :=
    hV.hK.of_isClosed_subset (isClosed_tsupport _) (pdJ_supp_pg hV b)
  have iJ : MeasureTheory.Integrable (Jfl gam dF0 (vS s M Lam) δ b) :=
    (J_cont_pg hV b).integrable_of_hasCompactSupport hJc
  have idJ : MeasureTheory.Integrable (fun y => pd b (Jfl gam dF0 (vS s M Lam) δ b) y) :=
    (pdJ_cont_pg hV b).integrable_of_hasCompactSupport hdc
  have h := integral_bilinear_hasLineDerivAt_right_eq_neg_left_of_integrable (μ := MeasureTheory.volume)
    (f := Jfl gam dF0 (vS s M Lam) δ b) (f' := fun x => pd b (Jfl gam dF0 (vS s M Lam) δ b) x)
    (g := fun _ => (1 : ℝ)) (g' := fun _ => (0 : ℝ)) (v := Pi.single b 1)
    (B := ContinuousLinearMap.mul ℝ ℝ) (by simpa using idJ) (by simp) (by simpa using iJ)
    (fun x _ => J_line_pg hV b x)
    (fun x _ => by simpa using ((hasFDerivAt_const (1 : ℝ) x).hasLineDerivAt (Pi.single b (1 : ℝ))))
  simp at h
  linarith

end flux

/-! ## 5. Scope: the black-hole branch only (BHS1 A10) -/

/-- **BHS1 A10 restated**: the s = +1 PG clock has no finite limit at the bifurcation sphere. -/
theorem pg_clock_no_limit_at_bifurcation (hM : 0 < M) :
    ¬ ∃ L : ℝ, Filter.Tendsto (fun r => BHS1H.A10.Tp M 0 r) (nhdsWithin (2 * M) (Set.Ioi (2 * M))) (𝓝 L) :=
  BHS1H.A10.no_limit_Tp (M := M) hM

/-- **BHS1 A10 restated**: the s = -1 PG clock has no finite limit at the bifurcation sphere. -/
theorem pg_clock_minus_no_limit_at_bifurcation (hM : 0 < M) :
    ¬ ∃ L : ℝ, Filter.Tendsto (fun r => BHS1H.A10.Tm M 0 r) (nhdsWithin (2 * M) (Set.Ioi (2 * M))) (𝓝 L) :=
  BHS1H.A10.no_limit_Tm (M := M) hM

/-- the PG clock blows up along the bifurcation path (A10's `bifurcation_path`, s = +1 part). -/
theorem pg_clock_tendsto_atBot (hM : 0 < M) :
    Filter.Tendsto (fun r => BHS1H.A10.Tp M 0 r) (nhdsWithin (2 * M) (Set.Ioi (2 * M))) Filter.atBot :=
  (BHS1H.A10.bifurcation_path (M := M) hM).2.2.1

/-- **the exclusion, stated for the record**: no continuous extension of the PG clock to the bifurcation
sphere exists, so no PG-chart statement of this lane is a statement about the bifurcation sphere; the chart
and every theorem above cover the black-hole branch only. -/
theorem pg_clock_no_continuous_extension (hM : 0 < M) :
    (∀ T : ℝ → ℝ, ContinuousAt T (2 * M) →
        ¬ Filter.Tendsto (fun r => BHS1H.A10.Tp M 0 r) (nhdsWithin (2 * M) (Set.Ioi (2 * M))) (𝓝 (T (2 * M)))) ∧
      (∀ T : ℝ → ℝ, ContinuousAt T (2 * M) →
        ¬ Filter.Tendsto (fun r => BHS1H.A10.Tm M 0 r) (nhdsWithin (2 * M) (Set.Ioi (2 * M))) (𝓝 (T (2 * M)))) := by
  constructor
  · intro T _ h
    exact pg_clock_no_limit_at_bifurcation (M := M) hM ⟨T (2 * M), h⟩
  · intro T _ h
    exact pg_clock_minus_no_limit_at_bifurcation (M := M) hM ⟨T (2 * M), h⟩

/-- the scope predicate every statement of this lane carries: the chart is `D6 (pgRadii M Lam)`, the
black-hole branch; the bifurcation sphere is not part of it (`pg_clock_no_continuous_extension`). -/
def BlackHoleBranchOnly (M Lam : ℝ) : Prop :=
  ∀ x ∈ pgChart M Lam, 0 < x 1 ∧ wS M Lam (x 1) > 0 ∧ 0 < Real.sin (x 2)

theorem blackHoleBranchOnly_holds (M Lam : ℝ) : BlackHoleBranchOnly M Lam :=
  fun _ hx => ⟨hx.1.1, hx.1.2, hx.2⟩

/-- the frozen name of the s = +1 exclusion. -/
theorem no_pg_clock_limit_at_bifurcation (hM : 0 < M) :
    ¬ ∃ L : ℝ, Filter.Tendsto (fun r => BHS1H.A10.Tp M 0 r) (nhdsWithin (2 * M) (Set.Ioi (2 * M))) (𝓝 L) :=
  pg_clock_no_limit_at_bifurcation (M := M) hM

/-- **the bifurcation exclusion, in the form the atlas and the integrated-variation statement carry it**:
the PG clock has no finite limit at the bifurcation sphere and runs to `-infinity` along the slice `t = 0`
(A10).  So `D6 (pgRadii M Lam)` and every theorem in this file describe the black-hole branch only. -/
theorem bifurcation_excluded_from_pg_scope (hM : 0 < M) :
    (¬ ∃ L : ℝ, Filter.Tendsto (fun r => BHS1H.A10.Tp M 0 r) (nhdsWithin (2 * M) (Set.Ioi (2 * M))) (𝓝 L)) ∧
      (¬ ∃ L : ℝ, Filter.Tendsto (fun r => BHS1H.A10.Tm M 0 r) (nhdsWithin (2 * M) (Set.Ioi (2 * M))) (𝓝 L)) ∧
        Filter.Tendsto (fun r => BHS1H.A10.Tp M 0 r) (nhdsWithin (2 * M) (Set.Ioi (2 * M))) Filter.atBot :=
  ⟨no_pg_clock_limit_at_bifurcation (M := M) hM,
    pg_clock_minus_no_limit_at_bifurcation (M := M) hM, pg_clock_tendsto_atBot (M := M) hM⟩

/-! ## 6. Reuse: FEQ1 differentiation under the integral and BHW1 stationarity on this chart -/

/-- a `VarPG` variation is an FEQ1 `MVar` on BHW1's wide chart (the same chart, by `pgRadii_eq_UW`). -/
theorem VarPG.toMVarWide {δ : BHS1.A7.Var} {Kc : Set X} (h : VarPG M Lam δ Kc)
    (hsym : ∀ a b x, δ.G a b x = δ.G b a x) : FEQ1.MVar (D6 (BHW1.UW M Lam)) δ Kc where
  hG :=
    { smooth := h.cG
      symm := hsym
      hK := h.hK
      hKU := fun x hx => by
        have hx' := h.hKD hx
        exact ⟨by rw [← pgRadii_eq_UW]; exact hx'.1, hx'.2⟩
      supp := h.sG }
  cT := h.cT
  cP := h.cP
  cl := h.cl
  sT := h.sT
  sP := h.sP
  sl := h.sl

/-- **differentiation under the integral on the enlarged chart** (FEQ1's general theorem at the wide
chart): the matter action difference of the P = 0 sector has derivative the integral of its Euler-Lagrange
densities, for every smooth compactly supported variation. -/
theorem matter_hasDeriv_pg (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hWc : Continuous W)
    (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0)
    (hF0 : F 0 = 0) (hV : VarPG M Lam δ Kc) (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    HasDerivAt (fun ε => FEQ1.dSm mu gam K W F (HIL1.giS s M Lam) Tc FEQ1.lam0 δ ε)
      (∫ x, FEQ1.DmVal mu gam K W F dF0 (HIL1.giS s M Lam) Tc FEQ1.lam0 δ x) 0 :=
  FEQ1.matter_variation mu gam K hWc hFc hW hW0 hF hF0
    (BHW1.wide_background (s := s) (M := M) (Lam := Lam)) (hV.toMVarWide hsym)

/-- **BHW1 stationarity on the enlarged chart, in this lane's vocabulary**: the total action of (A) is
stationary at the stealth hole for every smooth compactly supported variation on the enlarged chart. -/
theorem total_stationary_pg (hs : s ^ 2 = 1) (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ}
    (hWc : Continuous W) (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0)
    (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hV : VarPG M Lam δ Kc)
    (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    HasDerivAt (fun ε => FEQ1.dStot Lam mu gam K W F (HIL1.giS s M Lam) Tc FEQ1.lam0 δ ε) 0 0 :=
  BHW1.wide_total_stationary (s := s) (M := M) (Lam := Lam) hs mu gam K hWc hFc hW hW0 hF hF0
    (hV.toMVarWide hsym)

/-! ## 7. Axiom report -/

#print axioms pgRadii_eq_UW
#print axioms pgChart_eq_wide
#print axioms isOpen_pgChart
#print axioms staticChart_subset_pgChart
#print axioms pgChart_all_positive
#print axioms horizon_in_pgChart
#print axioms interior_in_pgChart
#print axioms horizon_not_in_staticChart
#print axioms axis_not_in_pgChart
#print axioms origin_not_in_pgChart
#print axioms degenerate_radius_not_in_pgChart
#print axioms pgChart_admissible_clock
#print axioms pg_clock_timelike
#print axioms pg_background
#print axioms EinG_pg
#print axioms gravity_first_variation_pg
#print axioms hilbertIntegrated_pg_derived
#print axioms hilbertIntegrated_A7_closed
#print axioms analytic_class_zero
#print axioms gravity_first_variation_zero_pg
#print axioms sds_action_EL_pg_discharged
#print axioms Jfl_contDiffOn_pg
#print axioms div_integral_zero_pg
#print axioms pg_clock_no_limit_at_bifurcation
#print axioms pg_clock_minus_no_limit_at_bifurcation
#print axioms pg_clock_tendsto_atBot
#print axioms pg_clock_no_continuous_extension
#print axioms blackHoleBranchOnly_holds
#print axioms no_pg_clock_limit_at_bifurcation
#print axioms bifurcation_excluded_from_pg_scope
#print axioms matter_hasDeriv_pg
#print axioms total_stationary_pg

end QW4S18
