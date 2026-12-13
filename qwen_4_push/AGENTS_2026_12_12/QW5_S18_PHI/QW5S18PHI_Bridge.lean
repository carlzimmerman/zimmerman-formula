import QW4S18_Integrated
import QW4S18_MatterPG
import FEQ1_Defs

/-!
# QW5 S18_PHI (1/2): the density bridge `A7.Phi <-> FEQ1.vj` on the enlarged PG chart

The record's last named open step on row S18 (`QW4_S18_INTEGRATED` REPORT, OPEN item 1; DEPARTURES D3) is the
A7-`Phi` interchange port: the formal bridge `A7.Phi = FEQ1.vj`-density plus `Phi_cont` / `lip_bound` on the
enlarged chart `D6 (pgRadii M Lam)`.

This file proves the BRIDGE and nothing else:

* `Jp_eq_vj` — A7's varied jet `Jp v δ (ε,x) = jline (j0 v x) (kj δ x) ε` IS FEQ1's varied configuration jet
  `FEQ1.vj Gf tau lam δ ε x` at `Gf = gi (vS s M Lam)`, `tau = Tc`, `lam = lam0`, on the enlarged chart.
  The analytic content is derivative-of-sum algebra for the varied jet: `pd` of a sum with a constant
  multiple, and `pd` of the clock's second derivative slot.
* `Phi_eq_vj` — the density bridge: A7's `Phi` is FEQ1's density `Ldens` evaluated on that jet. The
  identification is EXACT: no factor.
* `densityFactor_pos`, `densityFactor_eq`, `Sg_j0_pg` — the density factor `Sg G = sqrt(-g)^{-1}` of the
  matter density is positive wherever the metric is Lorentzian, is ONE AND THE SAME function on both sides of
  the bridge (no rescaling), and on the enlarged chart at the hole's background it equals `r^2 sin θ > 0`.
* `vj_off` — outside the variation's support the varied configuration jet is the background jet.
* `witness_varPG`, `witness_density_hypotheses` — witnesses: the smooth class is not empty (a bump at a
  chart point) and the density hypotheses (`W(0) = F(0) = 0`, `F'(0) = 1`, continuity, `W ≡ 0`) are realised.

The port itself (`Phi_cont_pg`, `lip_bound_pg`, `action_hasDeriv_pg`, the interchange) is in
`QW5S18PHI.lean`, which imports this file.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes
no gate word.
-/

noncomputable section
namespace QW5.S18Phi

open BHS1.A5 BHS1.A6 BHS1.A7
open QW4S18
open Filter Topology
open scoped ContDiff

variable {s M Lam : ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

/-! ## 1. `pd` algebra: derivative of a sum with a constant multiple -/

/-- line differentiability at `x` along the coordinate `i`, from differentiability at `x`. -/
lemma dline_at {f : X → ℝ} {x : X} (hf : DifferentiableAt ℝ f x) (i : Fin 4) :
    DifferentiableAt ℝ (fun t => f (Function.update x i t)) (x i) := by
  have hf' : DifferentiableAt ℝ f (Function.update x i (x i)) := by
    rw [Function.update_eq_self]; exact hf
  exact hf'.comp (x i) (hasDerivAt_update x i (x i)).differentiableAt

/-- a `C^∞` function is differentiable (the order proof `∞ ≠ 0` is discharged by `simp`). -/
lemma contDiff_infty_differentiable {f : X → ℝ} (hf : ContDiff ℝ ∞ f) : Differentiable ℝ f :=
  hf.differentiable (by simp)

/-- `pd i (f + c * g) = pd i f + c * pd i g` where both line functions are differentiable. -/
lemma pd_add_mul {f g : X → ℝ} {x : X} (i : Fin 4) (c : ℝ)
    (hf : DifferentiableAt ℝ (fun t => f (Function.update x i t)) (x i))
    (hg : DifferentiableAt ℝ (fun t => g (Function.update x i t)) (x i)) :
    pd i (fun y => f y + c * g y) x = pd i f x + c * pd i g x := by
  unfold pd
  exact (hf.hasDerivAt.add (hg.hasDerivAt.const_mul c)).deriv

/-- a smooth function's coordinate derivative is smooth (for the double `pd` of the clock slot). -/
lemma contDiff_pd {f : X → ℝ} (hf : ContDiff ℝ ∞ f) (i : Fin 4) :
    ContDiff ℝ ∞ (fun y => pd i f y) := by
  have h : (fun y => pd i f y) = fun y => fderiv ℝ f y (Pi.single i 1) :=
    funext fun y => pd_eq_fderiv (hf.differentiable (by simp) y) i
  rw [h]
  exact (hf.fderiv_right le_rfl).clm_apply contDiff_const

/-- the clock's coordinate derivative is the constant `1` (or `0`): its line function is differentiable. -/
lemma diff_line_Tc (i : Fin 4) (x : X) :
    DifferentiableAt ℝ (fun t => Tc (Function.update x i t)) (x i) := by
  by_cases h : i = 0
  · subst h
    simpa [Tc] using (differentiableAt_id (x 0) : DifferentiableAt ℝ (fun t : ℝ => t) (x 0))
  · have hc : (fun t => Tc (Function.update x i t)) = fun _ => x 0 := by
      funext t
      unfold Tc
      rw [Function.update_of_ne (Ne.symm h)]
    rw [hc]
    exact differentiableAt_const _

lemma fun_pd_Tc_const (i : Fin 4) :
    (fun y : X => pd i Tc y) = fun _ => if i = 0 then (1 : ℝ) else 0 :=
  funext fun y => pdT i y

/-! ## 2. `Jet` extensionality (the record's `Jet` carries no `@[ext]` lemma) -/

lemma jet_ext {j k : Jet} (hG : j.G = k.G) (hdG : j.dG = k.dG) (hT1 : j.T1 = k.T1)
    (hT2 : j.T2 = k.T2) (hP : j.P = k.P) (hdP : j.dP = k.dP) (hlam : j.lam = k.lam) : j = k := by
  obtain ⟨G1, dG1, T11, T21, P1, dP1, l1⟩ := j
  obtain ⟨G2, dG2, T12, T22, P2, dP2, l2⟩ := k
  simp only [Jet.mk.injEq]
  exact ⟨hG, hdG, hT1, hT2, hP, hdP, hlam⟩

/-! ## 3. The metric components are `C^1` on the enlarged chart -/

/-- `gi (vS s M Lam)` is `C^1` on `D6 (pgRadii M Lam)` (the record's static-chart lemma with `US` replaced
by the enlarged radial domain; only `r ≠ 0` and `sin θ ≠ 0` are used). -/
lemma gi_contDiffOn_pg (a b : Fin 4) : ContDiffOn ℝ 1 (gi (vS s M Lam) a b) (pgChart M Lam) := by
  intro y hy
  refine ContDiffAt.contDiffWithinAt ?_
  have hv : ContDiffAt ℝ 1 (fun y : X => vS s M Lam (y 1)) y :=
    ContDiffAt.comp (g := vS s M Lam) (f := fun y : X => y 1) y
      ((SPINE4.S18.shift_contDiffAt (s := s) (M := M) (Lam := Lam) hy.1).of_le le_top)
      (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hs : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have hr : y 1 ≠ 0 := hy.1.1.ne'
  have h2 : ContDiffAt ℝ 1 (fun y : X => y 2) y := (contDiff_apply ℝ ℝ (2 : Fin 4)).contDiffAt
  have h1 : ContDiffAt ℝ 1 (fun y : X => y 1) y := (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hsin : ContDiffAt ℝ 1 (fun y : X => Real.sin (y 2)) y := Real.contDiff_sin.contDiffAt.comp y h2
  have hr2 : ContDiffAt ℝ 1 (fun y : X => (y 1 ^ 2)⁻¹) y := (h1.pow 2).inv (pow_ne_zero 2 hr)
  have hrs : ContDiffAt ℝ 1 (fun y : X => (y 1 ^ 2 * Real.sin (y 2) ^ 2)⁻¹) y :=
    ((h1.pow 2).mul (hsin.pow 2)).inv (mul_ne_zero (pow_ne_zero 2 hr) (pow_ne_zero 2 hs))
  have hs2 : Real.sin (y 2) ^ 2 ≠ 0 := pow_ne_zero 2 hs
  have hr2' : y 1 ^ 2 ≠ 0 := pow_ne_zero 2 hr
  rw [gi_eq]
  fin_cases a <;> fin_cases b <;>
    simp only [gicf, Matrix.cons_val, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk] <;>
    norm_num <;> fun_prop (disch := assumption)

/-! ## 4. The bridge: `A7.Jp = FEQ1.vj` (F1) -/

/-- **F1, the jet bridge.** A7's varied jet at the enlarged chart is exactly FEQ1's varied configuration jet
for the hole's data: `Gf = gi (vS s M Lam)`, `tau = Tc`, `lam = lam0`.  Every slot: the inverse metric is
`lineM = vary`, its coordinate derivative is `pd` of the sum, the clock slopes are `pd` of `Tc + ε δT`, the
clock's second derivative slot is the outer `pd` of the inner sum, `P` is `0 + ε δP`, `dP` is `ε` times the
`pd`, and `lambda` is `0 + ε δlam`. -/
theorem Jp_eq_vj (hV : VarPG M Lam δ Kc) {x : X} (hx : x ∈ pgChart M Lam) (ε : ℝ) :
    Jp (vS s M Lam) δ (ε, x) = FEQ1.vj (gi (vS s M Lam)) Tc FEQ1.lam0 δ ε x := by
  have hgi : ∀ a b, DifferentiableAt ℝ (gi (vS s M Lam) a b) x := fun a b =>
    ((gi_contDiffOn_pg (s := s) (M := M) (Lam := Lam) a b).contDiffAt
      ((isOpen_pgChart (M := M) (Lam := Lam)).mem_nhds hx)).differentiableAt (by norm_num)
  have hGd : ∀ c a b, DifferentiableAt ℝ (fun t => δ.G a b (Function.update x c t)) (x c) :=
    fun c a b => dline (contDiff_infty_differentiable (hV.cG a b)) c x (x c)
  have hTd : ∀ a, DifferentiableAt ℝ (fun t => δ.T (Function.update x a t)) (x a) :=
    fun a => dline (contDiff_infty_differentiable hV.cT) a x (x a)
  have hPd : ∀ b c, DifferentiableAt ℝ (fun t => δ.P c (Function.update x b t)) (x b) :=
    fun b c => dline (contDiff_infty_differentiable (hV.cP c)) b x (x b)
  refine jet_ext ?_ ?_ ?_ ?_ ?_ ?_ ?_
  · -- G : lineM against vary
    funext a b
    simp only [Jp, jline, kj, j0, FEQ1.vj, FEQ1.cj, HIL1.vary, HIL1.mat, lineM]
  · -- dG : pd of the sum
    funext c a b
    simp only [Jp, jline, kj, j0, FEQ1.vj, FEQ1.cj]
    have hvar : HIL1.vary (gi (vS s M Lam)) δ.G ε a b =
        fun y => gi (vS s M Lam) a b y + ε * δ.G a b y := rfl
    rw [hvar]
    exact (pd_add_mul c ε (dline_at (hgi a b) c) (hGd c a b)).symm
  · -- T1 : pd of Tc + eps dT
    funext a
    simp only [Jp, jline, kj, j0, FEQ1.vj, FEQ1.cj]
    exact (pd_add_mul a ε (diff_line_Tc a x) (hTd a)).symm
  · -- T2 : the outer pd of the inner sum
    funext a b
    simp only [Jp, jline, kj, j0, FEQ1.vj, FEQ1.cj]
    have htau : (fun y => pd b (fun z => Tc z + ε * δ.T z) y) =
        fun y => pd b Tc y + ε * pd b δ.T y := by
      funext y
      exact pd_add_mul b ε (diff_line_Tc b y) (dline (contDiff_infty_differentiable hV.cT) b y (y b))
    rw [htau]
    have hf : DifferentiableAt ℝ (fun t => (fun y => pd b Tc y) (Function.update x a t)) (x a) := by
      have hc : (fun t => (fun y => pd b Tc y) (Function.update x a t)) =
          fun _ => (if b = 0 then (1 : ℝ) else 0) := by
        funext t; exact pdT b (Function.update x a t)
      rw [hc]; exact differentiableAt_const _
    exact (pd_add_mul a ε hf
      (dline (contDiff_infty_differentiable (contDiff_pd hV.cT b)) a x (x a))).symm
  · -- P : 0 + eps dP
    funext c
    simp [Jp, jline, kj, j0, FEQ1.vj, FEQ1.cj]
  · -- dP : pd of eps dP
    funext b c
    simp only [Jp, jline, kj, j0, FEQ1.vj, FEQ1.cj]
    rw [pd_const_mul]
    simp
  · -- lam : 0 + eps dlam
    simp [Jp, jline, kj, j0, FEQ1.vj, FEQ1.cj, FEQ1.lam0]

/-- **F2, the density bridge.** A7's `Phi` is FEQ1's matter density `Ldens` of action (A) evaluated on the
varied configuration jet `vj`: the identification is EXACT, with no factor. -/
theorem Phi_eq_vj (mu gam K : ℝ) (W F : ℝ → ℝ) (hV : VarPG M Lam δ Kc) {x : X}
    (hx : x ∈ pgChart M Lam) (ε : ℝ) :
    Phi mu gam K W F (vS s M Lam) δ (ε, x) =
      Ldens mu gam K W F (FEQ1.vj (gi (vS s M Lam)) Tc FEQ1.lam0 δ ε x) := by
  unfold Phi
  rw [Jp_eq_vj hV hx ε]

/-! ## 5. The density factor `Sg` (F3): positivity, constancy across the bridge, chart value -/

/-- the density factor of the matter density: the inverse volume element `sqrt(-g)^{-1} = Sg G`. -/
def densityFactor (G : M4) : ℝ := Sg G

/-- **F3a.** The density factor is positive wherever the metric is Lorentzian. -/
theorem densityFactor_pos {G : M4} (hd : det4 G < 0) : 0 < densityFactor G := by
  unfold densityFactor Sg
  exact inv_pos.mpr (Real.sqrt_pos.mpr (neg_pos.mpr hd))

/-- **F3b, constancy across the bridge.** The factor is ONE AND THE SAME function on both sides: the
bridge is an identity of jets, so the density factor is not rescaled (it equals itself, not `c * Sg`). -/
theorem densityFactor_eq (hV : VarPG M Lam δ Kc) {x : X} (hx : x ∈ pgChart M Lam) (ε : ℝ) :
    densityFactor (Jp (vS s M Lam) δ (ε, x)).G =
      densityFactor (FEQ1.vj (gi (vS s M Lam)) Tc FEQ1.lam0 δ ε x).G := by
  unfold densityFactor
  rw [Jp_eq_vj hV hx ε]

/-- **F3c.** On the enlarged chart the background density factor of the hole is `r^2 sin θ`. -/
theorem Sg_j0_pg {x : X} (hx : x ∈ pgChart M Lam) :
    Sg (j0 (vS s M Lam) x).G = x 1 ^ 2 * Real.sin (x 2) :=
  Sg_j0 (vS s M Lam) x hx.1.1.ne' hx.2

/-- the background density factor is positive on the enlarged chart: `r^2 sin θ > 0`. -/
theorem densityFactor_j0_pg_pos {x : X} (hx : x ∈ pgChart M Lam) :
    0 < densityFactor (j0 (vS s M Lam) x).G := by
  unfold densityFactor
  rw [Sg_j0_pg hx]
  exact mul_pos (pow_pos hx.1.1 2) hx.2

/-! ## 6. The background density vanishes (the `P = 0` sector at the stealth background) -/

/-- `FEQ1.bj` at the hole's data is A7's background jet `j0`. -/
lemma bj_eq_j0 (x : X) :
    FEQ1.bj (gi (vS s M Lam)) Tc FEQ1.lam0 x = j0 (vS s M Lam) x := by
  refine jet_ext ?_ ?_ ?_ ?_ ?_ ?_ ?_
  · rfl
  · rfl
  · rfl
  · rfl
  · funext c; simp [FEQ1.bj, FEQ1.cj, j0]
  · funext b c
    simp only [FEQ1.bj, FEQ1.cj, j0]
    exact pd_const 0 b x
  · simp [FEQ1.bj, FEQ1.cj, j0, FEQ1.lam0]

/-- the background density of action (A) vanishes at `P = 0` on the hole, given `W(0) = F(0) = 0`. -/
lemma Ldens_j0_zero (mu gam K : ℝ) (W F : ℝ → ℝ) (hW0 : W 0 = 0) (hF0 : F 0 = 0) (x : X) :
    Ldens mu gam K W F (j0 (vS s M Lam) x) = 0 := by
  rw [Ldens_P0 mu gam K W F _ rfl rfl, hW0, hF0]
  simp only [Lmu]
  have h1 : Qf (j0 (vS s M Lam) x).G (j0 (vS s M Lam) x).T1 = 1 := Q_j0 _ x
  rw [h1]
  ring

/-! ## 7. Outside the support the varied configuration jet is the background jet -/

/-- outside the variation's compact support the FEQ1 jet `vj` is the background jet `j0` (the fields and all
their coordinate derivatives vanish there; `pd_congr` on the open complement of `Kc`). -/
lemma vj_off (hV : VarPG M Lam δ Kc) {x : X} (hx : x ∉ Kc) (ε : ℝ) :
    FEQ1.vj (gi (vS s M Lam)) Tc FEQ1.lam0 δ ε x = j0 (vS s M Lam) x := by
  have hD : IsOpen Kcᶜ := hV.hK.isClosed.isOpen_compl
  have hG : ∀ a b, δ.G a b =ᶠ[nhds x] 0 := fun a b => ev_zero (hV.sG a b) hx
  have hT : δ.T =ᶠ[nhds x] 0 := ev_zero hV.sT hx
  have hP : ∀ c, δ.P c =ᶠ[nhds x] 0 := fun c => ev_zero (hV.sP c) hx
  have hl : δ.lam =ᶠ[nhds x] 0 := ev_zero hV.sl hx
  have e1 : ∀ a b, δ.G a b x = 0 := fun a b => (hG a b).self_of_nhds
  have e3 : ∀ a, pd a δ.T x = 0 := fun a => pd_ev_zero hT a
  have e5 : ∀ c, δ.P c x = 0 := fun c => (hP c).self_of_nhds
  have e7 : δ.lam x = 0 := hl.self_of_nhds
  have hzero : ∀ (f : X → ℝ), f =ᶠ[nhds x] 0 → ∀ i : Fin 4, pd i f x = 0 := fun f hf i => pd_ev_zero hf i
  refine jet_ext ?_ ?_ ?_ ?_ ?_ ?_ ?_
  · -- G
    funext a b
    simp only [FEQ1.vj, FEQ1.cj, HIL1.vary, HIL1.mat, j0, e1, mul_zero, add_zero]
  · -- dG
    funext c a b
    simp only [FEQ1.vj, FEQ1.cj, HIL1.mat, j0]
    rw [pd_congr hD (D := Kcᶜ) (G := gi (vS s M Lam) a b) (fun y hy => by
      have hy0 : δ.G a b y = 0 := (ev_zero (hV.sG a b) hy).self_of_nhds
      have hvar : HIL1.vary (gi (vS s M Lam)) δ.G ε a b y =
          gi (vS s M Lam) a b y + ε * δ.G a b y := rfl
      rw [hvar, hy0]; ring) hx]
  · -- T1
    funext a
    simp only [FEQ1.vj, FEQ1.cj, j0]
    rw [pd_congr hD (D := Kcᶜ) (G := Tc) (fun y hy => by
      have hy0 : δ.T y = 0 := (ev_zero hV.sT hy).self_of_nhds
      rw [hy0]; ring) hx]
  · -- T2
    funext a b
    simp only [FEQ1.vj, FEQ1.cj, j0]
    rw [pd_congr hD (D := Kcᶜ) (G := fun y => pd b Tc y) (fun y hy => by
      have hy0 : δ.T y = 0 := (ev_zero hV.sT hy).self_of_nhds
      exact pd_congr (i := b) hD (D := Kcᶜ) (F := fun z => Tc z + ε * δ.T z) (G := Tc) (fun z hz => by
        have hz0 : δ.T z = 0 := (ev_zero hV.sT hz).self_of_nhds
        rw [hz0]; ring) hy) hx]
  · -- P
    funext c
    simp [FEQ1.vj, FEQ1.cj, j0, e5 c]
  · -- dP
    funext b c
    simp only [FEQ1.vj, FEQ1.cj, j0]
    rw [pd_const_mul]
    simp [hzero (δ.P c) (hP c) b]
  · -- lam
    simp [FEQ1.vj, FEQ1.cj, FEQ1.lam0, j0, e7]

/-! ## 8. Witnesses -/

/-- **F10, witness for the hypothesis class.** The smooth class `VarPG` is not empty of non-zero members at
any point of the enlarged chart: a `ContDiffBump` in the `(0,0)` metric slot, supported in a closed ball
inside the chart, with the clock, `P` and `lambda` slots zero. -/
theorem witness_varPG {x : X} (hx : x ∈ pgChart 1 0) :
    ∃ (δ : Var) (Kc : Set X), VarPG 1 0 δ Kc ∧ δ.G 0 0 x ≠ 0 := by
  obtain ⟨e, he, hball⟩ := Metric.isOpen_iff.mp (isOpen_pgChart (M := 1) (Lam := 0)) x hx
  let φ : ContDiffBump x := ⟨e / 4, e / 2, by positivity, by linarith⟩
  have hKc : Metric.closedBall x (e / 2) ⊆ pgChart 1 0 :=
    (Metric.closedBall_subset_ball (by linarith)).trans hball
  have hsupp : tsupport (φ : X → ℝ) ⊆ Metric.closedBall x (e / 2) := by rw [φ.tsupport_eq]
  have h0 : ∀ {f : X → ℝ}, f = 0 → tsupport f ⊆ Metric.closedBall x (e / 2) := by
    intro f hf; subst hf; simp
  refine ⟨⟨fun _ _ => φ, 0, fun _ => 0, 0⟩, Metric.closedBall x (e / 2), ?_, ?_⟩
  · exact
      { cG := fun _ _ => φ.contDiff
        cT := contDiff_const
        cP := fun _ => contDiff_const
        cl := contDiff_const
        hK := isCompact_closedBall x (e / 2)
        hKD := hKc
        sG := fun _ _ => hsupp
        sT := h0 rfl
        sP := fun _ => h0 rfl
        sl := h0 rfl }
  · show φ x ≠ 0
    rw [φ.one_of_mem_closedBall (Metric.mem_closedBall_self (by positivity))]
    exact one_ne_zero

/-- **witness for the density hypothesis set**: `W ≡ 0` and `F = id` satisfy `W(0) = F(0) = 0`, `F'(0) = 1`,
`W'(0) = 0`, and both are continuous — the record's own hypotheses, realised. -/
theorem witness_density_hypotheses :
    Continuous (fun _ : ℝ => (0 : ℝ)) ∧ (fun _ : ℝ => (0 : ℝ)) 0 = 0 ∧
      HasDerivAt (fun _ : ℝ => (0 : ℝ)) 0 0 ∧
        Continuous (fun y : ℝ => y) ∧ (fun y : ℝ => y) 0 = 0 ∧
          HasDerivAt (fun y : ℝ => y) 1 0 :=
  ⟨continuous_const, rfl, hasDerivAt_const 0 0, continuous_id, rfl, hasDerivAt_id 0⟩

#print axioms Jp_eq_vj
#print axioms Phi_eq_vj
#print axioms densityFactor_pos
#print axioms densityFactor_eq
#print axioms Sg_j0_pg
#print axioms densityFactor_j0_pg_pos
#print axioms bj_eq_j0
#print axioms Ldens_j0_zero
#print axioms vj_off
#print axioms witness_varPG
#print axioms witness_density_hypotheses

end QW5.S18Phi
