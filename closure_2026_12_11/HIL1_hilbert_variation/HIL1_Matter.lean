import BHS1.Stationary

/-!
# HIL1 (lane copy of BHS1 A7's matter part): D41 on the PG-SdS chart for the SMOOTH class `VarOKs`

Lane HIL1 (Hilbert's variation in Lean), block S. Lane copy of `BHS1/Stationary.lean` (BHS1 A7). In the pinned
Mathlib `ContDiff ℝ ⊤` is the analytic level, so A7's `VarOK` admits only the zero variation; this copy re-runs A7's
matter-part proofs on the class `VarOKs` (smooth, `∞`, compact support inside the chart).
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.

Differences from `BHS1/Stationary.lean` (the record file is imported, not edited):
1. namespace `HIL1.A7s` (opens `BHS1.A7`, hiding the names re-declared here); imports `BHS1.Stationary`.
2. structure `VarOK` renamed `VarOKs`, with its four `ContDiff ℝ ⊤` fields at `ContDiff ℝ ∞` (`open scoped ContDiff`);
   nothing else in the structure changed.
3. `pd_smooth`, `pd_cont`, `Jfl_contDiffOn`: hypotheses and conclusion at `∞` in place of `⊤` (the only other `⊤`
   levels in the file); in `Jfl_contDiffOn` the step `.of_le le_top` (`1 ≤ ⊤`) reads `.of_le (by simp)` (`1 ≤ ∞`);
   `pd_smooth`'s proof text is unchanged (`fderiv_right le_rfl` also closes at `∞`).
4. Re-declared on `VarOKs` (proof text unchanged apart from the class name and item 3): `Jfl_ev_zero`, `Jfl_diff`,
   `pdJ_supp`, `pdJ_cont`, `J_cont`, `J_line`, `div_integral_zero`, `Dfv_off`, `matter_first_variation_zero`,
   `Jp_cont`, `window`, `carriers_cont`, `lip_bound`, `jline_off`, `Phi_off`, `Dfv_eq`, `Dfv_cont`, `Phi_hasDeriv`,
   `Phi_cont`, `action_hasDeriv`.
5. Not copied (used from the record, they do not mention `VarOK`): everything before `VarOK` (jets, `jline`,
   `first_var_line`, `Var`, `kj`, `Dfv`, `Jfl`, `chart_identity`), `ev_zero`, `pd_ev_zero`, `pd_ev_zero'`,
   `pd_eq_fderiv`, `wS_pos`, `vS_contDiffAt`, `Jfl_supp`, `pd_contAt_of_contDiffOn`, `gi_contDiffOn`, `Jp`, `Phi`,
   `abs_add_five`, `aL`, `cL`, `pL`, `bL`, `Ldens_line`, `rq`, `q_line`, `sqrt_sub_one_le`, `small_W`, `small_F`,
   `Phi_zero`.
6. Dropped: `HilbertIntegrated`, `stealth_stationary`, `stealth_action_stationary` (the cited gravity premise and the
   theorems that use it; lane HIL1 replaces them by the Lean-defined variation in `HIL1_SdS.lean`).
-/

noncomputable section
namespace HIL1.A7s
open Real BHS1.A5 BHS1.A6
open BHS1.A7 hiding Jfl_contDiffOn Jfl_ev_zero Jfl_diff pdJ_supp pdJ_cont J_cont J_line div_integral_zero Dfv_off matter_first_variation_zero pd_smooth pd_cont Jp_cont window carriers_cont lip_bound jline_off Phi_off Dfv_eq Dfv_cont Phi_hasDeriv Phi_cont action_hasDeriv
open scoped ContDiff

section chart
variable {s M Lam : ℝ}
/-- admissible variations: smooth, all supports inside one compact K contained in the chart domain. -/
structure VarOKs (M Lam : ℝ) (δ : Var) (K : Set X) : Prop where
  cG : ∀ a b, ContDiff ℝ ∞ (δ.G a b)
  cT : ContDiff ℝ ∞ δ.T
  cP : ∀ c, ContDiff ℝ ∞ (δ.P c)
  cl : ContDiff ℝ ∞ δ.lam
  hK : IsCompact K
  hKD : K ⊆ D6 (US M Lam)
  sG : ∀ a b, tsupport (δ.G a b) ⊆ K
  sT : tsupport δ.T ⊆ K
  sP : ∀ c, tsupport (δ.P c) ⊆ K
  sl : tsupport δ.lam ⊆ K


section flux
lemma Jfl_contDiffOn (gam dF0 : ℝ) (δ : Var) (hP : ∀ c, ContDiff ℝ ∞ (δ.P c)) (b : Fin 4) :
    ContDiffOn ℝ 1 (Jfl gam dF0 (vS s M Lam) δ b) (D6 (US M Lam)) := by
  intro y hy
  refine ContDiffAt.contDiffWithinAt ?_
  have hv : ContDiffAt ℝ 1 (fun y : X => vS s M Lam (y 1)) y :=
    ContDiffAt.comp (g := vS s M Lam) (f := fun y : X => y 1) y (vS_contDiffAt (s := s) hy.1)
      (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hs : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have hP1 : ∀ c, ContDiffAt ℝ 1 (δ.P c) y := fun c => ((hP c).of_le (by simp)).contDiffAt
  have h2 : ContDiffAt ℝ 1 (fun y : X => y 2) y := (contDiff_apply ℝ ℝ (2 : Fin 4)).contDiffAt
  have h1 : ContDiffAt ℝ 1 (fun y : X => y 1) y := (contDiff_apply ℝ ℝ (1 : Fin 4)).contDiffAt
  have hsin : ContDiffAt ℝ 1 (fun y : X => Real.sin (y 2)) y := Real.contDiff_sin.contDiffAt.comp y h2
  have hinv : ContDiffAt ℝ 1 (fun y : X => (Real.sin (y 2))⁻¹) y := hsin.inv hs
  unfold Jfl
  fin_cases b <;> simp only [Fin.sum_univ_four, sgcf, Matrix.cons_val, Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk] <;>
    norm_num <;> fun_prop (disch := assumption)

variable {gam dF0 : ℝ} {δ : Var} {K : Set X}

lemma Jfl_ev_zero (hok : VarOKs M Lam δ K) (b : Fin 4) {x : X} (hx : x ∉ K) :
    Jfl gam dF0 (vS s M Lam) δ b =ᶠ[nhds x] 0 :=
  ev_zero (Jfl_supp gam dF0 hok.hK.isClosed hok.sP b) hx

lemma Jfl_diff (hok : VarOKs M Lam δ K) (b : Fin 4) {y : X} (hy : y ∈ D6 (US M Lam)) :
    DifferentiableAt ℝ (Jfl gam dF0 (vS s M Lam) δ b) y :=
  ((Jfl_contDiffOn gam dF0 δ hok.cP b).contDiffAt ((isOpen_D6 isOpen_US).mem_nhds hy)).differentiableAt
    (by norm_num)

lemma pdJ_supp (hok : VarOKs M Lam δ K) (b : Fin 4) :
    tsupport (fun y => pd b (Jfl gam dF0 (vS s M Lam) δ b) y) ⊆ K := by
  refine closure_minimal (fun y hy => ?_) hok.hK.isClosed
  by_contra hyK
  exact hy (pd_ev_zero (Jfl_ev_zero hok b hyK) b)

lemma pdJ_cont (hok : VarOKs M Lam δ K) (b : Fin 4) :
    Continuous (fun y => pd b (Jfl gam dF0 (vS s M Lam) δ b) y) := by
  have hO : IsOpen (D6 (US M Lam)) := isOpen_D6 isOpen_US
  have hc : ContinuousOn (fun y => fderiv ℝ (Jfl gam dF0 (vS s M Lam) δ b) y (Pi.single b 1)) (D6 (US M Lam)) :=
    ((Jfl_contDiffOn gam dF0 δ hok.cP b).continuousOn_fderiv_of_isOpen hO le_rfl).clm_apply continuousOn_const
  refine (hc.congr fun y hy => pd_eq_fderiv (Jfl_diff hok b hy) b).continuous_of_tsupport_subset hO
    ((pdJ_supp hok b).trans hok.hKD)

lemma J_cont (hok : VarOKs M Lam δ K) (b : Fin 4) : Continuous (Jfl gam dF0 (vS s M Lam) δ b) :=
  (Jfl_contDiffOn gam dF0 δ hok.cP b).continuousOn.continuous_of_tsupport_subset (isOpen_D6 isOpen_US)
    ((Jfl_supp gam dF0 hok.hK.isClosed hok.sP b).trans hok.hKD)

lemma J_line (hok : VarOKs M Lam δ K) (b : Fin 4) (x : X) :
    HasLineDerivAt ℝ (Jfl gam dF0 (vS s M Lam) δ b) (pd b (Jfl gam dF0 (vS s M Lam) δ b) x) x (Pi.single b 1) := by
  by_cases hx : x ∈ D6 (US M Lam)
  · rw [pd_eq_fderiv (Jfl_diff hok b hx) b]
    exact (Jfl_diff hok b hx).hasFDerivAt.hasLineDerivAt _
  · have hxK : x ∉ K := fun h => hx (hok.hKD h)
    have h0 := Jfl_ev_zero (s := s) (gam := gam) (dF0 := dF0) hok b hxK
    rw [pd_ev_zero h0 b]
    have : HasFDerivAt (Jfl gam dF0 (vS s M Lam) δ b) (0 : X →L[ℝ] ℝ) x :=
      (hasFDerivAt_const (0:ℝ) x).congr_of_eventuallyEq h0
    simpa using this.hasLineDerivAt (Pi.single b 1)

/-- **(c)** the dropped total derivative integrates to zero (Mathlib's integration by parts for line derivatives,
with the constant 1 as the second factor). -/
theorem div_integral_zero (hok : VarOKs M Lam δ K) (b : Fin 4) :
    ∫ x, pd b (Jfl gam dF0 (vS s M Lam) δ b) x = 0 := by
  have hJc : HasCompactSupport (Jfl gam dF0 (vS s M Lam) δ b) :=
    hok.hK.of_isClosed_subset (isClosed_tsupport _) (Jfl_supp gam dF0 hok.hK.isClosed hok.sP b)
  have hdc : HasCompactSupport (fun y => pd b (Jfl gam dF0 (vS s M Lam) δ b) y) :=
    hok.hK.of_isClosed_subset (isClosed_tsupport _) (pdJ_supp hok b)
  have iJ : MeasureTheory.Integrable (Jfl gam dF0 (vS s M Lam) δ b) :=
    (J_cont hok b).integrable_of_hasCompactSupport hJc
  have idJ : MeasureTheory.Integrable (fun y => pd b (Jfl gam dF0 (vS s M Lam) δ b) y) :=
    (pdJ_cont hok b).integrable_of_hasCompactSupport hdc
  have h := integral_bilinear_hasLineDerivAt_right_eq_neg_left_of_integrable (μ := MeasureTheory.volume)
    (f := Jfl gam dF0 (vS s M Lam) δ b) (f' := fun x => pd b (Jfl gam dF0 (vS s M Lam) δ b) x)
    (g := fun _ => (1:ℝ)) (g' := fun _ => (0:ℝ)) (v := Pi.single b 1) (B := ContinuousLinearMap.mul ℝ ℝ)
    (by simpa using idJ) (by simp) (by simpa using iJ) (fun x _ => J_line hok b x)
    (fun x _ => by simpa using ((hasFDerivAt_const (1:ℝ) x).hasLineDerivAt (Pi.single b (1:ℝ))))
  simp at h
  linarith

/-- off the supports the variation jet vanishes and so does the first-variation integrand. -/
lemma Dfv_off (mu gam' K' : ℝ) (W F : ℝ → ℝ) (hok : VarOKs M Lam δ K) {x : X} (hx : x ∉ K) :
    Dfv mu gam' K' W F (vS s M Lam) δ x = 0 := by
  have hG := fun a b => ev_zero (hok.sG a b) hx
  have hT := ev_zero hok.sT hx
  have hP := fun c => ev_zero (hok.sP c) hx
  have hl := ev_zero hok.sl hx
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
    fun _ => Ldens mu gam' K' W F (jline (j0 (vS s M Lam) x) (kj δ x) 0) from funext fun ε => by rw [hk ε]]
  simp

/-- **(c), integrated.** For every admissible variation, the first variation of the matter action of (A) on the
stealth hole vanishes: int (d/d eps L_m) = 0 (A6's hypotheses W(0) = W'(0) = F(0) = 0; F'(0) arbitrary). -/
theorem matter_first_variation_zero (hs : s ^ 2 = 1) (mu K' : ℝ) (W F : ℝ → ℝ) (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hok : VarOKs M Lam δ K) :
    ∫ x, Dfv mu gam K' W F (vS s M Lam) δ x = 0 := by
  have hpt : (fun x => Dfv mu gam K' W F (vS s M Lam) δ x) =
      fun x => ∑ b, pd b (Jfl gam dF0 (vS s M Lam) δ b) x := by
    funext x
    by_cases hxD : x ∈ D6 (US M Lam)
    · rw [chart_identity mu gam K' W F dF0 hW hF hs δ (fun c => (hok.cP c).differentiable (by simp)) hxD]
      simp only [ELg_value mu gam K' W F hxD, hW0, hF0, ELP_zero mu gam K' W F dF0 hW hF hs hxD, ELlam_zero]
      simp
    · have hxK : x ∉ K := fun h => hxD (hok.hKD h)
      rw [Dfv_off mu gam K' W F hok hxK]
      simp [pd_ev_zero (Jfl_ev_zero (s := s) (gam := gam) (dF0 := dF0) hok _ hxK)]
  rw [hpt, MeasureTheory.integral_finsetSum _ fun b _ =>
    (pdJ_cont hok b).integrable_of_hasCompactSupport
      (hok.hK.of_isClosed_subset (isClosed_tsupport _) (pdJ_supp hok b))]
  simp [div_integral_zero hok]

end flux

lemma pd_smooth {f : X → ℝ} (hf : ContDiff ℝ ∞ f) (i : Fin 4) : ContDiff ℝ ∞ (fun z => pd i f z) := by
  have : (fun z => pd i f z) = fun z => fderiv ℝ f z (Pi.single i 1) :=
    funext fun z => pd_eq_fderiv (hf.differentiable (by simp) z) i
  rw [this]
  exact (hf.fderiv_right le_rfl).clm_apply contDiff_const

lemma pd_cont {f : X → ℝ} (hf : ContDiff ℝ ∞ f) (i : Fin 4) : Continuous (fun z => pd i f z) :=
  (pd_smooth hf i).continuous


section joint
variable {δ : Var} {K : Set X}

lemma Jp_cont (hok : VarOKs M Lam δ K) {p : ℝ × X} (hp : p.2 ∈ D6 (US M Lam)) :
    (∀ a b, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).G a b) p) ∧
    (∀ c a b, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).dG c a b) p) ∧
    (∀ a, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).T1 a) p) ∧
    (∀ a b, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).T2 a b) p) ∧
    (∀ a, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).P a) p) ∧
    (∀ a b, ContinuousAt (fun q => (Jp (vS s M Lam) δ q).dP a b) p) ∧
    ContinuousAt (fun q => (Jp (vS s M Lam) δ q).lam) p := by
  have hO : IsOpen (D6 (US M Lam)) := isOpen_D6 isOpen_US
  have sn : ContinuousAt (fun q : ℝ × X => q.2) p := continuousAt_snd
  have fs : ContinuousAt (fun q : ℝ × X => q.1) p := continuousAt_fst
  have cs : ∀ {f : X → ℝ}, Continuous f → ContinuousAt (fun q : ℝ × X => f q.2) p :=
    fun hf => hf.continuousAt.comp sn
  have cgi : ∀ a b, ContinuousAt (fun q : ℝ × X => gi (vS s M Lam) a b q.2) p := fun a b =>
    ContinuousAt.comp (g := gi (vS s M Lam) a b) (f := fun q : ℝ × X => q.2)
      (((gi_contDiffOn (s := s) a b).continuousOn).continuousAt (hO.mem_nhds hp)) sn
  have cdgi : ∀ c a b, ContinuousAt (fun q : ℝ × X => pd c (gi (vS s M Lam) a b) q.2) p := fun c a b =>
    ContinuousAt.comp (g := fun y => pd c (gi (vS s M Lam) a b) y) (f := fun q : ℝ × X => q.2)
      (pd_contAt_of_contDiffOn hO (gi_contDiffOn (s := s) a b) c hp) sn
  have hT : ∀ a, (fun q : ℝ × X => pd a Tc q.2) = fun _ => if a = 0 then (1:ℝ) else 0 :=
    fun a => funext fun q => pdT a q.2
  refine ⟨fun a b => ?_, fun c a b => ?_, fun a => ?_, fun a b => ?_, fun a => ?_, fun a b => ?_, ?_⟩
  · exact (cgi a b).add (fs.mul (cs (hok.cG a b).continuous))
  · exact (cdgi c a b).add (fs.mul (cs (pd_cont (hok.cG a b) c)))
  · show ContinuousAt (fun q : ℝ × X => pd a Tc q.2 + q.1 * pd a δ.T q.2) p
    rw [show (fun q : ℝ × X => pd a Tc q.2 + q.1 * pd a δ.T q.2) =
      fun q => (if a = 0 then (1:ℝ) else 0) + q.1 * pd a δ.T q.2 from funext fun q => by rw [pdT]]
    exact continuousAt_const.add (fs.mul (cs (pd_cont hok.cT a)))
  · show ContinuousAt (fun q : ℝ × X => (j0 (vS s M Lam) q.2).T2 a b + q.1 * pd a (fun y => pd b δ.T y) q.2) p
    simp only [T2_j0, Pi.zero_apply, zero_add]
    exact fs.mul (cs (pd_cont (pd_smooth hok.cT b) a))
  · show ContinuousAt (fun q : ℝ × X => (0:ℝ) + q.1 * δ.P a q.2) p
    exact continuousAt_const.add (fs.mul (cs (hok.cP a).continuous))
  · show ContinuousAt (fun q : ℝ × X => (0:ℝ) + q.1 * pd a (δ.P b) q.2) p
    exact continuousAt_const.add (fs.mul (cs (pd_cont (hok.cP b) a)))
  · show ContinuousAt (fun q : ℝ × X => (0:ℝ) + q.1 * δ.lam q.2) p
    exact continuousAt_const.add (fs.mul (cs hok.cl.continuous))

/-- a uniform eps-window over K in which det G < 0 and Q > 0 along the variation. -/
lemma window (hok : VarOKs M Lam δ K) : ∀ᶠ ε in nhds (0:ℝ), ∀ x ∈ K,
    det4 (Jp (vS s M Lam) δ (ε, x)).G < 0 ∧
      0 < -∑ a, ∑ b, (Jp (vS s M Lam) δ (ε, x)).G a b * (Jp (vS s M Lam) δ (ε, x)).T1 a *
        (Jp (vS s M Lam) δ (ε, x)).T1 b := by
  refine hok.hK.eventually_forall_of_forall_eventually fun x hx => ?_
  have hxD := hok.hKD hx
  obtain ⟨cG, -, cT1, -⟩ := Jp_cont (s := s) hok (p := (0, x)) hxD
  have h0 : Jp (vS s M Lam) δ (0, x) = j0 (vS s M Lam) x := jline_zero _ _
  have hdet := cont_det (Jp (vS s M Lam) δ) (0, x) cG
  have hq : ContinuousAt (fun q => -∑ a, ∑ b, (Jp (vS s M Lam) δ q).G a b * (Jp (vS s M Lam) δ q).T1 a *
      (Jp (vS s M Lam) δ q).T1 b) (0, x) :=
    (cfs fun a _ => cfs fun b _ => ((cG a b).mul (cT1 a)).mul (cT1 b)).neg
  have e1 := hdet.eventually (gt_mem_nhds (a := (0:ℝ)) (by show det4 (Jp (vS s M Lam) δ (0, x)).G < 0; rw [h0]; exact det_neg hxD _))
  have e2 := hq.eventually (lt_mem_nhds (a := (0:ℝ)) (by
    show (0:ℝ) < -∑ a, ∑ b, (Jp (vS s M Lam) δ (0, x)).G a b * (Jp (vS s M Lam) δ (0, x)).T1 a *
      (Jp (vS s M Lam) δ (0, x)).T1 b
    rw [h0, q_j0]; norm_num))
  exact e1.and e2

end joint

section bound
variable {δ : Var} {K : Set X}

/-- continuity in (eps, x) of the carriers, where det G < 0 and Q > 0 along the variation. -/
lemma carriers_cont (hok : VarOKs M Lam δ K) {p : ℝ × X} (hp : p.2 ∈ D6 (US M Lam))
    (hdn : det4 (Jp (vS s M Lam) δ p).G < 0)
    (hqp : 0 < -∑ a, ∑ b, (Jp (vS s M Lam) δ p).G a b * (Jp (vS s M Lam) δ p).T1 a * (Jp (vS s M Lam) δ p).T1 b) :
    ContinuousAt (fun q => Sg (Jp (vS s M Lam) δ q).G) p ∧
    ContinuousAt (fun q : ℝ × X => aL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => cL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => pL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => bL (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p ∧
    ContinuousAt (fun q : ℝ × X => rq (j0 (vS s M Lam) q.2) (kj δ q.2) q.1) p := by
  obtain ⟨cG, cdG, cT1, cT2, -, -, -⟩ := Jp_cont (s := s) hok hp
  have hQ : (Jp (vS s M Lam) δ p).Q ≠ 0 := (Real.sqrt_pos.mpr hqp).ne'
  have cA := cont_A (Jp (vS s M Lam) δ) p cG cdG cT1 cT2 hdn.ne hQ
  have cGm := cont_Gm (Jp (vS s M Lam) δ) p cG cdG hdn.ne
  have cnu := cont_nu (Jp (vS s M Lam) δ) p cG cT1 hQ
  have sn : ContinuousAt (fun q : ℝ × X => q.2) p := continuousAt_snd
  have fs : ContinuousAt (fun q : ℝ × X => q.1) p := continuousAt_fst
  have cP : ∀ c, ContinuousAt (fun q : ℝ × X => δ.P c q.2) p := fun c => (hok.cP c).continuous.continuousAt.comp sn
  have cdP : ∀ b c, ContinuousAt (fun q : ℝ × X => pd b (δ.P c) q.2) p := fun b c =>
    (pd_cont (hok.cP c) b).continuousAt.comp sn
  have hO : IsOpen (D6 (US M Lam)) := isOpen_D6 isOpen_US
  have cgi : ∀ a b, ContinuousAt (fun q : ℝ × X => gi (vS s M Lam) a b q.2) p := fun a b =>
    ContinuousAt.comp (g := gi (vS s M Lam) a b) (f := fun q : ℝ × X => q.2)
      (((gi_contDiffOn (s := s) a b).continuousOn).continuousAt (hO.mem_nhds hp)) sn
  have cdG0 : ∀ a b, ContinuousAt (fun q : ℝ × X => δ.G a b q.2) p := fun a b =>
    (hok.cG a b).continuous.continuousAt.comp sn
  have cT0 : ∀ a, ContinuousAt (fun q : ℝ × X => pd a Tc q.2) p := fun a => by
    rw [show (fun q : ℝ × X => pd a Tc q.2) = fun _ => if a = 0 then (1:ℝ) else 0 from funext fun q => pdT a q.2]
    exact continuousAt_const
  have cdT : ∀ a, ContinuousAt (fun q : ℝ × X => pd a δ.T q.2) p := fun a =>
    (pd_cont hok.cT a).continuousAt.comp sn
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · unfold Sg
    exact ((cont_det _ p cG).neg.sqrt).inv₀ (Real.sqrt_pos.mpr (neg_pos.mpr hdn)).ne'
  · show ContinuousAt (fun q => ∑ x, ∑ y, (Jp (vS s M Lam) δ q).G x y * δ.P x q.2 * (Jp (vS s M Lam) δ q).A y) p
    exact cfs fun x _ => cfs fun y _ => ((cG x y).mul (cP x)).mul (cA y)
  · show ContinuousAt (fun q => ∑ x, ∑ y, (Jp (vS s M Lam) δ q).G x y * δ.P x q.2 * δ.P y q.2) p
    exact cfs fun x _ => cfs fun y _ => ((cG x y).mul (cP x)).mul (cP y)
  · show ContinuousAt (fun q => (∑ x, ∑ y, (Jp (vS s M Lam) δ q).G x y * (pd x (δ.P y) q.2 -
      ∑ d, (Jp (vS s M Lam) δ q).Gm d x y * δ.P d q.2)) -
        ∑ x, ∑ y, (Jp (vS s M Lam) δ q).G x y * δ.P x q.2 * (Jp (vS s M Lam) δ q).A y) p
    exact (cfs fun x _ => cfs fun y _ => (cG x y).mul ((cdP x y).sub (cfs fun d _ => (cGm d x y).mul (cP d)))).sub
      (cfs fun x _ => cfs fun y _ => ((cG x y).mul (cP x)).mul (cA y))
  · show ContinuousAt (fun q => ∑ x, (Jp (vS s M Lam) δ q).nu x * δ.P x q.2) p
    exact cfs fun x _ => (cnu x).mul (cP x)
  · show ContinuousAt (fun q : ℝ × X =>
      (-∑ a, ∑ b, (δ.G a b q.2 * pd a Tc q.2 * pd b Tc q.2 + gi (vS s M Lam) a b q.2 * pd a δ.T q.2 * pd b Tc q.2 +
        gi (vS s M Lam) a b q.2 * pd a Tc q.2 * pd b δ.T q.2)) +
      q.1 * (-∑ a, ∑ b, (δ.G a b q.2 * pd a δ.T q.2 * pd b Tc q.2 + δ.G a b q.2 * pd a Tc q.2 * pd b δ.T q.2 +
        gi (vS s M Lam) a b q.2 * pd a δ.T q.2 * pd b δ.T q.2)) +
      q.1 ^ 2 * (-∑ a, ∑ b, δ.G a b q.2 * pd a δ.T q.2 * pd b δ.T q.2)) p
    exact (((cfs fun a _ => cfs fun b _ => ((((cdG0 a b).mul (cT0 a)).mul (cT0 b)).add
      (((cgi a b).mul (cdT a)).mul (cT0 b))).add (((cgi a b).mul (cT0 a)).mul (cdT b))).neg).add
      (fs.mul (cfs fun a _ => cfs fun b _ => ((((cdG0 a b).mul (cdT a)).mul (cT0 b)).add
        (((cdG0 a b).mul (cT0 a)).mul (cdT b))).add (((cgi a b).mul (cdT a)).mul (cdT b))).neg)).add
      ((fs.pow 2).mul (cfs fun a _ => cfs fun b _ => ((cdG0 a b).mul (cdT a)).mul (cdT b)).neg)

/-- **the Lipschitz bound at the base point**: |Phi(eps, x)| <= C |eps| uniformly on K for small eps. -/
lemma lip_bound (hok : VarOKs M Lam δ K) (mu gam K' : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) :
    ∃ e > 0, ∃ C, ∀ x ∈ K, ∀ ε : ℝ, |ε| < e → |Phi mu gam K' W F (vS s M Lam) δ (ε, x)| ≤ C * |ε| := by
  obtain ⟨e0, he0, hwin⟩ := Metric.eventually_nhds_iff.mp (window (s := s) hok)
  set e2 := min (e0 / 2) 1 with he2
  have e2pos : 0 < e2 := lt_min (by linarith) one_pos
  have e2le : e2 ≤ 1 := min_le_right _ _
  set S := Set.Icc (-e2) e2 ×ˢ K
  have hSc : IsCompact S := isCompact_Icc.prod hok.hK
  have hgood : ∀ p ∈ S, p.2 ∈ D6 (US M Lam) ∧ det4 (Jp (vS s M Lam) δ p).G < 0 ∧
      0 < -∑ a, ∑ b, (Jp (vS s M Lam) δ p).G a b * (Jp (vS s M Lam) δ p).T1 a * (Jp (vS s M Lam) δ p).T1 b := by
    rintro ⟨ε, x⟩ ⟨⟨h1, h2⟩, hx⟩
    have hd : dist ε 0 < e0 := by
      rw [Real.dist_eq, sub_zero, abs_lt]; constructor <;> linarith [min_le_left (e0 / 2) 1]
    exact ⟨hok.hKD hx, hwin hd x hx⟩
  have cc := fun p (hp : p ∈ S) => carriers_cont (s := s) hok (hgood p hp).1 (hgood p hp).2.1 (hgood p hp).2.2
  obtain ⟨BS, hBS⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).1.continuousWithinAt
  obtain ⟨Ba, hBa⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.1.continuousWithinAt
  obtain ⟨Bc, hBc⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.1.continuousWithinAt
  obtain ⟨Bp, hBp⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.2.1.continuousWithinAt
  obtain ⟨Bb, hBb⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.2.2.1.continuousWithinAt
  obtain ⟨Br, hBr⟩ := hSc.exists_bound_of_continuousOn fun p hp => (cc p hp).2.2.2.2.2.continuousWithinAt
  obtain ⟨Bl, hBl⟩ := hok.hK.exists_bound_of_continuousOn hok.cl.continuous.continuousOn
  obtain ⟨dW, hdW, hWs⟩ := small_W hW hW0
  obtain ⟨dF, hdF, hFs⟩ := small_F hF hF0
  set e := min e2 (min (dW / (|K'| * Real.sqrt |Bc| + 1)) (dF / (|Bp| + 1)))
  have epos : 0 < e := lt_min e2pos (lt_min (div_pos hdW (by positivity)) (div_pos hdF (by positivity)))
  refine ⟨e, epos, |BS| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2 + |Ba| + |K'| * Real.sqrt |Bc| +
    |gam| * ((|dF0| + 1) * |Bp|) + |Bl| * |Bb|), fun x hx ε hε => ?_⟩
  have hεe2 : |ε| ≤ e2 := le_trans hε.le (min_le_left _ _)
  have hε1 : |ε| ≤ 1 := hεe2.trans e2le
  have hpS : ((ε, x) : ℝ × X) ∈ S := ⟨⟨by linarith [neg_abs_le ε], by linarith [le_abs_self ε]⟩, hx⟩
  have bS := (hBS _ hpS).trans (le_abs_self BS)
  have ba := (hBa _ hpS).trans (le_abs_self Ba)
  have bc := (hBc _ hpS).trans (le_abs_self Bc)
  have bp := (hBp _ hpS).trans (le_abs_self Bp)
  have bb := (hBb _ hpS).trans (le_abs_self Bb)
  have br := (hBr _ hpS).trans (le_abs_self Br)
  have bl := (hBl x hx).trans (le_abs_self Bl)
  simp only [Real.norm_eq_abs] at bS ba bc bp bb br bl
  have hq := (hgood _ hpS).2.2
  unfold Phi Jp at *
  simp only at bS ba bc bp bb br hq ⊢
  rw [Ldens_line mu gam K' W F (j0 (vS s M Lam) x) (kj δ x) rfl rfl ε]
  set j := j0 (vS s M Lam) x
  set k := kj δ x
  have hl0 : j.lam = 0 := rfl
  -- the mu term
  have hqe : -∑ a, ∑ b, (jline j k ε).G a b * (jline j k ε).T1 a * (jline j k ε).T1 b = 1 + ε * rq j k ε := by
    rw [q_line, q_j0]
  have hQ1 : |(jline j k ε).Q - 1| ≤ |ε| * |Br| := by
    have := sqrt_sub_one_le hq.le
    simp only [Jet.Q, Qf] at this ⊢
    rw [hqe] at this ⊢
    calc _ ≤ |1 + ε * rq j k ε - 1| := this
      _ = |ε| * |rq j k ε| := by rw [show 1 + ε * rq j k ε - 1 = ε * rq j k ε by ring, abs_mul]
      _ ≤ |ε| * |Br| := mul_le_mul_of_nonneg_left br (abs_nonneg ε)
  have t1 : |mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K')| ≤ |ε| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2) := by
    rw [show mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K') = mu ^ 2 / (2 * K') * ((jline j k ε).Q - 1) ^ 2 by ring,
      abs_mul, abs_pow]
    have h2 : |(jline j k ε).Q - 1| ^ 2 ≤ (|ε| * |Br|) ^ 2 := pow_le_pow_left₀ (abs_nonneg _) hQ1 2
    have h3 : (|ε| * |Br|) ^ 2 ≤ |ε| * |Br| ^ 2 := by
      rw [mul_pow]
      exact mul_le_mul_of_nonneg_right (by nlinarith [hε1, abs_nonneg ε]) (sq_nonneg _)
    calc |mu ^ 2 / (2 * K')| * |(jline j k ε).Q - 1| ^ 2 ≤ |mu ^ 2 / (2 * K')| * (|ε| * |Br| ^ 2) :=
          mul_le_mul_of_nonneg_left (h2.trans h3) (abs_nonneg _)
      _ = _ := by ring
  have t2 : |ε * aL j k ε| ≤ |ε| * |Ba| := by rw [abs_mul]; exact mul_le_mul_of_nonneg_left ba (abs_nonneg ε)
  -- the W term
  have hsq : Real.sqrt (ε ^ 2 * cL j k ε) ≤ |ε| * Real.sqrt |Bc| := by
    calc Real.sqrt (ε ^ 2 * cL j k ε) ≤ Real.sqrt (ε ^ 2 * |Bc|) :=
          Real.sqrt_le_sqrt (mul_le_mul_of_nonneg_left ((le_abs_self _).trans bc) (sq_nonneg ε))
      _ = |ε| * Real.sqrt |Bc| := by rw [Real.sqrt_mul (sq_nonneg ε), Real.sqrt_sq_eq_abs]
  have hyW : |K' * Real.sqrt (ε ^ 2 * cL j k ε)| ≤ |ε| * (|K'| * Real.sqrt |Bc|) := by
    rw [abs_mul, abs_of_nonneg (Real.sqrt_nonneg _)]
    calc |K'| * Real.sqrt (ε ^ 2 * cL j k ε) ≤ |K'| * (|ε| * Real.sqrt |Bc|) :=
          mul_le_mul_of_nonneg_left hsq (abs_nonneg _)
      _ = _ := by ring
  have t3 : |W (K' * Real.sqrt (ε ^ 2 * cL j k ε))| ≤ |ε| * (|K'| * Real.sqrt |Bc|) := by
    refine (hWs _ ?_).trans hyW
    have hlt : |ε| < dW / (|K'| * Real.sqrt |Bc| + 1) :=
      lt_of_lt_of_le hε ((min_le_right _ _).trans (min_le_left _ _))
    have hpos : 0 < |K'| * Real.sqrt |Bc| + 1 := by positivity
    rw [lt_div_iff₀ hpos] at hlt
    nlinarith [abs_nonneg ε, mul_nonneg (abs_nonneg K') (Real.sqrt_nonneg |Bc|)]
  -- the F term
  have hyF : |ε * pL j k ε| ≤ |ε| * |Bp| := by rw [abs_mul]; exact mul_le_mul_of_nonneg_left bp (abs_nonneg ε)
  have t4 : |gam * F (ε * pL j k ε)| ≤ |ε| * (|gam| * ((|dF0| + 1) * |Bp|)) := by
    have hlt : |ε| < dF / (|Bp| + 1) := lt_of_lt_of_le hε ((min_le_right _ _).trans (min_le_right _ _))
    rw [lt_div_iff₀ (by positivity)] at hlt
    have hsm : |ε * pL j k ε| < dF := by nlinarith [abs_nonneg ε, abs_nonneg Bp]
    have := hFs _ hsm
    rw [abs_mul]
    calc |gam| * |F (ε * pL j k ε)| ≤ |gam| * ((|dF0| + 1) * (|ε| * |Bp|)) :=
          mul_le_mul_of_nonneg_left (this.trans (mul_le_mul_of_nonneg_left hyF (by positivity))) (abs_nonneg _)
      _ = _ := by ring
  have t5 : |(j.lam + ε * k.lam) * (ε * bL j k ε)| ≤ |ε| * (|Bl| * |Bb|) := by
    rw [hl0, zero_add, abs_mul, abs_mul, abs_mul]
    have hk : |k.lam| ≤ |Bl| := by simpa [k, kj] using bl
    calc |ε| * |k.lam| * (|ε| * |bL j k ε|) ≤ |ε| * |Bl| * (1 * |Bb|) := by
          apply mul_le_mul (mul_le_mul_of_nonneg_left hk (abs_nonneg _))
            (mul_le_mul hε1 bb (abs_nonneg _) zero_le_one) (by positivity) (by positivity)
      _ = _ := by ring
  rw [abs_mul]
  have hsum : |mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K') + ε * aL j k ε - W (K' * Real.sqrt (ε ^ 2 * cL j k ε)) -
      gam * F (ε * pL j k ε) + (j.lam + ε * k.lam) * (ε * bL j k ε)| ≤
      |ε| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2 + |Ba| + |K'| * Real.sqrt |Bc| + |gam| * ((|dF0| + 1) * |Bp|) +
        |Bl| * |Bb|) := by
    have := abs_add_five (mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K')) (ε * aL j k ε)
      (-W (K' * Real.sqrt (ε ^ 2 * cL j k ε))) (-(gam * F (ε * pL j k ε))) ((j.lam + ε * k.lam) * (ε * bL j k ε))
    rw [abs_neg, abs_neg] at this
    calc _ = |mu ^ 2 * ((jline j k ε).Q - 1) ^ 2 / (2 * K') + ε * aL j k ε +
          -W (K' * Real.sqrt (ε ^ 2 * cL j k ε)) + -(gam * F (ε * pL j k ε)) +
            (j.lam + ε * k.lam) * (ε * bL j k ε)| := by simp only [sub_eq_add_neg]
      _ ≤ _ := this
      _ ≤ _ := by
        have e : |ε| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2 + |Ba| + |K'| * Real.sqrt |Bc| +
            |gam| * ((|dF0| + 1) * |Bp|) + |Bl| * |Bb|) = |ε| * (|mu ^ 2 / (2 * K')| * |Br| ^ 2) + |ε| * |Ba| +
            |ε| * (|K'| * Real.sqrt |Bc|) + |ε| * (|gam| * ((|dF0| + 1) * |Bp|)) + |ε| * (|Bl| * |Bb|) := by ring
        rw [e]; linarith [t1, t2, t3, t4, t5]
  calc |Sg (jline j k ε).G| * |_| ≤ |BS| * (|ε| * _) := mul_le_mul bS hsum (abs_nonneg _) (abs_nonneg _)
    _ = _ := by ring

lemma jline_off (hok : VarOKs M Lam δ K) {x : X} (hx : x ∉ K) (ε : ℝ) :
    jline (j0 (vS s M Lam) x) (kj δ x) ε = jline (j0 (vS s M Lam) x) (kj δ x) 0 := by
  have hG := fun a b => ev_zero (hok.sG a b) hx
  have hT := ev_zero hok.sT hx
  have hP := fun c => ev_zero (hok.sP c) hx
  have hl := ev_zero hok.sl hx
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

lemma Phi_off (mu gam K' : ℝ) {W F : ℝ → ℝ} (hok : VarOKs M Lam δ K) {x : X} (hx : x ∉ K) (ε : ℝ) :
    Phi mu gam K' W F (vS s M Lam) δ (ε, x) = Phi mu gam K' W F (vS s M Lam) δ (0, x) := by
  unfold Phi Jp; simp only; rw [jline_off hok hx ε]

end bound

section interchange
variable {δ : Var} {K : Set X} {gam dF0 : ℝ}

lemma Dfv_eq (hs : s ^ 2 = 1) (mu K' : ℝ) (W F : ℝ → ℝ) (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hok : VarOKs M Lam δ K) :
    (fun x => Dfv mu gam K' W F (vS s M Lam) δ x) = fun x => ∑ b, pd b (Jfl gam dF0 (vS s M Lam) δ b) x := by
  funext x
  by_cases hxD : x ∈ D6 (US M Lam)
  · rw [chart_identity mu gam K' W F dF0 hW hF hs δ (fun c => (hok.cP c).differentiable (by simp)) hxD]
    simp only [ELg_value mu gam K' W F hxD, hW0, hF0, ELP_zero mu gam K' W F dF0 hW hF hs hxD, ELlam_zero]
    simp
  · have hxK : x ∉ K := fun h => hxD (hok.hKD h)
    rw [Dfv_off mu gam K' W F hok hxK]
    simp [pd_ev_zero (Jfl_ev_zero (s := s) (gam := gam) (dF0 := dF0) hok _ hxK)]

lemma Dfv_cont (hs : s ^ 2 = 1) (mu K' : ℝ) (W F : ℝ → ℝ) (hW : HasDerivAt W 0 0)
    (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hok : VarOKs M Lam δ K) :
    Continuous (fun x => Dfv mu gam K' W F (vS s M Lam) δ x) := by
  rw [Dfv_eq hs mu K' W F hW hW0 hF hF0 hok]
  exact continuous_finsetSum _ fun b _ => pdJ_cont hok b

lemma Phi_hasDeriv (mu K' : ℝ) {W F : ℝ → ℝ} (hW : HasDerivAt W 0 0) (hF : HasDerivAt F dF0 0)
    (hok : VarOKs M Lam δ K) (x : X) :
    HasDerivAt (fun ε => Phi mu gam K' W F (vS s M Lam) δ (ε, x)) (Dfv mu gam K' W F (vS s M Lam) δ x) 0 := by
  by_cases hxD : x ∈ D6 (US M Lam)
  · have hq : 0 < -∑ a, ∑ b, (j0 (vS s M Lam) x).G a b * (j0 (vS s M Lam) x).T1 a * (j0 (vS s M Lam) x).T1 b := by
      rw [q_j0]; norm_num
    have h := first_var_line (j0 _ x) (kj δ x) mu gam K' W F dF0 hW hF rfl rfl (det_neg hxD _) hq
    unfold Dfv
    rw [h.deriv]; exact h
  · have hxK : x ∉ K := fun h => hxD (hok.hKD h)
    rw [Dfv_off mu gam K' W F hok hxK]
    have : (fun ε => Phi mu gam K' W F (vS s M Lam) δ (ε, x)) =
        fun _ => Phi mu gam K' W F (vS s M Lam) δ (0, x) := funext fun ε => Phi_off mu gam K' hok hxK ε
    rw [this]; exact hasDerivAt_const _ _

lemma Phi_cont (mu K' : ℝ) {W F : ℝ → ℝ} (hWc : Continuous W) (hFc : Continuous F) (hW0 : W 0 = 0)
    (hF0 : F 0 = 0) (hok : VarOKs M Lam δ K) {ε : ℝ}
    (hε : ∀ x ∈ K, det4 (Jp (vS s M Lam) δ (ε, x)).G < 0 ∧ 0 < -∑ a, ∑ b, (Jp (vS s M Lam) δ (ε, x)).G a b *
      (Jp (vS s M Lam) δ (ε, x)).T1 a * (Jp (vS s M Lam) δ (ε, x)).T1 b) :
    Continuous (fun x => Phi mu gam K' W F (vS s M Lam) δ (ε, x)) := by
  refine continuous_iff_continuousAt.2 fun x => ?_
  by_cases hx : x ∈ K
  · have hxD := hok.hKD hx
    obtain ⟨cG, cdG, cT1, cT2, cP, cdP, cl⟩ := Jp_cont (s := s) hok (p := (ε, x)) hxD
    have hi : ContinuousAt (fun y : X => ((ε, y) : ℝ × X)) x := (continuous_const.prodMk continuous_id).continuousAt
    have hdn := (hε x hx).1
    have hQ : (Jp (vS s M Lam) δ (ε, x)).Q ≠ 0 := (Real.sqrt_pos.mpr (hε x hx).2).ne'
    exact cont_Ldens (fun y : X => Jp (vS s M Lam) δ (ε, y)) x (fun a b => (cG a b).comp hi)
      (fun c a b => (cdG c a b).comp hi) (fun a => (cT1 a).comp hi) (fun a b => (cT2 a b).comp hi) hdn.ne hQ
      mu gam K' hWc hFc (fun a => (cP a).comp hi) (fun a b => (cdP a b).comp hi) (cl.comp hi) hdn
  · have hO : IsOpen Kᶜ := hok.hK.isClosed.isOpen_compl
    refine (continuousAt_const (y := (0:ℝ))).congr ?_
    filter_upwards [hO.mem_nhds hx] with y hy
    rw [Phi_off mu gam K' hok hy ε, Phi_zero mu gam K' hW0 hF0]

/-- **(d) the interchange.** The matter action of (A) along the variation, int_X L_m(j0 + eps k) (the background
density vanishes identically, so this is the action difference), has derivative int_X (d/d eps L_m) at eps = 0. -/
theorem action_hasDeriv (hs : s ^ 2 = 1) (mu K' : ℝ) {W F : ℝ → ℝ} (hWc : Continuous W) (hFc : Continuous F)
    (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0) (hok : VarOKs M Lam δ K) :
    HasDerivAt (fun ε => ∫ x, Phi mu gam K' W F (vS s M Lam) δ (ε, x))
      (∫ x, Dfv mu gam K' W F (vS s M Lam) δ x) 0 := by
  obtain ⟨e, he, C, hC⟩ := lip_bound (s := s) hok mu gam K' hW hW0 hF hF0
  obtain ⟨e0, he0, hwin⟩ := Metric.eventually_nhds_iff.mp (window (s := s) hok)
  set e1 := min e e0
  have he1 : 0 < e1 := lt_min he he0
  set L : ℝ →L[ℝ] ℝ →L[ℝ] ℝ := ContinuousLinearMap.smulRightL ℝ ℝ ℝ 1
  have hDc := Dfv_cont (gam := gam) hs mu K' W F hW hW0 hF hF0 hok
  have hDint : MeasureTheory.Integrable (fun x => Dfv mu gam K' W F (vS s M Lam) δ x) := by
    rw [Dfv_eq hs mu K' W F hW hW0 hF hF0 hok]
    exact MeasureTheory.integrable_finset_sum _ fun b _ => (pdJ_cont hok b).integrable_of_hasCompactSupport
      (hok.hK.of_isClosed_subset (isClosed_tsupport _) (pdJ_supp hok b))
  have hbound : MeasureTheory.Integrable (K.indicator fun _ => C) :=
    (continuousOn_const.integrableOn_compact hok.hK).integrable_indicator hok.hK.measurableSet
  obtain ⟨-, key⟩ := hasFDerivAt_integral_of_dominated_loc_of_lip' (μ := MeasureTheory.volume)
    (F := fun ε x => Phi mu gam K' W F (vS s M Lam) δ (ε, x)) (x₀ := (0:ℝ))
    (F' := fun x => L (Dfv mu gam K' W F (vS s M Lam) δ x)) (bound := K.indicator fun _ => C)
    (s := Metric.ball 0 e1) (Metric.ball_mem_nhds 0 he1)
    (fun ε hε => (Phi_cont mu K' hWc hFc hW0 hF0 hok
      (hwin (lt_of_lt_of_le (Metric.mem_ball.mp hε) (min_le_right _ _)))).aestronglyMeasurable)
    (by simp only [Phi_zero mu gam K' hW0 hF0]; exact MeasureTheory.integrable_zero _ _ _)
    ((L.continuous.comp hDc).aestronglyMeasurable)
    (Filter.Eventually.of_forall fun x ε hε => by
      have hε' : |ε| < e := by
        have := Metric.mem_ball.mp hε; rw [Real.dist_eq, sub_zero] at this
        exact lt_of_lt_of_le this (min_le_left _ _)
      rw [Phi_zero mu gam K' hW0 hF0, sub_zero, sub_zero, Real.norm_eq_abs, Real.norm_eq_abs]
      by_cases hx : x ∈ K
      · rw [Set.indicator_of_mem hx]; exact hC x hx ε hε'
      · rw [Set.indicator_of_notMem hx, Phi_off mu gam K' hok hx ε, Phi_zero mu gam K' hW0 hF0]; simp)
    hbound (Filter.Eventually.of_forall fun x => (Phi_hasDeriv mu K' hW hF hok x).hasFDerivAt)
  rw [hasDerivAt_iff_hasFDerivAt]
  rw [ContinuousLinearMap.integral_comp_comm L hDint] at key
  exact key

end interchange
end chart
end HIL1.A7s
end
