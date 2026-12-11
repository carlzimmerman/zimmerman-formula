import HIL1_Defs

/-!
# HIL1_Calc: calculus toolbox for Hilbert's variation on a chart of R^4

Lane HIL1 (Hilbert's variation, Carroll gr-qc/9712019v1 eqs. (4.65)-(4.66), in Lean). Partial derivatives along
coordinate lines (`BHS1.A5.pd`) through Frechet derivatives; product and sum rules along a line; locality;
joint smoothness of one-parameter families of functions on open sets of R x R^4 (`JS`), with partial derivatives,
eps-derivatives and the symmetry of mixed second derivatives (Schwarz); smoothness of `det4`, cofactors, `gl`, `Sg`;
inverse and symmetry facts for `gl`; the integral of a coordinate derivative of a C^1 compactly supported function.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

noncomputable section
namespace HIL1
open BHS1.A5 BHS1.A6
open scoped ContDiff

/-! ## lines and partial derivatives -/

lemma line_diff {F : X → ℝ} {x : X} (hF : DifferentiableAt ℝ F x) (i : Fin 4) :
    DifferentiableAt ℝ (fun t => F (Function.update x i t)) (x i) := by
  have h : DifferentiableAt ℝ F (Function.update x i (x i)) := by rwa [Function.update_eq_self]
  exact h.comp (x i) (hasDerivAt_update x i (x i)).differentiableAt

lemma line_hasDerivAt {F : X → ℝ} {x : X} (hF : DifferentiableAt ℝ F x) (i : Fin 4) :
    HasDerivAt (fun t => F (Function.update x i t)) (pd i F x) (x i) :=
  (line_diff hF i).hasDerivAt

lemma pd_of_hasDerivAt {F : X → ℝ} {x : X} {i : Fin 4} {v : ℝ}
    (h : HasDerivAt (fun t => F (Function.update x i t)) v (x i)) : pd i F x = v := h.deriv

lemma pd_eq_fderiv' {F : X → ℝ} {x : X} (hF : DifferentiableAt ℝ F x) (i : Fin 4) :
    pd i F x = fderiv ℝ F x (Pi.single i 1) := by
  have hF' : HasFDerivAt F (fderiv ℝ F x) (Function.update x i (x i)) := by
    rw [Function.update_eq_self]; exact hF.hasFDerivAt
  exact (hF'.comp_hasDerivAt (x i) (hasDerivAt_update x i (x i))).deriv

/-- locality of pd: eventually equal functions have equal partial derivatives. -/
lemma pd_ev {F G : X → ℝ} {x : X} (h : F =ᶠ[nhds x] G) (i : Fin 4) : pd i F x = pd i G x := by
  unfold pd
  have hc : Filter.Tendsto (fun t => Function.update x i t) (nhds (x i)) (nhds x) := by
    have := (hasDerivAt_update x i (x i)).continuousAt.tendsto
    rwa [Function.update_eq_self] at this
  have h2 : (fun t => F (Function.update x i t)) =ᶠ[nhds (x i)] fun t => G (Function.update x i t) :=
    hc.eventually h
  rw [h2.deriv_eq]

lemma pd_ev' {F G : X → ℝ} {x : X} (h : F =ᶠ[nhds x] G) (i : Fin 4) :
    (fun y => pd i F y) =ᶠ[nhds x] (fun y => pd i G y) :=
  h.eventuallyEq_nhds.mono fun _ hy => pd_ev hy i

lemma pd_zero_of_ev {F : X → ℝ} {x : X} (h : F =ᶠ[nhds x] 0) (i : Fin 4) : pd i F x = 0 := by
  rw [pd_ev h i]; exact pd_const 0 i x

/-! ## joint smoothness of families -/

/-- a family Phi(eps, x) is jointly C^infinity at every point of W. -/
def JS (W : Set (ℝ × X)) (Φ : ℝ → X → ℝ) : Prop :=
  ∀ p ∈ W, ContDiffAt ℝ ∞ (fun q : ℝ × X => Φ q.1 q.2) p

lemma inf_add_one : (∞ : WithTop ℕ∞) + 1 ≤ ∞ := by simp

lemma hasDerivAt_line_joint {f : ℝ × X → ℝ} {ε : ℝ} {y : X} (hf : DifferentiableAt ℝ f (ε, y)) (i : Fin 4) :
    HasDerivAt (fun t => f (ε, Function.update y i t)) (fderiv ℝ f (ε, y) ((0:ℝ), (Pi.single i (1:ℝ) : X))) (y i) := by
  have h1 : HasDerivAt (fun t : ℝ => (ε, Function.update y i t)) ((0:ℝ), (Pi.single i (1:ℝ) : X)) (y i) :=
    (hasDerivAt_const (y i) ε).prodMk (hasDerivAt_update y i (y i))
  have hf' : HasFDerivAt f (fderiv ℝ f (ε, y)) (ε, Function.update y i (y i)) := by
    rw [Function.update_eq_self]; exact hf.hasFDerivAt
  exact hf'.comp_hasDerivAt (y i) h1

lemma pd_joint {f : ℝ × X → ℝ} {ε : ℝ} {y : X} (hf : DifferentiableAt ℝ f (ε, y)) (i : Fin 4) :
    pd i (fun z => f (ε, z)) y = fderiv ℝ f (ε, y) ((0:ℝ), (Pi.single i (1:ℝ) : X)) :=
  (hasDerivAt_line_joint hf i).deriv

lemma hasDerivAt_eps_joint {f : ℝ × X → ℝ} {ε : ℝ} {y : X} (hf : DifferentiableAt ℝ f (ε, y)) :
    HasDerivAt (fun t => f (t, y)) (fderiv ℝ f (ε, y) ((1:ℝ), (0 : X))) ε :=
  hf.hasFDerivAt.comp_hasDerivAt ε ((hasDerivAt_id ε).prodMk (hasDerivAt_const ε y))

section JSlemmas
variable {W : Set (ℝ × X)}

lemma JS_diff {Φ : ℝ → X → ℝ} (h : JS W Φ) {p : ℝ × X} (hp : p ∈ W) :
    DifferentiableAt ℝ (fun q : ℝ × X => Φ q.1 q.2) p :=
  (h p hp).differentiableAt (by simp)

/-- (4a) partial derivatives of a jointly smooth family are jointly smooth. -/
lemma JS_pd (hW : IsOpen W) {Φ : ℝ → X → ℝ} (h : JS W Φ) (i : Fin 4) : JS W (fun ε y => pd i (Φ ε) y) := by
  intro p hp
  have hc : ContDiffAt ℝ ∞ (fun q => fderiv ℝ (fun q : ℝ × X => Φ q.1 q.2) q ((0:ℝ), (Pi.single i (1:ℝ) : X))) p :=
    ((h p hp).fderiv_right (m := ∞) inf_add_one).clm_apply contDiffAt_const
  refine hc.congr_of_eventuallyEq ?_
  filter_upwards [hW.mem_nhds hp] with q hq
  exact pd_joint (f := fun q : ℝ × X => Φ q.1 q.2) (JS_diff h hq) i

/-- (4b) eps-derivatives of a jointly smooth family are jointly smooth. -/
lemma JS_deriv (hW : IsOpen W) {Φ : ℝ → X → ℝ} (h : JS W Φ) : JS W (fun ε y => deriv (fun t => Φ t y) ε) := by
  intro p hp
  have hc : ContDiffAt ℝ ∞ (fun q => fderiv ℝ (fun q : ℝ × X => Φ q.1 q.2) q ((1:ℝ), (0 : X))) p :=
    ((h p hp).fderiv_right (m := ∞) inf_add_one).clm_apply contDiffAt_const
  refine hc.congr_of_eventuallyEq ?_
  filter_upwards [hW.mem_nhds hp] with q hq
  exact (hasDerivAt_eps_joint (f := fun q : ℝ × X => Φ q.1 q.2) (JS_diff h hq)).deriv

lemma JS_hasDerivAt {Φ : ℝ → X → ℝ} (h : JS W Φ) {ε0 : ℝ} {x : X} (hx : (ε0, x) ∈ W) :
    HasDerivAt (fun ε => Φ ε x) (deriv (fun ε => Φ ε x) ε0) ε0 :=
  (hasDerivAt_eps_joint (f := fun q : ℝ × X => Φ q.1 q.2) (JS_diff h hx)).differentiableAt.hasDerivAt

lemma JS_slice {Φ : ℝ → X → ℝ} (h : JS W Φ) {ε0 : ℝ} {O : Set X} (hO : ∀ y ∈ O, (ε0, y) ∈ W) :
    ContDiffOn ℝ ∞ (Φ ε0) O := by
  intro y hy
  have h1 : ContDiffAt ℝ ∞ (fun y : X => ((ε0, y) : ℝ × X)) y := contDiffAt_const.prodMk contDiffAt_id
  exact ((h _ (hO y hy)).comp y h1).contDiffWithinAt

/-- (4c) Schwarz: the eps-derivative of a partial derivative is the partial derivative of the eps-derivative. -/
lemma JS_schwarz (hW : IsOpen W) {Φ : ℝ → X → ℝ} (h : JS W Φ) {ε0 : ℝ} {x : X} (hx : (ε0, x) ∈ W) (i : Fin 4) :
    HasDerivAt (fun ε => pd i (Φ ε) x) (pd i (fun y => deriv (fun ε => Φ ε y) ε0) x) ε0 := by
  set f : ℝ × X → ℝ := fun q => Φ q.1 q.2 with hf
  set e : ℝ × X := ((0:ℝ), (Pi.single i (1:ℝ) : X)) with he
  set u : ℝ × X := ((1:ℝ), (0 : X)) with hu
  have hp := h _ hx
  have hdf : DifferentiableAt ℝ (fderiv ℝ f) (ε0, x) :=
    (hp.fderiv_right (m := 1) (by simp)).differentiableAt one_ne_zero
  have hsym := (hp.isSymmSndFDerivAt (by simp)) u e
  -- the left side
  have h1 : HasDerivAt (fun ε => fderiv ℝ f (ε, x) e) (fderiv ℝ (fderiv ℝ f) (ε0, x) u e) ε0 := by
    have hc := hdf.hasFDerivAt.comp_hasDerivAt ε0 ((hasDerivAt_id ε0).prodMk (hasDerivAt_const ε0 x))
    have := hc.clm_apply (hasDerivAt_const ε0 e)
    simpa using this
  have hev1 : (fun ε => pd i (Φ ε) x) =ᶠ[nhds ε0] fun ε => fderiv ℝ f (ε, x) e := by
    have hcont : Continuous (fun t : ℝ => ((t, x) : ℝ × X)) := continuous_id.prodMk continuous_const
    filter_upwards [hcont.continuousAt.preimage_mem_nhds (hW.mem_nhds hx)] with ε hε
    exact pd_joint (f := f) (JS_diff h hε) i
  -- the right side
  have hev2 : (fun y => deriv (fun ε => Φ ε y) ε0) =ᶠ[nhds x] fun y => fderiv ℝ f (ε0, y) u := by
    have hcont : Continuous (fun y : X => ((ε0, y) : ℝ × X)) := continuous_const.prodMk continuous_id
    filter_upwards [hcont.continuousAt.preimage_mem_nhds (hW.mem_nhds hx)] with y hy
    exact (hasDerivAt_eps_joint (f := f) (JS_diff h hy)).deriv
  have h2 : HasDerivAt (fun t => fderiv ℝ f (ε0, Function.update x i t) u)
      (fderiv ℝ (fderiv ℝ f) (ε0, x) e u) (x i) := by
    have hl : HasDerivAt (fun t : ℝ => ((ε0, Function.update x i t) : ℝ × X)) e (x i) :=
      (hasDerivAt_const (x i) ε0).prodMk (hasDerivAt_update x i (x i))
    have hdf' : HasFDerivAt (fderiv ℝ f) (fderiv ℝ (fderiv ℝ f) (ε0, x)) (ε0, Function.update x i (x i)) := by
      rw [Function.update_eq_self]; exact hdf.hasFDerivAt
    have hc := hdf'.comp_hasDerivAt (x i) hl
    have := hc.clm_apply (hasDerivAt_const (x i) u)
    simpa using this
  rw [pd_ev hev2 i, pd_of_hasDerivAt h2, ← hsym]
  exact h1.congr_of_eventuallyEq hev1

end JSlemmas

/-! ## smoothness on X, single functions -/

lemma pd_contDiffOn {F : X → ℝ} {U : Set X} (hU : IsOpen U) (hF : ContDiffOn ℝ ∞ F U) (i : Fin 4) :
    ContDiffOn ℝ ∞ (fun y => pd i F y) U := by
  intro y hy
  have hFa : ContDiffAt ℝ ∞ F y := hF.contDiffAt (hU.mem_nhds hy)
  have hc : ContDiffAt ℝ ∞ (fun z => fderiv ℝ F z (Pi.single i 1)) y :=
    (hFa.fderiv_right (m := ∞) inf_add_one).clm_apply contDiffAt_const
  refine (hc.congr_of_eventuallyEq ?_).contDiffWithinAt
  filter_upwards [hU.mem_nhds hy] with z hz
  exact pd_eq_fderiv' ((hF.contDiffAt (hU.mem_nhds hz)).differentiableAt (by simp)) i

lemma diff_of_contDiffOn {F : X → ℝ} {U : Set X} (hU : IsOpen U) (hF : ContDiffOn ℝ ∞ F U) {y : X} (hy : y ∈ U) :
    DifferentiableAt ℝ F y :=
  (hF.contDiffAt (hU.mem_nhds hy)).differentiableAt (by simp)

/-- Schwarz for one function on X. -/
lemma pd_pd_comm {F : X → ℝ} {U : Set X} (hU : IsOpen U) (hF : ContDiffOn ℝ ∞ F U) {x : X} (hx : x ∈ U)
    (i j : Fin 4) : pd i (fun y => pd j F y) x = pd j (fun y => pd i F y) x := by
  have hFa : ContDiffAt ℝ ∞ F x := hF.contDiffAt (hU.mem_nhds hx)
  have hdf : DifferentiableAt ℝ (fderiv ℝ F) x :=
    (hFa.fderiv_right (m := 1) (by simp)).differentiableAt one_ne_zero
  have hsym := (hFa.isSymmSndFDerivAt (by simp)) (Pi.single i 1) (Pi.single j 1)
  have key : ∀ k l : Fin 4, pd k (fun y => pd l F y) x = fderiv ℝ (fderiv ℝ F) x (Pi.single k 1) (Pi.single l 1) := by
    intro k l
    have hev : (fun y => pd l F y) =ᶠ[nhds x] fun y => fderiv ℝ F y (Pi.single l 1) := by
      filter_upwards [hU.mem_nhds hx] with y hy
      exact pd_eq_fderiv' (diff_of_contDiffOn hU hF hy) l
    rw [pd_ev hev k]
    have hd2 : DifferentiableAt ℝ (fun y => fderiv ℝ F y (Pi.single l 1)) x :=
      hdf.clm_apply (differentiableAt_const _)
    rw [pd_eq_fderiv' hd2 k]
    have := (hdf.hasFDerivAt.clm_apply (hasFDerivAt_const (Pi.single l (1:ℝ) : X) x)).fderiv
    rw [this]; simp
  rw [key, key, hsym]

/-! ## matrices: det4, cofactors, gl, Sg -/

lemma contDiff_det4 : ContDiff ℝ ∞ det4 := by
  unfold det4; fun_prop

lemma contDiff_cof (a b : Fin 4) : ContDiff ℝ ∞ (fun G : M4 => cof G a b) := by
  fin_cases a <;> fin_cases b <;> simp [cof] <;> fun_prop

lemma contDiffAt_gl {G : M4} (hd : det4 G ≠ 0) (a b : Fin 4) : ContDiffAt ℝ ∞ (fun G : M4 => gl G a b) G := by
  unfold gl
  exact (contDiff_cof b a).contDiffAt.div contDiff_det4.contDiffAt hd

lemma contDiffAt_Sg {G : M4} (hd : det4 G < 0) : ContDiffAt ℝ ∞ Sg G := by
  unfold Sg
  have h1 : ContDiffAt ℝ ∞ (fun G : M4 => -det4 G) G := contDiff_det4.contDiffAt.neg
  have hpos : 0 < -det4 G := by linarith
  exact (h1.sqrt hpos.ne').inv (Real.sqrt_pos.mpr hpos).ne'

lemma Sg_pos {G : M4} (hd : det4 G < 0) : 0 < Sg G := by
  unfold Sg; exact inv_pos.mpr (Real.sqrt_pos.mpr (by linarith))

lemma gl_left (G : M4) (hd : det4 G ≠ 0) (b d : Fin 4) : ∑ c, gl G b c * G c d = if b = d then 1 else 0 := by
  have h1 : (Matrix.of G) * (Matrix.of (gl G)) = 1 := by
    ext a c; simp [Matrix.mul_apply, gl_inverse G hd, Matrix.one_apply]
  have h2 : (Matrix.of (gl G)) * (Matrix.of G) = 1 := mul_eq_one_comm.mp h1
  have := congrFun (congrFun h2 b) d
  simpa [Matrix.mul_apply, Matrix.one_apply] using this

lemma gl_symm (G : M4) (hG : ∀ a b, G a b = G b a) (a b : Fin 4) : gl G a b = gl G b a := by
  by_cases hd : det4 G = 0
  · simp [gl, hd]
  have hr : (Matrix.of G) * (Matrix.of (gl G)) = 1 := by
    ext a c; simp [Matrix.mul_apply, gl_inverse G hd, Matrix.one_apply]
  have hT : Matrix.transpose (Matrix.of G) = Matrix.of G := by
    ext i j; exact hG j i
  have ht : Matrix.transpose (Matrix.of (gl G)) * Matrix.of G = 1 := by
    calc Matrix.transpose (Matrix.of (gl G)) * Matrix.of G = Matrix.transpose (Matrix.transpose (Matrix.of G) * Matrix.of (gl G)) := by
          rw [Matrix.transpose_mul, Matrix.transpose_transpose]
      _ = Matrix.transpose (Matrix.of G * Matrix.of (gl G)) := by rw [hT]
      _ = 1 := by rw [hr, Matrix.transpose_one]
  have he : Matrix.transpose (Matrix.of (gl G)) = Matrix.of (gl G) := by
    calc Matrix.transpose (Matrix.of (gl G)) = Matrix.transpose (Matrix.of (gl G)) * (Matrix.of G * Matrix.of (gl G)) := by
          rw [hr, Matrix.mul_one]
      _ = (Matrix.transpose (Matrix.of (gl G)) * Matrix.of G) * Matrix.of (gl G) := by rw [Matrix.mul_assoc]
      _ = Matrix.of (gl G) := by rw [ht, Matrix.one_mul]
  have := congrFun (congrFun he b) a
  simpa using this

/-- chain rule for a function of the matrix along a curve, with the derivative read off its line derivative. -/
lemma line_chain {Ψ : M4 → ℝ} {G0 : M4} (hΨ : DifferentiableAt ℝ Ψ G0) {γ : ℝ → M4} {E : M4} {t0 : ℝ}
    (hγ : HasDerivAt γ E t0) (hγ0 : γ t0 = G0) {v : ℝ} (hline : HasDerivAt (fun ε => Ψ (lineM G0 E ε)) v 0) :
    HasDerivAt (fun t => Ψ (γ t)) v t0 := by
  have hL : HasDerivAt (lineM G0 E) E 0 := by
    rw [hasDerivAt_pi]; intro a; rw [hasDerivAt_pi]; intro b
    simpa [lineM] using ((hasDerivAt_id (0:ℝ)).mul_const (E a b)).const_add (G0 a b)
  have hL0 : lineM G0 E 0 = G0 := by funext a b; simp [lineM]
  have hΨ' : HasFDerivAt Ψ (fderiv ℝ Ψ G0) (lineM G0 E 0) := by rw [hL0]; exact hΨ.hasFDerivAt
  have h1 := hΨ'.comp_hasDerivAt 0 hL
  have hv : v = fderiv ℝ Ψ G0 E := hline.unique h1
  have hΨ'' : HasFDerivAt Ψ (fderiv ℝ Ψ G0) (γ t0) := by rw [hγ0]; exact hΨ.hasFDerivAt
  rw [hv]; exact hΨ''.comp_hasDerivAt t0 hγ

/-! ## integral of a coordinate derivative -/

lemma div_integral_zero' {J : X → ℝ} {U Kc : Set X} (hU : IsOpen U) (hJ : ContDiffOn ℝ ∞ J U)
    (hK : IsCompact Kc) (hKU : Kc ⊆ U) (hsupp : tsupport J ⊆ Kc) (b : Fin 4) :
    ∫ x, pd b J x = 0 := by
  have hJev : ∀ x, x ∉ Kc → J =ᶠ[nhds x] 0 := fun x hx =>
    notMem_tsupport_iff_eventuallyEq.mp fun h' => hx (hsupp h')
  have hdsupp : tsupport (fun y => pd b J y) ⊆ Kc := by
    refine closure_minimal (fun y hy => ?_) hK.isClosed
    by_contra hyK
    exact hy (pd_zero_of_ev (hJev y hyK) b)
  have hJc : Continuous J := hJ.continuousOn.continuous_of_tsupport_subset hU (hsupp.trans hKU)
  have hdc : Continuous (fun y => pd b J y) :=
    (pd_contDiffOn hU hJ b).continuousOn.continuous_of_tsupport_subset hU (hdsupp.trans hKU)
  have iJ : MeasureTheory.Integrable J :=
    hJc.integrable_of_hasCompactSupport (hK.of_isClosed_subset (isClosed_tsupport _) hsupp)
  have idJ : MeasureTheory.Integrable (fun y => pd b J y) :=
    hdc.integrable_of_hasCompactSupport (hK.of_isClosed_subset (isClosed_tsupport _) hdsupp)
  have hline : ∀ x, HasLineDerivAt ℝ J (pd b J x) x (Pi.single b 1) := by
    intro x
    by_cases hx : x ∈ U
    · have hd := diff_of_contDiffOn hU hJ hx
      rw [pd_eq_fderiv' hd b]
      exact hd.hasFDerivAt.hasLineDerivAt _
    · have hxK : x ∉ Kc := fun h => hx (hKU h)
      have h0 := hJev x hxK
      rw [pd_zero_of_ev h0 b]
      have : HasFDerivAt J (0 : X →L[ℝ] ℝ) x := (hasFDerivAt_const (0:ℝ) x).congr_of_eventuallyEq h0
      simpa using this.hasLineDerivAt (Pi.single b 1)
  have h := integral_bilinear_hasLineDerivAt_right_eq_neg_left_of_integrable (μ := MeasureTheory.volume)
    (f := J) (f' := fun x => pd b J x)
    (g := fun _ => (1:ℝ)) (g' := fun _ => (0:ℝ)) (v := Pi.single b 1) (B := ContinuousLinearMap.mul ℝ ℝ)
    (by simpa using idJ) (by simp) (by simpa using iJ) (fun x _ => hline x)
    (fun x _ => by simpa using ((hasFDerivAt_const (1:ℝ) x).hasLineDerivAt (Pi.single b (1:ℝ))))
  simp at h
  linarith

end HIL1
end
