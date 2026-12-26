import NCC1_Curv
/-! G13: a cloud of any shape at rest (Majumdar 1947, Papapetrou 1947). -/
open MeasureTheory Set Filter Topology
namespace NCC1

/-- what does not change in time has no slope along t -/
lemma D_still {F : Event → ℝ} (hF : ∀ x t, F (Function.update x 0 t) = F x) (x : Event) : D 0 F x = 0 := by
  unfold D
  by_cases d : DifferentiableAt ℝ F x
  · have l : HasDerivAt (fun t : ℝ => x + t • (Pi.single 0 1 : Event)) (Pi.single 0 1) 0 := by
      simpa using ((hasDerivAt_id' (0 : ℝ)).smul_const (Pi.single 0 1 : Event)).const_add x
    have h := (show HasFDerivAt F (fderiv ℝ F x) (x + (0 : ℝ) • (Pi.single 0 1 : Event)) by simpa using d.hasFDerivAt).comp_hasDerivAt 0 l
    have e : (F ∘ fun t : ℝ => x + t • (Pi.single 0 1 : Event)) = fun _ => F x := by
      funext t
      have : x + t • (Pi.single 0 1 : Event) = Function.update x 0 (x 0 + t) := by
        funext i; by_cases hi : i = 0
        · subst hi; simp
        · simp [hi]
      simp only [Function.comp, this, hF]
    rw [e] at h
    exact h.unique (hasDerivAt_const 0 _)
  · rw [fderiv_zero_of_not_differentiableAt d]; rfl
/-- nor do its slopes change -/
lemma still_D {F : Event → ℝ} (hF : ∀ x t, F (Function.update x 0 t) = F x) (i : Fin 4) (x : Event) (t : ℝ) : D i F (Function.update x 0 t) = D i F x := by
  have u : ∀ y : Event, ∀ s : ℝ, y + s • (Pi.single 0 1 : Event) = Function.update y 0 (y 0 + s) := fun y s => by
    funext i; by_cases hi : i = 0
    · subst hi; simp
    · simp [hi]
  have e : (fun y => F (y + (t - x 0) • (Pi.single 0 1 : Event))) = F := by funext y; rw [u, hF]
  have k := fderiv_comp_add_right (𝕜 := ℝ) (f := F) (x := x) ((t - x 0) • (Pi.single 0 1 : Event))
  rw [e, u, add_sub_cancel] at k
  unfold D; rw [k]

section
variable {U : Event → ℝ} (hU : ContDiff ℝ 2 U)
include hU
lemma U_diff (x : Event) : DifferentiableAt ℝ U x := hU.differentiable (by simp) x
lemma dU_diff (x : Event) : DifferentiableAt ℝ (fderiv ℝ U) x := (hU.fderiv_right (m := 1) (by norm_num)).differentiable (by simp) x
lemma DU_diff (i : Fin 4) (x : Event) : DifferentiableAt ℝ (D i U) x := (dU_diff hU x).clm_apply (differentiableAt_const _)
lemma D_D (i j : Fin 4) (x : Event) : D i (D j U) x = fderiv ℝ (fderiv ℝ U) x (Pi.single i 1) (Pi.single j 1) := by
  show fderiv ℝ (fun z => fderiv ℝ U z (Pi.single j 1)) x (Pi.single i 1) = _
  rw [((dU_diff hU x).hasFDerivAt.clm_apply (hasFDerivAt_const (Pi.single j 1 : Event) x)).fderiv]
  simp
lemma D_symm (i j : Fin 4) (x : Event) : D i (D j U) x = D j (D i U) x := by
  rw [D_D hU, D_D hU]
  exact (hU.contDiffAt.isSymmSndFDerivAt (by simp)) _ _
/-- slope of f h(U) -/
lemma D_mul_comp {f : Event → ℝ} {h : ℝ → ℝ} {h' : ℝ} {x : Event} (hf : DifferentiableAt ℝ f x) (hh : HasDerivAt h h' (U x)) (e : Fin 4) :
    D e (fun z => f z * h (U z)) x = D e f x * h (U x) + f x * (h' * D e U x) := by
  have a := hf.hasFDerivAt.fun_mul (hh.comp_hasFDerivAt x (U_diff hU x).hasFDerivAt)
  unfold D
  rw [show (fun z => f z * h (U z)) = fun z => f z * (h ∘ U) z from rfl, a.fderiv]
  simp; ring
lemma D_comp {h : ℝ → ℝ} {h' : ℝ} {x : Event} (hh : HasDerivAt h h' (U x)) (e : Fin 4) : D e (fun z => h (U z)) x = h' * D e U x := by
  have := D_mul_comp hU (f := fun _ => 1) (differentiableAt_const _) hh e
  simpa [D_const] using this
end

lemma D_neg (f : Event → ℝ) (e : Fin 4) (x : Event) : D e (fun z => -f z) x = -D e f x := by
  unfold D; rw [fderiv_fun_neg]; rfl

/-- the cloud's Christoffel symbols, from p = grad U/U and q = grad U/U^5 -/
def tab (p q : Fin 4 → ℝ) (c a b : Fin 4) : ℝ :=
  (![![![0, -p 1, -p 2, -p 3], ![-p 1, 0, 0, 0], ![-p 2, 0, 0, 0], ![-p 3, 0, 0, 0]],
     ![![-q 1, 0, 0, 0], ![0, p 1, p 2, p 3], ![0, p 2, -p 1, 0], ![0, p 3, 0, -p 1]],
     ![![-q 2, 0, 0, 0], ![0, -p 2, p 1, 0], ![0, p 1, p 2, p 3], ![0, 0, p 3, -p 2]],
     ![![-q 3, 0, 0, 0], ![0, -p 3, 0, p 1], ![0, 0, -p 3, p 2], ![0, p 1, p 2, p 3]]] : Fin 4 → Fin 4 → Fin 4 → ℝ) c a b

lemma D_tab (p q : Fin 4 → Event → ℝ) (e c a b : Fin 4) (x : Event) : D e (fun z => tab (fun i => p i z) (fun i => q i z) c a b) x = tab (fun i => D e (p i) x) (fun i => D e (q i) x) c a b := by
  fin_cases c <;> fin_cases a <;> fin_cases b <;> simp [tab, D_const, D_neg]

/-- the cloud's Ricci curvature: V = U, u its slope, S its second slopes -/
noncomputable def ricU (V : ℝ) (u : Fin 4 → ℝ) (S : Fin 4 → Fin 4 → ℝ) (a b : Fin 4) : ℝ :=
  if a = b then (if a = 0 then -(S 1 1 + S 2 2 + S 3 3) / V ^ 5 + (u 1 ^ 2 + u 2 ^ 2 + u 3 ^ 2) / V ^ 6 else -2 * u a ^ 2 / V ^ 2 - ((S 1 1 + S 2 2 + S 3 3) / V - (u 1 ^ 2 + u 2 ^ 2 + u 3 ^ 2) / V ^ 2)) else -2 * u a * u b / V ^ 2

lemma ric_alg {V : ℝ} (hV : V ≠ 0) (u : Fin 4 → ℝ) (S : Fin 4 → Fin 4 → ℝ) (u0 : u 0 = 0) (S0 : ∀ i, S 0 i = 0) (h1 : S 2 1 = S 1 2) (h2 : S 3 1 = S 1 3) (h3 : S 3 2 = S 2 3) (a b : Fin 4) :
    (∑ c, (tab (fun i => (S c i * V - u i * u c) / V ^ 2) (fun i => (S c i * V - 5 * u i * u c) / V ^ 6) c a b - tab (fun i => (S b i * V - u i * u b) / V ^ 2) (fun i => (S b i * V - 5 * u i * u b) / V ^ 6) c a c)) +
      ∑ c, ∑ d, (tab (fun i => u i / V) (fun i => u i / V ^ 5) c c d * tab (fun i => u i / V) (fun i => u i / V ^ 5) d a b - tab (fun i => u i / V) (fun i => u i / V ^ 5) c b d * tab (fun i => u i / V) (fun i => u i / V ^ 5) d a c) = ricU V u S a b := by
  fin_cases a <;> fin_cases b <;> simp [tab, ricU, Fin.sum_univ_four, u0, S0, h1, h2, h3] <;> field_simp <;> ring

section
variable {U : Event → ℝ} (hU : ContDiff ℝ 2 U) (pos : ∀ x, 0 < U x) (still : ∀ x t, U (Function.update x 0 t) = U x)
include hU pos still

lemma gam_cloud (c a b : Fin 4) (z : Event) : Gam (cloud U) c a b z = tab (fun i => D i U z * (U z)⁻¹) (fun i => D i U z * (U z ^ 5)⁻¹) c a b := by
  have u0 := (pos z).ne'
  have t0 := D_still still z
  have d0 : ∀ e, D e (fun z => -(1 / U z) ^ 2) z = 2 * D e U z / U z ^ 3 := fun e => by
    have : HasDerivAt (fun y : ℝ => -(1 / y) ^ 2) (2 / U z ^ 3) (U z) := by
      refine ((((hasDerivAt_const (U z) (1 : ℝ)).fun_div (hasDerivAt_id' (U z)) u0).fun_pow 2).fun_neg).congr_deriv ?_
      simp only [Nat.cast_ofNat, Nat.add_one_sub_one, pow_one]
      field_simp; ring
    rw [D_comp hU this]; ring
  have d0' : ∀ e, D e (fun z => -(U z ^ 2)⁻¹) z = 2 * D e U z / U z ^ 3 := fun e => by simpa only [one_div, inv_pow] using d0 e
  have d1 : ∀ e, D e (fun z => U z ^ 2) z = 2 * U z * D e U z := fun e => by
    rw [D_comp hU (h := fun y => y ^ 2) (h' := 2 * U z) (by simpa using (hasDerivAt_id' (U z)).fun_pow 2)]
  show Gam (fun z => Matrix.diagonal ![-(1 / U z) ^ 2, U z ^ 2, U z ^ 2, U z ^ 2]) c a b z = _
  rw [gam_diag _ z (by intro i; fin_cases i <;> simp [u0])]
  fin_cases c <;> fin_cases a <;> fin_cases b <;> simp [tab, d0', d1, t0] <;> field_simp

lemma ric_cloud (a b : Fin 4) (x : Event) : Ric (cloud U) a b x = ricU (U x) (fun i => D i U x) (fun i j => D i (D j U) x) a b := by
  have v0 := (pos x).ne'
  have g : ∀ c a b, Gam (cloud U) c a b = fun z => tab (fun i => D i U z * (U z)⁻¹) (fun i => D i U z * (U z ^ 5)⁻¹) c a b := fun c a b => funext (gam_cloud hU pos still c a b)
  have dp : ∀ e i, D e (fun z => D i U z * (U z)⁻¹) x = (D e (D i U) x * U x - D i U x * D e U x) / U x ^ 2 := fun e i => by
    rw [D_mul_comp hU (h := fun y => y⁻¹) (DU_diff hU i x) (hasDerivAt_inv v0)]; field_simp; ring
  have dq : ∀ e i, D e (fun z => D i U z * (U z ^ 5)⁻¹) x = (D e (D i U) x * U x - 5 * D i U x * D e U x) / U x ^ 6 := fun e i => by
    rw [D_mul_comp hU (h := fun y => (y ^ 5)⁻¹) (DU_diff hU i x) (((hasDerivAt_id' (U x)).fun_pow 5).fun_inv (pow_ne_zero 5 v0))]; field_simp; ring
  have dt : ∀ e c a b, D e (Gam (cloud U) c a b) x = tab (fun i => (D e (D i U) x * U x - D i U x * D e U x) / U x ^ 2) (fun i => (D e (D i U) x * U x - 5 * D i U x * D e U x) / U x ^ 6) c a b := fun e c a b => by
    rw [g, D_tab (fun i z => D i U z * (U z)⁻¹) (fun i z => D i U z * (U z ^ 5)⁻¹)]
    simp only [dp, dq]
  rw [← ric_alg v0 (fun i => D i U x) (fun i j => D i (D j U) x) (D_still still x) (fun i => D_still (still_D still i) x) (D_symm hU 2 1 x) (D_symm hU 3 1 x) (D_symm hU 3 2 x) a b]
  unfold Ric
  simp only [dt, gam_cloud hU pos still, div_eq_mul_inv]

omit hU still in
lemma cloud_inv (x : Event) : (cloud U x)⁻¹ = Matrix.diagonal ![-U x ^ 2, 1 / U x ^ 2, 1 / U x ^ 2, 1 / U x ^ 2] := by
  have v0 := (pos x).ne'
  unfold cloud
  rw [diag_inv (by intro i; fin_cases i <;> simp [v0])]
  congr 1; funext i; fin_cases i <;> simp

lemma scal_cloud (x : Event) : Scal (cloud U) x = -2 * (D 1 (D 1 U) x + D 2 (D 2 U) x + D 3 (D 3 U) x) / U x ^ 3 := by
  have v0 := (pos x).ne'
  unfold Scal
  simp only [ric_cloud hU pos still, cloud_inv pos]
  simp [Fin.sum_univ_four, Matrix.diagonal, ricU]
  field_simp; ring
end

theorem g13 : G13 := by
  intro G U hG hU pos still k e s rho x
  have p0 := Real.pi_pos
  have v0 := (pos x).ne'
  have t0 := D_still still x
  set P := D 1 U x ^ 2 + D 2 U x ^ 2 + D 3 U x ^ 2 with hP
  have P0 : 0 ≤ P := by positivity
  have st : steep U x ^ 2 = P := by
    unfold steep; rw [Real.sq_sqrt (Finset.sum_nonneg fun _ _ => sq_nonneg _), Fin.sum_univ_three]; rfl
  have ss : s x ^ 2 = P / U x ^ 4 := by show (steep U x / U x ^ 2) ^ 2 = _; rw [div_pow, st]; ring
  -- if U is level at x, so are all its slopes
  have lev : steep U x = 0 → ∀ a, D a U x = 0 := fun h => by
    rw [h] at st
    have : P = 0 := by rw [← st]; ring
    have h1 : D 1 U x = 0 := by nlinarith [sq_nonneg (D 1 U x), sq_nonneg (D 2 U x), sq_nonneg (D 3 U x)]
    have h2 : D 2 U x = 0 := by nlinarith [sq_nonneg (D 1 U x), sq_nonneg (D 2 U x), sq_nonneg (D 3 U x)]
    have h3 : D 3 U x = 0 := by nlinarith [sq_nonneg (D 1 U x), sq_nonneg (D 2 U x), sq_nonneg (D 3 U x)]
    intro a; fin_cases a
    · exact t0
    · exact h1
    · exact h2
    · exact h3
  have se : ∀ a, s x * e x a = D a U x / U x := fun a => by
    show steep U x / U x ^ 2 * (U x * D a U x / steep U x) = _
    by_cases h : steep U x = 0
    · rw [lev h a, h]; simp
    · field_simp
  refine ⟨fun a b => ?_, ?_, fun a => ?_⟩
  · -- Einstein's equations
    have fi : field G (fun q => q) (cloud U x) (k x) (e x) (s x) a b = (s x ^ 2 * cloud U x a b + 2 * s x ^ 2 * (k x a * k x b) - 2 * ((s x * e x a) * (s x * e x b))) / (8 * Real.pi * G) := by
      unfold field lagr
      rw [integral_id]; field_simp; ring
    show Ric (cloud U) a b x - Scal (cloud U) x / 2 * cloud U x a b = 8 * Real.pi * G * (rho x * (k x a * k x b) + field G (fun q => q) (cloud U x) (k x) (e x) (s x) a b)
    rw [fi, se, se, ss, ric_cloud hU pos still, scal_cloud hU pos still]
    have hr : rho x = -(D 1 (D 1 U) x + D 2 (D 2 U) x + D 3 (D 3 U) x) / (4 * Real.pi * G * U x ^ 3) := by
      show -(∑ i : Fin 3, D i.succ (D i.succ U) x) / _ = _
      rw [Fin.sum_univ_three]; rfl
    have hk : k x = ![-(1 / U x), 0, 0, 0] := rfl
    rw [hr, hk, hP]
    unfold cloud
    fin_cases a <;> fin_cases b <;> simp [ricU, Matrix.diagonal, t0] <;> field_simp <;> ring
  · -- the flux starts on the fluid
    have dt : ∀ z, √(-(cloud U z).det) = U z ^ 2 := fun z => by
      have := (pos z).ne'
      have e : -(cloud U z).det = (U z ^ 2) ^ 2 := by unfold cloud; rw [Matrix.det_diagonal]; simp [Fin.prod_univ_four]; field_simp
      rw [e, Real.sqrt_sq (sq_nonneg _)]
    have fl : ∀ i : Fin 3, D i.succ (fun z => √(-(cloud U z).det) * (-(D i.succ U z / U z ^ 2) / (4 * Real.pi * G))) x = D i.succ (D i.succ U) x * (-(1 / (4 * Real.pi * G))) := fun i => by
      have e : (fun z => √(-(cloud U z).det) * (-(D i.succ U z / U z ^ 2) / (4 * Real.pi * G))) = fun z => D i.succ U z * (fun _ : ℝ => -(1 / (4 * Real.pi * G))) (U z) := by
        funext z; have := (pos z).ne'; rw [dt]; field_simp
      rw [e, D_mul_comp hU (DU_diff hU _ x) (hasDerivAt_const (U x) (-(1 / (4 * Real.pi * G))))]; ring
    simp only [fl]
    show _ = √(-(cloud U x).det) * (-(∑ i : Fin 3, D i.succ (D i.succ U) x) / (4 * Real.pi * G * U x ^ 3) * U x)
    rw [dt, ← Finset.sum_mul]; field_simp
  · -- push and pull cancel
    have : HasDerivAt (fun y : ℝ => Real.log (1 / y)) (-(1 / U x)) (U x) := by
      have := (Real.hasDerivAt_log v0).fun_neg
      simpa [one_div, Real.log_inv] using this
    rw [D_comp hU this, se]; ring
end NCC1
