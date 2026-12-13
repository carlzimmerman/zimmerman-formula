import QW4CD_Defs

/-!
# QW4CD_Geom: the record's geometry on the unfixed static chart, in closed form

Closed-form tables (lowered metric, its derivatives, Christoffel symbols and their derivatives, the diagonal
Ricci tensor, the Ricci scalar) for g = diag(-N^2, A^2, R^2, R^2 sin^2 theta) with N, A, R INDEPENDENT, each
proved equal to HIL1's first-principles object on the chart domain `D6 U`, in the pattern of SRA1's
`SRA1_Geom.lean` and BHS1 A5 (`Gam_cf`, `pd_Gam1`, `Ric_cf`).

Two entries of `Gamcf` and `dGtcf` are written in sin/cos form (the double-angle identity): Gamma^theta_phi_phi
= -sin theta cos theta and Gamma^phi_theta_phi = cos theta / sin theta. They are equal to the emitted forms
and the equality to the record object is proved below, so nothing is weakened.
-/

noncomputable section
namespace QW4CD
open BHS1.A5 BHS1.A6 HIL1 MeasureTheory
open scoped ContDiff

/-- `hd_close` with the cos^2 -> 1 - sin^2 normalization in the final arithmetic. -/
macro "hd_close2" : tactic => `(tactic| (
  apply HasDerivAt.deriv
  apply HasDerivAt.congr_deriv
  repeat' (first | hd_step | assumption | (norm_num; done))
  try simp only [npowRec]
  all_goals (first
    | ring1
    | (field_simp; ring1)
    | (field_simp; nlinarith))))

variable {U : Set ℝ} {N A R : ℝ → ℝ}

/-! ## The lowered metric's derivative tables -/

/-- d/dr of the lowered metric diag(-N^2, A^2, R^2, R^2 sin^2 theta) in slots. -/
def lowdgr (n n1 a a1 rr r1 θ : ℝ) : Fin 4 → Fin 4 → ℝ :=
  ![![(-2 * n * n1), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (2 * a * a1), (0 : ℝ), (0 : ℝ)],
    ![(0 : ℝ), (0 : ℝ), (2 * rr * r1), (0 : ℝ)],
    ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (2 * rr * r1 * (Real.sin θ) ^ 2)]]

/-- d/dtheta of the lowered metric in slots (only the phi-phi entry moves). -/
def lowdgt (n n1 a a1 rr r1 θ : ℝ) : Fin 4 → Fin 4 → ℝ :=
  ![![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)], ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)],
    ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (0 : ℝ)],
    ![(0 : ℝ), (0 : ℝ), (0 : ℝ), (2 * Real.cos θ * Real.sin θ * rr ^ 2)]]

/-! ## Hypotheses: positivity and first/second derivatives on U -/

/-- the hypotheses used by the tables. -/
structure cd_Hyp (U : Set ℝ) (N A R N1 N2 A1 A2 R1 R2 : ℝ → ℝ) : Prop where
  hU : IsOpen U
  pos : ∀ r ∈ U, 0 < r
  Np : ∀ r ∈ U, 0 < N r
  Ap : ∀ r ∈ U, 0 < A r
  Rp : ∀ r ∈ U, 0 < R r
  dN : ∀ r ∈ U, HasDerivAt N (N1 r) r
  dN1 : ∀ r ∈ U, HasDerivAt N1 (N2 r) r
  dA : ∀ r ∈ U, HasDerivAt A (A1 r) r
  dA1 : ∀ r ∈ U, HasDerivAt A1 (A2 r) r
  dR : ∀ r ∈ U, HasDerivAt R (R1 r) r
  dR1 : ∀ r ∈ U, HasDerivAt R1 (R2 r) r

section cd_general
variable {N1 N2 A1 A2 R1 R2 : ℝ → ℝ}

/-- C1: the record's lowered metric of the static field is diag(-N^2, A^2, R^2, R^2 sin^2 theta). -/
lemma cd_low (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) {y : X} (hy : y ∈ D6 U) (a b : Fin 4) :
    low (sG3 N A R) a b y = lowcf (N (y 1)) (A (y 1)) (R (y 1)) (y 2) a b := by
  have h1 : y 1 ≠ 0 := (hH.pos _ hy.1).ne'
  have h2 : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have h3 : N (y 1) ≠ 0 := (hH.Np _ hy.1).ne'
  have h4 : A (y 1) ≠ 0 := (hH.Ap _ hy.1).ne'
  have h5 : R (y 1) ≠ 0 := (hH.Rp _ hy.1).ne'
  unfold low gl mat
  fin_cases a <;> fin_cases b <;>
    simp [det4, cof, sG3, scf3, lowcf, Matrix.cons_val] <;> field_simp

lemma cd_low_on (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) (a b : Fin 4) :
    ∀ y ∈ D6 U, low (sG3 N A R) a b y = (fun r θ => lowcf (N r) (A r) (R r) θ a b) (y 1) (y 2) :=
  fun _ hy => cd_low hH hy a b

/-- C1b: no time or azimuth dependence. -/
lemma cd_pdl0 (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) {y : X} (hy : y ∈ D6 U) (a b : Fin 4) :
    pd 0 (low (sG3 N A R) a b) y = 0 := by
  rw [pd_congr (isOpen_D6 hH.hU) (cd_low_on hH a b) hy]
  exact pd0 (fun r θ => lowcf (N r) (A r) (R r) θ a b) y

lemma cd_pdl3 (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) {y : X} (hy : y ∈ D6 U) (a b : Fin 4) :
    pd 3 (low (sG3 N A R) a b) y = 0 := by
  rw [pd_congr (isOpen_D6 hH.hU) (cd_low_on hH a b) hy]
  exact pd3 (fun r θ => lowcf (N r) (A r) (R r) θ a b) y

/-- C1c: the r-derivative of the lowered metric. -/
lemma cd_pdl1 (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) {y : X} (hy : y ∈ D6 U) (a b : Fin 4) :
    pd 1 (low (sG3 N A R) a b) y =
      lowdgr (N (y 1)) (N1 (y 1)) (A (y 1)) (A1 (y 1)) (R (y 1)) (R1 (y 1)) (y 2) a b := by
  rw [pd_congr (isOpen_D6 hH.hU) (cd_low_on hH a b) hy]
  refine (pd1 (fun r θ => lowcf (N r) (A r) (R r) θ a b) y).trans ?_
  have e1 := hH.dN _ hy.1
  have e2 := hH.dA _ hy.1
  have e3 := hH.dR _ hy.1
  fin_cases a <;> fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, lowcf, lowdgr, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

/-- C1d: the theta-derivative of the lowered metric. -/
lemma cd_pdl2 (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) {y : X} (hy : y ∈ D6 U) (a b : Fin 4) :
    pd 2 (low (sG3 N A R) a b) y =
      lowdgt (N (y 1)) (N1 (y 1)) (A (y 1)) (A1 (y 1)) (R (y 1)) (R1 (y 1)) (y 2) a b := by
  rw [pd_congr (isOpen_D6 hH.hU) (cd_low_on hH a b) hy]
  refine (pd2 (fun r θ => lowcf (N r) (A r) (R r) θ a b) y).trans ?_
  fin_cases a <;> fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, lowcf, lowdgt, Matrix.cons_val] <;>
    first | (simp; done) | hd_close

/-- C3: the record's Christoffel symbols of the static field, in closed form (all 64 entries). -/
lemma cd_Gam (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) {y : X} (hy : y ∈ D6 U) (a b c : Fin 4) :
    GamG (sG3 N A R) a b c y =
      Gamcf (N (y 1)) (N1 (y 1)) (A (y 1)) (A1 (y 1)) (R (y 1)) (R1 (y 1)) (y 2) a b c := by
  have h1 : y 1 ≠ 0 := (hH.pos _ hy.1).ne'
  have h2 : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have h3 : N (y 1) ≠ 0 := (hH.Np _ hy.1).ne'
  have h4 : A (y 1) ≠ 0 := (hH.Ap _ hy.1).ne'
  have h5 : R (y 1) ≠ 0 := (hH.Rp _ hy.1).ne'
  have P0 := cd_pdl0 hH hy
  have P1 := cd_pdl1 hH hy
  have P2 := cd_pdl2 hH hy
  have P3 := cd_pdl3 hH hy
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, GamG, Fin.sum_univ_four, P0, P1, P2, P3,
      sG3, scf3, lowdgr, lowdgt, Gamcf, Matrix.cons_val] <;>
    fs_close

lemma cd_Gam_on (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) (a b c : Fin 4) :
    ∀ y ∈ D6 U, GamG (sG3 N A R) a b c y =
      (fun r θ => Gamcf (N r) (N1 r) (A r) (A1 r) (R r) (R1 r) θ a b c) (y 1) (y 2) :=
  fun _ hy => cd_Gam hH hy a b c

lemma cd_pdG0 (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) {y : X} (hy : y ∈ D6 U) (a b c : Fin 4) :
    pd 0 (GamG (sG3 N A R) a b c) y = 0 := by
  rw [pd_congr (isOpen_D6 hH.hU) (cd_Gam_on hH a b c) hy]
  exact pd0 (fun r θ => Gamcf (N r) (N1 r) (A r) (A1 r) (R r) (R1 r) θ a b c) y

lemma cd_pdG3 (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) {y : X} (hy : y ∈ D6 U) (a b c : Fin 4) :
    pd 3 (GamG (sG3 N A R) a b c) y = 0 := by
  rw [pd_congr (isOpen_D6 hH.hU) (cd_Gam_on hH a b c) hy]
  exact pd3 (fun r θ => Gamcf (N r) (N1 r) (A r) (A1 r) (R r) (R1 r) θ a b c) y

/-- C3b: d Gam / dr in slots. -/
lemma cd_pdG1 (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) {y : X} (hy : y ∈ D6 U) (a b c : Fin 4) :
    pd 1 (GamG (sG3 N A R) a b c) y =
      dGrcf (N (y 1)) (N1 (y 1)) (N2 (y 1)) (A (y 1)) (A1 (y 1)) (A2 (y 1)) (R (y 1)) (R1 (y 1))
        (R2 (y 1)) (y 2) a b c := by
  rw [pd_congr (isOpen_D6 hH.hU) (cd_Gam_on hH a b c) hy]
  refine (pd1 (fun r θ => Gamcf (N r) (N1 r) (A r) (A1 r) (R r) (R1 r) θ a b c) y).trans ?_
  have h1 : y 1 ≠ 0 := (hH.pos _ hy.1).ne'
  have h3 : N (y 1) ≠ 0 := (hH.Np _ hy.1).ne'
  have h4 : A (y 1) ≠ 0 := (hH.Ap _ hy.1).ne'
  have h5 : R (y 1) ≠ 0 := (hH.Rp _ hy.1).ne'
  have h2 : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have h2' : Real.sin (y 2) ^ 2 ≠ 0 := pow_ne_zero 2 h2
  have h3' : N (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 h3
  have h3'' : N (y 1) ^ 3 ≠ 0 := pow_ne_zero 3 h3
  have h4' : A (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 h4
  have h4'' : A (y 1) ^ 3 ≠ 0 := pow_ne_zero 3 h4
  have h5' : R (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 h5

  have e1 := hH.dN _ hy.1
  have e2 := hH.dN1 _ hy.1
  have e3 := hH.dA _ hy.1
  have e4 := hH.dA1 _ hy.1
  have e5 := hH.dR _ hy.1
  have e6 := hH.dR1 _ hy.1
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Gamcf, dGrcf, Matrix.cons_val] <;>
    first | (simp; done) | hd_close2

/-- C3c: d Gam / d theta in slots. -/
lemma cd_pdG2 (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) {y : X} (hy : y ∈ D6 U) (a b c : Fin 4) :
    pd 2 (GamG (sG3 N A R) a b c) y =
      dGtcf (N (y 1)) (N1 (y 1)) (A (y 1)) (A1 (y 1)) (R (y 1)) (R1 (y 1)) (y 2) a b c := by
  rw [pd_congr (isOpen_D6 hH.hU) (cd_Gam_on hH a b c) hy]
  refine (pd2 (fun r θ => Gamcf (N r) (N1 r) (A r) (A1 r) (R r) (R1 r) θ a b c) y).trans ?_
  have h2 : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have h2' : Real.sin (y 2) ^ 2 ≠ 0 := pow_ne_zero 2 h2
  have h3 : N (y 1) ≠ 0 := (hH.Np _ hy.1).ne'
  have h4 : A (y 1) ≠ 0 := (hH.Ap _ hy.1).ne'
  have h5 : R (y 1) ≠ 0 := (hH.Rp _ hy.1).ne'
  have h3' : N (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 h3
  have h4' : A (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 h4
  have h4'' : A (y 1) ^ 3 ≠ 0 := pow_ne_zero 3 h4
  have h5' : R (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 h5
  have htrig : Real.sin (y 2) ^ 2 + Real.cos (y 2) ^ 2 = 1 := Real.sin_sq_add_cos_sq (y 2)
  fin_cases a <;> fin_cases b <;> fin_cases c <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, Gamcf, dGtcf, Matrix.cons_val] <;>
    first | (simp; done) | hd_close2

/-- C4: the diagonal Ricci tensor of the static field, in closed form. -/
lemma cd_Ric (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) {y : X} (hy : y ∈ D6 U) (b : Fin 4) :
    RicG (sG3 N A R) b b y =
      Riccf (N (y 1)) (N1 (y 1)) (N2 (y 1)) (A (y 1)) (A1 (y 1)) (A2 (y 1)) (R (y 1)) (R1 (y 1))
        (R2 (y 1)) (y 2) b := by
  have h1 : y 1 ≠ 0 := (hH.pos _ hy.1).ne'
  have h2 : Real.sin (y 2) ≠ 0 := hy.2.ne'
  have h3 : N (y 1) ≠ 0 := (hH.Np _ hy.1).ne'
  have h4 : A (y 1) ≠ 0 := (hH.Ap _ hy.1).ne'
  have h5 : R (y 1) ≠ 0 := (hH.Rp _ hy.1).ne'
  have h2' : Real.sin (y 2) ^ 2 ≠ 0 := pow_ne_zero 2 h2
  have h2'' : Real.sin (y 2) ^ 3 ≠ 0 := pow_ne_zero 3 h2
  have h3' : N (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 h3
  have h3'' : N (y 1) ^ 3 ≠ 0 := pow_ne_zero 3 h3
  have h4' : A (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 h4
  have h4'' : A (y 1) ^ 3 ≠ 0 := pow_ne_zero 3 h4
  have h5' : R (y 1) ^ 2 ≠ 0 := pow_ne_zero 2 h5
  have h5'' : R (y 1) ^ 3 ≠ 0 := pow_ne_zero 3 h5
  have P0 := cd_pdG0 hH hy
  have P1 := cd_pdG1 hH hy
  have P2 := cd_pdG2 hH hy
  have P3 := cd_pdG3 hH hy
  have GC := cd_Gam hH hy
  fin_cases b <;>
    simp only [Fin.zero_eta, Fin.mk_one, Fin.reduceFinMk, RicG, Fin.sum_univ_four, P0, P1, P2, P3, GC,
      Gamcf, dGrcf, dGtcf, Riccf, Matrix.cons_val] <;>
    first | (simp; done) | ((try field_simp); (try simp only [Real.cos_sq']); ring1)

/-- C5: the record's Ricci scalar of the static field, theta-free, closed form. -/
lemma cd_RsG (hH : cd_Hyp U N A R N1 N2 A1 A2 R1 R2) {y : X} (hy : y ∈ D6 U) :
    RsG (sG3 N A R) y =
      ∑ b, scf3 N A R (y 1) (y 2) b b *
        Riccf (N (y 1)) (N1 (y 1)) (N2 (y 1)) (A (y 1)) (A1 (y 1)) (A2 (y 1)) (R (y 1)) (R1 (y 1))
          (R2 (y 1)) (y 2) b := by
  unfold RsG
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [Fin.sum_univ_four]
  have hb := cd_Ric hH hy
  fin_cases b <;> simp [sG3, scf3, Matrix.cons_val, hb]

end cd_general

/-! ## Specialisation to SData3: N1 = N', N2 = N'' -/

lemma cd_hyp (hS : SData3 U N A R) :
    cd_Hyp U N A R (deriv N) (deriv (deriv N)) (deriv A) (deriv (deriv A)) (deriv R)
      (deriv (deriv R)) := by
  have hN := hS.N_smooth.deriv_of_isOpen hS.hU (m := ∞) (by simp)
  have hA := hS.A_smooth.deriv_of_isOpen hS.hU (m := ∞) (by simp)
  have hR := hS.R_smooth.deriv_of_isOpen hS.hU (m := ∞) (by simp)
  have dif : ∀ {f : ℝ → ℝ}, ContDiffOn ℝ ∞ f U → ∀ r ∈ U, HasDerivAt f (deriv f r) r := fun hf r hr =>
    ((hf.contDiffAt (hS.hU.mem_nhds hr)).differentiableAt (by simp)).hasDerivAt
  exact ⟨hS.hU, hS.pos, hS.N_pos, hS.A_pos, hS.R_pos, dif hS.N_smooth, dif hN, dif hS.A_smooth, dif hA,
    dif hS.R_smooth, dif hR⟩

/-- C1 (main): the volume element of the record's static field: sqrt(-g) = N A R^2 sin theta. -/
theorem sq3 (hS : SData3 U N A R) {x : X} (hx : x ∈ D6 U) :
    HIL1.sq (sG3 N A R) x = N (x 1) * A (x 1) * R (x 1) ^ 2 * Real.sin (x 2) := by
  have h1 := hS.pos _ hx.1
  have h2 := hx.2
  have h3 := hS.N_pos _ hx.1
  have h4 := hS.A_pos _ hx.1
  have h5 := hS.R_pos _ hx.1
  have hp : 0 < N (x 1) * A (x 1) * R (x 1) ^ 2 * Real.sin (x 2) := by positivity
  have hd : -det4 (mat (sG3 N A R) x) = ((N (x 1) * A (x 1) * R (x 1) ^ 2 * Real.sin (x 2))⁻¹) ^ 2 := by
    simp [det4, mat, sG3, scf3, Matrix.cons_val]
    field_simp
  unfold HIL1.sq Sg
  rw [hd, Real.sqrt_sq (inv_pos.mpr hp).le, inv_inv]

/-- C5 (main): HIL1's Ricci scalar of the static field with N, A, R independent equals `RsU`. -/
theorem Rs3 (hS : SData3 U N A R) {x : X} (hx : x ∈ D6 U) :
    RsG (sG3 N A R) x = RsU (N (x 1)) (deriv N (x 1)) (deriv (deriv N) (x 1)) (A (x 1))
      (deriv A (x 1)) (deriv (deriv A) (x 1)) (R (x 1)) (deriv R (x 1)) (deriv (deriv R) (x 1)) := by
  have hH := cd_hyp hS
  rw [cd_RsG hH hx]
  have h1 : x 1 ≠ 0 := (hS.pos _ hx.1).ne'
  have h2 : Real.sin (x 2) ≠ 0 := hx.2.ne'
  have h3 : N (x 1) ≠ 0 := (hS.N_pos _ hx.1).ne'
  have h4 : A (x 1) ≠ 0 := (hS.A_pos _ hx.1).ne'
  have h5 : R (x 1) ≠ 0 := (hS.R_pos _ hx.1).ne'
  simp only [Fin.sum_univ_four, scf3, Riccf, RsU, Matrix.cons_val, Fin.zero_eta, Fin.mk_one,
    Fin.reduceFinMk]
  field_simp
  ring

end QW4CD
end

/-! qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word. -/
