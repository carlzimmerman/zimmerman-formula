import FPC1_A4

/-!
FPC1 addendum A4, MUTATE twin A4-M3 (must FAIL to compile). Carl's decision (2026-12-10). Information only; adopts
nothing; changes no gate word. Imports the main file's olean (built into the scratch directory, see
`fpc1_a4_mutate.out`) for the calculus (`dt`, `dx`, `Sm`, `hT`, `hX`, `pd1`, `Pf`, `ELgen1`, `Fld`, `SmF`).
Planted error: psi without its quadratic term, psi = Phi - xi_t (Lagrangian, charge and flux all rebuilt on it),
with the same claim d_t N + d_x (xi_x N) + EL_xi = 0 and the same proof script.
-/

open scoped ContDiff

namespace FPC1A4

noncomputable section

def psiJM (P : Pt1) : ℝ := P .Phi - P .xit
def psixJM (P : Pt1) : ℝ := P .Phix - P .xixt

def LagM (K mu : ℝ) (P : Pt1) : ℝ :=
  1 / (2 * K) * (-(P .Phix) ^ 2 + (psixJM P - P .chix) ^ 2 + P .sw + mu ^ 2 * psiJM P ^ 2)
    - P .rho * P .Phi + P .cham

def dLagM (K mu : ℝ) (P v : Pt1) : ℝ :=
  1 / (2 * K) * (-(2 * P .Phix * v .Phix) + 2 * (psixJM P - P .chix) * (v .Phix - v .xixt - v .chix)
      + v .sw + mu ^ 2 * (2 * psiJM P * (v .Phi - v .xit)))
    - (v .rho * P .Phi + P .rho * v .Phi) + v .cham

theorem hasDerivAt_LagM (K mu : ℝ) (γ : ℝ → Pt1) (v : Pt1) (s0 : ℝ)
    (hγ : ∀ k, HasDerivAt (fun s => γ s k) (v k) s0) :
    HasDerivAt (fun s => LagM K mu (γ s)) (dLagM K mu (γ s0) v) s0 := by
  have hpsi : HasDerivAt (fun s => psiJM (γ s)) (v .Phi - v .xit) s0 := (hγ .Phi).sub (hγ .xit)
  have hpsix : HasDerivAt (fun s => psixJM (γ s)) (v .Phix - v .xixt) s0 := (hγ .Phix).sub (hγ .xixt)
  have hU := hpsix.sub (hγ .chix)
  have hA := ((((hγ .Phix).pow 2).neg.add (hU.pow 2)).add (hγ .sw)).add ((hpsi.pow 2).const_mul (mu ^ 2))
  have hL := ((hA.const_mul (1 / (2 * K))).sub ((hγ .rho).mul (hγ .Phi))).add (hγ .cham)
  refine hL.congr_deriv ?_
  simp only [dLagM, Pi.sub_apply]; push_cast; ring

theorem pdM_eq (K mu : ℝ) (k : S1) (P : Pt1) : pd1 (LagM K mu) k P = dLagM K mu P (Pi.single k (1 : ℝ)) := by
  have h := hasDerivAt_LagM K mu (fun s => Function.update P k s) (Pi.single k (1 : ℝ)) (P k)
    (hasDerivAt_update P k)
  simp only [Function.update_eq_self] at h
  exact h.deriv

def psiFM (f : Fld) : ℝ → ℝ → ℝ := fun t x => f.Phi t x - dt f.xi t x
def NM (K mu : ℝ) (f : Fld) : ℝ → ℝ → ℝ := fun t x =>
  dx (dx (fun t x => psiFM f t x - f.chi t x)) t x / K - mu ^ 2 * psiFM f t x / K
def UM (f : Fld) : ℝ → ℝ → ℝ := fun t x => dx (psiFM f) t x - dx f.chi t x

theorem Sm_psiM {f : Fld} (h : SmF f) : Sm (psiFM f) := h.Phi.sub (Sm_dt h.xi)
theorem Sm_UM {f : Fld} (h : SmF f) : Sm (UM f) := (Sm_dx (Sm_psiM h)).sub (Sm_dx h.chi)

theorem dx_psiM {f : Fld} (h : SmF f) (t x : ℝ) : dx (psiFM f) t x = dx f.Phi t x - dx (dt f.xi) t x :=
  ((hX h.Phi t x).sub (hX (Sm_dt h.xi) t x)).deriv

theorem NM_form {f : Fld} (h : SmF f) (K mu : ℝ) :
    NM K mu f = fun t x => dx (UM f) t x / K - mu ^ 2 * psiFM f t x / K := by
  have e : dx (fun t x => psiFM f t x - f.chi t x) = UM f := by
    funext t x; exact ((hX (Sm_psiM h) t x).sub (hX h.chi t x)).deriv
  funext t x; simp only [NM, e]

theorem PfM_xi (K mu : ℝ) (f : Fld) : Pf (LagM K mu) .xi f = fun _ _ => 0 := by
  funext t x; simp only [Pf, pdM_eq]; simp [dLagM]
theorem PfM_xit (K mu : ℝ) (f : Fld) : Pf (LagM K mu) .xit f = fun t x => -(mu ^ 2 / K) * psiFM f t x := by
  funext t x; simp only [Pf, pdM_eq]; simp [dLagM, psiJM, psiFM, jet1]; ring
theorem PfM_xix (K mu : ℝ) (f : Fld) : Pf (LagM K mu) .xix f = fun _ _ => 0 := by
  funext t x; simp only [Pf, pdM_eq]; simp [dLagM]
theorem PfM_xixt {f : Fld} (h : SmF f) (K mu : ℝ) : Pf (LagM K mu) .xixt f = fun t x => -UM f t x / K := by
  funext t x; simp only [Pf, pdM_eq]; simp [dLagM, psixJM, UM, dx_psiM h, jet1]; ring
theorem PfM_xixx (K mu : ℝ) (f : Fld) : Pf (LagM K mu) .xixx f = fun _ _ => 0 := by
  funext t x; simp only [Pf, pdM_eq]; simp [dLagM]

/-- planted: psi = Phi - xi_t; the same claim and the same proof script as `xi_conservation_1p1` -/
theorem xi_conservation_1p1_M3 {f : Fld} (h : SmF f) (K mu : ℝ) (t x : ℝ) :
    dt (NM K mu f) t x + dx (fun t x => dx f.xi t x * NM K mu f t x) t x + ELgen1 (LagM K mu) f t x = 0 := by
  have sxx := Sm_dx h.xi
  have sp := Sm_psiM h
  have sU := Sm_UM h
  have sdU := Sm_dx sU
  have eN : dt (fun t x => dx (UM f) t x / K - mu ^ 2 * psiFM f t x / K) t x
      = dt (dx (UM f)) t x / K - mu ^ 2 * dt (psiFM f) t x / K :=
    (((hT sdU t x).div_const K).sub (((hT sp t x).const_mul (mu ^ 2)).div_const K)).deriv
  have eJ : dx (fun t x => dx f.xi t x * (dx (UM f) t x / K - mu ^ 2 * psiFM f t x / K)) t x
      = dx (dx f.xi) t x * (dx (UM f) t x / K - mu ^ 2 * psiFM f t x / K)
        + dx f.xi t x * (dx (dx (UM f)) t x / K - mu ^ 2 * dx (psiFM f) t x / K) :=
    ((hX sxx t x).mul (((hX sdU t x).div_const K).sub
      (((hX sp t x).const_mul (mu ^ 2)).div_const K))).deriv
  have ea : dt (fun t x => -(mu ^ 2 / K) * psiFM f t x) t x = -(mu ^ 2 / K) * dt (psiFM f) t x :=
    ((hT sp t x).const_mul (-(mu ^ 2 / K))).deriv
  have e0 : dx (fun _ _ : ℝ => (0 : ℝ)) = fun _ _ => (0 : ℝ) := by
    funext t x; exact (hasDerivAt_const x (0 : ℝ)).deriv
  have ec1 : dx (fun t x => -UM f t x / K) = fun t x => -dx (UM f) t x / K := by
    funext t x; exact ((hX sU t x).neg.div_const K).deriv
  have ec2 : dt (fun t x => -dx (UM f) t x / K) t x = -dt (dx (UM f)) t x / K :=
    ((hT sdU t x).neg.div_const K).deriv
  have hJ : (fun t x => dx f.xi t x * NM K mu f t x)
      = fun t x => dx f.xi t x * (dx (UM f) t x / K - mu ^ 2 * psiFM f t x / K) := by
    funext t x; simp only [NM_form h]
  simp only [ELgen1, NM_form h, hJ, PfM_xi, PfM_xit, PfM_xix, PfM_xixt h, PfM_xixx, ec1, e0]
  rw [eN, eJ, ea, ec2]
  ring

end

end FPC1A4
