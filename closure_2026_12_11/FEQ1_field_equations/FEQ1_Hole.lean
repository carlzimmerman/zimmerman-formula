import FEQ1_Main

/-!
# FEQ1_Hole: known answer 1, the stealth hole (block H)

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

The PG Schwarzschild-de Sitter configuration of the record (inverse metric `HIL1.giS s M Lam`, clock `Tc`, P = 0,
multiplier 0) on the chart `D6 (US M Lam)`: its background jet is BHS1 A6's `j0` (H0), it is an admissible P = 0
background (H1), HIL1's smooth class gives admissible variations (H2), its matter action difference is BHS1 A7's
integral of `Phi` (H3), its three field-equation densities vanish on the chart (H4), and the total first variation
vanishes, obtained through `FEQ1.total_variation` (H5).
-/

noncomputable section
namespace FEQ1
open BHS1.A5 BHS1.A6 HIL1
open scoped ContDiff

variable {U : Set X} {Gf : Field} {tau lam : X → ℝ} {δ : BHS1.A7.Var} {Kc : Set X}

/-! ## H: known answer 1, the stealth hole -/

section hole
variable {s M Lam : ℝ}

/-- H0 the hole's background jet is A6's `j0`. -/
theorem bj_hole (x : X) : bj (giS s M Lam) Tc lam0 x = j0 (vS s M Lam) x := by
  have hdP : (fun b c => pd b ((0 : Fin 4 → X → ℝ) c) x) = (0 : M4) := by
    funext b c; exact pd_const 0 b x
  simp only [bj, cj, j0]
  rw [hdP]
  rfl

/-- the background density of the hole vanishes when W(0) = F(0) = 0 (Q = 1, P = 0), at every point. -/
lemma Ldens_j0_zero (mu gam K : ℝ) {W F : ℝ → ℝ} (hW0 : W 0 = 0) (hF0 : F 0 = 0) (x : X) :
    Ldens mu gam K W F (j0 (vS s M Lam) x) = 0 := by
  rw [Ldens_P0 mu gam K W F _ rfl rfl, hW0, hF0]
  simp only [Lmu]
  have : Qf (j0 (vS s M Lam) x).G (j0 (vS s M Lam) x).T1 = 1 := Q_j0 _ x
  rw [this]; ring

/-- the quadratic form of the hole's clock is 1 everywhere (Q = 1). -/
lemma quad_hole (x : X) : -∑ a, ∑ b, giS s M Lam a b x * pd a Tc x * pd b Tc x = 1 :=
  q_j0 (vS s M Lam) x

/-- H1 the hole is an admissible P = 0 background on `D6 (US M Lam)`. -/
theorem hole_background : MBg (D6 (US M Lam)) (giS s M Lam) Tc lam0 := by
  refine ⟨sds_background, ?_, ?_, ?_⟩
  · exact (contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffOn
  · exact contDiffOn_const
  · intro x _
    rw [quad_hole]; norm_num

/-- H2 A7s' smooth class with symmetric metric part is `MVar` on the hole's chart. -/
theorem mvar_of_varOKs (hok : HIL1.A7s.VarOKs M Lam δ Kc) (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    MVar (D6 (US M Lam)) δ Kc :=
  { hG := variation_of_varOKs hok hsym
    cT := hok.cT
    cP := hok.cP
    cl := hok.cl
    sT := hok.sT
    sP := hok.sP
    sl := hok.sl }

/-- off the support, A7's jet line through `j0` is constant (the supports of an `MVar`; A7's `jline_off` is stated
for its defective class, so it is redone here from the supports alone). -/
lemma jline_off_mvar (hV : MVar U δ Kc) {x : X} (hx : x ∉ Kc) (ε : ℝ) :
    BHS1.A7.jline (j0 (vS s M Lam) x) (BHS1.A7.kj δ x) ε = j0 (vS s M Lam) x := by
  have hG := fun a b => BHS1.A7.ev_zero (hV.hG.supp a b) hx
  have hT := BHS1.A7.ev_zero hV.sT hx
  have hP := fun c => BHS1.A7.ev_zero (hV.sP c) hx
  have hl := BHS1.A7.ev_zero hV.sl hx
  have e1 : ∀ a b, δ.G a b x = 0 := fun a b => (hG a b).self_of_nhds
  have e2 : ∀ c a b, pd c (δ.G a b) x = 0 := fun c a b => BHS1.A7.pd_ev_zero (hG a b) c
  have e3 : ∀ a, pd a δ.T x = 0 := fun a => BHS1.A7.pd_ev_zero hT a
  have e4 : ∀ a b, pd a (fun y => pd b δ.T y) x = 0 := fun a b =>
    BHS1.A7.pd_ev_zero (BHS1.A7.pd_ev_zero' hT b) a
  have e5 : ∀ c, δ.P c x = 0 := fun c => (hP c).self_of_nhds
  have e6 : ∀ b c, pd b (δ.P c) x = 0 := fun b c => BHS1.A7.pd_ev_zero (hP c) b
  have e7 : δ.lam x = 0 := hl.self_of_nhds
  refine Eq.trans ?_ (BHS1.A7.jline_zero (j0 (vS s M Lam) x) (BHS1.A7.kj δ x))
  simp only [BHS1.A7.jline, BHS1.A7.kj, e1, e2, e3, e4, e5, e6, e7, mul_zero]
  congr 1
  funext a b; simp [lineM]

/-- H3 with W(0) = F(0) = 0 the hole's matter action difference is A7's integral of `Phi`. -/
theorem dSm_hole (mu gam K : ℝ) {W F : ℝ → ℝ} (hW0 : W 0 = 0) (hF0 : F 0 = 0) (hV : MVar (D6 (US M Lam)) δ Kc)
    (ε : ℝ) : dSm mu gam K W F (giS s M Lam) Tc lam0 δ ε = ∫ x, BHS1.A7.Phi mu gam K W F (vS s M Lam) δ (ε, x) := by
  unfold dSm
  congr 1
  funext x
  rw [bj_hole, Ldens_j0_zero mu gam K hW0 hF0, sub_zero]
  unfold BHS1.A7.Phi BHS1.A7.Jp
  simp only
  by_cases hx : x ∈ D6 (US M Lam)
  · rw [vj_line hole_background hV hx ε, bj_hole]
  · have hxK : x ∉ Kc := fun h => hx (hV.hG.hKU h)
    rw [vj_off (giS s M Lam) Tc lam0 hV hxK ε, bj_hole, jline_off_mvar hV hxK ε]

/-- the hole's clock norm is 1 at every point. -/
lemma Qc_hole (y : X) : FEQ1.Qc (giS s M Lam) Tc y = 1 := Q_j0 (vS s M Lam) y

/-- H4 at the hole (s^2 = 1, W(0) = F(0) = 0) the three densities vanish on the chart. -/
theorem hole_densities_zero (hs : s ^ 2 = 1) (mu gam K : ℝ) {W F : ℝ → ℝ} (dF0 : ℝ) (hW0 : W 0 = 0) (hF0 : F 0 = 0)
    {x : X} (hx : x ∈ D6 (US M Lam)) :
    (∀ m n, EG Lam mu gam K W F (giS s M Lam) Tc lam0 m n x = 0) ∧ Etau mu K (giS s M Lam) Tc x = 0 ∧
      ∀ c, EP gam dF0 (giS s M Lam) Tc lam0 c x = 0 := by
  refine ⟨fun m n => ?_, ?_, fun c => ?_⟩
  · have hE : EinG (giS s M Lam) Lam m n x = 0 := by
      rw [EinG_sds hx, sds_einstein hs (D6_sub hx)]
    have hT : TmF mu gam K W F (giS s M Lam) Tc lam0 m n x = 0 := by
      unfold TmF
      rw [bj_hole]
      simp only [Tm, Q_j0, hW0, hF0]
      ring
    unfold EG
    rw [hE, hT]; ring
  · have hcur : ∀ m, clockCur mu K (giS s M Lam) Tc m = fun _ => 0 := by
      intro m; funext y
      unfold clockCur
      rw [Qc_hole]; ring
    unfold Etau
    simp only [hcur, pd_const, Finset.sum_const_zero]
  · have hA : ∀ b, (bj (giS s M Lam) Tc lam0 x).A b = 0 := by
      intro b
      rw [bj_hole]
      exact A_j0 (fun r hr => US_ne hr) (fun r hr => v_hasDeriv (s := s) hr) (D6_sub hx) b
    unfold EP
    simp only [hA, lam0, mul_zero, Finset.sum_const_zero, zero_mul, add_zero]

/-- H5 (T) at the hole reproduces `HIL1.total_action_stationary` (same hypotheses, same conclusion; to be proved
from `total_variation`, `hole_densities_zero`, `dSm_hole`, `mvar_of_varOKs`, not from the HIL1 theorem). -/
theorem hole_total_stationary (hs : s ^ 2 = 1) (mu gam K : ℝ) {W F : ℝ → ℝ} {dF0 : ℝ} (hWc : Continuous W)
    (hFc : Continuous F) (hW : HasDerivAt W 0 0) (hW0 : W 0 = 0) (hF : HasDerivAt F dF0 0) (hF0 : F 0 = 0)
    (hok : HIL1.A7s.VarOKs M Lam δ Kc) (hsym : ∀ a b x, δ.G a b x = δ.G b a x) :
    HasDerivAt (fun ε => dS Lam K (giS s M Lam) δ.G ε + ∫ x, BHS1.A7.Phi mu gam K W F (vS s M Lam) δ (ε, x)) 0 0 := by
  have hV := mvar_of_varOKs hok hsym
  have hT := total_variation Lam mu gam K hWc hFc hW hW0 hF hF0 (hole_background (s := s)) hV
  have hD : (fun x => DVal Lam mu gam K W F dF0 (giS s M Lam) Tc lam0 δ x) = fun _ => 0 := by
    funext x
    by_cases hx : x ∈ D6 (US M Lam)
    · obtain ⟨h1, h2, h3⟩ := hole_densities_zero hs mu gam K dF0 hW0 hF0 hx
      unfold DVal
      simp only [h1, h2, h3, zero_mul, Finset.sum_const_zero, add_zero]
    · have hxK : x ∉ Kc := fun h => hx (hV.hG.hKU h)
      have e1 : ∀ m n, δ.G m n x = 0 := fun m n => (BHS1.A7.ev_zero (hV.hG.supp m n) hxK).self_of_nhds
      have e2 : δ.T x = 0 := (BHS1.A7.ev_zero hV.sT hxK).self_of_nhds
      have e3 : ∀ c, δ.P c x = 0 := fun c => (BHS1.A7.ev_zero (hV.sP c) hxK).self_of_nhds
      unfold DVal
      simp only [e1, e2, e3, mul_zero, Finset.sum_const_zero, add_zero]
  rw [hD, MeasureTheory.integral_zero] at hT
  have hfun : dStot Lam mu gam K W F (giS s M Lam) Tc lam0 δ =
      fun ε => dS Lam K (giS s M Lam) δ.G ε + ∫ x, BHS1.A7.Phi mu gam K W F (vS s M Lam) δ (ε, x) := by
    funext ε
    unfold dStot
    rw [dSm_hole mu gam K hW0 hF0 hV ε]
  rw [hfun] at hT
  exact hT

end hole


end FEQ1
end
