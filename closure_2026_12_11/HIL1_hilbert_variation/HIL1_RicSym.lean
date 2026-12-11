import HIL1_Main

/-!
# HIL1_RicSym: symmetry of the Ricci tensor on a background (C1)

Lane HIL1 (Hilbert's variation, Carroll gr-qc/9712019v1 eqs. (4.65)-(4.66), in Lean). On a background chart domain
R_bc = R_cb. The only analytic input beyond the symmetry of the Christoffel symbols is that d_c Gam^a_ba is
symmetric in (b, c): Gam^a_ba = d_b sqrt(-g)/sqrt(-g) (Jacobi), and mixed second partial derivatives of sqrt(-g)
commute (Schwarz). The rest is `HIL1.ricci_symm_alg`.
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

noncomputable section
namespace HIL1
open BHS1.A5 BHS1.A6
open scoped ContDiff

/-- **C1.** The Ricci tensor of a background is symmetric. -/
theorem RicG_symm {U : Set X} {Gf : Field} (hB : Background U Gf) {x : X} (hx : x ∈ U) (b c : Fin 4) :
    RicG Gf b c x = RicG Gf c b x := by
  have hU := hB.hU
  have hS0 : sq Gf x ≠ 0 := (Sg_pos (hB.det x hx)).ne'
  have hΓ : ∀ y ∈ U, ∀ a b c, GamG Gf a b c y = GamG Gf a c b y := fun y hy =>
    GamG_symm_on hU (fun z hz a b => hB.symm a b z hz) hy
  have hdΓ : ∀ e a b c, pd e (GamG Gf a b c) x = pd e (GamG Gf a c b) x := fun e a b c =>
    pd_congr hU (fun y hy => hΓ y hy a b c) hx e
  have htrace : ∀ b, ∀ y ∈ U, ∑ a, GamG Gf a b a y = pd b (sq Gf) y / sq Gf y := fun b y hy => by
    rw [gam_trace hB hy b]; exact Finset.sum_congr rfl fun a _ => hΓ y hy a b a
  have hGd : ∀ a b c, DifferentiableAt ℝ (GamG Gf a b c) x := fun a b c =>
    diff_of_contDiffOn hU (GamG_cd hB a b c) hx
  have hsd : DifferentiableAt ℝ (sq Gf) x := diff_of_contDiffOn hU (sq_cd hB) hx
  have hq : ∀ b c, ∑ a, pd c (GamG Gf a b a) x =
      (pd c (fun y => pd b (sq Gf) y) x * sq Gf x - pd b (sq Gf) x * pd c (sq Gf) x) / sq Gf x ^ 2 := by
    intro b c
    have h1 : pd c (fun y => ∑ a, GamG Gf a b a y) x = ∑ a, pd c (GamG Gf a b a) x :=
      pd_of_hasDerivAt (HasDerivAt.fun_sum (u := Finset.univ) fun a _ => line_hasDerivAt (hGd a b a) c)
    rw [← h1, pd_congr hU (htrace b) hx c]
    apply pd_of_hasDerivAt
    have hpd : DifferentiableAt ℝ (fun y => pd b (sq Gf) y) x :=
      diff_of_contDiffOn hU (pd_contDiffOn hU (sq_cd hB) b) hx
    have h := (line_hasDerivAt hpd c).div (line_hasDerivAt hsd c)
      (by simp only [Function.update_eq_self]; exact hS0)
    simp only [Function.update_eq_self] at h
    exact h
  have htr : ∀ b c, ∑ a, pd c (GamG Gf a b a) x = ∑ a, pd b (GamG Gf a c a) x := by
    intro b c
    rw [hq b c, hq c b, pd_pd_comm hU (sq_cd hB) hx c b]
    ring
  exact ricci_symm_alg (fun a b c => GamG Gf a b c x) (fun e a b c => pd e (GamG Gf a b c) x) (hΓ x hx) hdΓ
    htr b c

end HIL1
end
