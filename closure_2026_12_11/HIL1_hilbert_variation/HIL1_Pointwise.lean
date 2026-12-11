import HIL1_Joint
import HIL1_Alg

/-!
# HIL1_Pointwise: the first variation of the Einstein-Hilbert density at a point (H1)

Lane HIL1 (Hilbert's variation, Carroll gr-qc/9712019v1 eqs. (4.65)-(4.66), in Lean). At a point x of a background
chart domain, d/d eps of sqrt(-g)(R - 2 Lam)/(4K) along G + eps dG is the Einstein term
sqrt(-g)(G_mn + Lam g_mn) dG^mn/(4K) plus the coordinate divergence of the flux
sqrt(-g)(G^bc dGam^a_bc - G^ab dGam^c_cb)/(4K). Ingredients: d sqrt(-g) (`BHS1.A6.Sg_line`), the variation of the
Ricci tensor through the variation of the Christoffel symbols (the eps- and x-derivatives commute by Schwarz),
Jacobi's formula along a coordinate line, the derivative of the inverse, and the algebra lemmas of `HIL1_Alg`
(`compat`, `dG_of_inv`, `jacobi_trace`, `palatini_alg`, `density_alg`).
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

noncomputable section
namespace HIL1
open BHS1.A5 BHS1.A6
open scoped ContDiff

/-- the first variation of the Ricci tensor, written through the first variation of the Christoffel symbols. -/
def dRic (Gf dG : Field) (b c : Fin 4) (x : X) : ℝ :=
  (∑ a, (pd a (dGam Gf dG a b c) x - pd c (dGam Gf dG a b a) x)) +
    ∑ a, ∑ e, (dGam Gf dG a a e x * GamG Gf e b c x + GamG Gf a a e x * dGam Gf dG e b c x -
      dGam Gf dG a c e x * GamG Gf e b a x - GamG Gf a c e x * dGam Gf dG e b a x)

lemma GamG_symm_on {U : Set X} (hU : IsOpen U) {G : Field} (hG : ∀ y ∈ U, ∀ a b, G a b y = G b a y) {x : X}
    (hx : x ∈ U) (a b c : Fin 4) : GamG G a b c x = GamG G a c b x := by
  have hl : ∀ d, pd d (low G b c) x = pd d (low G c b) x := fun d =>
    pd_congr hU (fun y hy => gl_symm _ (fun i j => hG y hy i j) b c) hx d
  unfold GamG
  refine Finset.sum_congr rfl fun d _ => ?_
  rw [hl d]; ring

section main
variable {U Kc : Set X} {Gf dG : Field}

lemma vary_symm (hB : Background U Gf) (hV : Variation U dG Kc) (ε : ℝ) :
    ∀ y ∈ U, ∀ a b, vary Gf dG ε a b y = vary Gf dG ε b a y := by
  intro y hy a b
  show Gf a b y + ε * dG a b y = Gf b a y + ε * dG b a y
  rw [hB.symm a b y hy, hV.symm a b y]

lemma dGam_symm (hB : Background U Gf) (hV : Variation U dG Kc) {y : X} (hy : y ∈ U) (a b c : Fin 4) :
    dGam Gf dG a b c y = dGam Gf dG a c b y := by
  show deriv (fun ε => GamG (vary Gf dG ε) a b c y) 0 = deriv (fun ε => GamG (vary Gf dG ε) a c b y) 0
  congr 1; funext ε
  exact GamG_symm_on hB.hU (vary_symm hB hV ε) hy a b c

lemma dGam_cd (hB : Background U Gf) (hV : Variation U dG Kc) (a b c : Fin 4) :
    ContDiffOn ℝ ∞ (dGam Gf dG a b c) U := by
  have hF := vary_fam hB hV.smooth
  have h := JS_slice (JS_deriv hF.hW (fam_GamG hF a b c)) (ε0 := 0) (O := U) (fun y hy => mem_VW_zero hB hy)
  exact h

/-- Jacobi's formula along a coordinate line: d_e sqrt(-g) = -(1/2) sqrt(-g) g_nm d_e G^mn. -/
lemma pd_sq (hB : Background U Gf) {x : X} (hx : x ∈ U) (e : Fin 4) :
    pd e (sq Gf) x = -(1 / 2) * sq Gf x * ∑ m, ∑ n, low Gf n m x * pd e (Gf m n) x := by
  have hGd : ∀ a b, DifferentiableAt ℝ (Gf a b) x := fun a b => diff_of_contDiffOn hB.hU (hB.smooth a b) hx
  have hγ : HasDerivAt (fun t => mat Gf (Function.update x e t)) (fun m n => pd e (Gf m n) x) (x e) := by
    rw [hasDerivAt_pi]; intro m; rw [hasDerivAt_pi]; intro n
    exact line_hasDerivAt (hGd m n) e
  have hγ0 : mat Gf (Function.update x e (x e)) = mat Gf x := by rw [Function.update_eq_self]
  exact pd_of_hasDerivAt (line_chain ((contDiffAt_Sg (hB.det x hx)).differentiableAt (by simp)) hγ hγ0
    (Sg_line (mat Gf x) (fun m n => pd e (Gf m n) x) (hB.det x hx)))

/-- the derivative of G^ab g_bc = delta^a_c along a coordinate line. -/
lemma inv_deriv (hB : Background U Gf) {x : X} (hx : x ∈ U) (e a c : Fin 4) :
    ∑ b, (pd e (Gf a b) x * low Gf b c x + Gf a b x * pd e (low Gf b c) x) = 0 := by
  have hGd : ∀ a b, DifferentiableAt ℝ (Gf a b) x := fun a b => diff_of_contDiffOn hB.hU (hB.smooth a b) hx
  have hld : ∀ a b, DifferentiableAt ℝ (low Gf a b) x := fun a b => diff_of_contDiffOn hB.hU (low_cd hB a b) hx
  have h1 : HasDerivAt (fun t => ∑ b, Gf a b (Function.update x e t) * low Gf b c (Function.update x e t))
      (∑ b, (pd e (Gf a b) x * low Gf b c x + Gf a b x * pd e (low Gf b c) x)) (x e) := by
    have h := HasDerivAt.fun_sum (u := Finset.univ) fun b _ =>
      (line_hasDerivAt (hGd a b) e).mul (line_hasDerivAt (hld b c) e)
    simp only [Pi.mul_apply, Function.update_eq_self] at h
    exact h
  have h2 : pd e (fun y => ∑ b, Gf a b y * low Gf b c y) x = pd e (fun _ => if a = c then (1:ℝ) else 0) x :=
    pd_congr hB.hU (fun y hy => gl_inverse (mat Gf y) (hB.det y hy).ne a c) hx e
  rw [pd_const, pd_of_hasDerivAt h1] at h2
  exact h2

lemma ric_hasDeriv (hB : Background U Gf) (hV : Variation U dG Kc) {x : X} (hx : x ∈ U) (b c : Fin 4) :
    HasDerivAt (fun ε => RicG (vary Gf dG ε) b c x) (dRic Gf dG b c x) 0 := by
  have hF := vary_fam hB hV.smooth
  have h0 := mem_VW_zero (dG := dG) hB hx
  have hΓ : ∀ a b c, HasDerivAt (fun ε => GamG (vary Gf dG ε) a b c x) (dGam Gf dG a b c x) 0 :=
    fun a b c => JS_hasDerivAt (fam_GamG hF a b c) h0
  have hP : ∀ e a b c, HasDerivAt (fun ε => pd e (GamG (vary Gf dG ε) a b c) x) (pd e (dGam Gf dG a b c) x) 0 :=
    fun e a b c => JS_schwarz hF.hW (fam_GamG hF a b c) h0 e
  have h := (HasDerivAt.fun_sum (u := Finset.univ) fun a _ => (hP a a b c).sub (hP c a b a)).add
    (HasDerivAt.fun_sum (u := Finset.univ) fun a _ => HasDerivAt.fun_sum (u := Finset.univ) fun e _ =>
      ((hΓ a a e).mul (hΓ e b c)).sub ((hΓ a c e).mul (hΓ e b a)))
  rw [vary_zero] at h
  unfold RicG
  refine h.congr_deriv ?_
  unfold dRic
  congr 1
  refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun e _ => ?_
  ring

/-- d_e G^ad = -G^ab d_e g_bc G^cd at a point of the chart domain. -/
lemma dG_formula (hB : Background U Gf) {x : X} (hx : x ∈ U) (e a d : Fin 4) :
    pd e (Gf a d) x = -∑ b, ∑ c, mat Gf x a b * pd e (low Gf b c) x * mat Gf x c d :=
  dG_of_inv (mat Gf x) (fun a b => low Gf a b x) (fun e a b => pd e (low Gf a b) x)
    (fun e a b => pd e (Gf a b) x) (fun b d => gl_left (mat Gf x) (hB.det x hx).ne b d)
    (fun e a c => inv_deriv hB hx e a c) e a d

/-- the contracted Christoffel symbol: d_a sqrt(-g)/sqrt(-g) = Gam^b_ba. -/
lemma gam_trace (hB : Background U Gf) {x : X} (hx : x ∈ U) (a : Fin 4) :
    pd a (sq Gf) x / sq Gf x = ∑ b, GamG Gf b b a x := by
  have hU := hB.hU
  have hdet := hB.det x hx
  have hS0 : sq Gf x ≠ 0 := (Sg_pos hdet).ne'
  have hG : ∀ a b, mat Gf x a b = mat Gf x b a := fun a b => hB.symm a b x hx
  have hg : ∀ a b, low Gf a b x = low Gf b a x := fun a b => low_symm' hB hx a b
  have hdg : ∀ c a b, pd c (low Gf a b) x = pd c (low Gf b a) x := fun c a b =>
    pd_congr hU (fun y hy => low_symm' hB hy a b) hx c
  have hinvR : ∀ a c, ∑ b, mat Gf x a b * low Gf b c x = if a = c then 1 else 0 := fun a c =>
    gl_inverse (mat Gf x) hdet.ne a c
  have hj := jacobi_trace (mat Gf x) (fun a b => low Gf a b x) (fun e a b => pd e (low Gf a b) x)
    (fun e a b => pd e (Gf a b) x) hG hg hinvR hdg (dG_formula hB hx) a
  rw [pd_sq hB hx a]
  rw [show ∀ s q : ℝ, s ≠ 0 → (-(1 / 2) * s * q) / s = -(1 / 2) * q from fun s q hs => by field_simp]
  · exact hj
  · exact hS0

lemma alg_helper (p v P Q S k : ℝ) (hS : S ≠ 0) : (p * v + S * (P - Q)) / k = S * (p / S * v + P - Q) / k := by
  congr 1; field_simp; ring

/-- the divergence of the flux equals sqrt(-g) G^bc dR_bc/(4K) (Palatini's identity on the chart). -/
lemma flux_total (hB : Background U Gf) (hV : Variation U dG Kc) {x : X} (hx : x ∈ U) (K : ℝ) :
    ∑ a, pd a (flux K Gf dG a) x = sq Gf x * (∑ b, ∑ c, Gf b c x * dRic Gf dG b c x) / (4 * K) := by
  have hU := hB.hU
  have hdet := hB.det x hx
  have hS0 : sq Gf x ≠ 0 := (Sg_pos hdet).ne'
  have hGd : ∀ a b, DifferentiableAt ℝ (Gf a b) x := fun a b => diff_of_contDiffOn hU (hB.smooth a b) hx
  have hAd : ∀ a b c, DifferentiableAt ℝ (dGam Gf dG a b c) x := fun a b c =>
    diff_of_contDiffOn hU (dGam_cd hB hV a b c) hx
  have hsd : DifferentiableAt ℝ (sq Gf) x := diff_of_contDiffOn hU (sq_cd hB) hx
  have hpf : ∀ a, pd a (flux K Gf dG a) x =
      (pd a (sq Gf) x * ((∑ b, ∑ c, Gf b c x * dGam Gf dG a b c x) - ∑ b, ∑ c, Gf a b x * dGam Gf dG c c b x) +
        sq Gf x * ((∑ b, ∑ c, (pd a (Gf b c) x * dGam Gf dG a b c x + Gf b c x * pd a (dGam Gf dG a b c) x)) -
          ∑ b, ∑ c, (pd a (Gf a b) x * dGam Gf dG c c b x + Gf a b x * pd a (dGam Gf dG c c b) x))) / (4 * K) := by
    intro a
    apply pd_of_hasDerivAt
    have h := ((line_hasDerivAt hsd a).mul
      ((HasDerivAt.fun_sum (u := Finset.univ) fun b _ => HasDerivAt.fun_sum (u := Finset.univ) fun c _ =>
        (line_hasDerivAt (hGd b c) a).mul (line_hasDerivAt (hAd a b c) a)).sub
       (HasDerivAt.fun_sum (u := Finset.univ) fun b _ => HasDerivAt.fun_sum (u := Finset.univ) fun c _ =>
        (line_hasDerivAt (hGd a b) a).mul (line_hasDerivAt (hAd c c b) a)))).div_const (4 * K)
    simp only [Pi.mul_apply, Pi.sub_apply, Function.update_eq_self] at h
    exact h
  -- pointwise algebra inputs
  have hG : ∀ a b, mat Gf x a b = mat Gf x b a := fun a b => hB.symm a b x hx
  have hdg : ∀ c a b, pd c (low Gf a b) x = pd c (low Gf b a) x := fun c a b =>
    pd_congr hU (fun y hy => low_symm' hB hy a b) hx c
  have hcompat : ∀ e b c, pd e (Gf b c) x = -∑ d, (GamG Gf b e d x * mat Gf x d c + GamG Gf c e d x * mat Gf x b d) :=
    fun e b c => compat (mat Gf x) (fun e a b => pd e (low Gf a b) x) (fun e a b => pd e (Gf a b) x) hG hdg
      (dG_formula hB hx) e b c
  have hγ : ∀ a, pd a (sq Gf) x / sq Gf x = ∑ b, GamG Gf b b a x := gam_trace hB hx
  have hΓ : ∀ a b c, GamG Gf a b c x = GamG Gf a c b x :=
    GamG_symm_on hU (fun y hy a b => hB.symm a b y hy) hx
  have hA : ∀ a b c, dGam Gf dG a b c x = dGam Gf dG a c b x := fun a b c => dGam_symm hB hV hx a b c
  have hdA : ∀ e a b c, pd e (dGam Gf dG a b c) x = pd e (dGam Gf dG a c b) x := fun e a b c =>
    pd_congr hU (fun y hy => dGam_symm hB hV hy a b c) hx e
  have hpal := palatini_alg (mat Gf x) (fun e a b => pd e (Gf a b) x) (fun a b c => GamG Gf a b c x)
    (fun a b c => dGam Gf dG a b c x) (fun e a b c => pd e (dGam Gf dG a b c) x)
    (fun a => pd a (sq Gf) x / sq Gf x) hG hΓ hA hdA hcompat hγ
  rw [show (∑ b, ∑ c, Gf b c x * dRic Gf dG b c x) = _ from hpal]
  simp only [mat]
  rw [Finset.mul_sum, Finset.sum_div]
  refine Finset.sum_congr rfl fun a _ => ?_
  rw [hpf a]
  exact alg_helper _ _ _ _ _ _ hS0

/-- **H1.** The first variation of the Einstein-Hilbert density at a point of the chart domain. -/
theorem first_variation_density (hB : Background U Gf) (hV : Variation U dG Kc)
    (Lam K : ℝ) {x : X} (hx : x ∈ U) :
    HasDerivAt (fun ε => LEH Lam K (vary Gf dG ε) x)
      ((∑ m, ∑ n, sq Gf x * EinG Gf Lam m n x / (4 * K) * dG m n x) + ∑ a, pd a (flux K Gf dG a) x) 0 := by
  have hdet := hB.det x hx
  have hS : HasDerivAt (fun ε => sq (vary Gf dG ε) x)
      (-(1 / 2) * sq Gf x * ∑ m, ∑ n, low Gf n m x * dG m n x) 0 :=
    Sg_line (mat Gf x) (mat dG x) hdet
  have hRic := ric_hasDeriv hB hV hx
  have hR : HasDerivAt (fun ε => RsG (vary Gf dG ε) x)
      ((∑ b, ∑ c, dG b c x * RicG Gf b c x) + ∑ b, ∑ c, Gf b c x * dRic Gf dG b c x) 0 := by
    have hlin : ∀ b c, HasDerivAt (fun ε => vary Gf dG ε b c x) (dG b c x) 0 := fun b c =>
      (((hasDerivAt_id' (0:ℝ)).mul_const (dG b c x)).const_add (Gf b c x)).congr_deriv (one_mul _)
    have h := HasDerivAt.fun_sum (u := Finset.univ) fun b _ => HasDerivAt.fun_sum (u := Finset.univ) fun c _ =>
      (hlin b c).mul (hRic b c)
    rw [vary_zero] at h
    unfold RsG
    refine h.congr_deriv ?_
    simp only [Finset.sum_add_distrib]
  have hL : HasDerivAt (fun ε => LEH Lam K (vary Gf dG ε) x)
      (((-(1 / 2) * sq Gf x * ∑ m, ∑ n, low Gf n m x * dG m n x) * (RsG Gf x - 2 * Lam) +
        sq Gf x * ((∑ b, ∑ c, dG b c x * RicG Gf b c x) + ∑ b, ∑ c, Gf b c x * dRic Gf dG b c x)) / (4 * K)) 0 := by
    have h := (hS.mul (hR.sub_const (2 * Lam))).div_const (4 * K)
    rw [vary_zero] at h
    exact h
  have hden := density_alg (sq Gf x) (RsG Gf x) Lam K (mat Gf x) (fun a b => low Gf a b x) (mat dG x)
    (fun b c => RicG Gf b c x) (fun b c => dRic Gf dG b c x) (fun a b => low_symm' hB hx a b) rfl
  refine (hL.congr_deriv hden).congr_deriv ?_
  rw [flux_total hB hV hx K]
  rfl

end main

end HIL1
end
