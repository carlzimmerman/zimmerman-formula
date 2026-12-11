import HIL1_Calc

/-!
# HIL1_Joint: joint smoothness of the varied geometry

Lane HIL1 (Hilbert's variation, Carroll gr-qc/9712019v1 eqs. (4.65)-(4.66), in Lean). For a one-parameter family of
inverse-metric fields that is jointly C^infinity on an open set W of R x R^4 with det G^ab < 0 there, the lowered
metric, sqrt(-g), the Christoffel symbols, the Ricci tensor and scalar and the Einstein-Hilbert density are jointly
C^infinity on W. Applied to the constant family (a background) and to the line G + eps dG (a variation).
Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word.
-/

noncomputable section
namespace HIL1
open BHS1.A5 BHS1.A6
open scoped ContDiff

section comb
variable {W : Set (ℝ × X)}

lemma JS_add {Φ Ψ : ℝ → X → ℝ} (h1 : JS W Φ) (h2 : JS W Ψ) : JS W (fun ε y => Φ ε y + Ψ ε y) :=
  fun p hp => (h1 p hp).add (h2 p hp)
lemma JS_sub {Φ Ψ : ℝ → X → ℝ} (h1 : JS W Φ) (h2 : JS W Ψ) : JS W (fun ε y => Φ ε y - Ψ ε y) :=
  fun p hp => (h1 p hp).sub (h2 p hp)
lemma JS_mul {Φ Ψ : ℝ → X → ℝ} (h1 : JS W Φ) (h2 : JS W Ψ) : JS W (fun ε y => Φ ε y * Ψ ε y) :=
  fun p hp => (h1 p hp).mul (h2 p hp)
lemma JS_div_const {Φ : ℝ → X → ℝ} (h1 : JS W Φ) (k : ℝ) : JS W (fun ε y => Φ ε y / k) :=
  fun p hp => (h1 p hp).div_const k
lemma JS_sub_const {Φ : ℝ → X → ℝ} (h1 : JS W Φ) (k : ℝ) : JS W (fun ε y => Φ ε y - k) :=
  fun p hp => (h1 p hp).sub contDiffAt_const
lemma JS_sum {ι : Type*} (s : Finset ι) {Φ : ι → ℝ → X → ℝ} (h : ∀ i, JS W (Φ i)) :
    JS W (fun ε y => ∑ i ∈ s, Φ i ε y) :=
  fun p hp => ContDiffAt.sum fun i _ => h i p hp

end comb

/-- a jointly smooth family of inverse-metric fields with det < 0 on the open set W. -/
structure Fam (W : Set (ℝ × X)) (Gε : ℝ → Field) : Prop where
  hW : IsOpen W
  sm : ∀ a b, JS W (fun ε => Gε ε a b)
  det : ∀ p ∈ W, det4 (mat (Gε p.1) p.2) < 0

section fam
variable {W : Set (ℝ × X)} {Gε : ℝ → Field}

lemma fam_mat_cd (hF : Fam W Gε) {p : ℝ × X} (hp : p ∈ W) :
    ContDiffAt ℝ ∞ (fun q : ℝ × X => mat (Gε q.1) q.2) p :=
  contDiffAt_pi' fun a => contDiffAt_pi' fun b => hF.sm a b p hp

lemma fam_low (hF : Fam W Gε) (a b : Fin 4) : JS W (fun ε => low (Gε ε) a b) := fun p hp => by
  have := (contDiffAt_gl (hF.det p hp).ne a b).comp p (fam_mat_cd hF hp)
  exact this

lemma fam_sq (hF : Fam W Gε) : JS W (fun ε => sq (Gε ε)) := fun p hp => by
  have := (contDiffAt_Sg (hF.det p hp)).comp p (fam_mat_cd hF hp)
  exact this

lemma fam_GamG (hF : Fam W Gε) (a b c : Fin 4) : JS W (fun ε => GamG (Gε ε) a b c) := by
  have h : JS W (fun ε y => ∑ d, Gε ε a d y *
      (pd b (low (Gε ε) d c) y + pd c (low (Gε ε) d b) y - pd d (low (Gε ε) b c) y) / 2) :=
    JS_sum _ fun d => JS_div_const (JS_mul (hF.sm a d)
      (JS_sub (JS_add (JS_pd hF.hW ((fam_low hF) d c) b) (JS_pd hF.hW ((fam_low hF) d b) c)) (JS_pd hF.hW ((fam_low hF) b c) d))) 2
  exact h

lemma fam_RicG (hF : Fam W Gε) (b c : Fin 4) : JS W (fun ε => RicG (Gε ε) b c) := by
  have h : JS W (fun ε y => (∑ a, (pd a (GamG (Gε ε) a b c) y - pd c (GamG (Gε ε) a b a) y)) +
      ∑ a, ∑ e, (GamG (Gε ε) a a e y * GamG (Gε ε) e b c y - GamG (Gε ε) a c e y * GamG (Gε ε) e b a y)) :=
    JS_add (JS_sum _ fun a => JS_sub (JS_pd hF.hW ((fam_GamG hF) a b c) a) (JS_pd hF.hW ((fam_GamG hF) a b a) c))
      (JS_sum _ fun a => JS_sum _ fun e => JS_sub (JS_mul ((fam_GamG hF) a a e) ((fam_GamG hF) e b c))
        (JS_mul ((fam_GamG hF) a c e) ((fam_GamG hF) e b a)))
  exact h

lemma fam_RsG (hF : Fam W Gε) : JS W (fun ε => RsG (Gε ε)) := by
  have h : JS W (fun ε y => ∑ b, ∑ c, Gε ε b c y * RicG (Gε ε) b c y) :=
    JS_sum _ fun b => JS_sum _ fun c => JS_mul (hF.sm b c) ((fam_RicG hF) b c)
  exact h

lemma fam_LEH (hF : Fam W Gε) (Lam K : ℝ) : JS W (fun ε => LEH Lam K (Gε ε)) := by
  have h : JS W (fun ε y => sq (Gε ε) y * (RsG (Gε ε) y - 2 * Lam) / (4 * K)) :=
    JS_div_const (JS_mul (fam_sq hF) (JS_sub_const (fam_RsG hF) _)) _
  exact h

lemma fam_EinG (hF : Fam W Gε) (Lam : ℝ) (b c : Fin 4) : JS W (fun ε => EinG (Gε ε) Lam b c) := by
  have hk : JS W (fun _ _ => Lam) := fun p _ => contDiffAt_const
  have h : JS W (fun ε y => RicG (Gε ε) b c y - RsG (Gε ε) y * low (Gε ε) b c y / 2 + Lam * low (Gε ε) b c y) :=
    JS_add (JS_sub ((fam_RicG hF) b c) (JS_div_const (JS_mul (fam_RsG hF) ((fam_low hF) b c)) 2)) (JS_mul hk ((fam_low hF) b c))
  exact h

end fam

/-! ## the constant family of a background -/

lemma bg_fam {U : Set X} {Gf : Field} (hB : Background U Gf) : Fam {q : ℝ × X | q.2 ∈ U} (fun _ => Gf) where
  hW := hB.hU.preimage continuous_snd
  sm a b p hp := ((hB.smooth a b).contDiffAt (hB.hU.mem_nhds hp)).comp p contDiffAt_snd
  det p hp := hB.det p.2 hp

section bg
variable {U : Set X} {Gf : Field}

lemma bg_slice {Φ : ℝ → X → ℝ} (h : JS {q : ℝ × X | q.2 ∈ U} Φ) : ContDiffOn ℝ ∞ (Φ 0) U :=
  JS_slice h (fun _ hy => hy)

lemma low_cd (hB : Background U Gf) (a b : Fin 4) : ContDiffOn ℝ ∞ (low Gf a b) U :=
  bg_slice (fam_low (bg_fam hB) a b)
lemma sq_cd (hB : Background U Gf) : ContDiffOn ℝ ∞ (sq Gf) U := bg_slice (fam_sq (bg_fam hB))
lemma GamG_cd (hB : Background U Gf) (a b c : Fin 4) : ContDiffOn ℝ ∞ (GamG Gf a b c) U :=
  bg_slice (fam_GamG (bg_fam hB) a b c)
lemma RicG_cd (hB : Background U Gf) (b c : Fin 4) : ContDiffOn ℝ ∞ (RicG Gf b c) U :=
  bg_slice (fam_RicG (bg_fam hB) b c)
lemma RsG_cd (hB : Background U Gf) : ContDiffOn ℝ ∞ (RsG Gf) U := bg_slice (fam_RsG (bg_fam hB))
lemma LEH_cd (hB : Background U Gf) (Lam K : ℝ) : ContDiffOn ℝ ∞ (LEH Lam K Gf) U :=
  bg_slice (fam_LEH (bg_fam hB) Lam K)
lemma EinG_cd (hB : Background U Gf) (Lam : ℝ) (b c : Fin 4) : ContDiffOn ℝ ∞ (EinG Gf Lam b c) U :=
  bg_slice (fam_EinG (bg_fam hB) Lam b c)

lemma low_symm' (hB : Background U Gf) {x : X} (hx : x ∈ U) (a b : Fin 4) : low Gf a b x = low Gf b a x :=
  gl_symm _ (fun i j => hB.symm i j x hx) a b

end bg

/-! ## the varied family G + eps dG -/

/-- the open set of (eps, x) with x in U and det (G + eps dG)(x) < 0. -/
def VW (U : Set X) (Gf dG : Field) : Set (ℝ × X) :=
  {q : ℝ × X | q.2 ∈ U} ∩ (fun q : ℝ × X => det4 (mat (vary Gf dG q.1) q.2)) ⁻¹' Set.Iio 0

lemma vary_zero (Gf dG : Field) : vary Gf dG 0 = Gf := by
  funext a b x; simp [vary]

section vary
variable {U : Set X} {Gf dG : Field}

lemma vary_entry_cd (hB : Background U Gf) (hd : ∀ a b, ContDiff ℝ ∞ (dG a b)) (a b : Fin 4) {p : ℝ × X}
    (hp : p.2 ∈ U) : ContDiffAt ℝ ∞ (fun q : ℝ × X => vary Gf dG q.1 a b q.2) p := by
  have h1 : ContDiffAt ℝ ∞ (fun q : ℝ × X => Gf a b q.2) p :=
    ((hB.smooth a b).contDiffAt (hB.hU.mem_nhds hp)).comp p contDiffAt_snd
  have h2 : ContDiffAt ℝ ∞ (fun q : ℝ × X => dG a b q.2) p := ((hd a b).contDiffAt).comp p contDiffAt_snd
  exact h1.add (contDiffAt_fst.mul h2)

lemma vary_fam (hB : Background U Gf) (hd : ∀ a b, ContDiff ℝ ∞ (dG a b)) : Fam (VW U Gf dG) (vary Gf dG) where
  hW := by
    refine ContinuousOn.isOpen_inter_preimage ?_ (hB.hU.preimage continuous_snd) isOpen_Iio
    intro p hp
    have hm : ContDiffAt ℝ ∞ (fun q : ℝ × X => mat (vary Gf dG q.1) q.2) p :=
      contDiffAt_pi' fun a => contDiffAt_pi' fun b => vary_entry_cd hB hd a b hp
    exact (contDiff_det4.contDiffAt.comp p hm).continuousAt.continuousWithinAt
  sm a b p hp := vary_entry_cd hB hd a b hp.1
  det p hp := hp.2

lemma mem_VW_zero (hB : Background U Gf) {x : X} (hx : x ∈ U) : ((0:ℝ), x) ∈ VW U Gf dG := by
  refine ⟨hx, ?_⟩
  show det4 (mat (vary Gf dG 0) x) < 0
  rw [vary_zero]; exact hB.det x hx

end vary

end HIL1
end
