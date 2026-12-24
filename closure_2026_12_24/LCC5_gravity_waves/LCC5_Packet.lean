import LCC5_Solo
/-! Packets of any shape: slopes of p(t) G(n x - c(t)). -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2
open LCC3 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5
open LCC4 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5

variable {n : Space} {c c' : ℝ → ℝ} {G G' : ℝ → ℝ} {p p' : ℝ → ℝ} {T : Set ℝ}
/-- where in the packet the event e lies -/
noncomputable def spotc (n : Space) (c : ℝ → ℝ) (e : Event) : ℝ := phase n e - c (e 0)
/-- p(t) G(n x - c(t)) -/
noncomputable def pk (n : Space) (c p G : ℝ → ℝ) (e : Event) : ℝ := p (e 0) * G (spotc n c e)

lemma hasD_time {ψ : ℝ → ℝ} {ψ' : ℝ} {e : Event} (d : Fin 4) (h : HasDerivAt ψ ψ' (e 0)) : HasD d (fun z => ψ (z 0)) (if d = 0 then ψ' else 0) e := by
  have := hasD_app h (hasD_coord d 0 e)
  refine ⟨this.d, this.v.trans ?_⟩; by_cases l : d = 0
  · subst l; simp
  · simp [l, Ne.symm l]
lemma hasD_spot {e : Event} (d : Fin 4) {v : ℝ} (h : HasDerivAt c v (e 0)) : HasD d (spotc n c) (qs n d - if d = 0 then v else 0) e := by
  have k := ph_D (q := n) d e
  exact HasD.sub ⟨k.1.differentiableAt, by unfold D; rw [k.1.fderiv, k.2]⟩ (hasD_time d h)
lemma pk_t (hc : Sl T c c') (hp : Sl T p p') (hG : ∀ x, HasDerivAt G (G' x) x) {e : Event} (he : e 0 ∈ T) : D 0 (pk n c p G) e = pk n c p' G e - pk n c (fun t => p t * c' t) G' e := by
  have := (hasD_mul (hasD_time 0 (hp _ he)) (hasD_app (hG _) (hasD_spot (n := n) 0 (hc _ he)))).v
  refine Eq.trans this ?_
  simp only [pk, qs0, ite_true]; ring
lemma pk_x (hc : Sl T c c') (hp : Sl T p p') (hG : ∀ x, HasDerivAt G (G' x) x) {e : Event} (he : e 0 ∈ T) (i : Fin 3) : D i.succ (pk n c p G) e = n i * pk n c p G' e := by
  have := (hasD_mul (hasD_time i.succ (hp _ he)) (hasD_app (hG _) (hasD_spot (n := n) i.succ (hc _ he)))).v
  refine Eq.trans this ?_
  simp only [pk, qsi, Fin.succ_ne_zero, ite_false]; ring
lemma pk_diff (hc : Sl T c c') (hp : Sl T p p') (hG : ∀ x, HasDerivAt G (G' x) x) {e : Event} (he : e 0 ∈ T) : DifferentiableAt ℝ (pk n c p G) e :=
  (hasD_mul (hasD_time 0 (hp _ he)) (hasD_app (hG _) (hasD_spot (n := n) 0 (hc _ he)))).d
lemma pk_cd (hc : Cn T c) (hp : Cn T p) (hG : ContDiff ℝ ∞ G) {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (pk n c p G) e :=
  (time_cd (hp _ he)).mul (hG.contDiffAt.comp e ((ph_cd n).contDiffAt.sub (time_cd (hc _ he))))

/-- slopes of a smooth shape -/
lemma shape {F : ℝ → ℝ} (h : ContDiff ℝ ∞ F) : ContDiff ℝ ∞ (deriv F) ∧ ∀ x, HasDerivAt F (deriv F x) x :=
  ⟨(contDiff_infty_iff_deriv.1 h).2, fun x => (h.differentiable (by simp) x).hasDerivAt⟩
lemma ones3 (hn : ‖n‖ = 1) : n 0 * n 0 + n 1 * n 1 + n 2 * n 2 = 1 := by have := qq n; rw [hn, Fin.sum_univ_three] at this; linarith

/-- a sum of two packets, p0 F + p1 F' -/
noncomputable def pair2 (n : Space) (c p0 p1 F : ℝ → ℝ) (e : Event) : ℝ := pk n c p0 F e + pk n c p1 (deriv F) e

lemma pair2_cd {p0 p1 F : ℝ → ℝ} (hc : Cn T c) (h0 : Cn T p0) (h1 : Cn T p1) (hF : ContDiff ℝ ∞ F) {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (pair2 n c p0 p1 F) e :=
  (pk_cd hc h0 hF he).add (pk_cd hc h1 (shape hF).1 he)
lemma D_plus {A B : Event → ℝ} {e : Event} (hA : DifferentiableAt ℝ A e) (hB : DifferentiableAt ℝ B e) (d : Fin 4) : D d (fun z => A z + B z) e = D d A e + D d B e := by
  unfold D; rw [fderiv_fun_add hA hB]; rfl

section
variable {p0 p1 F : ℝ → ℝ} (hO : IsOpen T) (hc : Cn T c) (h0 : Cn T p0) (h1 : Cn T p1) (hF : ContDiff ℝ ∞ F)
include hc h0 h1 hF
lemma pair2_x {e : Event} (he : e 0 ∈ T) (i : Fin 3) : D i.succ (pair2 n c p0 p1 F) e = n i * pair2 n c p0 p1 (deriv F) e := by
  obtain ⟨f1, d0⟩ := shape hF
  obtain ⟨f2, d1⟩ := shape f1
  unfold pair2
  rw [D_plus (pk_diff hc.sl h0.sl d0 he) (pk_diff hc.sl h1.sl d1 he), pk_x hc.sl h0.sl d0 he, pk_x hc.sl h1.sl d1 he]; ring
include hO
lemma pair2_lap (hn : ‖n‖ = 1) {e : Event} (he : e 0 ∈ T) : lap (pair2 n c p0 p1 F) e = pair2 n c p0 p1 (deriv (deriv F)) e := by
  obtain ⟨f1, d0⟩ := shape hF
  have two : ∀ i : Fin 3, D i.succ (D i.succ (pair2 n c p0 p1 F)) e = n i * n i * pair2 n c p0 p1 (deriv (deriv F)) e := fun i => by
    have near : D i.succ (pair2 n c p0 p1 F) =ᶠ[𝓝 e] fun z => n i * pair2 n c p0 p1 (deriv F) z := by filter_upwards [(slab hO).mem_nhds he] with z hz using pair2_x hc h0 h1 hF hz i
    have := (HasD.cmul (n i) (HasD.of (c := i.succ) (pair2_cd (n := n) hc h0 h1 f1 he))).v
    rw [D_near near, this, pair2_x hc h0 h1 f1 he]; ring
  have o := ones3 hn
  unfold lap; simp only [two, Fin.sum_univ_three]; linear_combination pair2 n c p0 p1 (deriv (deriv F)) e * o
/-- the slope in time: p0' F + (p1' - p0 c') F' - p1 c' F'' -/
lemma pair2_t {e : Event} (he : e 0 ∈ T) : D 0 (pair2 n c p0 p1 F) e = pk n c (deriv p0) F e + pk n c (fun t => deriv p1 t - p0 t * deriv c t) (deriv F) e - pk n c (fun t => p1 t * deriv c t) (deriv (deriv F)) e := by
  obtain ⟨f1, d0⟩ := shape hF
  obtain ⟨f2, d1⟩ := shape f1
  unfold pair2
  rw [D_plus (pk_diff hc.sl h0.sl d0 he) (pk_diff hc.sl h1.sl d1 he), pk_t hc.sl h0.sl d0 he, pk_t hc.sl h1.sl d1 he]
  simp only [pk]; ring
end
end LCC5
