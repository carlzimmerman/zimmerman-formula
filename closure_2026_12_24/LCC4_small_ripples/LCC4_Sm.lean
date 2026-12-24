import LCC4_Ten
/-! The pieces of the ten parts are smooth, and the two equations of the universe under the ripple. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} (h : Set1 w M m st T a nu mu G)
/-- everything that is smooth at an event of the slab -/
structure Sm (a nu mu : ℝ → ℝ) (G : Ripple k) (e : Event) : Prop where
  ca : ContDiffAt ℝ ∞ (fun z : Event => a (z 0)) e
  cp : ContDiffAt ℝ ∞ (fun z : Event => deriv a (z 0)) e
  ci : ContDiffAt ℝ ∞ (fun z : Event => (a (z 0))⁻¹) e
  cq : ContDiffAt ℝ ∞ (fun z : Event => deriv a (z 0) / a (z 0) ^ 2) e
  cn : ContDiffAt ℝ ∞ (fun z : Event => nu (z 0)) e
  cm : ContDiffAt ℝ ∞ (fun z : Event => mu (z 0)) e
  cA : ContDiffAt ℝ ∞ G.A e
  cB : ContDiffAt ℝ ∞ G.B e
  cC : ContDiffAt ℝ ∞ G.C e
  cy : ContDiffAt ℝ ∞ G.y e
  ck : ContDiffAt ℝ ∞ G.kap e
  cL : ContDiffAt ℝ ∞ (lap G.B) e
  cv : ∀ j i, ContDiffAt ℝ ∞ (fun z => G.v j z i) e

lemma lap_cd {F : Event → ℝ} {e : Event} (h : ContDiffAt ℝ ∞ F e) : ContDiffAt ℝ ∞ (lap F) e := by
  unfold lap; exact ContDiffAt.sum fun i _ => cd_D (cd_D h _) _

include h
lemma sm {e : Event} (he : e 0 ∈ T) : Sm a nu mu G e := by
  have A := time_cd (h.ca _ he)
  have P : ContDiffAt ℝ ∞ (fun z : Event => deriv a (z 0)) e := time_cd (by
    have : ContDiffAt ℝ ∞ (fun t => fderiv ℝ a t 1) (e 0) := ((h.ca _ he).fderiv_right (m := ∞) (by simp)).clm_apply contDiffAt_const
    exact this)
  have p := h.pa _ he
  exact ⟨A, P, A.inv p.ne', P.div (A.pow 2) (pow_pos p 2).ne', time_cd (h.cn _ he), time_cd (h.cm _ he), h.sG.A e he, h.sG.B e he, h.sG.C e he, h.sG.y e he, h.sG.kap e he, lap_cd (h.sG.B e he), fun j i => at_coord (h.sG.v j e he) i⟩

/-- smooth because its pieces are -/
macro "smooth_by " s:term : tactic => `(tactic| (refine sm1 ?_; repeat first
  | exact contDiffAt_const | exact ($s).ca | exact ($s).cp | exact ($s).ci | exact ($s).cq | exact ($s).cn | exact ($s).cm | exact ($s).cA | exact ($s).cC | exact ($s).cy | exact ($s).ck | exact ($s).cL | exact ($s).cv _ _
  | exact cd_D ($s).cA _ | exact cd_D ($s).cB _ | exact cd_D ($s).cC _ | exact cd_D (cd_D ($s).cB _) _ | exact cd_D (($s).cv _ _) _
  | apply ContDiffAt.sub | apply ContDiffAt.add | apply ContDiffAt.mul | apply ContDiffAt.neg | apply ContDiffAt.pow | refine ContDiffAt.sum fun _ _ => ?_ | split_ifs))

lemma sm_a00 : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (a00 w M m st a nu mu G) e := fun e he => by have s := sm h he; unfold a00 held; smooth_by s
lemma sm_b00 : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (b00 w a G) e := fun e he => by have s := sm h he; unfold b00; smooth_by s
lemma sm_c00 (i : Fin 3) : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (c00 w M a G i) e := fun e he => by have s := sm h he; unfold c00; smooth_by s
lemma sm_a0 (i : Fin 3) : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (a0 w M a G i) e := fun e he => by have s := sm h he; unfold a0; smooth_by s
lemma sm_b0 (i : Fin 3) : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (b0 w a G i) e := fun e he => by have s := sm h he; unfold b0; smooth_by s
lemma sm_c0 (i l : Fin 3) : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (c0 w a G i l) e := fun e he => by have s := sm h he; unfold c0 c0'; smooth_by s
lemma sm_as (i j : Fin 3) : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (as w a nu mu G i j) e := fun e he => by have s := sm h he; unfold as as' held; smooth_by s
lemma sm_bs (i j : Fin 3) : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (bs w a G i j) e := fun e he => by have s := sm h he; unfold bs bs'; smooth_by s
lemma sm_cs (i j l : Fin 3) : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 (cs w a G i j l) e := fun e he => by have s := sm h he; unfold cs yl wl; smooth_by s

/-! ### the universe under the ripple -/

/-- the two equations of the expansion, solved for Lambda and for a'' -/
lemma ground {t : ℝ} (ht : t ∈ T) : w.Lam = 3 * (1 + 3 * w.lam / 2) * (deriv a t / a t) ^ 2 - 8 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3) ∧
    (1 + 3 * w.lam / 2) * (deriv (deriv a) t / a t - deriv a t ^ 2 / a t ^ 2) = -(4 * Real.pi * w.c.G * ((∑ j, M j) / a t ^ 3)) ∧ (∑ j, m j * st j) = nu t * a t ^ 3 ∧ (∑ j, m j) = mu t * a t ^ 3 := by
  have p := h.pa _ ht
  have e1 := h.ex.first t ht
  have e2 := h.ex.second t ht
  have ca := h.ca t ht
  have r : rate (fun _ => 1) a = fun t => deriv a t / a t := by funext t; simp [rate]
  have d : deriv (rate (fun _ => 1) a) t = deriv (deriv a) t / a t - deriv a t ^ 2 / a t ^ 2 := by
    have d1 := (ca.differentiableAt (by simp)).hasDerivAt
    have d2 := ((cd_deriv (ca.of_le (by simp))).differentiableAt (by simp)).hasDerivAt
    rw [r, (d2.fun_div d1 p.ne').deriv]; field_simp
  rw [r] at e1; simp only at e1
  rw [d, div_one] at e2
  refine ⟨by linarith, e2, ?_, ?_⟩
  · rw [h.ex.nu t ht]; field_simp
  · rw [h.ex.mu t ht]; field_simp

/-- the slopes of the functions of time -/
lemma clocks {t : ℝ} (ht : t ∈ T) : HasDerivAt a (deriv a t) t ∧ HasDerivAt (deriv a) (deriv (deriv a) t) t ∧ HasDerivAt (fun t => (a t)⁻¹) (-(deriv a t / a t ^ 2)) t ∧
    HasDerivAt (fun t => deriv a t / a t ^ 2) (deriv (deriv a) t / a t ^ 2 - 2 * deriv a t ^ 2 / a t ^ 3) t ∧ HasDerivAt (hub a) (deriv (deriv a) t / a t - deriv a t ^ 2 / a t ^ 2) t ∧ HasDerivAt (fun t => (a t ^ 2)⁻¹) (-(2 * deriv a t / a t ^ 3)) t := by
  have p := h.pa _ ht
  have ca := h.ca t ht
  have d1 := (ca.differentiableAt (by simp)).hasDerivAt
  have d2 := ((cd_deriv (ca.of_le (by simp))).differentiableAt (by simp)).hasDerivAt
  refine ⟨d1, d2, (d1.fun_inv p.ne').congr_deriv (by ring), (d2.fun_div (d1.fun_pow 2) (pow_pos p 2).ne').congr_deriv (by field_simp; push_cast; ring), (d2.fun_div d1 p.ne').congr_deriv (by field_simp),
    ((d1.fun_pow 2).fun_inv (pow_pos p 2).ne').congr_deriv (by field_simp; push_cast; ring)⟩

end
end LCC4
