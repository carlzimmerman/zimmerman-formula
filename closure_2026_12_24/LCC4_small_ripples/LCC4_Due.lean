import LCC4_Sm
/-! By parts: the equations of the shift. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} (h : Set1 w M m st T a nu mu G)
include h

/-- the slopes of the ripple of theta -/
lemma turn_D {e : Event} (he : e 0 ∈ T) (c : Fin 4) : D c (turn w.lam a G) e = (2 + 3 * w.lam) * (D c (D 0 G.C) e - ((if c = 0 then deriv (deriv a) (e 0) / a (e 0) - deriv a (e 0) ^ 2 / a (e 0) ^ 2 else 0) * G.A e + hub a (e 0) * D c G.A e))
    - w.lam * ((if c = 0 then -(2 * deriv a (e 0) / a (e 0) ^ 3) else 0) * lap G.B e + (a (e 0) ^ 2)⁻¹ * D c (lap G.B) e) := by
  have s := sm h he
  obtain ⟨t1, t2, t3, t4, t5, t6⟩ := clocks h he
  have f : turn w.lam a G = fun z => (2 + 3 * w.lam) * (D 0 G.C z - hub a (z 0) * G.A z) - w.lam * ((a (z 0) ^ 2)⁻¹ * lap G.B z) := by funext z; unfold turn; rw [div_eq_mul_inv]; ring
  rw [f]
  exact ((((HasD.of (c := c) (cd_D s.cC 0)).sub ((HasD.of (c := c) s.cA).tm t5)).cmul (2 + 3 * w.lam)).sub (((HasD.of (c := c) s.cL).tm t6).cmul w.lam)).v

lemma due0 {e : Event} (he : e 0 ∈ T) (i : Fin 3) : due (a0 w M a G i) (b0 w a G i) (c0 w a G i) e =
    -(a (e 0) / (8 * Real.pi * w.c.G)) * (D i.succ (turn w.lam a G) e - 8 * Real.pi * w.c.G * (∑ j, M j * (D i.succ G.B e + a (e 0) ^ 2 * D 0 (fun z => G.v j z i) e)) / a (e 0) ^ 3) := by
  have s := sm h he
  have p := h.pa _ he
  have g := w.c.hG
  obtain ⟨g1, g2, g3, g4⟩ := ground h he
  obtain ⟨t1, t2, t3, t4, t5, t6⟩ := clocks h he
  have e1 : D 0 (b0 w a G i) e = _ := (((((HasD.of (c := 0) (cd_D s.cC i.succ)).tm t1).cmul 3).sub ((HasD.of (c := 0) (cd_D s.cA i.succ)).tm t1)).cmul (kp w)).v
  have e2 : D i.succ (c0' w a G) e = _ := (((((HasD.of (c := i.succ) (cd_D s.cA 0)).tm t1).add (((HasD.of (c := i.succ) (cd_D s.cC 0)).tm t1).cmul (1 + 6 * w.lam))).add ((((HasD.of (c := i.succ) s.cC).sub (HasD.of (c := i.succ) s.cA)).tm t2).cmul (1 + 6 * w.lam))).sub
    (((HasD.of (c := i.succ) s.cL).tm t3).cmul (2 * w.lam))).cmul (kp w) |>.v
  have e3 : ∑ l : Fin 3, D l.succ (c0 w a G i l) e = D i.succ (c0' w a G) e := by
    rw [Finset.sum_eq_single i (fun l _ hl => by unfold c0; simp only [hl, ite_false]; exact D0' _ _) (by simp)]
    unfold c0; simp only [ite_true]
  have e4 : ∑ j, M j * (D i.succ G.B e + a (e 0) ^ 2 * D 0 (fun z => G.v j z i) e) = (∑ j, M j) * D i.succ G.B e + a (e 0) ^ 2 * ∑ j, M j * D 0 (fun z => G.v j z i) e := by
    simp only [Finset.sum_mul, Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun j _ => by ring
  have c1 := D_comm s.cA i.succ 0
  have c2 := D_comm s.cC i.succ 0
  unfold due
  rw [e1, e3, e2, e4, turn_D h he, c1, c2]
  simp only [a0, Fin.succ_ne_zero, ite_false, ite_true, zero_mul, zero_add, kp, hub]
  rw [g1]
  field_simp; ring
end
end LCC4
