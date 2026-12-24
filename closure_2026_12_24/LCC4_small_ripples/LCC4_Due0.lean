import LCC4_Sm
/-! By parts: the equation of the clock. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} (h : Set1 w M m st T a nu mu G)
include h

lemma due00 {e : Event} (he : e 0 ∈ T) : due (a00 w M m st a nu mu G) (b00 w a G) (c00 w M a G) e =
    -(a (e 0) ^ 3 / (8 * Real.pi * w.c.G)) * ((1 + 3 * w.lam / 2) * hub a (e 0) * (3 * (D 0 G.C e - hub a (e 0) * G.A e) - lap G.B e / a (e 0) ^ 2) - lap G.C e / a (e 0) ^ 2
      + 4 * Real.pi * w.c.G * (∑ j, M j * (div (G.v j) e + 3 * G.C e)) / a (e 0) ^ 3) := by
  have s := sm h he
  have p := h.pa _ he
  have g := w.c.hG
  obtain ⟨g1, g2, g3, g4⟩ := ground h he
  obtain ⟨t1, t2, t3, t4, t5, t6⟩ := clocks h he
  have e1 : D 0 (b00 w a G) e = _ := (((HasD.of (c := 0) s.cL).tm t1).cmul (-(kp w / 2))).v
  have e2 : ∀ i : Fin 3, D i.succ (c00 w M a G i) e = _ := fun i =>
    ((((((HasD.of (c := i.succ) (cd_D (cd_D s.cB i.succ) 0)).tm t1).cmul (1 / 2)).sub (((HasD.of (c := i.succ) (cd_D s.cC i.succ)).tm t1).cmul 2)).sub ((HasD.of (c := i.succ) (cd_D s.cB i.succ)).tm t2)).cmul (kp w)).add
      ((HasD.sum Finset.univ fun j => (HasD.of (c := i.succ) (s.cv j i)).cmul (M j)).cmul (1 / 2)) |>.v
  have e3 : D 0 (lap G.B) e = ∑ i : Fin 3, D i.succ (D 0 (D i.succ G.B)) e := by
    have : D 0 (lap G.B) e = _ := (HasD.sum Finset.univ fun i : Fin 3 => HasD.of (c := 0) (cd_D (cd_D s.cB i.succ) i.succ)).v
    rw [this]; exact Finset.sum_congr rfl fun i _ => D_comm (cd_D s.cB i.succ) _ _
  have e4 : ∑ j, M j * (div (G.v j) e + 3 * G.C e) = (∑ j, M j * D (0 : Fin 3).succ (fun z => G.v j z 0) e) + (∑ j, M j * D (1 : Fin 3).succ (fun z => G.v j z 1) e) + (∑ j, M j * D (2 : Fin 3).succ (fun z => G.v j z 2) e)
      + (∑ j, M j) * (3 * G.C e) := by
    simp only [Finset.sum_mul, ← Finset.sum_add_distrib, div, Fin.sum_univ_three]; exact Finset.sum_congr rfl fun j _ => by ring
  unfold due
  rw [e1, e3, e4]
  simp only [e2, a00, held, g3, g4, Fin.succ_ne_zero, ite_false, ite_true, zero_mul, zero_add, Fin.sum_univ_three, lap, kp, hub]
  rw [g1]
  field_simp; ring

end
end LCC4
