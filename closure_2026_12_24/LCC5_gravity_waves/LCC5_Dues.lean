import LCC5_Parts
/-! By parts: what each of the ten parts of the metric asks of the wave. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

/-- the wave equation, right side less left side turned: gam'' + 3H gam' - lap gam/a^2 -/
noncomputable def ring (a : ℝ → ℝ) (γ : Event → Fin 3 → Fin 3 → ℝ) (i j : Fin 3) (e : Event) : ℝ :=
  D 0 (D 0 fun z => γ z i j) e + 3 * hub a (e 0) * D 0 (fun z => γ z i j) e - lap (fun z => γ z i j) e / a (e 0) ^ 2

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} {γ : Event → Fin 3 → Fin 3 → ℝ} (h : Set1 w M m st T a nu mu G) (hγ : Bent T γ)
include h hγ

lemma dg_time {e : Event} (he : e 0 ∈ T) (c : Fin 4) (i : Fin 3) : D c (dg γ i) e = ∑ l : Fin 3, D l.succ (D c fun z => γ z l i) e := by
  have : D c (dg γ i) e = _ := (HasD.sum Finset.univ fun l : Fin 3 => HasD.of (c := c) (cd_D (hγ.smooth l i e he) l.succ)).v
  rw [this]; exact Finset.sum_congr rfl fun l _ => D_comm (hγ.smooth l i e he) _ _

lemma due00w {e : Event} (he : e 0 ∈ T) : due (fun _ => 0) (fun _ => 0) (h00 w a γ) e = -(kp w / 2 * a (e 0)) * ∑ l : Fin 3, D l.succ (dg γ l) e := by
  obtain ⟨t1, -⟩ := clocks h he
  have e2 : ∀ i : Fin 3, D i.succ (h00 w a γ i) e = _ := fun i => (((HasD.of (c := i.succ) (dg_cd hγ he i)).tm t1).cmul (kp w / 2)).v
  unfold due
  simp only [e2, Fin.succ_ne_zero, ite_false, zero_mul, zero_add, Fin.sum_univ_three]
  rw [show D 0 (fun _ : Event => (0 : ℝ)) e = 0 by simp [D]]; ring

lemma due0w {e : Event} (he : e 0 ∈ T) (i : Fin 3) : due (x0 w a γ i) (fun _ => 0) (z0 w a γ i) e = kp w * a (e 0) * D 0 (dg γ i) e := by
  obtain ⟨t1, t2, -⟩ := clocks h he
  have e2 : ∀ l : Fin 3, D l.succ (z0 w a γ i l) e = _ := fun l =>
    ((((HasD.of (c := l.succ) (cd_D (hγ.smooth l i e he) 0)).tm t1).cmul (-kp w)).add (((HasD.of (c := l.succ) (hγ.smooth l i e he)).tm t2).cmul (-(kp w * (1 + 6 * w.lam))))).v
  unfold due
  rw [dg_time h hγ he]
  simp only [e2, x0, dg, Fin.succ_ne_zero, ite_false, zero_mul, zero_add, Fin.sum_univ_three]
  rw [show D 0 (fun _ : Event => (0 : ℝ)) e = 0 by simp [D]]; ring

lemma duesw {e : Event} (he : e 0 ∈ T) (i j : Fin 3) : due (xs w a γ i j) (ys w a γ i j) (zs w a γ i j) e =
    -kp w * (a (e 0) / 2 * LCC5.ring a γ i j e + (a (e 0))⁻¹ / 2 * (D i.succ (dg γ j) e + D j.succ (dg γ i) e - if i = j then ∑ l : Fin 3, D l.succ (dg γ l) e else 0)) := by
  have p := h.pa _ he
  have g := w.c.hG
  obtain ⟨g1, g2, -⟩ := ground h he
  obtain ⟨t1, t2, t3, -⟩ := clocks h he
  have c := hγ.smooth
  have e1 : D 0 (ys w a γ i j) e = _ := ((((HasD.of (c := 0) (cd_D (c i j e he) 0)).tm t1).cmul (kp w / 2)).add (((HasD.of (c := 0) (c i j e he)).tm t2).cmul (kp w * (2 + 3 * w.lam)))).v
  have e2 : ∀ l : Fin 3, D l.succ (zs w a γ i j l) e = _ := fun l =>
    (((((HasD.of (c := l.succ) (cd_D (c l j e he) i.succ)).add (HasD.of (c := l.succ) (cd_D (c l i e he) j.succ))).sub (HasD.of (c := l.succ) (cd_D (c i j e he) l.succ))).sub
      (HasD.ite (i = j) (HasD.of (c := l.succ) (dg_cd hγ he l)) (HasD.const 0))).tm t3).cmul (kp w / 2) |>.v
  have L : w.Lam = (1 + 3 * w.lam / 2) * (deriv a (e 0) ^ 2 / a (e 0) ^ 2 + 2 * (deriv (deriv a) (e 0) / a (e 0))) := by
    have : w.Lam = 3 * (1 + 3 * w.lam / 2) * (deriv a (e 0) / a (e 0)) ^ 2 + 2 * ((1 + 3 * w.lam / 2) * (deriv (deriv a) (e 0) / a (e 0) - deriv a (e 0) ^ 2 / a (e 0) ^ 2)) := by rw [g2, g1]; ring
    rw [this, div_pow]; ring
  unfold due
  rw [dg_time h hγ he, dg_time h hγ he, e1]
  simp only [e2, xs, LCC5.ring, lap, hub, Fin.succ_ne_zero, ite_false, ite_true, zero_mul, zero_add, Fin.sum_univ_three]
  rw [L]
  by_cases q : i = j
  · simp only [q, ite_true]; field_simp; ring
  · simp only [q, ite_false]; field_simp; ring
end
end LCC5
