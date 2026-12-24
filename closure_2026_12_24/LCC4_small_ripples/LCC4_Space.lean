import LCC4_DueS
/-! The equations of the six parts of space in the form in which they are read: the slip and the size. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} (h : Set1 w M m st T a nu mu G)
include h

lemma slip_D {e : Event} (he : e 0 ∈ T) (j : Fin 3) : D j.succ (slip a G) e = D j.succ G.A e + D j.succ G.C e + D 0 (D j.succ G.B) e + hub a (e 0) * D j.succ G.B e := by
  have s := sm h he
  obtain ⟨t1, t2, t3, t4, t5, t6⟩ := clocks h he
  have : D j.succ (slip a G) e = _ := ((((HasD.of (c := j.succ) s.cA).add (HasD.of (c := j.succ) s.cC)).add (HasD.of (c := j.succ) (cd_D s.cB 0))).add ((HasD.of (c := j.succ) s.cB).tm t5)).v
  rw [this, D_comm s.cB j.succ 0]
  simp only [Fin.succ_ne_zero, ite_false]; ring

lemma slip_DD {e : Event} (he : e 0 ∈ T) (i j : Fin 3) : D i.succ (D j.succ (slip a G)) e = D i.succ (D j.succ G.A) e + D i.succ (D j.succ G.C) e + D 0 (D i.succ (D j.succ G.B)) e + hub a (e 0) * D i.succ (D j.succ G.B) e := by
  have s := sm h he
  obtain ⟨t1, t2, t3, t4, t5, t6⟩ := clocks h he
  have n : D j.succ (slip a G) =ᶠ[𝓝 e] fun z => D j.succ G.A z + D j.succ G.C z + D 0 (D j.succ G.B) z + hub a (z 0) * D j.succ G.B z := by
    filter_upwards [(slab h.op).mem_nhds he] with z hz using slip_D h hz j
  rw [D_near n]
  have : D i.succ (fun z => D j.succ G.A z + D j.succ G.C z + D 0 (D j.succ G.B) z + hub a (z 0) * D j.succ G.B z) e = _ :=
    ((((HasD.of (c := i.succ) (cd_D s.cA j.succ)).add (HasD.of (c := i.succ) (cd_D s.cC j.succ))).add (HasD.of (c := i.succ) (cd_D (cd_D s.cB j.succ) 0))).add ((HasD.of (c := i.succ) (cd_D s.cB j.succ)).tm t5)).v
  rw [this, D_comm (cd_D s.cB j.succ) i.succ 0]
  simp only [Fin.succ_ne_zero, ite_false]; ring

/-- the equation of the size, before the slip is taken out -/
noncomputable def bulk (w : Law) (M : Fin k → ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (e : Event) : ℝ :=
  D 0 (turn w.lam a G) e + 3 * hub a (e 0) * turn w.lam a G e + 8 * Real.pi * w.c.G * ((∑ j, M j) / a (e 0) ^ 3 * G.A e + nu (e 0) * G.y e + mu (e 0) * G.kap e)

lemma turn_0 {e : Event} (he : e 0 ∈ T) : D 0 (turn w.lam a G) e = (2 + 3 * w.lam) * (D 0 (D 0 G.C) e - ((deriv (deriv a) (e 0) / a (e 0) - deriv a (e 0) ^ 2 / a (e 0) ^ 2) * G.A e + hub a (e 0) * D 0 G.A e))
    - w.lam * (-(2 * deriv a (e 0) / a (e 0) ^ 3) * lap G.B e + (a (e 0) ^ 2)⁻¹ * D 0 (lap G.B) e) := by
  have s := sm h he
  obtain ⟨t1, t2, t3, t4, t5, t6⟩ := clocks h he
  have f : turn w.lam a G = fun z => (2 + 3 * w.lam) * (D 0 G.C z - hub a (z 0) * G.A z) - w.lam * ((a (z 0) ^ 2)⁻¹ * lap G.B z) := by funext z; unfold turn; rw [div_eq_mul_inv]; ring
  have : D 0 (fun z => (2 + 3 * w.lam) * (D 0 G.C z - hub a (z 0) * G.A z) - w.lam * ((a (z 0) ^ 2)⁻¹ * lap G.B z)) e = _ :=
    ((((HasD.of (c := 0) (cd_D s.cC 0)).sub ((HasD.of (c := 0) s.cA).tm t5)).cmul (2 + 3 * w.lam)).sub (((HasD.of (c := 0) s.cL).tm t6).cmul w.lam)).v
  rw [f, this]; simp only [ite_true]

lemma yl_cd {e : Event} (he : e 0 ∈ T) (l : Fin 3) : ContDiffAt ℝ ∞ (yl w a G l) e := by
  have s := sm h he
  exact contDiffAt_const.mul (((s.ci.mul ((cd_D s.cA _).add (cd_D s.cC _))).add (contDiffAt_const.mul (s.ci.mul (cd_D (cd_D s.cB _) _)))).add (contDiffAt_const.mul (s.cq.mul (cd_D s.cB _))))
lemma wl_cd {e : Event} (he : e 0 ∈ T) (l : Fin 3) : ContDiffAt ℝ ∞ (wl w a G l) e := by
  have s := sm h he
  exact contDiffAt_const.mul ((s.ci.mul ((cd_D s.cA _).add (cd_D s.cC _))).add (contDiffAt_const.mul (s.cq.mul (cd_D s.cB _))))
lemma bs'_cd {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (bs' w a G) e := by
  have s := sm h he
  exact contDiffAt_const.mul (((contDiffAt_const.mul (s.ci.mul s.cL)).sub (contDiffAt_const.mul (s.ca.mul (cd_D s.cC _)))).sub (contDiffAt_const.mul (s.cp.mul (s.cC.sub s.cA))))

/-- the part of the size -/
lemma dueT {e : Event} (he : e 0 ∈ T) : as' w a nu mu G e - D 0 (bs' w a G) e - ∑ l : Fin 3, D l.succ (yl w a G l) e = kp w * a (e 0) * bulk w M a nu mu G e - kp w / a (e 0) * lap (slip a G) e := by
  have s := sm h he
  have p := h.pa _ he
  have g := w.c.hG
  obtain ⟨g1, g2, g3, g4⟩ := ground h he
  obtain ⟨t1, t2, t3, t4, t5, t6⟩ := clocks h he
  have e1 : D 0 (bs' w a G) e = _ := (((((HasD.of (c := 0) s.cL).tm t3).cmul (1 / 2 + w.lam)).sub (((HasD.of (c := 0) (cd_D s.cC 0)).tm t1).cmul (2 + 3 * w.lam))).sub ((((HasD.of (c := 0) s.cC).sub (HasD.of (c := 0) s.cA)).tm t2).cmul (2 + 3 * w.lam))).cmul (kp w) |>.v
  have e2 : ∀ l : Fin 3, D l.succ (yl w a G l) e = _ := fun l => ((((((HasD.of (c := l.succ) (cd_D s.cA l.succ)).add (HasD.of (c := l.succ) (cd_D s.cC l.succ))).tm t3).add (((HasD.of (c := l.succ) (cd_D (cd_D s.cB l.succ) 0)).tm t3).cmul (1 / 2))).add
    (((HasD.of (c := l.succ) (cd_D s.cB l.succ)).tm t4).cmul (1 + 3 * w.lam))).cmul (kp w)).v
  have e3 : D 0 (lap G.B) e = ∑ i : Fin 3, D 0 (D i.succ (D i.succ G.B)) e := (HasD.sum Finset.univ fun i : Fin 3 => HasD.of (c := 0) (cd_D (cd_D s.cB i.succ) i.succ)).v
  have e4 : ∀ l : Fin 3, D l.succ (D 0 (D l.succ G.B)) e = D 0 (D l.succ (D l.succ G.B)) e := fun l => D_comm (cd_D s.cB l.succ) _ _
  have gM : ∑ j, M j = -((1 + 3 * w.lam / 2) * (deriv (deriv a) (e 0) / a (e 0) - deriv a (e 0) ^ 2 / a (e 0) ^ 2)) * a (e 0) ^ 3 / (4 * Real.pi * w.c.G) := by rw [g2]; field_simp
  unfold bulk
  rw [e1, turn_0 h he, e3]
  simp only [lap, slip_DD h he, e2, e4, Fin.succ_ne_zero, ite_false, ite_true, zero_mul, zero_add, Fin.sum_univ_three, as', held, turn, hub, e3]
  rw [g1, gM]
  simp only [kp, lap, Fin.sum_univ_three]
  field_simp; ring

lemma dueS {e : Event} (he : e 0 ∈ T) (i j : Fin 3) : due (as w a nu mu G i j) (bs w a G i j) (cs w a G i j) e =
    kp w / a (e 0) * D i.succ (D j.succ (slip a G)) e + if i = j then kp w * a (e 0) * bulk w M a nu mu G e - kp w / a (e 0) * lap (slip a G) e else 0 := by
  have s := sm h he
  have p := h.pa _ he
  obtain ⟨t1, t2, t3, t4, t5, t6⟩ := clocks h he
  have e1 : D 0 (bs w a G i j) e = _ := ((((HasD.of (c := 0) (cd_D (cd_D s.cB j.succ) i.succ)).tm t3).cmul (-kp w)).add (HasD.ite (i = j) (HasD.of (c := 0) (bs'_cd h he)) (HasD.const 0))).v
  have e2 : ∀ i j : Fin 3, D i.succ (wl w a G j) e = _ := fun i j => (((((HasD.of (c := i.succ) (cd_D s.cA j.succ)).add (HasD.of (c := i.succ) (cd_D s.cC j.succ))).tm t3).add
    (((HasD.of (c := i.succ) (cd_D s.cB j.succ)).tm t4).cmul (1 + 6 * w.lam))).cmul (kp w / 2)).v
  have c1 := D_comm s.cA j.succ i.succ
  have c2 := D_comm s.cB j.succ i.succ
  have c3 := D_comm s.cC j.succ i.succ
  unfold due
  rw [e1, cs_div i j (yl_cd h he) (wl_cd h he), e2, e2, c1, c2, c3, slip_DD h he, ← dueT h he]
  simp only [as, Fin.succ_ne_zero, ite_false, ite_true, zero_mul, zero_add, hub]
  split_ifs <;> (field_simp; ring)
end
end LCC4
