import LCC4_Fields
/-! What changes of the ten parts of the metric give, before by parts: one form for g_00, three for g_0i, nine for g_ij. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

section
variable {k : ℕ} (w : Law) (M m st : Fin k → ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k)

/-- 1/(16 pi G) -/
noncomputable def kp (w : Law) : ℝ := 1 / (16 * Real.pi * w.c.G)
/-- what a change of the push's volume gives -/
noncomputable def held (z : Event) : ℝ := nu (z 0) * G.y z + mu (z 0) * G.kap z

noncomputable def a00 (z : Event) : ℝ := kp w * (w.Lam * (a (z 0) ^ 3 * (3 * G.C z - G.A z)) + (1 / 2 + 3 * w.lam) * (deriv a (z 0) * lap G.B z) + (9 + 27 / 2 * w.lam) * (deriv a (z 0) ^ 2 * a (z 0) * (G.A z - G.C z))
    - (6 + 9 * w.lam) * (deriv a (z 0) * a (z 0) ^ 2 * D 0 G.C z)) - 1 / 2 * (a (z 0) ^ 3 * held nu mu G z) - 1 / 2 * ((∑ j, M j) * G.A z) + 1 / 2 * ((∑ j, m j * st j) * G.y z + (∑ j, m j) * G.kap z)
noncomputable def b00 (z : Event) : ℝ := -(kp w / 2) * (a (z 0) * lap G.B z)
noncomputable def c00 (i : Fin 3) (z : Event) : ℝ := kp w * (1 / 2 * (a (z 0) * D 0 (D i.succ G.B) z) - 2 * (a (z 0) * D i.succ G.C z) - deriv a (z 0) * D i.succ G.B z) + 1 / 2 * ∑ j, M j * G.v j z i

noncomputable def a0 (i : Fin 3) (z : Event) : ℝ := kp w * (-(2 * w.Lam) * (a (z 0) * D i.succ G.B z) + 2 * (deriv a (z 0) * D i.succ G.A z) + (4 + 6 * w.lam) * (deriv a (z 0) * D i.succ G.C z) + (6 + 9 * w.lam) * (deriv a (z 0) ^ 2 * (a (z 0))⁻¹ * D i.succ G.B z))
    + ∑ j, M j * D 0 (fun x => G.v j x i) z
noncomputable def b0 (i : Fin 3) (z : Event) : ℝ := kp w * (3 * (a (z 0) * D i.succ G.C z) - a (z 0) * D i.succ G.A z)
/-- the same for each i, and only for the slope along i -/
noncomputable def c0' (z : Event) : ℝ := kp w * (a (z 0) * D 0 G.A z + (1 + 6 * w.lam) * (a (z 0) * D 0 G.C z) + (1 + 6 * w.lam) * (deriv a (z 0) * (G.C z - G.A z)) - 2 * w.lam * ((a (z 0))⁻¹ * lap G.B z))
noncomputable def c0 (i l : Fin 3) (z : Event) : ℝ := if l = i then c0' w a G z else 0

noncomputable def as' (z : Event) : ℝ := kp w * (-(1 / 2 - w.lam) * (deriv a (z 0) / a (z 0) ^ 2 * lap G.B z) - w.Lam * (a (z 0) * (G.A z + G.C z)) + (1 + 3 / 2 * w.lam) * (deriv a (z 0) ^ 2 * (a (z 0))⁻¹ * (G.C z - G.A z))
    + (2 + 3 * w.lam) * (deriv a (z 0) * D 0 G.C z)) + 1 / 2 * (a (z 0) * held nu mu G z)
noncomputable def as (i j : Fin 3) (z : Event) : ℝ := kp w * (1 - 6 * w.lam) * (deriv a (z 0) / a (z 0) ^ 2 * D i.succ (D j.succ G.B) z) + if i = j then as' w a nu mu G z else 0
noncomputable def bs' (z : Event) : ℝ := kp w * ((1 / 2 + w.lam) * ((a (z 0))⁻¹ * lap G.B z) - (2 + 3 * w.lam) * (a (z 0) * D 0 G.C z) - (2 + 3 * w.lam) * (deriv a (z 0) * (G.C z - G.A z)))
noncomputable def bs (i j : Fin 3) (z : Event) : ℝ := -kp w * ((a (z 0))⁻¹ * D i.succ (D j.succ G.B) z) + if i = j then bs' w a G z else 0
noncomputable def yl (l : Fin 3) (z : Event) : ℝ := kp w * ((a (z 0))⁻¹ * (D l.succ G.A z + D l.succ G.C z) + 1 / 2 * ((a (z 0))⁻¹ * D 0 (D l.succ G.B) z) + (1 + 3 * w.lam) * (deriv a (z 0) / a (z 0) ^ 2 * D l.succ G.B z))
noncomputable def wl (l : Fin 3) (z : Event) : ℝ := kp w / 2 * ((a (z 0))⁻¹ * (D l.succ G.A z + D l.succ G.C z) + (1 + 6 * w.lam) * (deriv a (z 0) / a (z 0) ^ 2 * D l.succ G.B z))
noncomputable def cs (i j l : Fin 3) (z : Event) : ℝ := (if i = j then yl w a G l z else 0) - ((if l = i then wl w a G j z else 0) + (if l = j then wl w a G i z else 0))
end

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} (h : Set1 w M m st T a nu mu G)

lemma s1 : (0 : Fin 3).succ = 1 := rfl
lemma s2 : (1 : Fin 3).succ = 2 := rfl
lemma s3 : (2 : Fin 3).succ = 3 := rfl

include h
set_option maxHeartbeats 2000000 in
/-- the second change under a change of the metric, sorted by its ten parts -/
lemma ten {H : Event → Tab} (hs : ∀ e, (H e).IsSymm) {e : Event} (he : e 0 ∈ T) : mix w M m st a nu mu G { nil k with H := H } e =
    pays (a00 w M m st a nu mu G) (b00 w a G) (c00 w M a G) (fun e => H e 0 0) e + ∑ i : Fin 3, pays (a0 w M a G i) (b0 w a G i) (c0 w a G i) (fun e => H e 0 i.succ) e
      + ∑ i : Fin 3, ∑ j : Fin 3, pays (as w a nu mu G i j) (bs w a G i j) (cs w a G i j) (fun e => H e i.succ j.succ) e := by
  have p := h.pa _ he
  have cB := h.sG.B e he
  have B0 : ∀ i : Fin 3, D i.succ (D 0 G.B) e = D 0 (D i.succ G.B) e := fun i => D_comm cB _ _
  have B1 : D 2 (D 1 G.B) e = D 1 (D 2 G.B) e := D_comm cB _ _
  have B2 : D 3 (D 1 G.B) e = D 1 (D 3 G.B) e := D_comm cB _ _
  have B3 : D 3 (D 2 G.B) e = D 2 (D 3 G.B) e := D_comm cB _ _
  have hH : ∀ z i j, H z i j = H z j i := fun z i j => (hs z).apply j i
  have hK : ∀ c i j, D c (fun z => H z i j) e = D c (fun z => H z j i) e := fun c i j => by congr 1; funext z; exact hH z i j
  have s : ∑ j, bitRS (M j) (m j) (st j) a G { nil k with H := H } j e = (∑ j, M j) * (G.A e * H e 0 0 / 2) - ((∑ j, m j * st j) * G.y e + (∑ j, m j) * G.kap e) * H e 0 0 / 2
      - ((∑ j, M j * G.v j e 0) * D 1 (fun z => H z 0 0) e + (∑ j, M j * G.v j e 1) * D 2 (fun z => H z 0 0) e + (∑ j, M j * G.v j e 2) * D 3 (fun z => H z 0 0) e) / 2
      - ((∑ j, M j * D 0 (fun x => G.v j x 0) e) * H e 0 1 + (∑ j, M j * D 0 (fun x => G.v j x 1) e) * H e 0 2 + (∑ j, M j * D 0 (fun x => G.v j x 2) e) * H e 0 3) := by
    simp only [Finset.sum_mul, Finset.sum_div, ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun j _ => ?_
    simp only [bitRS, nil, D0', PiLp.zero_apply, Fin.sum_univ_three, s1, s2, s3, zero_mul, mul_zero, add_zero, zero_add]; ring
  unfold mix
  rw [s]
  simp only [pushRS, nil, D0', PiLp.zero_apply, zero_mul, mul_zero, add_zero, zero_add, Finset.sum_const_zero]
  simp only [gravRS, slopes, pays, a00, b00, c00, a0, b0, c0, c0', as, as', bs, bs', cs, yl, wl, held, lap, kp, Fin.sum_univ_three, s1, s2, s3]
  have B0' := B0 0; have B0'' := B0 1; have B0''' := B0 2
  rw [s1] at B0'; rw [s2] at B0''; rw [s3] at B0'''
  rw [B1, B2, B3]
  simp only [B0', B0'', B0''', hH e 1 0, hH e 2 0, hH e 3 0, hH e 2 1, hH e 3 1, hH e 3 2, hK _ 1 0, hK _ 2 0, hK _ 3 0, hK _ 2 1, hK _ 3 1, hK _ 3 2]
  simp only [ite_true, show ((0 : Fin 3) = 1) = False by decide, show ((0 : Fin 3) = 2) = False by decide, show ((1 : Fin 3) = 0) = False by decide, show ((1 : Fin 3) = 2) = False by decide, show ((2 : Fin 3) = 0) = False by decide,
    show ((2 : Fin 3) = 1) = False by decide, ite_false]
  have g := w.c.hG
  field_simp
  ring
end
end LCC4
