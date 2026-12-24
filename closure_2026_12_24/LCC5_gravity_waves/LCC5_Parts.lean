import LCC5_SoftW
import LCC4_All
/-! The wave's part of the second change, sorted by the ten parts of the metric and integrated by parts: the clock and the shift hear of the wave only through its divergence, and the shape of space gives the wave equation. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

/-! ### ten free parts, for any such integral -/
section
variable {T : Set ℝ} {A : Event → ℝ} {B : Event → ℝ} {C : Fin 3 → Event → ℝ} {A0 B0 : Fin 3 → Event → ℝ} {C0 : Fin 3 → Fin 3 → Event → ℝ} {As Bs : Fin 3 → Fin 3 → Event → ℝ} {Cs : Fin 3 → Fin 3 → Fin 3 → Event → ℝ}

/-- smooth at the times T -/
def On (T : Set ℝ) (F : Event → ℝ) : Prop := ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 F e

/-- the integral of ten parts -/
noncomputable def tally (A B : Event → ℝ) (C : Fin 3 → Event → ℝ) (A0 B0 : Fin 3 → Event → ℝ) (C0 : Fin 3 → Fin 3 → Event → ℝ) (As Bs : Fin 3 → Fin 3 → Event → ℝ) (Cs : Fin 3 → Fin 3 → Fin 3 → Event → ℝ) (H : Event → Tab) (e : Event) : ℝ :=
  pays A B C (fun e => H e 0 0) e + ∑ i : Fin 3, pays (A0 i) (B0 i) (C0 i) (fun e => H e 0 i.succ) e + ∑ i : Fin 3, ∑ j : Fin 3, pays (As i j) (Bs i j) (Cs i j) (fun e => H e i.succ j.succ) e

variable (hA : On T A) (hB : On T B) (hC : ∀ i, On T (C i)) (hA0 : ∀ i, On T (A0 i)) (hB0 : ∀ i, On T (B0 i)) (hC0 : ∀ i j, On T (C0 i j)) (hAs : ∀ i j, On T (As i j)) (hBs : ∀ i j, On T (Bs i j)) (hCs : ∀ i j l, On T (Cs i j l))
include hA hB hC hA0 hB0 hC0 hAs hBs hCs

lemma tally_int {H : Event → Tab} (hH : ∀ i j, Bump T fun e => H e i j) : Integrable (tally A B C A0 B0 C0 As Bs Cs H) ∧
    ∫ e, tally A B C A0 B0 C0 As Bs Cs H e = (∫ e, pays A B C (fun e => H e 0 0) e) + (∑ i : Fin 3, ∫ e, pays (A0 i) (B0 i) (C0 i) (fun e => H e 0 i.succ) e) + ∑ i : Fin 3, ∑ j : Fin 3, ∫ e, pays (As i j) (Bs i j) (Cs i j) (fun e => H e i.succ j.succ) e := by
  have i0 := (pays_eq hA hB hC (hH 0 0)).1
  have i1 := fun i : Fin 3 => (pays_eq (hA0 i) (hB0 i) (hC0 i) (hH 0 i.succ)).1
  have i2 := fun i j : Fin 3 => (pays_eq (hAs i j) (hBs i j) (hCs i j) (hH i.succ j.succ)).1
  have b := integrable_finsetSum Finset.univ fun i _ => i1 i
  have c := integrable_finsetSum Finset.univ fun i _ => integrable_finsetSum Finset.univ fun j _ => i2 i j
  exact ⟨(i0.add b).add c, split3 i0 i1 i2⟩

lemma tally_iff (hT : IsOpen T) (sy : ∀ i j, ∀ e, e 0 ∈ T → due (As i j) (Bs i j) (Cs i j) e = due (As j i) (Bs j i) (Cs j i) e) :
    (∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) → ∫ e, tally A B C A0 B0 C0 As Bs Cs H e = 0) ↔
    (∀ e, e 0 ∈ T → due A B C e = 0) ∧ (∀ i, ∀ e, e 0 ∈ T → due (A0 i) (B0 i) (C0 i) e = 0) ∧ ∀ i j, ∀ e, e 0 ∈ T → due (As i j) (Bs i j) (Cs i j) e = 0 := by
  have tot := fun {H : Event → Tab} (hH : ∀ i j, Bump T fun e => H e i j) => (tally_int hA hB hC hA0 hB0 hC0 hAs hBs hCs hH).2
  have qs := fun (i j : Fin 3) {f : Event → ℝ} (hf : Bump T f) => pays_eq (hAs i j) (hBs i j) (hCs i j) hf
  constructor
  · intro z
    have t : ∀ (i j : Fin 4) (f : Event → ℝ), Bump T f → LCC4.pair i j 0 0 * (∫ e, pays A B C f e) + (∑ l : Fin 3, LCC4.pair i j 0 l.succ * ∫ e, pays (A0 l) (B0 l) (C0 l) f e)
        + ∑ l : Fin 3, ∑ n : Fin 3, LCC4.pair i j l.succ n.succ * ∫ e, pays (As l n) (Bs l n) (Cs l n) f e = 0 := fun i j f hf => by
      have s1 : ∀ e, (f e • LCC4.pair i j).IsSymm := fun e => (pair_symm i j).smul _
      have s2 : ∀ r c, Bump T fun e => (f e • LCC4.pair i j) r c := fun r c => by
        have : (fun e => (f e • LCC4.pair i j) r c) = fun e => f e * LCC4.pair i j r c := by funext e; simp
        rw [this]
        exact ⟨hf.1.mul contDiff_const, hf.2.1.mul_right, fun e he => hf.2.2 e (tsupport_mul_subset_left he)⟩
      have y := z _ s1 s2
      rw [tot s2] at y
      simp only [Matrix.smul_apply, smul_eq_mul, pays_mul hf, integral_const_mul] at y
      exact y
    refine ⟨(pays_iff hA hB hC hT).1 fun f hf => ?_, fun i => (pays_iff (hA0 i) (hB0 i) (hC0 i) hT).1 fun f hf => ?_, fun i j => (pays_iff (hAs i j) (hBs i j) (hCs i j) hT).1 fun f hf => ?_⟩
    · have y := t 0 0 f hf
      simp only [p1, p2, p3, zero_mul, Finset.sum_const_zero, add_zero] at y
      linarith
    · have y := t 0 i.succ f hf
      simp only [p4, p5, p6, zero_mul, Finset.sum_const_zero, add_zero, zero_add, ite_mul, one_mul, Finset.sum_ite_eq', Finset.mem_univ, ite_true] at y
      exact y
    · have y := t i.succ j.succ f hf
      have e : ∀ i j : Fin 3, ∫ e, pays (As i j) (Bs i j) (Cs i j) f e = ∫ e, pays (As j i) (Bs j i) (Cs j i) f e := fun i j => by
        rw [(qs i j hf).2, (qs j i hf).2]
        refine integral_congr_ae (ae_of_all _ fun e => ?_)
        by_cases he : e 0 ∈ T
        · simp only [sy i j e he]
        · simp only [bump_zero hf he, mul_zero]
      simp only [p7, p8, p9, zero_mul, Finset.sum_const_zero, zero_add] at y
      rw [dbl (fun l n => ∫ e, pays (As l n) (Bs l n) (Cs l n) f e) i j] at y
      have e1 := e i j
      linarith
  · rintro ⟨z1, z2, z3⟩ H hs hH
    rw [tot hH, (pays_iff hA hB hC hT).2 z1 _ (hH 0 0)]
    simp only [(pays_iff (hA0 _) (hB0 _) (hC0 _) hT).2 (z2 _) _ (hH 0 _), (pays_iff (hAs _ _) (hBs _ _) (hCs _ _) hT).2 (z3 _ _) _ (hH _ _), Finset.sum_const_zero, add_zero]
end

/-! ### the wave's ten parts -/
section
variable (w : Law) (a : ℝ → ℝ) (γ : Event → Fin 3 → Fin 3 → ℝ)
/-- the divergence of the wave -/
noncomputable def dg (i : Fin 3) (z : Event) : ℝ := ∑ l : Fin 3, D l.succ (fun z => γ z l i) z
noncomputable def h00 (c : Fin 3) (z : Event) : ℝ := kp w / 2 * (a (z 0) * dg γ c z)
noncomputable def x0 (i : Fin 3) (z : Event) : ℝ := -(kp w * (1 + 6 * w.lam)) * (deriv a (z 0) * dg γ i z)
noncomputable def z0 (i l : Fin 3) (z : Event) : ℝ := -kp w * (a (z 0) * D 0 (fun z => γ z l i) z) + -(kp w * (1 + 6 * w.lam)) * (deriv a (z 0) * γ z l i)
noncomputable def xs (i j : Fin 3) (z : Event) : ℝ := kp w * ((1 + 3 * w.lam) * (deriv a (z 0) * D 0 (fun z => γ z i j) z) + w.Lam * (a (z 0) * γ z i j) - (1 + 3 * w.lam / 2) * (deriv a (z 0) ^ 2 * (a (z 0))⁻¹ * γ z i j))
noncomputable def ys (i j : Fin 3) (z : Event) : ℝ := kp w / 2 * (a (z 0) * D 0 (fun z => γ z i j) z) + kp w * (2 + 3 * w.lam) * (deriv a (z 0) * γ z i j)
noncomputable def zs (i j l : Fin 3) (z : Event) : ℝ :=
  kp w / 2 * ((a (z 0))⁻¹ * (D i.succ (fun z => γ z l j) z + D j.succ (fun z => γ z l i) z - D l.succ (fun z => γ z i j) z - if i = j then dg γ l z else 0))
end

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {G : Ripple k} {γ : Event → Fin 3 → Fin 3 → ℝ} (h : Set1 w M m st T a nu mu G) (hγ : Bent T γ)
include h hγ

omit h in
lemma dg_cd {e : Event} (he : e 0 ∈ T) (i : Fin 3) : ContDiffAt ℝ ∞ (dg γ i) e := by
  unfold dg; exact ContDiffAt.sum fun l _ => cd_D (hγ.smooth l i e he) _

lemma wsm : (∀ c, On T (h00 w a γ c)) ∧ (∀ i, On T (x0 w a γ i)) ∧ (∀ i l, On T (z0 w a γ i l)) ∧ (∀ i j, On T (xs w a γ i j)) ∧ (∀ i j, On T (ys w a γ i j)) ∧ ∀ i j l, On T (zs w a γ i j l) := by
  have g := fun (e : Event) (he : e 0 ∈ T) i j => hγ.smooth i j e he
  have d := fun (e : Event) (he : e 0 ∈ T) i => dg_cd hγ he i
  refine ⟨fun c e he => ?_, fun i e he => ?_, fun i l e he => ?_, fun i j e he => ?_, fun i j e he => ?_, fun i j l e he => ?_⟩
  all_goals have s := sm h he; refine ContDiffAt.of_le (n := ∞) ?_ (by simp)
  · exact contDiffAt_const.mul (s.ca.mul (d e he c))
  · exact contDiffAt_const.mul (s.cp.mul (d e he i))
  · exact (contDiffAt_const.mul (s.ca.mul (cd_D (g e he l i) 0))).add (contDiffAt_const.mul (s.cp.mul (g e he l i)))
  · exact contDiffAt_const.mul (((contDiffAt_const.mul (s.cp.mul (cd_D (g e he i j) 0))).add (contDiffAt_const.mul (s.ca.mul (g e he i j)))).sub (contDiffAt_const.mul (((s.cp.pow 2).mul s.ci).mul (g e he i j))))
  · exact (contDiffAt_const.mul (s.ca.mul (cd_D (g e he i j) 0))).add (contDiffAt_const.mul (s.cp.mul (g e he i j)))
  · refine contDiffAt_const.mul (s.ci.mul ((((cd_D (g e he l j) _).add (cd_D (g e he l i) _)).sub (cd_D (g e he i j) _)).sub ?_))
    split_ifs
    · exact d e he l
    · exact contDiffAt_const

lemma ten_w {H : Event → Tab} {e : Event} (he : e 0 ∈ T) : gravW (a (e 0)) (deriv a (e 0)) (g4 γ e) (d4 γ e) (H e) (slopes H e) w.lam w.Lam / (16 * Real.pi * w.c.G) =
    tally (fun _ => 0) (fun _ => 0) (h00 w a γ) (x0 w a γ) (fun _ _ => 0) (z0 w a γ) (xs w a γ) (ys w a γ) (zs w a γ) H e := by
  have p := h.pa _ he
  have fl := hγ.flat h.op he
  have g : ∀ i j : Fin 3, g4 γ e i.succ j.succ = γ e i j := fun _ _ => rfl
  have d : ∀ (c : Fin 4) (i j : Fin 3), d4 γ e c i.succ j.succ = D c (fun z => γ z i j) e := fun _ _ _ => rfl
  have gs : ∀ i j : Fin 3, γ e i j = γ e j i := hγ.symm e he
  have ds : ∀ (c : Fin 4) (i j : Fin 3), D c (fun z => γ z i j) e = D c (fun z => γ z j i) e := fun c i j => fl.ds c i.succ j.succ
  have K : ∀ (c i j : Fin 4), slopes H e c i j = D c (fun z => H z i j) e := fun _ _ _ => rfl
  simp only [tally, pays, gravW, lagW, thW, gH, dv, h00, x0, z0, xs, ys, zs, dg, g, d, K, kp]
  simp only [Fin.sum_univ_three]
  rw [ds _ 1 0, ds _ 2 0, ds _ 2 1, gs 1 0, gs 2 0, gs 2 1]
  simp only [ds _ 1 0, ds _ 2 0, ds _ 2 1, gs 2 0, gs 2 1]
  simp
  field_simp; ring
end
end LCC5
