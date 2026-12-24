import LCC6_Soft
import LCC4_All
import LCC5_Dues
/-! The shift's part of the second change, sorted by the ten parts of the metric and integrated by parts. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC6
open LCC1 LCC2 LCC3 LCC4 LCC5

section
variable {k : ℕ} (w : Law) (a : ℝ → ℝ) (R : Small k)
/-- what the shift alone gives in gravity's part -/
noncomputable def gravS' (H : Tab) (K : Slopes) (e : Event) : ℝ :=
  gravRS w.lam w.Lam (a (e 0)) (deriv a (e 0)) 0 0 (fun j => R.h e 0 j) (fun _ => 0) (fun _ => 0) (fun c j => D c (fun z => R.h z 0 j) e) H K / (16 * Real.pi * w.c.G)

noncomputable def sa00 (z : Event) : ℝ := kp w * (1 / 2 + 3 * w.lam) * (deriv a (z 0) * dive (drag R) z)
noncomputable def sb00 (z : Event) : ℝ := -(kp w / 2) * (a (z 0) * dive (drag R) z)
noncomputable def sc00 (i : Fin 3) (z : Event) : ℝ := kp w * (1 / 2 * (a (z 0) * D 0 (drag R i) z) - deriv a (z 0) * drag R i z)
noncomputable def sa0 (i : Fin 3) (z : Event) : ℝ := kp w * (-(2 * w.Lam) * (a (z 0) * drag R i z) + (6 + 9 * w.lam) * (deriv a (z 0) ^ 2 * (a (z 0))⁻¹ * drag R i z))
noncomputable def sc0 (i l : Fin 3) (z : Event) : ℝ := kp w * ((a (z 0))⁻¹ * (D l.succ (drag R i) z - D i.succ (drag R l) z)) - if l = i then kp w * (2 * w.lam) * ((a (z 0))⁻¹ * dive (drag R) z) else 0
noncomputable def sas (i j : Fin 3) (z : Event) : ℝ := kp w * (1 - 6 * w.lam) / 2 * (deriv a (z 0) / a (z 0) ^ 2 * (D i.succ (drag R j) z + D j.succ (drag R i) z)) + if i = j then -(kp w * (1 / 2 - w.lam)) * (deriv a (z 0) / a (z 0) ^ 2 * dive (drag R) z) else 0
noncomputable def sbs (i j : Fin 3) (z : Event) : ℝ := -(kp w / 2) * ((a (z 0))⁻¹ * (D i.succ (drag R j) z + D j.succ (drag R i) z)) + if i = j then kp w * (1 / 2 + w.lam) * ((a (z 0))⁻¹ * dive (drag R) z) else 0
noncomputable def sy (l : Fin 3) (z : Event) : ℝ := kp w / 2 * ((a (z 0))⁻¹ * D 0 (drag R l) z) + kp w * (1 + 3 * w.lam) * (deriv a (z 0) / a (z 0) ^ 2 * drag R l z)
noncomputable def sw (l : Fin 3) (z : Event) : ℝ := kp w / 2 * (1 + 6 * w.lam) * (deriv a (z 0) / a (z 0) ^ 2 * drag R l z)
noncomputable def scs (i j l : Fin 3) (z : Event) : ℝ := (if i = j then sy w a R l z else 0) - ((if l = i then sw w a R j z else 0) + if l = j then sw w a R i z else 0)
end

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {R : Small k} (h : Set1 w M m st T a nu mu (core a R)) (hR : Kept T R)
include h hR

omit h in
lemma drag_cd {e : Event} (he : e 0 ∈ T) (i : Fin 3) : ContDiffAt ℝ ∞ (drag R i) e := hR.h 0 i.succ e he
omit h in
lemma divd_cd {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (dive (drag R)) e := by
  unfold dive; exact ContDiffAt.sum fun l _ => cd_D (drag_cd hR he l) _

lemma ssm : On T (sa00 w a R) ∧ On T (sb00 w a R) ∧ (∀ i, On T (sc00 w a R i)) ∧ (∀ i, On T (sa0 w a R i)) ∧ (∀ i l, On T (sc0 w a R i l)) ∧ (∀ i j, On T (sas w a R i j)) ∧ (∀ i j, On T (sbs w a R i j)) ∧ ∀ i j l, On T (scs w a R i j l) := by
  have d := fun (e : Event) (he : e 0 ∈ T) i => drag_cd hR he i
  have v := fun (e : Event) (he : e 0 ∈ T) => divd_cd hR he
  have y1 : ∀ l e, e 0 ∈ T → ContDiffAt ℝ ∞ (sy w a R l) e := fun l e he => by
    have s := sm h he
    exact (contDiffAt_const.mul (s.ci.mul (cd_D (d e he l) 0))).add (contDiffAt_const.mul (s.cq.mul (d e he l)))
  have w1 : ∀ l e, e 0 ∈ T → ContDiffAt ℝ ∞ (sw w a R l) e := fun l e he => by
    have s := sm h he
    exact contDiffAt_const.mul (s.cq.mul (d e he l))
  refine ⟨fun e he => ?_, fun e he => ?_, fun i e he => ?_, fun i e he => ?_, fun i l e he => ?_, fun i j e he => ?_, fun i j e he => ?_, fun i j l e he => ?_⟩
  all_goals have s := sm h he; refine ContDiffAt.of_le (n := ∞) ?_ (by simp)
  · exact contDiffAt_const.mul (s.cp.mul (v e he))
  · exact contDiffAt_const.mul (s.ca.mul (v e he))
  · exact contDiffAt_const.mul ((contDiffAt_const.mul (s.ca.mul (cd_D (d e he i) 0))).sub (s.cp.mul (d e he i)))
  · exact contDiffAt_const.mul ((contDiffAt_const.mul (s.ca.mul (d e he i))).add (contDiffAt_const.mul (((s.cp.pow 2).mul s.ci).mul (d e he i))))
  · refine (contDiffAt_const.mul (s.ci.mul ((cd_D (d e he i) _).sub (cd_D (d e he l) _)))).sub ?_
    split_ifs
    · exact contDiffAt_const.mul (s.ci.mul (v e he))
    · exact contDiffAt_const
  · refine (contDiffAt_const.mul (s.cq.mul ((cd_D (d e he j) _).add (cd_D (d e he i) _)))).add ?_
    split_ifs
    · exact contDiffAt_const.mul (s.cq.mul (v e he))
    · exact contDiffAt_const
  · refine (contDiffAt_const.mul (s.ci.mul ((cd_D (d e he j) _).add (cd_D (d e he i) _)))).add ?_
    split_ifs
    · exact contDiffAt_const.mul (s.ci.mul (v e he))
    · exact contDiffAt_const
  · refine ContDiffAt.sub ?_ (ContDiffAt.add ?_ ?_)
    all_goals split_ifs
    · exact y1 l e he
    · exact contDiffAt_const
    · exact w1 j e he
    · exact contDiffAt_const
    · exact w1 i e he
    · exact contDiffAt_const

omit hR in
set_option maxHeartbeats 2000000 in
lemma ten_s {H : Event → Tab} (hs : ∀ e, (H e).IsSymm) {e : Event} (he : e 0 ∈ T) : gravS' w a R (H e) (slopes H e) e =
    tally (sa00 w a R) (sb00 w a R) (sc00 w a R) (sa0 w a R) (fun _ _ => 0) (sc0 w a R) (sas w a R) (sbs w a R) (scs w a R) H e := by
  have p := h.pa _ he
  have hH : ∀ z i j, H z i j = H z j i := fun z i j => (hs z).apply j i
  have hK : ∀ c i j, D c (fun z => H z i j) e = D c (fun z => H z j i) e := fun c i j => by congr 1; funext z; exact hH z i j
  have K : ∀ (c i j : Fin 4), slopes H e c i j = D c (fun z => H z i j) e := fun _ _ _ => rfl
  have dr1 : ∀ c, D c (fun z => R.h z 0 1) e = D c (drag R 0) e := fun _ => rfl
  have dr2 : ∀ c, D c (fun z => R.h z 0 2) e = D c (drag R 1) e := fun _ => rfl
  have dr3 : ∀ c, D c (fun z => R.h z 0 3) e = D c (drag R 2) e := fun _ => rfl
  have d1 : R.h e 0 1 = drag R 0 e := rfl
  have d2 : R.h e 0 2 = drag R 1 e := rfl
  have d3 : R.h e 0 3 = drag R 2 e := rfl
  simp only [gravS', tally, pays, gravRS, sa00, sb00, sc00, sa0, sc0, sas, sbs, sy, sw, scs, dive, K, kp, dr1, dr2, dr3, d1, d2, d3]
  simp only [Fin.sum_univ_three, s1, s2, s3]
  simp only [hH e 2 1, hH e 3 1, hH e 3 2, hK _ 2 1, hK _ 3 1, hK _ 3 2]
  simp only [ite_true, show ((0 : Fin 3) = 1) = False by decide, show ((0 : Fin 3) = 2) = False by decide, show ((1 : Fin 3) = 0) = False by decide, show ((1 : Fin 3) = 2) = False by decide, show ((2 : Fin 3) = 0) = False by decide,
    show ((2 : Fin 3) = 1) = False by decide, ite_false]
  have g := w.c.hG
  field_simp
  ring

/-! ### by parts -/

lemma divd_t {e : Event} (he : e 0 ∈ T) (c : Fin 4) : D c (dive (drag R)) e = ∑ l : Fin 3, D l.succ (D c (drag R l)) e := by
  have : D c (dive (drag R)) e = _ := (HasD.sum Finset.univ fun l : Fin 3 => HasD.of (c := c) (cd_D (drag_cd hR he l) l.succ)).v
  rw [this]; exact Finset.sum_congr rfl fun l _ => D_comm (drag_cd hR he l) _ _

lemma due00s {e : Event} (he : e 0 ∈ T) : due (sa00 w a R) (sb00 w a R) (sc00 w a R) e = kp w * (2 + 3 * w.lam) * (deriv a (e 0) * dive (drag R) e) := by
  obtain ⟨t1, t2, -⟩ := clocks h he
  have e1 : D 0 (sb00 w a R) e = _ := (((HasD.of (c := 0) (divd_cd hR he)).tm t1).cmul (-(kp w / 2))).v
  have e2 : ∀ i : Fin 3, D i.succ (sc00 w a R i) e = _ := fun i => ((((HasD.of (c := i.succ) (cd_D (drag_cd hR he i) 0)).tm t1).cmul (1 / 2)).sub ((HasD.of (c := i.succ) (drag_cd hR he i)).tm t2)).cmul (kp w) |>.v
  unfold due
  rw [e1, divd_t h hR he]
  simp only [e2, sa00, dive, Fin.succ_ne_zero, ite_false, ite_true, zero_mul, zero_add, Fin.sum_univ_three]; ring

/-- the slope along i of the shift's divergence, once more in the other order -/
lemma lapd {e : Event} (he : e 0 ∈ T) (i : Fin 3) : ∑ l : Fin 3, D l.succ (D i.succ (drag R l)) e = D i.succ (dive (drag R)) e := (divd_t h hR he i.succ).symm

lemma due0s {e : Event} (he : e 0 ∈ T) (i : Fin 3) : due (sa0 w a R i) (fun _ => 0) (sc0 w a R i) e =
    -(2 * kp w * a (e 0)) * (-(w.lam * (D i.succ (dive (drag R)) e / a (e 0) ^ 2)) + (lap (drag R i) e - D i.succ (dive (drag R)) e) / (2 * a (e 0) ^ 2) - 8 * Real.pi * w.c.G * (∑ j, M j) * drag R i e / a (e 0) ^ 3) := by
  have p := h.pa _ he
  have g := w.c.hG
  obtain ⟨g1, -⟩ := ground h he
  obtain ⟨t1, t2, t3, -⟩ := clocks h he
  have e2 : ∀ l : Fin 3, D l.succ (sc0 w a R i l) e = kp w * ((a (e 0))⁻¹ * (D l.succ (D l.succ (drag R i)) e - D l.succ (D i.succ (drag R l)) e)) - if l = i then kp w * (2 * w.lam) * ((a (e 0))⁻¹ * D l.succ (dive (drag R)) e) else 0 := fun l => by
    have q := (((((HasD.of (c := l.succ) (cd_D (drag_cd hR he i) l.succ)).sub (HasD.of (c := l.succ) (cd_D (drag_cd hR he l) i.succ))).tm t3).cmul (kp w)).sub
      (HasD.ite (l = i) (((HasD.of (c := l.succ) (divd_cd hR he)).tm t3).cmul (kp w * (2 * w.lam))) (HasD.const 0))).v
    simp only [Fin.succ_ne_zero, ite_false, zero_mul, zero_add] at q
    exact q
  have e3 := lapd h hR he i
  unfold due
  rw [D0' 0 e]
  simp only [e2, Finset.sum_sub_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true, ← Finset.mul_sum, e3]
  change sa0 w a R i e - 0 - (kp w * ((a (e 0))⁻¹ * (lap (drag R i) e - D i.succ (dive (drag R)) e)) - kp w * (2 * w.lam) * ((a (e 0))⁻¹ * D i.succ (dive (drag R)) e)) = _
  simp only [sa0]
  rw [g1]
  field_simp; ring

/-- the shift's ripple of theta -/
noncomputable def spinS (w : Law) (a : ℝ → ℝ) (R : Small k) (z : Event) : ℝ := -w.lam * ((a (z 0) ^ 2)⁻¹ * dive (drag R) z)

lemma spinS_t {e : Event} (he : e 0 ∈ T) : D 0 (spinS w a R) e = -w.lam * (-(2 * deriv a (e 0) / a (e 0) ^ 3) * dive (drag R) e + (a (e 0) ^ 2)⁻¹ * D 0 (dive (drag R)) e) := by
  obtain ⟨-, -, -, -, -, t6⟩ := clocks h he
  have q : D 0 (spinS w a R) e = _ := (((HasD.of (c := 0) (divd_cd hR he)).tm t6).cmul (-w.lam)).v
  rw [q]; simp only [ite_true]

lemma haul_D {e : Event} (he : e 0 ∈ T) (i j : Fin 3) : D i.succ (haul a R j) e = D i.succ (D 0 (drag R j)) e + hub a (e 0) * D i.succ (drag R j) e := by
  obtain ⟨-, -, -, -, t5, -⟩ := clocks h he
  have q : D i.succ (haul a R j) e = _ := ((HasD.of (c := i.succ) (cd_D (drag_cd hR he j) 0)).add ((HasD.of (c := i.succ) (drag_cd hR he j)).tm t5)).v
  rw [q]; simp only [Fin.succ_ne_zero, ite_false, zero_mul, zero_add]

lemma duess {e : Event} (he : e 0 ∈ T) (i j : Fin 3) : due (sas w a R i j) (sbs w a R i j) (scs w a R i j) e =
    kp w / a (e 0) * ((D i.succ (haul a R j) e + D j.succ (haul a R i) e) / 2 + if i = j then a (e 0) ^ 2 * (D 0 (spinS w a R) e + 3 * hub a (e 0) * spinS w a R e) - dive (haul a R) e else 0) := by
  have p := h.pa _ he
  obtain ⟨t1, t2, t3, t4, -⟩ := clocks h he
  have c := fun i => drag_cd hR he i
  have ey : ∀ l : Fin 3, D l.succ (sy w a R l) e = kp w / 2 * ((a (e 0))⁻¹ * D l.succ (D 0 (drag R l)) e) + kp w * (1 + 3 * w.lam) * (deriv a (e 0) / a (e 0) ^ 2 * D l.succ (drag R l) e) := fun l => by
    have q : D l.succ (sy w a R l) e = _ := ((((HasD.of (c := l.succ) (cd_D (c l) 0)).tm t3).cmul (kp w / 2)).add (((HasD.of (c := l.succ) (c l)).tm t4).cmul (kp w * (1 + 3 * w.lam)))).v
    rw [q]; simp only [Fin.succ_ne_zero, ite_false, zero_mul, zero_add]
  have ew : ∀ l n : Fin 3, D n.succ (sw w a R l) e = kp w / 2 * (1 + 6 * w.lam) * (deriv a (e 0) / a (e 0) ^ 2 * D n.succ (drag R l) e) := fun l n => by
    have q : D n.succ (sw w a R l) e = _ := (((HasD.of (c := n.succ) (c l)).tm t4).cmul (kp w / 2 * (1 + 6 * w.lam))).v
    rw [q]; simp only [Fin.succ_ne_zero, ite_false, zero_mul, zero_add]
  have sm' : ∀ l, ContDiffAt ℝ ∞ (sy w a R l) e ∧ ContDiffAt ℝ ∞ (sw w a R l) e := fun l => by
    have s := sm h he
    exact ⟨(contDiffAt_const.mul (s.ci.mul (cd_D (c l) 0))).add (contDiffAt_const.mul (s.cq.mul (c l))), contDiffAt_const.mul (s.cq.mul (c l))⟩
  have e2 : ∀ l : Fin 3, D l.succ (scs w a R i j l) e = (if i = j then D l.succ (sy w a R l) e else 0) - ((if l = i then D l.succ (sw w a R j) e else 0) + if l = j then D l.succ (sw w a R i) e else 0) := fun l =>
    ((HasD.ite (i = j) (HasD.of (sm' l).1) (HasD.const 0)).sub ((HasD.ite (l = i) (HasD.of (sm' j).2) (HasD.const 0)).add (HasD.ite (l = j) (HasD.of (sm' i).2) (HasD.const 0)))).v
  have e1 : D 0 (sbs w a R i j) e = _ := ((((HasD.of (c := 0) (cd_D (c j) i.succ)).add (HasD.of (c := 0) (cd_D (c i) j.succ))).tm t3).cmul (-(kp w / 2))).add
    (HasD.ite (i = j) (((HasD.of (c := 0) (divd_cd hR he)).tm t3).cmul (kp w * (1 / 2 + w.lam))) (HasD.const 0)) |>.v
  unfold due
  rw [e1]
  simp only [e2, Finset.sum_sub_distrib, Finset.sum_add_distrib, Finset.sum_ite_eq', Finset.mem_univ, ite_true, ew, ey]
  rw [spinS_t h hR he]
  simp only [haul_D h hR he, sas, spinS, dive, hub, D_comm (c j) 0 i.succ, D_comm (c i) 0 j.succ]
  rw [show D 0 (dive (drag R)) e = _ from divd_t h hR he 0]
  by_cases q : i = j
  · subst q
    simp only [ite_true, Fin.sum_univ_three, haul_D h hR he, hub]
    field_simp; ring
  · simp only [q, ite_false, Finset.sum_const_zero]
    field_simp; ring
end
end LCC6
