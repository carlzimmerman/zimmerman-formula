import LCC4_All
import LCC4_Due
import LCC4_Due0
import LCC4_Space
/-! R1: the action allows a ripple if and only if the equations of small ripples hold. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC4
open LCC1 LCC2 LCC3

theorem r1 : R1 := by
  intro k w M m f T a nu mu G hO hT pa hthr hM hE hG
  have h := set1 hO hT pa hthr hM hE hG
  have g := w.c.hG
  have pi := Real.pi_pos
  have kpos : 0 < kp w := by unfold kp; positivity
  have sD := fun (e : Event) (he : e 0 ∈ T) (i j : Fin 3) => dueS h he i j
  have sy : ∀ i j, ∀ e, e 0 ∈ T → due (as w a nu mu G i j) (bs w a G i j) (cs w a G i j) e = due (as w a nu mu G j i) (bs w a G j i) (cs w a G j i) e := fun i j e he => by
    have s := sm h he
    have n : D 0 (D i.succ (D j.succ G.B)) e = D 0 (D j.succ (D i.succ G.B)) e := D_near (by
      filter_upwards [(slab hO).mem_nhds he] with z hz using D_comm (sm h hz).cB i.succ j.succ) 0
    rw [sD e he, sD e he, slip_DD h he, slip_DD h he, n, D_comm s.cA i.succ j.succ, D_comm s.cB i.succ j.succ, D_comm s.cC i.succ j.succ]
    simp only [eq_comm (a := i) (b := j)]
  have R := rides_iff h
  rw [metric_iff h sy, y_iff h, nu_iff h, kap_iff h, mu_iff h, P_iff h, Q_iff h, Z_iff h, Xi_iff h] at R
  simp only [v_iff h] at R
  refine R.trans ?_
  -- the clock
  have q0 : ∀ e : Event, e 0 ∈ T → (due (a00 w M m f a nu mu G) (b00 w a G) (c00 w M a G) e = 0 ↔ (1 + 3 * w.lam / 2) * hub a (e 0) * (3 * (D 0 G.C e - hub a (e 0) * G.A e) - lap G.B e / a (e 0) ^ 2) - lap G.C e / a (e 0) ^ 2
      = -(4 * Real.pi * w.c.G * (∑ j, M j * (div (G.v j) e + 3 * G.C e)) / a (e 0) ^ 3)) := fun e he => by
    have p := pa _ he
    rw [due00 h he]
    constructor
    · intro z
      have := (mul_eq_zero.1 z).resolve_left (neg_ne_zero.2 (by positivity))
      linarith
    · intro z; rw [mul_eq_zero]; right; linarith
  have q1 : ∀ (i : Fin 3) (e : Event), e 0 ∈ T → (due (a0 w M a G i) (b0 w a G i) (c0 w a G i) e = 0 ↔ D i.succ (turn w.lam a G) e = 8 * Real.pi * w.c.G * (∑ j, M j * (D i.succ G.B e + a (e 0) ^ 2 * D 0 (fun z => G.v j z i) e)) / a (e 0) ^ 3) := fun i e he => by
    have p := pa _ he
    rw [due0 h he]
    constructor
    · intro z
      have := (mul_eq_zero.1 z).resolve_left (neg_ne_zero.2 (by positivity))
      linarith
    · intro z; rw [mul_eq_zero]; right; linarith
  -- the slip and the size
  have q2 : ∀ e : Event, e 0 ∈ T → ((∀ i j, due (as w a nu mu G i j) (bs w a G i j) (cs w a G i j) e = 0) ↔ (∀ i j : Fin 3, D i.succ (D j.succ (slip a G)) e = if i = j then lap (slip a G) e / 3 else 0) ∧ bulk w M a nu mu G e = 2 / 3 * lap (slip a G) e / a (e 0) ^ 2) := fun e he => by
    have p := pa _ he
    simp only [sD e he]
    constructor
    · intro z
      have L : lap (slip a G) e = D (0 : Fin 3).succ (D (0 : Fin 3).succ (slip a G)) e + D (1 : Fin 3).succ (D (1 : Fin 3).succ (slip a G)) e + D (2 : Fin 3).succ (D (2 : Fin 3).succ (slip a G)) e := by unfold lap; rw [Fin.sum_univ_three]
      have B : bulk w M a nu mu G e = 2 / 3 * lap (slip a G) e / a (e 0) ^ 2 := by
        have z0 := z 0 0; have z1 := z 1 1; have z2 := z 2 2
        simp only [ite_true] at z0 z1 z2
        have : kp w * (3 * a (e 0) * bulk w M a nu mu G e - 2 / a (e 0) * lap (slip a G) e) = 0 := by
          linear_combination z0 + z1 + z2 + kp w / a (e 0) * L
        have := (mul_eq_zero.1 this).resolve_left kpos.ne'
        field_simp at this ⊢; linarith
      refine ⟨fun i j => ?_, B⟩
      have y := z i j
      rw [B] at y
      have c : kp w / a (e 0) ≠ 0 := by positivity
      split_ifs at y ⊢ with ij
      · have : kp w / a (e 0) * (D i.succ (D j.succ (slip a G)) e - lap (slip a G) e / 3) = 0 := by rw [← y]; field_simp; ring
        linarith [(mul_eq_zero.1 this).resolve_left c]
      · rw [add_zero] at y; exact (mul_eq_zero.1 y).resolve_left c
    · rintro ⟨z, B⟩ i j
      rw [z i j, B]
      split_ifs
      · field_simp; ring
      · ring
  constructor
  · rintro ⟨⟨z1, z2, z3⟩, z4, z5, z6, z7, z8, z9, z10, z11, z12⟩
    exact { clock := fun e he => (q0 e he).1 (z1 e he), shift := fun e he i => (q1 i e he).1 (z2 i e he)
            shear := fun e he => ((q2 e he).1 fun i j => z3 i j e he).1, size := fun e he => ((q2 e he).1 fun i j => z3 i j e he).2
            bits := fun e he j i => by
              have y := z12 j e he i
              rw [z8 e he i, z9 e he i, mul_zero, add_zero, mul_zero, add_zero] at y
              linarith [(mul_eq_zero.1 y).resolve_left (hM j).ne']
            no_push := fun e he i => ⟨z8 e he i, z9 e he i⟩, even := fun e he i => ⟨z10 e he i, z11 e he i⟩, holds := fun e he => ⟨z5 e he, z7 e he⟩, flux := z4, charge := z6 }
  · intro O
    exact ⟨⟨fun e he => (q0 e he).2 (O.clock e he), fun i e he => (q1 i e he).2 (O.shift e he i), fun i j e he => (q2 e he).2 ⟨O.shear e he, O.size e he⟩ i j⟩, O.flux, fun e he => (O.holds e he).1, O.charge, fun e he => (O.holds e he).2,
      fun e he i => (O.no_push e he i).1, fun e he i => (O.no_push e he i).2, fun e he i => (O.even e he i).1, fun e he i => (O.even e he i).2, fun j e he i => by
        rw [O.bits e he j i, (O.no_push e he i).1, (O.no_push e he i).2]; ring⟩
end LCC4
