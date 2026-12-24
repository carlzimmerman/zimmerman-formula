import LCC6_Alter
import LCC6_N4
/-! The fourth altered statement proved false: two streams of matter set apart from one another, the one to the crests and the other to the troughs. Nothing pulls, for the sum of the matter stays as it was;
the action allows it, and it is neither a gravity wave nor a name. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2
open LCC3 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5
open LCC4 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5
open LCC5 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5

abbrev I2 : Fin 2 → ℝ := fun _ => 1
noncomputable def pv (s : Fin 2 → ℝ) (j : Fin 2) (e : Event) : Space := (s j * Real.cos (phase q1 e)) • q1
noncomputable def pr (s : Fin 2 → ℝ) : Small 2 := bare (fun _ => 0) (pv s)

lemma pv_i (s : Fin 2 → ℝ) (j : Fin 2) (i : Fin 3) : (fun e => pv s j e i) = fun e => s j * q1 i * Real.cos (phase q1 e) := by
  funext e; unfold pv; rw [PiLp.smul_apply, smul_eq_mul]; ring
lemma pv_D (s : Fin 2 → ℝ) (j : Fin 2) (i : Fin 3) (c : Fin 4) (e : Event) : D c (fun e => pv s j e i) e = s j * q1 i * -(qs q1 c * Real.sin (phase q1 e)) := by
  rw [pv_i]; exact ((cosD (q := q1) c e).cmul _).v
lemma pv_div (s : Fin 2 → ℝ) (j : Fin 2) (e : Event) : div (pv s j) e = -(s j * Real.sin (phase q1 e)) := by
  have a0 : q1 0 = 1 := by simp [q1]
  have a1 : q1 1 = 0 := by simp [q1]
  have a2 : q1 2 = 0 := by simp [q1]
  unfold div
  have c : ∀ i : Fin 3, D i.succ (fun e => pv s j e i) e = s j * q1 i * -(q1 i * Real.sin (phase q1 e)) := fun i => by rw [pv_D, qsi]
  simp only [c, Fin.sum_univ_three, a0, a1, a2]; ring
lemma pr_kept (s : Fin 2 → ℝ) (T : Set ℝ) : Kept T (pr s) := by
  refine bare_kept (fun _ _ _ _ => rfl) (fun _ _ _ _ => contDiffAt_const) (fun j e _ => ?_) fun I _ _ => ⟨|s 0| + |s 1|, fun j e _ => ?_⟩
  · exact (contDiffAt_const.mul (Real.contDiff_cos.contDiffAt.comp e (ph_cd q1).contDiffAt)).smul contDiffAt_const
  · unfold pv; rw [norm_smul, q1_norm, mul_one, Real.norm_eq_abs, abs_mul]
    have c := Real.abs_cos_le_one (phase q1 e)
    have b0 := abs_nonneg (s 0)
    have b1 := abs_nonneg (s 1)
    fin_cases j
    · change |s 0| * _ ≤ _; nlinarith
    · change |s 1| * _ ≤ _; nlinarith
lemma pr_one (s : Fin 2 → ℝ) (T : Set ℝ) : One q1 T (pr s) :=
  bare_one (fun _ _ => beat0 _ _) fun j i => ⟨fun _ => s j * q1 i, fun _ => 0, fun e _ => by rw [zero_mul, add_zero]; exact congrFun (pv_i s j i) e⟩

lemma canc {T : Opens ℝ} (c : ℝ) (x y : S T) : c • (x * y) + c • (x * -y) = 0 := S.ext' fun e he => by simp only [map_add, map_smul, map_mul, map_neg, map_zero, smul_eq_mul]; ring

lemma pr_allows {T : Opens ℝ} {a nu mu : ℝ → ℝ} (hh : Home one0 I2 I2 I2 (T : Set ℝ) a nu mu) (s : Fin 2 → ℝ) (hs : s 0 + s 1 = 0) : Allows one0 (spread I2 I2 I2) (T : Set ℝ) (lay (cosmos 2 a nu mu) (pr s)) := by
  have hR := pr_kept s (T : Set ℝ)
  have r1 : (rip' hh hR).tk = 0 := S.ext' fun e he => by rw [v_tk, map_zero]; change -(0 : ℝ) / 2 = 0; norm_num
  have r2 : ∀ i, (rip' hh hR).dr i = 0 := fun i => S.ext' fun e he => by rw [v_dr, map_zero]; rfl
  have s0 : ∀ e : Event, swell a (pr s) e = 0 := fun e => by
    have z : ∀ i : Fin 3, (pr s).h e i.succ i.succ = 0 := fun i => rfl
    unfold swell; simp only [z, Finset.sum_const_zero, zero_div]
  have r3 : (rip' hh hR).sw = 0 := S.ext' fun e he => by rw [v_sw, map_zero]; exact s0 e
  have r4 : ∀ i j, (rip' hh hR).sk i j = 0 := fun i j => S.ext' fun e he => by
    rw [v_sk, map_zero]; unfold skew; rw [s0]
    change (0 : ℝ) / _ - (if i = j then 2 * 0 else 0) = 0; simp
  have r2' : dv (rip' hh hR).dr = 0 := by unfold dv; simp only [r2, map_zero, Finset.sum_const_zero]
  have r5 : ∀ i, (rip' hh hR).cb i = 0 := fun i => by unfold Rip.cb dv; simp only [r4, map_zero, Finset.sum_const_zero]
  have r5' : dv (rip' hh hR).cb = 0 := by unfold dv; simp only [r5, map_zero, Finset.sum_const_zero]
  have r6 : ∀ i, (rip' hh hR).hl (sky hh) i = 0 := fun i => by unfold Rip.hl; rw [r2, map_zero, mul_zero, add_zero]
  have r6' : dv ((rip' hh hR).hl (sky hh)) = 0 := by unfold dv; simp only [r6, map_zero, Finset.sum_const_zero]
  have r7 : (rip' hh hR).sp (sky hh) = 0 := by unfold Rip.sp; rw [r2', r3, r1]; simp
  have r8 : ∀ j i, (rip' hh hR).fl (sky hh) j i = 0 := fun j i => by
    unfold Rip.fl; rw [r2]
    have : d 0 ((rip' hh hR).v j i) = 0 := S.ext' fun e he => by
      rw [map_zero]; refine (ev_slope (G := fun z => (pr s).v j z i) (fun _ _ => rfl) 0 e he).trans ?_
      refine (pv_D s j i 0 e).trans ?_; rw [qs0]; ring
    rw [this]; simp
  have r9 : dv ((rip' hh hR).v 0) + dv ((rip' hh hR).v 1) = 0 := S.ext' fun e he => by
    rw [map_add, v_v, v_v, map_zero]
    have p0 : div ((pr s).v 0) e = _ := pv_div s 0 e
    have p1 : div ((pr s).v 1) e = _ := pv_div s 1 e
    rw [p0, p1]; linear_combination -Real.sin (phase q1 e) * hs
  have hv : dv ((rip' hh hR).v 1) = -dv ((rip' hh hR).v 0) := eq_neg_of_add_eq_zero_right r9
  have zz : ∀ c : Fin 4, ∀ e : Event, D c (fun _ : Event => (0 : ℝ)) e = 0 := fun c e => by simp [D]
  have n0 : (rip' hh hR).n = 0 := S.ext' fun e he => by rw [map_zero]; rfl
  have m0 : (rip' hh hR).m = 0 := S.ext' fun e he => by rw [map_zero]; rfl
  have P0 : dv (rip' hh hR).P = 0 := S.ext' fun e he => by rw [map_zero]; exact (ev_dive (G := fun _ _ => (0 : ℝ)) (fun _ _ _ => rfl) e he).trans (Finset.sum_eq_zero fun i _ => zz _ e)
  have Q0 : dv (rip' hh hR).Q = 0 := S.ext' fun e he => by rw [map_zero]; exact (ev_dive (G := fun _ _ => (0 : ℝ)) (fun _ _ _ => rfl) e he).trans (Finset.sum_eq_zero fun i _ => zz _ e)
  have Z0 : dv (rip' hh hR).Z = 0 := S.ext' fun e he => by rw [map_zero]; exact (ev_dive (G := fun _ _ => (0 : ℝ)) (fun _ _ _ => rfl) e he).trans (Finset.sum_eq_zero fun i _ => zz _ e)
  have X0 : dv (rip' hh hR).X = 0 := S.ext' fun e he => by rw [map_zero]; exact (ev_dive (G := fun _ _ => (0 : ℝ)) (fun _ _ _ => rfl) e he).trans (Finset.sum_eq_zero fun i _ => zz _ e)
  have g1 : (sky hh).g 1 = (sky hh).g 0 := rfl
  have c1 : (sky hh).c 1 = (sky hh).c 0 := rfl
  have c1' : (sky hh).c' 1 = (sky hh).c' 0 := rfl
  have L : lp' (0 : S T) = 0 := map_zero _
  have E : (rip' hh hR).Eqs (sky hh) := by
    refine ⟨?_, fun i => ?_, fun i j => ?_, fun j i => ?_, fun i => ⟨?_, ?_⟩, ⟨Z0, X0⟩, ?_, ?_⟩
    · rw [r3, r2', r5', r1, L, Fin.sum_univ_two, hv, g1]; simp; exact canc _ _ _
    · simp only [r8]; rw [r7, r2, r2', r5, L]; simp
    · unfold Rip.spc Rip.bk Rip.ch
      rw [r4, r5, r5, r6, r6, r6', r5', r7, r1, r3, zero_add, L]; simp
    · rw [r8, r1]; simp
    · rw [n0, map_zero]
    · rw [m0, map_zero]
    · rw [P0, n0, r3, Fin.sum_univ_two, Fin.sum_univ_two, hv, c1]; simp; exact (canc _ _ _).symm
    · rw [Q0, m0, r3, Fin.sum_univ_two, Fin.sum_univ_two, hv, c1']; simp; exact (canc _ _ _).symm
  exact (n1 2 one0 I2 I2 I2 _ _ _ _ (pr s) hh hR).2 ((eqs_iff hh hR fun _ _ => ⟨rfl, rfl⟩).2 E)

theorem not_f4 : ¬ F4 := fun hF => by
  have hA : 0 < ∑ j, I2 j := by simp [I2]
  have H := matter_home (w := one0) (M := I2) (m := I2) (f := I2) continuous_const one0_k rfl (fun _ => one_pos) hA
  let T : Opens ℝ := ⟨Ioi 0, isOpen_Ioi⟩
  have hh : Home one0 I2 I2 I2 (T : Set ℝ) _ _ _ := H
  let s : Fin 2 → ℝ := ![1, -1]
  have K := pr_kept s (T : Set ℝ)
  have K0 := pr_kept (fun _ => 0) (T : Set ℝ)
  have z : (0 : ℝ) < 1 := one_pos
  obtain ⟨xi, ze, gam, f, C, -, -, l, O⟩ := hF 2 one0 I2 I2 I2 T _ _ _ q1 (pr s) (pr fun _ => 0) 1 hh isPreconnected_Ioi two_pos q1_ne K K0 (pr_one _ _) (pr_one _ _)
    (pr_allows hh s (by simp [s])) (pr_allows hh _ (by simp)) (mem_Ioi.2 z) (fun h => absurd h one_ne_zero)
  let e : Event := Fin.cons 1 fun i => if i = 0 then Real.pi / 2 else 0
  have he : e 0 ∈ (T : Set ℝ) := z
  have ph : phase q1 e = Real.pi / 2 := by simp [phase, e, q1]
  have x0 := O.sheet e he 0
  have x1 := O.sheet e he 1
  have dl : ∀ j : Fin 2, div ((less (pr s) (pr fun _ => 0)).v j) e = -s j := fun j => by
    have eq : (less (pr s) (pr fun _ => 0)).v j = pv s j := by funext e; change pv s j e - pv (fun _ => 0) j e = _; simp [pv]
    rw [eq, pv_div, ph, Real.sin_pi_div_two, mul_one]
  rw [dl] at x0 x1
  have t : s 0 = 1 := rfl
  have t' : s 1 = -1 := rfl
  rw [t] at x0; rw [t'] at x1
  linarith
end LCC6
