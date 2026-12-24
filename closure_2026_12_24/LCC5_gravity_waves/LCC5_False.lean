import LCC5_W3
import LCC5_W4
import LCC5_W5
/-! Altered statements, each proved false. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2
open LCC3 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5
open LCC4 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5

/-- W1 with any other claim X in the place of the wave equation. X sees the law, the rest mass per coordinate volume, the times, the size and the wave -/
def Claim (X : Law → ℝ → Set ℝ → (ℝ → ℝ) → (Event → Fin 3 → Fin 3 → ℝ) → Prop) : Prop :=
  ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (gam : Event → Fin 3 → Fin 3 → ℝ), Home w M m f T a nu mu → Smooth T G → Cross T gam →
  (Rides w (spread M m f) T (cosmos k a nu mu) a G → (Allows w (spread M m f) T (sway (cosmos k a nu mu) a G gam) ↔ X w (∑ j, M j) T a gam)) ∧
  (X w (∑ j, M j) T a gam → (Allows w (spread M m f) T (sway (cosmos k a nu mu) a G gam) ↔ Rides w (spread M m f) T (cosmos k a nu mu) a G))
/-- with the wave equation itself it is W1, word for word -/
lemma claim_w1 : Claim (fun _ _ T a gam => Waves T a gam) ↔ W1 := Iff.rfl

/-- F1. W1 with lam in the speed: speed^2 = 1 + lam -/
def F1 : Prop := Claim fun w _ T a gam => ∀ e, e 0 ∈ T → ∀ i j,
  D 0 (D 0 fun z => gam z i j) e + 3 * hub a (e 0) * D 0 (fun z => gam z i j) e = (1 + w.lam) * lap (fun z => gam z i j) e / a (e 0) ^ 2
/-- F2. W1 with lam in the friction: 3(1 + lam) H -/
def F2 : Prop := Claim fun w _ T a gam => ∀ e, e 0 ∈ T → ∀ i j,
  D 0 (D 0 fun z => gam z i j) e + 3 * (1 + w.lam) * hub a (e 0) * D 0 (fun z => gam z i j) e = lap (fun z => gam z i j) e / a (e 0) ^ 2
/-- F3. W1 with matter weighing on the wave: 4 pi G rho gam added on the left -/
def F3 : Prop := Claim fun w A T a gam => ∀ e, e 0 ∈ T → ∀ i j,
  D 0 (D 0 fun z => gam z i j) e + 3 * hub a (e 0) * D 0 (fun z => gam z i j) e + 4 * Real.pi * w.c.G * (A / a (e 0) ^ 3) * gam e i j = lap (fun z => gam z i j) e / a (e 0) ^ 2
/-- F4. W1 without the condition of divergence 0 -/
def F4 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (gam : Event → Fin 3 → Fin 3 → ℝ), Home w M m f T a nu mu → Smooth T G → Bent T gam →
  (Rides w (spread M m f) T (cosmos k a nu mu) a G → (Allows w (spread M m f) T (sway (cosmos k a nu mu) a G gam) ↔ Waves T a gam)) ∧
  (Waves T a gam → (Allows w (spread M m f) T (sway (cosmos k a nu mu) a G gam) ↔ Rides w (spread M m f) T (cosmos k a nu mu) a G))
/-- F5. W3 (b) with half of light's reach -/
def F5 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (gam : Event → Fin 3 → Fin 3 → ℝ), Home w M m f T a nu mu → Smooth T G → Cross T gam →
    Rides w (spread M m f) T (cosmos k a nu mu) a G → Allows w (spread M m f) T (sway (cosmos k a nu mu) a G gam) →
    ∀ (t0 t1 R : ℝ) (x0 : Space), t0 ≤ t1 → Icc t0 t1 ⊆ T → (∀ e, e 0 = t0 → ‖place e - x0‖ < R → ∀ i j, gam e i j = 0 ∧ D 0 (fun z => gam z i j) e = 0) →
      ∀ e, e 0 = t1 → ‖place e - x0‖ < R - reach a t0 t1 / 2 → ∀ i j, gam e i j = 0

/-! ### a law with lam = 1 and no Lambda, a way to bend, and one wave -/
def one0 : Law := ⟨⟨1, 1, 1, 1, one_pos, one_pos, one_pos, one_pos⟩, fun _ => 1, fun _ => one_pos, 1, 0⟩
lemma one0_k : 0 < 1 + 3 * one0.lam / 2 := by simp [one0]; norm_num
/-- stretched along one side, squeezed along the other -/
def plus : Fin 3 → Fin 3 → ℝ := fun i j => if i = 1 ∧ j = 1 then 1 else if i = 2 ∧ j = 2 then -1 else 0
lemma plus_plain : Plain q1 plus := by
  refine ⟨fun i j => ?_, ?_, fun j => ?_⟩
  · fin_cases i <;> fin_cases j <;> simp [plus]
  · simp [plus, Fin.sum_univ_three]
  · fin_cases j <;> simp [plus, q1]
lemma plus_ne : plus ≠ 0 := fun h => by have := congrFun (congrFun h 1) 1; simp [plus] at this

/-- in a universe of matter with lam = 1, a wave with height 1 and slope 1 at the age 1: what it does there -/
lemma tune : ∃ (T : Set ℝ) (nu mu : ℝ → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ) (e : Event), Home one0 I1 I1 I1 T (grown one0 (∑ j, I1 j)) nu mu ∧ Cross T gam ∧
    Allows one0 (spread I1 I1 I1) T (sway (cosmos 1 (grown one0 (∑ j, I1 j)) nu mu) (grown one0 (∑ j, I1 j)) (calm 1) gam) ∧ e 0 = 1 ∧ (1 : ℝ) ∈ T ∧ gam e 1 1 = 1 ∧ D 0 (fun z => gam z 1 1) e = 1 ∧ lap (fun z => gam z 1 1) e = -1 := by
  have hA : 0 < ∑ j, I1 j := by simp [I1]
  have H := matter_home (w := one0) (M := I1) (m := I1) (f := I1) continuous_const one0_k rfl (fun _ => one_pos) hA
  obtain ⟨r, r0, sub, h, ch, h0, h1, R⟩ := ring_ex (Ioi 0) _ q1 1 1 1 H.op H.smooth H.pos (mem_Ioi.2 one_pos)
  have H' : Home one0 I1 I1 I1 (Ioo (1 - r) (1 + r)) (grown one0 (∑ j, I1 j)) _ _ := ⟨isOpen_Ioo, fun t ht => H.smooth t (sub ht), fun t ht => H.pos t (sub ht), H.thr, H.mass, ex_mono sub H.ex⟩
  have W := w5.1 1 one0 I1 I1 I1 _ _ _ _ q1 plus h H' plus_plain plus_ne ch
  let e : Event := Fin.cons 1 fun _ => 0
  have he : e 0 ∈ Ioo (1 - r) (1 + r) := ⟨by change 1 - r < 1; linarith, by change 1 < 1 + r; linarith⟩
  have ph : phase q1 e = 0 := by simp [phase, e]
  have c : Co (Ioo (1 - r) (1 + r)) q1 h fun e => h (e 0) * Real.cos (phase q1 e) * plus 1 1 := fun e _ => by simp [plus]
  have ch' : Cn (Ioo (1 - r) (1 + r)) h := ch
  refine ⟨_, _, _, _, e, H', W.1, W.2.2 R, rfl, he, ?_, ?_, ?_⟩
  · rw [ph, show e 0 = 1 from rfl, h0]; simp [plus]
  · rw [c.t isOpen_Ioo ch'.sl e he, ph, show e 0 = 1 from rfl, h1]; simp
  · rw [c.lap isOpen_Ioo ch'.sl e he, ph, show e 0 = 1 from rfl]; simp only []; rw [h0, q1_norm]; simp

/-- the true equation at that place -/
lemma tune_true {T : Set ℝ} {nu mu : ℝ → ℝ} {gam : Event → Fin 3 → Fin 3 → ℝ} (H : Home one0 I1 I1 I1 T (grown one0 (∑ j, I1 j)) nu mu) (C : Cross T gam)
    (A : Allows one0 (spread I1 I1 I1) T (sway (cosmos 1 (grown one0 (∑ j, I1 j)) nu mu) (grown one0 (∑ j, I1 j)) (calm 1) gam)) : Waves T (grown one0 (∑ j, I1 j)) gam := (solo H C).1 A

theorem not_f1 : ¬ F1 := fun hF => by
  obtain ⟨T, nu, mu, gam, e, H, C, A, e0, m, g, g', l⟩ := tune
  have he : e 0 ∈ T := by rw [e0]; exact m
  have x := tune_true H C A e he 1 1
  have y := ((hF 1 one0 I1 I1 I1 T _ nu mu (calm 1) gam H (calm_smooth _ _) C).1 (calm_rides H)).1 A e he 1 1
  have p := H.pos _ he
  rw [x, l, show one0.lam = 1 from rfl] at y
  field_simp at y; norm_num at y

theorem not_f2 : ¬ F2 := fun hF => by
  obtain ⟨T, nu, mu, gam, e, H, C, A, e0, m, g, g', l⟩ := tune
  have he : e 0 ∈ T := by rw [e0]; exact m
  have x := tune_true H C A e he 1 1
  have y := ((hF 1 one0 I1 I1 I1 T _ nu mu (calm 1) gam H (calm_smooth _ _) C).1 (calm_rides H)).1 A e he 1 1
  rw [← x, g', show one0.lam = 1 from rfl, e0, grown_hub one0_k (by simp [I1]) one_pos] at y
  norm_num at y

theorem not_f3 : ¬ F3 := fun hF => by
  obtain ⟨T, nu, mu, gam, e, H, C, A, e0, m, g, g', l⟩ := tune
  have he : e 0 ∈ T := by rw [e0]; exact m
  have x := tune_true H C A e he 1 1
  have y := ((hF 1 one0 I1 I1 I1 T _ nu mu (calm 1) gam H (calm_smooth _ _) C).1 (calm_rides H)).1 A e he 1 1
  have p := H.pos _ he
  have hA : 0 < ∑ j, I1 j := by simp [I1]
  have q : 0 < 4 * Real.pi * one0.c.G * ((∑ j, I1 j) / grown one0 (∑ j, I1 j) (e 0) ^ 3) := by have := one0.c.hG; have := Real.pi_pos; positivity
  rw [x, g] at y
  linarith

/-! ### a twist that stands still: allowed, for it is only a change of coordinates, and no wave -/
def cross01 : Fin 3 → Fin 3 → ℝ := fun i j => if i = 0 ∧ j = 1 then 1 else if i = 1 ∧ j = 0 then 1 else 0
noncomputable def twist (e : Event) (i j : Fin 3) : ℝ := Real.cos (phase q1 e) * cross01 i j

theorem not_f4 : ¬ F4 := fun hF => by
  have H := still_home (w := one0) (fun _ => 0) (fun _ => 0) (fun _ => 0) continuous_const rfl
  have one : ∀ (c : Fin 4) (i j : Fin 3) (e : Event), HasD c (fun z => twist z i j) (cross01 i j * -(qs q1 c * Real.sin (phase q1 e))) e := fun c i j e => by
    have := (cosD (q := q1) c e).cmul (cross01 i j)
    have eq : (fun z => twist z i j) = fun z => cross01 i j * Real.cos (phase q1 z) := by funext z; unfold twist; ring
    rw [eq]; exact this
  have two : ∀ (c d : Fin 4) (i j : Fin 3) (e : Event), D c (D d fun z => twist z i j) e = -(cross01 i j * qs q1 d * qs q1 c * Real.cos (phase q1 e)) := fun c d i j e => by
    have eq : (D d fun z => twist z i j) = fun z => -(cross01 i j * qs q1 d) * Real.sin (phase q1 z) := by funext z; rw [(one d i j z).v]; ring
    rw [eq, ((sinD (q := q1) c e).cmul _).v]; ring
  have q0 : q1 0 = 1 := by simp [q1]
  have q2 : q1 1 = 0 := by simp [q1]
  have q3 : q1 2 = 0 := by simp [q1]
  have B : Bent univ twist := ⟨fun i j e _ => (Real.contDiff_cos.contDiffAt.comp e (ph_cd q1).contDiffAt).mul contDiffAt_const, fun e _ i j => by fin_cases i <;> fin_cases j <;> simp [twist, cross01], fun e _ => by simp [twist, cross01, Fin.sum_univ_three]⟩
  have dgs : ∀ (c : Fin 4) (i : Fin 3) (e : Event), D c (dg twist i) e = -(cross01 0 i * qs q1 c * Real.cos (phase q1 e)) := fun c i e => by
    rw [dg_time (H.set1 (calm_smooth 0 univ)) B (mem_univ _) c i, Fin.sum_univ_three]
    have cm : ∀ l : Fin 3, D l.succ (D c fun z => twist z l i) e = _ := fun l => two l.succ c l i e
    rw [cm, cm, cm, qsi, qsi, qsi, q0, q2, q3]; ring
  have A : Allows one0 (spread (fun _ => 0) (fun _ => 0) (fun _ => 0)) univ (sway (cosmos 0 (fun _ => 1) (fun _ => 0) (fun _ => 0)) (fun _ => 1) (calm 0) twist) := by
    refine (bent_iff (H.set1 (calm_smooth 0 univ)) B (calm_rides H)).2 ⟨fun e _ => ?_, fun i e _ => ?_, fun i j e _ => ?_⟩
    · simp only [dgs, Fin.sum_univ_three, qsi, q0, q2, q3]; simp [cross01]
    · rw [dgs, qs0]; ring
    · have h0 : hub (fun _ => (1 : ℝ)) (e 0) = 0 := by simp [hub]
      unfold LCC5.ring lap
      simp only [two, dgs, h0, Fin.sum_univ_three, qsi, qs0, q0, q2, q3]
      fin_cases i <;> fin_cases j <;> simp [cross01, q0, q2, q3]
  have W := ((hF 0 one0 _ _ _ univ _ _ _ (calm 0) twist H (calm_smooth _ _) B).1 (calm_rides H)).1 A 0 (mem_univ _) 0 1
  have ph : phase q1 0 = 0 := by simp [phase]
  unfold lap at W
  simp only [two, Fin.sum_univ_three, qsi, qs0, q0, q2, q3, ph, Real.cos_zero] at W
  simp [cross01, hub] at W

/-! ### a packet that goes with light -/
noncomputable def lump (x : ℝ) : ℝ := expNegInvGlue (1 / 16 - x ^ 2)
lemma lump_cd : ContDiff ℝ ∞ lump := expNegInvGlue.contDiff.comp (by fun_prop)
lemma lump_zero {x : ℝ} (h : 1 / 4 < x) : lump x = 0 := expNegInvGlue.zero_of_nonpos (by nlinarith)

theorem not_f5 : ¬ F5 := fun hF => by
  have H := still_home (w := one0) (fun _ => 0) (fun _ => 0) (fun _ => 0) continuous_const rfl
  obtain ⟨C, A⟩ := w4_still (w := one0) (fun _ => 0) (fun _ => 0) (fun _ => 0) continuous_const rfl lump q1 plus 1 lump_cd q1_norm plus_plain
  have ph : ∀ e : Event, phase q1 e = e 1 := fun e => by simp [phase, q1]
  let x0 : Space := EuclideanSpace.single 0 (5 / 4)
  have rr : reach (fun _ => 1) 0 1 = 1 := by simp [reach]
  let e1 : Event := Fin.cons 1 fun i => if i = 0 then 1 else 0
  have dist : ‖place e1 - x0‖ = 1 / 4 := by
    have : place e1 - x0 = EuclideanSpace.single 0 (-(1 / 4)) := by ext i; fin_cases i <;> simp [place, e1, x0]; norm_num
    rw [this]; simp
  have key := hF 0 one0 _ _ _ univ _ _ _ (calm 0) _ H (calm_smooth _ _) C (calm_rides H) (A.2 (Or.inl (by norm_num))) 0 1 1 x0 zero_le_one (subset_univ _) (fun e h0 hx i j => ?_) e1 rfl (by rw [dist, rr]; norm_num) 1 1
  · have z : lump 0 = 0 := by simpa [ph, e1, plus] using key
    exact (expNegInvGlue.pos_of_pos (x := 1 / 16 - 0 ^ 2) (by norm_num)).ne' z
  · have n : |e 1 - 5 / 4| ≤ ‖place e - x0‖ := by simpa [place, x0] using PiLp.norm_apply_le (place e - x0) 0
    have f : 1 / 4 < e 1 := by have := (abs_lt.1 (n.trans_lt hx)).1; linarith
    have near : ∀ᶠ z : Event in 𝓝 e, 1 / 4 < phase q1 z - 1 * z 0 := by
      have cn : Continuous fun z : Event => phase q1 z - 1 * z 0 := (ph_cd q1).continuous.sub (by fun_prop)
      exact continuousAt_const.eventually_lt cn.continuousAt (by rw [ph, h0]; linarith)
    have z : (fun z => lump (phase q1 z - 1 * z 0) * plus i j) =ᶠ[𝓝 e] fun _ => (0 : ℝ) := near.mono fun z hz => by simp only []; rw [lump_zero hz, zero_mul]
    exact ⟨z.eq_of_nhds, (D_near z 0).trans (by simp [D])⟩
end LCC5
