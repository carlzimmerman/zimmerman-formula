import LCC12_Total
import LCC6_N1
/-! E9: the equations of every small ripple of the action on record. LCC6's ten parts at lam = 0, the helper's, and the helper's own equation. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

section
variable {T : Set ℝ}
/-- what gives nothing with the spreading of any change is the same all over a slice, and the other way round -/
lemma even_iff {q : Event → ℝ} (hT : IsOpen T) (cq : ∀ e, e 0 ∈ T → ContDiffAt ℝ 1 q e) : (∀ V : Event → Space, Bump T V → ∫ e, q e * LCC4.div V e = 0) ↔ ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ q e = 0 := by
  have z1 : ∀ e : Event, e 0 ∈ T → ContDiffAt ℝ 1 (fun _ : Event => (0 : ℝ)) e := fun _ _ => contDiffAt_const
  have z3 : ∀ (i j : Fin 3) (e : Event), e 0 ∈ T → ContDiffAt ℝ 1 (fun e => if j = i then q e else 0) e := fun i j e he => by
    by_cases h : j = i <;> simp only [h, ite_true, ite_false] <;> first | exact cq e he | exact contDiffAt_const
  have ex : ∀ (i : Fin 3) (f : Event → ℝ) (e : Event), pays (fun _ => 0) (fun _ => 0) (fun j e => if j = i then q e else 0) f e = q e * D i.succ f e := fun i f e => by
    simp only [pays, zero_mul, zero_add, ite_mul, Finset.sum_ite_eq', Finset.mem_univ, ite_true]
  have du : ∀ (i : Fin 3) (e : Event), due (fun _ => 0) (fun _ => 0) (fun j e => if j = i then q e else 0) e = -D i.succ q e := fun i e => by
    unfold due
    rw [Finset.sum_eq_single i (fun j _ hj => by simp only [hj, ite_false]; exact LCC4.D0' _ _) (by simp), LCC4.D0']; simp only [ite_true]; ring
  have P := fun i : Fin 3 => pays_iff (T := T) z1 z1 (z3 i) hT
  constructor
  · intro H e he i
    have := (P i).1 (fun f hf => by
      have b : Bump T fun e => f e • EuclideanSpace.single i (1 : ℝ) := ⟨hf.1.smul contDiff_const, hf.2.1.smul_right, fun e he => hf.2.2 e (tsupport_smul_subset_left _ _ he)⟩
      refine (integral_congr_ae (ae_of_all _ fun e => ?_)).trans (H _ b)
      have d : LCC4.div (fun e => f e • EuclideanSpace.single i (1 : ℝ)) e = D i.succ f e := by
        unfold LCC4.div
        rw [Finset.sum_eq_single i (fun j _ hj => ?_) (by simp)]
        · congr 1; funext z; simp
        · have : (fun z => (f z • EuclideanSpace.single i (1 : ℝ)) j) = fun _ => 0 := funext fun z => by simp [hj]
          rw [this]; simp [D]
      change pays (fun _ => 0) (fun _ => 0) (fun j e => if j = i then q e else 0) f e = q e * _
      rw [ex, d]) e he
    rw [du] at this; linarith
  · intro H V hV
    have b : ∀ i : Fin 3, Bump T fun z => V z i := fun i => ⟨(contDiff_piLp 2).1 hV.1 i, hV.2.1.comp_left (g := fun v : Space => v i) rfl, fun e he => hV.2.2 e (tsupport_comp_subset (g := fun v : Space => v i) rfl V he)⟩
    have I := fun i : Fin 3 => (pays_eq (T := T) z1 z1 (z3 i) (b i)).1
    have Z := fun i : Fin 3 => (P i).2 (fun e he => by rw [du, H e he i, neg_zero]) _ (b i)
    have s : (fun e => q e * LCC4.div V e) = fun e => ∑ i : Fin 3, pays (fun _ => 0) (fun _ => 0) (fun j e => if j = i then q e else 0) (fun z => V z i) e := funext fun e => by
      simp only [ex]; unfold LCC4.div; rw [Finset.mul_sum]
    rw [s, integral_finsetSum _ fun i _ => I i]
    exact Finset.sum_eq_zero fun i _ => Z i
end

section
variable {k : ℕ} {w : Law} {M m st : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {R : Small k} {l : Event → Space}

/-- the helper's ten parts -/
noncomputable def xh (g : ℝ) (a : ℝ → ℝ) (l : Event → Space) : Tens where
  A e := 3 * deriv a (e 0) / (2 * a (e 0)) * (LCC4.div l e / (4 * Real.pi * g))
  B _ := 0
  C _ _ := 0
  A0 _ _ := 0
  B0 _ _ := 0
  C0 i j e := if i = j then -(1 / a (e 0) ^ 2 * (LCC4.div l e / (4 * Real.pi * g))) else 0
  As i j e := if i = j then -(deriv a (e 0) / a (e 0) ^ 3 * (LCC4.div l e / (4 * Real.pi * g))) else 0
  Bs i j e := if i = j then 1 / (2 * a (e 0) ^ 2) * (LCC4.div l e / (4 * Real.pi * g)) else 0
  Cs _ _ _ _ := 0

lemma xh_run (g : ℝ) (β H : Event → Tab) (e : Event) : mixH g a β { nil k with H := H } l (fun _ => 0) e = (xh g a l).run H e := by
  unfold mixH Tens.run xh tally pays lean1 slopes
  rw [div_zero']
  simp only [Fin.sum_univ_three, show Fin.succ (0 : Fin 3) = (1 : Fin 4) from rfl, show Fin.succ (1 : Fin 3) = (2 : Fin 4) from rfl, show Fin.succ (2 : Fin 3) = (3 : Fin 4) from rfl]
  simp
  ring

variable (h : Set1 w M m st T a nu mu (core a R)) (hR : Kept T R) (hl : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e)
include h

/-- numbers that go with time -/
lemma time_ok {e : Event} (he : e 0 ∈ T) : HasDerivAt a (deriv a (e 0)) (e 0) ∧ ContDiffAt ℝ ∞ (fun z : Event => a (z 0)) e ∧ ContDiffAt ℝ ∞ (fun z : Event => deriv a (z 0)) e := by
  refine ⟨((h.ca _ he).differentiableAt (by simp)).hasDerivAt, time_cd (h.ca _ he), time_cd ?_⟩
  have : ContDiffAt ℝ ∞ (fun t => fderiv ℝ a t 1) (e 0) := ((h.ca _ he).fderiv_right (m := ∞) (by simp)).clm_apply contDiffAt_const
  exact this

include hl in
lemma xh_ok (g : ℝ) : (xh g a l).Good T := by
  have o : ∀ {F : Event → ℝ}, (∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ F e) → On T F := fun h e he => (h e he).of_le (by simp)
  have S : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun e => LCC4.div l e / (4 * Real.pi * g)) e := fun e he => (div_cd (hl e he)).div_const _
  have z : On T fun _ => (0 : ℝ) := fun _ _ => contDiffAt_const
  have ite : ∀ {F : Event → ℝ} (i j : Fin 3), On T F → On T fun e => if i = j then F e else 0 := fun i j h => by by_cases q : i = j <;> simp only [q, ite_true, ite_false] <;> assumption
  refine ⟨o fun e he => ?_, z, fun _ => z, fun _ => z, fun _ => z, fun i j => ite i j (o fun e he => ?_), fun i j => ite i j (o fun e he => ?_), fun i j => ite i j (o fun e he => ?_), fun _ _ _ => z⟩
  all_goals obtain ⟨-, c1, c2⟩ := time_ok h he; have p := (h.pa _ he).ne'
  · exact ((contDiffAt_const.mul c2).div (contDiffAt_const.mul c1) (mul_ne_zero two_ne_zero p)).mul (S e he)
  · exact ((contDiffAt_const.div (c1.pow 2) (pow_ne_zero 2 p)).mul (S e he)).neg
  · exact ((c2.div (c1.pow 3) (pow_ne_zero 3 p)).mul (S e he)).neg
  · exact (contDiffAt_const.div (contDiffAt_const.mul (c1.pow 2)) (mul_ne_zero two_ne_zero (pow_ne_zero 2 p))).mul (S e he)

/-- the helper's spreading, by its slopes in space and in time -/
lemma puff_slope (hl : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (puff a l) e ∧ (∀ i : Fin 3, D i.succ (puff a l) e = D i.succ (LCC4.div l) e / a (e 0) ^ 3) ∧
    D 0 (puff a l) e = D 0 (LCC4.div l) e / a (e 0) ^ 3 - 3 * hub a (e 0) * puff a l e := by
  obtain ⟨da, c1, -⟩ := time_ok h he
  have p := h.pa _ he
  have dv := div_cd (hl e he)
  have q : puff a l = fun z => (a (z 0) ^ 3)⁻¹ * LCC4.div l z := funext fun z => by unfold puff; rw [div_eq_inv_mul]
  have d3 : HasDerivAt (fun t => (a t ^ 3)⁻¹) (-(3 * a (e 0) ^ 2 * deriv a (e 0)) / (a (e 0) ^ 3) ^ 2) (e 0) := by simpa using (da.fun_pow 3).fun_inv (pow_ne_zero 3 p.ne')
  refine ⟨dv.div (c1.pow 3) (pow_ne_zero 3 p.ne'), fun i => ?_, ?_⟩
  · rw [q, ((HasD.of (c := i.succ) dv).tm d3).v]; simp only [Fin.succ_ne_zero, ite_false]; ring
  · rw [q, ((HasD.of (c := 0) dv).tm d3).v]; simp only [ite_true, hub]; field_simp; ring

include hl in
lemma xh_due (g : ℝ) {e : Event} (he : e 0 ∈ T) : (xh g a l).d00 e = a (e 0) ^ 3 / (8 * Real.pi * g) * (3 * hub a (e 0) * puff a l e) ∧ (∀ i, (xh g a l).d0 i e = a (e 0) / (8 * Real.pi * g) * (2 * D i.succ (puff a l) e)) ∧
    ∀ i j, (xh g a l).ds i j e = if i = j then -(a (e 0) / (8 * Real.pi * g) * (D 0 (puff a l) e + 3 * hub a (e 0) * puff a l e)) else 0 := by
  obtain ⟨da, c1, -⟩ := time_ok h he
  have p := h.pa _ he
  have dv := div_cd (hl e he)
  obtain ⟨-, s1, s2⟩ := puff_slope h hl he
  have S : ContDiffAt ℝ ∞ (fun e => LCC4.div l e / (4 * Real.pi * g)) e := dv.div_const _
  have DS : ∀ c, D c (fun e => LCC4.div l e / (4 * Real.pi * g)) e = D c (LCC4.div l) e / (4 * Real.pi * g) := fun c => by
    have : (fun e => LCC4.div l e / (4 * Real.pi * g)) = fun e => (4 * Real.pi * g)⁻¹ * LCC4.div l e := funext fun z => by rw [div_eq_inv_mul]
    rw [this, ((HasD.of (c := c) dv).cmul _).v, div_eq_inv_mul]
  refine ⟨?_, fun i => ?_, fun i j => ?_⟩
  · unfold Tens.d00 xh due
    simp only [LCC4.D0', Finset.sum_const_zero, sub_zero]
    unfold puff hub
    by_cases G : g = 0
    · subst G; simp
    · have := Real.pi_ne_zero; field_simp; ring
  · unfold Tens.d0 xh due
    simp only [LCC4.D0', sub_zero, zero_sub]
    have d2 : HasDerivAt (fun t => 1 / a t ^ 2) (-(2 * a (e 0) * deriv a (e 0)) / (a (e 0) ^ 2) ^ 2) (e 0) := by simpa using (da.fun_pow 2).fun_inv (pow_ne_zero 2 p.ne')
    rw [Finset.sum_eq_single i (fun j _ hj => by simp only [Ne.symm hj, ite_false]; exact LCC4.D0' _ _) (by simp)]
    simp only [ite_true]
    have q := (((HasD.of (c := i.succ) S).tm d2).cmul (-1)).v
    have q2 : (fun e : Event => -(1 / a (e 0) ^ 2 * (LCC4.div l e / (4 * Real.pi * g)))) = fun e => -1 * (1 / a (e 0) ^ 2 * (LCC4.div l e / (4 * Real.pi * g))) := funext fun z => by ring
    rw [q2, q, DS, s1]
    simp only [Fin.succ_ne_zero, ite_false]
    by_cases G : g = 0
    · subst G; simp
    · have := Real.pi_ne_zero; field_simp; ring
  · unfold Tens.ds xh due
    simp only [LCC4.D0', Finset.sum_const_zero, sub_zero]
    by_cases o : i = j
    · simp only [o, ite_true]
      have d2 : HasDerivAt (fun t => 1 / (2 * a t ^ 2)) (-(2 * (2 * a (e 0) * deriv a (e 0))) / (2 * a (e 0) ^ 2) ^ 2) (e 0) := by simpa using ((da.fun_pow 2).const_mul 2).fun_inv (mul_ne_zero two_ne_zero (pow_ne_zero 2 p.ne'))
      rw [((HasD.of (c := 0) S).tm d2).v, DS, s2]
      simp only [ite_true]
      unfold puff hub
      by_cases G : g = 0
      · subst G; simp
      · have := Real.pi_ne_zero; field_simp; ring
    · simp only [o, ite_false, LCC4.D0', sub_zero]

/-! ### all ten parts, at lam = 0 -/
section
variable (h0 : w.lam = 0)
include h0

omit h in
lemma spin0 : spin w.lam a R = fun z => 2 * (D 0 (swell a R) z - hub a (z 0) * tick R z) := by
  funext z; unfold spin; rw [h0]; ring
omit h in
lemma feed_eq : feed a R l = fun z => spin w.lam a R z - 2 * puff a l z := by rw [spin0 h0]; funext z; unfold feed; ring

include hR
lemma spin_cd {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (spin w.lam a R) e := by
  obtain ⟨-, c1, c2⟩ := time_ok h he
  rw [spin0 h0]
  exact contDiffAt_const.mul ((cd_D (swell_cd h.ca h.pa hR he) 0).sub ((c2.div c1 (h.pa _ he).ne').mul (tick_cd hR he)))

include hl
lemma feed_slope {e : Event} (he : e 0 ∈ T) (c : Fin 4) : D c (feed a R l) e = D c (spin w.lam a R) e - 2 * D c (puff a l) e := by
  rw [feed_eq h0]
  exact ((HasD.of (spin_cd h hR h0 he)).sub ((HasD.of (puff_slope h hl he).1).cmul 2)).v

lemma y00 {e : Event} (he : e 0 ∈ T) : ((xx w M m st a nu mu R).add (xh w.c.G a l)).d00 e = -(a (e 0) ^ 3 / (8 * Real.pi * w.c.G)) *
    (hub a (e 0) * (gain a R e - 3 * puff a l e) - lap (swell a R) e / a (e 0) ^ 2 + dive (comb a R) e / (4 * a (e 0) ^ 2) + 4 * Real.pi * w.c.G * (∑ j, M j * (LCC4.div (R.v j) e + 3 * swell a R e)) / a (e 0) ^ 3) := by
  rw [Tens.d00_add (xx_ok h hR) (xh_ok h hl _) he, x00 h hR he, (xh_due h hl _ he).1, h0]
  unfold gain; ring

lemma y01 {e : Event} (he : e 0 ∈ T) (i : Fin 3) : ((xx w M m st a nu mu R).add (xh w.c.G a l)).d0 i e = -(a (e 0) / (8 * Real.pi * w.c.G)) *
    (D i.succ (feed a R l) e + (lap (drag R i) e - D i.succ (dive (drag R)) e) / (2 * a (e 0) ^ 2) - D 0 (comb a R i) e / 2 - 8 * Real.pi * w.c.G * (∑ j, M j * LCC6.flow a R j i e) / a (e 0) ^ 3) := by
  rw [Tens.d0_add (xx_ok h hR) (xh_ok h hl _) he, x01 h hR he, (xh_due h hl _ he).2.1, feed_slope h hR hl h0 he]
  ring

lemma y11 {e : Event} (he : e 0 ∈ T) (i j : Fin 3) : ((xx w M m st a nu mu R).add (xh w.c.G a l)).ds i j e = kp w / a (e 0) *
    (D i.succ (D j.succ fun z => tick R z + swell a R z) e + (D i.succ (haul a R j) e + D j.succ (haul a R i) e) / 2
      - a (e 0) ^ 2 * chime a (skew a R i j) e / 2 - (D i.succ (comb a R j) e + D j.succ (comb a R i) e) / 2
      + (if i = j then a (e 0) ^ 2 * ask w M a nu mu R l e - lap (fun z => tick R z + swell a R z) e - dive (haul a R) e + dive (comb a R) e / 2 else 0)) := by
  have p := h.pa _ he
  have g := w.c.hG
  have pi := Real.pi_pos
  rw [Tens.ds_add (xx_ok h hR) (xh_ok h hl _) he, x11 h hR he, (xh_due h hl _ he).2.2]
  have b : ask w M a nu mu R l e = LCC6.bulk w M a nu mu R e - 2 * (D 0 (puff a l) e + 3 * hub a (e 0) * puff a l e) := by
    unfold ask LCC6.bulk
    rw [feed_slope h hR hl h0 he, show feed a R l e = spin w.lam a R e - 2 * puff a l e from congrFun (feed_eq h0) e]; ring
  rw [b]
  by_cases o : i = j
  · simp only [o, ite_true]; unfold kp; field_simp; ring
  · simp only [o, ite_false]; ring

omit h0 in
lemma ysy (i j : Fin 3) (e : Event) (he : e 0 ∈ T) : ((xx w M m st a nu mu R).add (xh w.c.G a l)).ds i j e = ((xx w M m st a nu mu R).add (xh w.c.G a l)).ds j i e := by
  rw [Tens.ds_add (xx_ok h hR) (xh_ok h hl _) he, Tens.ds_add (xx_ok h hR) (xh_ok h hl _) he, xsy h hR i j e he, (xh_due h hl _ he).2.2, (xh_due h hl _ he).2.2]
  simp only [eq_comm (a := i)]
end

/-! ### the helper's own equation -/
include hR in
lemma gain_eq {e : Event} (he : e 0 ∈ T) : lean1 (a (e 0)) (deriv a (e 0)) (R.h e) (slopes R.h e) = gain a R e := by
  obtain ⟨da, c1, -⟩ := time_ok h he
  have p := h.pa _ he
  have d2 : HasDerivAt (fun t => (6 * a t ^ 2)⁻¹) (-(6 * (2 * a (e 0) * deriv a (e 0))) / (6 * a (e 0) ^ 2) ^ 2) (e 0) := by simpa using ((da.fun_pow 2).const_mul 6).fun_inv (mul_ne_zero (by norm_num) (pow_ne_zero 2 p.ne'))
  have o := fun i : Fin 3 => HasD.of (c := 0) (hR.h i.succ i.succ e he)
  have s : swell a R = fun z => (6 * a (z 0) ^ 2)⁻¹ * ((R.h z 1 1 + R.h z 2 2) + R.h z 3 3) := funext fun z => by
    unfold swell; rw [Fin.sum_univ_three, div_eq_inv_mul]; rfl
  have q := ((((o 0).add (o 1)).add (o 2)).tm d2).v
  have ds := (congrArg (fun F => D 0 F e) s).trans q
  change D 0 (swell a R) e = _ at ds
  unfold gain lean1
  rw [ds]
  have t : tick R e = -(R.h e 0 0) / 2 := rfl
  have dr : dive (drag R) e = slopes R.h e 1 0 1 + slopes R.h e 2 0 2 + slopes R.h e 3 0 3 := by unfold dive; rw [Fin.sum_univ_three]; rfl
  rw [t, dr]
  simp only [ite_true, hub, show Fin.succ (0 : Fin 3) = (1 : Fin 4) from rfl, show Fin.succ (1 : Fin 3) = (2 : Fin 4) from rfl, show Fin.succ (2 : Fin 3) = (3 : Fin 4) from rfl]
  change (D 0 (fun z => R.h z 1 1) e + D 0 (fun z => R.h z 2 2) e + D 0 (fun z => R.h z 3 3) e) / _ - _ - _ + _ = _
  field_simp; ring

include hR in
lemma gain_cd {e : Event} (he : e 0 ∈ T) : ContDiffAt ℝ ∞ (gain a R) e := by
  obtain ⟨-, c1, c2⟩ := time_ok h he
  have p := (h.pa _ he).ne'
  unfold gain
  refine (contDiffAt_const.mul ((cd_D (swell_cd h.ca h.pa hR he) 0).sub ((c2.div c1 p).mul (tick_cd hR he)))).sub (ContDiffAt.div ?_ (c1.pow 2) (pow_ne_zero 2 p))
  exact ContDiffAt.sum fun i _ => cd_D (hR.h 0 i.succ e he) i.succ

include hR hl in
lemma level_iff : (∀ V, Bump T V → ∫ e, mixE w M m st a nu mu R l (nil k) V e = 0) ↔ ∀ e, e 0 ∈ T → ∀ i : Fin 3, D i.succ (fun z => gain a R z - 3 * puff a l z) e = 0 := by
  have g := w.c.hG
  have pi := Real.pi_pos
  have cq : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => gain a R z - 3 * puff a l z) e := fun e he => (gain_cd h hR he).sub (contDiffAt_const.mul (puff_slope h hl he).1)
  rw [← even_iff h.op fun e he => (cq e he).of_le (by simp)]
  refine forall₂_congr fun V hV => ?_
  have e1 : ∀ e, mixE w M m st a nu mu R l (nil k) V e = (4 * Real.pi * w.c.G)⁻¹ * ((gain a R e - 3 * puff a l e) * LCC4.div V e) := fun e => by
    have n0 : mixN w M m st a nu mu R (nil k) e = 0 := mixN_far (Eventually.of_forall fun z => by simp [nil])
    unfold mixE
    rw [n0, zero_add]
    by_cases he : e 0 ∈ T
    · have s : slopes (nil k).H e = 0 := by funext c i j; simp [slopes, nil, D]
      unfold mixH
      rw [gain_eq h hR he, s, show (nil k).H e = 0 from rfl]
      have z : lean1 (a (e 0)) (deriv a (e 0)) 0 0 = 0 := by simp [lean1]
      rw [z]; unfold puff; ring
    · have dz : LCC4.div V e = 0 := (div_bump hV).2.2 e fun q => he (hV.2.2 e q)
      rw [mixH_far (Eventually.of_forall fun z => rfl) (off hV he), dz]; ring
  simp only [e1, integral_const_mul]
  constructor
  · intro H; exact (mul_eq_zero.1 H).resolve_left (by positivity)
  · intro H; rw [H, mul_zero]
end

theorem e9 : E9 := by
  intro k w M m f T a nu mu R l h0 hh hR hl
  have h : Set1 w M m f T a nu mu (core a R) := hh.set1 (core_smooth hh.smooth hh.pos hR)
  have g := w.c.hG
  have pi := Real.pi_pos
  have kpos : 0 < kp w := by unfold kp; positivity
  rw [allowsE_iff h0 hh hR hl, level_iff h hR hl]
  have X := ((xx_ok h hR).add (xh_ok h hl w.c.G)).iff h.op (ysy h hR hl)
  have m1 : (∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) → ∫ e, mixE w M m f a nu mu R l { nil k with H := H } (fun _ => 0) e = 0) ↔
      (∀ e, e 0 ∈ T → ((xx w M m f a nu mu R).add (xh w.c.G a l)).d00 e = 0) ∧ (∀ i, ∀ e, e 0 ∈ T → ((xx w M m f a nu mu R).add (xh w.c.G a l)).d0 i e = 0) ∧ ∀ i j, ∀ e, e 0 ∈ T → ((xx w M m f a nu mu R).add (xh w.c.G a l)).ds i j e = 0 := by
    refine Iff.trans ?_ X
    refine forall_congr' fun H => forall_congr' fun hs => forall_congr' fun hH => ?_
    rw [integral_congr_ae (ae_of_all _ fun e => ?_)]
    change mixN w M m f a nu mu R { nil k with H := H } e + mixH w.c.G a R.h { nil k with H := H } l (fun _ => 0) e = _
    rw [run_eq h hR hs hH e, xh_run, Tens.run_add]
  rw [m1]
  have p1 := fun f' : Event → ℝ => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with y := f' } rfl rfl
  have p2 := fun f' : Event → ℝ => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with nu := f' } rfl rfl
  have p3 := fun f' : Event → ℝ => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with kap := f' } rfl rfl
  have p4 := fun f' : Event → ℝ => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with mu := f' } rfl rfl
  have p5 := fun f' : Event → Space => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with P := f' } rfl rfl
  have p6 := fun f' : Event → Space => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with Q := f' } rfl rfl
  have p7 := fun f' : Event → Space => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with Z := f' } rfl rfl
  have p8 := fun f' : Event → Space => plain_iff (w := w) (M := M) (m := m) (st := f) (a := a) (nu := nu) (mu := mu) (R := R) { nil k with Xi := f' } rfl rfl
  simp only [p1, p2, p3, p4, p5, p6, p7, p8]
  rw [y_iff h, nu_iff h, kap_iff h, mu_iff h, P_iff h, Q_iff h, Z_iff h, Xi_iff h]
  simp only [v_iffN h _ hR]
  constructor
  · rintro ⟨⟨z1, z2, z3⟩, z4, z5, z6, z7, z8, z9, z10, z11, z12, z13⟩
    refine { level := z13, clock := fun e he => ?_, shift := fun e he i => ?_, space := fun e he i j => ?_, bits := fun e he j i => ?_, no_push := fun e he i => ⟨z8 e he i, z9 e he i⟩, even := fun e he i => ⟨z10 e he i, z11 e he i⟩,
             holds := fun e he => ⟨z5 e he, z7 e he⟩, flux := z4, charge := z6 }
    · have p := h.pa _ he
      have := z1 e he; rw [y00 h hR hl h0 he] at this
      have := (mul_eq_zero.1 this).resolve_left (neg_ne_zero.2 (by positivity))
      linarith
    · have p := h.pa _ he
      have := z2 i e he; rw [y01 h hR hl h0 he] at this
      have := (mul_eq_zero.1 this).resolve_left (neg_ne_zero.2 (by positivity))
      linarith
    · have p := h.pa _ he
      have := z3 i j e he; rw [y11 h hR hl h0 he] at this
      exact (mul_eq_zero.1 this).resolve_left (by positivity)
    · have y := z12 j e he i
      have a1 : D i.succ R.y e = 0 := z8 e he i
      have a2 : D i.succ R.kap e = 0 := z9 e he i
      rw [a1, a2, mul_zero, add_zero, mul_zero, add_zero] at y
      linarith [(mul_eq_zero.1 y).resolve_left (h.pM j).ne']
  · intro O
    refine ⟨⟨fun e he => ?_, fun i e he => ?_, fun i j e he => ?_⟩, O.flux, fun e he => (O.holds e he).1, O.charge, fun e he => (O.holds e he).2,
      fun e he i => (O.no_push e he i).1, fun e he i => (O.no_push e he i).2, fun e he i => (O.even e he i).1, fun e he i => (O.even e he i).2, fun j e he i => ?_, O.level⟩
    · rw [y00 h hR hl h0 he, mul_eq_zero]; right; linarith [O.clock e he]
    · rw [y01 h hR hl h0 he, mul_eq_zero]; right; linarith [O.shift e he i]
    · rw [y11 h hR hl h0 he, O.space e he i j, mul_zero]
    · rw [O.bits e he j i, (O.no_push e he i).1, (O.no_push e he i).2]; ring
end LCC12
