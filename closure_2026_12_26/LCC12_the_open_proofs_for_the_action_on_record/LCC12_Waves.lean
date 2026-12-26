import LCC12_Quiet
import LCC5_W3
import LCC5_W4
/-! E13: gravity waves. A wave without divergence changes only the bending of shape; the clock, the helper and the push do not see it. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC12
open LCC1 LCC2 LCC3 LCC4 LCC5 LCC6

section
variable {k : ℕ} {w : Law} {M m f : Fin k → ℝ} {T : Set ℝ} {a nu mu : ℝ → ℝ} {R : Small k} {l : Event → Space} {gam : Event → Fin 3 → Fin 3 → ℝ}

/-- what agrees at the times T has the same slopes there -/
lemma on_D (hO : IsOpen T) {F G : Event → ℝ} (h : ∀ e, e 0 ∈ T → F e = G e) (c : Fin 4) : ∀ e, e 0 ∈ T → D c F e = D c G e := fun _ he =>
  D_near ((LCC6.near hO he).mono fun z hz => h z hz) c
lemma on_lap (hO : IsOpen T) {F G : Event → ℝ} (h : ∀ e, e 0 ∈ T → F e = G e) : ∀ e, e 0 ∈ T → lap F e = lap G e := fun e he => by
  unfold lap; exact Finset.sum_congr rfl fun i _ => on_D hO (on_D hO h i.succ) i.succ e he
lemma on_dive (hO : IsOpen T) {X Y : Fin 3 → Event → ℝ} (h : ∀ i e, e 0 ∈ T → X i e = Y i e) : ∀ e, e 0 ∈ T → dive X e = dive Y e := fun e he => by
  unfold dive; exact Finset.sum_congr rfl fun i _ => on_D hO (h i) i.succ e he

/-- the ripple R with the wave laid on it -/
noncomputable def with1 (a : ℝ → ℝ) (R : Small k) (gam : Event → Fin 3 → Fin 3 → ℝ) : Small k := { R with h := fun e => R.h e + tilt a gam e }

lemma kept_with (ha : ∀ t ∈ T, ContDiffAt ℝ ∞ a t) (hR : Kept T R) (hC : Cross T gam) : Kept T (with1 a R gam) := by
  refine { hR with symm := fun e he i j => ?_, h := fun i j e he => ?_ }
  · change R.h e i j + tilt a gam e i j = R.h e j i + tilt a gam e j i
    rw [hR.symm e he i j]; congr 1
    refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
    · rfl
    · rfl
    · rfl
    · change a (e 0) ^ 2 * gam e i j = a (e 0) ^ 2 * gam e j i; rw [hC.symm e he]
  · change ContDiffAt ℝ ∞ (fun z => R.h z i j + tilt a gam z i j) e
    refine (hR.h i j e he).add ?_
    refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
    · exact contDiffAt_const
    · exact contDiffAt_const
    · exact contDiffAt_const
    · exact ((time_cd (ha _ he)).pow 2).mul (hC.smooth i j e he)

/-- laid on an allowed ripple, the wave must obey the wave equation and nothing else -/
lemma follows_with (hO : IsOpen T) (pa : ∀ t ∈ T, 0 < a t) (ha : ∀ t ∈ T, ContDiffAt ℝ ∞ a t) (hR : Kept T R) (hC : Cross T gam) (O : LCC12.Follows w M m f T a nu mu R l) :
    LCC12.Follows w M m f T a nu mu (with1 a R gam) l ↔ Waves T a gam := by
  have t0 : tick (with1 a R gam) = tick R := funext fun e => by unfold tick; change -(R.h e 0 0 + 0) / 2 = _; rw [add_zero]
  have t1 : drag (with1 a R gam) = drag R := funext fun i => funext fun e => by unfold drag; change R.h e 0 i.succ + 0 = _; rw [add_zero]
  have t2 : ∀ e, e 0 ∈ T → swell a (with1 a R gam) e = swell a R e := fun e he => by
    have tr := hC.trace e he
    unfold swell
    have : ∑ i : Fin 3, (with1 a R gam).h e i.succ i.succ = ∑ i : Fin 3, R.h e i.succ i.succ + a (e 0) ^ 2 * ∑ i, gam e i i := by
      rw [Finset.mul_sum, ← Finset.sum_add_distrib]; rfl
    rw [this, tr, mul_zero, add_zero]
  have t3 : ∀ i j e, e 0 ∈ T → skew a (with1 a R gam) i j e = skew a R i j e + gam e i j := fun i j e he => by
    have p := (pa _ he).ne'
    unfold skew; rw [t2 e he]
    change (R.h e i.succ j.succ + a (e 0) ^ 2 * gam e i j) / _ - _ = _
    field_simp; ring
  have sk := fun i j e he => (skew_cd ha pa hR (e := e) he i j)
  have dif : ∀ {F : Event → ℝ} {e : Event}, ContDiffAt ℝ ∞ F e → DifferentiableAt ℝ F e := fun h => h.differentiableAt (by simp)
  have D_add' : ∀ {F G : Event → ℝ} (_ : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ F e) (_ : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ G e) (c : Fin 4) e, e 0 ∈ T → D c (fun z => F z + G z) e = D c F e + D c G e := fun hF hG c e he =>
    ((HasD.of (c := c) (hF e he)).add (HasD.of (c := c) (hG e he))).v
  have t4 : ∀ i e, e 0 ∈ T → comb a (with1 a R gam) i e = comb a R i e := fun i e he => by
    unfold comb dive
    have ev := hC.even e he i
    have : ∀ l : Fin 3, D l.succ (skew a (with1 a R gam) l i) e = D l.succ (skew a R l i) e + D l.succ (fun z => gam z l i) e := fun l => by
      rw [on_D hO (G := fun z => skew a R l i z + gam z l i) (t3 l i) l.succ e he]; exact D_add' (sk l i) (hC.smooth l i) l.succ e he
    simp only [this, Finset.sum_add_distrib]
    rw [ev, add_zero]
  have c1 : ∀ i j e, e 0 ∈ T → chime a (skew a (with1 a R gam) i j) e = chime a (skew a R i j) e + chime a (fun z => gam z i j) e := fun i j e he => by
    have s := on_D hO (G := fun z => skew a R i j z + gam z i j) (t3 i j)
    have s1 : ∀ c e, e 0 ∈ T → D c (skew a (with1 a R gam) i j) e = D c (skew a R i j) e + D c (fun z => gam z i j) e := fun c e he => (s c e he).trans (D_add' (sk i j) (hC.smooth i j) c e he)
    have s2 : ∀ c c' e, e 0 ∈ T → D c' (D c (skew a (with1 a R gam) i j)) e = D c' (D c (skew a R i j)) e + D c' (D c fun z => gam z i j) e := fun c c' e he =>
      (on_D hO (G := fun z => D c (skew a R i j) z + D c (fun z => gam z i j) z) (s1 c) c' e he).trans (D_add' (fun e he => cd_D (sk i j e he) c) (fun e he => cd_D (hC.smooth i j e he) c) c' e he)
    unfold chime lap
    rw [s2 0 0 e he, s1 0 e he]
    simp only [s2 _ _ e he, Finset.sum_add_distrib]
    ring
  have hg : ∀ e, e 0 ∈ T → gain a (with1 a R gam) e = gain a R e := fun e he => by unfold gain; rw [t0, t1, on_D hO t2 0 e he]
  have hf : ∀ e, e 0 ∈ T → feed a (with1 a R gam) l e = feed a R l e := fun e he => by unfold feed; rw [t0, on_D hO t2 0 e he]
  have hk : ∀ e, e 0 ∈ T → ask w M a nu mu (with1 a R gam) l e = ask w M a nu mu R l e := fun e he => by unfold ask; rw [t0, on_D hO hf 0 e he, hf e he]; rfl
  have hh : haul a (with1 a R gam) = haul a R := funext fun i => funext fun e => by unfold haul; rw [t1]
  have ts : ∀ e, e 0 ∈ T → tick (with1 a R gam) e + swell a (with1 a R gam) e = tick R e + swell a R e := fun e he => by rw [t0, t2 e he]
  have fl : ∀ j i, LCC6.flow a (with1 a R gam) j i = LCC6.flow a R j i := fun j i => funext fun e => by unfold LCC6.flow; rw [show (with1 a R gam).h e 0 i.succ = R.h e 0 i.succ from add_zero _]; rfl
  have sp : ∀ e, e 0 ∈ T → ∀ i j : Fin 3, D i.succ (D j.succ fun z => tick (with1 a R gam) z + swell a (with1 a R gam) z) e + (D i.succ (haul a (with1 a R gam) j) e + D j.succ (haul a (with1 a R gam) i) e) / 2
      - a (e 0) ^ 2 * chime a (skew a (with1 a R gam) i j) e / 2 - (D i.succ (comb a (with1 a R gam) j) e + D j.succ (comb a (with1 a R gam) i) e) / 2
      + (if i = j then a (e 0) ^ 2 * ask w M a nu mu (with1 a R gam) l e - lap (fun z => tick (with1 a R gam) z + swell a (with1 a R gam) z) e - dive (haul a (with1 a R gam)) e + dive (comb a (with1 a R gam)) e / 2 else 0)
      = -(a (e 0) ^ 2 * chime a (fun z => gam z i j) e / 2) := fun e he i j => by
    have z := O.space e he i j
    rw [hh, c1 i j e he, on_D hO (t4 j) i.succ e he, on_D hO (t4 i) j.succ e he, hk e he, on_lap hO ts e he, on_dive hO t4 e he, on_D hO (on_D hO ts j.succ) i.succ e he]
    linear_combination z
  constructor
  · intro O' e he i j
    have p := pa _ he
    have z := (sp e he i j).symm.trans (O'.space e he i j)
    have z1 : chime a (fun z => gam z i j) e = 0 := by
      have : a (e 0) ^ 2 * chime a (fun z => gam z i j) e = 0 := by linarith
      exact (mul_eq_zero.1 this).resolve_left (by positivity)
    unfold chime at z1; linarith
  · intro W
    refine { level := fun e he i => ?_, clock := fun e he => ?_, shift := fun e he i => ?_, space := fun e he i j => ?_, bits := fun e he j i => ?_, no_push := O.no_push, even := O.even, holds := O.holds, flux := fun e he => ?_, charge := fun e he => ?_ }
    · rw [on_D hO (G := fun z => gain a R z - 3 * puff a l z) (fun e he => by rw [hg e he]) i.succ e he]; exact O.level e he i
    · rw [hg e he, on_lap hO t2 e he, on_dive hO t4 e he, t2 e he]; exact O.clock e he
    · rw [on_D hO hf i.succ e he, t1, on_D hO (t4 i) 0 e he]; simp only [fl]; exact O.shift e he i
    · rw [sp e he i j]
      have : chime a (fun z => gam z i j) e = 0 := by unfold chime; linarith [W e he i j]
      rw [this]; ring
    · rw [fl, t0]; exact O.bits e he j i
    · rw [t2 e he]; exact O.flux e he
    · rw [t2 e he]; exact O.charge e he

/-- no ripple at all -/
def none1 (k : ℕ) : Small k := ⟨fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ _ => 0⟩
lemma kept_none : Kept T (none1 k) := ⟨fun _ _ _ _ => rfl, fun _ _ _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const,
  fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ _ => contDiffAt_const, fun I _ _ => ⟨0, fun j e _ => by simp [none1]⟩⟩
lemma D0 (c : Fin 4) (e : Event) : D c (fun _ => (0 : ℝ)) e = 0 := by simp [D]
lemma follows_none : LCC12.Follows w M m f T a nu mu (none1 k) (fun _ => 0) := by
  have t0 : tick (none1 k) = fun _ => 0 := funext fun e => by unfold tick none1; simp
  have t1 : drag (none1 k) = fun _ _ => 0 := funext fun i => funext fun e => by unfold drag none1; simp
  have t2 : swell a (none1 k) = fun _ => 0 := funext fun e => by unfold swell none1; simp
  have t3 : skew a (none1 k) = fun _ _ _ => 0 := funext fun i => funext fun j => funext fun e => by unfold skew; rw [t2]; unfold none1; simp
  have dv0 : dive (fun _ _ => (0 : ℝ)) = fun _ => 0 := funext fun e => by unfold dive; simp [D0]
  have t4 : comb a (none1 k) = fun _ _ => 0 := funext fun i => by unfold comb; rw [t3]; exact dv0
  have dd : ∀ c, D c (fun _ => (0 : ℝ)) = fun _ => 0 := fun c => funext (D0 c)
  have t5 : haul a (none1 k) = fun _ _ => 0 := funext fun i => funext fun e => by unfold haul; rw [t1]; simp [D0]
  have p0 : puff a (fun _ => (0 : Space)) = fun _ => 0 := funext fun e => by unfold puff; rw [div_zero', zero_div]
  have g0 : gain a (none1 k) = fun _ => 0 := funext fun e => by unfold gain; rw [t0, t1, t2, dv0]; simp [D0]
  have f0 : feed a (none1 k) (fun _ => 0) = fun _ => 0 := funext fun e => by unfold feed; rw [t0, t2, p0]; simp [D0]
  have a0 : ask w M a nu mu (none1 k) (fun _ => 0) = fun _ => 0 := funext fun e => by unfold ask; rw [f0, t0]; simp [D0, none1]
  have l0 : lap (fun _ => (0 : ℝ)) = fun _ => 0 := funext fun e => by unfold lap; simp [dd]
  have fl : ∀ j i, LCC6.flow a (none1 k) j i = fun _ => 0 := fun j i => funext fun e => by unfold LCC6.flow none1; simp [D0]
  have v0 : ∀ j e, LCC4.div ((none1 k).v j) e = 0 := fun j e => div_zero' e
  have c0 : ∀ e, chime a (fun _ => (0 : ℝ)) e = 0 := fun e => by unfold chime; rw [dd, dd, l0]; simp
  refine { level := fun e _ i => ?_, clock := fun e _ => ?_, shift := fun e _ i => ?_, space := fun e _ i j => ?_, bits := fun e _ j i => ?_, no_push := fun e _ i => ⟨D0 _ _, D0 _ _⟩, even := fun e _ i => ⟨D0 _ _, D0 _ _⟩,
           holds := fun e _ => ⟨(div_zero' e).symm, (div_zero' e).symm⟩, flux := fun e _ => ?_, charge := fun e _ => ?_ }
  · rw [g0, p0]; simp [D0]
  · rw [g0, p0, t2, l0, t4, dv0]; simp [v0]
  · rw [f0, t1, l0, dv0, t4]; simp [D0, fl]
  · rw [t0, t2, t5, t3, t4, a0, dv0]; simp only [add_zero, dd, l0, D0, c0]; simp
  · rw [fl, t0, D0, D0, neg_zero]
  · rw [show (none1 k).P = fun _ => 0 from rfl, div_zero', t2]; simp [div_zero', none1]
  · rw [show (none1 k).Q = fun _ => 0 from rfl, div_zero', t2]; simp [div_zero', none1]

/-- E13 (a) -/
lemma e13a (l0 : w.lam = 0) (hh : Home w M m f T a nu mu) (hR : Kept T R) (hl : ∀ e, e 0 ∈ T → ContDiffAt ℝ ∞ l e) (hC : Cross T gam) (A : LCC12.Allows w (spread M m f) T (lay (cosmos k a nu mu) R) (fun r e => r • l e)) :
    LCC12.Allows w (spread M m f) T (lay (cosmos k a nu mu) (with1 a R gam)) (fun r e => r • l e) ↔ Waves T a gam := by
  rw [e9 k w M m f T a nu mu _ l l0 hh (kept_with hh.smooth hR hC) hl]
  exact follows_with hh.op hh.pos hh.smooth hR hC ((e9 k w M m f T a nu mu R l l0 hh hR hl).1 A)

/-- E13 (b) -/
lemma e13b (l0 : w.lam = 0) (hh : Home w M m f T a nu mu) (hC : Cross T gam) : LCC12.Allows w (spread M m f) T (lay (cosmos k a nu mu) (alone k a gam)) (fun _ _ => 0) ↔ Waves T a gam := by
  have e1 : with1 a (none1 k) gam = alone k a gam := by unfold with1 none1 alone; simp only [zero_add]
  have e2 : (fun (r : ℝ) (_ : Event) => r • (0 : Space)) = fun _ _ => 0 := by funext r e; exact smul_zero r
  have A := (e9 k w M m f T a nu mu (none1 k) (fun _ => 0) l0 hh kept_none fun _ _ => contDiffAt_const).2 follows_none
  have := e13a (l := fun _ => 0) l0 hh kept_none (fun _ _ => contDiffAt_const) hC A
  rwa [e1, e2] at this
end

theorem e13 : E13 := by
  refine ⟨fun k w M m f T a nu mu R l gam l0 hh hR hl hC A => e13a l0 hh hR hl hC A, fun k w M m f T a nu mu gam l0 hh hC => e13b l0 hh hC, fun k w M m f T a nu mu gam l0 hh hC A => ?_, fun w M m f l0 thr hL F n E s hF hn hE => ?_, fun w M m f l0 thr hL => ?_,
    fun k w M m f l0 thr hL hM hk => ?_⟩
  · exact w3.2 k w M m f T a nu mu (calm k) gam hh (calm_smooth k T) hC (calm_rides hh) ((solo hh hC).2 ((e13b l0 hh hC).1 A))
  · obtain ⟨hh, z⟩ := w4.1 w M m f thr hL
    obtain ⟨hC, z⟩ := z F n E s hF hn hE
    rw [e13b l0 hh hC, ← solo hh hC]; exact z
  · have K : 0 < 1 + 3 * w.lam / 2 := by rw [l0]; norm_num
    have p : pulse w = √(w.Lam / 3) := by unfold pulse; rw [l0]; norm_num
    obtain ⟨hh, c, z⟩ := w4.2.1 w M m f thr K hL
    rw [p] at hh c z
    refine ⟨hh, c, fun F n E hF hn hE => ?_⟩
    obtain ⟨hC, z⟩ := z F n E hF hn hE
    rw [e13b l0 hh hC, ← solo hh hC]; exact z
  · have K : 0 < 1 + 3 * w.lam / 2 := by rw [l0]; norm_num
    have p : grown w (∑ j, M j) = fun t : ℝ => (6 * Real.pi * w.c.G * ∑ j, M j) ^ (1 / 3 : ℝ) * t ^ (2 / 3 : ℝ) := by funext t; unfold grown; rw [l0]; norm_num
    have q : sight w (∑ j, M j) = fun t : ℝ => 3 * t ^ (1 / 3 : ℝ) / (6 * Real.pi * w.c.G * ∑ j, M j) ^ (1 / 3 : ℝ) := by funext t; unfold sight; rw [l0]; norm_num
    obtain ⟨hh, c, z⟩ := w4.2.2 k w M m f thr K hL hM hk
    rw [p] at hh; rw [p, q] at c z
    refine ⟨hh, c, fun F n E hF hn hE => ?_⟩
    obtain ⟨hC, z⟩ := z F n E hF hn hE
    rw [e13b l0 hh hC, ← solo hh hC]; exact z
end LCC12
