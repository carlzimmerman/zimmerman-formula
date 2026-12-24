import LCC6_N3
import LCC5_False
/-! The five altered statements promised in FROZEN_CRITERIA.md, and four of them proved false in still empty space. -/
open MeasureTheory Set Filter Topology TopologicalSpace
open scoped ContDiff
namespace LCC6
open LCC1 LCC2
open LCC3 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5
open LCC4 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5
open LCC5 hiding F1 F2 F3 F4 F5 not_f1 not_f2 not_f3 not_f4 not_f5

/-- F1. N3 with the clock's reading always held, also for lam = 0 -/
def F1 : Prop := ∀ (w : Law) (M m f : Fin 0 → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (R : Small 0), Home w M m f T a nu mu → 1 + 3 * w.lam / 2 ≠ 0 → q ≠ 0 → Kept T R → One q T R →
  (Allows w (spread M m f) T (lay (cosmos 0 a nu mu) R) ↔
    ∃ (xi : Event → Space) (ze : Event → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ), Fair T xi ze ∧ Cross T gam ∧ Waves T a gam ∧ (∀ i j, Beat q T fun e => gam e i j) ∧ (∀ e, e 0 ∈ T → ze e = 0) ∧ Only T a nu mu xi ze gam R)
/-- F2. N2 with the clock's reading free from place to place for every lam -/
def F2 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (xi : Event → Space) (ze : Event → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ) (R : Small k), Home w M m f T a nu mu → Kept T R →
  Fair T xi ze → Cross T gam → Waves T a gam → Only T a nu mu xi ze gam R → Allows w (spread M m f) T (lay (cosmos k a nu mu) R)
/-- F3. N3 without the gravity waves: nothing but names -/
def F3 : Prop := ∀ (w : Law) (M m f : Fin 0 → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (R : Small 0), Home w M m f T a nu mu → 1 + 3 * w.lam / 2 ≠ 0 → q ≠ 0 → Kept T R → One q T R →
  (Allows w (spread M m f) T (lay (cosmos 0 a nu mu) R) ↔
    ∃ (xi : Event → Space) (ze : Event → ℝ), Fair T xi ze ∧ (w.lam ≠ 0 → ∀ e, e 0 ∈ T → ze e = 0) ∧ Only T a nu mu xi ze (fun _ _ _ => 0) R)
/-- F4. N4 without the condition that matter is alike -/
def F4 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (R R' : Small k) (t0 : ℝ), Home w M m f T a nu mu → IsPreconnected T → 0 < k → q ≠ 0 →
  Kept T R → Kept T R' → One q T R → One q T R' → Allows w (spread M m f) T (lay (cosmos k a nu mu) R) → Allows w (spread M m f) T (lay (cosmos k a nu mu) R') →
  t0 ∈ T → (w.lam = 0 → ∀ e, e 0 = t0 → shear a R e = shear a R' e) → Nothing w q T a nu mu (less R R')
/-- F5. N3 for every wave number, 0 too -/
def F5 : Prop := ∀ (w : Law) (M m f : Fin 0 → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (R : Small 0), Home w M m f T a nu mu → 1 + 3 * w.lam / 2 ≠ 0 → Kept T R → One q T R →
  (Allows w (spread M m f) T (lay (cosmos 0 a nu mu) R) ↔ Nothing w q T a nu mu R)

/-! ### small ripples in the metric and the paths alone -/
def bare {k : ℕ} (h : Event → Tab) (v : Fin k → Event → Space) : Small k := ⟨h, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, v⟩
lemma bare_kept {k : ℕ} {T : Set ℝ} {h : Event → Tab} {v : Fin k → Event → Space} (s : ∀ e, e 0 ∈ T → ∀ i j, h e i j = h e j i) (c : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => h z i j) e) (cv : ∀ j e, e 0 ∈ T → ContDiffAt ℝ ∞ (v j) e)
    (b : ∀ I ⊆ T, IsCompact I → ∃ L : ℝ, ∀ j e, e 0 ∈ I → ‖v j e‖ ≤ L) : Kept T (bare h v) :=
  ⟨s, c, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, fun _ _ => contDiffAt_const, cv, b⟩
lemma beat0 (q : Space) (T : Set ℝ) : Beat q T fun _ => 0 := ⟨fun _ => 0, fun _ => 0, fun e _ => by ring⟩
lemma bare_one {k : ℕ} {q : Space} {T : Set ℝ} {h : Event → Tab} {v : Fin k → Event → Space} (c : ∀ i j, Beat q T fun e => h e i j) (cv : ∀ j i, Beat q T fun e => v j e i) : One q T (bare h v) :=
  ⟨c, beat0 q T, beat0 q T, beat0 q T, beat0 q T, fun _ => beat0 q T, fun _ => beat0 q T, fun _ => beat0 q T, fun _ => beat0 q T, cv⟩
/-- no streams -/
def nov : Fin 0 → Event → Space := fun j => j.elim0
lemma bare_only {T : Set ℝ} {a : ℝ → ℝ} {h : Event → Tab} {xi : Event → Space} {ze : Event → ℝ} {gam : Event → Fin 3 → Fin 3 → ℝ} (H : ∀ e, e 0 ∈ T → h e = tilt a gam e + name a xi ze e) : Only T a (fun _ => 0) (fun _ => 0) xi ze gam (bare h nov) := by
  have z : ∀ (c : Fin 4) (e : Event), D c (fun _ : Event => (0 : ℝ)) e = 0 := fun c e => by simp [D]
  have dz : ∀ e : Event, div (fun _ : Event => (0 : Space)) e = 0 := fun e => by
    unfold div; exact Finset.sum_eq_zero fun i _ => z _ e
  exact ⟨H, fun _ _ => ⟨rfl, rfl⟩, fun e _ i => ⟨z _ e, z _ e⟩, fun e _ => ⟨dz e, dz e⟩, fun e _ => ⟨(dz e).trans (by change (0 : ℝ) = 0 - _; simp), (dz e).trans (by change (0 : ℝ) = 0 - _; simp)⟩, fun _ _ j => j.elim0, fun _ _ j => j.elim0⟩

/-- the law with lam = 0 and no Lambda -/
def nul : Law := ⟨⟨1, 1, 1, 1, one_pos, one_pos, one_pos, one_pos⟩, fun _ => 1, fun _ => one_pos, 0, 0⟩
abbrev U1 : Opens ℝ := ⊤
abbrev z0 : Fin 0 → ℝ := fun _ => 0
lemma hmn : Home nul z0 z0 z0 (U1 : Set ℝ) (fun _ => 1) (fun _ => 0) (fun _ => 0) := still_home _ _ _ continuous_const rfl
lemma hm1 : Home one0 z0 z0 z0 (U1 : Set ℝ) (fun _ => 1) (fun _ => 0) (fun _ => 0) := still_home _ _ _ continuous_const rfl

section
variable {w : Law} (hh : Home w z0 z0 z0 (U1 : Set ℝ) (fun _ => 1) (fun _ => 0) (fun _ => 0))
lemma stA : (sky hh).A = 1 := S.ext' fun e he => by rw [v_A, map_one]
lemma stI : (sky hh).I = 1 := S.ext' fun e he => by rw [v_I, map_one, inv_one]
lemma stH : (sky hh).H = 0 := S.ext' fun e he => by rw [v_H, map_zero]; simp [hub]
end
lemma qq1 : qq q1 = 1 := by simp [qq, q1, Fin.sum_univ_three]

/-- the clock read by cos(q x) more -/
noncomputable def zc (e : Event) : ℝ := Real.cos (phase q1 e)
lemma zc_cd (e : Event) : ContDiffAt ℝ ∞ zc e := Real.contDiff_cos.contDiffAt.comp e (ph_cd q1).contDiffAt
lemma zc_beat : Beat q1 (U1 : Set ℝ) zc := ⟨fun _ => 1, fun _ => 0, fun e _ => by unfold zc; ring⟩
lemma xi_fair : Fair (U1 : Set ℝ) (fun _ => 0) zc := fun e _ => ⟨contDiffAt_const, zc_cd e⟩
lemma gam0 (T : Set ℝ) : Cross T fun _ _ _ => 0 := ⟨fun _ _ _ _ => contDiffAt_const, fun _ _ _ _ => rfl, fun _ _ => by simp, fun e _ j => by simp [D]⟩
lemma gam0w (T : Set ℝ) (a : ℝ → ℝ) : Waves T a fun _ _ _ => 0 := fun e _ i j => by
  have z : ∀ c : Fin 4, D c (fun _ : Event => (0 : ℝ)) = fun _ => 0 := fun c => by funext e; simp [D]
  simp [lap, z]
noncomputable def rc : Small 0 := bare (fun e => name (fun _ => 1) (fun _ => 0) zc e) nov

lemma name_symm (a : ℝ → ℝ) (xi : Event → Space) (ze : Event → ℝ) (e : Event) (i j : Fin 4) : name a xi ze e i j = name a xi ze e j i := by
  refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
  · rfl
  · rfl
  · rfl
  · change a (e 0) ^ 2 * (D i.succ (fun z => xi z j) e + D j.succ (fun z => xi z i) e) + (if i = j then _ else 0) = a (e 0) ^ 2 * (D j.succ (fun z => xi z i) e + D i.succ (fun z => xi z j) e) + (if j = i then _ else 0)
    simp only [eq_comm (a := i)]; ring
/-- its ten parts -/
lemma rc_part (i j : Fin 4) : (fun e => rc.h e i j) = Fin.cases (motive := fun _ => Event → ℝ) (Fin.cases (motive := fun _ => Event → ℝ) (fun e => -(2 * D 0 zc e)) (fun j e => -D j.succ zc e) j) (fun i => Fin.cases (motive := fun _ => Event → ℝ) (fun e => -D i.succ zc e) (fun _ _ => 0) j) i := by
  have z : ∀ (c : Fin 4) (e : Event) (l : Fin 3), D c (fun z : Event => (fun _ : Event => (0 : Space)) z l) e = 0 := fun c e l => by simp [D]
  funext e
  refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
  · rfl
  · change (1 : ℝ) ^ 2 * D 0 (fun z : Event => (fun _ : Event => (0 : Space)) z j) e - D j.succ zc e = -D j.succ zc e; rw [z]; ring
  · change (1 : ℝ) ^ 2 * D 0 (fun z : Event => (fun _ : Event => (0 : Space)) z i) e - D i.succ zc e = -D i.succ zc e; rw [z]; ring
  · change (1 : ℝ) ^ 2 * (D i.succ (fun z : Event => (fun _ : Event => (0 : Space)) z j) e + D j.succ (fun z : Event => (fun _ : Event => (0 : Space)) z i) e) + (if i = j then 2 * (1 : ℝ) * deriv (fun _ => (1 : ℝ)) (e 0) * zc e else 0) = 0
    rw [z, z]; simp
lemma zc_D (c : Fin 4) (e : Event) : D c zc e = -(qs q1 c * Real.sin (phase q1 e)) := (cosD (q := q1) c e).v
lemma rc_kept : Kept (U1 : Set ℝ) rc := by
  refine bare_kept (fun e _ i j => name_symm _ _ _ e i j) (fun i j e _ => ?_) (fun j => j.elim0) fun I _ _ => ⟨0, fun j => j.elim0⟩
  have c : ∀ c, ContDiffAt ℝ ∞ (D c zc) e := fun c => cd_D (zc_cd e) c
  change ContDiffAt ℝ ∞ (fun e => rc.h e i j) e
  rw [rc_part]
  refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
  · exact (contDiffAt_const.mul (c 0)).neg
  · exact (c _).neg
  · exact (c _).neg
  · exact contDiffAt_const
lemma rc_one : One q1 (U1 : Set ℝ) rc := by
  refine bare_one (fun i j => ?_) fun j => j.elim0
  change Beat q1 _ (fun e => rc.h e i j)
  rw [rc_part]
  have s : ∀ p : ℝ, ∀ c : Fin 4, Beat q1 (U1 : Set ℝ) fun e => -(p * D c zc e) := fun p c => ⟨fun _ => 0, fun _ => p * qs q1 c, fun e _ => by change -(p * D c zc e) = _; rw [zc_D]; ring⟩
  refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
  · exact s 2 0
  · simpa using s 1 j.succ
  · simpa using s 1 i.succ
  · exact beat0 _ _
lemma tilt_zero (a : ℝ → ℝ) (e : Event) : tilt a (fun _ _ _ => 0) e = 0 := by
  ext i j
  refine Fin.cases rfl (fun i => ?_) i; refine Fin.cases rfl (fun j => ?_) j
  exact mul_zero _
lemma rc_only : Only (U1 : Set ℝ) (fun _ => 1) (fun _ => 0) (fun _ => 0) (fun _ => 0) zc (fun _ _ _ => 0) rc := bare_only fun e _ => by rw [tilt_zero, zero_add]

section
variable {w : Law} (hh : Home w z0 z0 z0 (U1 : Set ℝ) (fun _ => 1) (fun _ => 0) (fun _ => 0))
lemma rc_named : Named (sky hh) (sx xi_fair) (sz xi_fair) (sgam (gam0 _)) (rip' hh rc_kept) := (named_iff hh rc_kept xi_fair (gam0 _)).1 rc_only.h
lemma sx0 : sx xi_fair = fun _ => 0 := funext fun i => S.ext' fun e he => by rw [map_zero]; rfl
lemma zc_ne : sz (T := U1) xi_fair ≠ 0 := fun h => by
  have := congrArg (ev (T := U1) (0 : Event) trivial) h
  rw [map_zero] at this
  have q : zc 0 = 0 := this
  simp [zc, phase] at q
lemma zc_bt : Bt q1 (sz (T := U1) xi_fair) := (bs_mk (T := U1) (fun e _ => zc_cd e) zc_beat).bt
end

theorem not_f1 : ¬ F1 := fun hF => by
  have A : Allows nul (spread z0 z0 z0) (U1 : Set ℝ) (lay (cosmos 0 (fun _ => 1) (fun _ => 0) (fun _ => 0)) rc) := n2 0 nul z0 z0 z0 _ _ _ _ _ zc _ rc hmn rc_kept xi_fair (gam0 _) (gam0w _ _) (Or.inl rfl) rc_only
  obtain ⟨xi, ze, gam, f, C, -, -, l, O⟩ := (hF nul z0 z0 z0 _ _ _ _ q1 rc hmn (by simp [nul]) q1_ne rc_kept rc_one).1 A
  have N := (named_iff hmn rc_kept f C).1 O.h
  have N0 := rc_named hmn
  have Z : sz f = 0 := S.ext' fun e he => by rw [map_zero]; exact l e he
  have x : dv (sx f) = 0 := by
    have a1 := N.sw; have a2 := N0.sw
    rw [stH, zero_mul, add_zero] at a1 a2
    rw [a1, sx0] at a2
    have : (1 / 3 : ℝ) • dv (sx f) = 0 := by rw [a2]; simp [dv]
    exact (smul_eq_zero.1 this).resolve_left (by norm_num)
  have a1 : ∀ i, d 0 (sx f i) = -d i.succ (sz xi_fair) := fun i => by
    have b1 := N.dr i; have b2 := N0.dr i
    rw [stA, Z, map_zero, sub_zero, one_pow, one_mul] at b1
    rw [stA, sx0, map_zero, mul_zero, zero_sub] at b2
    rw [← b1, b2]
  have y : dv (fun i => d 0 (sx f i)) = 0 := by rw [← d_dv, x, map_zero]
  have e1 : (fun i => d 0 (sx f i)) = fun i : Fin 3 => d i.succ (-sz xi_fair) := funext fun i => by rw [a1, map_neg]
  rw [e1, dv_grad, map_neg, zc_bt.lp, neg_neg, qq1, one_smul] at y
  exact zc_ne y

theorem not_f2 : ¬ F2 := fun hF => by
  have A : Allows one0 (spread z0 z0 z0) (U1 : Set ℝ) (lay (cosmos 0 (fun _ => 1) (fun _ => 0) (fun _ => 0)) rc) := hF 0 one0 z0 z0 z0 _ _ _ _ _ zc _ rc hm1 rc_kept xi_fair (gam0 _) (gam0w _ _) rc_only
  have E := (eqs_iff hm1 rc_kept fun _ _ => ⟨rfl, rfl⟩).1 ((n1 0 one0 z0 z0 z0 _ _ _ _ rc hm1 rc_kept).1 A)
  have N := rc_named hm1
  have o := sky_ok hm1
  have d0 : dv (sx (T := U1) xi_fair) = 0 := by rw [sx0]; simp [dv]
  have s : (rip' hm1 rc_kept).sp (sky hm1) = -sz xi_fair := by
    rw [n_sp o N, d0, stH, stI, zc_bt.lp, qq1]
    have : (sky hm1).lam = 1 := rfl
    rw [this]; simp
  have z : ∀ i : Fin 3, d i.succ (sz (T := U1) xi_fair) = 0 := fun i => by
    have h := E.shift i
    have c : (rip' hm1 rc_kept).cb i = 0 := by rw [n_cb o N (flatw (gam0 _)), d0, sx0]; simp
    have r : (rip' hm1 rc_kept).dr i = -d i.succ (sz xi_fair) := by rw [N.dr, sx0]; simp
    rw [s, c, r, n_ddr o N, d0, map_neg, map_sub, map_neg, d_lp] at h
    simp only [map_zero, mul_zero, zero_sub, sub_self, smul_zero, add_zero, sub_zero, Finset.univ_eq_empty, Finset.sum_empty] at h
    exact neg_eq_zero.1 h
  exact zc_ne (zc_bt.zero_of q1_ne z)

/-! ### a wave that goes with light -/
noncomputable def go (e : Event) (i j : Fin 3) : ℝ := Real.cos (phase q1 e - 1 * e 0) * plus i j
lemma go_ok : Cross (U1 : Set ℝ) go ∧ Waves (U1 : Set ℝ) (fun _ => 1) go := by
  obtain ⟨C, A⟩ := w4_still (w := one0) z0 z0 z0 continuous_const rfl Real.cos q1 plus 1 Real.contDiff_cos q1_norm plus_plain
  exact ⟨C, (solo hm1 C).1 (A.2 (Or.inl (by norm_num)))⟩
noncomputable def rg : Small 0 := bare (fun e => tilt (fun _ => 1) go e) nov
lemma rg_kept : Kept (U1 : Set ℝ) rg := by
  refine bare_kept (fun e he i j => ?_) (fun i j e he => tilt_cd (T := (U1 : Set ℝ)) (fun _ _ => contDiffAt_const) go_ok.1.smooth he i j) (fun j => j.elim0) fun I _ _ => ⟨0, fun j => j.elim0⟩
  refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
  · rfl
  · rfl
  · rfl
  · change (1 : ℝ) ^ 2 * go e i j = 1 ^ 2 * go e j i; rw [go_ok.1.symm e he]
lemma go_beat (i j : Fin 3) : Beat q1 (U1 : Set ℝ) fun e => go e i j := ⟨fun t => Real.cos t * plus i j, fun t => Real.sin t * plus i j, fun e _ => by change Real.cos (phase q1 e - 1 * e 0) * plus i j = _; rw [one_mul, Real.cos_sub]; ring⟩
lemma rg_one : One q1 (U1 : Set ℝ) rg := by
  refine bare_one (fun i j => ?_) fun j => j.elim0
  refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
  · exact beat0 _ _
  · exact beat0 _ _
  · exact beat0 _ _
  · obtain ⟨c, s, h⟩ := go_beat i j
    exact ⟨c, s, fun e he => by change (1 : ℝ) ^ 2 * go e i j = _; rw [one_pow, one_mul]; exact h e he⟩
lemma no_fair : Fair (U1 : Set ℝ) (fun _ => 0) fun _ => 0 := fun _ _ => ⟨contDiffAt_const, contDiffAt_const⟩
lemma name_zero (e : Event) : name (fun _ => 1) (fun _ => 0) (fun _ => 0) e = 0 := by
  have z : ∀ (c : Fin 4) (l : Fin 3), D c (fun z : Event => (fun _ : Event => (0 : Space)) z l) e = 0 := fun c l => by simp [D]
  have z' : ∀ c : Fin 4, D c (fun _ : Event => (0 : ℝ)) e = 0 := fun c => by simp [D]
  ext i j
  refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
  · change -(2 * D 0 (fun _ : Event => (0 : ℝ)) e) = 0; rw [z']; ring
  · change (1 : ℝ) ^ 2 * D 0 (fun z : Event => (fun _ : Event => (0 : Space)) z j) e - D j.succ (fun _ : Event => (0 : ℝ)) e = 0; rw [z, z']; ring
  · change (1 : ℝ) ^ 2 * D 0 (fun z : Event => (fun _ : Event => (0 : Space)) z i) e - D i.succ (fun _ : Event => (0 : ℝ)) e = 0; rw [z, z']; ring
  · change (1 : ℝ) ^ 2 * (D i.succ (fun z : Event => (fun _ : Event => (0 : Space)) z j) e + D j.succ (fun z : Event => (fun _ : Event => (0 : Space)) z i) e) + (if i = j then 2 * (1 : ℝ) * deriv (fun _ => (1 : ℝ)) (e 0) * 0 else 0) = 0
    rw [z, z]; simp
lemma rg_only : Only (U1 : Set ℝ) (fun _ => 1) (fun _ => 0) (fun _ => 0) (fun _ => 0) (fun _ => 0) go rg := bare_only fun e _ => by rw [name_zero, add_zero]

theorem not_f3 : ¬ F3 := fun hF => by
  have A : Allows one0 (spread z0 z0 z0) (U1 : Set ℝ) (lay (cosmos 0 (fun _ => 1) (fun _ => 0) (fun _ => 0)) rg) :=
    n2 0 one0 z0 z0 z0 _ _ _ _ _ _ _ rg hm1 rg_kept no_fair go_ok.1 go_ok.2 (Or.inr fun e _ i => by simp [D]) rg_only
  obtain ⟨xi, ze, f, l, O⟩ := (hF one0 z0 z0 z0 _ _ _ _ q1 rg hm1 one0_k.ne' q1_ne rg_kept rg_one).1 A
  have N := (named_iff hm1 rg_kept f (gam0 _)).1 O.h
  have N0 := (named_iff hm1 rg_kept no_fair go_ok.1).1 rg_only.h
  have Z : sz f = 0 := S.ext' fun e he => by rw [map_zero]; exact l one_ne_zero e he
  have X0 : sx no_fair = fun _ => 0 := funext fun i => S.ext' fun e he => by rw [map_zero]; rfl
  have Z0 : sz no_fair = 0 := S.ext' fun e he => by rw [map_zero]; rfl
  have g0 : ∀ i j, sgam (T := U1) (gam0 _) i j = 0 := fun i j => S.ext' fun e he => by rw [map_zero]; rfl
  have a1 : ∀ i, d 0 (sx f i) = 0 := fun i => by
    have b1 := N.dr i; have b2 := N0.dr i
    rw [stA, Z, map_zero, sub_zero, one_pow, one_mul] at b1
    rw [stA, X0, Z0, map_zero, map_zero, mul_zero, sub_zero] at b2
    rw [← b1, b2]
  have s : sgam go_ok.1 1 1 = d (1 : Fin 3).succ (sx f 1) + d (1 : Fin 3).succ (sx f 1) - (2 / 3 : ℝ) • dv (sx f) := by
    have b1 := N.sk 1 1; have b2 := N0.sk 1 1
    rw [g0, zero_add, if_pos rfl] at b1
    rw [X0, if_pos rfl] at b2
    rw [← b1, b2]; simp [dv]
  have t : d 0 (sgam go_ok.1 1 1) = 0 := by
    have dx : dv (fun i => d 0 (sx f i)) = 0 := by simp only [a1]; simp [dv]
    rw [s, map_sub, map_add, map_smul, d_comm 0 (1 : Fin 3).succ, a1, d_dv, dx]; simp
  have W := (waves_iff hm1 go_ok.1).1 go_ok.2 1 1
  have b : Bt q1 (sgam go_ok.1 1 1) := (bs_mk (T := U1) (go_ok.1.smooth 1 1) (go_beat 1 1)).bt
  unfold Rip.ch at W
  rw [t, stI, b.lp, qq1] at W
  have z : sgam go_ok.1 1 1 = 0 := by rw [← W]; simp
  have := congrArg (ev (T := U1) (0 : Event) trivial) z
  rw [map_zero] at this
  have q : go 0 1 1 = 0 := this
  simp [go, phase, plus] at q

/-! ### the whole universe a little larger, faster and faster: no wave -/
noncomputable def hw (e : Event) : Tab := fun i j => Fin.cases (motive := fun _ => ℝ) 0 (fun i => Fin.cases (motive := fun _ => ℝ) 0 (fun j => if i = j then 2 * e 0 else 0) j) i
noncomputable def rw' : Small 0 := bare hw nov
lemma rw_kept : Kept (U1 : Set ℝ) rw' := by
  refine bare_kept (fun e _ i j => ?_) (fun i j e _ => ?_) (fun j => j.elim0) fun I _ _ => ⟨0, fun j => j.elim0⟩
  · refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
    · rfl
    · rfl
    · rfl
    · change (if i = j then 2 * e 0 else 0) = if j = i then 2 * e 0 else 0; simp only [eq_comm]
  · refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j
    · exact contDiffAt_const
    · exact contDiffAt_const
    · exact contDiffAt_const
    · change ContDiffAt ℝ ∞ (fun e : Event => if i = j then 2 * e 0 else 0) e
      split_ifs
      · exact contDiffAt_const.mul (contDiffAt_pi.1 contDiffAt_id 0)
      · exact contDiffAt_const
lemma rw_one : One 0 (U1 : Set ℝ) rw' := by
  refine bare_one (fun i j => ⟨fun t => hw (Fin.cons t fun _ => 0) i j, fun _ => 0, fun e _ => ?_⟩) fun j => j.elim0
  have : phase 0 e = 0 := by simp [phase]
  rw [this, Real.cos_zero, mul_one, zero_mul, add_zero]
  refine Fin.cases ?_ (fun i => ?_) i <;> refine Fin.cases ?_ (fun j => ?_) j <;> rfl

theorem not_f5 : ¬ F5 := fun hF => by
  have o := sky_ok hm1
  have sw0 : ∀ e : Event, swell (fun _ => 1) rw' e = e 0 := fun e => by
    unfold swell
    have : ∀ i : Fin 3, rw'.h e i.succ i.succ = 2 * e 0 := fun i => if_pos rfl
    simp only [this, Fin.sum_univ_three]; ring
  have ci : ∀ s ∈ U1, ContDiffAt ℝ ∞ (fun t : ℝ => t) s := fun s _ => contDiffAt_id
  have r1 : (rip' hm1 rw_kept).tk = 0 := S.ext' fun e he => by rw [v_tk, map_zero]; change -(0 : ℝ) / 2 = 0; norm_num
  have r2 : ∀ i, (rip' hm1 rw_kept).dr i = 0 := fun i => S.ext' fun e he => by rw [v_dr, map_zero]; rfl
  have r2' : dv (rip' hm1 rw_kept).dr = 0 := by unfold dv; simp only [r2, map_zero, Finset.sum_const_zero]
  have r3 : (rip' hm1 rw_kept).sw = tm (fun t => t) ci := S.ext' fun e he => by rw [v_sw, ev_tm]; exact sw0 e
  have r4 : ∀ i j, (rip' hm1 rw_kept).sk i j = 0 := fun i j => S.ext' fun e he => by
    rw [v_sk, map_zero]; unfold skew; rw [sw0]
    change (if i = j then 2 * e 0 else 0) / (1 : ℝ) ^ 2 - (if i = j then 2 * e 0 else 0) = 0; simp
  have r5 : ∀ i, (rip' hm1 rw_kept).cb i = 0 := fun i => by unfold Rip.cb dv; simp only [r4, map_zero, Finset.sum_const_zero]
  have r5' : dv (rip' hm1 rw_kept).cb = 0 := by unfold dv; simp only [r5, map_zero, Finset.sum_const_zero]
  have r6 : ∀ i, (rip' hm1 rw_kept).hl (sky hm1) i = 0 := fun i => by unfold Rip.hl; rw [r2, map_zero, mul_zero, add_zero]
  have r6' : dv ((rip' hm1 rw_kept).hl (sky hm1)) = 0 := by unfold dv; simp only [r6, map_zero, Finset.sum_const_zero]
  have d1 : ∀ i : Fin 3, d i.succ (tm (T := U1) (fun t => t) ci) = 0 := fun i => d_tm i ci
  have one : d 0 (tm (T := U1) (fun t => t) ci) = 1 := S.ext' fun e he => by rw [d0_tm, ev_tm, map_one]; simp
  have done : ∀ c : Fin 4, d c (1 : S U1) = 0 := fun c => S.ext' fun e he => by
    rw [ev_slope (G := fun _ => 1) (fun e he => map_one _), map_zero]; simp [D]
  have r7 : (rip' hm1 rw_kept).sp (sky hm1) = (2 + 3 * (sky hm1).lam) • (1 : S U1) := by unfold Rip.sp; rw [r2', r3, r1, one]; simp
  have L : lp' (tm (T := U1) (fun t => t) ci) = 0 := by rw [← lp_eq]; unfold lp; simp only [d1, map_zero, Finset.sum_const_zero]
  have zz : ∀ c : Fin 4, ∀ e : Event, D c (fun _ : Event => (0 : ℝ)) e = 0 := fun c e => by simp [D]
  have E : (rip' hm1 rw_kept).Eqs (sky hm1) := by
    refine ⟨?_, fun i => ?_, fun i j => ?_, fun j => j.elim0, fun i => ⟨?_, ?_⟩, ⟨?_, ?_⟩, ?_, ?_⟩
    · rw [r3, r2', r5', L, stH]; simp
    · rw [r7, r2, r2', r5, map_smul, done]; simp
    · unfold Rip.spc Rip.bk Rip.ch
      rw [r4, r5, r5, r6, r6, r6', r5', r7, r1, r3, zero_add, d1, L, stH, map_smul, done]; simp
    · exact S.ext' fun e he => by rw [map_zero]; exact (ev_slope (G := fun _ => (0 : ℝ)) (fun _ _ => rfl) i.succ e he).trans (zz _ e)
    · exact S.ext' fun e he => by rw [map_zero]; exact (ev_slope (G := fun _ => (0 : ℝ)) (fun _ _ => rfl) i.succ e he).trans (zz _ e)
    all_goals refine S.ext' fun e he => ?_
    · rw [map_zero]; exact (ev_dive (G := fun _ _ => (0 : ℝ)) (fun _ _ _ => rfl) e he).trans (Finset.sum_eq_zero fun i _ => zz _ e)
    · rw [map_zero]; exact (ev_dive (G := fun _ _ => (0 : ℝ)) (fun _ _ _ => rfl) e he).trans (Finset.sum_eq_zero fun i _ => zz _ e)
    · simp only [Finset.univ_eq_empty, Finset.sum_empty, mul_zero, zero_smul, add_zero]
      exact ((ev_dive (G := fun _ _ => (0 : ℝ)) (fun _ _ _ => rfl) e he).trans (Finset.sum_eq_zero fun i _ => zz _ e)).trans rfl
    · simp only [Finset.univ_eq_empty, Finset.sum_empty, mul_zero, zero_smul, add_zero]
      exact ((ev_dive (G := fun _ _ => (0 : ℝ)) (fun _ _ _ => rfl) e he).trans (Finset.sum_eq_zero fun i _ => zz _ e)).trans rfl
  have A := (n1 0 one0 z0 z0 z0 _ _ _ _ rw' hm1 rw_kept).2 ((eqs_iff hm1 rw_kept fun _ _ => ⟨rfl, rfl⟩).2 E)
  obtain ⟨xi, ze, gam, f, C, -, -, l, O⟩ := (hF one0 z0 z0 z0 _ _ _ _ 0 rw' hm1 one0_k.ne' rw_kept rw_one).1 A
  have N := (named_iff hm1 rw_kept f C).1 O.h
  have Z : sz f = 0 := S.ext' fun e he => by rw [map_zero]; exact l one_ne_zero e he
  have a1 : ∀ i, d 0 (sx f i) = 0 := fun i => by
    have b1 := N.dr i
    rw [stA, Z, map_zero, sub_zero, one_pow, one_mul, r2] at b1; exact b1.symm
  have b := congrArg (d 0) N.sw
  rw [r3, one, Z, mul_zero, add_zero, map_smul, d_dv, show (fun i => d 0 (sx f i)) = fun _ => 0 from funext a1] at b
  have := congrArg (ev (T := U1) (0 : Event) trivial) b
  simp [dv] at this
end LCC6
