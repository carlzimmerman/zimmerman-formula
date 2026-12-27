import LCC19_Moment
import LCC19_Acts
/-! TWO MOTIONS THAT JOIN ARE ONE. Beside the frozen text; proved after it. X10 asks that the action be stationary under all changes that vanish near the moments Z. Here: for that it is enough that it is so before the moment and after it, each by itself. A change that vanishes near the moment is the sum of one before and one after it, and the first change of the action is a sum too. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC19.Whole
open LCC1 LCC2 LCC3 LCC13
open LCC4 (HasD D_near spot_emb emb)
open LCC9 (spread Glued)
open LCC10 (Shape Real3 mix)

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t0 : ℝ} {S : Story k}

/-- the part of a change before t0, and the part after it -/
noncomputable def early (t0 : ℝ) {E : Type*} [Zero E] (f : Event → E) (e : Event) : E := if e 0 < t0 then f e else 0
noncomputable def late (t0 : ℝ) {E : Type*} [Zero E] (f : Event → E) (e : Event) : E := if t0 < e 0 then f e else 0

section parts
variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {f : Event → E}
lemma before_open (t0 : ℝ) : IsOpen {z : Event | z 0 < t0} := isOpen_lt (by fun_prop) continuous_const
lemma after_open (t0 : ℝ) : IsOpen {z : Event | t0 < z 0} := isOpen_lt continuous_const (by fun_prop)
lemma early_late (hf : LCC3.Bump (J \ {t0}) f) (e : Event) : early t0 f e + late t0 f e = f e := by
  unfold early late
  rcases lt_trichotomy (e 0) t0 with h | h | h
  · rw [ite_eq_left h, ite_eq_right h.not_gt, add_zero]
  · have z : f e = 0 := image_eq_zero_of_notMem_tsupport fun q => (hf.2.2 e q).2 h
    rw [ite_eq_right h.not_lt, ite_eq_right h.symm.not_lt, z, add_zero]
  · rw [ite_eq_right h.not_gt, ite_eq_left h, zero_add]
lemma early_bump (hf : LCC3.Bump (J \ {t0}) f) : LCC3.Bump (J ∩ Iio t0) (early t0 f) := by
  have far : ∀ e : Event, ¬ e 0 < t0 → early t0 f =ᶠ[𝓝 e] fun _ => 0 := fun e he => by
    rcases eq_or_ne (e 0) t0 with h | h
    · filter_upwards [near0 fun q => (hf.2.2 e q).2 h] with z hz
      unfold early; split_ifs
      · exact hz
      · rfl
    · filter_upwards [(after_open t0).mem_nhds (show t0 < e 0 from lt_of_le_of_ne (not_lt.1 he) h.symm)] with z hz
      exact ite_eq_right (lt_asymm hz)
  refine ⟨contDiff_iff_contDiffAt.2 fun e => ?_, hf.2.1.mono fun e he => ?_, fun e he => ?_⟩
  · by_cases h : e 0 < t0
    · refine hf.1.contDiffAt.congr_of_eventuallyEq ?_
      filter_upwards [(before_open t0).mem_nhds h] with z hz using ite_eq_left hz
    · exact contDiffAt_const.congr_of_eventuallyEq (far e h)
  · intro q; apply he; unfold early; rw [q, ite_self]
  · have sub : tsupport (early t0 f) ⊆ tsupport f := closure_mono fun e he q => he (by unfold early; rw [q, ite_self])
    exact ⟨(hf.2.2 e (sub he)).1, by_contra fun h => notMem_tsupport_iff_eventuallyEq.2 (far e h) he⟩
lemma late_bump (hf : LCC3.Bump (J \ {t0}) f) : LCC3.Bump (J ∩ Ioi t0) (late t0 f) := by
  have far : ∀ e : Event, ¬ t0 < e 0 → late t0 f =ᶠ[𝓝 e] fun _ => 0 := fun e he => by
    rcases eq_or_ne (e 0) t0 with h | h
    · filter_upwards [near0 fun q => (hf.2.2 e q).2 h] with z hz
      unfold late; split_ifs
      · exact hz
      · rfl
    · filter_upwards [(before_open t0).mem_nhds (show e 0 < t0 from lt_of_le_of_ne (not_lt.1 he) h)] with z hz
      exact ite_eq_right (lt_asymm hz)
  refine ⟨contDiff_iff_contDiffAt.2 fun e => ?_, hf.2.1.mono fun e he => ?_, fun e he => ?_⟩
  · by_cases h : t0 < e 0
    · refine hf.1.contDiffAt.congr_of_eventuallyEq ?_
      filter_upwards [(after_open t0).mem_nhds h] with z hz using ite_eq_left hz
    · exact contDiffAt_const.congr_of_eventuallyEq (far e h)
  · intro q; apply he; unfold late; rw [q, ite_self]
  · have sub : tsupport (late t0 f) ⊆ tsupport f := closure_mono fun e he q => he (by unfold late; rw [q, ite_self])
    exact ⟨(hf.2.2 e (sub he)).1, by_contra fun h => notMem_tsupport_iff_eventuallyEq.2 (far e h) he⟩
end parts

/-! ### the first change of the action is a sum over the two parts -/
lemma Ia_add {f g : Event → Chg} (hf : ContDiff ℝ ∞ f) (hg : ContDiff ℝ ∞ g) (e : Event) : Ia w K S (fun e => f e + g e) e = Ia w K S f e + Ia w K S g e := by
  have sl : slo (fun e => f e + g e) e = slo f e + slo g e := by
    funext c
    show fderiv ℝ (fun e => f e + g e) e (Pi.single c 1) = fderiv ℝ f e (Pi.single c 1) + fderiv ℝ g e (Pi.single c 1)
    rw [fderiv_fun_add (hf.differentiable (by simp) e) (hg.differentiable (by simp) e)]; rfl
  have a : see (f e + g e, slo (fun e => f e + g e) e) = see (f e, slo f e) + see (g e, slo g e) := by rw [sl, ← map_add]; rfl
  have b : ∀ j, ((0 : ℝ × ℝ × Space), see1 (f (spot (S.F.v j) e) + g (spot (S.F.v j) e))) = ((0 : ℝ × ℝ × Space), see1 (f (spot (S.F.v j) e))) + ((0 : ℝ × ℝ × Space), see1 (g (spot (S.F.v j) e))) := fun j => by
    rw [map_add]; refine Prod.ext ?_ rfl
    show (0 : ℝ × ℝ × Space) = 0 + 0; rw [add_zero]
  unfold Ia
  rw [a]; simp only [b]; simp only [map_add]
  rw [Finset.sum_add_distrib]; ring

section sums
variable (hA : 0 < A) (hK : Stuff K A) (M : Fits w J A S)
include hA hK M
/-- stationary under two changes: stationary under their sum -/
theorem sum_all {f g : Event → Chg} (hf : LCC3.Bump J f) (hg : LCC3.Bump J g)
    (a : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (chF S.F f s) (chL S.l f s)) 0 0) (b : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (chF S.F g s) (chL S.l g s)) 0 0) :
    HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (chF S.F (fun e => f e + g e) s) (chL S.l (fun e => f e + g e) s)) 0 0 := by
  have hs : LCC3.Bump J fun e => f e + g e := ⟨hf.1.add hg.1, hf.2.1.add hg.2.1, fun e he => (tsupport_add f g he).elim (hf.2.2 e) (hg.2.2 e)⟩
  have If := Ia_nice hA hK M hf; have Ig := Ia_nice hA hK M hg
  have z : ∫ e, Ia w K S (fun e => f e + g e) e = 0 := by
    simp only [Ia_add hf.1 hg.1]
    rw [integral_add (If.1.integrable_of_hasCompactSupport If.2) (Ig.1.integrable_of_hasCompactSupport Ig.2), ← a.unique (first_all hA hK M hf), ← b.unique (first_all hA hK M hg), add_zero]
  have c := first_all hA hK M hs
  rwa [z] at c
/-- a change of one field, away from t0: if the action is stationary under its part before t0 and under its part after it, it is so under the whole -/
lemma two_parts {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] {p : E → Chg} (cp : ContDiff ℝ ∞ p) (sp : ∀ x y, p (x + y) = p x + p y)
    {F : (Event → E) → ℝ → World k} {L : (Event → E) → ℝ → Event → Space} (hF : ∀ g s, F g s = chF S.F (fun e => p (g e)) s) (hL : ∀ g s, L g s = chL S.l (fun e => p (g e)) s) {g : Event → E} (hg : LCC3.Bump (J \ {t0}) g)
    (a : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (F (early t0 g) s) (L (early t0 g) s)) 0 0) (b : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (F (late t0 g) s) (L (late t0 g) s)) 0 0) :
    HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l (F g s) (L g s)) 0 0 := by
  have p0 : p 0 = 0 := by have := sp 0 0; rw [add_zero] at this; exact left_eq_add.1 this
  simp only [hF, hL] at a b ⊢
  have c := sum_all hA hK M (bump_map cp p0 (bump_mono inter_subset_left (early_bump hg))) (bump_map cp p0 (bump_mono inter_subset_left (late_bump hg))) a b
  have e : (fun e => p (early t0 g e) + p (late t0 g e)) = fun e => p (g e) := funext fun e => by rw [← sp, early_late hg]
  rwa [e] at c
end sums
macro "one_plus" : tactic => `(tactic| (intro x y; simp [Prod.mk_add_mk]))

/-! ### the places of matter -/
lemma Iv_add {V U : Event → Space} (hV : ContDiff ℝ ∞ V) (hU : ContDiff ℝ ∞ U) (j : Fin k) (e : Event) : Iv K S j (fun e => V e + U e) e = Iv K S j V e + Iv K S j U e := by
  have dV := hV.differentiable (by simp) e; have dU := hU.differentiable (by simp) e
  have d : dash (fun e => V e + U e) e = dash V e + dash U e := by rw [dash_eq (dV.fun_add dU), dash_eq dV, dash_eq dU, fderiv_fun_add dV dU]; rfl
  have a : (((0, 0, dash (fun e => V e + U e) e), emb (V e + U e)) : (ℝ × ℝ × Space) × Event) = ((0, 0, dash V e), emb (V e)) + ((0, 0, dash U e), emb (U e)) := by
    rw [d, map_add]
    refine Prod.ext (Prod.ext ?_ (Prod.ext ?_ rfl)) rfl
    · show (0 : ℝ) = 0 + 0; ring
    · show (0 : ℝ) = 0 + 0; ring
  unfold Iv; rw [a, map_add]
theorem parts_v (hK : Stuff K A) (M : Fits w J A S) (oJ : IsOpen J) {V : Event → Space} (hV : LCC3.Bump (J \ {t0}) V) (j : Fin k)
    (a : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • early t0 V e } S.l) 0 0)
    (b : HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • late t0 V e } S.l) 0 0) :
    HasDerivAt (fun s : ℝ => LCC12.change w K S.F S.l { S.F with v := Function.update S.F.v j fun e => S.F.v j e + s • V e } S.l) 0 0 := by
  have B1 := bump_mono inter_subset_left (early_bump hV); have B2 := bump_mono inter_subset_left (late_bump hV)
  have I1 := (Iv_nice hK M B1 j).1; have I2 := (Iv_nice hK M B2 j).1
  have e : V = fun e => early t0 V e + late t0 V e := funext fun e => (early_late hV e).symm
  have z : ∫ e, Iv K S j V e = 0 := by
    have h1 := a.unique (first_v hK M B1 oJ j); have h2 := b.unique (first_v hK M B2 oJ j)
    rw [e]; simp only [Iv_add B1.1 B2.1]
    rw [integral_add (I1.1.integrable_of_hasCompactSupport I1.2) (I2.1.integrable_of_hasCompactSupport I2.2)]
    linarith
  have c := first_v hK M (bump_mono sdiff_subset hV) oJ j
  rwa [z, neg_zero] at c

/-! ### all fields -/
lemma early_tab (H : Event → Tab) (a b : Fin 4) : (fun e => early t0 H e a b) = early t0 fun e => H e a b := by funext e; unfold early; split_ifs <;> rfl
lemma late_tab (H : Event → Tab) (a b : Fin 4) : (fun e => late t0 H e a b) = late t0 fun e => H e a b := by funext e; unfold late; split_ifs <;> rfl
theorem steady_two (hA : 0 < A) (hK : Stuff K A) (M : Fits w J A S) (oJ : IsOpen J) (a : LCC12.Steady w K (J ∩ Iio t0) S.F S.l) (b : LCC12.Steady w K (J ∩ Ioi t0) S.F S.l) :
    LCC12.Steady w K (J \ {t0}) S.F S.l where
  metric H hs hb := two_parts (g := fun e => ((fun a b => H e a b) : TT)) hA hK M (p := fun x : TT => ((x, 0, 0, 0) : Chg)) (by fun_prop) (by one_plus) (F := fun g s => { S.F with g := fun e => S.F.g e + s • Matrix.of (g e) }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) (tab_bump hb)
    (by
      have := a.metric (early t0 H) (fun e => by unfold early; split_ifs; exacts [hs e, Matrix.isSymm_zero]) fun i j => by rw [early_tab]; exact early_bump (hb i j)
      convert this using 8; unfold early; split_ifs <;> rfl)
    (by
      have := b.metric (late t0 H) (fun e => by unfold late; split_ifs; exacts [hs e, Matrix.isSymm_zero]) fun i j => by rw [late_tab]; exact late_bump (hb i j)
      convert this using 8; unfold late; split_ifs <;> rfl)
  y g hg := two_parts hA hK M (p := fun x : ℝ => ((0, (x, 0, 0, 0), 0, 0) : Chg)) (by fun_prop) (by one_plus) (F := fun g s => { S.F with y := fun e => S.F.y e + s * g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg (a.y _ (early_bump hg)) (b.y _ (late_bump hg))
  nu g hg := two_parts hA hK M (p := fun x : ℝ => ((0, (0, x, 0, 0), 0, 0) : Chg)) (by fun_prop) (by one_plus) (F := fun g s => { S.F with nu := fun e => S.F.nu e + s * g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg (a.nu _ (early_bump hg)) (b.nu _ (late_bump hg))
  kap g hg := two_parts hA hK M (p := fun x : ℝ => ((0, (0, 0, x, 0), 0, 0) : Chg)) (by fun_prop) (by one_plus) (F := fun g s => { S.F with kap := fun e => S.F.kap e + s * g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg (a.kap _ (early_bump hg)) (b.kap _ (late_bump hg))
  mu g hg := two_parts hA hK M (p := fun x : ℝ => ((0, (0, 0, 0, x), 0, 0) : Chg)) (by fun_prop) (by one_plus) (F := fun g s => { S.F with mu := fun e => S.F.mu e + s * g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg (a.mu _ (early_bump hg)) (b.mu _ (late_bump hg))
  P g hg := two_parts hA hK M (p := fun x : Space => ((0, 0, (x, 0, 0, 0), 0) : Chg)) (by fun_prop) (by one_plus) (F := fun g s => { S.F with P := fun e => S.F.P e + s • g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg (a.P _ (early_bump hg)) (b.P _ (late_bump hg))
  Q g hg := two_parts hA hK M (p := fun x : Space => ((0, 0, (0, x, 0, 0), 0) : Chg)) (by fun_prop) (by one_plus) (F := fun g s => { S.F with Q := fun e => S.F.Q e + s • g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg (a.Q _ (early_bump hg)) (b.Q _ (late_bump hg))
  Z g hg := two_parts hA hK M (p := fun x : Space => ((0, 0, (0, 0, x, 0), 0) : Chg)) (by fun_prop) (by one_plus) (F := fun g s => { S.F with Z := fun e => S.F.Z e + s • g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg (a.Z _ (early_bump hg)) (b.Z _ (late_bump hg))
  Xi g hg := two_parts hA hK M (p := fun x : Space => ((0, 0, (0, 0, 0, x), 0) : Chg)) (by fun_prop) (by one_plus) (F := fun g s => { S.F with Xi := fun e => S.F.Xi e + s • g e }) (L := fun _ _ => S.l)
    (fun g s => by one_field) (fun g s => by funext e; simp [chL]) hg (a.Xi _ (early_bump hg)) (b.Xi _ (late_bump hg))
  v j V hV := parts_v hK M oJ hV j (a.v j _ (early_bump hV)) (b.v j _ (late_bump hV))
  helper g hg := two_parts hA hK M (p := fun x : Space => ((0, 0, 0, x) : Chg)) (by fun_prop) (by one_plus) (F := fun _ _ => S.F) (L := fun g s e => S.l e + s • g e)
    (fun g s => by one_field) (fun g s => rfl) hg (a.helper _ (early_bump hg)) (b.helper _ (late_bump hg))
end LCC19.Whole

namespace LCC19
open LCC1 LCC2 LCC3 LCC13 Whole
/-- TWO MOTIONS THAT JOIN ARE ONE. If the fields are as smooth at all times of J as `Fits` asks, and they are a motion before the moment t0 and a motion after it, then they are a motion at all times of J, t0 among them -/
theorem join {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A t0 : ℝ} {S : Story k} (oJ : IsOpen J) (hA : 0 < A) (hK : Stuff K A) (F : Fits w J A S)
    (before : Motion w K (J ∩ Iio t0) A S) (after : Motion w K (J ∩ Ioi t0) A S) : Motion w K J A S :=
  x10 k w K J {t0} A S oJ (finite_singleton t0) hA hK F (steady_two hA hK F oJ before.obeys after.obeys)
/-- ACROSS THE MOMENT, said once more with `join`: two worlds of flat sheets (LCC18's `Sheets`) of the same stuff; each obeys the action before the moment t0 and after it, and passes it as smoothly as `Fits` asks. If they are in the same state at one moment t, before t0 or after it, they are one at all times of J, and the push acts at the same events in both. All else that is asked is asked as in X1 -/
theorem across {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A B t t0 : ℝ} {S S' : Story k} (oJ : IsOpen J) (cJ : IsPreconnected J) (ht : t ∈ J) (hA : 0 < A) (hK : Stuff K A) (hC : LCC15.Carried K B)
    (thr : ∀ e, e 0 ∈ J → ContDiffAt ℝ 2 w.thr (S.F.mu e)) (F : Fits w J A S) (F' : Fits w J A S') (before : Motion w K (J ∩ Iio t0) A S) (after : Motion w K (J ∩ Ioi t0) A S)
    (before' : Motion w K (J ∩ Iio t0) A S') (after' : Motion w K (J ∩ Ioi t0) A S') (f : LCC18.Sheets K J S) (f' : LCC18.Sheets K J S') (L : LCC15.Look K t S S') (P : ∀ s ∈ J, Pace A s S S') (W : ∀ s ∈ J, LCC15.Within w K A s S) :
    (∀ s ∈ J, LCC15.One w K s S S') ∧ ∀ e, e 0 ∈ J → (Acts w S' e ↔ Acts w S e) :=
  have M := join oJ hA hK F before after
  have M' := join oJ hA hK F' before' after'
  ⟨h1 k w K J A B t S S' oJ cJ ht hA hK hC thr M M' f f' L P W, x7.2 k w K J A B t S S' oJ cJ ht hA hK hC thr M M' f f' L P W⟩
end LCC19
