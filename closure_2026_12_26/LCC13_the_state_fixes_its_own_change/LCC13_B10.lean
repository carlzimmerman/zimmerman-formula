import LCC13_B7
/-! Numbers of a whole slice: the volumes part to the second order only, so do the even numbers; the limits of C1 and C5. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.Lim
set_option linter.unusedVariables false
open LCC1 LCC2 LCC3
open LCC4 (D_near emb along_emb spot_emb emb_norm)
open LCC9 (Glued cube cube_compact door)
open LCC10 hiding Same Bump
open LCC11 (hold hold_self hold_cd hold_s hold_0)
variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ} {e : Event}
noncomputable def c5v (S S' : Story k) (t : ℝ) (e : Event) : ℝ := -48 * (S.root e * S.F.nu e * S.Y e * tau S S' t e ^ 2)
/-- what depends on the time alone -/
lemma Ord.time {n : ℕ} {f : ℝ → ℝ} {c : ℝ} (h : Tendsto (fun u => f u / (u - t) ^ n) (𝓝[≠] t) (𝓝 c)) (he : e 0 = t) : Ord n e (fun z => f (z 0)) c := by
  subst he
  exact ⟨h.comp (tendsto_nhdsWithin_iff.2 ⟨((continuous_apply (0 : Fin 4)).tendsto e).mono_left (nr_le e), (nr_ne e).mono fun z hz => sub_ne_zero.1 hz⟩)⟩

namespace Pr
variable (P : Pr w K J A t S S')
include P
lemma tau_bdd : ∃ B, 0 ≤ B ∧ ∀ z, |tau S S' t z| ≤ B := by
  obtain ⟨B, B0, h⟩ := glued_bdd P.hA (J := J) (I := {t}) isCompact_singleton (singleton_subset_iff.2 P.ht) (fun e _ => (P.tau_c1 e).continuousAt) P.tau_glue
  exact ⟨B, B0, fun z => by have := h (hold t z) rfl; exact this⟩
/-- the slices near t: in J, and lam above zero all over them -/
lemma nice : ∀ᶠ u in 𝓝 t, u ∈ J ∧ ∀ z, z 0 = u → 0 < lam S S' t z := by
  obtain ⟨B, B0, h⟩ := P.tau_bdd
  have c : ∀ᶠ u in 𝓝 t, |u - t| * B < 1 := by
    have : Continuous fun u : ℝ => |u - t| * B := by fun_prop
    exact this.continuousAt.eventually_lt continuousAt_const (by simp)
  filter_upwards [P.oJ.mem_nhds P.ht, c] with u hu hc
  refine ⟨hu, fun z hz => ?_⟩
  have a := mul_le_mul_of_nonneg_left (h z) (abs_nonneg (u - t)); rw [← abs_mul] at a
  have := neg_abs_le ((u - t) * tau S S' t z)
  unfold lam; rw [hz]; linarith
lemma nice' : ∀ᶠ u in 𝓝[≠] t, u ∈ J ∧ ∀ z, z 0 = u → 0 < lam S S' t z := nhdsWithin_le_nhds P.nice
/-- the helpers spread as much as they shrink -/
lemma tau_sum : Sum A t (fun e => tau S S' t e * S.root e) = 0 := by
  have one : ∀ {S : Story k}, Motion w K J A S → Cs t S.sig ∧ Sum A t (fun e => S.sig e * S.root e) = 0 := fun {S} M => by
    refine ⟨fun e he => (sig_c1 M (he ▸ P.ht)).continuousAt, ?_⟩
    rw [← Sum_div P.hA (F := fun i z => S.l z i) (t := t) (fun i e he => up1 (M.l2 (he ▸ P.ht) i)) fun i => M.glued.2.2.1.map fun v => v i]
    refine Sum_congr fun e he => ?_
    unfold Story.sig; rw [div_mul_cancel₀ _ (root_pos M (he ▸ P.ht)).ne']; rfl
  obtain ⟨c, z⟩ := one P.M; obtain ⟨c', z'⟩ := one P.M'
  have r : Cs t S.root := fun e he => (root_c2 P.M (P.mem he)).continuousAt
  have z'' : Sum A t (fun e => S'.sig e * S.root e) = 0 := by rw [← z']; exact Sum_congr fun e he => by rw [P.er he]
  rw [Sum_congr (g := fun e => S'.sig e * S.root e - S.sig e * S.root e) fun e he => by rw [tau_at he]; ring, Sum_sub (f := fun e => S'.sig e * S.root e) (g := fun e => S.sig e * S.root e) (fun e he => (c' e he).mul (r e he)) (fun e he => (c e he).mul (r e he)), z, z'', sub_zero]
lemma drift (u c : ℝ) : Sum A u (fun z => (z 0 - t) * (c * (tau S S' t z * S.root (hold t z)))) = 0 := by
  have : Sum A u (fun z => (z 0 - t) * (c * (tau S S' t z * S.root (hold t z)))) = (u - t) * (c * Sum A t fun e => tau S S' t e * S.root e) := by
    rw [← Sum_mul, ← Sum_mul]; rfl
  rw [this, P.tau_sum, mul_zero, mul_zero]
lemma drift_ca (c : ℝ) (z : Event) : ContinuousAt (fun z => (z 0 - t) * (c * (tau S S' t z * S.root (hold t z)))) z := by
  have r : ContinuousAt (fun z => S.root (hold t z)) z := ContinuousAt.comp (g := S.root) (f := hold t) (root_c2 P.M (e := hold t z) P.ht).continuousAt (hold_cd t).continuous.continuousAt
  exact ((continuous_apply (0 : Fin 4)).continuousAt.sub continuousAt_const).mul (continuousAt_const.mul ((P.tau_c1 z).continuousAt.mul r))
/-- volumes, less the first order -/
lemma ovol (he : e 0 = t) : Ord 2 e (fun z => S'.root z - S.root z - (z 0 - t) * (3 * (tau S S' t z * S.root (hold t z)))) (D 0 (D 0 fun z => S'.root z - S.root z) e / 2) := by
  have o := ord2 ((root_c2 P.M' (P.mem he)).sub (root_c2 P.M (P.mem he)))
  refine Ord.congr o (.of_forall fun z => ?_)
  have h0 : hold (e 0) z 0 = t := he
  have a : D 0 (fun x => S'.root x - S.root x) (hold (e 0) z) = 3 * (tau S S' t z * S.root (hold t z)) := by
    have := D_sub (P.dr' (P.mem h0)) (P.dr (P.mem h0)) 0
    rw [← tau_hold (S := S) (S' := S') he z, ← mul_assoc]
    refine Eq.trans this ?_
    rw [P.tr0 h0, he]
  rw [a]; rw [P.er h0, he]; ring
lemma vol2 : ∃ b, Tendsto (fun u => (Sum A u S'.root - Sum A u S.root) / (u - t) ^ 2) (𝓝[≠] t) (𝓝 b) := by
  have h := sum_lim (A := A) (f0 := fun e => D 0 (D 0 fun z => S'.root z - S.root z) e / 2) (fun e he => P.ovol he) (by
    filter_upwards [P.nice'] with u hu e he
    exact ((root_c2 P.M' (he ▸ hu.1)).continuousAt.sub (root_c2 P.M (he ▸ hu.1)).continuousAt).sub (P.drift_ca 3 e))
  refine ⟨_, h.congr' ?_⟩
  filter_upwards [P.nice'] with u hu
  have c : Cs u S.root := fun e he => (root_c2 P.M (he ▸ hu.1)).continuousAt
  have c' : Cs u S'.root := fun e he => (root_c2 P.M' (he ▸ hu.1)).continuousAt
  rw [Sum_sub (f := fun z => S'.root z - S.root z) (g := fun z => (z 0 - t) * (3 * (tau S S' t z * S.root (hold t z)))) (fun e he => (c' e he).sub (c e he)) (fun e he => P.drift_ca 3 e), P.drift, sub_zero, Sum_sub c' c]
/-- an even number tied to a slice's volume and to one fixed total -/
lemma even2 {m m' : Event → ℝ} {c : ℝ} (h : ∀ z, z 0 ∈ J → m z * bulk A (z 0) S = c) (h' : ∀ z, z 0 ∈ J → m' z * bulk A (z 0) S' = c) (hm : ContinuousAt m' e) (he : e 0 = t) : ∃ κ, Ord 2 e (fun z => m' z - m z) κ := by
  obtain ⟨b, hb⟩ := P.vol2
  have o := Ord.time (e := e) (f := fun u => Sum A u S'.root - Sum A u S.root) hb he
  have pos : ∀ u ∈ J, 0 < Sum A u S.root := fun u hu => Sum_pos P.hA (fun e he => (root_c2 P.M (he ▸ hu)).continuousAt) (glue_root P.M) fun e he => root_pos P.M (he ▸ hu)
  have c1 : ContinuousAt (fun u => Sum A u S.root) t := (LCC9.sum_cont P.oJ fun e he => (root_c2 P.M he).continuousAt).continuousAt (P.oJ.mem_nhds P.ht)
  have c2 : Ord 0 e (fun z => Sum A (z 0) S.root) (Sum A t S.root) := (ord0 (ContinuousAt.comp (g := fun u => Sum A u S.root) (f := fun z : Event => z 0) (by rw [he]; exact c1) (continuous_apply (0 : Fin 4)).continuousAt)).val (by show Sum A (e 0) S.root = _; rw [he])
  refine ⟨_, (((ord0 hm).mul o (l := 2)).neg.div c2 (pos t P.ht).ne').congr ?_⟩
  filter_upwards [P.near' he] with z hz
  have p := (pos _ hz).ne'
  have a : m z * Sum A (z 0) S.root = c := h z hz
  have a' : m' z * Sum A (z 0) S'.root = c := h' z hz
  rw [div_eq_iff p]; linear_combination a - a'
lemma omu (he : e 0 = t) : ∃ κ, Ord 2 e (fun z => S'.F.mu z - S.F.mu z) κ := by
  have h : ∀ {S : Story k}, Motion w K J A S → ∀ z, z 0 ∈ J → S.F.mu z * bulk A (z 0) S = ∑ j, Sum A t fun e => (K j).m (place e) := fun M z hz => by
    rw [one_number (t := z 0) (e' := Fin.cons (z 0) 0) (fun e he => (M.even.2.2 e (he ▸ hz)).differentiableAt (by simp)) (fun e he i => mu_even P.oJ P.hA P.hK M (he ▸ hz) i) rfl rfl, mu_is P.oJ P.hA P.hK M hz]; rfl
  exact P.even2 (h P.M) (h P.M') (P.M'.even.2.2 e (P.mem he)).continuousAt he
lemma onu (he : e 0 = t) : ∃ κ, Ord 2 e (fun z => S'.F.nu z - S.F.nu z) κ := by
  have h : ∀ {S : Story k}, Motion w K J A S → ∀ z, z 0 ∈ J → S.F.nu z * bulk A (z 0) S = ∑ j, Sum A t fun e => (K j).m (place e) * (K j).f := fun M z hz => by
    rw [one_number (t := z 0) (e' := Fin.cons (z 0) 0) (fun e he => (M.even.1 e (he ▸ hz)).differentiableAt (by simp)) (fun e he i => nu_even P.oJ P.hA P.hK M (he ▸ hz) i) rfl rfl, nu_is P.oJ P.hA P.hK M hz]; rfl
  exact P.even2 (h P.M) (h P.M') (P.M'.even.1 e (P.mem he)).continuousAt he
lemma tnu (he : e 0 = t) : Tw e S'.F.nu S.F.nu (S.F.nu e) 0 := by
  obtain ⟨κ, h⟩ := P.onu he
  exact ⟨(ord0 (P.M'.even.1 e (P.mem he)).continuousAt).val (P.enu he), ord0 (P.M.even.1 e (P.mem he)).continuousAt, h.down⟩
lemma o8 (he : e 0 = t) : Ord 2 e (fun e => -24 * (S'.root e * S'.F.nu e * S'.Y e * dh S S' (lam S S' t) e - S.root e * S.F.nu e * S.Y e * dg S S' (lam S S' t) e) + 16 * ((S'.root e * S'.F.nu e - S.root e * S.F.nu e) * dY S S' e)) (c5v S S' t e) := by
  have a := (((P.tr he).l.mul (P.odg he) (l := 1)).mul ((((P.tlam he).mul (P.tnu he)).r).mul (P.tY he).l (l := 1)) (l := 2)).con (-24)
  have b := (P.tY he).r.mul (((((P.tr he).mul (P.tnu he)).r).con 16).sub ((((P.tr he).l'.mul (P.odh he) (l := 1)).mul (P.tnu he).l' (l := 1)).con 24)) (l := 2)
  refine ((a.add b).congr ?_).val (by unfold c5v; ring)
  filter_upwards [P.good he] with z hz
  have := P.r0 hz.1; have := P.r0' hz.1; have := hz.2; unfold dg dh dY; field_simp; ring

/-! ### C1 -/
lemma c1_ca {S : Story k} (M : Motion w K J A S) : ContinuousAt (S.c1 w) t := by
  have c : ContinuousAt (fun u : ℝ => (Fin.cons u 0 : Event)) t := by
    have : Continuous fun u : ℝ => (Fin.cons u 0 : Event) := (LCC9.cons_cd 0).continuous.comp (continuous_id.prodMk continuous_const)
    exact this.continuousAt
  have a : ContinuousAt (fun u => D 0 S.grow (Fin.cons u 0)) t := ContinuousAt.comp (g := D 0 S.grow) (f := fun u : ℝ => (Fin.cons u 0 : Event)) (D_ca (grow_c1 M P.ht) 0) c
  have b : ContinuousAt (fun u => S.kp (Fin.cons u 0)) t := ContinuousAt.comp (g := S.kp) (f := fun u : ℝ => (Fin.cons u 0 : Event)) (kp_c1 M P.ht).continuousAt c
  have d : ContinuousAt (fun u => S.F.mu (Fin.cons u 0)) t := ContinuousAt.comp (g := S.F.mu) (f := fun u : ℝ => (Fin.cons u 0 : Event)) (M.even.2.2 _ P.ht).continuousAt c
  exact (continuousAt_const.mul a).sub ((continuousAt_const.mul b).mul d)
lemma ec1 : S'.c1 w t = S.c1 w t := by
  have h : (Fin.cons t 0 : Event) 0 = t := rfl
  have g := (tw_c1 (grow_c1 P.M' (P.mem h)) (grow_c1 P.M (P.mem h)) fun z hz => P.egrow (hz.trans h)).r.uniq (P.tgrow h).r
  unfold Story.c1; rw [sub_eq_zero.1 g, P.ekp h, P.emu h]
lemma lC1 : Tendsto (fun u => C1 w S S' (lam S S' t) A u / (u - t) ^ 2) (𝓝[≠] t) (𝓝 (2 * S.c1 w t * Sum A t fun e => S.root e * tau S S' t e ^ 2)) := by
  -- the volume that one has more than the other, less the first order
  have c : ∀ u ∈ J, Cs u S.root := fun u hu e he => (root_c2 P.M (he ▸ hu)).continuousAt
  have c' : ∀ u ∈ J, Cs u S'.root := fun u hu e he => (root_c2 P.M' (he ▸ hu)).continuousAt
  have cl : ∀ e, ContinuousAt (lam S S' t) e := fun e => (P.lam_c1 e).continuousAt
  have ox : ∀ e, e 0 = t → Ord 2 e (fun z => S'.root z - lam S S' t z * S.root z - (z 0 - t) * (2 * (tau S S' t z * S.root (hold t z)))) (D 0 (D 0 fun z => S'.root z - S.root z) e / 2 - tau S S' t e * D 0 (fun z => S.root z - S.root (hold t z)) e) := fun e he => by
    have hh : ContDiffAt ℝ 1 (fun z => S.root (hold t z)) e := (up1 (root_c2 P.M (e := hold t e) P.ht)).comp e (((hold_cd t).contDiffAt).of_le (by simp))
    have o := ord1 ((up1 (root_c2 P.M (P.mem he))).sub hh) fun z hz => by
      show S.root z - S.root (hold t z) = 0
      rw [show hold t z = z by rw [← he, ← hz, hold_self], sub_self]
    refine (((P.ovol he).sub (((ord_s e).mul (ord0 (P.tau_c1 e).continuousAt) (l := 1)).mul o (l := 2))).eq fun z => ?_).val (by rw [one_mul])
    unfold lam; rw [he]; ring
  have X := sum_lim (A := A) (f0 := fun e => D 0 (D 0 fun z => S'.root z - S.root z) e / 2 - tau S S' t e * D 0 (fun z => S.root z - S.root (hold t z)) e) ox (by
    filter_upwards [P.nice'] with u hu e he
    exact ((c' u hu.1 e he).sub ((cl e).mul (c u hu.1 e he))).sub (P.drift_ca 2 e))
  have oy : ∀ e, e 0 = t → Ord 2 e (fun z => (S'.root z - lam S S' t z * S.root z) * (1 / lam S S' t z - 1)) (-2 * (S.root e * tau S S' t e ^ 2)) := fun e he => by
    have a := ((P.tr he).sub ((P.tlam he).mul (tw_same (root_c2 P.M (P.mem he)).continuousAt))).r
    refine ((a.mul ((P.tlam he).inv one_ne_zero).r (l := 2)).eq fun z => ?_).val (by ring)
    ring
  have Y := sum_lim (A := A) (f0 := fun e => -2 * (S.root e * tau S S' t e ^ 2)) oy (by
    filter_upwards [P.nice'] with u hu e he
    exact ((c' u hu.1 e he).sub ((cl e).mul (c u hu.1 e he))).mul ((continuousAt_const.div (cl e) (hu.2 e he).ne').sub continuousAt_const))
  have q : Tendsto (fun u => S'.c1 w u - S.c1 w u) (𝓝[≠] t) (𝓝 0) := by
    have := ((P.c1_ca P.M').sub (P.c1_ca P.M)).tendsto; simp only [Pi.sub_apply] at this; rw [P.ec1, sub_self] at this; exact this.mono_left nhdsWithin_le_nhds
  have q1 : Tendsto (S.c1 w) (𝓝[≠] t) (𝓝 (S.c1 w t)) := (P.c1_ca P.M).tendsto.mono_left nhdsWithin_le_nhds
  have z := (q.mul X).sub (q1.mul Y)
  rw [zero_mul, zero_sub, Sum_mul] at z
  refine Tendsto.congr' ?_ (z.trans_eq (by congr 1; ring))
  filter_upwards [P.nice'] with u hu
  have cx : Cs u fun z => S'.root z - lam S S' t z * S.root z := fun e he => (c' u hu.1 e he).sub ((cl e).mul (c u hu.1 e he))
  have cy : Cs u fun z => (S'.root z - lam S S' t z * S.root z) * (1 / lam S S' t z - 1) := fun e he => (cx e he).mul ((continuousAt_const.div (cl e) (hu.2 e he).ne').sub continuousAt_const)
  have a1 : Sum A u (fun e => S'.root e * dh S S' (lam S S' t) e) = Sum A u fun z => S'.root z - lam S S' t z * S.root z := Sum_congr fun e he => by
    have := (root_pos P.M' (e := e) (he ▸ hu.1)).ne'; unfold dh; field_simp
  have a2 : Sum A u (fun e => S.root e * dg S S' (lam S S' t) e) = Sum A u (fun z => S'.root z - lam S S' t z * S.root z) + Sum A u fun z => (S'.root z - lam S S' t z * S.root z) * (1 / lam S S' t z - 1) := by
    rw [← Sum_add cx cy]; refine Sum_congr fun e he => ?_
    have := (root_pos P.M (e := e) (he ▸ hu.1)).ne'; have := (hu.2 e he).ne'; unfold dg; field_simp; ring
  unfold C1; rw [a1, a2, Sum_sub (g := fun z => (z 0 - t) * (2 * (tau S S' t z * S.root (hold t z)))) cx (fun e he => P.drift_ca 2 e), P.drift, sub_zero]; ring
end Pr
end LCC13.Lim
