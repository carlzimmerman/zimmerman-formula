import LCC13_B2
/-! Two motions in one state at the time t: what agrees on the slice, and how fast the rest parts. -/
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

instance nr_bot (e : Event) : NeBot (nr e) := by
  have : Tendsto (fun s : ℝ => e + s • (Pi.single 0 1 : Event)) (𝓝[≠] 0) (nr e) := by
    refine tendsto_nhdsWithin_iff.2 ⟨?_, ?_⟩
    · have c : Continuous fun s : ℝ => e + s • (Pi.single 0 1 : Event) := by fun_prop
      have := c.tendsto 0; rw [zero_smul, add_zero] at this; exact this.mono_left nhdsWithin_le_nhds
    · have : ∀ᶠ s : ℝ in 𝓝[≠] 0, s ≠ 0 := self_mem_nhdsWithin
      exact this.mono fun s hs => by simpa using hs
  exact this.neBot
lemma Ord.uniq {n : ℕ} {f : Event → ℝ} {a b : ℝ} (h : Ord n e f a) (k : Ord n e f b) : a = b := tendsto_nhds_unique h.t k.t

/-- all that is given -/
structure Pr (w : Law) (K : Fin k → Kind) (J : Set ℝ) (A t : ℝ) (S S' : Story k) : Prop where
  oJ : IsOpen J
  hA : 0 < A
  hK : Stuff K A
  M : Motion w K J A S
  M' : Motion w K J A S'
  ht : t ∈ J
  s : Same t S S'
  T : Told w t S S'

/-- by how much the spreadings differ, as a function of the place alone; lengths differ by lam -/
noncomputable def tau (S S' : Story k) (t : ℝ) (e : Event) : ℝ := S'.sig (hold t e) - S.sig (hold t e)
noncomputable def lam (S S' : Story k) (t : ℝ) (e : Event) : ℝ := 1 + (e 0 - t) * tau S S' t e

namespace Pr
variable (P : Pr w K J A t S S')
include P
lemma mem (he : e 0 = t) : e 0 ∈ J := he ▸ P.ht
lemma near (he : e 0 = t) : ∀ᶠ z in 𝓝 e, z 0 ∈ J := (LCC3.slab P.oJ).mem_nhds (P.mem he)
lemma near' (he : e 0 = t) : ∀ᶠ z in nr e, z 0 ∈ J := nr_le e (P.near he)

/-! ### what agrees -/
section same
variable {z : Event} (hz : z 0 = t)
include hz
lemma eN : S'.N z = S.N z := P.T.clock z hz
lemma eh : S'.h z = S.h z := P.s.shape z hz
lemma er : S'.root z = S.root z := by unfold Story.root; rw [P.eh hz]
lemma eq : S'.q z = S.q z := by unfold Story.q; rw [P.eh hz]
lemma emb : S'.mb z = S.mb z := by unfold Story.mb; rw [P.eq hz, P.s.bend z hz]
lemma ekk : S'.kk z = S.kk z := by unfold Story.kk; rw [P.emb hz]
lemma egrow : S'.grow z = S.grow z := by unfold Story.grow; rw [P.eh hz, P.s.bend z hz]
lemma eY : S'.Y z = S.Y z := by unfold Story.Y; rw [P.eN hz, P.T.push z hz]
lemma enu : S'.F.nu z = S.F.nu z := (P.T.even z hz).1
lemma emu : S'.F.mu z = S.F.mu z := (P.T.even z hz).2.2
lemma ekp : S'.kp z = S.kp z := by unfold Story.kp; rw [P.eN hz, (P.T.even z hz).2.1]
lemma ev (j : Fin k) : S'.F.v j z = S.F.v j z := P.s.spots j z hz
lemma esp (j : Fin k) : spot (S'.F.v j) z = spot (S.F.v j) z := by unfold spot; rw [P.ev hz]
lemma ev0 (j : Fin k) (i : Fin 3) : D 0 (fun x => S'.F.v j x i) z = D 0 (fun x => S.F.v j x i) z := by
  have h := congrFun (P.s.speed j z hz) i
  unfold Story.speed at h
  have n := P.eN (z := spot (S.F.v j) z) hz
  have p := (P.M.N.2 (spot (S.F.v j) z) (P.mem hz)).ne'
  rw [P.esp hz, n] at h; exact (div_left_inj' p).1 h
lemma edash (j : Fin k) : dash (S'.F.v j) z = dash (S.F.v j) z := by unfold dash; congr 1; funext i; exact P.ev0 hz j i
lemma egam (j : Fin k) : S'.gam j z = S.gam j z := by
  have q : spot (S.F.v j) z 0 = t := hz
  unfold Story.gam Story.own; rw [P.esp hz, P.eN q, P.eh q, P.edash hz]
lemma esD (m i j : Fin 3) : sD S'.h z m.succ i j = sD S.h z m.succ i j :=
  D_slice (fun z hz => (P.M'.h2 (P.mem hz) i j).differentiableAt (by simp)) (fun z hz => (P.M.h2 (P.mem hz) i j).differentiableAt (by simp)) (fun z hz => by rw [P.eh hz]) m hz
lemma edN (i : Fin 3) : D i.succ S'.N z = D i.succ S.N z :=
  D_slice (fun z hz => (P.M'.n2 (P.mem hz)).differentiableAt (by simp)) (fun z hz => (P.M.n2 (P.mem hz)).differentiableAt (by simp)) (fun z hz => P.eN hz) i hz
lemma edY (i : Fin 3) : D i.succ S'.Y z = D i.succ S.Y z :=
  D_slice (fun z hz => (Y_c1 P.M' (P.mem hz)).differentiableAt (by simp)) (fun z hz => (Y_c1 P.M (P.mem hz)).differentiableAt (by simp)) (fun z hz => P.eY hz) i hz
end same

/-! ### tau and lam -/
lemma tau_c1 (z : Event) : ContDiffAt ℝ 1 (tau S S' t) z := by
  have h := ((hold_cd t).contDiffAt (x := z)).of_le (show (1 : WithTop ℕ∞) ≤ ∞ by simp)
  exact ((sig_c1 P.M' (P.mem (e := hold t z) rfl)).comp z h).sub ((sig_c1 P.M (P.mem (e := hold t z) rfl)).comp z h)
omit P in
lemma tau_at (he : e 0 = t) : tau S S' t e = S'.sig e - S.sig e := by unfold tau; rw [← he, hold_self]
omit P in
lemma tau_hold (he : e 0 = t) (z : Event) : tau S S' t (hold (e 0) z) = tau S S' t z := by unfold tau; rw [he]; rfl
lemma tau_glue : Glued A (tau S S' t) := fun e i => by
  have q : hold t (e + A • Pi.single i.succ 1) = hold t e + A • Pi.single i.succ 1 := by
    funext c; refine Fin.cases ?_ (fun j => ?_) c
    · simp [hold, (Fin.succ_ne_zero i).symm]
    · simp [hold]
  unfold tau; rw [q, glue_sig P.M' _ i, glue_sig P.M _ i]
lemma lam_c1 (z : Event) : ContDiffAt ℝ 1 (lam S S' t) z := contDiffAt_const.add (((contDiff_apply ℝ ℝ (0 : Fin 4)).contDiffAt.sub contDiffAt_const).mul (P.tau_c1 z))
omit P in
lemma lam_at (he : e 0 = t) : lam S S' t e = 1 := by unfold lam; rw [he, sub_self, zero_mul, add_zero]
lemma lam_glue : Glued A (lam S S' t) := fun e i => by unfold lam; rw [P.tau_glue e i]; simp [(Fin.succ_ne_zero i).symm]
lemma dlam (z : Event) (i : Fin 3) : D i.succ (lam S S' t) z = (z 0 - t) * D i.succ (tau S S' t) z := by
  have d := (P.tau_c1 z).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  have d0 : HasFDerivAt (fun z : Event => z 0 - t) (ContinuousLinearMap.proj 0 : Event →L[ℝ] ℝ) z := (ContinuousLinearMap.proj (R := ℝ) (φ := fun _ : Fin 4 => ℝ) 0).hasFDerivAt.sub_const t
  unfold D lam; rw [((d0.fun_mul d.hasFDerivAt).const_add 1).fderiv]; simp [(Fin.succ_ne_zero i)]
lemma dtau (he : e 0 = t) (i : Fin 3) : D i.succ (tau S S' t) e = D i.succ (fun z => S'.sig z - S.sig z) e :=
  D_slice (fun z hz => (P.tau_c1 z).differentiableAt (by simp)) (fun z hz => ((sig_c1 P.M' (P.mem hz)).sub (sig_c1 P.M (P.mem hz))).differentiableAt (by simp)) (fun z hz => tau_at hz) i he
end Pr
end LCC13.Lim
