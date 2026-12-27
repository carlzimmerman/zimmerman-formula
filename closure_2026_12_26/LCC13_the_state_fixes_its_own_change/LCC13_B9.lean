import LCC13_B7
/-! At the places of the bits: the limits of E3, C4 and Q2 at one event. -/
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
/-- the limits: e3v and c4v belong to the bit of e, that stands at its spot -/
noncomputable def e3v (K : Fin k → Kind) (S S' : Story k) (t : ℝ) (j : Fin k) (e : Event) : ℝ :=
  -((K j).M (place e) * phi S S' t (spot (S.F.v j) e) * tau S S' t (spot (S.F.v j) e) * (2 * S.gam j e - 1 / S.gam j e))
noncomputable def c4v (K : Fin k → Kind) (S S' : Story k) (t : ℝ) (j : Fin k) (e : Event) : ℝ :=
  2 * (K j).M (place e) * tau S S' t (spot (S.F.v j) e) * (-((2 + 1 / S.gam j e ^ 2) * tau S S' t (spot (S.F.v j) e) * (S.gam j e - 1 / S.gam j e) * S.N (spot (S.F.v j) e))
    + (2 * S.gam j e - 1 / S.gam j e) * (al S S' (spot (S.F.v j) e) - 2 * tau S S' t (spot (S.F.v j) e) * S.N (spot (S.F.v j) e)))
lemma place_cont : Continuous place := (PiLp.continuous_toLp 2 _).comp (continuous_pi fun i => continuous_apply _)
/-- what vanishes to the first order, times what stays: only where the weight is -/
lemma Ord.weigh {n : ℕ} {f : Event → ℝ} {c : ℝ} {m : Event → ℝ} (h : Ord n e f c) (hm : ContinuousAt m e) : Ord n e (fun z => m z * f z) (m e * c) := (ord0 hm).mul h (by omega)

namespace Pr
variable (P : Pr w K J A t S S') (he : e 0 = t) (j : Fin k)
include P he
omit he in
lemma gam_pos {z : Event} (hz : z 0 ∈ J) : 0 < S.gam j z := div_pos (P.M.N.2 _ hz) (own_pos P.M hz j)
lemma vc : ContinuousAt (S.F.v j) e := P.M.vc (P.mem he) j
lemma vc' : ContinuousAt (S'.F.v j) e := P.M'.vc (P.mem he) j
/-- the bits' places part only to the second order -/
lemma ov (i : Fin 3) : Ord 2 e (fun z => S'.F.v j z i - S.F.v j z i) (D 0 (D 0 fun z => S'.F.v j z i - S.F.v j z i) e / 2) := by
  have d' := fun (z : Event) (hz : z 0 ∈ J) => (P.M'.v1 hz j i).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  have d := fun (z : Event) (hz : z 0 ∈ J) => (P.M.v1 hz j i).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  have q : ∀ z : Event, z 0 ∈ J → D 0 (fun z => S'.F.v j z i - S.F.v j z i) z = D 0 (fun z => S'.F.v j z i) z - D 0 (fun z => S.F.v j z i) z := fun z hz => D_sub (d' z hz) (d z hz) 0
  refine ord2' ((P.near he).mono fun z hz => (d' z hz).fun_sub (d z hz)) ?_ (fun z hz => ?_) fun z hz => ?_
  · exact ((P.M'.vd (P.mem he) j i).sub (P.M.vd (P.mem he) j i)).congr_of_eventuallyEq ((P.near he).mono fun z hz => q z hz)
  · rw [P.ev (hz.trans he)]; exact sub_self _
  · have hz := hz.trans he; rw [q z (P.mem hz), P.ev0 hz]; exact sub_self _
/-- F at the two places: to the second order one, if its slopes vanish on the slice -/
lemma jump {F : Event → ℝ} (n : ℕ) {c : Fin 3 → ℝ} (hF : ∀ᶠ z in 𝓝 (spot (S.F.v j) e), DifferentiableAt ℝ F z) (h : ∀ i : Fin 3, Ord n (spot (S.F.v j) e) (D i.succ F) (c i)) :
    Ord (n + 1) e (fun z => F (spot (S'.F.v j) z) - F (spot (S.F.v j) z)) 0 :=
  (hop (P.vc he j) (P.vc' he j) (P.ev he j) hF h fun i => (P.ov he j i).down).val (by simp)
lemma near_spot {p : Event → Prop} (h : ∀ᶠ z in 𝓝 (spot (S.F.v j) e), p z) : ∀ᶠ z in nr e, p (spot (S.F.v j) z) ∧ p (spot (S'.F.v j) z) := by
  have a := spot_tends (P.vc he j); have b := spot_tends (P.vc' he j); rw [P.esp he] at b
  exact nr_le e ((a.eventually h).and (b.eventually h))
/-- N at the two places -/
lemma tNs : Tw e (fun z => S'.N (spot (S'.F.v j) z)) (fun z => S.N (spot (S.F.v j) z)) (S.N (spot (S.F.v j) e)) (al S S' (spot (S.F.v j) e)) := by
  have hs : spot (S.F.v j) e 0 = t := he
  have a := (P.tN hs).at_spot (P.vc' he j) (P.ev he j)
  have b := P.jump he j (F := S.N) 0 ((P.near hs).mono fun z hz => P.dn hz) fun i => (P.tdN hs i).l
  refine ⟨a.l', ?_, ((a.r.add b).eq fun z => by ring).val (by unfold al; ring)⟩
  exact (ord0 ((P.M.n2 (P.mem hs)).continuousAt)).comp ((spot_tends (P.vc he j)).mono_left (nr_le e)) (.of_forall fun z => rfl) rfl
lemma tgam0 : Tw e (S'.gam j) (S.gam j) (S.gam j e) (D 0 (S'.gam j) e - D 0 (S.gam j) e) :=
  tw_c1 (gam_c1 P.M' (P.mem he) j) (gam_c1 P.M (P.mem he) j) fun z hz => P.egam (hz.trans he) j
omit he in
lemma mc : ContinuousAt (fun z => (K j).M (place z)) e := ((P.hK.smooth j).1.comp place_cont).continuousAt
omit he in
lemma mc' : ContinuousAt (fun z => (K j).m (place z)) e := ((P.hK.smooth j).2.comp place_cont).continuousAt
lemma wgam : (K j).M (place e) * (D 0 (S'.gam j) e - D 0 (S.gam j) e) = -((K j).M (place e) * tau S S' t (spot (S.F.v j) e) * (S.gam j e - 1 / S.gam j e)) := by
  rw [tau_at (show spot (S.F.v j) e 0 = t from he)]; exact gam_change P.oJ P.hA P.hK P.M P.M' P.ht P.s P.T he j
lemma go' : Tendsto (spot (S'.F.v j)) (nr e) (𝓝 (spot (S.F.v j) e)) := by
  have b := spot_tends (P.vc' he j); rw [P.esp he] at b; exact b.mono_left (nr_le e)
lemma go : Tendsto (spot (S.F.v j)) (nr e) (𝓝 (spot (S.F.v j) e)) := (spot_tends (P.vc he j)).mono_left (nr_le e)

lemma o5 : Ord 2 e (fun e => (K j).M (place e) * (S'.gam j e * (du S S' (lam S S' t) (spot (S'.F.v j) e) / lam S S' t (spot (S'.F.v j) e)) - S.gam j e * du S S' (lam S S' t) (spot (S.F.v j) e))) (e3v K S S' t j e) := by
  have hs : spot (S.F.v j) e 0 = t := he
  have g := P.tgam0 he j
  have U := P.odu hs
  have L := (P.tlam hs)
  have a := (U.div L.l' one_ne_zero).comp (P.go' he j) (.of_forall fun z => rfl) rfl
  have b := P.jump he j (F := du S S' (lam S S' t)) 1 ((P.near hs).mono fun z hz => (P.du_c1 hz).differentiableAt (by simp)) fun i => P.oddu hs i
  have c := (((U.mul (L.inv one_ne_zero).r (l := 2))).comp (P.go' he j) (.of_forall fun z => rfl) rfl)
  have x := ((g.r.mul a (l := 2)).add (g.l.mul (b.add c) (l := 2))).weigh (m := fun z => (K j).M (place z)) (P.mc j)
  refine (x.congr ?_).val ?_
  · filter_upwards [] with z; ring
  · have := P.wgam he j; unfold e3v
    generalize D 0 (S'.gam j) e - D 0 (S.gam j) e = G at *
    linear_combination phi S S' t (spot (S.F.v j) e) * this
lemma o6 : Ord 2 e (fun e => (K j).M (place e) * ((2 * S'.gam j e - 1 / S'.gam j e) * (S'.N (spot (S'.F.v j) e) * dh S S' (lam S S' t) (spot (S'.F.v j) e)) - (2 * S.gam j e - 1 / S.gam j e) * (S.N (spot (S.F.v j) e) * dg S S' (lam S S' t) (spot (S.F.v j) e)))) (c4v K S S' t j e) := by
  have hs : spot (S.F.v j) e 0 = t := he
  have g := P.tgam0 he j
  have g0 := (P.gam_pos j (P.mem he)).ne'
  have f := ((g.con 2).sub (g.inv g0)).mul (P.tNs he j)
  have a := (P.odh hs).comp (P.go' he j) (.of_forall fun z => rfl) rfl
  have b := P.jump he j (F := dh S S' (lam S S' t)) 1 ((P.near hs).mono fun z hz => (P.dh_c1 hz).differentiableAt (by simp)) fun i => P.oddh hs i
  have c := ((P.odg hs).mul (P.odh hs) (l := 2)).comp (P.go he j) (.of_forall fun z => rfl) rfl
  have x := ((f.r.mul a (l := 2)).add (f.l.mul (b.sub c) (l := 2))).weigh (m := fun z => (K j).M (place z)) (P.mc j)
  refine (x.congr ?_).val ?_
  · filter_upwards [P.near_spot he j ((P.near hs).and (P.lam_ne hs))] with z hz; rw [← P.gh hz.1.1 hz.1.2]; ring
  · have := P.wgam he j; unfold c4v
    generalize D 0 (S'.gam j) e - D 0 (S.gam j) e = G at *
    generalize S.gam j e = γ at *
    linear_combination (2 * tau S S' t (spot (S.F.v j) e) * S.N (spot (S.F.v j) e) * (2 + 1 / γ ^ 2)) * this
lemma o7 : Ord 2 e (fun e => (K j).m (place e) * (K j).f * (dY S S' (spot (S'.F.v j) e) - dY S S' (spot (S.F.v j) e))) 0 := by
  have hs : spot (S.F.v j) e 0 = t := he
  have d' := fun (z : Event) (hz : z 0 ∈ J) => (Y_c1 P.M' hz).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  have d := fun (z : Event) (hz : z 0 ∈ J) => (Y_c1 P.M hz).differentiableAt (by simp : (1 : WithTop ℕ∞) ≠ 0)
  have h : ∀ i : Fin 3, Ord 0 (spot (S.F.v j) e) (D i.succ (dY S S')) 0 := fun i =>
    (((ord0 (D_ca (Y_c1 P.M' (P.mem hs)) i.succ)).sub (ord0 (D_ca (Y_c1 P.M (P.mem hs)) i.succ))).congr ((P.near' hs).mono fun z hz => (D_sub (d' z hz) (d z hz) i.succ).symm)).val (by rw [P.edY hs, sub_self])
  have b := hop (F := dY S S') (P.vc he j) (P.vc' he j) (P.ev he j) ((P.near hs).mono fun z hz => (d' z hz).fun_sub (d z hz)) h (P.ov he j)
  refine Ord.val (b.weigh (m := fun z => (K j).m (place z) * (K j).f) ((P.mc' j).mul continuousAt_const)) ?_
  simp
end Pr
end LCC13.Lim
