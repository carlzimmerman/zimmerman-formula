import LCC13_B6
import LCC13_D1
/-! How fast du, dg, dh and their slopes grow; the limits of E1, E2, C2 and C3 at one event. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC13.Lim
set_option linter.unusedVariables false
open LCC1 LCC2 LCC3
open LCC4 (D_near emb along_emb spot_emb emb_norm)
open LCC9 (Glued cube cube_compact door)
open LCC10 hiding Same Bump
open LCC11 (hold hold_self hold_cd hold_s hold_0)

section slopes
variable {F G : Event → ℝ} {e : Event}
lemma dd_div (hF : DifferentiableAt ℝ F e) (hG : DifferentiableAt ℝ G e) (g0 : G e ≠ 0) : DifferentiableAt ℝ (fun z => F z / G z) e := by
  simp only [div_eq_mul_inv]; exact hF.fun_mul (hG.fun_inv g0)
lemma D_div (hF : DifferentiableAt ℝ F e) (hG : DifferentiableAt ℝ G e) (g0 : G e ≠ 0) (c : Fin 4) : D c (fun z => F z / G z) e = (D c F e * G e - F e * D c G e) / G e ^ 2 := by
  have b : D c (fun z => (G z)⁻¹) e = -(D c G e) / G e ^ 2 := by
    have q := ((hasDerivAt_inv g0).comp_hasFDerivAt e hG.hasFDerivAt).fderiv
    unfold D; rw [show (fun z => (G z)⁻¹) = (fun y => y⁻¹) ∘ G from rfl, q]; simp; ring
  rw [show (fun z => F z / G z) = fun z => F z * (G z)⁻¹ from funext fun z => div_eq_mul_inv _ _, LCC3.D_mul hF (hG.fun_inv g0), b]; field_simp; ring
lemma D_sub (hF : DifferentiableAt ℝ F e) (hG : DifferentiableAt ℝ G e) (c : Fin 4) : D c (fun z => F z - G z) e = D c F e - D c G e := by
  unfold D; rw [(hF.hasFDerivAt.fun_sub hG.hasFDerivAt).fderiv]; simp
lemma D_con (r : ℝ) (c : Fin 4) : D c (fun _ : Event => r) e = 0 := by simp [D]
end slopes

variable {k : ℕ} {w : Law} {K : Fin k → Kind} {J : Set ℝ} {A : ℝ} {S S' : Story k} {t : ℝ} {e : Event}
/-- the clock's change, its slopes; the rate of du and of its slopes -/
noncomputable def al (S S' : Story k) (e : Event) : ℝ := D 0 S'.N e - D 0 S.N e
noncomputable def all (S S' : Story k) (e : Event) (i : Fin 3) : ℝ := D 0 (D i.succ S'.N) e - D 0 (D i.succ S.N) e
noncomputable def phi (S S' : Story k) (t : ℝ) (e : Event) : ℝ := al S S' e + S.N e * tau S S' t e
noncomputable def psi (S S' : Story k) (t : ℝ) (e : Event) (i : Fin 3) : ℝ := all S S' e i + D i.succ S.N e * tau S S' t e + S.N e * D i.succ (tau S S' t) e
/-- the limits -/
noncomputable def e1v (S S' : Story k) (t : ℝ) (e : Event) : ℝ := 4 * S.root e * ∑ i : Fin 3, psi S S' t e i * Pr.V S S' t e i
noncomputable def e2v (w : Law) (S S' : Story k) (t : ℝ) (e : Event) : ℝ := -4 * S.root e * phi S S' t e * tau S S' t e * (S.kk e - w.Lam)
noncomputable def c2v (S S' : Story k) (t : ℝ) (e : Event) : ℝ := 2 * S.root e * ∑ i : Fin 3, (all S S' e i - 3 * tau S S' t e * D i.succ S.N e) * Pr.V S S' t e i
noncomputable def c3v (w : Law) (S S' : Story k) (t : ℝ) (e : Event) : ℝ := 2 * S.root e * tau S S' t e * (phi S S' t e * (S.kk e - w.Lam) + 2 * S.N e * tau S S' t e * (S.grow e ^ 2 - 3 * S.kk e))

namespace Pr
variable (P : Pr w K J A t S S') (he : e 0 = t)
include P he
lemma lam_ne : ∀ᶠ z in 𝓝 e, lam S S' t z ≠ 0 := (P.lam_c1 e).continuousAt.eventually_ne (by rw [lam_at he]; exact one_ne_zero)
/-- in reach of e: a time in J, lam not zero -/
lemma good : ∀ᶠ z in nr e, z 0 ∈ J ∧ lam S S' t z ≠ 0 := nr_le e ((P.near he).and (P.lam_ne he))
omit he in
lemma dl (z : Event) : DifferentiableAt ℝ (lam S S' t) z := (P.lam_c1 z).differentiableAt (by simp)
omit he in
lemma dr {z : Event} (hz : z 0 ∈ J) : DifferentiableAt ℝ S.root z := (root_c2 P.M hz).differentiableAt (by simp)
omit he in
lemma dr' {z : Event} (hz : z 0 ∈ J) : DifferentiableAt ℝ S'.root z := (root_c2 P.M' hz).differentiableAt (by simp)
omit he in
lemma dn {z : Event} (hz : z 0 ∈ J) : DifferentiableAt ℝ S.N z := (P.M.n2 hz).differentiableAt (by simp)
omit he in
lemma dn' {z : Event} (hz : z 0 ∈ J) : DifferentiableAt ℝ S'.N z := (P.M'.n2 hz).differentiableAt (by simp)
omit he in
lemma r0 {z : Event} (hz : z 0 ∈ J) : S.root z ≠ 0 := (root_pos P.M hz).ne'
omit he in
lemma r0' {z : Event} (hz : z 0 ∈ J) : S'.root z ≠ 0 := (root_pos P.M' hz).ne'

lemma odu : Ord 1 e (du S S' (lam S S' t)) (phi S S' t e) :=
  (((P.tN he).mul (P.tlam he)).r.eq fun z => by unfold du; ring).val (by unfold phi al; ring)
omit he in
lemma du_c1 {z : Event} (hz : z 0 ∈ J) : ContDiffAt ℝ 1 (du S S' (lam S S' t)) z := ((up1 (P.M'.n2 hz)).mul (P.lam_c1 z)).sub (up1 (P.M.n2 hz))
omit he in
lemma ddu {z : Event} (hz : z 0 ∈ J) (i : Fin 4) : D i (du S S' (lam S S' t)) z = S'.N z * D i (lam S S' t) z + D i S'.N z * lam S S' t z - D i S.N z := by
  unfold du; rw [D_sub ((P.dn' hz).fun_mul (P.dl z)) (P.dn hz), LCC3.D_mul (P.dn' hz) (P.dl z)]
lemma oddu (i : Fin 3) : Ord 1 e (D i.succ (du S S' (lam S S' t))) (psi S S' t e i) :=
  ((((P.tN he).mul (P.tdlam he i)).add ((P.tdN he i).mul (P.tlam he))).r.congr ((P.near' he).mono fun z hz => by rw [P.ddu hz]; ring)).val (by unfold psi all; ring)

/-! ### dg and dh -/
lemma odg : Ord 1 e (dg S S' (lam S S' t)) (2 * tau S S' t e) := by
  have p := P.r0 (P.mem he)
  have x := ((P.tr he).div ((P.tlam he).mul (tw_same (root_c2 P.M (P.mem he)).continuousAt)) (by rwa [one_mul])).r
  refine (x.congr ?_).val (by field_simp; ring)
  filter_upwards [P.good he] with z hz; have := P.r0 hz.1; unfold dg; field_simp
lemma odh : Ord 1 e (dh S S' (lam S S' t)) (2 * tau S S' t e) := by
  have p := P.r0 (P.mem he)
  have x := (((P.tlam he).mul (tw_same (root_c2 P.M (P.mem he)).continuousAt)).div (P.tr he) p).r
  refine (x.neg.congr ?_).val (by field_simp; ring)
  filter_upwards [P.good he] with z hz; have := P.r0 hz.1; unfold dh; field_simp; ring
omit he in
lemma dg_c1 {z : Event} (hz : z 0 ∈ J) (l0 : lam S S' t z ≠ 0) : ContDiffAt ℝ 1 (dg S S' (lam S S' t)) z :=
  ((up1 (root_c2 P.M' hz)).div ((P.lam_c1 z).mul (up1 (root_c2 P.M hz))) (mul_ne_zero l0 (P.r0 hz))).sub contDiffAt_const
omit he in
lemma dh_c1 {z : Event} (hz : z 0 ∈ J) : ContDiffAt ℝ 1 (dh S S' (lam S S' t)) z :=
  contDiffAt_const.sub (((P.lam_c1 z).mul (up1 (root_c2 P.M hz))).div (up1 (root_c2 P.M' hz)) (P.r0' hz))
omit he in
lemma ddg {z : Event} (hz : z 0 ∈ J) (l0 : lam S S' t z ≠ 0) (i : Fin 4) : D i (dg S S' (lam S S' t)) z = (D i S'.root z * (lam S S' t z * S.root z) - S'.root z * (lam S S' t z * D i S.root z + D i (lam S S' t) z * S.root z)) / (lam S S' t z * S.root z) ^ 2 := by
  have d := (P.dl z).fun_mul (P.dr hz); have n := mul_ne_zero l0 (P.r0 hz)
  unfold dg; rw [D_sub (dd_div (P.dr' hz) d n) (differentiableAt_const _), D_con, sub_zero, D_div (P.dr' hz) d n, LCC3.D_mul (P.dl z) (P.dr hz)]
omit he in
lemma ddh {z : Event} (hz : z 0 ∈ J) (i : Fin 4) : D i (dh S S' (lam S S' t)) z = -(((lam S S' t z * D i S.root z + D i (lam S S' t) z * S.root z) * S'.root z - lam S S' t z * S.root z * D i S'.root z) / S'.root z ^ 2) := by
  have d := (P.dl z).fun_mul (P.dr hz)
  unfold dh; rw [D_sub (differentiableAt_const _) (dd_div d (P.dr' hz) (P.r0' hz)), D_con, zero_sub, D_div d (P.dr' hz) (P.r0' hz), LCC3.D_mul (P.dl z) (P.dr hz)]
lemma oddg (i : Fin 3) : Ord 1 e (D i.succ (dg S S' (lam S S' t))) (2 * D i.succ (tau S S' t) e) := by
  have p := P.r0 (P.mem he)
  have r := tw_same (root_c2 P.M (P.mem he)).continuousAt
  have r1 := tw_same (D_c1 (root_c2 P.M (P.mem he)) i.succ).continuousAt
  have lr := (P.tlam he).mul r
  have x := (((P.tdr he i).mul lr).sub ((P.tr he).mul (((P.tlam he).mul r1).add ((P.tdlam he i).mul r)))).div (lr.mul lr) (by simpa using p)
  refine (x.r.congr ?_).val (by field_simp; ring)
  filter_upwards [P.good he] with z hz; have := P.r0 hz.1; have := hz.2; rw [P.ddg hz.1 hz.2]; field_simp; ring
lemma oddh (i : Fin 3) : Ord 1 e (D i.succ (dh S S' (lam S S' t))) (2 * D i.succ (tau S S' t) e) := by
  have p := P.r0 (P.mem he)
  have r := tw_same (root_c2 P.M (P.mem he)).continuousAt
  have r1 := tw_same (D_c1 (root_c2 P.M (P.mem he)) i.succ).continuousAt
  have lr := (P.tlam he).mul r
  have x := (((((P.tlam he).mul r1).add ((P.tdlam he i).mul r)).mul (P.tr he)).sub (lr.mul (P.tdr he i))).div ((P.tr he).mul (P.tr he)) (by simpa using p)
  refine (x.r.neg.congr ?_).val (by field_simp; ring)
  filter_upwards [P.good he] with z hz; have := P.r0 hz.1; have := P.r0' hz.1; rw [P.ddh hz.1]; field_simp; ring
omit he in
lemma gh {z : Event} (hz : z 0 ∈ J) (l0 : lam S S' t z ≠ 0) : dg S S' (lam S S' t) z - dh S S' (lam S S' t) z = dg S S' (lam S S' t) z * dh S S' (lam S S' t) z := by
  have := P.r0 hz; have := P.r0' hz; unfold dg dh; field_simp; try ring
omit he in
lemma dgh {z : Event} (hz : z 0 ∈ J) (l0 : lam S S' t z ≠ 0) (i : Fin 4) : D i (dg S S' (lam S S' t)) z - D i (dh S S' (lam S S' t)) z = D i (dg S S' (lam S S' t)) z * dh S S' (lam S S' t) z + dg S S' (lam S S' t) z * D i (dh S S' (lam S S' t)) z := by
  have := P.r0 hz; have := P.r0' hz; rw [P.ddg hz l0, P.ddh hz]; unfold dg dh; field_simp; try ring
end Pr
end LCC13.Lim
