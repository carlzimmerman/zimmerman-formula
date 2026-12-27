import LCC16_Own
import LCC16_S2
/-! What the action asks of a ripple of drift and matter alone, on a galaxy with depth and push: enough for it to be allowed. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC16
open LCC1 LCC2 LCC3 LCC14
open LCC4 (HasD D_near D_comm)
open LCC9 (stiff door carry dir lap grad spread)
open LCC10 (hmul one)
set_option linter.unusedSectionVars false
variable {k : ℕ} {w : Law} {c : Par} {K : Fin k → Kind} {S : Rest} {Z A : Set Space} {G X : Rip k} {e : Event} {x : Space}

/-- the two-sided form for a ripple of drift and matter alone, where matter moves only if pull and push balance around it -/
theorem drag_pol (j y : Jt k) (a0 : Ja j = 0) (d0 : Jd j = 0) (s0 : ∀ i l, Js j i l = 0) (p0 : ∀ i, Jp j i = 0) (da0 : ∀ i, Jda j i = 0) (dd0 : ∀ i, Jdd j i = 0) (du0 : ∀ i, Jdu j i = 0) (ds0 : ∀ m i l, Jds j m i l = 0)
    (bal : ∀ g, Jx j g = 0 ∨ ∀ v, (K g).M x * twice (fun x => S.n x / S.f x) x v + (K g).m x * (K g).f * twice S.Y x v = 0) :
    pol (QQ c K S x) j y = S.f x ^ 7 / (2 * S.n x) / kpi c * ∑ i, ∑ l, jtw j i l * jtw y i l + ∑ g, (K g).M x * (S.f x ^ 5 / S.n x) * ∑ i, jga j g i * jga y g i
      - ∑ g, ∑ i, Jx j g i * ((K g).M x * dbt S x y i + (K g).m x * (K g).f * Jdu y i) := by
  rw [pol_parts]
  have p1 : pol (q1 c S x) j y = S.f x ^ 7 / (2 * S.n x) / kpi c * ∑ i, ∑ l, jtw j i l * jtw y i l := by
    have : ∑ i, ∑ l, jtw (j + y) i l * jtw (j + y) i l = ∑ i, ∑ l, jtw j i l * jtw j i l + 2 * ∑ i, ∑ l, jtw j i l * jtw y i l + ∑ i, ∑ l, jtw y i l * jtw y i l := by
      simp only [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by rw [(ltw i l).map_add]; ring
    unfold pol q1; rw [this]; ring
  have p2 : pol (q2 K S x) j y = ∑ g, (K g).M x * (S.f x ^ 5 / S.n x) * ∑ i, jga j g i * jga y g i := by
    unfold pol q2; rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun g _ => ?_
    have : ∑ i, jga (j + y) g i * jga (j + y) g i = ∑ i, jga j g i * jga j g i + 2 * ∑ i, jga j g i * jga y g i + ∑ i, jga y g i * jga y g i := by
      simp only [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by rw [(lga g i).map_add]; ring
    rw [this]; ring
  have sa0 : sa S x j = 0 := by unfold sa; simp only [s0, zero_mul, Finset.sum_const_zero]
  have z0 : pz S x j = 0 := by unfold pz; simp only [p0, d0, sa0, mul_zero, Finset.sum_const_zero, add_zero, sub_zero]
  have y0 : ∀ i, py S x j i = 0 := fun i => by unfold py; simp only [p0, mul_zero, Finset.sum_const_zero, sub_zero]
  have b0 : bt S x j = 0 := by unfold bt; rw [a0, d0]; ring
  have db0 : ∀ i, dbt S x j i = 0 := fun i => by unfold dbt; rw [a0, d0, da0, dd0]; ring
  have dv0 : ∀ m, dv j m = 0 := fun m => by unfold dv; simp only [ds0, Finset.sum_const_zero]
  have asa : sa S x (j + y) = sa S x y := by unfold sa; simp only [aJs, s0, zero_add]
  have az : pz S x (j + y) = pz S x y := by rw [(lpz S x).map_add, z0, zero_add]
  have ay : ∀ i, py S x (j + y) i = py S x y i := fun i => by rw [(lpy S x i).map_add, y0, zero_add]
  have p3 : pol (q3 c) j y = 0 := by unfold pol q3; simp only [aJdd, aJda, da0, dd0, zero_add, zero_mul, Finset.sum_const_zero, mul_zero, sub_zero, sub_self]
  have p4 : pol (q4 c S x) j y = 0 := by unfold pol q4; simp only [aJs, aJdd, aJda, s0, dd0, da0, mul_zero, zero_mul, zero_add, add_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p5 : pol (q5 c S x) j y = 0 := by unfold pol q5; simp only [aJs, s0, mul_zero, zero_mul, zero_add, Finset.sum_const_zero, sub_zero, sub_self]
  have p6 : pol (q6 c S x) j y = 0 := by unfold pol q6; simp only [aJds, ds0, mul_zero, zero_mul, zero_add, add_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p7 : pol (q7 c S x) j y = 0 := by
    have : ∀ m, dv (j + y) m = dv y m := fun m => by rw [(ldv m).map_add, dv0, zero_add]
    unfold pol q7; simp only [this, dv0, aJd, aJa, a0, d0, aJdd, aJda, da0, dd0, zero_add, zero_mul, mul_zero, add_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p8 : pol (q8 c S x) j y = 0 := by unfold pol q8; simp only [aJs, aJds, s0, ds0, mul_zero, zero_mul, zero_add, add_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p9 : pol q9 j y = 0 := by unfold pol q9; simp only [aJp, aJdu, p0, du0, zero_add, zero_mul, Finset.sum_const_zero, sub_zero, sub_self]
  have p10 : pol (q10 c S x) j y = 0 := by unfold pol q10; simp only [asa, az, ay, sa0, z0, y0, aJa, aJd, aJs, a0, d0, s0, zero_add, zero_mul, mul_zero, add_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p11 : pol (q11 K S x) j y = ∑ g, ∑ i, Jx j g i * ((K g).M x * dbt S x y i + (K g).m x * (K g).f * Jdu y i) := by
    unfold pol q11; rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun g _ => ?_
    have t0 : ∀ F : Space → ℝ, twice F x 0 = 0 := fun F => by unfold twice; simp
    have adb : ∀ i, dbt S x (j + y) i = dbt S x y i := fun i => by rw [(ldbt S x i).map_add, db0, zero_add]
    have abt : bt S x (j + y) = bt S x y := by rw [(lbt S x).map_add, b0, zero_add]
    have T : (K g).M x * twice (fun x => S.n x / S.f x) x (Jx j g + Jx y g) + (K g).m x * (K g).f * twice S.Y x (Jx j g + Jx y g)
        = ((K g).M x * twice (fun x => S.n x / S.f x) x (Jx j g) + (K g).m x * (K g).f * twice S.Y x (Jx j g)) + ((K g).M x * twice (fun x => S.n x / S.f x) x (Jx y g) + (K g).m x * (K g).f * twice S.Y x (Jx y g)) := by
      rcases bal g with h | h
      · rw [h, zero_add, t0, t0]; ring
      · rw [h, h, h, add_zero]
    have s1 : ∑ i, (Jx j g + Jx y g) i * dbt S x y i = ∑ i, Jx j g i * dbt S x y i + ∑ i, Jx y g i * dbt S x y i := by rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by rw [PiLp.add_apply]; ring
    have s2 : ∑ i, (Jx j g + Jx y g) i * Jdu y i = ∑ i, Jx j g i * Jdu y i + ∑ i, Jx y g i * Jdu y i := by rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by rw [PiLp.add_apply]; ring
    have s3 : ∑ i, Jx j g i * ((K g).M x * dbt S x y i + (K g).m x * (K g).f * Jdu y i) = (K g).M x * ∑ i, Jx j g i * dbt S x y i + (K g).m x * (K g).f * ∑ i, Jx j g i * Jdu y i := by
      rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
    simp only [adb, abt, aJx, aJd, aJdu, d0, du0, db0, b0, zero_add, mul_zero, zero_mul, Finset.sum_const_zero, add_zero, sub_zero]
    rw [s1, s2, s3]; linear_combination (1 / 2) * T
  rw [p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11]; ring

/-- smooth off Z, and nothing off a closed set that Z does not meet: smooth everywhere -/
lemma patch {V : Event → ℝ} (cA : IsClosed A) (dA : ∀ x ∈ A, x ∉ Z) (h : ∀ e, place e ∉ Z → ContDiffAt ℝ ∞ V e) (o : ∀ e, place e ∉ A → V e = 0) : ContDiff ℝ ∞ V := contDiff_iff_contDiffAt.2 fun e => by
  by_cases q : place e ∈ A
  · exact h e (dA _ q)
  · exact contDiffAt_const.congr_of_eventuallyEq (f := fun _ => (0 : ℝ)) (by filter_upwards [(cA.isOpen_compl.preimage place_cd.continuous).mem_nhds q] with z hz; exact o z hz)

set_option maxHeartbeats 1600000 in
theorem drag_allowed (hL : w.Lam = 0) (hS : Home (w.par S.mu) K S Z) (hG : Fair Z univ G) (a0 : ∀ e, G.a e = 0) (d0 : ∀ e, G.d e = 0) (s0 : ∀ e, G.s e = 0) (l0 : ∀ e, G.l e = 0) (u0 : ∀ e, G.u e = 0) (p0 : ∀ e, G.p e = 0)
    (cA : IsClosed A) (dA : ∀ x ∈ A, x ∉ Z) (oA : ∀ e, place e ∉ A → G.b e = 0 ∧ ∀ j, G.x j e = 0)
    (sb : ∀ e, spread G.b e = 0) (bf : ∀ e, ⟪G.b e, gradient S.f (place e)⟫ = 0)
    (bal : ∀ g e, G.x g e = 0 ∨ ∀ v, (K g).M (place e) * twice (fun x => S.n x / S.f x) (place e) v + (K g).m (place e) * (K g).f * twice S.Y (place e) v = 0)
    (still : ∀ e i l, D 0 (fun z => twist G z i l) e = 0) (mat : ∀ j e i, D 0 (fun z => gait G j z i) e = 0)
    (drift : ∀ e, place e ∉ Z → ∀ l, 2 * ∑ i : Fin 3, D i.succ (fun z => S.f (place z) ^ 7 / (2 * S.n (place z)) / kpi (w.par S.mu) * twist G z i l) e + ∑ j, (K j).M (place e) * (S.f (place e) ^ 5 / S.n (place e)) * gait G j e l = 0)
    (heap : ∀ e, place e ∉ Z → ∀ j, ∑ i : Fin 3, D i.succ (fun z => (K j).M (place z) * G.x j z i) e = 0) (heap' : ∀ e, place e ∉ Z → ∀ j, ∑ i : Fin 3, D i.succ (fun z => (K j).m (place z) * (K j).f * G.x j z i) e = 0) : Allowed w K S Z univ G := by
  refine allowed_of hL hS isOpen_univ hG fun X bX => ?_
  obtain ⟨fX, C, cC, hC, z⟩ := id bX
  have oU := isOpen_univ (X := ℝ)
  set c := w.par S.mu with hc
  set κ := kpi c with hκ
  have k0 : κ ≠ 0 := (kpi_pos _).ne'
  have zD : ∀ {F : Event → ℝ}, (∀ e, F e = 0) → ∀ c e, D c F e = 0 := fun h c e => by rw [show _ = fun _ => (0 : ℝ) from funext h]; exact (HasD.const 0).v
  -- off A nothing moves
  have near : ∀ e, place e ∉ A → ∀ᶠ z in 𝓝 e, place z ∉ A := fun e h => (cA.isOpen_compl.preimage place_cd.continuous).mem_nhds h
  have bA : ∀ e, place e ∉ A → ∀ c l, D c (fun z => G.b z l) e = 0 := fun e h c l => by
    rw [D_near (F := fun _ => 0) ((near e h).mono fun z hz => by simp only [(oA z hz).1]; rfl)]; exact (HasD.const 0).v
  have tA : ∀ e, place e ∉ A → ∀ i l, twist G e i l = 0 := fun e h i l => by
    unfold twist; rw [sb, zD (fun z => by rw [s0]; rfl), bA e h, bA e h]; simp [LCC10.one]
  have gA : ∀ e, place e ∉ A → ∀ j i, gait G j e i = 0 := fun e h j i => by
    change D 0 (fun z => G.x j z i) e + G.b e i = 0
    rw [(oA e h).1, D_near (F := fun _ => 0) ((near e h).mono fun z hz => by rw [(oA z hz).2 j]; rfl)]; simp [D00]
  -- all is smooth off Z
  have sf := fun e (hz : place e ∉ Z) => sm_all (e := e) hS oU hG trivial hz
  have sx := fun e (hz : place e ∉ Z) => sm_all (e := e) hS oU fX trivial hz
  have nS : ∀ e, place e ∉ Z → ContDiffAt ℝ ∞ (fun z => S.n (place z)) e := fun e hz => hS.n.1 e trivial hz
  have fS : ∀ e, place e ∉ Z → ContDiffAt ℝ ∞ (fun z => S.f (place z)) e := fun e hz => hS.f.1 e trivial hz
  have cM : ∀ j e, place e ∉ Z → ContDiffAt ℝ ∞ (fun z => (K j).M (place z)) e := fun j e hz => (hS.M j).1 e trivial hz
  have cm : ∀ j e, place e ∉ Z → ContDiffAt ℝ ∞ (fun z => (K j).m (place z)) e := fun j e hz => (hS.m j).1 e trivial hz
  have xi : ∀ j i e, place e ∉ Z → ContDiffAt ℝ ∞ (fun z => G.x j z i) e := fun j i e hz => (at3 i).contDiff.contDiffAt.comp e ((sf e hz).2.2.2.2.2.2.2 j)
  have xi' : ∀ j i e, place e ∉ Z → ContDiffAt ℝ ∞ (fun z => X.x j z i) e := fun j i e hz => (at3 i).contDiff.contDiffAt.comp e ((sx e hz).2.2.2.2.2.2.2 j)
  have gt : ∀ i l e, place e ∉ Z → ContDiffAt ℝ ∞ (fun z => twist G z i l) e := fun i l e hz => by
    have q : (fun z => twist G z i l) = fun z => -D i.succ (fun z => G.b z l) z - D l.succ (fun z => G.b z i) z := funext fun z => by unfold twist; rw [sb, zD (fun z => by rw [s0]; rfl)]; unfold LCC10.one; simp
    rw [q]; exact (LCC10.D_cd' ((sf e hz).2.2.2.1 l) _ (by simp)).neg.sub (LCC10.D_cd' ((sf e hz).2.2.2.1 i) _ (by simp))
  have gg : ∀ j i e, place e ∉ Z → ContDiffAt ℝ ∞ (fun z => gait G j z i) e := fun j i e hz => (LCC10.D_cd' (xi j i e hz) 0 (by simp)).add ((sf e hz).2.2.2.1 i)
  set H : Event → ℝ := fun z => S.f (place z) ^ 7 / (2 * S.n (place z)) / κ with hH
  have cH : ∀ e, place e ∉ Z → ContDiffAt ℝ ∞ H e := fun e hz => ((((fS e hz).pow 7).div (contDiffAt_const.mul (nS e hz)) (by have := hS.n0 (place e); positivity))).div_const κ
  set Q : Fin k → Event → ℝ := fun j z => (K j).M (place z) * (S.f (place z) ^ 5 / S.n (place z)) with hQ
  have cQ : ∀ j e, place e ∉ Z → ContDiffAt ℝ ∞ (Q j) e := fun j e hz => (cM j e hz).mul (((fS e hz).pow 5).div (nS e hz) (hS.n0 _).ne')
  have cB : ∀ e, place e ∉ Z → ContDiffAt ℝ ∞ (beat S X) e := fun e hz => by
    have f0 := (hS.f0 (place e)).ne'
    exact ((sx e hz).1.div (fS e hz) f0).sub (((nS e hz).mul (sx e hz).2.1).div ((fS e hz).pow 2) (pow_ne_zero _ f0))
  -- four arrows
  set V0 : Event → ℝ := fun e => ∑ i, ∑ l, (H e * twist G e i l) * X.s e i l + ∑ j, ∑ i, (Q j e * gait G j e i) * X.x j e i with hV0
  set V : Fin 3 → Event → ℝ := fun i e => -2 * ∑ l, (H e * twist G e i l) * X.b e l - ∑ j, (((K j).M (place e) * G.x j e i) * beat S X e + ((K j).m (place e) * (K j).f * G.x j e i) * X.u e) with hV
  have c0 : ContDiff ℝ ∞ V0 := patch cA dA (fun e hz => (ContDiffAt.sum fun i _ => ContDiffAt.sum fun l _ => ((cH e hz).mul (gt i l e hz)).mul ((sx e hz).2.2.1 i l)).add (ContDiffAt.sum fun j _ => ContDiffAt.sum fun i _ => ((cQ j e hz).mul (gg j i e hz)).mul (xi' j i e hz)))
    fun e h => by simp only [hV0, tA e h, gA e h, mul_zero, zero_mul, Finset.sum_const_zero, add_zero]
  have cV : ∀ i, ContDiff ℝ ∞ (V i) := fun i => patch cA dA (fun e hz => (contDiffAt_const.mul (ContDiffAt.sum fun l _ => ((cH e hz).mul (gt i l e hz)).mul ((sx e hz).2.2.2.1 l))).sub
      (ContDiffAt.sum fun j _ => (((cM j e hz).mul (xi j i e hz)).mul (cB e hz)).add ((((cm j e hz).mul contDiffAt_const).mul (xi j i e hz)).mul (sx e hz).2.2.2.2.2.1)))
    fun e h => by simp only [hV, tA e h, (oA e h).2, PiLp.zero_apply, mul_zero, zero_mul, Finset.sum_const_zero, add_zero, sub_zero]
  have s0' : HasCompactSupport V0 := HasCompactSupport.intro cC fun e he => by
    obtain ⟨_, _, s, _, _, _, _, x⟩ := z e he; simp [hV0, s, x]
  have sV : ∀ i, HasCompactSupport (V i) := fun i => HasCompactSupport.intro cC fun e he => by
    obtain ⟨a, d, s, b, _, u, _, _⟩ := z e he; simp [hV, beat, a, d, b, u]
  have I0 := slope_none c0 s0' 0
  have I := fun i : Fin 3 => slope_none (cV i) (sV i) i.succ
  suffices key : ∀ e, place e ∉ Z → two c K S G X e = D 0 V0 e + ∑ i : Fin 3, D i.succ (V i) e by
    rw [integral_congr_ae ((null hS).mono fun e hz => key e hz)]
    exact (integral_add I0.1 (integrable_finsetSum _ fun i _ => (I i).1)).trans (by rw [I0.2, integral_finsetSum _ fun i _ => (I i).1, Finset.sum_eq_zero fun i _ => (I i).2, add_zero])
  intro e hz
  have O : ∀ {F : Event → ℝ} (c : Fin 4), ContDiffAt ℝ ∞ F e → HasD c F (D c F e) e := fun c h => HasD.of h
  have sg : swell S G e = 0 := by
    have l1 : spread G.l e = 0 := Finset.sum_eq_zero fun i _ => zD (fun z => by rw [l0]; rfl) _ _
    unfold swell; simp only [zD d0, l1, sb, bf]; simp
  have P := drag_pol (c := c) (S := S) (K := K) (x := place e) (jt G e) (jt X e) (a0 e) (d0 e) (fun i l => by change G.s e i l = 0; rw [s0]; rfl) (fun i => by change G.p e i = 0; rw [p0]; rfl) (fun i => zD a0 _ _) (fun i => zD d0 _ _) (fun i => zD u0 _ _) (fun m i l => zD (fun z => by rw [s0]; rfl) _ _) fun g => bal g e
  unfold two; rw [sg, P, zero_mul, mul_zero, zero_div, sub_zero, ← hκ]
  have z0 : ∀ {F : Space → ℝ}, ContDiffAt ℝ ∞ (fun z => F (place z)) e → D 0 (fun z => F (place z)) e = 0 := fun h => D_place' _ e (h.differentiableAt (by simp))
  have H0 : D 0 H e = 0 := z0 (F := fun x => S.f x ^ 7 / (2 * S.n x) / κ) (cH e hz)
  have Q0 : ∀ j, D 0 (Q j) e = 0 := fun j => z0 (F := fun x => (K j).M x * (S.f x ^ 5 / S.n x)) (cQ j e hz)
  -- the slopes of the arrows
  have r1 : HasD 0 (fun e => ∑ i, ∑ l, (H e * twist G e i l) * X.s e i l) (∑ i, ∑ l, H e * twist G e i l * D 0 (fun z => X.s z i l) e) e := by
    have := HasD.sum Finset.univ fun i : Fin 3 => HasD.sum Finset.univ fun l : Fin 3 => hmul (hmul (O 0 (cH e hz)) (O 0 (gt i l e hz))) (O 0 ((sx e hz).2.2.1 i l))
    refine ⟨this.d, this.v.trans (Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => ?_)⟩
    rw [H0, still]; ring
  have r2 : HasD 0 (fun e => ∑ j, ∑ i, (Q j e * gait G j e i) * X.x j e i) (∑ j, ∑ i, Q j e * gait G j e i * D 0 (fun z => X.x j z i) e) e := by
    have := HasD.sum Finset.univ fun j : Fin k => HasD.sum Finset.univ fun i : Fin 3 => hmul (hmul (O 0 (cQ j e hz)) (O 0 (gg j i e hz))) (O 0 (xi' j i e hz))
    refine ⟨this.d, this.v.trans (Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun i _ => ?_)⟩
    rw [Q0, mat]; ring
  have a1 : ∀ i : Fin 3, HasD i.succ (fun e => ∑ l, (H e * twist G e i l) * X.b e l) (∑ l : Fin 3, H e * twist G e i l * D i.succ (fun z => X.b z l) e + ∑ l, D i.succ (fun z => H z * twist G z i l) e * X.b e l) e := fun i => by
    have := HasD.sum Finset.univ fun l : Fin 3 => hmul (O i.succ ((cH e hz).mul (gt i l e hz))) (O i.succ ((sx e hz).2.2.2.1 l))
    exact ⟨this.d, this.v.trans Finset.sum_add_distrib⟩
  have a2 : ∀ i : Fin 3, HasD i.succ (fun e => ∑ j, (((K j).M (place e) * G.x j e i) * beat S X e + ((K j).m (place e) * (K j).f * G.x j e i) * X.u e))
      (∑ j, G.x j e i * ((K j).M (place e) * D i.succ (beat S X) e + (K j).m (place e) * (K j).f * D i.succ X.u e) + (∑ j, D i.succ (fun z => (K j).M (place z) * G.x j z i) e * beat S X e + ∑ j, D i.succ (fun z => (K j).m (place z) * (K j).f * G.x j z i) e * X.u e)) e := fun i => by
    have := HasD.sum Finset.univ fun j : Fin k => (hmul (O i.succ ((cM j e hz).mul (xi j i e hz))) (O i.succ (cB e hz))).add (hmul (O i.succ (((cm j e hz).mul (contDiffAt_const (c := (K j).f))).mul (xi j i e hz))) (O i.succ (sx e hz).2.2.2.2.2.1))
    refine ⟨this.d, this.v.trans ?_⟩
    rw [← Finset.sum_add_distrib, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun j _ => by ring
  have e0 := (r1.add r2).v
  have ei := fun i => (((a1 i).cmul (-2)).sub (a2 i)).v
  -- sums one by one
  have h1 : ∑ i, ∑ l, jtw (jt G e) i l * jtw (jt X e) i l = ∑ i, ∑ l, twist G e i l * D 0 (fun z => X.s z i l) e - 2 * ∑ i : Fin 3, ∑ l : Fin 3, twist G e i l * D i.succ (fun z => X.b z l) e := by
    have q0 : ∀ i l : Fin 3, D 0 (fun z => G.s z i l) e = 0 := fun i l => zD (fun z => by rw [s0]; rfl) _ _
    have sy : ∀ i l, twist G e i l = twist G e l i := fun i l => by
      unfold twist; rw [q0, q0, sb]; unfold LCC10.one; simp; ring
    have tr : ∑ i, twist G e i i = 0 := by
      have b := sb e; unfold LCC9.spread at b
      unfold twist; rw [sb]; simp only [q0]; unfold LCC10.one; simp only [mul_zero, ite_self, add_zero, zero_sub, Finset.sum_sub_distrib, Finset.sum_neg_distrib]; rw [b]; ring
    have o : ∑ i, ∑ l, twist G e i l * LCC10.one i l (∑ m, Jdb (jt X e) m m) = 0 := by
      have : ∀ i, ∑ l, twist G e i l * LCC10.one i l (∑ m, Jdb (jt X e) m m) = twist G e i i * ∑ m, Jdb (jt X e) m m := fun i => by
        rw [Finset.sum_eq_single i (fun l _ h => by simp [LCC10.one, h.symm]) (by simp)]; simp [LCC10.one]
      rw [Finset.sum_congr rfl fun i _ => this i, ← Finset.sum_mul, tr, zero_mul]
    have sw : ∑ i, ∑ l, twist G e i l * Jdb (jt X e) l i = ∑ i, ∑ l, twist G e i l * Jdb (jt X e) i l := by rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by rw [sy]
    have s : ∑ i, ∑ l, jtw (jt G e) i l * jtw (jt X e) i l = ∑ i, ∑ l, twist G e i l * D 0 (fun z => X.s z i l) e - ∑ i, ∑ l, twist G e i l * Jdb (jt X e) i l - ∑ i, ∑ l, twist G e i l * Jdb (jt X e) l i + 2 / 3 * ∑ i, ∑ l, twist G e i l * LCC10.one i l (∑ m, Jdb (jt X e) m m) := by
      simp only [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by
        change twist G e i l * (D 0 (fun z => X.s z i l) e - Jdb (jt X e) i l - Jdb (jt X e) l i + 2 / 3 * LCC10.one i l (∑ m, Jdb (jt X e) m m)) = _; ring
    rw [s, o, sw]; change _ - ∑ i : Fin 3, ∑ l : Fin 3, twist G e i l * D i.succ (fun z => X.b z l) e - ∑ i : Fin 3, ∑ l : Fin 3, twist G e i l * D i.succ (fun z => X.b z l) e + _ = _; ring
  have h2 : ∑ g, Q g e * ∑ i, jga (jt G e) g i * jga (jt X e) g i = ∑ g, ∑ i, Q g e * gait G g e i * D 0 (fun z => X.x g z i) e + ∑ l, (∑ g, Q g e * gait G g e l) * X.b e l := by
    have : ∑ l, (∑ g, Q g e * gait G g e l) * X.b e l = ∑ g, ∑ l, Q g e * gait G g e l * X.b e l := by simp only [Finset.sum_mul]; rw [Finset.sum_comm]
    rw [this, ← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun g _ => ?_
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by change Q g e * (gait G g e i * (D 0 (fun z => X.x g z i) e + X.b e i)) = _; ring
  have h3 : 2 * ∑ i : Fin 3, ∑ l, D i.succ (fun z => H z * twist G z i l) e * X.b e l = -∑ l, (∑ g, Q g e * gait G g e l) * X.b e l := by
    rw [Finset.sum_comm, Finset.mul_sum, ← Finset.sum_neg_distrib]; refine Finset.sum_congr rfl fun l _ => ?_
    rw [← Finset.sum_mul]; have := drift e hz l
    linear_combination X.b e l * this
  have h4 : ∑ g, ∑ i, Jx (jt G e) g i * ((K g).M (place e) * dbt S (place e) (jt X e) i + (K g).m (place e) * (K g).f * Jdu (jt X e) i) = ∑ i : Fin 3, ∑ j, G.x j e i * ((K j).M (place e) * D i.succ (beat S X) e + (K j).m (place e) * (K j).f * D i.succ X.u e) := by
    rw [Finset.sum_comm]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun g _ => by rw [← beat_read hS oU fX trivial hz i]; rfl
  have h5 : ∑ i : Fin 3, ∑ j, D i.succ (fun z => (K j).M (place z) * G.x j z i) e * beat S X e = 0 := by
    rw [Finset.sum_comm]; exact Finset.sum_eq_zero fun j _ => by rw [← Finset.sum_mul, heap e hz j, zero_mul]
  have h6 : ∑ i : Fin 3, ∑ j, D i.succ (fun z => (K j).m (place z) * (K j).f * G.x j z i) e * X.u e = 0 := by
    rw [Finset.sum_comm]; exact Finset.sum_eq_zero fun j _ => by rw [← Finset.sum_mul, heap' e hz j, zero_mul]
  have h7 : ∑ i, ∑ l, H e * twist G e i l * D 0 (fun z => X.s z i l) e = H e * ∑ i, ∑ l, twist G e i l * D 0 (fun z => X.s z i l) e := by simp only [Finset.mul_sum, mul_assoc]
  have h8 : ∑ i : Fin 3, ∑ l : Fin 3, H e * twist G e i l * D i.succ (fun z => X.b z l) e = H e * ∑ i : Fin 3, ∑ l : Fin 3, twist G e i l * D i.succ (fun z => X.b z l) e := by simp only [Finset.mul_sum, mul_assoc]
  change H e * _ + ∑ g, Q g e * _ - _ = D 0 (fun e => _ + _) e + ∑ i : Fin 3, D i.succ (fun e => _ - _) e
  rw [e0, Finset.sum_congr rfl fun i _ => ei i, h1, h2, h4, h7]
  simp only [Finset.sum_sub_distrib, Finset.sum_add_distrib, ← Finset.mul_sum]
  rw [h5, h6, h8]; linear_combination h3
end LCC16
