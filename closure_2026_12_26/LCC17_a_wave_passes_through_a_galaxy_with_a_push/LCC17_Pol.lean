import LCC16_Turn
/-! What the action asks of a small ripple of shape, drift, push and matter that turns: the two-sided form, all that is zero taken out. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC17
open LCC1 LCC2 LCC3 LCC14
open LCC9 (dir)
open LCC10 (one)
variable {k : ℕ} {c : Par} {K : Fin k → Kind} {S : Rest} {x : Space}
/-- what is read of the shape alone -/
noncomputable def shp (S : Rest) (x : Space) (s t : Fin 3 → Fin 3 → ℝ) (ds dt : Fin 3 → Fin 3 → Fin 3 → ℝ) : ℝ :=
  (∑ i, ∑ l, 8 * (LCC14.sl S.n x i * LCC14.sl S.f x l) * ∑ m, (s i m * t m l + t i m * s m l)) - 4 * (∑ i, LCC14.sl S.n x i * LCC14.sl S.f x i) * (∑ i, ∑ l, s i l * t i l)
    + S.n x * S.f x * (∑ m, ∑ i, ∑ l, (-(1 / 2) * (ds m i l * dt m i l) + 1 / 2 * (ds m i l * dt i m l + dt m i l * ds i m l)))
    + ∑ m, (LCC14.sl S.n x m * S.f x + S.n x * LCC14.sl S.f x m) * ∑ i, ∑ l, (s i l * dt i m l + t i l * ds i m l - s i l * dt m i l - t i l * ds m i l)
/-- the second slope, two-sided -/
noncomputable def twi (F : Space → ℝ) (x v w : Space) : ℝ := (twice F x (v + w) - twice F x v - twice F x w) / 2
theorem wave_pol (j y : Jt k) (a0 : Ja j = 0) (d0 : Jd j = 0) (da0 : ∀ i, Jda j i = 0) (dd0 : ∀ i, Jdd j i = 0) (du0 : ∀ i, Jdu j i = 0)
    (dv0 : ∀ m, dv j m = 0) (dvy : ∀ m, dv y m = 0) (sa0 : sa S x j = 0) (z0 : pz S x j = 0) :
    pol (QQ c K S x) j y = S.f x ^ 7 / (2 * S.n x) / kpi c * ∑ i, ∑ l, jtw j i l * jtw y i l + ∑ g, (K g).M x * (S.f x ^ 5 / S.n x) * ∑ i, jga j g i * jga y g i
      - (∑ i, ∑ l, (8 / kpi c * LCC14.sl S.n x i * (Js j i l * Jdd y l) + 8 / kpi c * LCC14.sl S.f x l * (Js j i l * Jda y i)))
      + (kpi c)⁻¹ * shp S x (Js j) (Js y) (Jds j) (Jds y) + (∑ i, Jp j i * Jdu y i)
      - S.f x ^ 5 * S.n x * ((c.slope (load S x) * load S x / 2 - c.W (load S x) / 2) * (∑ i, ∑ l, Js j i l * Js y i l)
        + (∑ l, (c.slope (load S x) / load S x * py S x j l + c.slope (load S x) * ∑ i, dir (S.P x) i * Js j i l) * py S x y l) + c.slope (load S x) * ∑ i, ∑ l, dir (S.P x) i * (Js y i l * py S x j l))
      - ∑ g, ((K g).M x * (twi (fun x => S.n x / S.f x) x (Jx j g) (Jx y g) + ∑ i, Jx j g i * dbt S x y i) + (K g).m x * (K g).f * (twi S.Y x (Jx j g) (Jx y g) + ∑ i, Jx j g i * Jdu y i)) := by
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
  have b0 : bt S x j = 0 := by unfold bt; rw [a0, d0]; ring
  have db0 : ∀ i, dbt S x j i = 0 := fun i => by unfold dbt; rw [a0, d0, da0, dd0]; ring
  have asa : sa S x (j + y) = sa S x y := by rw [(ls1 S x).map_add, sa0, zero_add]
  have az : pz S x (j + y) = pz S x y := by rw [(lpz S x).map_add, z0, zero_add]
  have ay : ∀ i, py S x (j + y) i = py S x j i + py S x y i := fun i => (lpy S x i).map_add _ _
  have adv : ∀ m, dv (j + y) m = 0 := fun m => by rw [(ldv m).map_add, dv0, dvy, zero_add]
  have p3 : pol (q3 c) j y = 0 := by unfold pol q3; simp only [aJdd, aJda, da0, dd0, zero_add, zero_mul, Finset.sum_const_zero, mul_zero, sub_zero, sub_self]
  have p4 : pol (q4 c S x) j y = ∑ i, ∑ l, (8 / kpi c * LCC14.sl S.n x i * (Js j i l * Jdd y l) + 8 / kpi c * LCC14.sl S.f x l * (Js j i l * Jda y i)) := by
    unfold pol q4; simp only [aJs, aJdd, aJda, dd0, da0, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by ring
  have ss : ∑ m, ∑ q, (Js j m q + Js y m q) * (Js j m q + Js y m q) = ∑ m, ∑ q, Js j m q * Js j m q + ∑ m, ∑ q, Js y m q * Js y m q + 2 * ∑ m, ∑ q, Js j m q * Js y m q := by
    simp only [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by ring
  have p5 : pol (q5 c S x) j y = (kpi c)⁻¹ * ((∑ i, ∑ l, 8 * (LCC14.sl S.n x i * LCC14.sl S.f x l) * ∑ m, (Js j i m * Js y m l + Js y i m * Js j m l)) - 4 * (∑ i, LCC14.sl S.n x i * LCC14.sl S.f x i) * (∑ i, ∑ l, Js j i l * Js y i l)) := by
    unfold pol q5; simp only [aJs, ss]
    have : ∑ i, ∑ l, 8 / kpi c * (LCC14.sl S.n x i * LCC14.sl S.f x l) * ∑ m, (Js j i m + Js y i m) * (Js j m l + Js y m l)
        = ∑ i, ∑ l, 8 / kpi c * (LCC14.sl S.n x i * LCC14.sl S.f x l) * ∑ m, Js j i m * Js j m l + ∑ i, ∑ l, 8 / kpi c * (LCC14.sl S.n x i * LCC14.sl S.f x l) * ∑ m, Js y i m * Js y m l
          + (kpi c)⁻¹ * ∑ i, ∑ l, 8 * (LCC14.sl S.n x i * LCC14.sl S.f x l) * ∑ m, (Js j i m * Js y m l + Js y i m * Js j m l) := by
      simp only [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => Finset.sum_congr rfl fun m _ => by ring
    rw [this]; ring
  have p6 : pol (q6 c S x) j y = (kpi c)⁻¹ * (S.n x * S.f x * ∑ m, ∑ i, ∑ l, (-(1 / 2) * (Jds j m i l * Jds y m i l) + 1 / 2 * (Jds j m i l * Jds y i m l + Jds y m i l * Jds j i m l))) := by
    unfold pol q6; simp only [aJds]; rw [← mul_sub, ← mul_sub, div_eq_mul_inv, mul_comm _ (kpi c)⁻¹, mul_assoc]; congr 2
    simp only [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by ring
  have p7 : pol (q7 c S x) j y = 0 := by
    unfold pol q7; simp only [adv, dv0, dvy, mul_zero, add_zero, Finset.sum_const_zero, sub_zero]
  have p8 : pol (q8 c S x) j y = (kpi c)⁻¹ * ∑ m, (LCC14.sl S.n x m * S.f x + S.n x * LCC14.sl S.f x m) * ∑ i, ∑ l, (Js j i l * Jds y i m l + Js y i l * Jds j i m l - Js j i l * Jds y m i l - Js y i l * Jds j m i l) := by
    have g : ∀ z : Jt k, (∀ m, dv z m = 0) → ∀ m, ∑ i, ∑ l, (Js z i l * Jds z i m l - Js z i l * Jds z m i l + Js z m i * Jds z l l i) = ∑ i, ∑ l, (Js z i l * Jds z i m l - Js z i l * Jds z m i l) := fun z h m => by
      simp only [Finset.sum_add_distrib, ← Finset.mul_sum]
      have : ∀ i, ∑ l, Jds z l l i = 0 := h
      simp only [this, mul_zero, Finset.sum_const_zero, add_zero]
    unfold pol q8; rw [← mul_sub, ← mul_sub]; congr 1
    simp only [g _ adv, g _ dv0, g _ dvy]
    rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]; refine Finset.sum_congr rfl fun m _ => ?_
    rw [← mul_sub, ← mul_sub]; congr 1
    simp only [← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by simp only [aJs, aJds]; ring
  have p9 : pol q9 j y = ∑ i, Jp j i * Jdu y i := by
    unfold pol q9; simp only [aJp, aJdu, du0, ← Finset.sum_sub_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
  have p10 : pol (q10 c S x) j y = S.f x ^ 5 * S.n x * ((c.slope (load S x) * load S x / 2 - c.W (load S x) / 2) * (∑ i, ∑ l, Js j i l * Js y i l)
        + (∑ l, (c.slope (load S x) / load S x * py S x j l + c.slope (load S x) * ∑ i, dir (S.P x) i * Js j i l) * py S x y l) + c.slope (load S x) * ∑ i, ∑ l, dir (S.P x) i * (Js y i l * py S x j l)) := by
    have yy : ∑ i, (py S x j i + py S x y i) * (py S x j i + py S x y i) = ∑ i, py S x j i * py S x j i + ∑ i, py S x y i * py S x y i + 2 * ∑ i, py S x j i * py S x y i := by
      simp only [Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
    have sy : ∑ i, ∑ l, dir (S.P x) i * ((Js j i l + Js y i l) * (py S x j l + py S x y l)) = ∑ i, ∑ l, dir (S.P x) i * (Js j i l * py S x j l) + ∑ i, ∑ l, dir (S.P x) i * (Js y i l * py S x y l)
        + ∑ i, ∑ l, dir (S.P x) i * (Js j i l * py S x y l) + ∑ i, ∑ l, dir (S.P x) i * (Js y i l * py S x j l) := by
      simp only [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by ring
    have z : ∑ l, (c.slope (load S x) / load S x * py S x j l + c.slope (load S x) * ∑ i, dir (S.P x) i * Js j i l) * py S x y l
        = c.slope (load S x) / load S x * ∑ i, py S x j i * py S x y i + c.slope (load S x) * ∑ i, ∑ l, dir (S.P x) i * (Js j i l * py S x y l) := by
      rw [Finset.sum_comm (f := fun i l => dir (S.P x) i * (Js j i l * py S x y l)), Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl fun l _ => ?_
      rw [add_mul, mul_assoc, mul_assoc, Finset.sum_mul]; congr 2; exact Finset.sum_congr rfl fun i _ => by ring
    rw [z]; unfold pol q10; simp only [asa, az, ay, sa0, z0, aJa, aJd, aJs, a0, d0, zero_add, zero_mul, mul_zero, add_zero]
    rw [ss, yy, sy]; ring
  have p11 : pol (q11 K S x) j y = ∑ g, ((K g).M x * (twi (fun x => S.n x / S.f x) x (Jx j g) (Jx y g) + ∑ i, Jx j g i * dbt S x y i) + (K g).m x * (K g).f * (twi S.Y x (Jx j g) (Jx y g) + ∑ i, Jx j g i * Jdu y i)) := by
    unfold pol q11; rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun g _ => ?_
    have adb : ∀ i, dbt S x (j + y) i = dbt S x y i := fun i => by rw [(ldbt S x i).map_add, db0, zero_add]
    have abt : bt S x (j + y) = bt S x y := by rw [(lbt S x).map_add, b0, zero_add]
    have s1 : ∑ i, (Jx j g + Jx y g) i * dbt S x y i = ∑ i, Jx j g i * dbt S x y i + ∑ i, Jx y g i * dbt S x y i := by rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by rw [PiLp.add_apply]; ring
    have s2 : ∑ i, (Jx j g + Jx y g) i * Jdu y i = ∑ i, Jx j g i * Jdu y i + ∑ i, Jx y g i * Jdu y i := by rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by rw [PiLp.add_apply]; ring
    simp only [adb, abt, aJx, aJd, aJdu, d0, du0, db0, b0, zero_add, mul_zero, zero_mul, Finset.sum_const_zero, add_zero, sub_zero]
    rw [s1, s2]; unfold twi; ring
  rw [p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11]; unfold shp; ring
end LCC17
