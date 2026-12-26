import LCC14_Law
/-! Changes of one field alone, and what the ripple's action reads of them. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC4 (HasD D_near emb)
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix hmul)
set_option linter.unusedSectionVars false
variable {k : ℕ} {c : Par} {K : Fin k → Kind} {S : Rest} {Z : Set Space} {J : Set ℝ} {G Φ : Rip k} {e : Event} {t : ℝ} {m : ℕ}

/-! ### one slot at a time -/
noncomputable def ya (u : ℝ) (v : Fin 3 → ℝ) : Jt k := ((u, 0, 0, 0, 0, 0), (v, 0, 0), (0, 0, 0), 0)
noncomputable def yd (u : ℝ) (v : Fin 3 → ℝ) : Jt k := ((0, u, 0, 0, 0, 0), (0, v, 0), (0, 0, 0), 0)
noncomputable def yu (v : Fin 3 → ℝ) : Jt k := ((0, 0, 0, 0, 0, 0), (0, 0, v), (0, 0, 0), 0)
noncomputable def yb (u : Space) (v : Fin 3 → Fin 3 → ℝ) : Jt k := ((0, 0, 0, u, 0, 0), (0, 0, 0), (0, 0, v), 0)
noncomputable def yp (u : Space) : Jt k := ((0, 0, 0, 0, u, 0), (0, 0, 0), (0, 0, 0), 0)
noncomputable def ys (u u' : Shape) (v : Fin 3 → Shape) : Jt k := ((0, 0, u, 0, 0, 0), (0, 0, 0), (u', v, 0), 0)

section
variable (j y : Jt k)
lemma aJa : Ja (j + y) = Ja j + Ja y := rfl
lemma aJd : Jd (j + y) = Jd j + Jd y := rfl
lemma aJs (i l) : Js (j + y) i l = Js j i l + Js y i l := rfl
lemma aJb (i) : Jb (j + y) i = Jb j i + Jb y i := rfl
lemma aJp (i) : Jp (j + y) i = Jp j i + Jp y i := rfl
lemma aJx (h) : Jx (j + y) h = Jx j h + Jx y h := rfl
lemma aJda (i) : Jda (j + y) i = Jda j i + Jda y i := rfl
lemma aJdd (i) : Jdd (j + y) i = Jdd j i + Jdd y i := rfl
lemma aJdu (i) : Jdu (j + y) i = Jdu j i + Jdu y i := rfl
lemma aJst (i l) : Jst (j + y) i l = Jst j i l + Jst y i l := rfl
lemma aJds (m i l) : Jds (j + y) m i l = Jds j m i l + Jds y m i l := rfl
lemma aJdb (i l) : Jdb (j + y) i l = Jdb j i l + Jdb y i l := rfl
lemma aJv (h i) : Jv (j + y) h i = Jv j h i + Jv y h i := rfl
end
lemma twice0 (F : Space → ℝ) (x : Space) : twice F x 0 = 0 := by unfold twice; simp
lemma one0 (i l : Fin 3) : LCC10.one i l 0 = 0 := by unfold LCC10.one; split_ifs <;> rfl

/-- the two-sided form, part by part -/
lemma pol_parts (x : Space) (j y : Jt k) : pol (QQ c K S x) j y = pol (q1 c S x) j y + pol (q2 K S x) j y + (pol (q3 c) j y - pol (q4 c S x) j y + pol (q5 c S x) j y + pol (q6 c S x) j y - pol (q7 c S x) j y + pol (q8 c S x) j y) + pol q9 j y - pol (q10 c S x) j y - pol (q11 K S x) j y := by
  unfold pol QQ; ring

/-- what is read when n's ripple alone is changed -/
noncomputable def La (c : Par) (K : Fin k → Kind) (S : Rest) (x : Space) (j : Jt k) (u : ℝ) (v : Fin 3 → ℝ) : ℝ :=
  8 / kpi c * (∑ i, Jdd j i * v i) - (∑ i, ∑ l, 8 / kpi c * sl S.f x l * (Js j i l * v i)) - (kpi c)⁻¹ * (∑ m, (sl S.f x m * u + S.f x * v m) * dv j m)
  - S.f x ^ 5 * (5 * c.W (load S x) / S.f x * (u * Jd j) + c.slope (load S x) * (u * pz S x j))
  - ∑ h, (K h).M x * ((∑ i, Jx j h i * ((S.f x)⁻¹ * v i - sl S.f x i / S.f x ^ 2 * u)) - (S.f x)⁻¹ * (Jd j * ((S.f x)⁻¹ * u)))
theorem pol_a (x : Space) (j : Jt k) (u : ℝ) (v : Fin 3 → ℝ) : pol (QQ c K S x) j (ya u v) = La c K S x j u v := by
  have hJa : Ja (ya (k := k) u v) = u := rfl
  have hJd : Jd (ya (k := k) u v) = 0 := rfl
  have hJs : ∀ i l, Js (ya (k := k) u v) i l = 0 := fun _ _ => rfl
  have hJb : ∀ i, Jb (ya (k := k) u v) i = 0 := fun _ => rfl
  have hJp : ∀ i, Jp (ya (k := k) u v) i = 0 := fun _ => rfl
  have hJx : ∀ h, Jx (ya (k := k) u v) h = 0 := fun _ => rfl
  have hJda : ∀ i, Jda (ya (k := k) u v) i = v i := fun _ => rfl
  have hJdd : ∀ i, Jdd (ya (k := k) u v) i = 0 := fun _ => rfl
  have hJdu : ∀ i, Jdu (ya (k := k) u v) i = 0 := fun _ => rfl
  have hJst : ∀ i l, Jst (ya (k := k) u v) i l = 0 := fun _ _ => rfl
  have hJds : ∀ m i l, Jds (ya (k := k) u v) m i l = 0 := fun _ _ _ => rfl
  have hJdb : ∀ i l, Jdb (ya (k := k) u v) i l = 0 := fun _ _ => rfl
  have hJv : ∀ h i, Jv (ya (k := k) u v) h i = 0 := fun _ _ => rfl
  have z0 : ∀ i, (0 : Space) i = 0 := fun _ => rfl
  rw [pol_parts]
  have p1 : pol (q1 c S x) j (ya u v) = 0 := by unfold pol q1 jtw; simp only [aJst, aJdb, hJst, hJdb, add_zero, Finset.sum_const_zero, one0, sub_zero, mul_zero, sub_self]
  have p2 : pol (q2 K S x) j (ya u v) = 0 := by unfold pol q2 jga; simp only [aJv, aJb, hJv, hJb, add_zero, Finset.sum_const_zero, sub_zero, mul_zero, sub_self]
  have p3 : pol (q3 c) j (ya u v) = 8 / kpi c * ∑ i, Jdd j i * v i := by unfold pol q3; simp only [aJdd, aJda, hJdd, hJda, add_zero, mul_add, zero_mul, Finset.sum_const_zero, mul_zero, sub_zero, Finset.sum_add_distrib]; ring
  have p4 : pol (q4 c S x) j (ya u v) = ∑ i, ∑ l, 8 / kpi c * sl S.f x l * (Js j i l * v i) := by unfold pol q4; simp only [aJs, aJdd, aJda, hJs, hJdd, hJda, add_zero, mul_add, zero_mul, Finset.sum_const_zero, mul_zero, sub_zero, Finset.sum_add_distrib]; ring
  have p5 : pol (q5 c S x) j (ya u v) = 0 := by unfold pol q5; simp only [aJs, hJs, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p6 : pol (q6 c S x) j (ya u v) = 0 := by unfold pol q6; simp only [aJds, hJds, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p7 : pol (q7 c S x) j (ya u v) = (kpi c)⁻¹ * ∑ m, (sl S.f x m * u + S.f x * v m) * dv j m := by
    unfold pol q7 dv; simp only [aJds, aJd, aJa, aJda, aJdd, hJds, hJd, hJa, hJda, hJdd, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, ← mul_sub, ← Finset.sum_sub_distrib]
    congr 1; exact Finset.sum_congr rfl fun m _ => by ring
  have p8 : pol (q8 c S x) j (ya u v) = 0 := by unfold pol q8; simp only [aJs, aJds, hJs, hJds, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p9 : pol q9 j (ya u v) = 0 := by unfold pol q9; simp only [aJp, aJdu, hJp, hJdu, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have sz : sa S x (ya (k := k) u v) = 0 := by unfold sa; simp only [hJs, zero_mul, Finset.sum_const_zero]
  have sa' : sa S x (j + ya u v) = sa S x j := by unfold sa; simp only [aJs, hJs, add_zero]
  have zz : pz S x (ya (k := k) u v) = 0 := by unfold pz; simp only [sz, hJp, hJd, mul_zero, Finset.sum_const_zero, add_zero, sub_zero]
  have za : pz S x (j + ya u v) = pz S x j := by unfold pz; simp only [sa', aJp, aJd, hJp, hJd, add_zero]
  have yz : ∀ i, py S x (ya (k := k) u v) i = 0 := fun i => by unfold py; simp only [hJp, mul_zero, Finset.sum_const_zero, sub_zero]
  have ya' : ∀ i, py S x (j + ya u v) i = py S x j i := fun i => by unfold py; simp only [aJp, hJp, add_zero]
  have p10 : pol (q10 c S x) j (ya u v) = S.f x ^ 5 * (5 * c.W (load S x) / S.f x * (u * Jd j) + c.slope (load S x) * (u * pz S x j)) := by
    unfold pol q10; simp only [sz, sa', zz, za, yz, ya', aJa, aJd, aJs, hJa, hJd, hJs, add_zero, mul_zero, zero_mul, Finset.sum_const_zero, sub_zero]; ring
  have p11 : pol (q11 K S x) j (ya u v) = ∑ h, (K h).M x * ((∑ i, Jx j h i * ((S.f x)⁻¹ * v i - sl S.f x i / S.f x ^ 2 * u)) - (S.f x)⁻¹ * (Jd j * ((S.f x)⁻¹ * u))) := by
    unfold pol q11; rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun h _ => ?_
    have s : ∑ i, Jx j h i * dbt S x (j + ya u v) i = ∑ i, Jx j h i * dbt S x j i + ∑ i, Jx j h i * ((S.f x)⁻¹ * v i - sl S.f x i / S.f x ^ 2 * u) := by
      rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by unfold dbt; simp only [aJa, aJd, aJda, aJdd, hJa, hJd, hJda, hJdd, add_zero]; ring
    have b : bt S x (j + ya u v) = bt S x j + (S.f x)⁻¹ * u := by unfold bt; simp only [aJa, aJd, hJa, hJd, add_zero]; ring
    simp only [aJx, hJx, add_zero, twice0, aJd, hJd, aJdu, hJdu, z0, zero_mul, Finset.sum_const_zero, mul_zero, s, b]; ring
  rw [p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11]; unfold La; ring

/-- the same for the size alone -/
noncomputable def Ld (c : Par) (K : Fin k → Kind) (S : Rest) (x : Space) (j : Jt k) (u : ℝ) (v : Fin 3 → ℝ) : ℝ :=
  8 / kpi c * (∑ i, v i * Jda j i) - (∑ i, ∑ l, 8 / kpi c * sl S.n x i * (Js j i l * v l)) - (kpi c)⁻¹ * (∑ m, (sl S.n x m * u + S.n x * v m) * dv j m)
  - (S.f x ^ 5 * (5 * c.W (load S x) / S.f x * (Ja j * u) + c.slope (load S x) * (Ja j * (-(4 * load S x / S.f x * u))))
    + S.f x ^ 5 * S.n x * (20 * c.W (load S x) / S.f x ^ 2 * (Jd j * u) + rise c S x * (pz S x j * (-(4 * load S x / S.f x * u))) + c.slope (load S x) / 2 * (sa S x j * (-(4 * load S x / S.f x * u)))
      + c.slope (load S x) / S.f x * (u * pz S x j + Jd j * (-(4 * load S x / S.f x * u))) + c.slope (load S x) * load S x * (2 / S.f x * (u * sa S x j) - 12 / S.f x ^ 2 * (Jd j * u))))
  - ∑ h, (K h).M x * ((∑ i, Jx j h i * (-(S.n x / S.f x ^ 2 * v i) - (sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * u)) - (S.f x)⁻¹ * (u * bt S x j + Jd j * (-(S.n x / S.f x ^ 2 * u))))
theorem pol_d (x : Space) (j : Jt k) (u : ℝ) (v : Fin 3 → ℝ) : pol (QQ c K S x) j (yd u v) = Ld c K S x j u v := by
  have hJa : Ja (yd (k := k) u v) = 0 := rfl
  have hJd : Jd (yd (k := k) u v) = u := rfl
  have hJs : ∀ i l, Js (yd (k := k) u v) i l = 0 := fun _ _ => rfl
  have hJb : ∀ i, Jb (yd (k := k) u v) i = 0 := fun _ => rfl
  have hJp : ∀ i, Jp (yd (k := k) u v) i = 0 := fun _ => rfl
  have hJx : ∀ h, Jx (yd (k := k) u v) h = 0 := fun _ => rfl
  have hJda : ∀ i, Jda (yd (k := k) u v) i = 0 := fun _ => rfl
  have hJdd : ∀ i, Jdd (yd (k := k) u v) i = v i := fun _ => rfl
  have hJdu : ∀ i, Jdu (yd (k := k) u v) i = 0 := fun _ => rfl
  have hJst : ∀ i l, Jst (yd (k := k) u v) i l = 0 := fun _ _ => rfl
  have hJds : ∀ m i l, Jds (yd (k := k) u v) m i l = 0 := fun _ _ _ => rfl
  have hJdb : ∀ i l, Jdb (yd (k := k) u v) i l = 0 := fun _ _ => rfl
  have hJv : ∀ h i, Jv (yd (k := k) u v) h i = 0 := fun _ _ => rfl
  have z0 : ∀ i, (0 : Space) i = 0 := fun _ => rfl
  rw [pol_parts]
  have p1 : pol (q1 c S x) j (yd u v) = 0 := by unfold pol q1 jtw; simp only [aJst, aJdb, hJst, hJdb, add_zero, Finset.sum_const_zero, one0, sub_zero, mul_zero, sub_self]
  have p2 : pol (q2 K S x) j (yd u v) = 0 := by unfold pol q2 jga; simp only [aJv, aJb, hJv, hJb, add_zero, Finset.sum_const_zero, sub_zero, mul_zero, sub_self]
  have p3 : pol (q3 c) j (yd u v) = 8 / kpi c * ∑ i, v i * Jda j i := by unfold pol q3; simp only [aJdd, aJda, hJdd, hJda, add_zero, add_mul, zero_mul, Finset.sum_const_zero, mul_zero, sub_zero, Finset.sum_add_distrib]; ring
  have p4 : pol (q4 c S x) j (yd u v) = ∑ i, ∑ l, 8 / kpi c * sl S.n x i * (Js j i l * v l) := by unfold pol q4; simp only [aJs, aJdd, aJda, hJs, hJdd, hJda, add_zero, mul_add, zero_mul, Finset.sum_const_zero, mul_zero, sub_zero, Finset.sum_add_distrib]; ring
  have p5 : pol (q5 c S x) j (yd u v) = 0 := by unfold pol q5; simp only [aJs, hJs, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p6 : pol (q6 c S x) j (yd u v) = 0 := by unfold pol q6; simp only [aJds, hJds, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p7 : pol (q7 c S x) j (yd u v) = (kpi c)⁻¹ * ∑ m, (sl S.n x m * u + S.n x * v m) * dv j m := by
    unfold pol q7 dv; simp only [aJds, aJd, aJa, aJda, aJdd, hJds, hJd, hJa, hJda, hJdd, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, ← mul_sub, ← Finset.sum_sub_distrib]
    congr 1; exact Finset.sum_congr rfl fun m _ => by ring
  have p8 : pol (q8 c S x) j (yd u v) = 0 := by unfold pol q8; simp only [aJs, aJds, hJs, hJds, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p9 : pol q9 j (yd u v) = 0 := by unfold pol q9; simp only [aJp, aJdu, hJp, hJdu, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have sz : sa S x (yd (k := k) u v) = 0 := by unfold sa; simp only [hJs, zero_mul, Finset.sum_const_zero]
  have sa' : sa S x (j + yd u v) = sa S x j := by unfold sa; simp only [aJs, hJs, add_zero]
  have zz : pz S x (yd (k := k) u v) = -(4 * load S x / S.f x * u) := by unfold pz; simp only [sz, hJp, hJd, mul_zero, Finset.sum_const_zero, add_zero, zero_sub]
  have za : pz S x (j + yd u v) = pz S x j + -(4 * load S x / S.f x * u) := by unfold pz; simp only [sa', aJp, aJd, hJp, hJd, add_zero]; ring
  have yz : ∀ i, py S x (yd (k := k) u v) i = 0 := fun i => by unfold py; simp only [hJp, mul_zero, Finset.sum_const_zero, sub_zero]
  have ya' : ∀ i, py S x (j + yd u v) i = py S x j i := fun i => by unfold py; simp only [aJp, hJp, add_zero]
  have p10 : pol (q10 c S x) j (yd u v) = S.f x ^ 5 * (5 * c.W (load S x) / S.f x * (Ja j * u) + c.slope (load S x) * (Ja j * (-(4 * load S x / S.f x * u))))
      + S.f x ^ 5 * S.n x * (20 * c.W (load S x) / S.f x ^ 2 * (Jd j * u) + rise c S x * (pz S x j * (-(4 * load S x / S.f x * u))) + c.slope (load S x) / 2 * (sa S x j * (-(4 * load S x / S.f x * u)))
        + c.slope (load S x) / S.f x * (u * pz S x j + Jd j * (-(4 * load S x / S.f x * u))) + c.slope (load S x) * load S x * (2 / S.f x * (u * sa S x j) - 12 / S.f x ^ 2 * (Jd j * u))) := by
    unfold pol q10; simp only [sz, sa', zz, za, yz, ya', aJa, aJd, aJs, hJa, hJd, hJs, add_zero, mul_zero, zero_mul, Finset.sum_const_zero, sub_zero]; ring
  have p11 : pol (q11 K S x) j (yd u v) = ∑ h, (K h).M x * ((∑ i, Jx j h i * (-(S.n x / S.f x ^ 2 * v i) - (sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * u)) - (S.f x)⁻¹ * (u * bt S x j + Jd j * (-(S.n x / S.f x ^ 2 * u)))) := by
    unfold pol q11; rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun h _ => ?_
    have s : ∑ i, Jx j h i * dbt S x (j + yd u v) i = ∑ i, Jx j h i * dbt S x j i + ∑ i, Jx j h i * (-(S.n x / S.f x ^ 2 * v i) - (sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * u) := by
      rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by unfold dbt; simp only [aJa, aJd, aJda, aJdd, hJa, hJd, hJda, hJdd, add_zero]; ring
    have b : bt S x (j + yd u v) = bt S x j + -(S.n x / S.f x ^ 2 * u) := by unfold bt; simp only [aJa, aJd, hJa, hJd, add_zero]; ring
    have b' : bt S x (yd (k := k) u v) = -(S.n x / S.f x ^ 2 * u) := by unfold bt; simp only [hJa, hJd]; ring
    simp only [aJx, hJx, add_zero, twice0, aJd, hJd, aJdu, hJdu, z0, zero_mul, Finset.sum_const_zero, mul_zero, s, b, b']; ring
  rw [p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11]; unfold Ld; ring
/-- the push's slope alone -/
theorem pol_u (x : Space) (j : Jt k) (v : Fin 3 → ℝ) : pol (QQ c K S x) j (yu v) = ∑ i, Jp j i * v i - ∑ h, (K h).m x * (K h).f * ∑ i, Jx j h i * v i := by
  have hJa : Ja (yu (k := k) v) = 0 := rfl
  have hJd : Jd (yu (k := k) v) = 0 := rfl
  have hJs : ∀ i l, Js (yu (k := k) v) i l = 0 := fun _ _ => rfl
  have hJb : ∀ i, Jb (yu (k := k) v) i = 0 := fun _ => rfl
  have hJp : ∀ i, Jp (yu (k := k) v) i = 0 := fun _ => rfl
  have hJx : ∀ h, Jx (yu (k := k) v) h = 0 := fun _ => rfl
  have hJda : ∀ i, Jda (yu (k := k) v) i = 0 := fun _ => rfl
  have hJdd : ∀ i, Jdd (yu (k := k) v) i = 0 := fun _ => rfl
  have hJdu : ∀ i, Jdu (yu (k := k) v) i = v i := fun _ => rfl
  have hJst : ∀ i l, Jst (yu (k := k) v) i l = 0 := fun _ _ => rfl
  have hJds : ∀ m i l, Jds (yu (k := k) v) m i l = 0 := fun _ _ _ => rfl
  have hJdb : ∀ i l, Jdb (yu (k := k) v) i l = 0 := fun _ _ => rfl
  have hJv : ∀ h i, Jv (yu (k := k) v) h i = 0 := fun _ _ => rfl
  have z0 : ∀ i, (0 : Space) i = 0 := fun _ => rfl
  rw [pol_parts]
  have p1 : pol (q1 c S x) j (yu v) = 0 := by unfold pol q1 jtw; simp only [aJst, aJdb, hJst, hJdb, add_zero, Finset.sum_const_zero, one0, sub_zero, mul_zero, sub_self]
  have p2 : pol (q2 K S x) j (yu v) = 0 := by unfold pol q2 jga; simp only [aJv, aJb, hJv, hJb, add_zero, Finset.sum_const_zero, sub_zero, mul_zero, sub_self]
  have p3 : pol (q3 c) j (yu v) = 0 := by unfold pol q3; simp only [aJdd, aJda, hJdd, hJda, add_zero, Finset.sum_const_zero, mul_zero, sub_zero, sub_self]
  have p4 : pol (q4 c S x) j (yu v) = 0 := by unfold pol q4; simp only [aJs, aJdd, aJda, hJs, hJdd, hJda, add_zero, Finset.sum_const_zero, mul_zero, sub_zero, sub_self]
  have p5 : pol (q5 c S x) j (yu v) = 0 := by unfold pol q5; simp only [aJs, hJs, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p6 : pol (q6 c S x) j (yu v) = 0 := by unfold pol q6; simp only [aJds, hJds, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p7 : pol (q7 c S x) j (yu v) = 0 := by unfold pol q7 dv; simp only [aJds, aJd, aJa, aJda, aJdd, hJds, hJd, hJa, hJda, hJdd, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p8 : pol (q8 c S x) j (yu v) = 0 := by unfold pol q8; simp only [aJs, aJds, hJs, hJds, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p9 : pol q9 j (yu v) = ∑ i, Jp j i * v i := by unfold pol q9; simp only [aJp, aJdu, hJp, hJdu, add_zero, mul_add, zero_mul, Finset.sum_const_zero, sub_zero, Finset.sum_add_distrib]; ring
  have sz : sa S x (yu (k := k) v) = 0 := by unfold sa; simp only [hJs, zero_mul, Finset.sum_const_zero]
  have sa' : sa S x (j + yu v) = sa S x j := by unfold sa; simp only [aJs, hJs, add_zero]
  have zz : pz S x (yu (k := k) v) = 0 := by unfold pz; simp only [sz, hJp, hJd, mul_zero, Finset.sum_const_zero, add_zero, sub_zero]
  have za : pz S x (j + yu v) = pz S x j := by unfold pz; simp only [sa', aJp, aJd, hJp, hJd, add_zero]
  have yz : ∀ i, py S x (yu (k := k) v) i = 0 := fun i => by unfold py; simp only [hJp, mul_zero, Finset.sum_const_zero, sub_zero]
  have ya' : ∀ i, py S x (j + yu v) i = py S x j i := fun i => by unfold py; simp only [aJp, hJp, add_zero]
  have p10 : pol (q10 c S x) j (yu v) = 0 := by
    unfold pol q10; simp only [sz, sa', zz, za, yz, ya', aJa, aJd, aJs, hJa, hJd, hJs, add_zero, mul_zero, zero_mul, Finset.sum_const_zero, sub_zero, sub_self]
  have p11 : pol (q11 K S x) j (yu v) = ∑ h, (K h).m x * (K h).f * ∑ i, Jx j h i * v i := by
    unfold pol q11; rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun h _ => ?_
    have s : ∀ i, dbt S x (j + yu v) i = dbt S x j i := fun i => by unfold dbt; simp only [aJa, aJd, aJda, aJdd, hJa, hJd, hJda, hJdd, add_zero]
    have b : bt S x (j + yu v) = bt S x j := by unfold bt; simp only [aJa, aJd, hJa, hJd, add_zero]
    simp only [aJx, hJx, add_zero, twice0, aJd, hJd, aJdu, hJdu, z0, zero_mul, Finset.sum_const_zero, mul_zero, s, b, mul_add, Finset.sum_add_distrib]; ring
  rw [p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11]; ring
/-- the flux alone -/
noncomputable def Lp (c : Par) (S : Rest) (x : Space) (j : Jt k) (u : Space) : ℝ :=
  let zu := (S.f x ^ 4)⁻¹ * ∑ i, dir (S.P x) i * u i
  let yu := fun i : Fin 3 => (S.f x ^ 4)⁻¹ * (u i - dir (S.P x) i * ∑ l, dir (S.P x) l * u l)
  (∑ i, u i * Jdu j i) - (S.f x ^ 5 * (c.slope (load S x) * (Ja j * zu)) + S.f x ^ 5 * S.n x * (rise c S x * (pz S x j * zu) + c.slope (load S x) / load S x * (∑ i, py S x j i * yu i)
    + c.slope (load S x) * (∑ i, ∑ l, dir (S.P x) i * (Js j i l * yu l)) + c.slope (load S x) / 2 * (sa S x j * zu) + c.slope (load S x) / S.f x * (Jd j * zu)))
theorem pol_p (x : Space) (j : Jt k) (u : Space) : pol (QQ c K S x) j (yp u) = Lp c S x j u := by
  have hJa : Ja (yp (k := k) u) = 0 := rfl
  have hJd : Jd (yp (k := k) u) = 0 := rfl
  have hJs : ∀ i l, Js (yp (k := k) u) i l = 0 := fun _ _ => rfl
  have hJb : ∀ i, Jb (yp (k := k) u) i = 0 := fun _ => rfl
  have hJp : ∀ i, Jp (yp (k := k) u) i = u i := fun _ => rfl
  have hJx : ∀ h, Jx (yp (k := k) u) h = 0 := fun _ => rfl
  have hJda : ∀ i, Jda (yp (k := k) u) i = 0 := fun _ => rfl
  have hJdd : ∀ i, Jdd (yp (k := k) u) i = 0 := fun _ => rfl
  have hJdu : ∀ i, Jdu (yp (k := k) u) i = 0 := fun _ => rfl
  have hJst : ∀ i l, Jst (yp (k := k) u) i l = 0 := fun _ _ => rfl
  have hJds : ∀ m i l, Jds (yp (k := k) u) m i l = 0 := fun _ _ _ => rfl
  have hJdb : ∀ i l, Jdb (yp (k := k) u) i l = 0 := fun _ _ => rfl
  have hJv : ∀ h i, Jv (yp (k := k) u) h i = 0 := fun _ _ => rfl
  have z0 : ∀ i, (0 : Space) i = 0 := fun _ => rfl
  rw [pol_parts]
  have p1 : pol (q1 c S x) j (yp u) = 0 := by unfold pol q1 jtw; simp only [aJst, aJdb, hJst, hJdb, add_zero, Finset.sum_const_zero, one0, sub_zero, mul_zero, sub_self]
  have p2 : pol (q2 K S x) j (yp u) = 0 := by unfold pol q2 jga; simp only [aJv, aJb, hJv, hJb, add_zero, Finset.sum_const_zero, sub_zero, mul_zero, sub_self]
  have p3 : pol (q3 c) j (yp u) = 0 := by unfold pol q3; simp only [aJdd, aJda, hJdd, hJda, add_zero, Finset.sum_const_zero, mul_zero, sub_zero, sub_self]
  have p4 : pol (q4 c S x) j (yp u) = 0 := by unfold pol q4; simp only [aJs, aJdd, aJda, hJs, hJdd, hJda, add_zero, Finset.sum_const_zero, mul_zero, sub_zero, sub_self]
  have p5 : pol (q5 c S x) j (yp u) = 0 := by unfold pol q5; simp only [aJs, hJs, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p6 : pol (q6 c S x) j (yp u) = 0 := by unfold pol q6; simp only [aJds, hJds, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p7 : pol (q7 c S x) j (yp u) = 0 := by unfold pol q7 dv; simp only [aJds, aJd, aJa, aJda, aJdd, hJds, hJd, hJa, hJda, hJdd, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p8 : pol (q8 c S x) j (yp u) = 0 := by unfold pol q8; simp only [aJs, aJds, hJs, hJds, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p9 : pol q9 j (yp u) = ∑ i, u i * Jdu j i := by unfold pol q9; simp only [aJp, aJdu, hJp, hJdu, add_zero, add_mul, mul_zero, Finset.sum_const_zero, sub_zero, Finset.sum_add_distrib]; ring
  set zu := (S.f x ^ 4)⁻¹ * ∑ i, dir (S.P x) i * u i with hzu
  set y' := fun i : Fin 3 => (S.f x ^ 4)⁻¹ * (u i - dir (S.P x) i * ∑ l, dir (S.P x) l * u l) with hy'
  have sz : sa S x (yp (k := k) u) = 0 := by unfold sa; simp only [hJs, zero_mul, Finset.sum_const_zero]
  have sa' : sa S x (j + yp u) = sa S x j := by unfold sa; simp only [aJs, hJs, add_zero]
  have zz : pz S x (yp (k := k) u) = zu := by unfold pz; simp only [sz, hJp, hJd, mul_zero, add_zero, sub_zero, hzu]
  have za : pz S x (j + yp u) = pz S x j + zu := by unfold pz; simp only [sa', aJp, aJd, hJp, hJd, add_zero, hzu, mul_add, Finset.sum_add_distrib]; ring
  have yz : ∀ i, py S x (yp (k := k) u) i = y' i := fun i => by unfold py; simp only [hJp, hy']
  have ya' : ∀ i, py S x (j + yp u) i = py S x j i + y' i := fun i => by unfold py; simp only [aJp, hJp, hy', mul_add, Finset.sum_add_distrib]; ring
  have p10 : pol (q10 c S x) j (yp u) = S.f x ^ 5 * (c.slope (load S x) * (Ja j * zu)) + S.f x ^ 5 * S.n x * (rise c S x * (pz S x j * zu) + c.slope (load S x) / load S x * (∑ i, py S x j i * y' i)
    + c.slope (load S x) * (∑ i, ∑ l, dir (S.P x) i * (Js j i l * y' l)) + c.slope (load S x) / 2 * (sa S x j * zu) + c.slope (load S x) / S.f x * (Jd j * zu)) := by
    have a1 : ∑ i, py S x (j + yp u) i * py S x (j + yp u) i = ∑ i, py S x j i * py S x j i + 2 * ∑ i, py S x j i * y' i + ∑ i, y' i * y' i := by
      rw [Finset.mul_sum, ← Finset.sum_add_distrib, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by rw [ya']; ring
    have a2 : ∑ i, ∑ l, dir (S.P x) i * (Js (j + yp u) i l * py S x (j + yp u) l) = ∑ i, ∑ l, dir (S.P x) i * (Js j i l * py S x j l) + ∑ i, ∑ l, dir (S.P x) i * (Js j i l * y' l) := by
      rw [← Finset.sum_add_distrib]; refine Finset.sum_congr rfl fun i _ => ?_
      rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun l _ => by rw [ya', aJs, hJs]; ring
    unfold pol q10; rw [a1, a2]; simp only [sz, sa', zz, za, yz, aJa, aJd, aJs, hJa, hJd, hJs, add_zero, mul_zero, zero_mul, Finset.sum_const_zero, sub_zero]; ring
  have p11 : pol (q11 K S x) j (yp u) = 0 := by
    unfold pol q11; rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_eq_zero fun h _ => ?_
    have s : ∀ i, dbt S x (j + yp u) i = dbt S x j i := fun i => by unfold dbt; simp only [aJa, aJd, aJda, aJdd, hJa, hJd, hJda, hJdd, add_zero]
    have b : bt S x (j + yp u) = bt S x j := by unfold bt; simp only [aJa, aJd, hJa, hJd, add_zero]
    simp only [aJx, hJx, add_zero, twice0, aJd, hJd, aJdu, hJdu, z0, zero_mul, Finset.sum_const_zero, mul_zero, s, b]; ring
  rw [p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11]; unfold Lp; simp only [← hzu, ← hy']; ring
/-- a change that moves as j does, and changes nothing else -/
theorem pol_motion (x : Space) (j y : Jt k) (hJa : Ja y = 0) (hJd : Jd y = 0) (hJs : ∀ i l, Js y i l = 0) (hJp : ∀ i, Jp y i = 0) (hJx : ∀ h, Jx y h = 0) (hJda : ∀ i, Jda y i = 0) (hJdd : ∀ i, Jdd y i = 0) (hJdu : ∀ i, Jdu y i = 0)
    (hJds : ∀ m i l, Jds y m i l = 0) (ht : ∀ i l, jtw y i l = jtw j i l) (hg : ∀ h i, jga y h i = jga j h i) : pol (QQ c K S x) j y = 2 * (q1 c S x j + q2 K S x j) := by
  have z0 : ∀ i, (0 : Space) i = 0 := fun _ => rfl
  rw [pol_parts]
  have p1 : pol (q1 c S x) j y = 2 * q1 c S x j := by
    have : ∀ i l, jtw (j + y) i l = 2 * jtw j i l := fun i l => by rw [(ltw i l).map_add, ht]; ring
    unfold pol q1; simp only [this, ht]
    have s : ∑ i, ∑ l, 2 * jtw j i l * (2 * jtw j i l) = 4 * ∑ i, ∑ l, jtw j i l * jtw j i l := by simp only [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by ring
    rw [s]; ring
  have p2 : pol (q2 K S x) j y = 2 * q2 K S x j := by
    have : ∀ h i, jga (j + y) h i = 2 * jga j h i := fun h i => by rw [(lga h i).map_add, hg]; ring
    unfold pol q2; simp only [this, hg]; rw [Finset.mul_sum, ← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun h _ => ?_
    have s : ∑ i, 2 * jga j h i * (2 * jga j h i) = 4 * ∑ i, jga j h i * jga j h i := by simp only [Finset.mul_sum]; exact Finset.sum_congr rfl fun i _ => by ring
    rw [s]; ring
  have p3 : pol (q3 c) j y = 0 := by unfold pol q3; simp only [aJdd, aJda, hJdd, hJda, add_zero, Finset.sum_const_zero, mul_zero, sub_zero, sub_self]
  have p4 : pol (q4 c S x) j y = 0 := by unfold pol q4; simp only [aJs, aJdd, aJda, hJs, hJdd, hJda, add_zero, Finset.sum_const_zero, mul_zero, sub_zero, sub_self]
  have p5 : pol (q5 c S x) j y = 0 := by unfold pol q5; simp only [aJs, hJs, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p6 : pol (q6 c S x) j y = 0 := by unfold pol q6; simp only [aJds, hJds, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p7 : pol (q7 c S x) j y = 0 := by unfold pol q7 dv; simp only [aJds, aJd, aJa, aJda, aJdd, hJds, hJd, hJa, hJda, hJdd, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p8 : pol (q8 c S x) j y = 0 := by unfold pol q8; simp only [aJs, aJds, hJs, hJds, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have p9 : pol q9 j y = 0 := by unfold pol q9; simp only [aJp, aJdu, hJp, hJdu, add_zero, mul_zero, Finset.sum_const_zero, sub_zero, sub_self]
  have sz : sa S x y = 0 := by unfold sa; simp only [hJs, zero_mul, Finset.sum_const_zero]
  have sa' : sa S x (j + y) = sa S x j := by unfold sa; simp only [aJs, hJs, add_zero]
  have zz : pz S x y = 0 := by unfold pz; simp only [sz, hJp, hJd, mul_zero, Finset.sum_const_zero, add_zero, sub_zero]
  have za : pz S x (j + y) = pz S x j := by unfold pz; simp only [sa', aJp, aJd, hJp, hJd, add_zero]
  have yz : ∀ i, py S x y i = 0 := fun i => by unfold py; simp only [hJp, mul_zero, Finset.sum_const_zero, sub_zero]
  have ya' : ∀ i, py S x (j + y) i = py S x j i := fun i => by unfold py; simp only [aJp, hJp, add_zero]
  have p10 : pol (q10 c S x) j y = 0 := by
    unfold pol q10; simp only [sz, sa', zz, za, yz, ya', aJa, aJd, aJs, hJa, hJd, hJs, add_zero, mul_zero, zero_mul, Finset.sum_const_zero, sub_zero, sub_self]
  have p11 : pol (q11 K S x) j y = 0 := by
    unfold pol q11; rw [← Finset.sum_sub_distrib, ← Finset.sum_sub_distrib]
    refine Finset.sum_eq_zero fun h _ => ?_
    have s : ∀ i, dbt S x (j + y) i = dbt S x j i := fun i => by unfold dbt; simp only [aJa, aJd, aJda, aJdd, hJa, hJd, hJda, hJdd, add_zero]
    have b : bt S x (j + y) = bt S x j := by unfold bt; simp only [aJa, aJd, hJa, hJd, add_zero]
    simp only [aJx, hJx, add_zero, twice0, aJd, hJd, aJdu, hJdu, z0, zero_mul, Finset.sum_const_zero, mul_zero, s, b]; ring
  rw [p1, p2, p3, p4, p5, p6, p7, p8, p9, p10, p11]; ring

/-! ### the changes -/
noncomputable def Pa (a : Event → ℝ) : Rip k := ⟨a, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ _ => 0⟩
noncomputable def Pd (d : Event → ℝ) : Rip k := ⟨fun _ => 0, d, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ _ => 0⟩
noncomputable def Pb (b : Event → Space) : Rip k := ⟨fun _ => 0, fun _ => 0, fun _ => 0, b, fun _ => 0, fun _ => 0, fun _ => 0, fun _ _ => 0⟩
noncomputable def Pu (u : Event → ℝ) : Rip k := ⟨fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, u, fun _ => 0, fun _ _ => 0⟩
noncomputable def Pp (p : Event → Space) : Rip k := ⟨fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, p, fun _ _ => 0⟩
noncomputable def Ps (s : Event → Shape) : Rip k := ⟨fun _ => 0, fun _ => 0, s, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ _ => 0⟩
lemma D00 (c : Fin 4) : D c (fun _ => (0 : ℝ)) e = 0 := (HasD.const 0).v
lemma jt_a (a : Event → ℝ) : jt (Pa (k := k) a) e = ya (a e) fun i => D i.succ a e := by
  refine Prod.ext rfl (Prod.ext (Prod.ext rfl (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
  · funext i; exact D00 _
  · funext i; exact D00 _
  · funext i l; exact D00 _
  · funext m i l; exact D00 _
  · funext i l; exact D00 _
  · funext j; ext i; exact D00 _
lemma jt_d (d : Event → ℝ) : jt (Pd (k := k) d) e = yd (d e) fun i => D i.succ d e := by
  refine Prod.ext rfl (Prod.ext (Prod.ext ?_ (Prod.ext rfl ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
  · funext i; exact D00 _
  · funext i; exact D00 _
  · funext i l; exact D00 _
  · funext m i l; exact D00 _
  · funext i l; exact D00 _
  · funext j; ext i; exact D00 _
lemma jt_u (u : Event → ℝ) : jt (Pu (k := k) u) e = yu fun i => D i.succ u e := by
  refine Prod.ext rfl (Prod.ext (Prod.ext ?_ (Prod.ext ?_ rfl)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
  · funext i; exact D00 _
  · funext i; exact D00 _
  · funext i l; exact D00 _
  · funext m i l; exact D00 _
  · funext i l; exact D00 _
  · funext j; ext i; exact D00 _
lemma jt_b (b : Event → Space) : jt (Pb (k := k) b) e = yb (b e) fun i l => D i.succ (fun z => b z l) e := by
  refine Prod.ext rfl (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ rfl)) ?_))
  · funext i; exact D00 _
  · funext i; exact D00 _
  · funext i; exact D00 _
  · funext i l; exact D00 _
  · funext m i l; exact D00 _
  · funext j; ext i; exact D00 _
lemma jt_p (p : Event → Space) : jt (Pp (k := k) p) e = yp (p e) := by
  refine Prod.ext rfl (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) ?_))
  · funext i; exact D00 _
  · funext i; exact D00 _
  · funext i; exact D00 _
  · funext i l; exact D00 _
  · funext m i l; exact D00 _
  · funext i l; exact D00 _
  · funext j; ext i; exact D00 _
lemma jt_s (s : Event → Shape) : jt (Ps (k := k) s) e = ys (s e) (fun i l => D 0 (fun z => s z i l) e) fun m i l => D (Fin.succ m) (fun z => s z i l) e := by
  refine Prod.ext rfl (Prod.ext (Prod.ext ?_ (Prod.ext ?_ ?_)) (Prod.ext (Prod.ext rfl (Prod.ext rfl ?_)) ?_))
  · funext i; exact D00 _
  · funext i; exact D00 _
  · funext i; exact D00 _
  · funext i l; exact D00 _
  · funext j; ext i; exact D00 _
section
variable (oJ : IsOpen J)
include oJ
lemma Soft.sm {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] {f : Event → F} (h : ContDiff ℝ ∞ f) : Soft Z J f :=
  .of oJ (fun e _ _ => h.contDiffAt) (fun e _ => h.differentiable (by simp) e) fun e _ => .of ((h.fderiv_right (m := 1) (by simp)).contDiffAt)
lemma v00 : Jump Z J fun e => (WithLp.toLp 2 fun i => D 0 (fun _ => (0 : Space) i) e : Space) := by
  have : (fun e : Event => (WithLp.toLp 2 fun i => D 0 (fun _ => (0 : Space) i) e : Space)) = fun _ => 0 := by funext e; ext i; exact D00 _
  rw [this]; exact ((Soft.sm oJ contDiff_const).kink oJ).jump oJ
lemma k00 : Kink Z J fun _ => (0 : ℝ) := (Soft.sm oJ contDiff_const).kink oJ
lemma s00 {F : Type*} [NormedAddCommGroup F] [NormedSpace ℝ F] : Soft Z J fun _ => (0 : F) := Soft.sm oJ contDiff_const
lemma j00 : Jump Z J fun _ => (0 : Space) := ((Soft.sm oJ contDiff_const).kink oJ).jump oJ
lemma fPa {a : Event → ℝ} (h : Kink Z J a) : Fair Z J (Pa (k := k) a) :=
  ⟨h, k00 oJ, s00 oJ, s00 oJ, s00 oJ, k00 oJ, j00 oJ, fun _ => j00 oJ, fun _ => v00 oJ, fun _ _ _ _ => rfl, fun _ _ => Finset.sum_eq_zero fun _ _ => rfl⟩
lemma fPd {d : Event → ℝ} (h : Kink Z J d) : Fair Z J (Pd (k := k) d) :=
  ⟨k00 oJ, h, s00 oJ, s00 oJ, s00 oJ, k00 oJ, j00 oJ, fun _ => j00 oJ, fun _ => v00 oJ, fun _ _ _ _ => rfl, fun _ _ => Finset.sum_eq_zero fun _ _ => rfl⟩
lemma fPu {u : Event → ℝ} (h : Kink Z J u) : Fair Z J (Pu (k := k) u) :=
  ⟨k00 oJ, k00 oJ, s00 oJ, s00 oJ, s00 oJ, h, j00 oJ, fun _ => j00 oJ, fun _ => v00 oJ, fun _ _ _ _ => rfl, fun _ _ => Finset.sum_eq_zero fun _ _ => rfl⟩
lemma fPb {b : Event → Space} (h : Soft Z J b) : Fair Z J (Pb (k := k) b) :=
  ⟨k00 oJ, k00 oJ, s00 oJ, h, s00 oJ, k00 oJ, j00 oJ, fun _ => j00 oJ, fun _ => v00 oJ, fun _ _ _ _ => rfl, fun _ _ => Finset.sum_eq_zero fun _ _ => rfl⟩
lemma fPp {p : Event → Space} (h : Jump Z J p) : Fair Z J (Pp (k := k) p) :=
  ⟨k00 oJ, k00 oJ, s00 oJ, s00 oJ, s00 oJ, k00 oJ, h, fun _ => j00 oJ, fun _ => v00 oJ, fun _ _ _ _ => rfl, fun _ _ => Finset.sum_eq_zero fun _ _ => rfl⟩
lemma fPs {s : Event → Shape} (h : Soft Z J s) (sym : ∀ e i l, s e i l = s e l i) (ev : ∀ e, ∑ i, s e i i = 0) : Fair Z J (Ps (k := k) s) :=
  ⟨k00 oJ, k00 oJ, h, s00 oJ, s00 oJ, k00 oJ, j00 oJ, fun _ => j00 oJ, fun _ => v00 oJ, fun e _ i l => sym e i l, fun e _ => ev e⟩
end
lemma xzero (R m) : De Z J m fun e => bx R (place e) * (0 : ℝ) := De.zero.congr fun _ _ _ => mul_zero _
lemma dPa {a : Event → ℝ} (h : De Z J 1 a) (h' : ∀ i : Fin 3, De Z J 2 (D i.succ a)) : Fd Z J (Pa (k := k) a) :=
  ⟨by rw [(funext fun e => jt_a _ : jt (Pa (k := k) a) = _)]; exact ⟨h, .zero, fun _ _ => .zero, fun _ => .zero, fun _ => .zero, fun R m _ _ => xzero R m, h', fun _ => .zero, fun _ => .zero, fun _ _ => .zero, fun _ _ _ => .zero, fun _ _ => .zero, fun R m _ _ => xzero R m⟩, .zero⟩
lemma dPd {d : Event → ℝ} (h : De Z J 1 d) (h' : ∀ i : Fin 3, De Z J 2 (D i.succ d)) : Fd Z J (Pd (k := k) d) :=
  ⟨by rw [(funext fun e => jt_d _ : jt (Pd (k := k) d) = _)]; exact ⟨.zero, h, fun _ _ => .zero, fun _ => .zero, fun _ => .zero, fun R m _ _ => xzero R m, fun _ => .zero, h', fun _ => .zero, fun _ _ => .zero, fun _ _ _ => .zero, fun _ _ => .zero, fun R m _ _ => xzero R m⟩, .zero⟩
lemma dPu {u : Event → ℝ} (h : De Z J 1 u) (h' : ∀ i : Fin 3, De Z J 2 (D i.succ u)) : Fd Z J (Pu (k := k) u) :=
  ⟨by rw [(funext fun e => jt_u _ : jt (Pu (k := k) u) = _)]; exact ⟨.zero, .zero, fun _ _ => .zero, fun _ => .zero, fun _ => .zero, fun R m _ _ => xzero R m, fun _ => .zero, fun _ => .zero, h', fun _ _ => .zero, fun _ _ _ => .zero, fun _ _ => .zero, fun R m _ _ => xzero R m⟩, h⟩
lemma dPb {b : Event → Space} (h : ∀ i, De Z J 1 fun e => b e i) (h' : ∀ i l : Fin 3, De Z J 2 (D i.succ fun z => b z l)) : Fd Z J (Pb (k := k) b) :=
  ⟨by rw [(funext fun e => jt_b _ : jt (Pb (k := k) b) = _)]; exact ⟨.zero, .zero, fun _ _ => .zero, h, fun _ => .zero, fun R m _ _ => xzero R m, fun _ => .zero, fun _ => .zero, fun _ => .zero, fun _ _ => .zero, fun _ _ _ => .zero, h', fun R m _ _ => xzero R m⟩, .zero⟩
lemma dPp {p : Event → Space} (h : ∀ i, De Z J 2 fun e => p e i) : Fd Z J (Pp (k := k) p) :=
  ⟨by rw [(funext fun e => jt_p _ : jt (Pp (k := k) p) = _)]; exact ⟨.zero, .zero, fun _ _ => .zero, fun _ => .zero, h, fun R m _ _ => xzero R m, fun _ => .zero, fun _ => .zero, fun _ => .zero, fun _ _ => .zero, fun _ _ _ => .zero, fun _ _ => .zero, fun R m _ _ => xzero R m⟩, .zero⟩
lemma dPs {s : Event → Shape} (h : ∀ i l, De Z J 1 fun e => s e i l) (h0 : ∀ i l, De Z J 2 (D 0 fun z => s z i l)) (h' : ∀ m i l : Fin 3, De Z J 2 (D m.succ fun z => s z i l)) : Fd Z J (Ps (k := k) s) :=
  ⟨by rw [(funext fun e => jt_s _ : jt (Ps (k := k) s) = _)]; exact ⟨.zero, .zero, h, fun _ => .zero, fun _ => .zero, fun R m _ _ => xzero R m, fun _ => .zero, fun _ => .zero, fun _ => .zero, h0, h', fun _ _ => .zero, fun R m _ _ => xzero R m⟩, .zero⟩
end LCC14
