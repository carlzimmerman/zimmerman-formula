import LCC14_Reg
/-! The ripple's action at one event as a quadratic function of the fields and their slopes there. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace NNReal
namespace LCC14
open LCC1 LCC2 LCC3
open LCC9 (dir stiff door spread grad lap)
open LCC10 (Shape mix one)
set_option linter.unusedSectionVars false

section
variable {V : Type*} [AddCommGroup V] [Module ℝ V]
abbrev Lin (l : V → ℝ) : Prop := IsLinearMap ℝ l
namespace Lin
variable {l l' : V → ℝ}
lemma add (h : Lin l) (h' : Lin l') : Lin fun x => l x + l' x := ⟨fun x y => by rw [h.map_add, h'.map_add]; ring, fun c x => by rw [h.map_smul, h'.map_smul, smul_add]⟩
lemma sub (h : Lin l) (h' : Lin l') : Lin fun x => l x - l' x := ⟨fun x y => by rw [h.map_add, h'.map_add]; ring, fun c x => by rw [h.map_smul, h'.map_smul, smul_sub]⟩
lemma cmul (c : ℝ) (h : Lin l) : Lin fun x => c * l x := ⟨fun x y => by rw [h.map_add]; ring, fun r x => by rw [h.map_smul]; simp only [smul_eq_mul]; ring⟩
lemma mulc (c : ℝ) (h : Lin l) : Lin fun x => l x * c := ⟨fun x y => by rw [h.map_add]; ring, fun r x => by rw [h.map_smul]; simp only [smul_eq_mul]; ring⟩
lemma divc (c : ℝ) (h : Lin l) : Lin fun x => l x / c := by simp only [div_eq_mul_inv]; exact h.mulc _
lemma sum {ι : Type*} (s : Finset ι) {l : ι → V → ℝ} (h : ∀ i, Lin (l i)) : Lin fun x => ∑ i ∈ s, l i x :=
  ⟨fun x y => by rw [← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => (h i).map_add x y, fun r x => by rw [Finset.smul_sum]; exact Finset.sum_congr rfl fun i _ => (h i).map_smul r x⟩
end Lin
/-- a quadratic function -/
def Quad (q : V → ℝ) : Prop := ∃ B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ, (∀ x y, B x y = B y x) ∧ ∀ x, q x = B x x
/-- twice its two-sided form -/
def pol (q : V → ℝ) (x y : V) : ℝ := q (x + y) - q x - q y
namespace Quad
variable {q q' l l' : V → ℝ}
lemma mul (h : Lin l) (h' : Lin l') : Quad fun x => l x * l' x := by
  refine ⟨(1 / 2 : ℝ) • ((LinearMap.mul ℝ ℝ).compl₁₂ h.mk' h'.mk' + (LinearMap.mul ℝ ℝ).compl₁₂ h'.mk' h.mk'), fun x y => ?_, fun x => ?_⟩ <;> simp [LinearMap.compl₁₂_apply] <;> ring
lemma congr (h : Quad q) (e : ∀ x, q' x = q x) : Quad q' := by obtain rfl : q' = q := funext e; exact h
lemma add (h : Quad q) (h' : Quad q') : Quad fun x => q x + q' x := by
  obtain ⟨B, s, k⟩ := h; obtain ⟨B', s', k'⟩ := h'
  exact ⟨B + B', fun x y => by simp [s x y, s' x y], fun x => by simp [k, k']⟩
lemma cmul (c : ℝ) (h : Quad q) : Quad fun x => c * q x := by obtain ⟨B, s, k⟩ := h; exact ⟨c • B, fun x y => by simp [s x y], fun x => by simp [k]⟩
lemma sub (h : Quad q) (h' : Quad q') : Quad fun x => q x - q' x := (h.add (h'.cmul (-1))).congr fun x => by ring
lemma neg (h : Quad q) : Quad fun x => -q x := (h.cmul (-1)).congr fun x => by ring
lemma zero : Quad fun _ : V => 0 := ⟨0, by simp, by simp⟩
lemma sum {ι : Type*} (s : Finset ι) {q : ι → V → ℝ} (h : ∀ i, Quad (q i)) : Quad fun x => ∑ i ∈ s, q i x := by
  classical
  induction s using Finset.induction_on with
  | empty => simpa using zero (V := V)
  | insert i s hi ih => simp only [Finset.sum_insert hi]; exact (h i).add ih
lemma bi (h : Quad q) : ∃ B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ, (∀ x, q x = B x x) ∧ ∀ x y, pol q x y = 2 * B x y := by
  obtain ⟨B, s, k⟩ := h
  exact ⟨B, k, fun x y => by unfold pol; simp only [k, map_add, LinearMap.add_apply]; rw [s y x]; ring⟩
lemma at0 (h : Quad q) : q 0 = 0 := by obtain ⟨B, k, _⟩ := h.bi; simp [k]
lemma line (h : Quad q) (x y : V) (t : ℝ) : q (x + t • y) = q x + t * pol q x y + t ^ 2 * q y := by
  obtain ⟨B, s, k⟩ := h; unfold pol; simp only [k, map_add, LinearMap.add_apply, map_smul, LinearMap.smul_apply, smul_eq_mul]; rw [s y x]; ring
lemma pol_add (h : Quad q) (x y z : V) : pol q x (y + z) = pol q x y + pol q x z := by obtain ⟨B, _, k⟩ := h.bi; simp only [k, map_add]; ring
lemma pol_smul (h : Quad q) (x y : V) (t : ℝ) : pol q x (t • y) = t * pol q x y := by obtain ⟨B, _, k⟩ := h.bi; simp only [k, map_smul, smul_eq_mul]; ring
lemma pol_sum (h : Quad q) {ι : Type*} (s : Finset ι) (x : V) (y : ι → V) : pol q x (∑ i ∈ s, y i) = ∑ i ∈ s, pol q x (y i) := by obtain ⟨B, _, k⟩ := h.bi; simp only [k, map_sum, Finset.mul_sum]
lemma pol_zero (h : Quad q) (x : V) : pol q x 0 = 0 := by have := h.pol_smul x 0 0; simpa using this
lemma pol_self (h : Quad q) (x : V) : pol q x x = 2 * q x := by obtain ⟨B, k, k'⟩ := h.bi; rw [k', k]
lemma pol_smul' (h : Quad q) (x y : V) (t : ℝ) : pol q (t • x) y = t * pol q x y := by obtain ⟨B, _, k⟩ := h.bi; simp only [k, map_smul, LinearMap.smul_apply, smul_eq_mul]; ring
lemma smul (h : Quad q) (x : V) (t : ℝ) : q (t • x) = t ^ 2 * q x := by obtain ⟨B, k, _⟩ := h.bi; simp only [k, map_smul, LinearMap.smul_apply, smul_eq_mul]; ring
end Quad
lemma Quad.deriv {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V] [FiniteDimensional ℝ V] {q : V → ℝ} (h : Quad q) {j : ℝ → V} {j' : V} {t : ℝ} (hj : HasDerivAt j j' t) : HasDerivAt (fun t => q (j t)) (pol q (j t) j') t := by
  obtain ⟨B, s, k⟩ := h
  let L : V →L[ℝ] V →L[ℝ] ℝ := LinearMap.toContinuousLinearMap ((LinearMap.toContinuousLinearMap : (V →ₗ[ℝ] ℝ) ≃ₗ[ℝ] (V →L[ℝ] ℝ)).toLinearMap ∘ₗ B)
  have e : ∀ x y, L x y = B x y := fun x y => rfl
  have d := (L.hasFDerivAt.comp_hasDerivAt t hj).clm_apply hj
  have c : (fun t => q (j t)) = fun t => L (j t) (j t) := by funext t; rw [k, e]
  rw [c]; refine d.congr_deriv ?_
  unfold pol; simp only [k, map_add, LinearMap.add_apply]; simp only [Function.comp, e]; ring
end

/-! ### all that is read at one event -/
variable {k : ℕ}
abbrev Jt (k : ℕ) := (ℝ × ℝ × Shape × Space × Space × (Fin k → Space)) × ((Fin 3 → ℝ) × (Fin 3 → ℝ) × (Fin 3 → ℝ)) × (Shape × (Fin 3 → Shape) × (Fin 3 → Fin 3 → ℝ)) × (Fin k → Space)
/-- a, d, s, b, p, x; slopes of a, d, u; s in time, s in space, b in space; x in time -/
noncomputable def jt (G : Rip k) (e : Event) : Jt k :=
  ((G.a e, G.d e, G.s e, G.b e, G.p e, fun j => G.x j e), (fun i => D i.succ G.a e, fun i => D i.succ G.d e, fun i => D i.succ G.u e),
    (fun i j => D 0 (fun z => G.s z i j) e, fun m i j => D (Fin.succ m) (fun z => G.s z i j) e, fun i j => D (Fin.succ i) (fun z => G.b z j) e), fun j => WithLp.toLp 2 fun i => D 0 (fun z => G.x j z i) e)
section
variable (j : Jt k)
def Ja : ℝ := j.1.1
def Jd : ℝ := j.1.2.1
def Js : Shape := j.1.2.2.1
def Jb : Space := j.1.2.2.2.1
def Jp : Space := j.1.2.2.2.2.1
def Jx : Fin k → Space := j.1.2.2.2.2.2
def Jda : Fin 3 → ℝ := j.2.1.1
def Jdd : Fin 3 → ℝ := j.2.1.2.1
def Jdu : Fin 3 → ℝ := j.2.1.2.2
def Jst : Shape := j.2.2.1.1
def Jds : Fin 3 → Shape := j.2.2.1.2.1
def Jdb : Fin 3 → Fin 3 → ℝ := j.2.2.1.2.2
def Jv : Fin k → Space := j.2.2.2
end
lemma la : Lin (Ja (k := k)) := ⟨fun _ _ => rfl, fun _ _ => rfl⟩
lemma ld : Lin (Jd (k := k)) := ⟨fun _ _ => rfl, fun _ _ => rfl⟩
lemma ls (i l) : Lin fun j : Jt k => Js j i l := ⟨fun _ _ => rfl, fun _ _ => rfl⟩
lemma lb (i) : Lin fun j : Jt k => Jb j i := ⟨fun _ _ => rfl, fun _ _ => rfl⟩
lemma lp (i) : Lin fun j : Jt k => Jp j i := ⟨fun _ _ => rfl, fun _ _ => rfl⟩
lemma lx (h i) : Lin fun j : Jt k => Jx j h i := ⟨fun _ _ => rfl, fun _ _ => rfl⟩
lemma lda (i) : Lin fun j : Jt k => Jda j i := ⟨fun _ _ => rfl, fun _ _ => rfl⟩
lemma ldd (i) : Lin fun j : Jt k => Jdd j i := ⟨fun _ _ => rfl, fun _ _ => rfl⟩
lemma ldu (i) : Lin fun j : Jt k => Jdu j i := ⟨fun _ _ => rfl, fun _ _ => rfl⟩
lemma lst (i l) : Lin fun j : Jt k => Jst j i l := ⟨fun _ _ => rfl, fun _ _ => rfl⟩
lemma lds (m i l) : Lin fun j : Jt k => Jds j m i l := ⟨fun _ _ => rfl, fun _ _ => rfl⟩
lemma ldb (i l) : Lin fun j : Jt k => Jdb j i l := ⟨fun _ _ => rfl, fun _ _ => rfl⟩
lemma lv (h i) : Lin fun j : Jt k => Jv j h i := ⟨fun _ _ => rfl, fun _ _ => rfl⟩

/-! ### the parts -/
variable (c : Par) (K : Fin k → Kind) (S : Rest) (x : Space) (j : Jt k)
noncomputable def kpi (c : Par) : ℝ := 16 * Real.pi * c.G
/-- slopes in space of a function of place -/
noncomputable def sl (F : Space → ℝ) (x : Space) (i : Fin 3) : ℝ := fderiv ℝ F x (EuclideanSpace.single i 1)
noncomputable def jtw (i l : Fin 3) : ℝ := Jst j i l - Jdb j i l - Jdb j l i + 2 / 3 * one i l (∑ m, Jdb j m m)
noncomputable def jga (h : Fin k) (i : Fin 3) : ℝ := Jv j h i + Jb j i
noncomputable def dv (m : Fin 3) : ℝ := ∑ i, Jds j i i m
noncomputable def sa : ℝ := ∑ i, ∑ l, Js j i l * (dir (S.P x) i * dir (S.P x) l)
/-- the ripple of the flux's size, and across -/
noncomputable def pz : ℝ := (S.f x ^ 4)⁻¹ * (∑ i, dir (S.P x) i * Jp j i) + load S x / 2 * sa S x j - 4 * load S x / S.f x * Jd j
noncomputable def py (i : Fin 3) : ℝ := (S.f x ^ 4)⁻¹ * (Jp j i - dir (S.P x) i * ∑ l, dir (S.P x) l * Jp j l)
/-- the slope of the clock's ripple -/
noncomputable def bt : ℝ := (S.f x)⁻¹ * Ja j - S.n x / S.f x ^ 2 * Jd j
noncomputable def dbt (i : Fin 3) : ℝ := (S.f x)⁻¹ * Jda j i - sl S.f x i / S.f x ^ 2 * Ja j - S.n x / S.f x ^ 2 * Jdd j i - (sl S.n x i / S.f x ^ 2 - 2 * S.n x * sl S.f x i / S.f x ^ 3) * Jd j

noncomputable def q1 : ℝ := S.f x ^ 7 / (4 * S.n x) / kpi c * ∑ i, ∑ l, jtw j i l * jtw j i l
noncomputable def q2 : ℝ := ∑ h, (K h).M x * (S.f x ^ 5 / (2 * S.n x)) * ∑ i, jga j h i * jga j h i
noncomputable def q3 : ℝ := 8 / kpi c * ∑ i, Jdd j i * Jda j i
noncomputable def q4 : ℝ := ∑ i, ∑ l, (8 / kpi c * sl S.n x i * (Js j i l * Jdd j l) + 8 / kpi c * sl S.f x l * (Js j i l * Jda j i))
noncomputable def q5 : ℝ := ∑ i, ∑ l, 8 / kpi c * (sl S.n x i * sl S.f x l) * ∑ m, Js j i m * Js j m l - 2 / kpi c * (∑ i, sl S.n x i * sl S.f x i) * ∑ m, ∑ q, Js j m q * Js j m q
noncomputable def q6 : ℝ := S.n x * S.f x / kpi c * ∑ m, ∑ i, ∑ l, ((-(1 / 4)) * (Jds j m i l * Jds j m i l) + 1 / 2 * (Jds j m i l * Jds j i m l))
noncomputable def q7 : ℝ := (kpi c)⁻¹ * ∑ m, (sl S.n x m * (Jd j * dv j m) + S.n x * (Jdd j m * dv j m) + sl S.f x m * (Ja j * dv j m) + S.f x * (Jda j m * dv j m))
noncomputable def q8 : ℝ := (kpi c)⁻¹ * ∑ m, (sl S.n x m * S.f x + S.n x * sl S.f x m) * ∑ i, ∑ l, (Js j i l * Jds j i m l - Js j i l * Jds j m i l + Js j m i * Jds j l l i)
noncomputable def q9 : ℝ := ∑ i, Jp j i * Jdu j i
/-- the push's energy -/
noncomputable def q10 : ℝ := S.f x ^ 5 * (5 * c.W (load S x) / S.f x * (Ja j * Jd j) + c.slope (load S x) * (Ja j * pz S x j))
  + S.f x ^ 5 * S.n x * (10 * c.W (load S x) / S.f x ^ 2 * (Jd j * Jd j) - c.W (load S x) / 4 * (∑ i, ∑ l, Js j i l * Js j i l) + rise c S x / 2 * (pz S x j * pz S x j)
    + c.slope (load S x) / (2 * load S x) * (∑ i, py S x j i * py S x j i) + c.slope (load S x) * (∑ i, ∑ l, dir (S.P x) i * (Js j i l * py S x j l)) + c.slope (load S x) / 2 * (sa S x j * pz S x j) + c.slope (load S x) / S.f x * (Jd j * pz S x j)
    + c.slope (load S x) * load S x * (2 / S.f x * (Jd j * sa S x j) - 3 / 8 * (sa S x j * sa S x j) + 1 / 4 * (∑ i, ∑ l, Js j i l * Js j i l) - 6 / S.f x ^ 2 * (Jd j * Jd j)))
noncomputable def q11 : ℝ := ∑ h, ((K h).M x * (twice (fun x => S.n x / S.f x) x (Jx j h) / 2 + (∑ i, Jx j h i * dbt S x j i) - (S.f x)⁻¹ * (Jd j * bt S x j)) + (K h).m x * (K h).f * (twice S.Y x (Jx j h) / 2 + ∑ i, Jx j h i * Jdu j i))
/-- moving - holding, less the square of the growth -/
noncomputable def QQ : ℝ := q1 c S x j + q2 K S x j + (q3 c j - q4 c S x j + q5 c S x j + q6 c S x j - q7 c S x j + q8 c S x j) + q9 j - q10 c S x j - q11 K S x j

lemma lone {V : Type*} [AddCommGroup V] [Module ℝ V] (i l : Fin 3) {f : V → ℝ} (h : Lin f) : Lin fun x => one i l (f x) := by
  unfold LCC10.one; split
  · exact h
  · exact ⟨by simp, by simp⟩
lemma ltw (i l) : Lin fun j : Jt k => jtw j i l := (((lst i l).sub (ldb i l)).sub (ldb l i)).add ((lone i l (Lin.sum _ fun m => ldb m m)).cmul _)
lemma lga (h i) : Lin fun j : Jt k => jga j h i := (lv h i).add (lb i)
lemma ldv (m) : Lin fun j : Jt k => dv j m := Lin.sum _ fun i => lds i i m
lemma ls1 : Lin fun j : Jt k => sa S x j := Lin.sum _ fun i => Lin.sum _ fun l => (ls i l).mulc _
lemma lpz : Lin fun j : Jt k => pz S x j := (((Lin.sum _ fun i => (lp i).cmul _).cmul _).add ((ls1 S x).cmul _)).sub (ld.cmul _)
lemma lpy (i) : Lin fun j : Jt k => py S x j i := ((lp i).sub ((Lin.sum _ fun l => (lp l).cmul _).cmul _)).cmul _
lemma lbt : Lin fun j : Jt k => bt S x j := (la.cmul _).sub (ld.cmul _)
lemma ldbt (i) : Lin fun j : Jt k => dbt S x j i := ((((lda i).cmul _).sub (la.cmul _)).sub ((ldd i).cmul _)).sub (ld.cmul _)

lemma twice_sum {F : Space → ℝ} {x : Space} (h : DifferentiableAt ℝ (fderiv ℝ F) x) (v : Space) : twice F x v = ∑ i, ∑ l, fderiv ℝ (fderiv ℝ F) x (EuclideanSpace.single i 1) (EuclideanSpace.single l 1) * (v i * v l) := by
  have a : twice F x v = fderiv ℝ (fderiv ℝ F) x v v := by unfold twice; rw [(h.hasFDerivAt.clm_apply (hasFDerivAt_const v x)).fderiv]; simp
  have w : ∀ L : Space →L[ℝ] ℝ, L v = ∑ l, v l * L (EuclideanSpace.single l 1) := fun L => by
    conv_lhs => rw [show v = ∑ i, v i • EuclideanSpace.single i (1 : ℝ) by ext j; simp [Finset.sum_apply, Pi.single_apply]]
    rw [map_sum]; exact Finset.sum_congr rfl fun i _ => by rw [map_smul, smul_eq_mul]
  have w' : ∀ l, fderiv ℝ (fderiv ℝ F) x v (EuclideanSpace.single l 1) = ∑ i, v i * fderiv ℝ (fderiv ℝ F) x (EuclideanSpace.single i 1) (EuclideanSpace.single l 1) := fun l => w ((fderiv ℝ (fderiv ℝ F) x).flip (EuclideanSpace.single l 1))
  rw [a, w]; simp only [w', Finset.mul_sum]; rw [Finset.sum_comm]
  exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun l _ => by ring
/-- the second slope is quadratic where the first has a slope -/
lemma twice_quad {F : Space → ℝ} {x : Space} (h : DifferentiableAt ℝ (fderiv ℝ F) x) (g : Fin k) : Quad fun j : Jt k => twice F x (Jx j g) :=
  (Quad.sum _ fun i => Quad.sum _ fun l => (Quad.mul (lx g i) (lx g l)).cmul _).congr fun j => twice_sum h _

theorem QQ_quad {x : Space} (h : DifferentiableAt ℝ (fderiv ℝ fun x => S.n x / S.f x) x) (h' : DifferentiableAt ℝ (fderiv ℝ S.Y) x) : Quad fun j : Jt k => QQ c K S x j := by
  have a1 : Quad fun j : Jt k => q1 c S x j := (Quad.sum _ fun i => Quad.sum _ fun l => Quad.mul (ltw i l) (ltw i l)).cmul _
  have a2 : Quad fun j : Jt k => q2 K S x j := Quad.sum _ fun h => (Quad.sum _ fun i => Quad.mul (lga h i) (lga h i)).cmul _
  have a3 : Quad fun j : Jt k => q3 c j := (Quad.sum _ fun i => Quad.mul (ldd i) (lda i)).cmul _
  have a4 : Quad fun j : Jt k => q4 c S x j := Quad.sum _ fun i => Quad.sum _ fun l => ((Quad.mul (ls i l) (ldd l)).cmul _).add ((Quad.mul (ls i l) (lda i)).cmul _)
  have ss : Quad fun j : Jt k => ∑ m, ∑ q, Js j m q * Js j m q := Quad.sum _ fun i => Quad.sum _ fun l => Quad.mul (ls i l) (ls i l)
  have a5 : Quad fun j : Jt k => q5 c S x j := (Quad.sum _ fun i => Quad.sum _ fun l => (Quad.sum _ fun m => Quad.mul (ls i m) (ls m l)).cmul _).sub (ss.cmul _)
  have a6 : Quad fun j : Jt k => q6 c S x j := (Quad.sum _ fun m => Quad.sum _ fun i => Quad.sum _ fun l => ((Quad.mul (lds m i l) (lds m i l)).cmul _).add ((Quad.mul (lds m i l) (lds i m l)).cmul _)).cmul _
  have a7 : Quad fun j : Jt k => q7 c S x j := (Quad.sum _ fun m => ((((Quad.mul ld (ldv m)).cmul _).add ((Quad.mul (ldd m) (ldv m)).cmul _)).add ((Quad.mul la (ldv m)).cmul _)).add ((Quad.mul (lda m) (ldv m)).cmul _)).cmul _
  have a8 : Quad fun j : Jt k => q8 c S x j := (Quad.sum _ fun m => (Quad.sum _ fun i => Quad.sum _ fun l => ((Quad.mul (ls i l) (lds i m l)).sub (Quad.mul (ls i l) (lds m i l))).add (Quad.mul (ls m i) (lds l l i))).cmul _).cmul _
  have a9 : Quad fun j : Jt k => q9 j := Quad.sum _ fun i => Quad.mul (lp i) (ldu i)
  have z := lpz (k := k) S x; have o := ls1 (k := k) S x
  have b1 : Quad fun j : Jt k => S.f x ^ 5 * (5 * c.W (load S x) / S.f x * (Ja j * Jd j) + c.slope (load S x) * (Ja j * pz S x j)) := (((Quad.mul la ld).cmul _).add ((Quad.mul la z).cmul _)).cmul _
  have b2 := (((((((Quad.mul (ld (k := k)) ld).cmul (10 * c.W (load S x) / S.f x ^ 2)).sub (ss.cmul (c.W (load S x) / 4))).add ((Quad.mul z z).cmul (rise c S x / 2))).add ((Quad.sum Finset.univ fun i => Quad.mul (lpy S x i) (lpy S x i)).cmul (c.slope (load S x) / (2 * load S x)))).add
    ((Quad.sum Finset.univ fun i => Quad.sum Finset.univ fun l => (Quad.mul (ls i l) (lpy S x l)).cmul (dir (S.P x) i)).cmul (c.slope (load S x)))).add ((Quad.mul o z).cmul (c.slope (load S x) / 2))).add ((Quad.mul ld z).cmul (c.slope (load S x) / S.f x))
  have b3 := (((((Quad.mul ld o).cmul (2 / S.f x)).sub ((Quad.mul o o).cmul (3 / 8))).add (ss.cmul (1 / 4))).sub ((Quad.mul ld ld).cmul (6 / S.f x ^ 2))).cmul (c.slope (load S x) * load S x)
  have a10 : Quad fun j : Jt k => q10 c S x j := b1.add ((b2.add b3).cmul (S.f x ^ 5 * S.n x))
  have tq : ∀ {F : Space → ℝ}, DifferentiableAt ℝ (fderiv ℝ F) x → ∀ g : Fin k, Quad fun j : Jt k => twice F x (Jx j g) / 2 := fun h g => ((twice_quad h g).cmul (1 / 2)).congr fun j => by ring
  have a11 : Quad fun j : Jt k => q11 K S x j := Quad.sum _ fun g => ((((tq h g).add (Quad.sum _ fun i => Quad.mul (lx g i) (ldbt S x i))).sub ((Quad.mul ld (lbt S x)).cmul _)).cmul _).add (((tq h' g).add (Quad.sum _ fun i => Quad.mul (lx g i) (ldu i))).cmul _)
  exact ((((a1.add a2).add ((((((a3.sub a4).add a5).add a6).sub a7).add a8))).add a9).sub a10).sub a11
end LCC14
