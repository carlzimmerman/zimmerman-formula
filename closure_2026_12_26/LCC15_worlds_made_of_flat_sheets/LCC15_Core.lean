import LCC15_Exact
import LCC15_Clock
/-! THE CORE: shapes and pulls of two families are no further apart than their moving data. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
section general
variable {ι : Type*} {l : Filter ι} {e e' z o : ι → ℝ} {A : ℝ} {f g R q : ι → ℝ → ℝ}
lemma Dq.trans' (h : Dq l e q R) (k : On l e' e) (q0 : ∀ i x, 0 ≤ q i x) : Dq l e' q R := by
  obtain ⟨C, C0, h⟩ := h; obtain ⟨C', C0', k⟩ := k
  refine ⟨C * C', by positivity, ?_⟩
  filter_upwards [h, k] with i a b x
  refine (a x).trans (mul_le_mul_of_nonneg_right ?_ (q0 i x))
  rw [mul_assoc]; exact mul_le_mul_of_nonneg_left b C0
/-- a power of the ratio less its first terms -/
lemma pow_ex (β : ℝ) (n : ℕ) : Real.exp β ^ n = Real.exp (n * β) ∧ 1 / Real.exp β ^ n = Real.exp (-n * β) := by
  constructor
  · rw [Real.exp_nat_mul]
  · rw [one_div, ← Real.exp_nat_mul, ← Real.exp_neg]; congr 1; ring
end general
namespace Fm
variable {ι : Type*} {k : ℕ}
/-- the squares -/
noncomputable def qq (F1 F2 : Fm ι k) (i : ι) (x : ℝ) : ℝ := be F1 F2 i x ^ 2 + be' F1 F2 i x ^ 2
lemma qq0 (F1 F2 : Fm ι k) (i : ι) (x : ℝ) : 0 ≤ qq F1 F2 i x := by unfold qq; positivity
lemma bq (F1 F2 : Fm ι k) (i : ι) (x : ℝ) : be F1 F2 i x ^ 2 ≤ qq F1 F2 i x := by unfold qq; have := sq_nonneg (be' F1 F2 i x); linarith
lemma bq' (F1 F2 : Fm ι k) (i : ι) (x : ℝ) : be' F1 F2 i x ^ 2 ≤ qq F1 F2 i x := by unfold qq; have := sq_nonneg (be F1 F2 i x); linarith
namespace Duo
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {l : Filter ι} {e o : ι → ℝ} {F1 F2 : Fm ι k} (D : Duo A c m h l e o F1 F2)
include D
lemma cqq (i : ι) : Continuous (qq F1 F2 i) := ((D.tbe i).cont.pow 2).add ((D.tbe i).c.pow 2)
lemma zq : On l (fun i => z A F1 F2 i * z A F1 F2 i) fun i => Rd A (qq F1 F2 i) := .le fun i => by
  have : z A F1 F2 i ^ 2 = Rd A (qq F1 F2 i) := hn_sq D.hA.le
  rw [← this, pow_two]
/-- the ratio of the shapes, near one -/
lemma twL (n : ℕ) : Tw l o (fun i x => L F1 F2 i x ^ n) fun _ _ => 1 := by
  have a : Tw l o (be F1 F2) fun _ _ => 0 := ⟨D.nB.bd (.one D.ol (.self o)), .const 0, D.nB.congr fun i x => (sub_zero _).symm⟩
  have b := a.exp.pow n
  simp only [Real.exp_zero, one_pow] at b; exact b
lemma twNo : Tw l o F2.N F1.N := D.twN.trans D.yo
lemma twHo : Tw l o ((mid c F1 F2).H c) ((low c F1 F2).H c) := ⟨D.bHm, D.bHl, (D.mlH.od D.mlg.d).trans (D.so.add D.yo)⟩
/-- the remainder is small beside the squares -/
theorem small_R : Dq l o (qq F1 F2) fun i x => pR c.G (F1.r i x) (F1.b i x) (L F1 F2 i x) (F1.N i x) (F2.N i x) (be F1 F2 i x) (be' F1 F2 i x) (F1.ka i) (F1.c1 i) (F1.nu i) (F1.Y i x) (F2.Y i x) ((low c F1 F2).H c i x) ((mid c F1 F2).H c i x) := by
  have q0 := qq0 F1 F2
  have hb := D.nB; have ho := D.ol
  have b2 : Dq l (fun _ => 1) (qq F1 F2) fun i x => be F1 F2 i x * be F1 F2 i x := .two (bq F1 F2) (bq F1 F2)
  have b2' : Dq l (fun _ => 1) (qq F1 F2) fun i x => be' F1 F2 i x * be' F1 F2 i x := .two (bq' F1 F2) (bq' F1 F2)
  -- the powers
  have p1 : Dq l o (qq F1 F2) fun i x => 1 / L F1 F2 i x ^ 2 - 1 + 2 * be F1 F2 i x - 2 * be F1 F2 i x ^ 2 := (ex3 hb ho (bq F1 F2) (-(2 : ℕ))).congr fun i x => by
    unfold L; rw [(pow_ex _ 2).2]; push_cast; ring
  have p2 : Dq l o (qq F1 F2) fun i x => L F1 F2 i x ^ 2 - 1 - 2 * be F1 F2 i x - 2 * be F1 F2 i x ^ 2 := (ex3 hb ho (bq F1 F2) (2 : ℕ)).congr fun i x => by
    unfold L; rw [(pow_ex _ 2).1]; push_cast; ring
  have p3 : Dq l o (qq F1 F2) fun i x => 1 / L F1 F2 i x ^ 3 - 1 + 3 * be F1 F2 i x - 9 / 2 * be F1 F2 i x ^ 2 := (ex3 hb ho (bq F1 F2) (-(3 : ℕ))).congr fun i x => by
    unfold L; rw [(pow_ex _ 3).2]; push_cast; ring
  have p4 : Dq l o (qq F1 F2) fun i x => L F1 F2 i x ^ 3 - 1 - 3 * be F1 F2 i x - 9 / 2 * be F1 F2 i x ^ 2 := (ex3 hb ho (bq F1 F2) (3 : ℕ)).congr fun i x => by
    unfold L; rw [(pow_ex _ 3).1]; push_cast; ring
  have p5 : Dq l (fun _ => 1) (qq F1 F2) fun i x => L F1 F2 i x ^ 3 - 1 - 3 * be F1 F2 i x := (ex2 hb ho (bq F1 F2) (3 : ℕ)).congr fun i x => by
    unfold L; rw [(pow_ex _ 3).1]; push_cast; ring
  have L3 := D.twL 3
  have N := D.twNo; have H := D.twHo; have Y := D.twY
  have bv := D.twv.br
  have bv' : Bd l fun i x => F1.r i x * F1.b i x ^ 3 := bv
  have t1 : Tw l o (fun i x => L F1 F2 i x ^ 3 * F2.N i x) fun i x => 1 * F1.N i x := L3.mul N
  have t2 : Tw l o (fun i x => L F1 F2 i x ^ 3 * F2.N i x * (mid c F1 F2).H c i x) fun i x => 1 * F1.N i x * (low c F1 F2).H c i x := t1.mul H
  have t3 : Tw l o (fun i x => L F1 F2 i x ^ 3 * F2.Y i x) fun i x => 1 * F1.Y i x := L3.mul Y
  have t4 : Tw l o (fun i x => F1.b i x * L F1 F2 i x ^ 1 * F2.N i x) fun i x => F1.b i x * 1 * F1.N i x := ((Tw.self D.bb).mul (D.twL 1)).mul N
  have a1 : Dq l o (qq F1 F2) fun i x => 2 * (((F1.b i x * L F1 F2 i x ^ 1 * F2.N i x - F1.b i x * 1 * F1.N i x) * (F1.r i x)⁻¹) * (be' F1 F2 i x * be' F1 F2 i x)) := .bd_mul (.const 2) (.sm_mul (t4.d.mul_bd D.lr.inv) b2')
  have a2 : Dq l o (qq F1 F2) fun i x => (2 * F1.ka i * (F1.r i x * F1.b i x ^ 3)) * ((L F1 F2 i x ^ 3 * F2.N i x * (1 / L F1 F2 i x ^ 2 - 1 + 2 * be F1 F2 i x - 2 * be F1 F2 i x ^ 2) + (2 * (L F1 F2 i x ^ 3 * F2.N i x - 1 * F1.N i x)) * (be F1 F2 i x * be F1 F2 i x)) + F1.N i x * (L F1 F2 i x ^ 2 - 1 - 2 * be F1 F2 i x - 2 * be F1 F2 i x ^ 2)) :=
    .bd_mul (((Bd.const 2).mul D.bka).mul bv') (((Dq.bd_mul t1.bl p1).add (.sm_mul (Od.bd_mul (.const 2) t1.d) b2)).add (.bd_mul D.bN p2))
  have a3 : Dq l o (qq F1 F2) fun i x => (16 * Real.pi * c.G * (F1.r i x * F1.b i x ^ 3)) * ((L F1 F2 i x ^ 3 * F2.N i x * (mid c F1 F2).H c i x * (1 / L F1 F2 i x ^ 2 - 1 + 2 * be F1 F2 i x - 2 * be F1 F2 i x ^ 2) + (2 * (L F1 F2 i x ^ 3 * F2.N i x * (mid c F1 F2).H c i x - 1 * F1.N i x * (low c F1 F2).H c i x)) * (be F1 F2 i x * be F1 F2 i x)) + F1.N i x * (low c F1 F2).H c i x * (L F1 F2 i x ^ 2 - 1 - 2 * be F1 F2 i x - 2 * be F1 F2 i x ^ 2)) :=
    .bd_mul ((Bd.const (16 * Real.pi * c.G)).mul bv') (((Dq.bd_mul t2.bl p1).add (.sm_mul (Od.bd_mul (.const 2) t2.d) b2)).add (.bd_mul (D.bN.mul D.bHl) p2))
  have a4 : Dq l o (qq F1 F2) fun i x => (2 * F1.c1 i * (F1.r i x * F1.b i x ^ 3)) * (be F1 F2 i x * (L F1 F2 i x ^ 3 - 1 - 3 * be F1 F2 i x)) := .bd_mul (((Bd.const 2).mul D.bc).mul bv') (.sm_mul hb p5)
  have a5 : Dq l o (qq F1 F2) fun i x => (16 * Real.pi * c.G * F1.nu i * (F1.r i x * F1.b i x ^ 3)) * ((L F1 F2 i x ^ 3 * F2.Y i x * (1 / L F1 F2 i x ^ 3 - 1 + 3 * be F1 F2 i x - 9 / 2 * be F1 F2 i x ^ 2) + (9 / 2 * (L F1 F2 i x ^ 3 * F2.Y i x - 1 * F1.Y i x)) * (be F1 F2 i x * be F1 F2 i x)) + F1.Y i x * (L F1 F2 i x ^ 3 - 1 - 3 * be F1 F2 i x - 9 / 2 * be F1 F2 i x ^ 2)) :=
    .bd_mul (((Bd.const (16 * Real.pi * c.G)).mul D.bnu).mul bv') (((Dq.bd_mul t3.bl p3).add (.sm_mul (Od.bd_mul (.const (9 / 2)) t3.d) b2)).add (.bd_mul D.bY p4))
  exact ((((a1.sub a2).sub a3).add a4).sub a5).congr fun i x => by unfold pR; rw [div_eq_mul_inv (F1.b i x * L F1 F2 i x * F2.N i x - F1.b i x * F1.N i x)]; ring
/-- EQUAL VOLUMES: the mean of the shapes' difference is of second order -/
lemma even_vol : On l (fun i => e i + z A F1 F2 i * z A F1 F2 i) fun i => Rd A fun x => be F1 F2 i x * (mid c F1 F2).v i x := by
  have hA := D.hA.le
  have e0 : ∀ i, 0 ≤ e i := D.e0
  have zz : ∀ i, 0 ≤ z A F1 F2 i * z A F1 F2 i := fun i => mul_self_nonneg _
  have p5 : Dq l (fun _ => 1) (qq F1 F2) fun i x => L F1 F2 i x ^ 3 - 1 - 3 * be F1 F2 i x := (ex2 D.nB D.ol (bq F1 F2) (3 : ℕ)).congr fun i x => by
    unfold L; rw [(pow_ex _ 3).1]; push_cast; ring
  have b2 : Dq l (fun _ => 1) (qq F1 F2) fun i x => be F1 F2 i x * be F1 F2 i x := .two (bq F1 F2) (bq F1 F2)
  have cL : ∀ i, Continuous (L F1 F2 i) := fun i => (D.tbe i).cont.rexp
  have v1 := D.E1.cv; have cb := fun i => (D.tbe i).cont
  have m1 := D.cmid.v
  -- volumes
  have a : On l e fun i => Rd A fun x => F2.v i x - (mid c F1 F2).v i x := by
    have h : Tw l e F2.v (mid c F1 F2).v := D.twr.mul ((Tw.self D.twb.bl).pow 3)
    exact (h.d.o1 hA).on hA
  have b : On l e fun i => Rd A fun x => (mid c F1 F2).v i x - F1.v i x := (D.V.sub a).congr fun i => by
    have := D.E2.cv i; have := v1 i; have := m1 i
    rw [Rd_sub (by fun_prop) (by fun_prop), Rd_sub (by fun_prop) (by fun_prop)]; ring
  -- the second order
  have c1 := Dq.on (R := fun i x => F1.v i x * (L F1 F2 i x ^ 3 - 1 - 3 * be F1 F2 i x)) hA (fun i => (v1 i).mul ((((cL i).pow 3).sub continuous_const).sub (continuous_const.mul (cb i)))) D.cqq (.bd_mul D.twv.br p5) D.zq
  have c2 := Dq.on (R := fun i x => F1.v i x * be F1 F2 i x ^ 2) hA (fun i => (v1 i).mul ((cb i).pow 2)) D.cqq (.bd_mul D.twv.br (b2.congr fun i x => by ring)) D.zq
  have c3 := Dq.on (R := fun i x => F1.v i x * (be F1 F2 i x * (L F1 F2 i x ^ 3 - 1 - 3 * be F1 F2 i x))) hA (fun i => (v1 i).mul ((cb i).mul ((((cL i).pow 3).sub continuous_const).sub (continuous_const.mul (cb i))))) D.cqq (.bd_mul D.twv.br ((Dq.sm_mul D.nB p5).trans' (.one D.ol (.self o)) (qq0 F1 F2))) D.zq
  have t1 : On l (fun i => e i + z A F1 F2 i * z A F1 F2 i) fun i => 1 * (z A F1 F2 i * z A F1 F2 i) := (On.right e0 zz).congr fun i => (one_mul _).symm
  refine ((((b.trans (.left e0 zz)).sub (c1.trans t1)).cmul (1 / 3)).add (((c2.trans t1).cmul 3).add (c3.trans t1))).congr fun i => ?_
  have := cL i; have := v1 i; have := cb i; have := m1 i
  rw [← Rd_sub (by fun_prop) (by fun_prop), ← Rd_mul, ← Rd_mul, ← Rd_add (by fun_prop) (by fun_prop), ← Rd_add (by fun_prop) (by fun_prop)]
  refine Rd_congr fun x => ?_
  have e1 : (mid c F1 F2).v i x = F1.v i x * L F1 F2 i x ^ 3 := by
    show F1.r i x * F2.b i x ^ 3 = F1.r i x * F1.b i x ^ 3 * L F1 F2 i x ^ 3
    rw [bL F1 F2 i x]; ring
  rw [e1]; ring
end Duo
end Fm
end LCC15
