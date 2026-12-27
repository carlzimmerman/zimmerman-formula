import LCC15_FamOf
import LCC15_Calc
import LCC15_Coer1
/-! Two motions in one state, at the times near it: names, and small families. Helpers in the namespace LCC15.DuoL. -/
open MeasureTheory Set Filter Topology
namespace LCC15
open LCC1 LCC2 LCC3 LCC13
/-- times of J near t -/
def nearJ (J : Set ℝ) (t : ℝ) : Filter J := comap Subtype.val (𝓝 t)
/-- the slices of one story at the times J -/
noncomputable def ofJ {k : ℕ} (w : Law) (J : Set ℝ) (S : Story k) : Fm J k := fam w (fun _ => S) Subtype.val
namespace DuoL
variable {ι α α' : Type*} {l : Filter ι} {A : ℝ}
/-- as small as one likes, alike at all places, far along l -/
def Sm (l : Filter ι) (f : ι → α → ℝ) : Prop := ∀ ε : ℝ, 0 < ε → ∀ᶠ i in l, ∀ x, |f i x| ≤ ε
lemma Sm.congr {f g : ι → α → ℝ} (h : Sm l f) (k : ∀ i x, f i x = g i x) : Sm l g := by rwa [show g = f from funext fun i => funext fun x => (k i x).symm]
lemma Sm.sub {f g : ι → α → ℝ} (h : Sm l f) (h' : Sm l g) : Sm l fun i x => f i x - g i x := fun ε hε => by
  filter_upwards [h (ε / 2) (half_pos hε), h' (ε / 2) (half_pos hε)] with i a b x
  exact (abs_sub _ _).trans (by linarith [a x, b x])
lemma Sm.num {z : ι → ℝ} (h : Tendsto z l (𝓝 0)) : Sm l fun i (_ : α) => z i := fun ε hε => by
  have t : Tendsto (fun i => |z i|) l (𝓝 0) := by simpa using h.abs
  exact (t.eventually (gt_mem_nhds hε)).mono fun i hi _ => hi.le
/-- one number per i, going to zero, that bounds it -/
lemma Sm.ex {f : ι → α → ℝ} (h : Sm l f) : ∃ o : ι → ℝ, (∀ i, 0 ≤ o i) ∧ Tendsto o l (𝓝 0) ∧ Od l o f := by
  let s : ι → Set ℝ := fun i => {ε | 0 ≤ ε ∧ ∀ x, |f i x| ≤ ε}
  have bb : ∀ i, BddBelow (s i) := fun i => ⟨0, fun x hx => hx.1⟩
  have o0 : ∀ i, 0 ≤ sInf (s i) := fun i => Real.sInf_nonneg fun x hx => hx.1
  refine ⟨fun i => sInf (s i), o0, ?_, 1, zero_le_one, ?_⟩
  · refine Metric.tendsto_nhds.2 fun ε hε => ?_
    filter_upwards [h (ε / 2) (half_pos hε)] with i hi
    rw [Real.dist_eq, sub_zero, abs_of_nonneg (o0 i)]
    have : sInf (s i) ≤ ε / 2 := csInf_le (bb i) ⟨(half_pos hε).le, hi⟩
    linarith
  · filter_upwards [h 1 one_pos] with i hi x
    rw [one_mul, abs_of_nonneg (o0 i)]
    exact le_csInf ⟨1, zero_le_one, hi⟩ fun ε hε => hε.2 x
/-- one such number for finitely many -/
lemma gather {n : ℕ} {f : Fin n → ι → α → ℝ} (h : ∀ j, Sm l (f j)) : ∃ o : ι → ℝ, (∀ i, 0 ≤ o i) ∧ Tendsto o l (𝓝 0) ∧ ∀ j, Od l o (f j) := by
  have : Sm l fun i (p : Fin n × α) => f p.1 i p.2 := fun ε hε => (eventually_all.2 fun j => h j ε hε).mono fun i hi p => hi p.1 p.2
  obtain ⟨o, o0, ol, a⟩ := this.ex
  exact ⟨o, o0, ol, fun j => a.at fun _ x => (j, x)⟩
lemma Od.sm {f : ι → α → ℝ} {o : ι → ℝ} (h : Od l o f) (ho : Tendsto o l (𝓝 0)) : Sm l f := fun ε hε => by
  obtain ⟨C, C0, h⟩ := h
  have t : Tendsto (fun i => C * |o i|) l (𝓝 0) := by simpa using (ho.abs).const_mul C
  filter_upwards [h, t.eventually (gt_mem_nhds hε)] with i a b x
  exact (a x).trans b.le
/-- what is near one function without jumps that goes round is bounded; above zero if that is -/
lemma bd_const (hA : 0 < A) {f : ℝ → ℝ} (c : Continuous f) (p : Function.Periodic f A) : Bd l fun _ : ι => f := by
  obtain ⟨m, m0, h⟩ := Coer.above hA c p; exact ⟨m, m0, .of_forall fun _ => h⟩
lemma lo_const (hA : 0 < A) {f : ℝ → ℝ} (c : Continuous f) (p : Function.Periodic f A) (h0 : ∀ x, 0 < f x) : Lo l fun _ : ι => f := by
  obtain ⟨m, m0, h⟩ := Coer.below hA c p h0; exact ⟨m, m0, .of_forall fun _ => h⟩

/-! ### the shape's form, moved a little -/
lemma formB (hA : 0 < A) {p q p0 q0 : ℝ → ℝ} (cp : Continuous p) (cq : Continuous q) (cp0 : Continuous p0) (cq0 : Continuous q0) {c0 : ℝ}
    (hp : ∀ x, |p x - p0 x| ≤ c0 / 8) (hq : ∀ x, |q x - q0 x| ≤ c0 / 2) {τ τ' : ℝ → ℝ} (T : Tst A τ τ')
    (h : c0 * Rd A (fun x => τ x ^ 2 + τ' x ^ 2) ≤ 4 * Rd A (fun x => p0 x * τ' x ^ 2) + Rd A fun x => q0 x * τ x ^ 2) :
    c0 / 2 * Rd A (fun x => τ x ^ 2 + τ' x ^ 2) ≤ 4 * Rd A (fun x => p x * τ' x ^ 2) + Rd A fun x => q x * τ x ^ 2 := by
  have c1 := T.cont; have c2 := T.c
  have k : Rd A (fun x => (4 * (p0 x * τ' x ^ 2) + q0 x * τ x ^ 2)) ≤ Rd A fun x => (4 * (p x * τ' x ^ 2) + q x * τ x ^ 2) + c0 / 2 * (τ x ^ 2 + τ' x ^ 2) :=
    Rd_mono hA.le (by fun_prop) (by fun_prop) fun x => by
      have a := (abs_le.1 (hp x)).1; have b := (abs_le.1 (hq x)).1
      nlinarith [mul_le_mul_of_nonneg_right a (sq_nonneg (τ' x)), mul_le_mul_of_nonneg_right b (sq_nonneg (τ x))]
  rw [Rd_add (by fun_prop) (by fun_prop), Rd_add (by fun_prop) (by fun_prop), Rd_add (by fun_prop) (by fun_prop), Rd_mul, Rd_mul, Rd_mul] at k
  linarith
end DuoL
end LCC15
