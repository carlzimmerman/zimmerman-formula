import LCC21_Null
import LCC21_Mat
/-! IF THE EQUATIONS HOLD AT EVERY HEIGHT, THE ACTION ALLOWS IT: a resting world of flat sheets, all fields but the places of matter changed, all ten parts of the metric free. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff
namespace LCC21
open LCC1 LCC2 LCC3 LCC13
open LCC4 (emb spot_emb)
open LCC9 (Glued)
open LCC10 (Shape Real3 mix)
open LCC19.Whole (Big TT Chg Den Mat big there Runs slo see see_eq see1 Ia chF chL)

variable {s : Sheet} {r A : ℝ} {w : Law} {M0 m0 Ms ms : ℝ → ℝ} {tau : ℝ}

/-! ### what stands at each height -/
noncomputable def Sheet.V (s : Sheet) (x : ℝ) : ℝ := s.n x * √(s.X x) * s.Z x
noncomputable def Sheet.a (s : Sheet) (x : ℝ) : ℝ := deriv s.n x / s.n x
noncomputable def Sheet.p (s : Sheet) (x : ℝ) : ℝ := deriv s.X x / (2 * s.X x)
noncomputable def Sheet.q (s : Sheet) (x : ℝ) : ℝ := deriv s.Z x / (2 * s.Z x)
/-- the size of the flux; the push it makes; what the fields other than gravity add to the action -/
noncomputable def Sheet.pp (s : Sheet) (x : ℝ) : ℝ := √(s.X x) * |s.P x|
noncomputable def Sheet.u (s : Sheet) (w : Law) (x : ℝ) : ℝ := pul w.c (w.thr s.μ) (s.X x) (s.P x)
noncomputable def Sheet.L0 (s : Sheet) (w : Law) (x : ℝ) : ℝ := s.P x * deriv s.y x - Wr w.c (w.thr s.μ) (s.pp x) + s.y x * s.ν + s.κ x * s.μ + s.Q x * deriv s.κ x + (s.y x * s.P x + s.κ x * s.Q x) * s.a x
/-- the streams' root -/
noncomputable def Sheet.sq (s : Sheet) (r x : ℝ) : ℝ := √(s.n x ^ 2 - s.Z x * r ^ 2)

/-- THE EQUATIONS at every height: clock's rate; length along the height; lengths along the sheets; y; kap; nu; mu; P; Q. tau: how steeply the threshold rises with the mean charge -/
structure Eqs (w : Law) (s : Sheet) (r tau : ℝ) (M0 m0 Ms ms : ℝ → ℝ) : Prop where
  e00 : ∀ x, HasDerivAt (fun x => s.V x * (-(2 * s.q x / (s.n x ^ 2 * s.X x)) / (16 * Real.pi * w.c.G) - (s.y x * s.P x + s.κ x * s.Q x) / (2 * s.n x ^ 2)))
    (s.V x * ((-(s.q x * (s.q x - 2 * s.a x)) / (s.n x ^ 2 * s.X x) + w.Lam / s.n x ^ 2) / (16 * Real.pi * w.c.G) - s.L0 w x / (2 * s.n x ^ 2) + (s.y x * s.P x + s.κ x * s.Q x) * s.a x / s.n x ^ 2)
      + M0 x / (2 * s.n x) + 2 * Ms x / s.sq r x + (m0 x + 4 * ms x) * (s.y x + s.κ x) / (2 * s.n x)) x
  e11 : ∀ x, (-(s.q x * (2 * s.a x + s.q x)) / s.X x ^ 2 - w.Lam / s.X x) / (16 * Real.pi * w.c.G) + s.L0 w x / (2 * s.X x) - s.u w x * (s.P x ^ 2 / 2 / s.pp x) = 0
  e22 : ∀ x, HasDerivAt (fun x => s.V x * ((s.a x + s.q x) / (s.X x * s.Z x)) / (16 * Real.pi * w.c.G))
    (s.V x * ((-(s.q x ^ 2) / (s.X x * s.Z x) - w.Lam / s.Z x) / (16 * Real.pi * w.c.G) + s.L0 w x / (2 * s.Z x)) + Ms x * r ^ 2 / s.sq r x) x
  ey : ∀ x, HasDerivAt (fun x => s.V x * s.P x) (s.V x * (s.ν + s.P x * s.a x) - (m0 x + 4 * ms x) * s.n x) x
  ek : ∀ x, HasDerivAt (fun x => s.V x * s.Q x) (s.V x * (s.μ + s.Q x * s.a x) - (m0 x + 4 * ms x) * s.n x) x
  en : ∀ x, HasDerivAt (fun x => s.V x * s.ζ x) (s.V x * s.y x) x
  em : ∀ x, HasDerivAt (fun x => s.V x * s.ξ x) (s.V x * (s.κ x + s.u w x * tau / kk w.c)) x
  eP : ∀ x, deriv s.y x + s.y x * s.a x - s.u w x * (s.X x * s.P x / s.pp x) = 0
  eQ : ∀ x, deriv s.κ x + s.κ x * s.a x = 0
  /-- no force on any kind -/
  rest : ∀ x, M0 x * deriv s.n x + m0 x * deriv (fun x => s.n x * (s.y x + s.κ x)) x = 0
  stream : ∀ x, Ms x * (2 * s.n x * deriv s.n x - deriv s.Z x * r ^ 2) / (2 * s.sq r x) + ms x * deriv (fun x => s.n x * (s.y x + s.κ x)) x = 0
  thr : HasDerivAt w.thr tau s.μ
  first : ∀ x, kk w.c * s.pp x < w.thr s.μ + w.c.eps * w.thr s.μ

/-- the matter: smooth enough, of period A, never below zero -/
structure Heap (A : ℝ) (M0 m0 Ms ms : ℝ → ℝ) : Prop where
  cont : Continuous M0 ∧ Continuous m0 ∧ Continuous Ms ∧ Continuous ms
  per : ∀ x, M0 (x + A) = M0 x ∧ m0 (x + A) = m0 x ∧ Ms (x + A) = Ms x ∧ ms (x + A) = ms x
  pos : ∀ x, 0 ≤ M0 x ∧ 0 ≤ m0 x ∧ 0 ≤ Ms x ∧ 0 ≤ ms x

lemma heap_f (j : Fin 5) : (heap M0 m0 Ms ms j).f = 1 := by refine Fin.cases rfl (fun i => rfl) j
lemma heap_M (j : Fin 5) (e : Event) : (heap M0 m0 Ms ms j).M (place e) = if j = 0 then M0 (e 1) else Ms (e 1) := by refine Fin.cases rfl (fun i => ?_) j; simp [Fin.succ_ne_zero]; rfl
lemma heap_m (j : Fin 5) (e : Event) : (heap M0 m0 Ms ms j).m (place e) = if j = 0 then m0 (e 1) else ms (e 1) := by refine Fin.cases rfl (fun i => ?_) j; simp [Fin.succ_ne_zero]; rfl
lemma heap_stuff (h : Heap A M0 m0 Ms ms) : Stuff (heap M0 m0 Ms ms) A := by
  have p0 : Continuous fun x : Space => x 0 := by fun_prop
  refine ⟨fun j => Fin.cases ⟨h.cont.1.comp p0, h.cont.2.1.comp p0⟩ (fun i => ⟨h.cont.2.2.1.comp p0, h.cont.2.2.2.comp p0⟩) j, fun j => ?_, fun j x => Fin.cases ⟨(h.pos _).1, by show 0 ≤ m0 _ * 1; rw [mul_one]; exact (h.pos _).2.1⟩ (fun i => ⟨(h.pos _).2.2.1, by show 0 ≤ ms _ * 1; rw [mul_one]; exact (h.pos _).2.2.2⟩) j⟩
  simp only [heap_M, heap_m]
  exact ⟨high_glued (f := fun x => if j = 0 then M0 x else Ms x) fun x => by simp only [(h.per x).1, (h.per x).2.2.1], high_glued (f := fun x => if j = 0 then m0 x else ms x) fun x => by simp only [(h.per x).2.1, (h.per x).2.2.2]⟩
end LCC21
