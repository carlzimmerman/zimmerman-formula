import LCC18_DuoLater3
import LCC18_Later3
import LCC15_DuoLater4
/-! ONE SLICE, ITS CLOCK READ AT ANOTHER PACE. The equations of a flat slice keep their form when clock's rate, the push's potential and c1 are multiplied by one and the same number: so two motions whose slices are numbered at the same pace at one moment only can be set side by side at the moments near it. In the names of LCC18's families; nothing of one motion or another in here. -/
open MeasureTheory Set Filter Topology
namespace LCC19.Scale
open LCC1 LCC2 LCC3 LCC13 LCC15 LCC18
open LCC18.DuoL (Nr)
variable {ι : Type*} {k : ℕ}

/-- the same slices; clock's rate, the push's potential and c1 times s -/
noncomputable def sc (s : ι → ℝ) (F : LCC18.Fm ι k) : LCC18.Fm ι k where
  r := F.r
  B := F.B
  B' := F.B'
  N i x := s i * F.N i x
  N' i x := s i * F.N' i x
  Q := F.Q
  U := F.U
  P := F.P
  Y i x := s i * F.Y i x
  X := F.X
  w := F.w
  ka := F.ka
  th := F.th
  nu := F.nu
  c1 i := s i * F.c1 i

section
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {F : LCC18.Fm ι k} {s : ι → ℝ}
/-- they meet the same equations -/
theorem eqs (E : F.Eqs A c m h) (s0 : ∀ i, 0 < s i) : (sc s F).Eqs A c m h where
  cr := E.cr
  pr := E.pr
  r0 := E.r0
  tB := E.tB
  tN i := (E.tN i).smul (s i)
  N0 i x := mul_pos (s0 i) (E.N0 i x)
  cQ := E.cQ
  pQ := E.pQ
  cU := E.cU
  pU := E.pU
  cP := E.cP
  pP := E.pP
  th0 := E.th0
  cX := E.cX
  cw := E.cw
  tY i := ((E.tY i).smul (s i)).congr' fun x => by
    show s i * F.N i x * F.r i x * F.b i x * F.g c i x = s i * (F.N i x * F.r i x * F.b i x * F.g c i x); ring
  mean i := by
    show Rd A (fun x => F.v i x * (s i * F.Y i x)) = 0
    rw [Rd_congr (g := fun x => s i * (F.v i x * F.Y i x)) fun x => by ring, Rd_mul, E.mean, mul_zero]
  energy := E.energy
  clock i φ φ' T := by
    have e1 : Rd A (fun x => F.b i x / F.r i x * (s i * F.N' i x) * φ' x) = s i * Rd A (fun x => F.b i x / F.r i x * F.N' i x * φ' x) := by
      rw [← Rd_mul]; exact Rd_congr fun x => by ring
    have e2 : Rd A (fun x => F.v i x * φ x * (2 * (s i * F.N i x) * (F.ka i + 6 * F.Q i x ^ 2 / F.b i x ^ 6) - s i * F.c1 i + 24 * Real.pi * c.G * F.nu i * (s i * F.Y i x) + 16 * Real.pi * c.G * (s i * F.N i x) * F.H c i x))
        = s i * Rd A (fun x => F.v i x * φ x * (2 * F.N i x * (F.ka i + 6 * F.Q i x ^ 2 / F.b i x ^ 6) - F.c1 i + 24 * Real.pi * c.G * F.nu i * F.Y i x + 16 * Real.pi * c.G * F.N i x * F.H c i x)) := by
      rw [← Rd_mul]; exact Rd_congr fun x => by ring
    have e3 : ∀ j, Rd A (fun q => m j q * (2 * F.ga i j q - 1 / F.ga i j q) * (s i * F.N i (F.X i j q)) * φ (F.X i j q)) = s i * Rd A fun q => m j q * (2 * F.ga i j q - 1 / F.ga i j q) * F.N i (F.X i j q) * φ (F.X i j q) := fun j => by
      rw [← Rd_mul]; exact Rd_congr fun q => by ring
    show -2 * Rd A (fun x => F.b i x / F.r i x * (s i * F.N' i x) * φ' x)
      = Rd A (fun x => F.v i x * φ x * (2 * (s i * F.N i x) * (F.ka i + 6 * F.Q i x ^ 2 / F.b i x ^ 6) - s i * F.c1 i + 24 * Real.pi * c.G * F.nu i * (s i * F.Y i x) + 16 * Real.pi * c.G * (s i * F.N i x) * F.H c i x))
        + 8 * Real.pi * c.G * ∑ j, Rd A fun q => m j q * (2 * F.ga i j q - 1 / F.ga i j q) * (s i * F.N i (F.X i j q)) * φ (F.X i j q)
    rw [e1, e2, Finset.sum_congr rfl fun j _ => e3 j, ← Finset.mul_sum]
    linear_combination s i * E.clock i φ φ' T
  charge := E.charge

/-- near its own slice t, if the number goes to one there -/
theorem nr {l : Filter ι} {o : ι → ℝ} {t : ι} (D : Nr A c m h l o F t) (o0 : ∀ i, 0 ≤ o i) (s0 : ∀ i, 0 < s i) (st : s t = 1) (sl : Tendsto s l (𝓝 1)) :
    Nr A c m h l (fun i => o i + |s i - 1|) (sc s F) t := by
  have h1 : On l (fun i => o i + |s i - 1|) o := .left o0 fun i => abs_nonneg _
  have h2 : On l (fun i => o i + |s i - 1|) fun i => s i - 1 := .le fun i => by
    rw [abs_of_nonneg (add_nonneg (o0 i) (abs_nonneg (s i - 1)))]; linarith [o0 i]
  have bs : Bd l fun i (_ : ℝ) => s i := (LCC15.DuoL.on_num sl).fn.bd1
  have od : ∀ {f : ι → ℝ → ℝ}, Bd l (fun _ : ι => f t) → Od l o (fun i x => f i x - f t x) → Od l (fun i => o i + |s i - 1|) fun i x => s i * f i x - s t * f t x := fun {f} b d =>
    ((Od.bd_mul bs (d.trans h1)).add (h2.fn.mul_bd b)).congr fun i x => by rw [st]; ring
  exact {
    hA := D.hA
    E := eqs D.E s0
    ol := by simpa using D.ol.add (sl.sub_const 1).abs
    r := D.r.trans h1
    B := D.B.trans h1
    B' := D.B'.trans h1
    N := od D.tN.br D.N
    N' := od D.tN'.br D.N'
    Q := D.Q.trans h1
    U := D.U.trans h1
    P := D.P.trans h1
    Y := od D.tY.br D.Y
    th := D.th.trans h1
    nu := D.nu.trans h1
    c1 := od (f := fun i _ => F.c1 i) (.const _) D.c1
    ka := D.ka.trans h1 }
end

/-- TWO FAMILIES WITH ONE SLICE: at i they hold the same -/
structure Eqv (F G : LCC18.Fm ι k) (i : ι) : Prop where
  r : G.r i = F.r i
  B : G.B i = F.B i
  B' : G.B' i = F.B' i
  N : G.N i = F.N i
  N' : G.N' i = F.N' i
  Q : G.Q i = F.Q i
  U : G.U i = F.U i
  P : G.P i = F.P i
  Y : G.Y i = F.Y i
  X : G.X i = F.X i
  w : G.w i = F.w i
  ka : G.ka i = F.ka i
  th : G.th i = F.th i
  nu : G.nu i = F.nu i
  c1 : G.c1 i = F.c1 i
/-- where the number is one nothing has changed -/
lemma eqv (F : LCC18.Fm ι k) {s : ι → ℝ} {i : ι} (h : s i = 1) : Eqv F (sc s F) i :=
  ⟨rfl, rfl, rfl, funext fun x => by show s i * _ = _; rw [h, one_mul], funext fun x => by show s i * _ = _; rw [h, one_mul], rfl, rfl, rfl, funext fun x => by show s i * _ = _; rw [h, one_mul],
    rfl, rfl, rfl, rfl, rfl, by show s i * _ = _; rw [h, one_mul]⟩
namespace Eqv
open LCC18.Later (Rr Rz kap Rk RV RX Rw Q1 Q2 RQ TT Y')
variable {F G : LCC18.Fm ι k} {i : ι} (H : Eqv F G i) {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} (g z : ι → ℝ → ℝ) (T M q : ι → ℝ)
include H
lemma Rr (x : ℝ) : Rr G g i x = Rr F g i x := by unfold LCC18.Later.Rr LCC18.Fm.b; simp only [H.N, H.B, H.r]
lemma Rz (x : ℝ) : Rz G z i x = Rz F z i x := by unfold LCC18.Later.Rz LCC18.Fm.b; simp only [H.N, H.B]
lemma Rk : Rk A c G T M i = Rk A c F T M i := by unfold LCC18.Later.Rk LCC18.Later.kap LCC18.Fm.v LCC18.Later.TT LCC18.Fm.p LCC18.Fm.b; simp only [H.N, H.B, H.r, H.P, H.th, H.c1]
lemma RV : RV A G q i = RV A F q i := by unfold LCC18.Later.RV LCC18.Fm.b; simp only [H.N, H.B, H.r]
lemma RX (j : Fin k) (y : ℝ) : RX G i j y = RX F i j y := by unfold LCC18.Later.RX LCC18.Fm.ga LCC18.Fm.b; simp only [H.N, H.B, H.r, H.X, H.w]
lemma Rw (j : Fin k) (y : ℝ) : Rw c m h G g i j y = Rw c m h F g i j y := by
  unfold LCC18.Later.Rw LCC18.Later.Y' LCC18.Fm.g LCC18.Fm.p LCC18.Fm.ga LCC18.Fm.b; simp only [H.N, H.N', H.B, H.B', H.r, H.P, H.th, H.X, H.w]
lemma RQ : RQ A c m G g z i = RQ A c m F g z i := by
  unfold LCC18.Later.RQ
  congr 1
  · refine Rd_congr fun x => ?_
    unfold LCC18.Later.Q1 LCC18.Fm.W LCC18.Fm.p LCC18.Fm.b; simp only [H.N, H.N', H.B, H.B', H.r, H.P, H.U, H.Y, H.ka, H.th, H.nu, H.c1]
  · refine congrArg _ (Finset.sum_congr rfl fun j _ => Rd_congr fun y => ?_)
    unfold LCC18.Later.Q2 LCC18.Fm.ga LCC18.Fm.b; simp only [H.N, H.B, H.r, H.X, H.w]
end Eqv
end LCC19.Scale
