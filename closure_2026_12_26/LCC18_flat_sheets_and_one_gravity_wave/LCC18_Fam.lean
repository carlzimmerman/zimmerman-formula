import LCC15_Fam
/-! LCC15's two families of slices, a wave let in. Q is no longer the uneven growth alone: 6 Q^2 stands for 6 (uneven growth)^2 + 2 (beat of the wave)^2, which is all that the energy's and the clock's equation read of the two; U = psi'/r, the wave's slope, stands in the energy's equation only. What keeps Q itself (the drift's equation) is left out here and asked for in `Duo` as a small difference -/
open MeasureTheory Set Filter Topology
namespace LCC18
open LCC1 LCC2 LCC3 LCC13 LCC15

/-- what flat slices hold, one for each i: r = a/b, B = log b, the clock's rate N, Q (with the beat of the wave in it), the wave's slope U, the flux P, the potential Y, slopes with a dash; places X and momenta w of the bits; k^2/3 - Lam, the threshold, nu, c1 -/
structure Fm (ι : Type*) (k : ℕ) where
  r : ι → ℝ → ℝ
  B : ι → ℝ → ℝ
  B' : ι → ℝ → ℝ
  N : ι → ℝ → ℝ
  N' : ι → ℝ → ℝ
  Q : ι → ℝ → ℝ
  U : ι → ℝ → ℝ
  P : ι → ℝ → ℝ
  Y : ι → ℝ → ℝ
  X : ι → Fin k → ℝ → ℝ
  w : ι → Fin k → ℝ → ℝ
  ka : ι → ℝ
  th : ι → ℝ
  nu : ι → ℝ
  c1 : ι → ℝ

namespace Fm
variable {ι : Type*} {k : ℕ}
noncomputable def b (F : Fm ι k) (i : ι) (x : ℝ) : ℝ := Real.exp (F.B i x)
noncomputable def v (F : Fm ι k) (i : ι) (x : ℝ) : ℝ := F.r i x * F.b i x ^ 3
/-- flux per area, pull, energy, pull times flux less energy -/
noncomputable def p (F : Fm ι k) (i : ι) (x : ℝ) : ℝ := F.P i x / F.b i x ^ 2
noncomputable def g (F : Fm ι k) (c : Par) (i : ι) (x : ℝ) : ℝ := gs c (F.th i) (F.p i x)
noncomputable def W (F : Fm ι k) (c : Par) (i : ι) (x : ℝ) : ℝ := Ws c (F.th i) (F.p i x)
noncomputable def H (F : Fm ι k) (c : Par) (i : ι) (x : ℝ) : ℝ := Hs c (F.th i) (F.p i x)
/-- energy per rest mass of a bit -/
noncomputable def ga (F : Fm ι k) (i : ι) (j : Fin k) (q : ℝ) : ℝ := √(1 + F.w i j q ^ 2 / F.b i (F.X i j q) ^ 2)

/-- the slices are smooth, fit the box, and meet the equations; m, h: rest mass and calm charge (state counted) of the bits -/
structure Eqs (A : ℝ) (c : Par) (m h : Fin k → ℝ → ℝ) (F : Fm ι k) : Prop where
  cr : ∀ i, Continuous (F.r i)
  pr : ∀ i, Function.Periodic (F.r i) A
  r0 : ∀ i x, 0 < F.r i x
  tB : ∀ i, Tst A (F.B i) (F.B' i)
  tN : ∀ i, Tst A (F.N i) (F.N' i)
  N0 : ∀ i x, 0 < F.N i x
  cQ : ∀ i, Continuous (F.Q i)
  pQ : ∀ i, Function.Periodic (F.Q i) A
  cU : ∀ i, Continuous (F.U i)
  pU : ∀ i, Function.Periodic (F.U i) A
  cP : ∀ i, Continuous (F.P i)
  pP : ∀ i, Function.Periodic (F.P i) A
  th0 : ∀ i, 0 < F.th i
  cX : ∀ i j, Continuous (F.X i j)
  cw : ∀ i j, Continuous (F.w i j)
  tY : ∀ i, Tst A (F.Y i) fun x => F.N i x * F.r i x * F.b i x * F.g c i x
  mean : ∀ i, Rd A (fun x => F.v i x * F.Y i x) = 0
  energy : ∀ i φ φ', Tst A φ φ' → Rd A (fun x => F.b i x / F.r i x * (4 * φ' x * F.B' i x + 2 * φ x * F.B' i x ^ 2))
      = Rd A (fun x => F.r i x * φ x * (6 * F.Q i x ^ 2 / F.b i x ^ 3 + 2 * F.b i x * F.U i x ^ 2 - 2 * F.ka i * F.b i x ^ 3 + 16 * Real.pi * c.G * F.b i x ^ 3 * F.W c i x))
        + 16 * Real.pi * c.G * ∑ j, Rd A fun q => m j q * F.ga i j q * φ (F.X i j q)
  clock : ∀ i φ φ', Tst A φ φ' → -2 * Rd A (fun x => F.b i x / F.r i x * F.N' i x * φ' x)
      = Rd A (fun x => F.v i x * φ x * (2 * F.N i x * (F.ka i + 6 * F.Q i x ^ 2 / F.b i x ^ 6) - F.c1 i + 24 * Real.pi * c.G * F.nu i * F.Y i x + 16 * Real.pi * c.G * F.N i x * F.H c i x))
        + 8 * Real.pi * c.G * ∑ j, Rd A fun q => m j q * (2 * F.ga i j q - 1 / F.ga i j q) * F.N i (F.X i j q) * φ (F.X i j q)
  charge : ∀ i φ φ', Tst A φ φ' → Rd A (fun x => F.P i x * φ' x + F.nu i * F.v i x * φ x) = ∑ j, Rd A fun q => h j q * φ (F.X i j q)

section smooth
variable {A : ℝ} {c : Par} {m h : Fin k → ℝ → ℝ} {F : Fm ι k} (E : F.Eqs A c m h)
include E
lemma Eqs.cB (i : ι) : Continuous (F.B i) := (E.tB i).cont
lemma Eqs.cB' (i : ι) : Continuous (F.B' i) := (E.tB i).c
lemma Eqs.cN (i : ι) : Continuous (F.N i) := (E.tN i).cont
lemma Eqs.cN' (i : ι) : Continuous (F.N' i) := (E.tN i).c
lemma Eqs.cY (i : ι) : Continuous (F.Y i) := (E.tY i).cont
lemma Eqs.cb (i : ι) : Continuous (F.b i) := (E.cB i).rexp
omit E in
lemma b0 (F : Fm ι k) (i : ι) (x : ℝ) : 0 < F.b i x := Real.exp_pos _
lemma Eqs.pb (i : ι) : Function.Periodic (F.b i) A := fun x => by unfold b; rw [(E.tB i).p x]
lemma Eqs.cv (i : ι) : Continuous (F.v i) := (E.cr i).mul ((E.cb i).pow 3)
lemma Eqs.pv (i : ι) : Function.Periodic (F.v i) A := fun x => by unfold v; rw [E.pr i x, E.pb i x]
lemma Eqs.v0 (i : ι) (x : ℝ) : 0 < F.v i x := mul_pos (E.r0 i x) (pow_pos (F.b0 i x) 3)
lemma Eqs.cp (i : ι) : Continuous (F.p i) := (E.cP i).div ((E.cb i).pow 2) fun x => (pow_pos (F.b0 i x) 2).ne'
lemma Eqs.pp (i : ι) : Function.Periodic (F.p i) A := fun x => by unfold p; rw [E.pP i x, E.pb i x]
lemma Eqs.cg (i : ι) : Continuous (F.g c i) := (gs_cont c (E.th0 i)).comp (E.cp i)
lemma Eqs.pg (i : ι) : Function.Periodic (F.g c i) A := fun x => by unfold g; rw [E.pp i x]
lemma Eqs.cW (i : ι) : Continuous (F.W c i) := (Ws_cont c (E.th0 i)).comp (E.cp i)
lemma Eqs.cH (i : ι) : Continuous (F.H c i) := ((E.cg i).mul (E.cp i)).sub (E.cW i)
omit E in
lemma ga1 (F : Fm ι k) (i : ι) (j : Fin k) (q : ℝ) : 1 ≤ F.ga i j q := by
  have := F.b0 i (F.X i j q)
  have : 0 ≤ F.w i j q ^ 2 / F.b i (F.X i j q) ^ 2 := by positivity
  exact Real.one_le_sqrt.2 (by linarith)
lemma Eqs.cga (i : ι) (j : Fin k) : Continuous (F.ga i j) := by
  have := E.cw i j; have := (E.cb i).comp (E.cX i j)
  exact (continuous_const.add (((E.cw i j).pow 2).div (this.pow 2) fun q => (pow_pos (F.b0 i _) 2).ne')).sqrt
end smooth
end Fm
end LCC18
