import LCC30_Statement
import LCC11_Statement
/-! LCC30, frozen statements, second part: small and short ripples, around any smooth state, of gravity with the even clock (LCC11's action on record) and a push of its own for every kind of calm cold charge,
told by potentials chi_i and Y_i, with any local energy W of all the pulls that is twice differentiable at the state. Nothing is proved here.
c = 1, signs (- + + +); t = e 0 is the clock's time. o, f: LCC11's glass. The ripple has the length o f and the time o^2 f; o f = 0 is the limit of short ripples: (o, f) = (1, 0) at light's pace, (0, 1) at the pace of the clock before this one.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC30
open LCC1
open LCC2 (Event D)
open LCC9 (phase spread grad lap Fine cube)
open LCC11 (Rip soft rate shapes Smooth Fits Bump)

variable {k : ℕ} {ι : Type} [Fintype ι]

/-- LCC11's ripple with its free flux and its one potential out of use: gravity, clock, drift, helper and matter are left -/
def quiet (G : Rip k) : Rip k := { G with u := fun _ => 0, p := fun _ => 0 }

/-- THE ACTION OF SMALL AND SHORT RIPPLES with a push for every kind. Gravity, clock, helper and matter: LCC11's `soft` (there proved to be the second order of the action on record), its flux out of use.
    The push: z i is the ripple of chi_i, u i that of Y_i = N y_i, both o f high where the ripple is o f long. Sqrt(h) { Sum_i D^m chi_i D_m Y_i - N W(D chi) } to second order is Sum_i <D z_i, D u_i> - f a B(D z) - H(D z, D z)/2,
    B and H the first and the second slope of W at the state's pulls. (sqrt(h) and h^mn change by o^2 f s, which brings nothing in the limit; no more does the coupling, whose bits move by o^2 f x) -/
noncomputable def softK (c : Par) (o f : ℝ) (B : (ι → Space) →L[ℝ] ℝ) (H : (ι → Space) →L[ℝ] (ι → Space) →L[ℝ] ℝ) (k0 : LCC10.Shape) (m : Fin k → ℝ) (v : Fin k → Space) (G : Rip k) (z u : ι → Event → ℝ) (e : Event) : ℝ :=
  soft c o f 0 k0 m v (quiet G) e + ((∑ i, ⟪grad (z i) e, grad (u i) e⟫) - f * G.a e * B (fun i => grad (z i) e) - H (fun i => grad (z i) e) (fun i => grad (z i) e) / 2)

/-- a change of the potentials: smooth, nothing outside a bounded piece of space-time, within the times J -/
structure Nudge (J : Set ℝ) (q : ι → Event → ℝ) : Prop where
  smooth : ∀ i, ContDiff ℝ ∞ (q i)
  ends : ∃ C, IsCompact C ∧ C ⊆ {e | e 0 ∈ J} ∧ ∀ e, e ∉ C → ∀ i, q i e = 0
/-- potentials with t times a change -/
def push (z q : ι → Event → ℝ) (t : ℝ) : ι → Event → ℝ := fun i e => z i e + t * q i e

/-- the ripple is allowed: its action does not change to first order, however all its fields are changed -/
def Rings (c : Par) (o f : ℝ) (B : (ι → Space) →L[ℝ] ℝ) (H : (ι → Space) →L[ℝ] (ι → Space) →L[ℝ] ℝ) (k0 : LCC10.Shape) (m : Fin k → ℝ) (v : Fin k → Space) (J : Set ℝ) (G : Rip k) (z u : ι → Event → ℝ) : Prop :=
  ∀ (X : Rip k) (zX uX : ι → Event → ℝ), Bump J X → Nudge J zX → Nudge J uX →
    HasDerivAt (fun t : ℝ => ∫ e, (softK c o f B H k0 m v (LCC11.plus G X t) (push z zX t) (push u uX t) e - softK c o f B H k0 m v G z u e)) 0 0

/-- T4. NO NEW WAVE. In LCC11's box, whatever its size, whatever the state's own bending k0 and streams v, for any number of kinds and any slopes B and H of W:
    the clock's rate, the helper's spreading, the slope of every chi_i and of every Y_i have no ripple. How fast the slices bend obeys the wave equation at light's pace (o in the glass), has no slopes that add up, and its trace is one number. Matter keeps its speed -/
def T4 : Prop := ∀ (k : ℕ) (ι : Type) [Fintype ι] (c : Par) (o f L : ℝ) (B : (ι → Space) →L[ℝ] ℝ) (H : (ι → Space) →L[ℝ] (ι → Space) →L[ℝ] ℝ) (k0 : LCC10.Shape) (m : Fin k → ℝ) (v : Fin k → Space) (J : Set ℝ) (G : Rip k) (z u : ι → Event → ℝ),
  c.D0 < 1 → 0 ≤ o → 0 ≤ f → o * f = 0 → 0 < L → (∀ i j, k0 i j = k0 j i) → (∀ j, ‖v j‖ < 1) → IsOpen J → J.OrdConnected → Smooth J G → Fits L J G → (∀ i, Fine J (z i) ∧ Fine J (u i) ∧ LCC9.Glued L (z i) ∧ LCC9.Glued L (u i)) →
  Rings c o f B H k0 m v J G z u → ∀ e, e 0 ∈ J →
  (G.a e = 0 ∧ spread G.l e = 0 ∧ ∀ i, grad (z i) e = 0 ∧ grad (u i) e = 0) ∧
  (∀ i j, D 0 (D 0 fun x => rate G x i j) e = o ^ 2 * lap (fun x => rate G x i j) e) ∧ ((∀ j, ∑ i : Fin 3, D i.succ (fun x => rate G x i j) e = 0) ∧ ∀ n, D n (fun x => ∑ i, rate G x i i) e = 0) ∧
  ∀ j, m j ≠ 0 → ∀ i, D 0 (D 0 fun x => G.x j x i) e = 0

/-- T4w. TWO WAVES, AND THEY ARE THERE. (a) For each direction there are exactly two shapes of a wave; (b) a plane wave that is allowed has one of them; (c) for any finite number of waves and every start of theirs of those shapes there is an allowed ripple for all times with that start, and no ripple in the potentials -/
def T4w : Prop :=
  (∀ q : Space, q ≠ 0 → Module.finrank ℝ (shapes q) = 2) ∧
  (∀ (k : ℕ) (ι : Type) [Fintype ι] (c : Par) (o f L : ℝ) (B : (ι → Space) →L[ℝ] ℝ) (H : (ι → Space) →L[ℝ] (ι → Space) →L[ℝ] ℝ) (k0 : LCC10.Shape) (m : Fin k → ℝ) (v : Fin k → Space) (J : Set ℝ) (G : Rip k) (z u : ι → Event → ℝ) (q : Space) (d : ℝ) (A : ℝ → LCC10.Shape),
    c.D0 < 1 → 0 ≤ o → 0 ≤ f → o * f = 0 → 0 < L → (∀ i j, k0 i j = k0 j i) → (∀ j, ‖v j‖ < 1) → IsOpen J → J.OrdConnected → Smooth J G → Fits L J G → (∀ i, Fine J (z i) ∧ Fine J (u i) ∧ LCC9.Glued L (z i) ∧ LCC9.Glued L (u i)) →
    Rings c o f B H k0 m v J G z u → q ≠ 0 → (∀ e, e 0 ∈ J → rate G e = Real.cos (phase q e + d) • A (e 0)) → ∀ t ∈ J, A t ∈ shapes q) ∧
  ∀ (k : ℕ) (ι : Type) [Fintype ι] (c : Par) (o L : ℝ) (B : (ι → Space) →L[ℝ] ℝ) (H : (ι → Space) →L[ℝ] (ι → Space) →L[ℝ] ℝ) (k0 : LCC10.Shape) (m : Fin k → ℝ) (v : Fin k → Space) (n : ℕ) (q : Fin n → Space) (d : Fin n → ℝ) (P Q : Fin n → LCC10.Shape),
    0 < o → (∀ i j, k0 i j = k0 j i) → (∀ j, ‖v j‖ < 1) → (∀ j, q j ≠ 0 ∧ P j ∈ shapes (q j) ∧ Q j ∈ shapes (q j)) →
    ∃ G : Rip k, Smooth univ G ∧ Rings c o 0 B H k0 m v univ G (fun _ _ => 0) (fun _ _ => 0) ∧
      (∀ e, e 0 = 0 → rate G e = ∑ j, Real.cos (phase (q j) e + d j) • P j ∧ ∀ i i', D 0 (fun x => rate G x i i') e = ∑ j, Real.cos (phase (q j) e + d j) * Q j i i') ∧
      ((∀ j i, ∃ n : ℤ, q j i * L = 2 * Real.pi * n) → Fits L univ G)

/-- F8 (altered, to be proved false). T4 for potentials that do not close on themselves: the slope of chi has no ripple -/
def F8 : Prop := ∀ (c : Par) (L : ℝ) (G : Rip 0) (z u : Unit → Event → ℝ), c.D0 < 1 → 0 < L → Smooth univ G → Fits L univ G → (∀ i, Fine univ (z i) ∧ Fine univ (u i)) →
  Rings c 1 0 0 0 0 (fun _ => 0) (fun _ => 0) univ G z u → ∀ e, grad (z ()) e = 0

/-- F9 (altered; LCC11's F1, proved false there): with the clock before this one, and a free flux, the clock's rate has no ripple -/
def F9 : Prop := LCC11.F1

end LCC30
