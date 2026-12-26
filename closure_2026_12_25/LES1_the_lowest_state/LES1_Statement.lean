import LCC1_Statement
/-! LES1, frozen statements: is calm charge at rest on the law the state of least energy? Nothing is proved here: every `def ... : Prop` is a target.
Starts from LCC1's slow action (energy of the push W, flux P, potential phi of all matter). Ordinary matter is held at its place.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed); footings never pooled. -/
open MeasureTheory Set
open scoped ContDiff RealInnerProductSpace
namespace LES1
open LCC1

/-- how stiff the push is, in units of the charge's own pull, from the edge of the law up. 1 is where gravity would win -/
noncomputable def stiff (c : Par) : ℝ := 1 / (1 - c.D0 + c.eps)

/-- what the push's energy gains at one place beyond first order when the flux P becomes P + Q -/
noncomputable def gap (c : Par) (P Q : Space) : ℝ := c.W ‖P + Q‖ - c.W ‖P‖ - ⟪c.w P, Q⟫

/-- a move of calm charge: the flux P becomes P + Q. In LCC1's signs the charge then changes by q = -div Q, so what one place loses another gains. Any size, any shape; no reach beyond some ball; only where the push at rest is at least the edge of the law -/
structure Move (c : Par) (P Q : Space → Space) : Prop where
  sq : MemLp Q 2
  far : HasCompactSupport Q
  edge : ∀ᵐ x, Q x ≠ 0 → c.edge ≤ ‖c.w (P x)‖

/-- gravity's answer to the move: the slope V of the potential of q. A limit of slopes of test functions, with Poisson's equation in LCC1's signs -/
structure Answer (c : Par) (Q V : Space → Space) : Prop where
  sq : MemLp V 2
  slope : ∀ d : ENNReal, 0 < d → ∃ f : Space → ℝ, Par.Test f ∧ eLpNorm (fun x => V x - gradient f x) 2 < d
  poisson : ∀ f : Space → ℝ, Par.Test f → ∫ x, ⟪V x, gradient f x⟫ = -(4 * Real.pi * c.G) * ∫ x, ⟪Q x, gradient f x⟫

/-- energy after the move less energy before: the push's, the moved charge in the potential phi of all matter, and the moved charge in its own potential. L6 says that it is this -/
noncomputable def gain (c : Par) (phi : Space → ℝ) (P Q V : Space → Space) : ℝ :=
  (∫ x, (c.W ‖P x + Q x‖ - c.W ‖P x‖)) + (∫ x, ⟪Q x, gradient phi x⟫) + (∫ x, ⟪Q x, V x⟫) / 2

/-- the charge that a smooth move brings to x -/
noncomputable def brought (Q : Space → Space) (x : Space) : ℝ := -∑ i : Fin 3, fderiv ℝ Q x (EuclideanSpace.single i 1) i

/-! ## The targets -/

/-- **L1, one place.** From the edge of the law up the push is stiffer than the charge's own pull, for a change of any size -/
def L1 : Prop := ∀ c : Par, c.D0 < 1 → ∀ P Q : Space, c.edge ≤ ‖c.w P‖ → 2 * Real.pi * c.G * stiff c * ‖Q‖ ^ 2 ≤ gap c P Q

/-- **L2, gravity's answer** exists, is the only one, and is never stronger than the move -/
def L2 : Prop := ∀ (c : Par) (Q : Space → Space), MemLp Q 2 →
  ∃ V, Answer c Q V ∧ (∀ V', Answer c Q V' → V' =ᵐ[volume] V) ∧ ∫ x, ‖V x‖ ^ 2 ≤ (4 * Real.pi * c.G) ^ 2 * ∫ x, ‖Q x‖ ^ 2

/-- **L3, any body, any move:** if the move gains nothing to first order, it costs energy, at least this much -/
def L3 : Prop := ∀ (c : Par) (phi : Space → ℝ) (P Q V : Space → Space), c.D0 < 1 → (∃ K, LipschitzWith K phi) → Measurable P → (∃ B : ℝ, ∀ x, ‖P x‖ ≤ B) →
  Move c P Q → Answer c Q V → 0 ≤ ∫ x, ⟪c.w (P x) + gradient phi x, Q x⟫ →
  2 * Real.pi * c.G * (stiff c - 1) * ∫ x, ‖Q x‖ ^ 2 ≤ gain c phi P Q V

/-- **L4, a body on the law,** ordinary matter of any shape: moving the calm charge about where it lies costs energy, and with eps < D0 only no move costs nothing. By LCC1's T3 such a body obeys the law -/
def L4 : Prop := ∀ (c : Par) (rb rc phi y : Space → ℝ) (P Q V : Space → Space), c.D0 < 1 → Par.Class rb rc phi y P → c.Field rb rc phi y P →
  Move c P Q → (∀ᵐ x, Q x ≠ 0 → rc x ≠ 0) → Answer c Q V →
  2 * Real.pi * c.G * (stiff c - 1) * ∫ x, ‖Q x‖ ^ 2 ≤ gain c phi P Q V ∧ (c.eps < c.D0 → gain c phi P Q V ≤ 0 → Q =ᵐ[volume] 0)

/-- **L5, also into places that held none:** calm charge rests at one level l of phi + y; a smooth move may take from there and bring charge to any place that lies as high or higher -/
def L5 : Prop := ∀ (c : Par) (phi y : Space → ℝ) (P Q V : Space → Space) (l : ℝ), c.D0 < 1 → (∃ K, LipschitzWith K phi) → (∃ K, LipschitzWith K y) → Measurable P → (∃ B : ℝ, ∀ x, ‖P x‖ ≤ B) →
  (∀ᵐ x, gradient y x = c.w (P x)) → Par.Test Q → Move c P Q → Answer c Q V →
  (∀ x, phi x + y x = l ∨ (l ≤ phi x + y x ∧ 0 ≤ brought Q x)) →
  2 * Real.pi * c.G * (stiff c - 1) * ∫ x, ‖Q x‖ ^ 2 ≤ gain c phi P Q V

/-- **L6, `gain` is the energy:** for a smooth move and gravity's answer chi it is the push's change, plus charge brought times phi, plus half of charge brought times chi; and no charge is made -/
def L6 : Prop := ∀ (c : Par) (phi chi : Space → ℝ) (P Q : Space → Space), (∃ K, LipschitzWith K phi) → (∃ K, LipschitzWith K chi) → Par.Test Q →
  gain c phi P Q (gradient chi) = (∫ x, (c.W ‖P x + Q x‖ - c.W ‖P x‖)) + (∫ x, brought Q x * phi x) + (∫ x, brought Q x * chi x) / 2 ∧ ∫ x, brought Q x = 0

/-- **L7, it never runs away:** T is the energy of motion, never negative. If motion and gain together stay at or below e, the move stays within this size -/
def L7 : Prop := ∀ (c : Par) (rb rc phi y : Space → ℝ) (P Q V : Space → Space) (T e : ℝ), c.D0 < 1 → c.eps < c.D0 → Par.Class rb rc phi y P → c.Field rb rc phi y P →
  Move c P Q → (∀ᵐ x, Q x ≠ 0 → rc x ≠ 0) → Answer c Q V → 0 ≤ T → T + gain c phi P Q V ≤ e →
  ∫ x, ‖Q x‖ ^ 2 ≤ e / (2 * Real.pi * c.G * (stiff c - 1))

/-! ## Altered statements, each to be proved false -/

/-- F1: L1 at every place, below the edge too -/
def F1 : Prop := ∀ c : Par, c.D0 < 1 → ∀ P Q : Space, 2 * Real.pi * c.G * stiff c * ‖Q‖ ^ 2 ≤ gap c P Q
/-- F2: a stiffness larger than the stated one would do, for some push -/
def F2 : Prop := ∃ (c : Par) (d : ℝ), c.D0 < 1 ∧ 0 < d ∧ ∀ P Q : Space, c.edge ≤ ‖c.w P‖ → 2 * Real.pi * c.G * (stiff c + d) * ‖Q‖ ^ 2 ≤ gap c P Q
/-- F3: the push beats the charge's own pull whatever eps is -/
def F3 : Prop := ∀ c : Par, c.D0 < 1 → ∀ P Q : Space, c.edge ≤ ‖c.w P‖ → 2 * Real.pi * c.G * ‖Q‖ ^ 2 ≤ gap c P Q
/-- F4: no move of calm charge gains energy, below the edge too -/
def F4 : Prop := ∀ (c : Par) (phi : Space → ℝ) (P Q V : Space → Space), c.D0 < 1 → c.eps < c.D0 → (∃ K, LipschitzWith K phi) → Measurable P → (∃ B : ℝ, ∀ x, ‖P x‖ ≤ B) →
  MemLp Q 2 → HasCompactSupport Q → Answer c Q V → 0 ≤ ∫ x, ⟪c.w (P x) + gradient phi x, Q x⟫ → 0 ≤ gain c phi P Q V

end LES1
