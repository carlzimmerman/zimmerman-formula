import LCC4_Statement
/-! LCC5, frozen statements: gravity waves in the expanding universe, from RFM3's relativistic action. Nothing is proved here: every `def W... : Prop` is a target.
c = 1, signs (- + + +), time is the clock's time, N = 1. A gravity wave bends the shape of space alone: it changes no volume (trace 0) and has no lengthwise part (divergence 0). The changes the action is tested with are free, as in LCC4.
Information only; adopts nothing; changes no gate word; kappa = 1/2 and 5.41 are FITTED (every a0 > 0 is allowed here); footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC5
open LCC1 LCC2 LCC3 LCC4

/-! ## A. What a gravity wave is, and when the action allows it -/

/-- what the wave gam adds to the metric: g_ij = a^2 (delta_ij + gam_ij); nothing in the clock's rate or the shift -/
noncomputable def tilt (a : ℝ → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ) (e : Event) : Tab := fun i j =>
  Fin.cases (motive := fun _ => ℝ) 0 (fun i => Fin.cases (motive := fun _ => ℝ) 0 (fun j => a (e 0) ^ 2 * gam e i j) j) i

/-- gam is a gravity wave at the times T: smooth, symmetric, trace 0, divergence 0 -/
structure Cross (T : Set ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ) : Prop where
  smooth : ∀ i j e, e 0 ∈ T → ContDiffAt ℝ ∞ (fun z => gam z i j) e
  symm : ∀ e, e 0 ∈ T → ∀ i j, gam e i j = gam e j i
  trace : ∀ e, e 0 ∈ T → ∑ i, gam e i i = 0
  even : ∀ e, e 0 ∈ T → ∀ j, ∑ i : Fin 3, D i.succ (fun z => gam z i j) e = 0

/-- the uniform world of LCC3 by the clock's own time: size a, mean calm charge nu, mean charge mu, no push -/
noncomputable abbrev cosmos (k : ℕ) (a nu mu : ℝ → ℝ) : World k := uniform k (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu
/-- everything assumed of it: smooth, growing or not, cold matter of any kinds, and it obeys the equations of the expansion -/
structure Home {k : ℕ} (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) : Prop where
  op : IsOpen T
  smooth : ∀ t ∈ T, ContDiffAt ℝ ∞ a t
  pos : ∀ t ∈ T, 0 < a t
  thr : Continuous w.thr
  mass : ∀ j, 0 < M j
  ex : Expands w M m f T (fun _ => 1) a (fun _ => 0) nu (fun _ => 0) mu

/-- the world F with r times a density ripple G of LCC4 and r times the wave gam on it -/
noncomputable def sway {k : ℕ} (F : World k) (a : ℝ → ℝ) (G : Ripple k) (gam : Event → Fin 3 → Fin 3 → ℝ) (r : ℝ) : World k :=
  { stir F a G r with g := fun e => (stir F a G r).g e + r • tilt a gam e }
/-- no density ripple -/
def calm (k : ℕ) : Ripple k := ⟨fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ => 0, fun _ _ => 0⟩

/-- LCC4's `Rides` for any family F r of worlds: to first order in r the action stays stationary under every change of every field, at any place and any time in T -/
structure Allows {k : ℕ} (w : Law) (K : Fin k → Kind) (T : Set ℝ) (F : ℝ → World k) : Prop where
  metric : ∀ H : Event → Tab, (∀ e, (H e).IsSymm) → (∀ i j, Bump T fun e => H e i j) → First fun r s => change w K (F r) { F r with g := fun e => (F r).g e + s • H e }
  y : ∀ f : Event → ℝ, Bump T f → First fun r s => change w K (F r) { F r with y := fun e => (F r).y e + s * f e }
  nu : ∀ f : Event → ℝ, Bump T f → First fun r s => change w K (F r) { F r with nu := fun e => (F r).nu e + s * f e }
  kap : ∀ f : Event → ℝ, Bump T f → First fun r s => change w K (F r) { F r with kap := fun e => (F r).kap e + s * f e }
  mu : ∀ f : Event → ℝ, Bump T f → First fun r s => change w K (F r) { F r with mu := fun e => (F r).mu e + s * f e }
  P : ∀ V : Event → Space, Bump T V → First fun r s => change w K (F r) { F r with P := fun e => (F r).P e + s • V e }
  Q : ∀ V : Event → Space, Bump T V → First fun r s => change w K (F r) { F r with Q := fun e => (F r).Q e + s • V e }
  Z : ∀ V : Event → Space, Bump T V → First fun r s => change w K (F r) { F r with Z := fun e => (F r).Z e + s • V e }
  Xi : ∀ V : Event → Space, Bump T V → First fun r s => change w K (F r) { F r with Xi := fun e => (F r).Xi e + s • V e }
  v : ∀ (j : Fin k) (V : Event → Space), Bump T V → First fun r s => change w K (F r) { F r with v := Function.update (F r).v j fun e => (F r).v j e + s • V e }

/-! ## B. The equation -/

/-- the wave equation, part by part: gam'' + 3H gam' = lap gam / a^2 -/
def Waves (T : Set ℝ) (a : ℝ → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ) : Prop := ∀ e, e 0 ∈ T → ∀ i j,
  D 0 (D 0 fun z => gam z i j) e + 3 * hub a (e 0) * D 0 (fun z => gam z i j) e = lap (fun z => gam z i j) e / a (e 0) ^ 2

/-- W1. THE EQUATION OF GRAVITY WAVES, from the action. (a) Put a wave of any shape on the expanding universe, alone or together with any density ripple the action allows: the action allows it if and only if it obeys
    the wave equation. lam, the push, the clock and the charge do not stand in it. (b) And such a wave changes nothing for density ripples: to first order the two pass through each other -/
def W1 : Prop := ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (gam : Event → Fin 3 → Fin 3 → ℝ), Home w M m f T a nu mu → Smooth T G → Cross T gam →
  (Rides w (spread M m f) T (cosmos k a nu mu) a G → (Allows w (spread M m f) T (sway (cosmos k a nu mu) a G gam) ↔ Waves T a gam)) ∧
  (Waves T a gam → (Allows w (spread M m f) T (sway (cosmos k a nu mu) a G gam) ↔ Rides w (spread M m f) T (cosmos k a nu mu) a G))

/-- the wave operator of a metric g: (1/sqrt(-g)) d_i (sqrt(-g) g^ij d_j phi) -/
noncomputable def box (g : Event → Tab) (phi : Event → ℝ) (e : Event) : ℝ := (∑ i, D i (fun z => vol (g z) * ∑ j, (g z)⁻¹ i j * D j phi z) e) / vol (g e)

/-- W2. It is the wave equation of the metric itself, the one light rays belong to: box gam_ij = 0 -/
def W2 : Prop := ∀ (T : Set ℝ) (a : ℝ → ℝ) (gam : Event → Fin 3 → Fin 3 → ℝ), IsOpen T → (∀ t ∈ T, ContDiffAt ℝ ∞ a t) → (∀ t ∈ T, 0 < a t) → Cross T gam →
  (Waves T a gam ↔ ∀ e, e 0 ∈ T → ∀ i j, box (fun z => even 1 (a (z 0))) (fun z => gam z i j) e = 0)

/-! ## C. The speed -/

/-- how far light comes from time t0 to time t, in coordinates that grow with the universe -/
noncomputable def reach (a : ℝ → ℝ) (t0 t : ℝ) : ℝ := ∫ s in t0..t, (a s)⁻¹

/-- W3. NEVER FASTER THAN LIGHT, in every universe of the theory and for every shape. (a) x0 + reach n is the path of a light ray. (b) If there is no wave within the distance R of x0 at time t0
    (gam and gam' are zero there), then at a later time t1 there is none within the distance R less what light has covered -/
def W3 : Prop :=
  (∀ (T : Set ℝ) (a : ℝ → ℝ) (t0 : ℝ) (x0 n : Space), IsOpen T → (∀ t ∈ T, ContDiffAt ℝ ∞ a t) → (∀ t ∈ T, 0 < a t) → ‖n‖ = 1 → ∀ t, uIcc t0 t ⊆ T →
    let V := step (fun s => x0 + reach a t0 s • n) t
    pair (even 1 (a t)) V V = 0) ∧
  ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (G : Ripple k) (gam : Event → Fin 3 → Fin 3 → ℝ), Home w M m f T a nu mu → Smooth T G → Cross T gam →
    Rides w (spread M m f) T (cosmos k a nu mu) a G → Allows w (spread M m f) T (sway (cosmos k a nu mu) a G gam) →
    ∀ (t0 t1 R : ℝ) (x0 : Space), t0 ≤ t1 → Icc t0 t1 ⊆ T → (∀ e, e 0 = t0 → ‖place e - x0‖ < R → ∀ i j, gam e i j = 0 ∧ D 0 (fun z => gam z i j) e = 0) →
      ∀ e, e 0 = t1 → ‖place e - x0‖ < R - reach a t0 t1 → ∀ i j, gam e i j = 0

/-- E is a way to bend space across the direction q: symmetric, trace 0, nothing along q -/
structure Plain (q : Space) (E : Fin 3 → Fin 3 → ℝ) : Prop where
  symm : ∀ i j, E i j = E j i
  trace : ∑ i, E i i = 0
  even : ∀ j, ∑ i, q i * E i j = 0

/-- the size of a universe of cold matter alone, A its rest mass per coordinate volume, and how far light has come in it since the start -/
noncomputable def grown (w : Law) (A t : ℝ) : ℝ := (6 * Real.pi * w.c.G * A / (1 + 3 * w.lam / 2)) ^ (1 / 3 : ℝ) * t ^ (2 / 3 : ℝ)
noncomputable def sight (w : Law) (A t : ℝ) : ℝ := 3 * t ^ (1 / 3 : ℝ) / (6 * Real.pi * w.c.G * A / (1 + 3 * w.lam / 2)) ^ (1 / 3 : ℝ)
/-- the rate of a universe of Lambda alone -/
noncomputable def pulse (w : Law) : ℝ := √(w.Lam / (3 * (1 + 3 * w.lam / 2)))

/-- W4. EXACTLY LIGHT'S SPEED. A packet F of any shape. (a) In still empty space it moves at speed 1, and unless F'' = 0 (then nothing is bent) at no other speed. (b) In a universe of Lambda alone and
    (c) in one of cold matter alone, of any kinds, it stands at every time where light has come: c' = 1/a, and the wave is made of F and F' at n x - c(t) and nothing trails behind -/
def W4 : Prop :=
  (∀ (w : Law) (M m f : Fin 0 → ℝ), Continuous w.thr → w.Lam = 0 → Home w M m f univ (fun _ => 1) (fun _ => 0) (fun _ => 0) ∧
    ∀ (F : ℝ → ℝ) (n : Space) (E : Fin 3 → Fin 3 → ℝ) (s : ℝ), ContDiff ℝ ∞ F → ‖n‖ = 1 → Plain n E →
      let gam := fun (e : Event) i j => F (phase n e - s * e 0) * E i j
      Cross univ gam ∧ (Allows w (spread M m f) univ (sway (cosmos 0 (fun _ => 1) (fun _ => 0) (fun _ => 0)) (fun _ => 1) (calm 0) gam) ↔ s ^ 2 = 1 ∨ E = 0 ∨ ∀ x, deriv (deriv F) x = 0)) ∧
  (∀ (w : Law) (M m f : Fin 0 → ℝ), Continuous w.thr → 0 < 1 + 3 * w.lam / 2 → 0 < w.Lam →
    let a := fun t => Real.exp (pulse w * t)
    let c := fun t => -Real.exp (-(pulse w * t)) / pulse w
    Home w M m f univ a (fun _ => 0) (fun _ => 0) ∧ (∀ t, HasDerivAt c (a t)⁻¹ t) ∧
    ∀ (F : ℝ → ℝ) (n : Space) (E : Fin 3 → Fin 3 → ℝ), ContDiff ℝ ∞ F → ‖n‖ = 1 → Plain n E →
      let gam := fun (e : Event) i j => (F (phase n e - c (e 0)) + c (e 0) * deriv F (phase n e - c (e 0))) * E i j
      Cross univ gam ∧ Allows w (spread M m f) univ (sway (cosmos 0 a (fun _ => 0) (fun _ => 0)) a (calm 0) gam)) ∧
  ∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ), Continuous w.thr → 0 < 1 + 3 * w.lam / 2 → w.Lam = 0 → (∀ j, 0 < M j) → 0 < k →
    let a := grown w (∑ j, M j)
    let c := sight w (∑ j, M j)
    let nu := fun t => (∑ j, m j * f j) / a t ^ 3
    let mu := fun t => (∑ j, m j) / a t ^ 3
    Home w M m f (Ioi 0) a nu mu ∧ (∀ t ∈ Ioi 0, HasDerivAt c (a t)⁻¹ t) ∧
    ∀ (F : ℝ → ℝ) (n : Space) (E : Fin 3 → Fin 3 → ℝ), ContDiff ℝ ∞ F → ‖n‖ = 1 → Plain n E →
      let gam := fun (e : Event) i j => (deriv F (phase n e - c (e 0)) / c (e 0) ^ 2 + F (phase n e - c (e 0)) / c (e 0) ^ 3) * E i j
      Cross (Ioi 0) gam ∧ Allows w (spread M m f) (Ioi 0) (sway (cosmos k a nu mu) a (calm k) gam)

/-! ## D. Waves of one length -/

/-- the law of a wave's height: h'' + 3H h' + q^2 h/a^2 = 0 -/
def Rings (q : Space) (T : Set ℝ) (a h : ℝ → ℝ) : Prop := ∀ t ∈ T, deriv (deriv h) t + 3 * hub a t * deriv h t + ‖q‖ ^ 2 * h t / a t ^ 2 = 0

/-- W5. SUCH WAVES EXIST AND FADE. (a) h(t) cos(q x) E is allowed if and only if h obeys its law. (b) There is one for every wave number and every start, for some time before and after.
    (c) While the universe grows, h'^2 + q^2 h^2/a^2 never grows -/
def W5 : Prop :=
  (∀ (k : ℕ) (w : Law) (M m f : Fin k → ℝ) (T : Set ℝ) (a nu mu : ℝ → ℝ) (q : Space) (E : Fin 3 → Fin 3 → ℝ) (h : ℝ → ℝ), Home w M m f T a nu mu → Plain q E → E ≠ 0 → (∀ t ∈ T, ContDiffAt ℝ ∞ h t) →
    let gam := fun (e : Event) i j => h (e 0) * Real.cos (phase q e) * E i j
    Cross T gam ∧ (Allows w (spread M m f) T (sway (cosmos k a nu mu) a (calm k) gam) ↔ Rings q T a h)) ∧
  (∀ (T : Set ℝ) (a : ℝ → ℝ) (q : Space) (h0 h1 t0 : ℝ), IsOpen T → (∀ t ∈ T, ContDiffAt ℝ ∞ a t) → (∀ t ∈ T, 0 < a t) → t0 ∈ T →
    ∃ r > 0, Ioo (t0 - r) (t0 + r) ⊆ T ∧ ∃ h : ℝ → ℝ, (∀ t ∈ Ioo (t0 - r) (t0 + r), ContDiffAt ℝ ∞ h t) ∧ h t0 = h0 ∧ deriv h t0 = h1 ∧ Rings q (Ioo (t0 - r) (t0 + r)) a h) ∧
  ∀ (T : Set ℝ) (a h : ℝ → ℝ) (q : Space) (t0 t1 : ℝ), IsOpen T → (∀ t ∈ T, ContDiffAt ℝ ∞ a t) → (∀ t ∈ T, 0 < a t) → (∀ t ∈ T, 0 ≤ deriv a t) → (∀ t ∈ T, ContDiffAt ℝ ∞ h t) → Rings q T a h →
    t0 ≤ t1 → Icc t0 t1 ⊆ T → deriv h t1 ^ 2 + ‖q‖ ^ 2 * h t1 ^ 2 / a t1 ^ 2 ≤ deriv h t0 ^ 2 + ‖q‖ ^ 2 * h t0 ^ 2 / a t0 ^ 2

end LCC5
