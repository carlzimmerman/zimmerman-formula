import LCC30_StatementRipples
/-! LCC30, a third statement file, written after the two frozen ones (DEPARTURES.md): the step from THE WHOLE ACTION to the ripples' action `softK` of T4. Nothing is proved here.
The state is any smooth one, moving or at rest: clock's rate N, shape h, helper L, potentials chi_i and Y_i = N y_i of every kind i of calm cold charge, numbers nu_i that may change in time, cold streams of matter, each with its charge of one kind.
W(h; p_0, ..., p_n), the local energy of the pulls p_i = D chi_i, reads the shape of the slice too, since lengths do. It is asked to be twice differentiable, with second slopes that have no jump, at the state's own pulls at z.
Information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled. -/
open MeasureTheory Set Filter Topology
open scoped ContDiff RealInnerProductSpace
namespace LCC30
open LCC1
open LCC2 (Event D place)
open LCC3 (Law Kind spot)
open LCC9 (grad Fine)
open LCC10 (Real3)
open LCC11 (Rip Smooth Same Scene world glass short bend)

variable {k : ℕ} {ι : Type} [Fintype ι]

/-- a state, told by places that the clock carries along (no drift). kind j: which kind of charge the matter j carries; v j: where its bits are, counted from where they were at the time of z -/
structure State (k : ℕ) (ι : Type) where
  N : Event → ℝ
  h : Event → LCC10.Shape
  L : Event → Space
  (chi Y : ι → Event → ℝ)
  nu : ι → ℝ → ℝ
  kind : Fin k → ι
  v : Fin k → Event → Space

/-- the state for LCC11's action, its one old push with a free flux out of use: gravity, clock, helper and matter -/
def State.bare (S : State k ι) : Scene k where
  N := S.N
  h := S.h
  L := S.L
  Y _ := 0
  P _ := 0
  nu _ := 0
  kap _ := 0
  mu _ := 0
  Q _ := 0
  Z _ := 0
  Xi _ := 0
  v := S.v
/-- matter without the old coupling -/
def plain (K : Fin k → Kind) (j : Fin k) : Kind := { K j with m := fun _ => 0 }

/-- THE PUSH'S PART OF THE ACTION, per coordinate volume and time: sqrt(-g) { Sum_i [ D^m chi_i (D_m y_i + y_i a_m) + nu_i y_i ] - W(h; D chi) }, a_m = D_m ln N, sqrt(-g) = N sqrt(h);
    and the coupling: the charge m of matter j (per coordinate volume, where the bit belongs) times the clock's rate and the push y of its kind, both where the bit stands -/
noncomputable def pushD (W : LCC10.Shape → (ι → Space) → ℝ) (K : Fin k → Kind) (N : Event → ℝ) (h : Event → LCC10.Shape) (chi y : ι → Event → ℝ) (nu : ι → ℝ → ℝ) (kind : Fin k → ι) (v : Fin k → Event → Space) (e : Event) : ℝ :=
  N e * √(Matrix.of (h e)).det * ((∑ i, ((∑ a : Fin 3, ∑ b : Fin 3, (Matrix.of (h e))⁻¹ a b * D a.succ (chi i) e * (D b.succ (y i) e + y i e * D b.succ (fun z => Real.log (N z)) e)) + nu i (e 0) * y i e))
      - W (h e) fun i => grad (chi i) e)
  - ∑ j, (K j).m (place e) * (N (spot (v j) e) * y (kind j) (spot (v j) e))

/-- THE WHOLE ACTION per coordinate volume and time, of the state with r times a ripple: gravity with the even clock, Lambda, helper, rest mass of matter (LCC11's action on record, its old push out of use), and the push's part. x i, u i: the ripples of chi_i and Y_i; y_i = Y_i / N -/
noncomputable def whole (w : Law) (K : Fin k → Kind) (W : LCC10.Shape → (ι → Space) → ℝ) (S : State k ι) (G : Rip k) (x u : ι → Event → ℝ) (r : ℝ) (e : Event) : ℝ :=
  LCC11.dens w (plain K) (world S.bare (quiet G) r) (fun z => S.L z + r • G.l z) e
  + pushD W K (fun z => S.N z + r * G.a z) (fun z => S.h z + r • G.s z) (fun i z => S.chi i z + r * x i z) (fun i z => (S.Y i z + r * u i z) / (S.N z + r * G.a z)) S.nu S.kind (fun j z => S.v j z + r • G.x j z) e

/-- potentials of a ripple made short: o f high where the ripple is o f long, so that their slopes are as high as the ripple itself -/
noncomputable def shortP (z : Event) (o f : ℝ) (x : ι → Event → ℝ) : ι → Event → ℝ := fun i e => o * f * x i (glass z o f e)
/-- the change of the whole action, summed over space and time, from one short ripple, r high, to another -/
noncomputable def turn (w : Law) (K : Fin k → Kind) (W : LCC10.Shape → (ι → Space) → ℝ) (S : State k ι) (z : Event) (G G' : Rip k) (x u x' u' : ι → Event → ℝ) (c : ℝ × ℝ) (r : ℝ) : ℝ :=
  ∫ e, (whole w K W S (short z c.1 c.2 G') (shortP z c.1 c.2 x') (shortP z c.1 c.2 u') r e - whole w K W S (short z c.1 c.2 G) (shortP z c.1 c.2 x) (shortP z c.1 c.2 u) r e)

/-- the state is smooth near the event z, within R of it; nothing more is asked, no equation either. At z the shape is 1 on the diagonal and the clock there shows the time; v j: the speed of matter j at z, below light's -/
structure NearK (w : Law) (K : Fin k → Kind) (S : State k ι) (z : Event) (R : ℝ) (v : Fin k → Space) : Prop where
  R0 : 0 < R
  N : ∀ e ∈ Metric.ball z R, ContDiffAt ℝ ∞ S.N e ∧ 0 < S.N e
  h : ∀ e ∈ Metric.ball z R, ContDiffAt ℝ ∞ S.h e ∧ Real3 (S.h e)
  L : ∀ e ∈ Metric.ball z R, ContDiffAt ℝ ∞ S.L e
  pots : ∀ i, ∀ e ∈ Metric.ball z R, ContDiffAt ℝ ∞ (S.chi i) e ∧ ContDiffAt ℝ ∞ (S.Y i) e
  nu : ∀ i, ∀ t ∈ Metric.ball (z 0) R, ContinuousAt (S.nu i) t
  M : ∀ j, ContinuousOn (K j).M (Metric.ball (place z) R) ∧ ContinuousOn (K j).m (Metric.ball (place z) R)
  moves : ∀ j, ∀ e ∈ Metric.ball z R, ContDiffAt ℝ ∞ (S.v j) e
  from_z : ∀ j, ∃ B, ∀ e : Event, e 0 ∈ Metric.ball (z 0) R → ‖S.v j e‖ ≤ B * |e 0 - z 0|
  speed : ∀ j, (∀ i, D 0 (fun e => S.v j e i) z = v j i) ∧ ‖v j‖ < 1
  here : S.N z = 1 ∧ S.h z = fun i j => if i = j then 1 else 0
  low : (w.par 0).D0 < 1

/-- the state's own pulls at z -/
noncomputable def pulls (S : State k ι) (z : Event) : ι → Space := fun i => grad (S.chi i) z

/-- T4s. WHERE `softK` COMES FROM: near every event z of every smooth state, for any number of kinds and any W that is twice differentiable at the state's pulls there, and at every pace at which the ripple's length goes to zero, the second order of the whole action's change between any two ripples that differ in a bounded
    piece of space-time (its part even in r, over r^2 and the ripple's volume and time) comes to the change of `softK`, with B and H the first and the second slope of W at the state's pulls -/
def T4s : Prop := ∀ (k : ℕ) (ι : Type) [Fintype ι] (w : Law) (K : Fin k → Kind) (W : LCC10.Shape → (ι → Space) → ℝ) (S : State k ι) (z : Event) (R : ℝ) (v : Fin k → Space) (o f : ℝ) (J : Set ℝ) (G G' : Rip k) (x u x' u' : ι → Event → ℝ) (C : Set Event),
  NearK w K S z R v → ContDiffAt ℝ 2 (fun q : LCC10.Shape × (ι → Space) => W q.1 q.2) (S.h z, pulls S z) → 0 ≤ o → 0 ≤ f → o * f = 0 → IsOpen J →
  Smooth J G → Smooth J G' → (∀ i, Fine J (x i) ∧ Fine J (u i) ∧ Fine J (x' i) ∧ Fine J (u' i)) → IsCompact C → C ⊆ {e | e 0 ∈ J} → Same C G G' → (∀ e, e ∉ C → ∀ i, x' i e = x i e ∧ u' i e = u i e) →
  let B := fderiv ℝ (W (S.h z)) (pulls S z)
  let H := fderiv ℝ (fderiv ℝ (W (S.h z))) (pulls S z)
  let m := fun j => (K j).M (place z)
  Tendsto (fun q : (ℝ × ℝ) × ℝ => (turn w K W S z G G' x u x' u' q.1 q.2 + turn w K W S z G G' x u x' u' q.1 (-q.2)) / (2 * (q.2 ^ 2 * (q.1.1 ^ 5 * q.1.2 ^ 4))))
    (𝓝[Ioi 0 ×ˢ Ioi 0] (o, f) ×ˢ 𝓝[≠] 0)
    (𝓝 (∫ e, (softK (w.par 0) o f B H (bend S.bare z) m v G' x' u' e - softK (w.par 0) o f B H (bend S.bare z) m v G x u e)))

end LCC30
