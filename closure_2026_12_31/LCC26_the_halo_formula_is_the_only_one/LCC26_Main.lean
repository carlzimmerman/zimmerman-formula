import LCC26_FalseVariants
import LCC26_AllFive

/-!
# LCC26: the four theorems in one place

Each statement is written out here with its demands in full, and proved in one line from the other files.
Words used: `Motion W x v` is `x' = v, v' = -grad W` at all times; `Test.says T W x v` is
`T ‖v‖ (W x) ‖grad W x‖`; `evenBall μ R` is the potential of an even ball of charge with its outside.

Lean checks mathematics, not nature: the three demands are input. LCC26; information only; adopts nothing;
moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section
open Set Matrix
open scoped Gradient ComplexOrder

/-- **T1, repaired, on real round halos.** Class in (A): even balls of charge with their outside, of any mass
and size, in space, all motions. Two repairs of the statement as it was given: (C) is asked where something
pulls and, as `W < 0` in all these halos, at depths as near to nil as one likes; and the bit at rest where
nothing pulls is left out of the conclusion. -/
theorem T1_even_balls (T : Test)
    (A : ∀ μ R : ℝ, 0 < μ → 0 < R → ∀ x v : ℝ → Space, Motion (evenBall μ R) x v →
      ∀ t t' : ℝ, T.says (evenBall μ R) (x t) (v t) ↔ T.says (evenBall μ R) (x t') (v t'))
    (B : ∀ l s W g : ℝ, 0 < l → 0 ≤ s → 0 ≤ g → (T (l * s) (l ^ 2 * W) g ↔ T s W g))
    (C1 : ∃ g, 0 < g ∧ T 0 (-1) g)
    (C2 : ∃ s, 0 < s ∧ ∀ ε, 0 < ε → ∃ W g, -ε < W ∧ W < 0 ∧ 0 < g ∧ g < ε ∧ ¬ T s W g)
    (s W g : ℝ) (hs : 0 ≤ s) (hW : W < 0) (hg : 0 ≤ g) (hlive : 0 < s ∨ 0 < g) (he : s ^ 2 / 2 + W ≠ 0) :
    T s W g ↔ s ^ 2 / 2 + W < 0 := by
  refine one_rule_even_balls (T := T) ?_ B ?_ ?_ hs hW hg hlive he
  · rintro _ ⟨μ, R, hμ, hR, rfl⟩ x v hm t t'; exact A μ R hμ hR x v hm t t'
  · obtain ⟨g, h1, h2⟩ := C1; exact ⟨g, mem_univ _, h1, h2⟩
  · obtain ⟨s, h1, H⟩ := C2
    refine ⟨s, h1, fun ε hε => ?_⟩
    obtain ⟨W, g, a1, a2, a3, a4, a5⟩ := H ε hε
    exact ⟨W, g, a1, a2, a3, a4, mem_univ _, a5⟩

/-- **T1, strongest form: one halo is enough.** `w` is the potential of ONE round halo of whatever shape
along a line through its middle, `f` its pull. (A) is asked only of bits that fall straight through the middle
of this one halo. Then the test is the rule at every pull that occurs in it. -/
theorem T1_one_halo {w f : ℝ → ℝ} (slope : ∀ r, HasDerivAt w (f r) r) (even : ∀ r, w (-r) = w r)
    (lip : ∃ K, LipschitzWith K f) (bdd : ∃ b : ℝ, ∀ r, |f r| ≤ b) (pulls : ∀ r, 0 < r → 0 < f r)
    (far : Filter.Tendsto w Filter.atTop (nhds 0)) (far_pull : Filter.Tendsto f Filter.atTop (nhds 0))
    (T : Test)
    (A : ∀ x v : ℝ → Space, Motion (fun y => w ‖y‖) x v → (∃ n : Space, ∀ t, ∃ a : ℝ, x t = a • n) →
      ∀ t t' : ℝ, T.says (fun y => w ‖y‖) (x t) (v t) ↔ T.says (fun y => w ‖y‖) (x t') (v t'))
    (B : ∀ l s W g : ℝ, 0 < l → 0 ≤ s → 0 ≤ g → (T (l * s) (l ^ 2 * W) g ↔ T s W g))
    (C1 : ∃ r, 0 < r ∧ T 0 (-1) (f r))
    (C2 : ∃ s, 0 < s ∧ ∀ ε, 0 < ε → ∃ W r, -ε < W ∧ W < 0 ∧ 0 < r ∧ f r < ε ∧ ¬ T s W (f r))
    (s W r : ℝ) (hs : 0 ≤ s) (hW : W < 0) (hr : 0 ≤ r) (hlive : 0 < s ∨ 0 < r) (he : s ^ 2 / 2 + W ≠ 0) :
    T s W (f r) ↔ s ^ 2 / 2 + W < 0 := by
  have h : Halo w f := ⟨⟨slope, even, lip, bdd⟩, pulls, far, far_pull⟩
  refine one_halo_is_enough h (T := T) ?_ B ?_ ?_ hs hW hr hlive he
  · rintro _ rfl x v hm hl t t'; exact A x v hm hl t t'
  · obtain ⟨r, h1, h2⟩ := C1; exact ⟨f r, ⟨r, h1, rfl⟩, pulls r h1, h2⟩
  · obtain ⟨s, h1, H⟩ := C2
    refine ⟨s, h1, fun ε hε => ?_⟩
    obtain ⟨W, r, a1, a2, a3, a4, a5⟩ := H ε hε
    exact ⟨W, f r, a1, a2, pulls r a3, a4, ⟨r, a3, rfl⟩, a5⟩

/-- **T1 and T2 together, in the words of the page.** Halos with gravity AND push, each that of an even ball;
depths of any sign; (B) asked only of what (A) leaves over: if some bit with the energy `e` is held, so is some
bit with the energy `l² e`. (C) as it was given, the bit at rest where something pulls. A bit with velocity `v`
at a halo with velocity `u`, climb `P` out of its gravity, height `H` of its push, that feels `σ` times the push
(`σ = 1`: a calm bit of this halo, `σ = 0`: any other), is held if and only if `|v - u|²/2 + σ H < P`. -/
theorem T1_T2_the_rule (T : Test)
    (A : ∀ μ R μ' R' : ℝ, 0 < μ → 0 < R → 0 ≤ μ' → 0 < R' → ∀ x v : ℝ → Space,
      Motion (fun y => evenBall μ R y - evenBall μ' R' y) x v → ∀ t t' : ℝ,
        T.says (fun y => evenBall μ R y - evenBall μ' R' y) (x t) (v t) ↔
        T.says (fun y => evenBall μ R y - evenBall μ' R' y) (x t') (v t'))
    (B : ∀ l e : ℝ, 0 < l → (∃ s W g, 0 ≤ s ∧ 0 < g ∧ s ^ 2 / 2 + W = e ∧ T s W g) →
      ∃ s W g, 0 ≤ s ∧ 0 < g ∧ s ^ 2 / 2 + W = l ^ 2 * e ∧ T s W g)
    (C1 : ∃ g, 0 < g ∧ T 0 (-1) g) (C2 : ∃ g, 0 ≤ g ∧ ¬ T 1 0 g)
    (v u : Space) (P H σ g : ℝ) (hg : 0 < g) (he : ‖v - u‖ ^ 2 / 2 + σ * H ≠ P) :
    T ‖v - u‖ (-P + σ * H) g ↔ ‖v - u‖ ^ 2 / 2 + σ * H < P := by
  refine the_rule_with_its_factor (T := T) (SameAlongOrbits.falls ?_) ?_ C1 C2 v u P H σ g hg he
  · rintro _ ⟨μ, R, μ', R', h1, h2, h3, h4, rfl⟩ x v hm t t'; exact A μ R μ' R' h1 h2 h3 h4 x v hm t t'
  · rintro l e hl ⟨s, W, g, h1, _, h2, h3, h4⟩
    obtain ⟨s', W', g', a1, a2, a3, a4⟩ := B l e hl ⟨s, W, g, h1, h2, h3, h4⟩
    exact ⟨s', W', g', a1, mem_univ _, a2, a3, a4⟩

/-- **What demand (A) says, exactly:** on all even balls, "yes or no by the energy `s²/2 + W` alone". -/
theorem T1_what_A_says (T : Test) :
    (∀ μ R : ℝ, 0 < μ → 0 < R → ∀ x v : ℝ → Space, Motion (evenBall μ R) x v →
      ∀ t t' : ℝ, T.says (evenBall μ R) (x t) (v t) ↔ T.says (evenBall μ R) (x t') (v t')) ↔
    ∃ τ : ℝ → Prop, ∀ s W g, 0 ≤ s → W < 0 → 0 ≤ g → (0 < s ∨ 0 < g) → (T s W g ↔ τ (s ^ 2 / 2 + W)) := by
  rw [← orbits_leave_the_energy]
  constructor
  · rintro H _ ⟨μ, R, hμ, hR, rfl⟩ x v hm t t'; exact H μ R hμ hR x v hm t t'
  · intro H μ R hμ hR x v hm t t'; exact H _ ⟨μ, R, hμ, hR, rfl⟩ x v hm t t'

/-- **T1 for a test that may also read the density `d` at the place** (as `4 π G ρ`; `density μ R x` is
`3 μ / R³` inside the ball and nil outside). Here (A) is asked of halos made of two even balls, one inside the
other. On single even balls it would not do: `a_fourth_number_breaks_it`. -/
theorem T1_with_density (T : ℝ → ℝ → ℝ → ℝ → Prop)
    (A : ∀ μ R μ' R' : ℝ, 0 < μ → 0 < R → 0 ≤ μ' → R ≤ R' → ∀ x v : ℝ → Space,
      Motion (fun y => evenBall μ R y + evenBall μ' R' y) x v → ∀ t t' : ℝ,
        (T ‖v t‖ (evenBall μ R (x t) + evenBall μ' R' (x t))
          ‖∇ (fun y => evenBall μ R y + evenBall μ' R' y) (x t)‖ (density μ R (x t) + density μ' R' (x t)) ↔
        T ‖v t'‖ (evenBall μ R (x t') + evenBall μ' R' (x t'))
          ‖∇ (fun y => evenBall μ R y + evenBall μ' R' y) (x t')‖ (density μ R (x t') + density μ' R' (x t'))))
    (B : ∀ l s W g d : ℝ, 0 < l → 0 ≤ s → 0 ≤ g → 0 ≤ d →
      (T (l * s) (l ^ 2 * W) g (d / l ^ 2) ↔ T s W g d))
    (C1 : ∃ g d, 0 < g ∧ 0 ≤ d ∧ T 0 (-1) g d)
    (C2 : ∃ s, 0 < s ∧ ∀ ε, 0 < ε → ∃ W g d, -ε < W ∧ W < 0 ∧ 0 < g ∧ 0 ≤ d ∧ ¬ T s W g d)
    (s W g d : ℝ) (hs : 0 ≤ s) (hW : W < 0) (hg : 0 < g) (hd : 0 ≤ d) (he : s ^ 2 / 2 + W ≠ 0) :
    T s W g d ↔ s ^ 2 / 2 + W < 0 :=
  one_rule_with_density (fun μ R μ' R' h1 h2 h3 h4 x v hm _ t t' => A μ R μ' R' h1 h2 h3 h4 x v hm t t')
    B C1 C2 hs hW hg hd he

/-- **T1 for a test that may also read which way the bit moves**, by the rate of work `q = v · grad W` at the
place. Here (A) is asked of wells squashed along an axis `n`, `c + (a² z² + b² ρ²)/2`. Round halos would not do:
`the_direction_breaks_it`. (C) is as it was given, where something pulls; `W` may have any sign. -/
theorem T1_with_direction (T : ℝ → ℝ → ℝ → ℝ → Prop)
    (A : ∀ c a b : ℝ, 0 < a → 0 < b → ∀ n : Space, ‖n‖ = 1 → ∀ x v : ℝ → Space, Motion (well c a b n) x v →
      ∀ t t' : ℝ,
        (T ‖v t‖ (well c a b n (x t)) ‖∇ (well c a b n) (x t)‖ (inner ℝ (v t) (∇ (well c a b n) (x t))) ↔
        T ‖v t'‖ (well c a b n (x t')) ‖∇ (well c a b n) (x t')‖ (inner ℝ (v t') (∇ (well c a b n) (x t')))))
    (B : ∀ l s W g q : ℝ, 0 < l → 0 ≤ s → 0 ≤ g → |q| ≤ s * g →
      (T (l * s) (l ^ 2 * W) g (l * q) ↔ T s W g q))
    (C1 : ∃ g, 0 < g ∧ T 0 (-1) g 0) (C2 : ∃ g q, 0 < g ∧ |q| ≤ g ∧ ¬ T 1 0 g q)
    (s W g q : ℝ) (hs : 0 ≤ s) (hg : 0 < g) (hq : |q| ≤ s * g) (he : s ^ 2 / 2 + W ≠ 0) :
    T s W g q ↔ s ^ 2 / 2 + W < 0 :=
  one_rule_with_direction (T := T) A B C1 C2 hs hg hq he

/-- **T1 for a test that reads five numbers at the place:** speed, depth, pull, the rate of work
`q = v · grad W`, which tells the way the bit moves, and the density `d` (as `4 π G ρ`). (A) is asked of all even
balls with their outside, and of all steady fields `c + (k1 x1² + k2 x2² + k3 x3²)/2` with a density that is not
negative. So nothing among these five numbers can help a test to be another one. -/
theorem T1_all_five (T : ℝ → ℝ → ℝ → ℝ → ℝ → Prop)
    (A1 : ∀ μ R : ℝ, 0 < μ → 0 < R → ∀ x v : ℝ → Space, Motion (evenBall μ R) x v → ∀ t t' : ℝ,
      (T ‖v t‖ (evenBall μ R (x t)) ‖∇ (evenBall μ R) (x t)‖ (inner ℝ (v t) (∇ (evenBall μ R) (x t)))
          (density μ R (x t)) ↔
        T ‖v t'‖ (evenBall μ R (x t')) ‖∇ (evenBall μ R) (x t')‖ (inner ℝ (v t') (∇ (evenBall μ R) (x t')))
          (density μ R (x t'))))
    (A2 : ∀ c k1 k2 k3 : ℝ, 0 ≤ k1 + k2 + k3 → ∀ n1 n2 n3 : Space, ‖n1‖ = 1 → ‖n2‖ = 1 → ‖n3‖ = 1 →
      inner ℝ n1 n2 = 0 → inner ℝ n1 n3 = 0 → inner ℝ n2 n3 = 0 → ∀ x v : ℝ → Space,
      Motion (curved c k1 k2 k3 n1 n2 n3) x v → ∀ t t' : ℝ,
        (T ‖v t‖ (curved c k1 k2 k3 n1 n2 n3 (x t)) ‖∇ (curved c k1 k2 k3 n1 n2 n3) (x t)‖
            (inner ℝ (v t) (∇ (curved c k1 k2 k3 n1 n2 n3) (x t))) (k1 + k2 + k3) ↔
          T ‖v t'‖ (curved c k1 k2 k3 n1 n2 n3 (x t')) ‖∇ (curved c k1 k2 k3 n1 n2 n3) (x t')‖
            (inner ℝ (v t') (∇ (curved c k1 k2 k3 n1 n2 n3) (x t'))) (k1 + k2 + k3)))
    (B : ∀ l s W g q d : ℝ, 0 < l → 0 ≤ s → 0 ≤ g → |q| ≤ s * g → 0 ≤ d →
      (T (l * s) (l ^ 2 * W) g (l * q) (d / l ^ 2) ↔ T s W g q d))
    (C1 : ∃ g d, 0 < g ∧ 0 ≤ d ∧ T 0 (-1) g 0 d)
    (C2 : ∃ g q d, 0 < g ∧ |q| ≤ g ∧ 0 ≤ d ∧ ¬ T 1 0 g q d)
    (s W g q d : ℝ) (hs : 0 ≤ s) (hg : 0 < g) (hq : |q| ≤ s * g) (hd : 0 ≤ d) (he : s ^ 2 / 2 + W ≠ 0) :
    T s W g q d ↔ s ^ 2 / 2 + W < 0 :=
  one_rule_for_five (T := T) ⟨A1, A2⟩ B C1 C2 hs hg hq hd he

/-- **T2: the two kept energies.** Any `P` and `H` with slopes in space, round or not, and a halo in steady
motion. (`the_two_kept_energies` has it in every space with an inner product, `halo_energy_rate` adds the
work of all other pulls.) -/
theorem T2_kept (P H : Space → ℝ) (hP : Differentiable ℝ P) (hH : Differentiable ℝ H) (u : Space)
    (x v : ℝ → Space) (hx : ∀ t, HasDerivAt x (v t) t) :
    ((∀ t, HasDerivAt v (∇ P (x t - t • u)) t) → ∀ t t',
      ‖v t - u‖ ^ 2 / 2 - P (x t - t • u) = ‖v t' - u‖ ^ 2 / 2 - P (x t' - t' • u)) ∧
    ((∀ t, HasDerivAt v (∇ P (x t - t • u) - ∇ H (x t - t • u)) t) → ∀ t t',
      ‖v t - u‖ ^ 2 / 2 - P (x t - t • u) + H (x t - t • u) =
        ‖v t' - u‖ ^ 2 / 2 - P (x t' - t' • u) + H (x t' - t' • u)) :=
  the_two_kept_energies hP hH u hx

section colours
variable {K S B : Type*} [Fintype K] [DecidableEq K] [Fintype S] [DecidableEq S] [Fintype B]

/-- **T3, first part.** `Q = Σ m z z†` over all bits is the same at all times. -/
theorem T3_kept (η : ℝ) (hη : η ≠ 0) (m : B → ℝ) (site : ℝ → B → S) (E : ℝ → (S → Matrix K K ℂ) → ℝ)
    (hE : ∀ t, AllColoursAlike (E t)) (z : ℝ → B → K → ℂ) (h : Turning η m site E z) (t t' : ℝ) :
    ∑ b, m b • vecMulVec (z t b) (star (z t b)) = ∑ b, m b • vecMulVec (z t' b) (star (z t' b)) :=
  total_kept hη hE h t t'

/-- **T3, second part.** Two halos of colours `a`, `b` at right angles and masses above nil: at no time do all
bits share one colour. -/
theorem T3_never_one (η : ℝ) (hη : η ≠ 0) (m : B → ℝ) (site : ℝ → B → S) (E : ℝ → (S → Matrix K K ℂ) → ℝ)
    (hE : ∀ t, AllColoursAlike (E t)) (z : ℝ → B → K → ℂ) (h : Turning η m site E z) (t0 M1 M2 : ℝ)
    (a b : K → ℂ) (ha : star a ⬝ᵥ a = 1) (hb : star b ⬝ᵥ b = 1) (hab : star a ⬝ᵥ b = 0) (hM1 : 0 < M1)
    (hM2 : 0 < M2) (h0 : ∑ b, m b • vecMulVec (z t0 b) (star (z t0 b)) =
      M1 • vecMulVec a (star a) + M2 • vecMulVec b (star b)) (t : ℝ) :
    ¬ ∃ c : K → ℂ, ∀ b, ∃ l : ℂ, z t b = l • c :=
  two_halos_never_one hη hE h ha hb hab hM1 hM2 h0 t

omit [DecidableEq K] in
/-- **T3, third part: one halo never splits.** -/
theorem T3_no_split {ι : Type*} [Fintype ι] (N : ι → Matrix K K ℂ) (hN : ∀ i, (N i).PosSemidef) (M : ℝ)
    (a : K → ℂ) (ha : star a ⬝ᵥ a = 1) (h : ∑ i, N i = M • vecMulVec a (star a)) (i : ι) :
    ∃ l : ℝ, 0 ≤ l ∧ N i = l • vecMulVec a (star a) :=
  one_colour_cannot_split hN ha h i

end colours

/-- **T4.** Two bits of equal mass, heights both below nil, fluids that move against each other. After a touch
they are `a` and `b`; `v1`, `v2` are the velocities then. Only three ends are allowed: nothing, an exchange of
places, or both break, and that only if `w²/4` pays for both heights. -/
theorem T4_touch {V : Type*} [NormedAddCommGroup V] [InnerProductSpace ℝ V] (uj uk : V) (Hj Hk : ℝ)
    (hw : uj - uk ≠ 0) (hj : Hj < 0) (hk : Hk < 0) (a b : After) :
    (∃ v1 v2 : V, a.moves uj uk v1 ∧ b.moves uj uk v2 ∧ v1 + v2 = uj + uk ∧
      ‖v1‖ ^ 2 / 2 + a.height Hj Hk + (‖v2‖ ^ 2 / 2 + b.height Hj Hk) ≤
        ‖uj‖ ^ 2 / 2 + Hj + (‖uk‖ ^ 2 / 2 + Hk)) ↔
    (a = .inJ ∧ b = .inK) ∨ (a = .inK ∧ b = .inJ) ∨
      (a = .broken ∧ b = .broken ∧ -(Hj + Hk) ≤ ‖uj - uk‖ ^ 2 / 4) :=
  touch_negative_heights hw hj hk a b

end
end LCC26
