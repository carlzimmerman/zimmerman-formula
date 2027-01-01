import Mathlib

/-!
# LBL1: what the fields at the place of a bit can know about the halo it belongs to, and what they can not

2026-12-31. Goes with `RESULT.md` in this folder. The rule in question is "held by the galaxy" of
`closure_2026_12_29/LTF1_the_final_check/RULES.md`: a sum over everything that the galaxy holds.

What Lean certifies here: the statements below, about the rules as written. It can not say that the
rules are true of nature. The rules are INPUT, set by hand.

LBL1; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
-/

namespace LBL1

noncomputable section

/-! ## 1. "Held by the whole" is no function of the fields at the place -/

/-- A round halo, seen by a bit at radius `x`. `N`: calm charge of the halo's kind, inside `x`.
`M`: all else that the halo holds (stars, broken charge), here a shell at radius `S` outside `x`.
`O`: charge and stars in the same shell that belong to others. -/
structure Halo where
  N : ℝ
  x : ℝ
  S : ℝ
  M : ℝ
  O : ℝ
  N_pos : 0 < N
  x_pos : 0 < x
  x_lt : x < S
  M_nonneg : 0 ≤ M
  O_nonneg : 0 ≤ O

/-- `P`: the climb out of the kind's own calm charge. It is a field at the place. -/
def own (G : ℝ) (b : Halo) : ℝ := G * b.N / b.x

/-- The pull of the kind's own calm charge at the place. -/
def pull (G : ℝ) (b : Halo) : ℝ := G * b.N / b.x ^ 2

/-- The climb out of everything there is, whoever it belongs to: gravity's own field at the place.
(Its pull there is `pull`, since a shell does not pull inside itself.) -/
def total (G : ℝ) (b : Halo) : ℝ := G * b.N / b.x + G * (b.M + b.O) / b.S

/-- The climb out of all that the halo holds, the sum of RULES.md. -/
def whole (G : ℝ) (b : Halo) : ℝ := G * b.N / b.x + G * b.M / b.S

/-- RULES.md: held by the halo. `H` is the bit's own height, `u` its speed against the middle. -/
def Held (G : ℝ) (b : Halo) (H u : ℝ) : Prop := u ^ 2 / 2 + H < whole G b

/-- The local rule: held, by what the fields at the place say. -/
def HeldHere (G : ℝ) (b : Halo) (H u : ℝ) : Prop := u ^ 2 / 2 + H < own G b

/-- Whatever the height is as a function of the kind's own charge: no test that is given the radius,
the climb out of the kind's calm charge, its pull, its height, the whole field of gravity and the
bit's speed answers RULES.md's question in every halo. Two halos differ only in whom a shell farther
out belongs to, and in nothing at the place. -/
theorem held_is_no_function_of_the_fields {G : ℝ} (hG : 0 < G) (h : ℝ → ℝ → ℝ) :
    ¬ ∃ f : ℝ → ℝ → ℝ → ℝ → ℝ → ℝ → Prop, ∀ (b : Halo) (u : ℝ),
      Held G b (h b.N b.x) u ↔ f b.x (own G b) (pull G b) (h b.N b.x) (total G b) u := by
  rintro ⟨f, hf⟩
  set H := h 1 1 with hH
  set e := max (G - H) 0 with he
  have he0 : 0 ≤ e := le_max_right _ _
  have he1 : G - H ≤ e := le_max_left _ _
  set K := 2 * (H + e - G + 1) / G with hK
  have hM : 0 ≤ K := div_nonneg (by linarith) hG.le
  let b1 : Halo := ⟨1, 1, 2, 0, K, one_pos, one_pos, by norm_num, le_refl 0, hM⟩
  let b2 : Halo := ⟨1, 1, 2, K, 0, one_pos, one_pos, by norm_num, hM, le_refl 0⟩
  have ht : total G b1 = total G b2 := by
    unfold total; simp only [b1, b2]; ring
  have hu : Real.sqrt (2 * e) ^ 2 = 2 * e := Real.sq_sqrt (by linarith)
  have h1 := hf b1 (Real.sqrt (2 * e))
  have h2 := hf b2 (Real.sqrt (2 * e))
  rw [ht] at h1
  have h12 : Held G b1 H (Real.sqrt (2 * e)) ↔ Held G b2 H (Real.sqrt (2 * e)) := h1.trans h2.symm
  have hn : ¬ Held G b1 H (Real.sqrt (2 * e)) := by
    unfold Held whole
    simp only [b1, hu]
    intro hc
    have : 2 * e / 2 + H < G := by simpa using hc
    linarith
  have hy : Held G b2 H (Real.sqrt (2 * e)) := by
    unfold Held whole
    simp only [b2, hu]
    have h3 : G * K / 2 = H + e - G + 1 := by
      rw [hK]; field_simp
    rw [h3]
    have h4 : G * 1 / 1 = G := by ring
    rw [h4]
    linarith
  exact hn (h12.mpr hy)

/-- One way it is safe: what the fields at the place call held is held by the whole. -/
theorem held_here_is_held {G : ℝ} (hG : 0 < G) (b : Halo) {H u : ℝ}
    (hh : HeldHere G b H u) : Held G b H u := by
  have hS : 0 < b.S := lt_trans b.x_pos b.x_lt
  have h0 : 0 ≤ G * b.M / b.S := div_nonneg (mul_nonneg hG.le b.M_nonneg) hS.le
  unfold HeldHere own at hh
  unfold Held whole
  linarith

/-- The bits on which the two disagree: those whose energy lies within the climb out of the rest. -/
theorem where_they_differ {G : ℝ} (b : Halo) (H u : ℝ) :
    (Held G b H u ∧ ¬ HeldHere G b H u) ↔
      own G b ≤ u ^ 2 / 2 + H ∧ u ^ 2 / 2 + H < own G b + G * b.M / b.S := by
  unfold Held HeldHere whole own
  constructor
  · rintro ⟨h1, h2⟩
    exact ⟨not_lt.mp h2, h1⟩
  · rintro ⟨h1, h2⟩
    exact ⟨h2, not_lt.mpr h1⟩

/-! ## 2. The frame that a field carries -/

/-- `u = L (s v) / L s`: the flow `v` weighted with a source `s`, seen through any linear law `L` of
the field (here Laplace's equation), at the place `x`. One component of the velocity. -/
def frame {X : Type*} (L : (X → ℝ) →ₗ[ℝ] (X → ℝ)) (s v : X → ℝ) (x : X) : ℝ :=
  L (fun y => s y * v y) x / L s x

/-- A change of the observer's speed by `c` changes the frame by `c`. -/
theorem frame_boost {X : Type*} (L : (X → ℝ) →ₗ[ℝ] (X → ℝ)) (s v : X → ℝ) (x : X) (c : ℝ)
    (hx : L s x ≠ 0) : frame L s (fun y => v y + c) x = frame L s v x + c := by
  have h1 : (fun y => s y * (v y + c)) = (fun y => s y * v y) + c • s := by
    funext y; simp [mul_add, mul_comm]
  unfold frame
  rw [h1, map_add, map_smul]
  simp only [Pi.add_apply, Pi.smul_apply, smul_eq_mul]
  field_simp

/-- So a bit's speed against the frame is the same for every observer. -/
theorem speed_against_the_frame {X : Type*} (L : (X → ℝ) →ₗ[ℝ] (X → ℝ)) (s v : X → ℝ) (x : X)
    (c w : ℝ) (hx : L s x ≠ 0) :
    (w + c) - frame L s (fun y => v y + c) x = w - frame L s v x := by
  rw [frame_boost L s v x c hx]; ring

/-- A halo that moves as one body carries exactly its own velocity. -/
theorem frame_of_one_body {X : Type*} (L : (X → ℝ) →ₗ[ℝ] (X → ℝ)) (s : X → ℝ) (x : X) (c : ℝ)
    (hx : L s x ≠ 0) : frame L s (fun _ => c) x = c := by
  have h1 : (fun y => s y * c) = c • s := by funext y; simp [mul_comm]
  unfold frame
  rw [h1, map_smul]
  simp only [Pi.smul_apply, smul_eq_mul]
  field_simp

/-! ## 3. Equal kinds: no rule that treats them alike can choose one -/

/-- `next` is one step of any rule for the states of the kinds. It treats them alike: kinds with
their names changed give the same states with the names changed. Then kinds that start alike stay
alike, for ever. To end with one kind, a start that differs or a throw of dice has to be put in. -/
theorem equal_kinds_stay_equal {ι S : Type*} [DecidableEq ι] (next : (ι → S) → ι → S)
    (alike : ∀ (σ : Equiv.Perm ι) (s : ι → S), next (s ∘ σ) = next s ∘ σ)
    (c : S) (t : ℕ) (i j : ι) :
    (next^[t] fun _ => c) i = (next^[t] fun _ => c) j := by
  have key : ∀ (n : ℕ) (σ : Equiv.Perm ι), (next^[n] fun _ => c) ∘ σ = next^[n] fun _ => c := by
    intro n
    induction n with
    | zero => intro σ; rfl
    | succ n ih =>
      intro σ
      rw [Function.iterate_succ_apply', ← alike σ, ih σ]
  have h := congrFun (key t (Equiv.swap i j)) j
  simpa using h

/-- Below half of the floor a kind has neither push nor wall. Charge of pull `D` shared by
`n >= 2 D / D0` equal kinds therefore has no height in any of them: the energy can not choose. -/
theorem many_kinds_have_no_height {D0 D : ℝ} {n : ℕ} (h0 : 0 < D0) (hn : 0 < n)
    (hD : 2 * D / D0 ≤ n) (push wall : ℝ → ℝ) (hp : ∀ x, x ≤ D0 → push x = 0)
    (hw : ∀ x, x ≤ D0 / 2 → wall x = 0) : push (D / n) - wall (D / n) = 0 := by
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  have h1 : 2 * D ≤ n * D0 := by
    have := (div_le_iff₀ h0).mp hD
    linarith
  have h2 : D / n ≤ D0 / 2 := by
    rw [div_le_iff₀ hn']
    linarith
  rw [hp _ (by linarith), hw _ h2, sub_zero]

/-! ## 4. Rule M: "the broken bit is too slow to climb out of the other's push"

The depth of push `y` at `x` is the climb from `x` to the edge in the whole pull: `Φ edge - Φ x`. -/

/-- Whatever starts at or outside the edge arrives with at least that much motion. So by this
condition a halo at rest takes in nothing that falls in from outside its edge. -/
theorem what_falls_in_never_settles {Φ : ℝ → ℝ} {x edge r v0 w : ℝ} (hout : Φ edge ≤ Φ r)
    (energy : w ^ 2 / 2 + Φ x = v0 ^ 2 / 2 + Φ r) : ¬ w ^ 2 / 2 < Φ edge - Φ x := by
  have := sq_nonneg v0
  intro h
  linarith

/-! ## 5. A part torn off the halo: the same kind, a wall of its own

`W`: depth of the wall of the torn-off part at the place of one of its bits (there `D` lies between `D0/2`
and `D0`). Read on spheres around the galaxy's middle the height of that bit is nil. `P`: the climb out of
the kind's own calm charge at the place. `Φ`: the climb out of all that the galaxy still holds. -/

/-- Two equal pieces of calm charge of one kind fly apart, and a bit `x` rests in the piece around `a`.
The galaxy's stars, and with them the middle from which RULES.md counts, may sit in `a` or in `b`.
`fields rho v x`: whatever fields the kind's own charge `rho` and its motion `v` make at the place of the
bit. They are the same in both cases. RULES.md (height nil, climb `Φ`) holds the bit in the first and not
in the second. So no test on those fields can agree with it in both: the place does not say which piece is
the galaxy. Not excluded: a test that also reads the field of the stars. -/
theorem which_piece_is_the_galaxy {Place Fields : Type*}
    (fields : (Place → ℝ) → (Place → ℝ) → Place → Fields) (rho v : Place → ℝ) {Φ : ℝ} {a b x : Place}
    (hΦ : 0 < Φ) (hx : v x = v a) (hb : 2 * Φ ≤ (v x - v b) ^ 2) :
    ¬ ∃ test : Fields → Prop,
      ∀ c : Place, c = a ∨ c = b → (test (fields rho v x) ↔ (v x - v c) ^ 2 / 2 < Φ) := by
  rintro ⟨test, h⟩
  have h1 : test (fields rho v x) := (h a (Or.inl rfl)).2 (by rw [hx]; simpa using hΦ)
  have h2 := (h b (Or.inr rfl)).1 h1
  linarith

/-- The conditions of `which_piece_is_the_galaxy` can be met. -/
example : ∃ (v : Bool → ℝ) (Φ : ℝ), 0 < Φ ∧ 2 * Φ ≤ (v false - v true) ^ 2 :=
  ⟨fun b => if b then 2 else 0, 1, by norm_num, by norm_num⟩

/-- As soon as the torn-off part's own wall is deeper than what is missing, there are bits that the
fields at the place hold and RULES.md does not. The one-way safety of `held_here_is_held` is for one
round body and is lost here. -/
theorem held_by_its_own_wall {P Φ W : ℝ} (hΦ : 0 ≤ Φ) (h : Φ < P + W) :
    ∃ u : ℝ, u ^ 2 / 2 + (-W) < P ∧ ¬ (u ^ 2 / 2 + 0 < Φ) := by
  refine ⟨Real.sqrt (2 * Φ), ?_, ?_⟩
  · rw [Real.sq_sqrt (by linarith)]; linarith
  · rw [Real.sq_sqrt (by linarith)]; linarith

/-- To let such a bit go for nothing makes energy, `W` for a unit of its mass: before, its motion and its
height `-W`; after, the same motion and no height. -/
theorem let_go_for_nothing_makes_energy {W : ℝ} (hW : 0 < W) (u : ℝ) :
    (u ^ 2 / 2 + 0) - (u ^ 2 / 2 + (-W)) = W ∧ 0 < W := by
  exact ⟨by ring, hW⟩

/-- With the payment of the local law the books close: two bits of speed `w` against each other have
`w ^ 2 / 4` for a unit of one bit's mass; what is left after paying `W` is what there was, height counted. -/
theorem let_go_paid {w W : ℝ} (h : 4 * W ≤ w ^ 2) :
    Real.sqrt (w ^ 2 - 4 * W) ^ 2 / 4 + 0 = w ^ 2 / 4 + (-W) := by
  rw [Real.sq_sqrt (by linarith)]; ring

end

end LBL1

#print axioms LBL1.held_is_no_function_of_the_fields
#print axioms LBL1.held_here_is_held
#print axioms LBL1.where_they_differ
#print axioms LBL1.frame_boost
#print axioms LBL1.speed_against_the_frame
#print axioms LBL1.frame_of_one_body
#print axioms LBL1.equal_kinds_stay_equal
#print axioms LBL1.many_kinds_have_no_height
#print axioms LBL1.what_falls_in_never_settles
#print axioms LBL1.which_piece_is_the_galaxy
#print axioms LBL1.held_by_its_own_wall
#print axioms LBL1.let_go_for_nothing_makes_energy
#print axioms LBL1.let_go_paid
