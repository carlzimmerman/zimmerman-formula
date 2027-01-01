import LCC29_FalseVariants

/-!
# LCC29: the theorems in one place

Each statement is written out here with its demands, and proved in a few lines from the other files. Words used:

* `Piece`: round, middle `c`, `M r` the mass inside `r`, edge `R`, bounded density. `Body`: a finite list of
  star pieces and a finite list of calm pieces. `b.pull G x`: the sum of `-G M(|x - c|) (x - c) / |x - c|³` over
  all of them. `massOf`: all the mass of a list. `inside L r`: the sum of `M r` over the list.
* `IsWay F x g`: `g 0 = x` and `g' t = F (g t)` for all `t ≥ 0`.
* `LeadsTo F x s R`: from some time on the way down from `x` is within `R` of `s`, for ever.
  `ComesTo F x K`: at some time it is in `K`.
* `IsMark F K μ lam`: `lam = 1` on `K`; along every way down, until it reaches `K`, `d/dt lam = μ lam`, without a
  jump up to the moment of arrival. `mark F K μ x`: `exp (-μ T)`, `T` the time of arrival, or nil.

Lean checks mathematics, not nature. Information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC29
noncomputable section
open Set Filter Topology Metric
open scoped Gradient

/-- **T0.** In every body, from every place, there is a curve that goes with the pull at all times `t ≥ 0`; every
other such curve is the same one; and along it the potential does not rise. -/
theorem T0_one_way_down (b : Body) {G : ℝ} (hG : 0 ≤ G) (x : Space) :
    ∃ g : ℝ → Space, (g 0 = x ∧ ∀ t, 0 ≤ t → HasDerivWithinAt g (b.pull G (g t)) (Ici 0) t) ∧
      (∀ g' : ℝ → Space, g' 0 = x → (∀ t, 0 ≤ t → HasDerivWithinAt g' (b.pull G (g' t)) (Ici 0) t) →
        ∀ t, 0 ≤ t → g' t = g t) ∧
      AntitoneOn (fun t => b.pot G (g t)) (Ici 0) := by
  obtain ⟨g, h1, h2, h3⟩ := b.one_way_down hG x
  exact ⟨g, ⟨h1.start, h1.down⟩, fun g' a b' => h2 g' ⟨a, b'⟩, h3⟩

/-- The pull is the downward slope of the potential, at every place. -/
theorem T0_potential (b : Body) {G : ℝ} (hG : 0 ≤ G) (x : Space) :
    HasGradientAt (b.pot G) (-(b.pull G x)) x := b.pot_slope hG x

/-! ## T1. A halo round its stars leads down to them -/

/-- **T1 (a).** All pieces about one `s`, some star mass inside every `r > 0`, however little: every way down
tends to `s`. -/
theorem T1_a_round {G : ℝ} (hG : 0 < G) (b : Body) {s : Space} (stars : ∀ p ∈ b.stars, p.c = s)
    (calm : ∀ p ∈ b.calm, p.c = s) (few : ∀ r, 0 < r → ∃ p ∈ b.stars, 0 < p.M r) (x : Space) (g : ℝ → Space)
    (hg : IsWay (b.pull G) x g) : Tendsto g atTop (𝓝 s) :=
  halo_tends_to_its_stars hG b stars few (fun p hp => about_is_hollow (calm p hp)) hg

/-- **T1 (b).** Stars about `s` with some mass inside `R`, however little. Each calm piece is round about some
place in the star ball, `s` or another; or it is hollow and the stars sit in the hollow. Every way down leads to
the stars. -/
theorem T1_b_leads {G : ℝ} (hG : 0 < G) (b : Body) {s : Space} {R : ℝ} (hR : 0 < R)
    (stars : ∀ p ∈ b.stars, p.c = s) (few : ∃ p ∈ b.stars, 0 < p.M R)
    (calm : ∀ p ∈ b.calm, ‖p.c - s‖ ≤ R ∨ p.M ‖s - p.c‖ = 0) (x : Space) : LeadsTo (b.pull G) x s R :=
  halo_leads_to_its_stars hG b hR stars few calm x

/-- **T1 (c), robust.** Stars about `s`. The calm charge lies as it likes. At every place at `R` or farther from
`s` the outward part of its pull, times the distance, is less than the stars' pull times the distance. Every way
down leads to the stars. -/
theorem T1_c_robust {G : ℝ} (hG : 0 ≤ G) (b : Body) {s : Space} {R : ℝ} (hR : 0 ≤ R)
    (stars : ∀ p ∈ b.stars, p.c = s)
    (weaker : ∀ y, R ≤ ‖y - s‖ →
      inner ℝ (pullOf G b.calm y) (y - s) < ‖pullOf G b.stars y‖ * ‖y - s‖) (x : Space) :
    LeadsTo (b.pull G) x s R := leads_to_the_stars hG b hR stars weaker x

/-! ## T2. A torn-off part has a foot of its own -/

/-- **T2 (a).** Stars and near calm pieces within `a` of `s`, mass `M1`; torn-off calm pieces within `b` of `p`,
mass `M2`, in any arrangement; `d = |p - s|`. If `M1 (ρ + b)³ < M2 (ρ - b) (d - ρ - a)²` for some `ρ ≥ b` with
`ρ + a < d`, a way down that starts within `ρ` of `p` stays there for ever, and never comes within `a` of `s`. -/
theorem T2_a_own_foot {G : ℝ} (hG : 0 < G) {stars near torn : List Piece} {s p : Space} {a b ρ : ℝ}
    (galaxy : ∀ q ∈ stars ++ near, ‖q.c - s‖ + q.R ≤ a) (part : ∀ q ∈ torn, ‖q.c - p‖ + q.R ≤ b)
    (hb : 0 < b) (hρ : b ≤ ρ) (apart : ρ + a < ‖p - s‖)
    (bar : massOf (stars ++ near) * (ρ + b) ^ 3 < massOf torn * (ρ - b) * (‖p - s‖ - ρ - a) ^ 2)
    (x : Space) (hx : ‖x - p‖ ≤ ρ) :
    (∀ g, IsWay ((Body.mk stars (near ++ torn)).pull G) x g →
      ∀ t, 0 ≤ t → ‖g t - p‖ ≤ ρ ∧ a < ‖g t - s‖) ∧
    ¬ LeadsTo ((Body.mk stars (near ++ torn)).pull G) x s a := by
  have part' : ∀ q ∈ torn, ‖q.c - p‖ ≤ b ∧ ‖q.c - p‖ + q.R ≤ ρ := fun q hq => by
    have h1 := part q hq; have h2 := q.edge_pos; exact ⟨by linarith, by linarith⟩
  exact ⟨fun g hg t ht => foot_of_its_own hG galaxy part' hb.le hρ (by linarith) apart bar hx hg ht,
    foot_of_its_own_not_the_stars hG galaxy part' hb.le hρ (by linarith) apart bar hx⟩

/-- **T2 (b).** One round torn-off piece `q` about `p = q.c`: `M1 ρ² < M2 (d - ρ - a)²` for some `ρ` at its edge or
farther out is enough. -/
theorem T2_b_round_piece {G : ℝ} (hG : 0 < G) {stars near : List Piece} {q : Piece} {s : Space} {a ρ : ℝ}
    (galaxy : ∀ q ∈ stars ++ near, ‖q.c - s‖ + q.R ≤ a) (hρ : q.R ≤ ρ) (apart : ρ + a < ‖q.c - s‖)
    (bar : massOf (stars ++ near) * ρ ^ 2 < q.mass * (‖q.c - s‖ - ρ - a) ^ 2)
    (x : Space) (hx : ‖x - q.c‖ ≤ ρ) (g : ℝ → Space)
    (hg : IsWay ((Body.mk stars (near ++ [q])).pull G) x g) (t : ℝ) (ht : 0 ≤ t) :
    ‖g t - q.c‖ ≤ ρ ∧ a < ‖g t - s‖ := foot_of_a_round_piece hG galaxy hρ apart bar hx hg ht

/-- **T2 (c), from the potentials**, as handed over: `M1 (1/(d-ρ-a) - 1/(d+b+a)) < M2 (1/b - 1/ρ)`, `b` the edge of
the piece. -/
theorem T2_c_potentials {G : ℝ} (hG : 0 < G) {stars near : List Piece} {q : Piece} {s : Space} {a ρ : ℝ}
    (ha : 0 ≤ a) (galaxy : ∀ q ∈ stars ++ near, ‖q.c - s‖ + q.R ≤ a) (hρ : q.R ≤ ρ)
    (apart : ρ + a < ‖q.c - s‖)
    (bar : massOf (stars ++ near) * (1 / (‖q.c - s‖ - ρ - a) - 1 / (‖q.c - s‖ + q.R + a)) <
      q.mass * (1 / q.R - 1 / ρ))
    (x : Space) (hx : ‖x - q.c‖ ≤ q.R) (g : ℝ → Space)
    (hg : IsWay ((Body.mk stars (near ++ [q])).pull G) x g) (t : ℝ) (ht : 0 ≤ t) :
    ‖g t - q.c‖ ≤ ρ ∧ a < ‖g t - s‖ := foot_from_the_potentials hG ha galaxy hρ apart bar hx hg ht

/-- **T2 (d), with numbers.** The torn-off part lies within `b` of `p`, ten times farther from the stars than it is
wide (`2 b`); all else lies within half the way. (i) Any arrangement, at least half as heavy as all else: what
starts within its width stays there. (ii) One round piece, at least an eightieth as heavy as all else: what starts
in it never leaves it. -/
theorem T2_d_numbers {G : ℝ} (hG : 0 < G) {stars near : List Piece} {s : Space} {a : ℝ}
    (galaxy : ∀ q ∈ stars ++ near, ‖q.c - s‖ + q.R ≤ a) :
    (∀ (torn : List Piece) (p : Space) (b : ℝ), 0 < b → (∀ q ∈ torn, ‖q.c - p‖ + q.R ≤ b) →
      10 * (2 * b) ≤ ‖p - s‖ → a ≤ ‖p - s‖ / 2 → 0 < massOf torn →
      massOf (stars ++ near) ≤ 2 * massOf torn → ∀ x, ‖x - p‖ ≤ 2 * b →
      ∀ g, IsWay ((Body.mk stars (near ++ torn)).pull G) x g →
        ∀ t, 0 ≤ t → ‖g t - p‖ ≤ 2 * b ∧ a < ‖g t - s‖) ∧
    (∀ q : Piece, 10 * (2 * q.R) ≤ ‖q.c - s‖ → a ≤ ‖q.c - s‖ / 2 → 0 < q.mass →
      massOf (stars ++ near) ≤ 80 * q.mass → ∀ x, ‖x - q.c‖ ≤ q.R →
      ∀ g, IsWay ((Body.mk stars (near ++ [q])).pull G) x g →
        ∀ t, 0 ≤ t → ‖g t - q.c‖ ≤ q.R ∧ a < ‖g t - s‖) :=
  ⟨fun _ _ _ hb part ten half_way heavy half _ hx _ hg _ ht =>
      foot_with_numbers hG hb galaxy part ten half_way heavy half hx hg ht,
    fun _ ten half_way heavy eightieth _ hx _ hg _ ht =>
      foot_of_a_round_piece_with_numbers hG galaxy ten half_way heavy eightieth hx hg ht⟩

/-- **T2 (e), the barrier in general.** In any body: whoever starts inside a sphere at a potential below all its
values on that sphere stays inside. -/
theorem T2_e_barrier (b : Body) {G : ℝ} (hG : 0 ≤ G) {x p : Space} {ρ : ℝ} (h0 : ‖x - p‖ < ρ)
    (low : ∀ y, ‖y - p‖ = ρ → b.pot G x < b.pot G y) (g : ℝ → Space) (hg : IsWay (b.pull G) x g) (t : ℝ)
    (ht : 0 ≤ t) : ‖g t - p‖ < ρ := hg.barrier (b.pot_slope hG) h0 low ht

/-- **T2 (e), for a part of any shape**, a long tail too. `U` is any region that leaves the stars out. Whoever starts
in `U` at a potential below all its values on the border of `U` never leaves `U`, and is not led to the stars. So a
part with a wall of its own, and no stars behind it, is let go by the rule. -/
theorem T2_e_any_shape (b : Body) {G : ℝ} (hG : 0 ≤ G) {x s : Space} {R : ℝ} {U : Set Space} (hx : x ∈ U)
    (wall : ∀ y ∈ frontier U, b.pot G x < b.pot G y) (outside : ∀ y ∈ U, R < ‖y - s‖) :
    (∀ g, IsWay (b.pull G) x g → ∀ t, 0 ≤ t → g t ∈ U) ∧ ¬ LeadsTo (b.pull G) x s R :=
  ⟨fun _ hg _ ht => hg.barrier_any_shape (b.pot_slope hG) hx wall ht, wall_of_its_own b hG hx wall outside⟩

/-- **T2 (f), a galaxy round about its stars, its halo reaching as far as it likes**, past the torn-off part too.
Only its mass inside `d + ρ` counts: `M1(< d + ρ) (ρ + b)³ < M2 (ρ - b) (d - ρ)²`. -/
theorem T2_f_round_galaxy {G : ℝ} (hG : 0 < G) {stars near torn : List Piece} {s p : Space} {b ρ : ℝ}
    (round : ∀ q ∈ stars ++ near, q.c = s) (part : ∀ q ∈ torn, ‖q.c - p‖ + q.R ≤ b) (hb : 0 < b) (hρ : b ≤ ρ)
    (apart : ρ < ‖p - s‖)
    (bar : inside (stars ++ near) (‖p - s‖ + ρ) * (ρ + b) ^ 3 < massOf torn * (ρ - b) * (‖p - s‖ - ρ) ^ 2)
    (x : Space) (hx : ‖x - p‖ ≤ ρ) (g : ℝ → Space) (hg : IsWay ((Body.mk stars (near ++ torn)).pull G) x g)
    (t : ℝ) (ht : 0 ≤ t) : ‖g t - p‖ ≤ ρ ∧ ‖p - s‖ - ρ ≤ ‖g t - s‖ :=
  foot_beside_a_round_galaxy hG round (fun q hq => by
    have h1 := part q hq; have h2 := q.edge_pos; exact ⟨by linarith, by linarith⟩)
    hb.le hρ (by linarith) apart bar hx hg ht

/-- **T2 (g), both sides of the demand.** A galaxy round about its stars; beside it an even ball of calm charge, mass
`m`, edge `b`, at the distance `d`. (i) If `m d² < M1(< R) b²`, it has no foot: from every place, its own middle too,
the way down leads to the stars. (ii) If `M1(< d + b) b² < m (d - b)²`, it has one: what starts in it never leaves
it. -/
theorem T2_g_both_sides {G : ℝ} (hG : 0 < G) {stars near : List Piece} {s c : Space} {m b R : ℝ} (hm : 0 ≤ m)
    (hb : 0 < b) (hR : 0 < R) (round : ∀ q ∈ stars ++ near, q.c = s) :
    (m * ‖c - s‖ ^ 2 < inside (stars ++ near) R * b ^ 2 → ∀ x,
      LeadsTo ((Body.mk stars (near ++ [evenBall c m b hm hb])).pull G) x s R) ∧
    (b < ‖c - s‖ → inside (stars ++ near) (‖c - s‖ + b) * b ^ 2 < m * (‖c - s‖ - b) ^ 2 → ∀ x, ‖x - c‖ ≤ b →
      ∀ g, IsWay ((Body.mk stars (near ++ [evenBall c m b hm hb])).pull G) x g →
        ∀ t, 0 ≤ t → ‖g t - c‖ ≤ b ∧ ‖c - s‖ - b ≤ ‖g t - s‖) := by
  refine ⟨too_light_for_a_foot hG hm hb hR round, fun apart bar x hx g hg t ht => ?_⟩
  refine foot_beside_a_round_galaxy hG (e := 0) round (fun q hq => ?_) (le_refl 0) hb.le hb apart ?_ hx hg ht
  · obtain rfl := List.mem_singleton.1 hq
    show ‖c - c‖ ≤ 0 ∧ ‖c - c‖ + b ≤ b
    rw [sub_self, norm_zero]; exact ⟨le_refl 0, by linarith⟩
  · have h1 : massOf [evenBall c m b hm hb] = m := by simp
    rw [h1, add_zero, sub_zero]
    have := mul_lt_mul_of_pos_right bar hb
    linarith [show inside (stars ++ near) (‖c - s‖ + b) * b ^ 3 =
        inside (stars ++ near) (‖c - s‖ + b) * b ^ 2 * b by ring,
      show m * b * (‖c - s‖ - b) ^ 2 = m * (‖c - s‖ - b) ^ 2 * b by ring]

/-- **T2 (h), the halo that stays.** A galaxy round about its stars, and a torn-off part, mass `M2`, within `b` of `p`, in
any arrangement; `d = |p - s|`. (i) If `M2 r₁² < M1(< R) (d - r₁ - b)²`, then from every place within `r₁` of the stars
the way down still leads to them. (ii) More exactly: as far out as the galaxy pulls harder than the torn-off part can,
`M2 / (d - r₁ - b)² + κ ≤ M1(< r) / r²` for `R ≤ r ≤ r₁`, `κ > 0`. -/
theorem T2_h_the_halo_that_stays {G : ℝ} (hG : 0 < G) {stars near torn : List Piece} {s p : Space} {b R r₁ : ℝ}
    (round : ∀ q ∈ stars ++ near, q.c = s) (part : ∀ q ∈ torn, ‖q.c - p‖ + q.R ≤ b) (hR : 0 < R) (hr : R ≤ r₁)
    (apart : r₁ + b < ‖p - s‖) :
    (massOf torn * r₁ ^ 2 < inside (stars ++ near) R * (‖p - s‖ - r₁ - b) ^ 2 →
      ∀ x, ‖x - s‖ ≤ r₁ → LeadsTo ((Body.mk stars (near ++ torn)).pull G) x s R) ∧
    ∀ κ, 0 < κ → (∀ r, R ≤ r → r ≤ r₁ →
        massOf torn / (‖p - s‖ - r₁ - b) ^ 2 + κ ≤ inside (stars ++ near) r / r ^ 2) →
      ∀ x, ‖x - s‖ ≤ r₁ → LeadsTo ((Body.mk stars (near ++ torn)).pull G) x s R :=
  ⟨fun h _ hx => halo_that_stays_plain hG round part hR hr apart h hx,
    fun _ hκ h _ hx => halo_that_stays hG round part hR hr hκ apart h hx⟩

/-! ## T3. One foot only -/

/-- **T3.** No way down leads to two star balls that lie apart. -/
theorem T3_one_foot (b : Body) {G : ℝ} (hG : 0 ≤ G) {x s s' : Space} {R R' : ℝ} (apart : R + R' < ‖s - s'‖) :
    ¬ (LeadsTo (b.pull G) x s R ∧ LeadsTo (b.pull G) x s' R') := one_foot_only (b.tame hG) apart

/-! ## T4. No test near the bit can replace it -/

/-- **T4, the two bodies.** The same stars in both: one piece about `s` with mass inside `R`. Outside radius 5 the
pulls and the potentials of the calm charge are the same functions. So they are in every ball `B(x, r)` with
`|x| ≥ 5 + r`, whatever `r`. In the first body the way down from every place leads to the stars, in the second
from none. -/
theorem T4_two_bodies {G : ℝ} (hG : 0 < G) :
    ∃ (b b' : Body) (s : Space) (R : ℝ), b.stars = b'.stars ∧ (∀ p ∈ b.stars, p.c = s ∧ 0 < p.M R) ∧
      (∀ r x, 5 + r ≤ ‖x‖ → ∀ y ∈ ball x r, pullOf G b.stars y = pullOf G b'.stars y ∧
        potOf G b.stars y = potOf G b'.stars y ∧ pullOf G b.calm y = pullOf G b'.calm y ∧
        potOf G b.calm y = potOf G b'.calm y) ∧
      (∀ x, LeadsTo (b.pull G) x s R) ∧ ∀ x, ¬ LeadsTo (b'.pull G) x s R := by
  obtain ⟨_, same, yes, no⟩ := two_bodies hG
  refine ⟨wideBody, smallBody, (2 : ℝ) • e1, 1, rfl, fun p hp => ?_, fun r x hx y hy => ?_, yes, no⟩
  · obtain rfl : p = someStars := by simpa [wideBody] using hp
    refine ⟨rfl, ?_⟩
    show (0 : ℝ) < 1 * (min 1 1 / 1) ^ 3; norm_num
  · have h := same y (ball_outside hx hy)
    exact ⟨rfl, rfl, h.1.symm, h.2.symm⟩

/-- **T4, as a theorem on tests.** A test is given all stars in full, the star ball `(s, R)`, the place `x`, and the
pull and the potential of the calm charge in the whole ball `B(x, r)`. For no `r` is there one that says for every
body whether the way down from `x` leads to the stars. -/
theorem T4_no_test_nearby {G : ℝ} (hG : 0 < G) (r : ℝ) :
    ¬ ∃ test : List Piece → Space → ℝ → (x : Space) → (ball x r → Space) → (ball x r → ℝ) → Prop,
      ∀ (b : Body) (s : Space) (R : ℝ) (x : Space),
        test b.stars s R x (fun y => pullOf G b.calm y) (fun y => potOf G b.calm y) ↔
          LeadsTo (b.pull G) x s R := no_test_nearby hG r

/-- **Nor does memory help**: the test may also be given these fields at every time. -/
theorem T4_no_test_with_memory {G : ℝ} (hG : 0 < G) (r : ℝ) :
    ¬ ∃ test : List Piece → Space → ℝ → (x : Space) → (ℝ → ball x r → Space) → (ℝ → ball x r → ℝ) → Prop,
      ∀ (b : Body) (s : Space) (R : ℝ) (x : Space),
        test b.stars s R x (fun _ y => pullOf G b.calm y) (fun _ y => potOf G b.calm y) ↔
          LeadsTo (b.pull G) x s R := no_test_nearby_with_memory hG r

/-- **T4, alike everywhere but in one ball between the bit and the stars.** For every `r` there are two bodies with the
same stars, and a place `x`. Outside a ball `(c, ρ)` the pulls and the potentials of the calm charge are the same
functions; the bit and the middle of the stars both lie farther than `r` from that ball. In the first body the way down
from `x` leads to the stars, in the second it does not. -/
theorem T4_alike_but_for_one_ball {G : ℝ} (hG : 0 < G) (r : ℝ) :
    ∃ (b b' : Body) (s x c : Space) (R ρ : ℝ), b.stars = b'.stars ∧ (∀ p ∈ b.stars, p.c = s ∧ 0 < p.M R) ∧
      ρ + r < ‖x - c‖ ∧ ρ + r < ‖s - c‖ ∧
      (∀ y, ρ ≤ ‖y - c‖ → pullOf G b.calm y = pullOf G b'.calm y ∧ potOf G b.calm y = potOf G b'.calm y) ∧
      LeadsTo (b.pull G) x s R ∧ ¬ LeadsTo (b'.pull G) x s R := alike_but_for_one_ball hG r

/-- **Nor is it enough to look round the bit and round the stars.** The test is given all stars in full, and the pull
and the potential of the calm charge within `r` of the bit and within `r` of the middle of the stars. What decides can
lie in between, on the way. -/
theorem T4_no_test_at_both_ends {G : ℝ} (hG : 0 < G) (r : ℝ) :
    ¬ ∃ test : List Piece → (s : Space) → ℝ → (x : Space) → (ball x r → Space) → (ball x r → ℝ) →
        (ball s r → Space) → (ball s r → ℝ) → Prop,
      ∀ (b : Body) (s : Space) (R : ℝ) (x : Space),
        test b.stars s R x (fun y => pullOf G b.calm y) (fun y => potOf G b.calm y)
            (fun y => pullOf G b.calm y) (fun y => potOf G b.calm y) ↔ LeadsTo (b.pull G) x s R :=
  no_test_at_both_ends hG r

/-! ## T5. One more field can carry it -/

/-- **T5 (a) to (d).** `μ > 0`; the pull of the body points inward all over the surface of the star ball `(s, R)`.
Then `mark`, that is `exp (-μ T)` with `T` the time of arrival and nil where the way never arrives, is a mark; it
lies between 0 and 1 and is continuous on all of space; every bounded mark is this one; and it is above nil at `x` if
and only if the way down from `x` leads to the stars. -/
theorem T5_the_mark (b : Body) {G μ : ℝ} (hG : 0 ≤ G) (hμ : 0 < μ) {s : Space} {R : ℝ}
    (inward : ∀ y, ‖y - s‖ = R → inner ℝ (b.pull G y) (y - s) < 0) :
    IsMark (b.pull G) (closedBall s R) μ (mark (b.pull G) (closedBall s R) μ) ∧
    (∀ x, 0 ≤ mark (b.pull G) (closedBall s R) μ x ∧ mark (b.pull G) (closedBall s R) μ x ≤ 1) ∧
    Continuous (mark (b.pull G) (closedBall s R) μ) ∧
    (∀ lam, IsMark (b.pull G) (closedBall s R) μ lam → (∃ C, ∀ x, |lam x| ≤ C) →
      lam = mark (b.pull G) (closedBall s R) μ) ∧
    ∀ x, 0 < mark (b.pull G) (closedBall s R) μ x ↔ LeadsTo (b.pull G) x s R := by
  have hT := b.tame hG
  have hK : IsClosed (closedBall s R) := isClosed_closedBall
  refine ⟨mark_isMark hT hK μ, mark_between hT hK hμ.le, mark_continuous hT hμ inward, ?_, fun x => ?_⟩
  · rintro lam h ⟨C, hC⟩; exact h.unique hT hK hμ hC
  · rw [mark_pos_iff, comes_iff_leads inward]

/-- **T5 (c) without any demand on the surface:** above nil exactly where the way down comes to the stars. -/
theorem T5_c_comes_to (b : Body) (G μ : ℝ) (s : Space) (R : ℝ) (x : Space) :
    0 < mark (b.pull G) (closedBall s R) μ x ↔ ComesTo (b.pull G) x (closedBall s R) := mark_pos_iff _ _ _ _

/-- **T5 (e), the equation.** Every bounded continuous function that is 1 in the star ball and outside it has slopes
with `μ lam = pull · grad lam` is the mark. -/
theorem T5_e_equation (b : Body) {G μ : ℝ} (hG : 0 ≤ G) (hμ : 0 < μ) {s : Space} {R C : ℝ} {lam : Space → ℝ}
    (cont : Continuous lam) (one : ∀ x, ‖x - s‖ ≤ R → lam x = 1)
    (slope : ∀ x, R < ‖x - s‖ → DifferentiableAt ℝ lam x)
    (equation : ∀ x, R < ‖x - s‖ → μ * lam x = inner ℝ (b.pull G x) (∇ lam x)) (bounded : ∀ x, |lam x| ≤ C) :
    lam = mark (b.pull G) (closedBall s R) μ := by
  have out : ∀ x, x ∉ closedBall s R → R < ‖x - s‖ := fun x hx => by
    rw [mem_closedBall_iff_norm] at hx; exact not_le.1 hx
  refine (isMark_of_equation cont (fun x hx => one x (mem_closedBall_iff_norm.1 hx))
    (fun x hx => slope x (out x hx)) fun x hx => ?_).unique (b.tame hG) isClosed_closedBall hμ bounded
  rw [equation x (out x hx), real_inner_comm, ← InnerProductSpace.toDual_apply_apply,
    ← (slope x (out x hx)).hasGradientAt.hasFDerivAt.fderiv]

/-- And where the mark has a slope, it obeys that equation. -/
theorem T5_e_back (b : Body) {G μ : ℝ} (hG : 0 ≤ G) {s : Space} {R : ℝ} {x : Space} (hx : R < ‖x - s‖)
    (slope : DifferentiableAt ℝ (mark (b.pull G) (closedBall s R) μ) x) :
    μ * mark (b.pull G) (closedBall s R) μ x =
      inner ℝ (b.pull G x) (∇ (mark (b.pull G) (closedBall s R) μ) x) := by
  rw [mark_equation (b.tame hG) isClosed_closedBall (by
    rw [mem_closedBall_iff_norm]; exact not_le.2 hx) slope, real_inner_comm,
    ← InnerProductSpace.toDual_apply_apply, ← slope.hasGradientAt.hasFDerivAt.fderiv]

/-- **The price: how much of the mark is left far out.** In a body all about `s`, with the mass `m0` inside `R`, at the
distance `r ≥ R`: at least `exp (-μ (r³ - R³) / (3 G m0))`. Round a lone star body of mass `m` and edge `R` it is
exactly that, with `m` for `m0`. -/
theorem T5_f_far_out {G μ : ℝ} (hG : 0 < G) (hμ : 0 < μ) :
    (∀ (b : Body) (s : Space) (R : ℝ), 0 < R → (∀ p ∈ b.stars ++ b.calm, p.c = s) →
      0 < inside (b.stars ++ b.calm) R → ∀ x, R ≤ ‖x - s‖ →
        Real.exp (-(μ * ((‖x - s‖ ^ 3 - R ^ 3) / (3 * (G * inside (b.stars ++ b.calm) R))))) ≤
          mark (b.pull G) (closedBall s R) μ x) ∧
    ∀ p : Piece, 0 < p.mass → ∀ x, p.R ≤ ‖x - p.c‖ →
      mark ((Body.mk [p] []).pull G) (closedBall p.c p.R) μ x =
        Real.exp (-(μ * ((‖x - p.c‖ ^ 3 - p.R ^ 3) / (3 * (G * p.mass))))) := by
  refine ⟨fun b s R hR about some_mass x hx => mark_far_out hG b hR hμ.le about some_mass hx,
    fun p hm x hx => ?_⟩
  rw [mark_of_lone_stars hG hμ p hm]
  have h1 : 0 ≤ ‖x - p.c‖ ^ 3 - p.R ^ 3 := by have := pow_le_pow_left₀ p.edge_pos.le hx 3; linarith
  unfold loneMark; rw [max_eq_right h1]

/-- **T5 (g), a threshold is a time limit.** The mark is above `e > 0` exactly where the way down comes to the star
ball before the time `log (1/e) / μ`. -/
theorem T5_g_threshold (b : Body) (G : ℝ) {μ e : ℝ} (hμ : 0 < μ) (he : 0 < e) (s : Space) (R : ℝ) (x : Space) :
    e < mark (b.pull G) (closedBall s R) μ x ↔ ComesTo (b.pull G) x (closedBall s R) ∧
      arrival (b.pull G) (closedBall s R) x < Real.log (1 / e) / μ := mark_above _ _ hμ he x

/-- **T5 (h), one field tells the halo from its torn-off part**, in every body that meets the demands of T2 (f) and
T2 (h): above nil within `r₁` of the stars, nil within `ρ` of `p`. -/
theorem T5_h_tells_them_apart {G : ℝ} (hG : 0 < G) {stars near torn : List Piece} {s p : Space}
    {b R r₁ κ ρ : ℝ} (μ : ℝ) (round : ∀ q ∈ stars ++ near, q.c = s) (part : ∀ q ∈ torn, ‖q.c - p‖ + q.R ≤ b)
    (hR : 0 < R) (hr : R ≤ r₁) (hκ : 0 < κ) (apart : r₁ + b < ‖p - s‖)
    (stronger : ∀ r, R ≤ r → r ≤ r₁ →
      massOf torn / (‖p - s‖ - r₁ - b) ^ 2 + κ ≤ inside (stars ++ near) r / r ^ 2)
    (hb : 0 < b) (hρ : b ≤ ρ) (clear : ρ + R < ‖p - s‖)
    (bar : inside (stars ++ near) (‖p - s‖ + ρ) * (ρ + b) ^ 3 < massOf torn * (ρ - b) * (‖p - s‖ - ρ) ^ 2) :
    (∀ x, ‖x - s‖ ≤ r₁ → 0 < mark ((Body.mk stars (near ++ torn)).pull G) (closedBall s R) μ x) ∧
      ∀ x, ‖x - p‖ ≤ ρ → mark ((Body.mk stars (near ++ torn)).pull G) (closedBall s R) μ x = 0 :=
  the_mark_tells_them_apart hG μ round part hR hr hκ apart stronger hb hρ clear bar

/-! ## T6. In time -/

/-- **T6.** `d u/dt = k (pull · grad u) - ν u` outside `K`, 1 on `K`, read along the ways. (a) If the way down from
`x` never comes to `K`, as everywhere once the stars are gone, `|u| ≤ C exp (-ν t)`. (b) If it does, `u` is from the
time of arrival over `k` on the steady mark with `μ = ν / k`. (c) For every start there is such a `u`. -/
theorem T6_in_time (b : Body) {G k ν : ℝ} (hG : 0 ≤ G) (hk : 0 < k) {K : Set Space} (hK : IsClosed K) :
    (∀ u, IsMarkInTime (b.pull G) K k ν u → ∀ C, (∀ x, |u 0 x| ≤ C) → ∀ x, ¬ ComesTo (b.pull G) x K →
      ∀ t, 0 ≤ t → |u t x| ≤ C * Real.exp (-(ν * t))) ∧
    (∀ u, IsMarkInTime (b.pull G) K k ν u → ∀ x, ComesTo (b.pull G) x K →
      ∀ t, arrival (b.pull G) K x / k ≤ t → u t x = mark (b.pull G) K (ν / k) x) ∧
    ∀ u0 : Space → ℝ, ∃ u, IsMarkInTime (b.pull G) K k ν u ∧ ∀ x ∉ K, u 0 x = u0 x :=
  ⟨fun _ h _ hC _ hx _ ht => dies_out (b.tame hG) hk h hC hx ht,
    fun _ h _ hx _ ht => is_there_in_time (b.tame hG) hK hk h hx ht,
    fun u0 => ⟨_, markInTime_is (b.tame hG) hK hk u0, fun _ hx => markInTime_start (b.tame hG) hK u0 hx⟩⟩

/-- **T6 (a) with the stars taken away** (`K` empty): the mark dies out everywhere, as `exp (-ν t)`. -/
theorem T6_a_stars_gone (b : Body) {G k ν C : ℝ} (hG : 0 ≤ G) (hk : 0 < k) {u : ℝ → Space → ℝ}
    (h : IsMarkInTime (b.pull G) ∅ k ν u) (bounded : ∀ x, |u 0 x| ≤ C) (x : Space) (t : ℝ) (ht : 0 ≤ t) :
    |u t x| ≤ C * Real.exp (-(ν * t)) :=
  dies_out (b.tame hG) hk h bounded (fun ⟨_, _, _, _, hin⟩ => hin) ht

/-- **T6 (d), and not before.** If the mark is nil at the start outside `K`, it is nil at `x` until the time of
arrival over `k`: a mark that is still on its way says no. -/
theorem T6_d_not_before (b : Body) {G k ν : ℝ} (hG : 0 ≤ G) (hk : 0 < k) {K : Set Space} {u : ℝ → Space → ℝ}
    (h : IsMarkInTime (b.pull G) K k ν u) (start : ∀ y ∉ K, u 0 y = 0) (x : Space) (t : ℝ) (ht : 0 ≤ t)
    (early : t < arrival (b.pull G) K x / k) : u t x = 0 := not_there_before (b.tame hG) hk h start ht early

end
end LCC29
