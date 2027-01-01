import LCC29_Bodies

/-!
# LCC29, part 3: where the way down leads (T0 to T3)

A halo round its stars leads down to them; a torn-off part has a foot of its own.

Lean checks mathematics, not nature. Information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC29
noncomputable section
open Set Filter Topology
open scoped NNReal Gradient

/-! ## 1. Down is down: the potential along the way, and the barrier -/

section slope
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]

/-- Along a way down the potential falls by the square of the pull in each unit of time. -/
theorem IsWay.potential_rate {F : E → E} {φ : E → ℝ} (hφ : ∀ x, HasGradientAt φ (-(F x)) x) {x : E}
    {g : ℝ → E} (h : IsWay F x g) {t : ℝ} (ht : 0 ≤ t) :
    HasDerivWithinAt (fun t => φ (g t)) (-‖F (g t)‖ ^ 2) (Ici 0) t := by
  have h1 := (hφ (g t)).hasFDerivAt.comp_hasDerivWithinAt t (h.down t ht)
  rw [InnerProductSpace.toDual_apply_apply, inner_neg_left, real_inner_self_eq_norm_sq] at h1
  exact h1

/-- **The potential never rises along a way down.** -/
theorem IsWay.potential_falls {F : E → E} {φ : E → ℝ} (hφ : ∀ x, HasGradientAt φ (-(F x)) x) {x : E}
    {g : ℝ → E} (h : IsWay F x g) : AntitoneOn (fun t => φ (g t)) (Ici 0) := by
  refine antitoneOn_of_hasDerivWithinAt_nonpos (f' := fun t => -‖F (g t)‖ ^ 2) (convex_Ici 0)
    (fun t ht => (h.potential_rate hφ ht).continuousWithinAt) (fun t ht => ?_)
    (fun t _ => by have := sq_nonneg ‖F (g t)‖; linarith)
  rw [interior_Ici] at ht ⊢
  exact (h.potential_rate hφ (le_of_lt ht)).mono Ioi_subset_Ici_self

/-- **T2 (e), the barrier.** Whoever starts inside a sphere, at a potential below all its values on that
sphere, stays inside for ever. -/
theorem IsWay.barrier {F : E → E} {φ : E → ℝ} (hφ : ∀ x, HasGradientAt φ (-(F x)) x) {x p : E} {ρ : ℝ}
    {g : ℝ → E} (h : IsWay F x g) (h0 : ‖x - p‖ < ρ) (low : ∀ y, ‖y - p‖ = ρ → φ x < φ y)
    {t : ℝ} (ht : 0 ≤ t) : ‖g t - p‖ < ρ := by
  by_contra hne
  push Not at hne
  have hc : ContinuousOn (fun u => ‖g u - p‖) (Icc 0 t) :=
    ((h.continuousOn.mono fun _ hu => hu.1).sub continuousOn_const).norm
  have h1 : ρ ∈ Icc (‖g 0 - p‖) (‖g t - p‖) := ⟨by rw [h.start]; exact h0.le, hne⟩
  obtain ⟨u, hu, hu'⟩ := intermediate_value_Icc ht hc h1
  have h2 := h.potential_falls hφ (mem_Ici.2 (le_refl (0 : ℝ))) (mem_Ici.2 hu.1) hu.1
  simp only [h.start] at h2
  exact absurd (low (g u) hu') (not_lt.2 h2)

/-- **The same for a region of any shape**, a long tail too: whoever starts in `U`, at a potential below all its
values on the border of `U`, never leaves `U`. -/
theorem IsWay.barrier_any_shape {F : E → E} {φ : E → ℝ} (hφ : ∀ x, HasGradientAt φ (-(F x)) x) {x : E}
    {U : Set E} {g : ℝ → E} (h : IsWay F x g) (h0 : x ∈ U) (low : ∀ y ∈ frontier U, φ x < φ y) {t : ℝ}
    (ht : 0 ≤ t) : g t ∈ U := by
  by_contra hout
  have free : ∀ u ∈ Icc 0 t, g u ∉ frontier U := fun u hu hf => by
    have h2 := h.potential_falls hφ (mem_Ici.2 (le_refl (0 : ℝ))) (mem_Ici.2 hu.1) hu.1
    simp only [h.start] at h2
    exact absurd (low (g u) hf) (not_lt.2 h2)
  have hc : IsPreconnected (g '' Icc 0 t) :=
    isPreconnected_Icc.image _ (h.continuousOn.mono fun _ hu => hu.1)
  have a : ∀ u ∈ Icc 0 t, g u ∈ U → g u ∈ interior U := fun u hu hin => by
    rw [← self_sdiff_frontier]; exact ⟨hin, free u hu⟩
  have b : ∀ u ∈ Icc 0 t, g u ∉ U → g u ∈ interior Uᶜ := fun u hu hin => by
    rw [← self_sdiff_frontier, frontier_compl]; exact ⟨hin, free u hu⟩
  obtain ⟨y, _, h1, h2⟩ := hc (interior U) (interior Uᶜ) isOpen_interior isOpen_interior
    (by rintro _ ⟨u, hu, rfl⟩
        by_cases hin : g u ∈ U
        · exact Or.inl (a u hu hin)
        · exact Or.inr (b u hu hin))
    ⟨g 0, ⟨0, ⟨le_refl 0, ht⟩, rfl⟩, a 0 ⟨le_refl 0, ht⟩ (by rw [h.start]; exact h0)⟩
    ⟨g t, ⟨t, ⟨ht, le_refl t⟩, rfl⟩, b t ⟨ht, le_refl t⟩ hout⟩
  exact interior_subset h2 (interior_subset h1)

end slope

/-- **T0 for bodies:** from every place one way down and no other, and it goes down the potential. -/
theorem Body.one_way_down (b : Body) {G : ℝ} (hG : 0 ≤ G) (x : Space) :
    ∃ g, IsWay (b.pull G) x g ∧ (∀ g', IsWay (b.pull G) x g' → ∀ t, 0 ≤ t → g' t = g t) ∧
      AntitoneOn (fun t => b.pot G (g t)) (Ici 0) := by
  obtain ⟨g, hg⟩ := exists_way (b.tame hG) x
  exact ⟨g, hg, fun g' hg' t ht => hg'.unique (b.tame hG) hg ht, hg.potential_falls (b.pot_slope hG)⟩

/-! ## 2. T1: a halo round its stars leads down to them -/

/-- Mean density inside `r` of pieces that lie about one middle. -/
def kOf (L : List Piece) (r : ℝ) : ℝ := (L.map fun p => p.M r / r ^ 3).sum

theorem kOf_nonneg (L : List Piece) {r : ℝ} (hr : 0 ≤ r) : 0 ≤ kOf L r := by
  induction L with
  | nil => simp [kOf]
  | cons p L ih =>
    have h1 : 0 ≤ p.M r / r ^ 3 := div_nonneg (p.M_nonneg hr) (by positivity)
    have : kOf (p :: L) r = p.M r / r ^ 3 + kOf L r := by simp [kOf]
    rw [this]; exact add_nonneg h1 ih

theorem kOf_pos {L : List Piece} {r : ℝ} (hr : 0 < r) (h : ∃ p ∈ L, 0 < p.M r) : 0 < kOf L r := by
  induction L with
  | nil => obtain ⟨p, hp, _⟩ := h; simp at hp
  | cons q L ih =>
    have e : kOf (q :: L) r = q.M r / r ^ 3 + kOf L r := by simp [kOf]
    have h1 : 0 ≤ q.M r / r ^ 3 := div_nonneg (q.M_nonneg hr.le) (by positivity)
    have h2 := kOf_nonneg L hr.le
    obtain ⟨p, hp, hpos⟩ := h
    rw [e]
    rcases List.mem_cons.1 hp with rfl | hp'
    · have : 0 < p.M r / r ^ 3 := div_pos hpos (by positivity)
      linarith
    · have := ih ⟨p, hp', hpos⟩; linarith

/-- Pieces about one middle pull straight to it. -/
theorem pullOf_about (G : ℝ) {L : List Piece} {s : Space} (h : ∀ p ∈ L, p.c = s) (y : Space) :
    pullOf G L y = -(G * kOf L ‖y - s‖) • (y - s) := by
  induction L with
  | nil => simp [kOf]
  | cons p L ih =>
    have hp : p.c = s := h p (List.mem_cons_self ..)
    have e : kOf (p :: L) ‖y - s‖ = p.M ‖y - s‖ / ‖y - s‖ ^ 3 + kOf L ‖y - s‖ := by simp [kOf]
    rw [pullOf_cons, ih fun q hq => h q (List.mem_cons_of_mem _ hq), e]
    unfold Piece.pull; rw [hp]; module

/-- The stars' pull over the distance from their middle. -/
theorem stars_inner {G : ℝ} (hG : 0 ≤ G) {L : List Piece} {s : Space} (h : ∀ p ∈ L, p.c = s) (y : Space) :
    inner ℝ (pullOf G L y) (y - s) = -(‖pullOf G L y‖ * ‖y - s‖) := by
  have hk := kOf_nonneg L (norm_nonneg (y - s))
  rw [pullOf_about G h, real_inner_smul_left, real_inner_self_eq_norm_sq, norm_smul, norm_neg,
    Real.norm_eq_abs, abs_of_nonneg (mul_nonneg hG hk)]
  ring

/-- **T1 (c), robust.** The stars lie about `s`. The calm charge may lie anywhere and need not be round
about `s`. Asked is only: at every place at `R` or farther from `s` the outward part of its pull is less than
the pull of the stars there. (So it may have an inward part, or none, or be weaker than the stars.) Then
every way down leads to the stars. -/
theorem leads_to_the_stars {G : ℝ} (hG : 0 ≤ G) (b : Body) {s : Space} {R : ℝ} (hR : 0 ≤ R)
    (about : ∀ p ∈ b.stars, p.c = s)
    (weaker : ∀ y, R ≤ ‖y - s‖ →
      inner ℝ (pullOf G b.calm y) (y - s) < ‖pullOf G b.stars y‖ * ‖y - s‖) (x : Space) :
    LeadsTo (b.pull G) x s R := by
  obtain ⟨g, hg⟩ := exists_way (b.tame hG) x
  refine ⟨g, hg, hg.leads (b.tame hG).continuous hR fun y hy => ?_⟩
  unfold Body.pull
  rw [inner_add_left, stars_inner hG about]
  linarith [weaker y hy]

/-- A round piece that has no mass nearer to its own middle than `s` is pulls nothing away from `s`:
pieces about `s`, and hollow ones with `s` in the hollow, in its middle or not. -/
theorem never_pulls_away {G : ℝ} (hG : 0 ≤ G) (p : Piece) {s : Space} (hollow : p.M ‖s - p.c‖ = 0)
    (y : Space) : inner ℝ (p.pull G y) (y - s) ≤ 0 := by
  have h0 := p.M_nonneg (norm_nonneg (y - p.c))
  unfold Piece.pull
  rw [real_inner_smul_left]
  rcases le_total ‖y - p.c‖ ‖s - p.c‖ with h | h
  · have h1 : p.M ‖y - p.c‖ = 0 := le_antisymm (by rw [← hollow]; exact p.mono (norm_nonneg _) h) h0
    rw [h1]; simp
  · have h1 : 0 ≤ (inner ℝ (y - p.c) (y - s) : ℝ) := by
      have e : y - s = (y - p.c) - (s - p.c) := by abel
      rw [e, inner_sub_right, real_inner_self_eq_norm_sq]
      have h2 := real_inner_le_norm (y - p.c) (s - p.c)
      have h3 : ‖y - p.c‖ * ‖s - p.c‖ ≤ ‖y - p.c‖ * ‖y - p.c‖ :=
        mul_le_mul_of_nonneg_left h (norm_nonneg _)
      nlinarith
    have h2 : 0 ≤ G * (p.M ‖y - p.c‖ / ‖y - p.c‖ ^ 3) := by positivity
    nlinarith

/-- A round piece whose middle is no farther from `s` than the place is pulls nothing away from `s` either. -/
theorem never_pulls_away_outside {G : ℝ} (hG : 0 ≤ G) (p : Piece) {s y : Space} (h : ‖p.c - s‖ ≤ ‖y - s‖) :
    inner ℝ (p.pull G y) (y - s) ≤ 0 := by
  have h0 := p.M_nonneg (norm_nonneg (y - p.c))
  unfold Piece.pull
  rw [real_inner_smul_left]
  have h1 : 0 ≤ (inner ℝ (y - p.c) (y - s) : ℝ) := by
    have e : y - p.c = (y - s) - (p.c - s) := by abel
    rw [e, inner_sub_left, real_inner_self_eq_norm_sq]
    have h2 := real_inner_le_norm (p.c - s) (y - s)
    have h3 : ‖p.c - s‖ * ‖y - s‖ ≤ ‖y - s‖ * ‖y - s‖ := mul_le_mul_of_nonneg_right h (norm_nonneg _)
    nlinarith
  have h2 : 0 ≤ G * (p.M ‖y - p.c‖ / ‖y - p.c‖ ^ 3) := by positivity
  nlinarith

/-- So calm charge pulls nothing away from `s` at `y` if each of its pieces is hollow round `s` or has its
middle no farther from `s` than `y` is. -/
theorem calm_never_pulls_away {G : ℝ} (hG : 0 ≤ G) {L : List Piece} {s y : Space}
    (seat : ∀ p ∈ L, ‖p.c - s‖ ≤ ‖y - s‖ ∨ p.M ‖s - p.c‖ = 0) : inner ℝ (pullOf G L y) (y - s) ≤ 0 := by
  induction L with
  | nil => simp
  | cons p L ih =>
    rw [pullOf_cons, inner_add_left]
    have h1 : inner ℝ (p.pull G y) (y - s) ≤ 0 := by
      rcases seat p (List.mem_cons_self ..) with h | h
      · exact never_pulls_away_outside hG p h
      · exact never_pulls_away hG p h y
    have h2 := ih fun q hq => seat q (List.mem_cons_of_mem _ hq)
    linarith

/-- **T1 (b).** Stars about `s`, some of their mass inside `R`, however little. Each calm piece has its middle
in the star ball (not necessarily at `s`), or has no mass nearer to its own middle than the stars are. Then from
every place the way down leads to the stars. -/
theorem halo_leads_to_its_stars {G : ℝ} (hG : 0 < G) (b : Body) {s : Space} {R : ℝ} (hR : 0 < R)
    (about : ∀ p ∈ b.stars, p.c = s) (few : ∃ p ∈ b.stars, 0 < p.M R)
    (seat : ∀ p ∈ b.calm, ‖p.c - s‖ ≤ R ∨ p.M ‖s - p.c‖ = 0) (x : Space) : LeadsTo (b.pull G) x s R := by
  refine leads_to_the_stars hG.le b hR.le about (fun y hy => ?_) x
  have h1 := calm_never_pulls_away hG.le (y := y) fun p hp => (seat p hp).imp (fun h => h.trans hy) id
  have hr : 0 < ‖y - s‖ := hR.trans_le hy
  have h2 : 0 < ‖pullOf G b.stars y‖ := by
    obtain ⟨p, hp, hpos⟩ := few
    have hk : 0 < kOf b.stars ‖y - s‖ := kOf_pos hr ⟨p, hp, hpos.trans_le (p.mono hR.le hy)⟩
    rw [pullOf_about G about, norm_pos_iff]
    exact smul_ne_zero (neg_ne_zero.2 (mul_pos hG hk).ne') (norm_pos_iff.1 hr)
  have := mul_pos h2 hr
  linarith

/-- **T1 (a).** If there is star mass inside every radius, however little, every way down tends to the
middle of the stars. -/
theorem halo_tends_to_its_stars {G : ℝ} (hG : 0 < G) (b : Body) {s : Space}
    (about : ∀ p ∈ b.stars, p.c = s) (few : ∀ r, 0 < r → ∃ p ∈ b.stars, 0 < p.M r)
    (hollow : ∀ p ∈ b.calm, p.M ‖s - p.c‖ = 0) {x : Space} {g : ℝ → Space}
    (hg : IsWay (b.pull G) x g) : Tendsto g atTop (𝓝 s) := by
  rw [Metric.tendsto_atTop]
  intro ε hε
  have h := halo_leads_to_its_stars hG b (half_pos hε) about (few _ (half_pos hε))
    (fun p hp => Or.inr (hollow p hp)) x
  obtain ⟨T, _, H⟩ := (hg.leadsTo_iff (b.tame hG.le)).1 h
  refine ⟨T, fun t ht => ?_⟩
  rw [dist_eq_norm]; have := H t ht; linarith

/-- A piece about `s` has no mass nearer to its middle than `s` is. -/
theorem about_is_hollow {p : Piece} {s : Space} (h : p.c = s) : p.M ‖s - p.c‖ = 0 := by
  rw [h, sub_self, norm_zero]; exact p.nil

/-! ## 3. T2: a torn-off part has a foot of its own -/

/-- The pull of pieces that all lie within `a` of `s`, at a place at least `δ` farther out. -/
theorem pull_from_afar {G : ℝ} (hG : 0 ≤ G) {L : List Piece} {s y : Space} {a δ : ℝ} (hδ : 0 < δ)
    (within : ∀ q ∈ L, ‖q.c - s‖ + q.R ≤ a) (far : δ + a ≤ ‖y - s‖) :
    ‖pullOf G L y‖ ≤ G * (massOf L / δ ^ 2) := by
  induction L with
  | nil => simp
  | cons q L ih =>
    have h1 := ih fun p hp => within p (List.mem_cons_of_mem _ hp)
    have h2 := within q (List.mem_cons_self ..)
    have h3 : ‖y - s‖ ≤ ‖y - q.c‖ + ‖q.c - s‖ := by
      have : y - s = (y - q.c) + (q.c - s) := by abel
      rw [this]; exact norm_add_le _ _
    have hq := q.edge_pos
    have h4 : δ ≤ ‖y - q.c‖ := by linarith
    have h5 : q.R ≤ ‖y - q.c‖ := by linarith
    have hm := q.mass_nonneg
    have h6 : ‖q.pull G y‖ ≤ G * (q.mass / δ ^ 2) := by
      rw [q.norm_pull hG, q.edge h5]
      refine mul_le_mul_of_nonneg_left ?_ hG
      exact div_le_div_of_nonneg_left hm (by positivity) (by gcongr)
    rw [pullOf_cons, massOf_cons]
    refine (norm_add_le _ _).trans ((add_le_add h6 h1).trans (le_of_eq ?_))
    ring

/-- The pull of a torn-off part on a sphere round it: inward, and at least this much. `e` says how far the
middles of its pieces lie from `p` at most. -/
theorem own_pull_inward {G : ℝ} (hG : 0 ≤ G) {L : List Piece} {p y : Space} {e ρ : ℝ} (hρ : 0 < ρ)
    (heρ : e ≤ ρ) (within : ∀ q ∈ L, ‖q.c - p‖ ≤ e ∧ ‖q.c - p‖ + q.R ≤ ρ)
    (hy : ‖y - p‖ = ρ) :
    inner ℝ (pullOf G L y) (y - p) ≤ -(G * (massOf L * (ρ * (ρ - e) / (ρ + e) ^ 3))) := by
  induction L with
  | nil => simp
  | cons q L ih =>
    have h1 := ih fun p hp => within p (List.mem_cons_of_mem _ hp)
    obtain ⟨h2, h3⟩ := within q (List.mem_cons_self ..)
    have hq := q.edge_pos
    have hm := q.mass_nonneg
    have h4 : ρ ≤ ‖y - q.c‖ + ‖q.c - p‖ := by
      have : y - p = (y - q.c) + (q.c - p) := by abel
      rw [← hy, this]; exact norm_add_le _ _
    have h5 : ‖y - q.c‖ ≤ ρ + e := by
      have : y - q.c = (y - p) - (q.c - p) := by abel
      rw [this]; refine (norm_sub_le _ _).trans ?_
      rw [hy]; linarith
    have h6 : q.R ≤ ‖y - q.c‖ := by linarith
    have h7 : 0 < ‖y - q.c‖ := hq.trans_le h6
    have h8 : ρ * (ρ - e) ≤ (inner ℝ (y - q.c) (y - p) : ℝ) := by
      have : y - q.c = (y - p) - (q.c - p) := by abel
      rw [this, inner_sub_left, real_inner_self_eq_norm_sq, hy]
      have i1 := real_inner_le_norm (q.c - p) (y - p)
      rw [hy] at i1
      have i2 : ‖q.c - p‖ * ρ ≤ e * ρ := mul_le_mul_of_nonneg_right h2 hρ.le
      linarith [show ρ * (ρ - e) = ρ ^ 2 - e * ρ by ring]
    have h9 : inner ℝ (q.pull G y) (y - p) ≤ -(G * (q.mass * (ρ * (ρ - e) / (ρ + e) ^ 3))) := by
      rw [q.pull_outside h6, real_inner_smul_left]
      have j1 : q.mass / (ρ + e) ^ 3 ≤ q.mass / ‖y - q.c‖ ^ 3 :=
        div_le_div_of_nonneg_left hm (by positivity) (by gcongr)
      have j2 : 0 ≤ ρ * (ρ - e) := mul_nonneg hρ.le (by linarith)
      have j3 : q.mass / (ρ + e) ^ 3 * (ρ * (ρ - e)) ≤ q.mass / ‖y - q.c‖ ^ 3 * inner ℝ (y - q.c) (y - p) :=
        mul_le_mul j1 h8 j2 (by positivity)
      have j4 := mul_le_mul_of_nonneg_left j3 hG
      have j5 : G * (q.mass * (ρ * (ρ - e) / (ρ + e) ^ 3)) = G * (q.mass / (ρ + e) ^ 3 * (ρ * (ρ - e))) := by
        ring
      rw [j5]; linarith
    rw [pullOf_cons, massOf_cons, inner_add_left]
    refine (add_le_add h9 h1).trans (le_of_eq ?_)
    ring

/-- **T2, the general form.** The galaxy: stars and calm pieces near them, all within `a` of `s`. The
torn-off part: calm pieces within `ρ` of `p`, their middles within `e` of `p`. If
`M1 (ρ + e)³ < M2 (ρ - e) (d - ρ - a)²`, where `d` is the distance from `p` to `s`, a way down that starts
within `ρ` of `p` stays there for ever and never comes within `a` of `s`. -/
theorem foot_of_its_own {G : ℝ} (hG : 0 < G) {stars near torn : List Piece} {s p : Space} {a e ρ : ℝ}
    (galaxy : ∀ q ∈ stars ++ near, ‖q.c - s‖ + q.R ≤ a)
    (part : ∀ q ∈ torn, ‖q.c - p‖ ≤ e ∧ ‖q.c - p‖ + q.R ≤ ρ)
    (he : 0 ≤ e) (heρ : e ≤ ρ) (hρ : 0 < ρ) (apart : ρ + a < ‖p - s‖)
    (bar : massOf (stars ++ near) * (ρ + e) ^ 3 < massOf torn * (ρ - e) * (‖p - s‖ - ρ - a) ^ 2)
    {x : Space} (hx : ‖x - p‖ ≤ ρ) {g : ℝ → Space}
    (hg : IsWay ((Body.mk stars (near ++ torn)).pull G) x g) {t : ℝ} (ht : 0 ≤ t) :
    ‖g t - p‖ ≤ ρ ∧ a < ‖g t - s‖ := by
  set δ := ‖p - s‖ - ρ - a with hδ
  have hδ0 : 0 < δ := by rw [hδ]; linarith
  have h1 : ‖g t - p‖ ≤ ρ := by
    refine hg.stays hx (fun y hy => ?_) ht
    have e1 : (Body.mk stars (near ++ torn)).pull G y = pullOf G (stars ++ near) y + pullOf G torn y := by
      simp only [Body.pull, pullOf_append]; abel
    have h2 := own_pull_inward hG.le hρ heρ part hy
    have far : δ + a ≤ ‖y - s‖ := by
      have h3 : ‖p - s‖ ≤ ‖y - p‖ + ‖y - s‖ := by
        have : p - s = (y - s) - (y - p) := by abel
        rw [this, add_comm]; exact norm_sub_le _ _
      rw [hy] at h3; linarith
    have h4 := pull_from_afar hG.le hδ0 galaxy far
    have h5 : inner ℝ (pullOf G (stars ++ near) y) (y - p) ≤ G * (massOf (stars ++ near) / δ ^ 2) * ρ := by
      refine (real_inner_le_norm _ _).trans ?_
      rw [hy]; exact mul_le_mul_of_nonneg_right h4 hρ.le
    have h6 : massOf (stars ++ near) / δ ^ 2 < massOf torn * ((ρ - e) / (ρ + e) ^ 3) := by
      rw [div_lt_iff₀ (by positivity), mul_div_assoc', div_mul_eq_mul_div, lt_div_iff₀ (by positivity)]
      exact bar
    have h7 := mul_lt_mul_of_pos_left h6 (mul_pos hG hρ)
    rw [e1, inner_add_left]
    have e2 : G * (massOf torn * (ρ * (ρ - e) / (ρ + e) ^ 3)) =
        G * ρ * (massOf torn * ((ρ - e) / (ρ + e) ^ 3)) := by ring
    have e3 : G * (massOf (stars ++ near) / δ ^ 2) * ρ = G * ρ * (massOf (stars ++ near) / δ ^ 2) := by ring
    linarith
  refine ⟨h1, ?_⟩
  have h3 : ‖p - s‖ ≤ ‖g t - p‖ + ‖g t - s‖ := by
    have : p - s = (g t - s) - (g t - p) := by abel
    rw [this, add_comm]; exact norm_sub_le _ _
  linarith

/-- The mass of a list of pieces inside `r` of their middles. -/
def inside (L : List Piece) (r : ℝ) : ℝ := (L.map fun p => p.M r).sum

theorem kOf_eq_inside (L : List Piece) (r : ℝ) : kOf L r = inside L r / r ^ 3 := by
  induction L with
  | nil => simp [kOf, inside]
  | cons p L ih =>
    have h1 : kOf (p :: L) r = p.M r / r ^ 3 + kOf L r := by simp [kOf]
    have h2 : inside (p :: L) r = p.M r + inside L r := by simp [inside]
    rw [h1, h2, ih, add_div]

theorem inside_mono (L : List Piece) {r r' : ℝ} (hr : 0 ≤ r) (h : r ≤ r') : inside L r ≤ inside L r' := by
  induction L with
  | nil => simp [inside]
  | cons p L ih =>
    have h1 : ∀ u, inside (p :: L) u = p.M u + inside L u := fun u => by simp [inside]
    rw [h1, h1]; exact add_le_add (p.mono hr h) ih

theorem inside_nonneg (L : List Piece) {r : ℝ} (hr : 0 ≤ r) : 0 ≤ inside L r := by
  induction L with
  | nil => simp [inside]
  | cons p L ih =>
    have h1 : inside (p :: L) r = p.M r + inside L r := by simp [inside]
    rw [h1]; exact add_nonneg (p.M_nonneg hr) ih

/-- **T2, for a galaxy whose halo reaches as far as it likes**, past the torn-off part too. Stars and near
calm pieces are round about `s`. Then only their mass inside the radius `d + ρ` counts, and the demand is
`M1(< d + ρ) (ρ + e)³ < M2 (ρ - e) (d - ρ)²`. -/
theorem foot_beside_a_round_galaxy {G : ℝ} (hG : 0 < G) {stars near torn : List Piece} {s p : Space}
    {e ρ : ℝ} (round : ∀ q ∈ stars ++ near, q.c = s)
    (part : ∀ q ∈ torn, ‖q.c - p‖ ≤ e ∧ ‖q.c - p‖ + q.R ≤ ρ)
    (he : 0 ≤ e) (heρ : e ≤ ρ) (hρ : 0 < ρ) (apart : ρ < ‖p - s‖)
    (bar : inside (stars ++ near) (‖p - s‖ + ρ) * (ρ + e) ^ 3 < massOf torn * (ρ - e) * (‖p - s‖ - ρ) ^ 2)
    {x : Space} (hx : ‖x - p‖ ≤ ρ) {g : ℝ → Space}
    (hg : IsWay ((Body.mk stars (near ++ torn)).pull G) x g) {t : ℝ} (ht : 0 ≤ t) :
    ‖g t - p‖ ≤ ρ ∧ ‖p - s‖ - ρ ≤ ‖g t - s‖ := by
  set δ := ‖p - s‖ - ρ with hδ
  have hδ0 : 0 < δ := by rw [hδ]; linarith
  have h1 : ‖g t - p‖ ≤ ρ := by
    refine hg.stays hx (fun y hy => ?_) ht
    have e1 : (Body.mk stars (near ++ torn)).pull G y = pullOf G (stars ++ near) y + pullOf G torn y := by
      simp only [Body.pull, pullOf_append]; abel
    have h2 := own_pull_inward hG.le hρ heρ part hy
    have far : δ ≤ ‖y - s‖ := by
      have h3 : ‖p - s‖ ≤ ‖y - p‖ + ‖y - s‖ := by
        have : p - s = (y - s) - (y - p) := by abel
        rw [this, add_comm]; exact norm_sub_le _ _
      rw [hy] at h3; linarith
    have near' : ‖y - s‖ ≤ ‖p - s‖ + ρ := by
      have : y - s = (p - s) + (y - p) := by abel
      rw [this, ← hy]; exact norm_add_le _ _
    have hr0 : 0 < ‖y - s‖ := hδ0.trans_le far
    have hM := inside_nonneg (stars ++ near) hr0.le
    have h4 : ‖pullOf G (stars ++ near) y‖ ≤ G * (inside (stars ++ near) (‖p - s‖ + ρ) / δ ^ 2) := by
      rw [pullOf_about G round, kOf_eq_inside, norm_smul, norm_neg, Real.norm_eq_abs,
        abs_of_nonneg (by positivity)]
      have e2 : G * (inside (stars ++ near) ‖y - s‖ / ‖y - s‖ ^ 3) * ‖y - s‖ =
          G * (inside (stars ++ near) ‖y - s‖ / ‖y - s‖ ^ 2) := by field_simp
      rw [e2]
      refine mul_le_mul_of_nonneg_left ?_ hG.le
      have h5 := inside_mono (stars ++ near) hr0.le near'
      exact div_le_div₀ (hM.trans h5) h5 (by positivity) (by gcongr)
    have h5 : inner ℝ (pullOf G (stars ++ near) y) (y - p) ≤
        G * (inside (stars ++ near) (‖p - s‖ + ρ) / δ ^ 2) * ρ := by
      refine (real_inner_le_norm _ _).trans ?_
      rw [hy]; exact mul_le_mul_of_nonneg_right h4 hρ.le
    have h6 : inside (stars ++ near) (‖p - s‖ + ρ) / δ ^ 2 < massOf torn * ((ρ - e) / (ρ + e) ^ 3) := by
      rw [div_lt_iff₀ (by positivity), mul_div_assoc', div_mul_eq_mul_div, lt_div_iff₀ (by positivity)]
      exact bar
    have h7 := mul_lt_mul_of_pos_left h6 (mul_pos hG hρ)
    rw [e1, inner_add_left]
    have e2 : G * (massOf torn * (ρ * (ρ - e) / (ρ + e) ^ 3)) =
        G * ρ * (massOf torn * ((ρ - e) / (ρ + e) ^ 3)) := by ring
    have e3 : G * (inside (stars ++ near) (‖p - s‖ + ρ) / δ ^ 2) * ρ =
        G * ρ * (inside (stars ++ near) (‖p - s‖ + ρ) / δ ^ 2) := by ring
    linarith
  refine ⟨h1, ?_⟩
  have h3 : ‖p - s‖ ≤ ‖g t - p‖ + ‖g t - s‖ := by
    have : p - s = (g t - s) - (g t - p) := by abel
    rw [this, add_comm]; exact norm_sub_le _ _
  linarith

/-- So its way does not lead to the stars. -/
theorem foot_of_its_own_not_the_stars {G : ℝ} (hG : 0 < G) {stars near torn : List Piece} {s p : Space}
    {a e ρ : ℝ} (galaxy : ∀ q ∈ stars ++ near, ‖q.c - s‖ + q.R ≤ a)
    (part : ∀ q ∈ torn, ‖q.c - p‖ ≤ e ∧ ‖q.c - p‖ + q.R ≤ ρ)
    (he : 0 ≤ e) (heρ : e ≤ ρ) (hρ : 0 < ρ) (apart : ρ + a < ‖p - s‖)
    (bar : massOf (stars ++ near) * (ρ + e) ^ 3 < massOf torn * (ρ - e) * (‖p - s‖ - ρ - a) ^ 2)
    {x : Space} (hx : ‖x - p‖ ≤ ρ) : ¬ LeadsTo ((Body.mk stars (near ++ torn)).pull G) x s a := by
  rintro ⟨g, hg, T, hT, H⟩
  have h1 := (foot_of_its_own hG galaxy part he heρ hρ apart bar hx hg hT).2
  exact absurd (H T (le_refl T)) (not_le.2 h1)

/-- **T2 (b), one round torn-off piece**: `M1 ρ² < M2 (d - ρ - a)²` for some `ρ` not inside its edge. At its
edge itself that says: there its own pull is stronger than that of the galaxy can be. -/
theorem foot_of_a_round_piece {G : ℝ} (hG : 0 < G) {stars near : List Piece} {q : Piece} {s : Space}
    {a ρ : ℝ} (galaxy : ∀ q ∈ stars ++ near, ‖q.c - s‖ + q.R ≤ a) (hρ : q.R ≤ ρ)
    (apart : ρ + a < ‖q.c - s‖)
    (bar : massOf (stars ++ near) * ρ ^ 2 < q.mass * (‖q.c - s‖ - ρ - a) ^ 2)
    {x : Space} (hx : ‖x - q.c‖ ≤ ρ) {g : ℝ → Space}
    (hg : IsWay ((Body.mk stars (near ++ [q])).pull G) x g) {t : ℝ} (ht : 0 ≤ t) :
    ‖g t - q.c‖ ≤ ρ ∧ a < ‖g t - s‖ := by
  have hρ0 : 0 < ρ := q.edge_pos.trans_le hρ
  refine foot_of_its_own hG (e := 0) galaxy (fun q' hq' => ?_) (le_refl 0) hρ0.le hρ0 apart ?_ hx hg ht
  · obtain rfl : q' = q := by simpa using hq'
    rw [sub_self, norm_zero]; exact ⟨le_refl 0, by linarith⟩
  · have e1 : massOf [q] = q.mass := by simp
    rw [e1, add_zero, sub_zero]
    have := mul_lt_mul_of_pos_right bar hρ0
    linarith [show massOf (stars ++ near) * ρ ^ 3 = massOf (stars ++ near) * ρ ^ 2 * ρ by ring,
      show q.mass * ρ * (‖q.c - s‖ - ρ - a) ^ 2 = q.mass * (‖q.c - s‖ - ρ - a) ^ 2 * ρ by ring]

/-- **T2 (c), from the potentials**, as the target was handed over: the highest potential that the piece can
have inside its edge `b` lies below the lowest one on the sphere of radius `ρ`. Then a way down that starts in
the piece stays within `ρ`. -/
theorem foot_from_the_potentials {G : ℝ} (hG : 0 < G) {stars near : List Piece} {q : Piece} {s : Space}
    {a ρ : ℝ} (ha : 0 ≤ a) (galaxy : ∀ q ∈ stars ++ near, ‖q.c - s‖ + q.R ≤ a) (hρ : q.R ≤ ρ)
    (apart : ρ + a < ‖q.c - s‖)
    (bar : massOf (stars ++ near) * (1 / (‖q.c - s‖ - ρ - a) - 1 / (‖q.c - s‖ + q.R + a)) <
      q.mass * (1 / q.R - 1 / ρ))
    {x : Space} (hx : ‖x - q.c‖ ≤ q.R) {g : ℝ → Space}
    (hg : IsWay ((Body.mk stars (near ++ [q])).pull G) x g) {t : ℝ} (ht : 0 ≤ t) :
    ‖g t - q.c‖ ≤ ρ ∧ a < ‖g t - s‖ := by
  have hb := q.edge_pos
  have hρ0 : 0 < ρ := hb.trans_le hρ
  have hM := massOf_nonneg (stars ++ near)
  have hm := q.mass_nonneg
  set d := ‖q.c - s‖ with hd
  set M := massOf (stars ++ near) with hMd
  by_cases h1 : M * q.R ^ 2 < q.mass * (d - q.R - a) ^ 2
  · obtain ⟨i, j⟩ := foot_of_a_round_piece hG galaxy (le_refl q.R) (by linarith) h1 hx hg ht
    exact ⟨i.trans hρ, j⟩
  by_cases h2 : M * ρ ^ 2 < q.mass * (d - ρ - a) ^ 2
  · exact foot_of_a_round_piece hG galaxy hρ apart h2 (hx.trans hρ) hg ht
  exfalso
  push Not at h1 h2
  set u := d - ρ - a with hu
  set v := d - q.R - a with hv
  have hu0 : 0 < u := by rw [hu]; linarith
  have hv0 : 0 < v := by rw [hv]; linarith
  have huv : v - u = ρ - q.R := by rw [hu, hv]; ring
  -- the two failures multiplied
  have h3 : q.mass * (u * v) ≤ M * (ρ * q.R) := by
    have k1 : (q.mass * (u * v)) ^ 2 ≤ (M * (ρ * q.R)) ^ 2 := by
      calc (q.mass * (u * v)) ^ 2 = (q.mass * u ^ 2) * (q.mass * v ^ 2) := by ring
        _ ≤ (M * ρ ^ 2) * (M * q.R ^ 2) := mul_le_mul h2 h1 (by positivity) (by positivity)
        _ = (M * (ρ * q.R)) ^ 2 := by ring
    exact (sq_le_sq₀ (by positivity) (by positivity)).1 k1
  have h4 : M * (1 / u - 1 / v) ≤ M * (1 / u - 1 / (d + q.R + a)) := by
    refine mul_le_mul_of_nonneg_left ?_ hM
    have : 1 / (d + q.R + a) ≤ 1 / v := one_div_le_one_div_of_le hv0 (by rw [hv]; linarith)
    linarith
  have h5 : M * (1 / u - 1 / v) < q.mass * (1 / q.R - 1 / ρ) := h4.trans_lt bar
  have e1 : M * (1 / u - 1 / v) = M * (ρ - q.R) / (u * v) := by
    rw [← huv]; field_simp
  have e2 : q.mass * (1 / q.R - 1 / ρ) = q.mass * (ρ - q.R) / (ρ * q.R) := by field_simp
  rw [e1, e2, div_lt_div_iff₀ (by positivity) (by positivity)] at h5
  have h6 : 0 ≤ ρ - q.R := by linarith
  have h7 := mul_le_mul_of_nonneg_right h3 h6
  linarith [show M * (ρ - q.R) * (ρ * q.R) = M * (ρ * q.R) * (ρ - q.R) by ring,
    show q.mass * (ρ - q.R) * (u * v) = q.mass * (u * v) * (ρ - q.R) by ring]

/-- **T2 (d), with numbers, for a torn-off part of any shape.** It lies within `b` of `p` (so it is at most
`2 b` wide), ten times farther from the stars than it is wide; the rest of the body reaches at most half the
way; and it has more than half of the mass of the rest. Then whoever starts within its width stays there. -/
theorem foot_with_numbers {G : ℝ} (hG : 0 < G) {stars near torn : List Piece} {s p : Space} {a b : ℝ}
    (hb : 0 < b) (galaxy : ∀ q ∈ stars ++ near, ‖q.c - s‖ + q.R ≤ a)
    (part : ∀ q ∈ torn, ‖q.c - p‖ + q.R ≤ b)
    (ten : 10 * (2 * b) ≤ ‖p - s‖) (half_way : a ≤ ‖p - s‖ / 2)
    (heavy : 0 < massOf torn) (half : massOf (stars ++ near) ≤ 2 * massOf torn)
    {x : Space} (hx : ‖x - p‖ ≤ 2 * b) {g : ℝ → Space}
    (hg : IsWay ((Body.mk stars (near ++ torn)).pull G) x g) {t : ℝ} (ht : 0 ≤ t) :
    ‖g t - p‖ ≤ 2 * b ∧ a < ‖g t - s‖ := by
  refine foot_of_its_own hG (e := b) galaxy (fun q hq => ?_) hb.le (by linarith) (by linarith)
    (by linarith) ?_ hx hg ht
  · have h1 := part q hq
    have h2 := q.edge_pos
    exact ⟨by linarith, by linarith⟩
  · have h1 : 8 * b ≤ ‖p - s‖ - 2 * b - a := by linarith
    have h2 : (8 * b) ^ 2 ≤ (‖p - s‖ - 2 * b - a) ^ 2 := pow_le_pow_left₀ (by positivity) h1 2
    have h3 : massOf (stars ++ near) * (2 * b + b) ^ 3 ≤ 2 * massOf torn * (2 * b + b) ^ 3 := by gcongr
    have h4 : massOf torn * (2 * b - b) * (8 * b) ^ 2 ≤
        massOf torn * (2 * b - b) * (‖p - s‖ - 2 * b - a) ^ 2 := by
      refine mul_le_mul_of_nonneg_left h2 (mul_nonneg heavy.le (by linarith))
    have h5 : 2 * massOf torn * (2 * b + b) ^ 3 < massOf torn * (2 * b - b) * (8 * b) ^ 2 := by
      have : 0 < massOf torn * b ^ 3 := by positivity
      nlinarith [this]
    linarith

/-- **T2 (d) for one round piece:** ten times farther away than it is wide, the rest of the body reaching at
most half the way: an eightieth of the mass of the rest is enough, and whoever starts in it never leaves it. -/
theorem foot_of_a_round_piece_with_numbers {G : ℝ} (hG : 0 < G) {stars near : List Piece} {q : Piece}
    {s : Space} {a : ℝ} (galaxy : ∀ q ∈ stars ++ near, ‖q.c - s‖ + q.R ≤ a)
    (ten : 10 * (2 * q.R) ≤ ‖q.c - s‖) (half_way : a ≤ ‖q.c - s‖ / 2) (heavy : 0 < q.mass)
    (eightieth : massOf (stars ++ near) ≤ 80 * q.mass)
    {x : Space} (hx : ‖x - q.c‖ ≤ q.R) {g : ℝ → Space}
    (hg : IsWay ((Body.mk stars (near ++ [q])).pull G) x g) {t : ℝ} (ht : 0 ≤ t) :
    ‖g t - q.c‖ ≤ q.R ∧ a < ‖g t - s‖ := by
  have hb := q.edge_pos
  refine foot_of_a_round_piece hG galaxy (le_refl q.R) (by linarith) ?_ hx hg ht
  have h1 : 9 * q.R ≤ ‖q.c - s‖ - q.R - a := by linarith
  have h2 : (9 * q.R) ^ 2 ≤ (‖q.c - s‖ - q.R - a) ^ 2 := pow_le_pow_left₀ (by positivity) h1 2
  have h3 : massOf (stars ++ near) * q.R ^ 2 ≤ 80 * q.mass * q.R ^ 2 := by gcongr
  have h4 : q.mass * (9 * q.R) ^ 2 ≤ q.mass * (‖q.c - s‖ - q.R - a) ^ 2 :=
    mul_le_mul_of_nonneg_left h2 heavy.le
  have h5 : 0 < q.mass * q.R ^ 2 := by positivity
  nlinarith [h5]

/-- **The other side of T2: too light for a foot.** A galaxy round about its stars, with the mass `M1` inside `R`;
beside it an even ball of calm charge, mass `m`, edge `b`, at the distance `d`. If `m d² < M1 b²`, its own pull is
nowhere a match for the galaxy's, and from every place, its own middle too, the way down leads to the stars. -/
theorem too_light_for_a_foot {G : ℝ} (hG : 0 < G) {stars near : List Piece} {s c : Space} {m b R : ℝ}
    (hm : 0 ≤ m) (hb : 0 < b) (hR : 0 < R) (round : ∀ q ∈ stars ++ near, q.c = s)
    (light : m * ‖c - s‖ ^ 2 < inside (stars ++ near) R * b ^ 2) (x : Space) :
    LeadsTo ((Body.mk stars (near ++ [evenBall c m b hm hb])).pull G) x s R := by
  set q := evenBall c m b hm hb with hq
  have hT := (Body.mk stars (near ++ [q])).tame hG.le
  obtain ⟨g, hg⟩ := exists_way hT x
  have hM0 : 0 < inside (stars ++ near) R := by
    have : 0 ≤ m * ‖c - s‖ ^ 2 := by positivity
    exact pos_of_mul_pos_left (this.trans_lt light) (by positivity)
  refine ⟨g, hg, hg.leads hT.continuous hR.le fun y hy => ?_⟩
  have hr : 0 < ‖y - s‖ := hR.trans_le hy
  have e : (Body.mk stars (near ++ [q])).pull G y = pullOf G (stars ++ near) y + q.pull G y := by
    simp only [Body.pull, pullOf_append, pullOf_cons, pullOf_nil, add_zero]; abel
  have h1 := inside_mono (stars ++ near) hR.le hy
  have a1 : inner ℝ (pullOf G (stars ++ near) y) (y - s) = -(G * (inside (stars ++ near) ‖y - s‖ / ‖y - s‖)) := by
    rw [pullOf_about G round, kOf_eq_inside, real_inner_smul_left, real_inner_self_eq_norm_sq]; field_simp
  have a2 : 0 < G * (inside (stars ++ near) ‖y - s‖ / ‖y - s‖) := by
    have := hM0.trans_le h1; positivity
  rw [e, inner_add_left, a1]
  rcases le_or_gt ‖c - s‖ ‖y - s‖ with h | h
  · have := never_pulls_away_outside hG.le q (s := s) (y := y) h
    linarith
  · have h2 : ‖q.pull G y‖ ≤ G * (m / b ^ 2) := by
      have h3 := q.norm_pull_le hG.le y
      have h4 : G * (q.D * q.R) = G * (m / b ^ 2) := by
        show G * (m / b ^ 3 * b) = _; field_simp
      rwa [h4] at h3
    have h3 : inner ℝ (q.pull G y) (y - s) ≤ G * (m / b ^ 2) * ‖y - s‖ :=
      (real_inner_le_norm _ _).trans (mul_le_mul_of_nonneg_right h2 hr.le)
    have h4 : m / b ^ 2 * ‖y - s‖ < inside (stars ++ near) ‖y - s‖ / ‖y - s‖ := by
      rw [lt_div_iff₀ hr, div_mul_eq_mul_div, div_mul_eq_mul_div, div_lt_iff₀ (by positivity)]
      have h5 : m * ‖y - s‖ * ‖y - s‖ ≤ m * ‖c - s‖ ^ 2 := by
        have : ‖y - s‖ ^ 2 ≤ ‖c - s‖ ^ 2 := pow_le_pow_left₀ hr.le h.le 2
        have := mul_le_mul_of_nonneg_left this hm
        linarith [show m * ‖y - s‖ * ‖y - s‖ = m * ‖y - s‖ ^ 2 by ring]
      have h6 := mul_le_mul_of_nonneg_right h1 (sq_nonneg b)
      linarith
    have h7 := mul_lt_mul_of_pos_left h4 hG
    linarith

/-- **A part with a wall of its own has a foot of its own.** `U` any region that leaves the stars out. Whoever
starts in `U` at a potential below all its values on the border of `U` is not led to the stars. -/
theorem wall_of_its_own (b : Body) {G : ℝ} (hG : 0 ≤ G) {x s : Space} {R : ℝ} {U : Set Space} (hx : x ∈ U)
    (wall : ∀ y ∈ frontier U, b.pot G x < b.pot G y) (outside : ∀ y ∈ U, R < ‖y - s‖) :
    ¬ LeadsTo (b.pull G) x s R := by
  rintro ⟨g, hg, T, hT, H⟩
  have h1 := outside _ (hg.barrier_any_shape (b.pot_slope hG) hx wall hT)
  exact absurd (H T (le_refl T)) (not_le.2 h1)

/-- **The halo that stays.** A galaxy round about its stars, and a torn-off part, mass `M2`, within `b` of `p`, in any
arrangement; `d = |p - s|`. If at every distance `r` from the stars, from `R` out to `r₁`, the galaxy pulls harder (by
some `κ`) than the torn-off part can, `M2 / (d - r₁ - b)² + κ ≤ M1(< r) / r²`, then from every place within `r₁` the
way down still leads to the stars. -/
theorem halo_that_stays {G : ℝ} (hG : 0 < G) {stars near torn : List Piece} {s p : Space} {b R r₁ κ : ℝ}
    (round : ∀ q ∈ stars ++ near, q.c = s) (part : ∀ q ∈ torn, ‖q.c - p‖ + q.R ≤ b) (hR : 0 < R) (hr : R ≤ r₁)
    (hκ : 0 < κ) (apart : r₁ + b < ‖p - s‖)
    (stronger : ∀ r, R ≤ r → r ≤ r₁ →
      massOf torn / (‖p - s‖ - r₁ - b) ^ 2 + κ ≤ inside (stars ++ near) r / r ^ 2)
    {x : Space} (hx : ‖x - s‖ ≤ r₁) : LeadsTo ((Body.mk stars (near ++ torn)).pull G) x s R := by
  have hT := (Body.mk stars (near ++ torn)).tame hG.le
  obtain ⟨g, hg⟩ := exists_way hT x
  set δ := ‖p - s‖ - r₁ - b with hδ
  have hδ0 : 0 < δ := by rw [hδ]; linarith
  refine ⟨g, hg, hg.comes_in (κ := G * (κ * R)) (by positivity) hR.le hr hx fun y h1 h2 => ?_⟩
  have hn : 0 < ‖y - s‖ := hR.trans_le h1
  have e1 : (Body.mk stars (near ++ torn)).pull G y = pullOf G (stars ++ near) y + pullOf G torn y := by
    simp only [Body.pull, pullOf_append]; abel
  have far : δ + b ≤ ‖y - p‖ := by
    have h3 : ‖p - s‖ ≤ ‖y - p‖ + ‖y - s‖ := by
      have : p - s = (y - s) - (y - p) := by abel
      rw [this, add_comm]; exact norm_sub_le _ _
    rw [hδ]; linarith
  have a1 : inner ℝ (pullOf G (stars ++ near) y) (y - s) =
      -(G * (inside (stars ++ near) ‖y - s‖ / ‖y - s‖ ^ 2) * ‖y - s‖) := by
    rw [pullOf_about G round, kOf_eq_inside, real_inner_smul_left, real_inner_self_eq_norm_sq]; field_simp
  have a2 := (real_inner_le_norm (pullOf G torn y) (y - s)).trans
    (mul_le_mul_of_nonneg_right (pull_from_afar hG.le hδ0 part far) hn.le)
  have a3 := mul_le_mul_of_nonneg_left (stronger _ h1 h2) (mul_pos hG hn).le
  have a4 := mul_le_mul_of_nonneg_left h1 (mul_pos hG hκ).le
  rw [e1, inner_add_left, a1]
  linarith

/-- The same with one plain demand: `M2 r₁² < M1(< R) (d - r₁ - b)²`. -/
theorem halo_that_stays_plain {G : ℝ} (hG : 0 < G) {stars near torn : List Piece} {s p : Space} {b R r₁ : ℝ}
    (round : ∀ q ∈ stars ++ near, q.c = s) (part : ∀ q ∈ torn, ‖q.c - p‖ + q.R ≤ b) (hR : 0 < R) (hr : R ≤ r₁)
    (apart : r₁ + b < ‖p - s‖)
    (stronger : massOf torn * r₁ ^ 2 < inside (stars ++ near) R * (‖p - s‖ - r₁ - b) ^ 2)
    {x : Space} (hx : ‖x - s‖ ≤ r₁) : LeadsTo ((Body.mk stars (near ++ torn)).pull G) x s R := by
  have hr1 : 0 < r₁ := hR.trans_le hr
  have hδ0 : 0 < ‖p - s‖ - r₁ - b := by linarith
  have gap : 0 < inside (stars ++ near) R / r₁ ^ 2 - massOf torn / (‖p - s‖ - r₁ - b) ^ 2 := by
    rw [sub_pos, div_lt_div_iff₀ (by positivity) (by positivity)]; exact stronger
  refine halo_that_stays hG round part hR hr gap apart (fun r h1 h2 => ?_) hx
  have hr0 : 0 < r := hR.trans_le h1
  have h3 : inside (stars ++ near) R / r₁ ^ 2 ≤ inside (stars ++ near) r / r ^ 2 :=
    div_le_div₀ (inside_nonneg _ hr0.le) (inside_mono _ hR.le h1) (by positivity) (by gcongr)
  linarith

end
end LCC29
