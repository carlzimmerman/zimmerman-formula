import LCC26_Halos

/-!
# LCC26, part 3: one halo is enough

T1 of the frozen page, repaired, in its strongest form: demand (A) is put to ONE round halo of any
shape, and only to the bits that fall straight through its middle. Together with (B) in full and (C)
that leaves one rule for every place whose pull occurs in that halo.

Lean checks mathematics, not nature. LCC26; information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section
open Set Filter Topology

/-! ## 1. The rule and the demands (B) and (C) -/

/-- The rule: motion and depth add up to less than nothing. -/
def rule : Test := fun s W _ => s ^ 2 / 2 + W < 0

/-- **Demand (B)**, no new number: speeds times `l`, depths times `l^2`, the pull as it was, and the
answer stays. (G and a0 alone make no speed.) -/
def NoNewNumber (T : Test) : Prop :=
  ∀ l s W g : ℝ, 0 < l → 0 ≤ s → 0 ≤ g → (T (l * s) (l ^ 2 * W) g ↔ T s W g)

/-- **Demand (C), first half:** somewhere inside, where something pulls, a bit at rest is held.
`G`: the pulls at which this is asked. -/
def HoldsAtRest (G : Set ℝ) (T : Test) : Prop := ∃ g ∈ G, 0 < g ∧ T 0 (-1) g

/-- **Demand (C), second half:** a bit that flies by far away is not held. There is a speed `s` such
that however far out one goes (depth and pull below any `ε`) one still finds a place where a bit that
passes with this speed is not held. -/
def LetsFly (G : Set ℝ) (T : Test) : Prop :=
  ∃ s, 0 < s ∧ ∀ ε, 0 < ε → ∃ W g, -ε < W ∧ W < 0 ∧ 0 < g ∧ g < ε ∧ g ∈ G ∧ ¬ T s W g

/-! ## 2. Two places with the same pull -/

section one
variable {w f : ℝ → ℝ}

theorem Halo.strictMono (h : Halo w f) : StrictMonoOn w (Ici 0) := by
  refine strictMonoOn_of_deriv_pos (convex_Ici 0) h.cont.continuousOn fun r hr => ?_
  rw [interior_Ici] at hr
  rw [(h.slope r).deriv]
  exact h.pulls r hr

/-- In a halo every place is below the far outside. -/
theorem Halo.neg (h : Halo w f) {r : ℝ} (hr : 0 ≤ r) : w r < 0 := by
  have h1 : w r < w (r + 1) := h.strictMono hr (mem_Ici.mpr (by linarith)) (by linarith)
  refine h1.trans_le (ge_of_tendsto h.far ?_)
  filter_upwards [eventually_ge_atTop (r + 1)] with y hy
  exact h.strictMono.monotoneOn (mem_Ici.mpr (by linarith)) (mem_Ici.mpr (by linarith)) hy

theorem Halo.middle_lt (h : Halo w f) {r : ℝ} (hr : 0 < r) : w 0 < w r :=
  h.strictMono (mem_Ici.mpr le_rfl) hr.le hr

/-- Every depth between that of the middle and nil occurs. -/
theorem Halo.place (h : Halo w f) {u : ℝ} (h0 : w 0 ≤ u) (h1 : u < 0) : ∃ r, 0 ≤ r ∧ w r = u := by
  obtain ⟨X, hX, hX0⟩ := ((h.far.eventually (Ioi_mem_nhds h1)).and (eventually_ge_atTop 0)).exists
  obtain ⟨r, hr, hr'⟩ := intermediate_value_Icc hX0 h.cont.continuousOn ⟨h0, le_of_lt hX⟩
  exact ⟨r, hr.1, hr'⟩

/-- Every pull between nil and one that occurs, occurs. -/
theorem Halo.pull_occurs (h : Halo w f) {r g : ℝ} (hr : 0 < r) (hg : 0 < g) (hgr : g ≤ f r) :
    ∃ y, 0 < y ∧ f y = g := by
  obtain ⟨y, hy, hy'⟩ := intermediate_value_Icc hr.le h.cont_pull.continuousOn
    (show g ∈ Icc (f 0) (f r) from ⟨by rw [h.pull_middle]; exact hg.le, hgr⟩)
  refine ⟨y, lt_of_le_of_ne hy.1 ?_, hy'⟩
  rintro rfl
  rw [h.pull_middle] at hy'
  exact hg.ne hy'

/-- **Two places with the same pull.** For every large enough ratio `q` a halo has one place inside and
one farther out where the pull is the same and the depth is `q` times as great. The inner one may be
asked to be deeper than any given `u` above the depth of the middle. Any shape does this: the pull is
nil at the middle and nil far out. -/
theorem Halo.two_places (h : Halo w f) {u : ℝ} (hu0 : w 0 < u) (hu1 : u < 0) :
    ∃ q0, 1 < q0 ∧ ∀ q, q0 ≤ q → ∃ r1 r2, 0 < r1 ∧ 0 < r2 ∧ w r1 = q * w r2 ∧ f r1 = f r2 ∧
      w r1 ≤ u := by
  have hmono := h.strictMono
  have hw0 : w 0 < 0 := h.neg le_rfl
  -- the place as a function of the depth, continuous
  have : OrdConnected (w '' Ici 0) := (isPreconnected_Ici.image w h.cont.continuousOn).ordConnected
  let φ := hmono.orderIso w (Ici 0)
  have cφ : Continuous φ.symm := φ.symm.continuous
  classical
  let pl : ℝ → ℝ := fun y => if hy : y ∈ w '' Ici 0 then (φ.symm ⟨y, hy⟩ : ℝ) else 0
  have hmem : ∀ y, w 0 ≤ y → y < 0 → y ∈ w '' Ici 0 := by
    intro y hy0 hy1
    obtain ⟨r, hr, hr'⟩ := h.place hy0 hy1
    exact ⟨r, hr, hr'⟩
  have pl0 : ∀ y, y ∈ w '' Ici 0 → 0 ≤ pl y := by
    intro y hy
    simp only [pl, hy, dite_true]
    exact (φ.symm ⟨y, hy⟩).2
  have plw : ∀ y, y ∈ w '' Ici 0 → w (pl y) = y := by
    intro y hy
    simp only [pl, hy, dite_true]
    exact congrArg Subtype.val (φ.apply_symm_apply ⟨y, hy⟩)
  have cpl : ContinuousOn pl (w '' Ici 0) := by
    rw [continuousOn_iff_continuous_domRestrict]
    have : (w '' Ici 0).domRestrict pl = fun y => (φ.symm y : ℝ) := by
      funext y
      simp only [Set.domRestrict_apply, pl, y.2, dite_true]
    rw [this]
    exact continuous_subtype_val.comp cφ
  -- the inner end: the place of depth `u`; the far pull is weaker than the pull there
  obtain ⟨r0, hr0, hr0u⟩ := h.place hu0.le hu1
  have hr0' : 0 < r0 := by
    refine lt_of_le_of_ne hr0 ?_
    rintro rfl
    exact hu0.ne hr0u
  have hfr0 := h.pulls r0 hr0'
  obtain ⟨X, hX⟩ := eventually_atTop.mp (h.far_pull.eventually (Iio_mem_nhds hfr0))
  set X1 := max X 0 with hX1
  have hX10 : 0 ≤ X1 := le_max_right _ _
  have hwX : w X1 < 0 := h.neg hX10
  refine ⟨max 2 (u / w X1), lt_of_lt_of_le one_lt_two (le_max_left _ _), fun q hq => ?_⟩
  have hq2 : 2 ≤ q := (le_max_left _ _).trans hq
  have hq0 : 0 < q := by linarith
  have hqu : w X1 ≤ u / q := by
    have h1 : u / w X1 ≤ q := (le_max_right _ _).trans hq
    rw [le_div_iff₀ hq0]
    have h2 := mul_le_mul_of_nonpos_right h1 hwX.le
    rw [div_mul_cancel₀ _ hwX.ne] at h2
    linarith
  have hrange : ∀ r ∈ Icc 0 r0, w r / q ∈ w '' Ici 0 := by
    intro r hr
    have h1 := h.neg hr.1
    have h2 : w 0 ≤ w r := hmono.monotoneOn (mem_Ici.mpr le_rfl) hr.1 hr.1
    refine hmem _ ?_ (div_neg_of_neg_of_pos h1 hq0)
    rw [le_div_iff₀ hq0]
    nlinarith
  have hcont : ContinuousOn (fun r => f r - f (pl (w r / q))) (Icc 0 r0) := by
    refine h.cont_pull.continuousOn.sub (h.cont_pull.comp_continuousOn ?_)
    exact cpl.comp (h.cont.continuousOn.div_const q) hrange
  have hleft : f 0 - f (pl (w 0 / q)) ≤ 0 := by
    have h1 := hrange 0 ⟨le_rfl, hr0⟩
    rw [h.pull_middle]
    rcases (pl0 _ h1).eq_or_lt with h2 | h2
    · rw [← h2, h.pull_middle]; norm_num
    · linarith [h.pulls _ h2]
  have hright : 0 ≤ f r0 - f (pl (w r0 / q)) := by
    have h1 := hrange r0 ⟨hr0, le_rfl⟩
    have h2 : X1 ≤ pl (w r0 / q) := by
      by_contra hc
      push Not at hc
      have h3 := hmono (pl0 _ h1) hX10 hc
      rw [plw _ h1, hr0u] at h3
      linarith
    have h3 := hX (pl (w r0 / q)) ((le_max_left _ _).trans h2)
    have h4 : f (pl (w r0 / q)) < f r0 := h3
    linarith
  obtain ⟨r1, hr1, hr1'⟩ := intermediate_value_Icc hr0 hcont
    (show (0 : ℝ) ∈ Icc _ _ from ⟨hleft, hright⟩)
  have hr1e : f r1 = f (pl (w r1 / q)) := by
    have : f r1 - f (pl (w r1 / q)) = 0 := hr1'
    linarith
  have hm1 := hrange r1 hr1
  have hw1 := h.neg hr1.1
  have h2pos : 0 < pl (w r1 / q) := by
    refine lt_of_le_of_ne (pl0 _ hm1) fun hc => ?_
    have h3 := plw _ hm1
    rw [← hc] at h3
    have h4 : w 0 ≤ w r1 := hmono.monotoneOn (mem_Ici.mpr le_rfl) hr1.1 hr1.1
    have h5 : w 0 * q = w r1 := by rw [h3]; field_simp
    nlinarith
  have h1pos : 0 < r1 := by
    refine lt_of_le_of_ne hr1.1 fun hc => ?_
    rw [← hc, h.pull_middle] at hr1e
    rw [← hc] at h2pos
    exact (h.pulls _ h2pos).ne hr1e
  refine ⟨r1, pl (w r1 / q), h1pos, h2pos, ?_, hr1e, ?_⟩
  · rw [plw _ hm1]; field_simp
  · rw [← hr0u]; exact hmono.monotoneOn hr1.1 hr0 hr1.2

/-! ## 3. What one halo leaves open -/

/-- The test at the middle of the halo, as a yes or no on energies. -/
private def mid (T : Test) (w : ℝ → ℝ) (e : ℝ) : Prop := T (√(2 * (e - w 0))) (w 0) 0

private lemma link_mid (h : Halo w f) {T : Test} (hA : SameAlongFalls {pot (E := Space) w} T)
    {r s : ℝ} (hr : 0 < r) (hs : 0 ≤ s) : T s (w r) (f r) ↔ mid T w (s ^ 2 / 2 + w r) := by
  have := h.link hA hr hs fun y hy _ => h.pulls y hy
  rw [this, mid]
  have : s ^ 2 + 2 * (w r - w 0) = 2 * (s ^ 2 / 2 + w r - w 0) := by ring
  rw [this]

private lemma mid_scale (h : Halo w f) {T : Test} (hA : SameAlongFalls {pot (E := Space) w} T)
    (hB : NoNewNumber T) {u : ℝ} (hu0 : w 0 < u) (hu1 : u < 0) :
    ∃ q0, 1 < q0 ∧ ∀ q, q0 ≤ q → ∀ e, u ≤ q * e → (mid T w e ↔ mid T w (q * e)) := by
  obtain ⟨q0, hq0, H⟩ := h.two_places hu0 hu1
  refine ⟨q0, hq0, fun q hq e he => ?_⟩
  obtain ⟨r1, r2, hr1, hr2, hw, hf, hwu⟩ := H q hq
  have hqpos : 0 < q := by linarith
  have he2 : w r2 ≤ e := by
    have : q * w r2 ≤ q * e := by rw [← hw]; exact hwu.trans he
    exact le_of_mul_le_mul_left this hqpos
  set s := √(2 * (e - w r2)) with hs
  have hs2 : s ^ 2 = 2 * (e - w r2) := Real.sq_sqrt (by linarith)
  have h1 := link_mid h hA hr2 (Real.sqrt_nonneg (2 * (e - w r2)))
  rw [← hs, hs2] at h1
  have hl2 : √q ^ 2 = q := Real.sq_sqrt hqpos.le
  have h2 := hB (√q) s (w r2) (f r2) (Real.sqrt_pos.mpr hqpos) (Real.sqrt_nonneg _)
    (h.pulls r2 hr2).le
  rw [hl2, ← hw, ← hf] at h2
  have h3 := link_mid h hA hr1 (mul_nonneg (Real.sqrt_nonneg q) (Real.sqrt_nonneg (2 * (e - w r2))))
  rw [← hs, mul_pow, hl2, hs2] at h3
  have e1 : 2 * (e - w r2) / 2 + w r2 = e := by ring
  have e2 : q * (2 * (e - w r2)) / 2 + w r1 = q * e := by rw [hw]; ring
  rw [e1] at h1
  rw [e2] at h3
  rw [← h1, ← h3, ← hf]
  exact h2.symm

/-- Energies of the same sign get the same answer. -/
private lemma mid_sign (h : Halo w f) {T : Test} (hA : SameAlongFalls {pot (E := Space) w} T)
    (hB : NoNewNumber T) {e e' : ℝ} (he : w 0 < e) (he' : w 0 < e')
    (hs : (0 < e ∧ 0 < e') ∨ (e < 0 ∧ e' < 0)) : mid T w e ↔ mid T w e' := by
  have hw0 : w 0 < 0 := h.neg le_rfl
  rcases hs with ⟨h1, h2⟩ | ⟨h1, h2⟩
  · obtain ⟨q0, hq0, H⟩ := mid_scale h hA hB (u := w 0 / 2) (by linarith) (by linarith)
    set m := min e e' / q0 with hm
    have hq0' : 0 < q0 := by linarith
    have hm0 : 0 < m := div_pos (lt_min h1 h2) hq0'
    have key : ∀ y, 0 < y → min e e' ≤ y → (mid T w m ↔ mid T w y) := by
      intro y hy hmy
      have h3 : q0 ≤ y / m := by
        rw [le_div_iff₀ hm0, hm]
        have : q0 * (min e e' / q0) = min e e' := by field_simp
        linarith
      have h4 : y / m * m = y := by field_simp
      have := H (y / m) h3 m (by rw [h4]; linarith)
      rwa [h4] at this
    exact (key e h1 (min_le_left _ _)).symm.trans (key e' h2 (min_le_right _ _))
  · obtain ⟨q0, hq0, H⟩ := mid_scale h hA hB (u := min e e') (lt_min he he') (min_lt_of_left_lt h1)
    set m := max e e' / q0 with hm
    have hq0' : 0 < q0 := by linarith
    have hm0 : m < 0 := div_neg_of_neg_of_pos (max_lt h1 h2) hq0'
    have key : ∀ y, y ≤ max e e' → min e e' ≤ y → (mid T w m ↔ mid T w y) := by
      intro y hmy hmy'
      have h3 : q0 ≤ y / m := by
        rw [le_div_iff_of_neg hm0, hm]
        have : q0 * (max e e' / q0) = max e e' := by field_simp
        linarith
      have h4 : y / m * m = y := by
        have := hm0.ne
        field_simp
      have := H (y / m) h3 m (by rw [h4]; exact hmy')
      rwa [h4] at this
    exact (key e (le_max_left _ _) (min_le_left _ _)).symm.trans
      (key e' (le_max_right _ _) (min_le_right _ _))

/-- Every bit that is not at rest where nothing pulls is read off at the middle of the halo, at an
energy of the same sign. -/
private lemma read_mid (h : Halo w f) {T : Test} (hA : SameAlongFalls {pot (E := Space) w} T)
    (hB : NoNewNumber T) {s W r : ℝ} (hs : 0 ≤ s) (hW : W < 0) (hr : 0 ≤ r) (hlive : 0 < s ∨ 0 < r) :
    ∃ k, 0 < k ∧ w 0 < k * (s ^ 2 / 2 + W) ∧ (T s W (f r) ↔ mid T w (k * (s ^ 2 / 2 + W))) := by
  have hwr := h.neg hr
  have hk : 0 < w r / W := div_pos_of_neg_of_neg hwr hW
  have hl2 : √(w r / W) ^ 2 = w r / W := Real.sq_sqrt hk.le
  have hl : 0 < √(w r / W) := Real.sqrt_pos.mpr hk
  have hkW : w r / W * W = w r := by have := hW.ne; field_simp
  have hfr : 0 ≤ f r := by
    rcases hr.eq_or_lt with h0 | h0
    · rw [← h0, h.pull_middle]
    · exact (h.pulls r h0).le
  have h1 := hB (√(w r / W)) s W (f r) hl hs hfr
  rw [hl2, hkW] at h1
  have hen : (√(w r / W) * s) ^ 2 / 2 + w r = w r / W * (s ^ 2 / 2 + W) := by
    rw [mul_pow, hl2, mul_add, hkW]; ring
  refine ⟨w r / W, hk, ?_, ?_⟩
  · rw [← hen]
    rcases hr.eq_or_lt with h0 | h0
    · have hs' : 0 < s := by rcases hlive with h2 | h2 <;> [exact h2; exact absurd h0 h2.ne]
      subst h0
      have : 0 < (√(w 0 / W) * s) ^ 2 := pow_pos (mul_pos hl hs') 2
      linarith
    · have := h.middle_lt h0
      have : 0 ≤ (√(w r / W) * s) ^ 2 := sq_nonneg _
      linarith
  · rw [← h1, ← hen]
    rcases hr.eq_or_lt with h0 | h0
    · rw [← h0, h.pull_middle, mid]
      have h2 : 2 * ((√(w 0 / W) * s) ^ 2 / 2 + w 0 - w 0) = (√(w 0 / W) * s) ^ 2 := by ring
      rw [h2, Real.sqrt_sq (mul_nonneg (Real.sqrt_nonneg _) hs)]
    · exact link_mid h hA h0 (mul_nonneg (Real.sqrt_nonneg _) hs)

/-- **T1, strongest form. One halo is enough.** Take ONE round halo, of whatever shape. Let a test
- (A) give the same answer at all times to every bit that falls straight through its middle,
- (B) have no new number in it,
- (C) hold some bit at rest, and not some bit that flies by far away.
Then at every pull that occurs in this halo, for every depth and every speed, it is the rule
`s^2/2 + W < 0`. Left out are `s^2/2 + W = 0` and the bit at rest where nothing pulls. -/
theorem one_halo_is_enough (h : Halo w f) {T : Test} (hA : SameAlongFalls {pot (E := Space) w} T)
    (hB : NoNewNumber T) (hC1 : HoldsAtRest (f '' Ioi 0) T) (hC2 : LetsFly (f '' Ioi 0) T)
    {s W r : ℝ} (hs : 0 ≤ s) (hW : W < 0) (hr : 0 ≤ r) (hlive : 0 < s ∨ 0 < r)
    (he : s ^ 2 / 2 + W ≠ 0) : T s W (f r) ↔ s ^ 2 / 2 + W < 0 := by
  obtain ⟨_, ⟨r1, hr1, rfl⟩, _, h1⟩ := hC1
  obtain ⟨s2, hs2, h2⟩ := hC2
  obtain ⟨W2, _, hW2, hW2', _, _, ⟨r2, hr2, rfl⟩, h3⟩ := h2 (s2 ^ 2 / 2) (by positivity)
  obtain ⟨k1, hk1, hk1', e1⟩ := read_mid h hA hB (s := 0) (W := -1) le_rfl (by norm_num)
    (le_of_lt hr1) (Or.inr hr1)
  obtain ⟨k2, hk2, hk2', e2⟩ := read_mid h hA hB hs2.le hW2' (le_of_lt hr2) (Or.inl hs2)
  obtain ⟨k, hk, hk', e⟩ := read_mid h hA hB hs hW hr hlive
  rw [e]
  constructor
  · intro hT
    by_contra hc
    have hpos : 0 < s ^ 2 / 2 + W := lt_of_le_of_ne (not_lt.mp hc) (Ne.symm he)
    have hpos2 : 0 < s2 ^ 2 / 2 + W2 := by linarith
    exact h3 (e2.mpr ((mid_sign h hA hB hk' hk2' (Or.inl ⟨by positivity, by positivity⟩)).mp hT))
  · intro hneg
    refine (mid_sign h hA hB hk' hk1' (Or.inr ⟨mul_neg_of_pos_of_neg hk hneg, ?_⟩)).mpr (e1.mp h1)
    have : k1 * ((0 : ℝ) ^ 2 / 2 + -1) = -k1 := by ring
    rw [this]; linarith

end one

/-! ## 4. One halo for every strength of pull; all even balls -/

/-- **T1 for a class of halos.** It is enough that every strength of pull occurs in some halo of the
class. Then the test is the rule for every bit with `W < 0`, but at `s^2/2 + W = 0` and for the bit at
rest where nothing pulls. The halos may have any shapes. -/
theorem one_rule {C : Set (Space → ℝ)}
    (rich : ∀ g, 0 < g → ∃ w f : ℝ → ℝ, Halo w f ∧ pot w ∈ C ∧ ∃ r, 0 < r ∧ g ≤ f r)
    {T : Test} (hA : SameAlongFalls C T) (hB : NoNewNumber T) (hC1 : HoldsAtRest univ T)
    (hC2 : LetsFly univ T) {s W g : ℝ} (hs : 0 ≤ s) (hW : W < 0) (hg : 0 ≤ g)
    (hlive : 0 < s ∨ 0 < g) (he : s ^ 2 / 2 + W ≠ 0) : T s W g ↔ s ^ 2 / 2 + W < 0 := by
  -- the second half of (C) holds in every halo, since every weak pull occurs in every halo
  have fly : ∀ w f : ℝ → ℝ, Halo w f → LetsFly (f '' Ioi 0) T := by
    intro w f h
    obtain ⟨s2, hs2, H⟩ := hC2
    refine ⟨s2, hs2, fun ε hε => ?_⟩
    obtain ⟨W2, g2, a1, a2, a3, a4, _, a5⟩ := H (min ε (f 1)) (lt_min hε (h.pulls 1 one_pos))
    obtain ⟨y, hy, hy'⟩ := h.pull_occurs one_pos a3 (a4.le.trans (min_le_right _ _))
    exact ⟨W2, g2, by linarith [min_le_left ε (f 1)], a2, a3, a4.trans_le (min_le_left _ _),
      ⟨y, hy, hy'⟩, a5⟩
  -- the first half holds in one halo, so it holds at weak pulls, so in every halo
  have rest : ∀ w f : ℝ → ℝ, Halo w f → HoldsAtRest (f '' Ioi 0) T := by
    intro w f h
    obtain ⟨g1, _, hg1, h1⟩ := hC1
    obtain ⟨w1, f1, hh1, hm1, r1, hr1, hgr1⟩ := rich g1 hg1
    obtain ⟨y1, hy1, hy1'⟩ := hh1.pull_occurs hr1 hg1 hgr1
    have hA1 : SameAlongFalls {pot (E := Space) w1} T := hA.mono (singleton_subset_iff.mpr hm1)
    set g0 := min (f 1) (f1 1) with hg0
    have hg0' : 0 < g0 := lt_min (h.pulls 1 one_pos) (hh1.pulls 1 one_pos)
    obtain ⟨y, hy, hy'⟩ := h.pull_occurs one_pos hg0' (min_le_left _ _)
    obtain ⟨z, hz, hz'⟩ := hh1.pull_occurs one_pos hg0' (min_le_right _ _)
    refine ⟨g0, ⟨y, hy, hy'⟩, hg0', ?_⟩
    rw [← hz']
    refine (one_halo_is_enough hh1 hA1 hB ⟨g1, ⟨y1, hy1, hy1'⟩, hg1, h1⟩ (fly w1 f1 hh1) le_rfl
      (by norm_num) hz.le (Or.inr hz) (by norm_num)).mpr (by norm_num)
  obtain ⟨w, f, h, hm, r, hr, hgr⟩ := rich (max g 1) (lt_max_of_lt_right one_pos)
  have hA' : SameAlongFalls {pot (E := Space) w} T := hA.mono (singleton_subset_iff.mpr hm)
  rcases hg.eq_or_lt with h0 | h0
  · have hs' : 0 < s := by rcases hlive with h2 | h2 <;> [exact h2; exact absurd h0 h2.ne]
    have h3 := one_halo_is_enough h hA' hB (rest w f h) (fly w f h) hs hW le_rfl (Or.inl hs') he
    subst h0
    rwa [h.pull_middle] at h3
  · obtain ⟨y, hy, hy'⟩ := h.pull_occurs hr h0 ((le_max_left _ _).trans hgr)
    rw [← hy']
    exact one_halo_is_enough h hA' hB (rest w f h) (fly w f h) hs hW hy.le (Or.inr hy) he

/-- All even balls with their outside contain every strength of pull. So do the balls of radius 1. -/
theorem balls_rich (g : ℝ) (hg : 0 < g) :
    ∃ w f : ℝ → ℝ, Halo w f ∧ (pot w : Space → ℝ) ∈ allBalls ∧ ∃ r, 0 < r ∧ g ≤ f r := by
  refine ⟨ballW g 1, ballF g 1, ball_halo hg one_pos, ⟨g, 1, hg, one_pos, rfl⟩, 1, one_pos, ?_⟩
  rw [ballF_out one_pos le_rfl]; simp

/-- **T1 as it was asked for, repaired: real round halos,** even balls of charge with their outside, of
any mass and size, in space, motions for all times. -/
theorem one_rule_even_balls {T : Test} (hA : SameAlongOrbits allBalls T) (hB : NoNewNumber T)
    (hC1 : HoldsAtRest univ T) (hC2 : LetsFly univ T) {s W g : ℝ} (hs : 0 ≤ s) (hW : W < 0)
    (hg : 0 ≤ g) (hlive : 0 < s ∨ 0 < g) (he : s ^ 2 / 2 + W ≠ 0) :
    T s W g ↔ s ^ 2 / 2 + W < 0 :=
  one_rule balls_rich hA.falls hB hC1 hC2 hs hW hg hlive he

/-- **One even ball decides every place whose pull is not stronger than at its surface.** -/
theorem one_ball_is_enough {μ R : ℝ} (hμ : 0 < μ) (hR : 0 < R) {T : Test}
    (hA : SameAlongFalls {evenBall μ R} T) (hB : NoNewNumber T)
    (hC1 : HoldsAtRest (Iic (μ / R ^ 2)) T) (hC2 : LetsFly univ T) {s W g : ℝ} (hs : 0 ≤ s)
    (hW : W < 0) (hg : 0 ≤ g) (hgR : g ≤ μ / R ^ 2) (hlive : 0 < s ∨ 0 < g)
    (he : s ^ 2 / 2 + W ≠ 0) : T s W g ↔ s ^ 2 / 2 + W < 0 := by
  have h := ball_halo hμ hR
  have hsurf : ballF μ R R = μ / R ^ 2 := ballF_out hR le_rfl
  have occ : ∀ g, 0 < g → g ≤ μ / R ^ 2 → ∃ y, 0 < y ∧ ballF μ R y = g := fun g h1 h2 =>
    h.pull_occurs hR h1 (by rw [hsurf]; exact h2)
  have c1 : HoldsAtRest (ballF μ R '' Ioi 0) T := by
    obtain ⟨g1, h1, h2, h3⟩ := hC1
    obtain ⟨y, hy, hy'⟩ := occ g1 h2 h1
    exact ⟨g1, ⟨y, hy, hy'⟩, h2, h3⟩
  have c2 : LetsFly (ballF μ R '' Ioi 0) T := by
    obtain ⟨s2, hs2, H⟩ := hC2
    refine ⟨s2, hs2, fun ε hε => ?_⟩
    obtain ⟨W2, g2, a1, a2, a3, a4, _, a5⟩ := H (min ε (μ / R ^ 2)) (lt_min hε (by positivity))
    obtain ⟨y, hy, hy'⟩ := occ g2 a3 (a4.le.trans (min_le_right _ _))
    exact ⟨W2, g2, by linarith [min_le_left ε (μ / R ^ 2)], a2, a3, a4.trans_le (min_le_left _ _),
      ⟨y, hy, hy'⟩, a5⟩
  rcases hg.eq_or_lt with h0 | h0
  · have hs' : 0 < s := by rcases hlive with h2 | h2 <;> [exact h2; exact absurd h0 h2.ne]
    have h3 := one_halo_is_enough h hA hB c1 c2 hs hW le_rfl (Or.inl hs') he
    subst h0
    rwa [h.pull_middle] at h3
  · obtain ⟨y, hy, hy'⟩ := occ g h0 hgR
    rw [← hy']
    exact one_halo_is_enough h hA hB c1 c2 hs hW hy.le (Or.inr hy) he

/-! ## 5. The rule itself meets every demand -/

/-- (A) for every class of steady potentials that have slopes, round or not. -/
theorem rule_meets_A {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] [CompleteSpace E]
    {C : Set (E → ℝ)} (hC : ∀ W ∈ C, Differentiable ℝ W) : SameAlongOrbits C rule :=
  energy_test_meets_A (fun e => e < 0) hC

theorem rule_meets_B : NoNewNumber rule := by
  intro l s W g hl _ _
  unfold rule
  have h1 : (l * s) ^ 2 / 2 + l ^ 2 * W = l ^ 2 * (s ^ 2 / 2 + W) := by ring
  rw [h1]
  have h2 : 0 < l ^ 2 := by positivity
  constructor
  · intro h; by_contra hc; push Not at hc; nlinarith [mul_nonneg h2.le hc]
  · intro h; exact mul_neg_of_pos_of_neg h2 h

theorem rule_meets_C1 {G : Set ℝ} {g : ℝ} (hg : g ∈ G) (h0 : 0 < g) : HoldsAtRest G rule :=
  ⟨g, hg, h0, by unfold rule; norm_num⟩

theorem rule_meets_C2 {G : Set ℝ} (hG : ∀ ε, 0 < ε → ∃ g ∈ G, 0 < g ∧ g < ε) : LetsFly G rule := by
  refine ⟨1, one_pos, fun ε hε => ?_⟩
  obtain ⟨g, h1, h2, h3⟩ := hG ε hε
  refine ⟨-(min ε 1 / 2), g, ?_, ?_, h2, h3, h1, ?_⟩
  · have := min_le_left ε 1
    have : 0 < min ε 1 := lt_min hε one_pos
    linarith
  · have : 0 < min ε 1 := lt_min hε one_pos
    linarith
  · unfold rule
    have := min_le_right ε 1
    push Not
    linarith

theorem allBalls_differentiable : ∀ W ∈ allBalls, Differentiable ℝ W := by
  rintro _ ⟨μ, R, hμ, hR, rfl⟩
  exact (ball_round hμ.le hR).differentiable

/-- **The demands can be met:** the rule meets all of them, on all even balls. So the theorems above do
not speak of nothing. -/
theorem demands_can_be_met : SameAlongOrbits allBalls rule ∧ NoNewNumber rule ∧
    HoldsAtRest univ rule ∧ LetsFly univ rule :=
  ⟨rule_meets_A allBalls_differentiable, rule_meets_B, rule_meets_C1 (mem_univ 1) one_pos,
    rule_meets_C2 fun ε hε => ⟨ε / 2, mem_univ _, by linarith, by linarith⟩⟩

/-- The same for one halo of any shape: the demands of `one_halo_is_enough` can be met in every one. -/
theorem one_halo_demands_can_be_met {w f : ℝ → ℝ} (h : Halo w f) :
    SameAlongFalls {pot (E := Space) w} rule ∧ NoNewNumber rule ∧ HoldsAtRest (f '' Ioi 0) rule ∧
      LetsFly (f '' Ioi 0) rule := by
  refine ⟨(rule_meets_A ?_).falls, rule_meets_B, rule_meets_C1 ⟨1, mem_Ioi.mpr one_pos, rfl⟩ (h.pulls 1 one_pos),
    rule_meets_C2 fun ε hε => ?_⟩
  · rintro _ rfl; exact h.differentiable
  · have h1 : 0 < min (ε / 2) (f 1) := lt_min (by linarith) (h.pulls 1 one_pos)
    obtain ⟨y, hy, hy'⟩ := h.pull_occurs one_pos h1 (min_le_right _ _)
    exact ⟨_, ⟨y, hy, hy'⟩, h1, by linarith [min_le_left (ε / 2) (f 1)]⟩

end
end LCC26
