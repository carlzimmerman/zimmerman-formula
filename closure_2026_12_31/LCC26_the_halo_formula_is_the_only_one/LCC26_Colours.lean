import Mathlib

/-!
# LCC26, part 6 (T3): an action alone can never make two halos one

Each bit of the cold field carries a unit vector `z` in `ℂ^K`, its colour; two bits are of one halo if
their colours agree up to a phase. The cold charge at the site `i` is `n_i = Σ m z z†`. The bits turn by
`i η dz/dt = Y_i z`, with `Y_i` the slope of an energy that reads the charges alone.

Lean checks mathematics, not nature. LCC26; information only; adopts nothing; moves no gate word;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
-/

namespace LCC26
noncomputable section
open Set Filter Topology Matrix
open scoped ComplexOrder

variable {K S B : Type*} [Fintype K] [DecidableEq K] [Fintype S] [DecidableEq S] [Fintype B]

/-! ## 1. The words of the statement -/

/-- Cold charge of unit mass in the colour `z`: the matrix `z z†`. -/
def colour (z : K → ℂ) : Matrix K K ℂ := vecMulVec z (star z)

/-- The cold charge at the site `i`: the bits that are there, each with its mass and colour. -/
def dens (m : B → ℝ) (site : B → S) (z : B → K → ℂ) (i : S) : Matrix K K ℂ :=
  ∑ b, if site b = i then m b • colour (z b) else 0

/-- All cold charge together, `Q`. -/
def total (m : B → ℝ) (z : B → K → ℂ) : Matrix K K ℂ := ∑ b, m b • colour (z b)

/-- What an energy of the cold charge reads: one Hermitian matrix at each site. -/
def Herm (K S : Type*) : Set (S → Matrix K K ℂ) := {n | ∀ i, (n i).IsHermitian}

/-- The energy treats all colours alike: one turn `U` of all colours at once leaves it as it was. -/
def AllColoursAlike (E : (S → Matrix K K ℂ) → ℝ) : Prop :=
  ∀ U ∈ unitaryGroup K ℂ, ∀ n ∈ Herm K S, E (fun i => U * n i * Uᴴ) = E n

/-- `Y` is the slope of `E` at `n`: one Hermitian matrix at each site, with `dE = Σ_i tr (Y_i dn_i)`. -/
def IsSlope (E : (S → Matrix K K ℂ) → ℝ) (n Y : S → Matrix K K ℂ) : Prop :=
  Y ∈ Herm K S ∧ ∃ L : (S → Matrix K K ℂ) →L[ℝ] ℝ,
    HasFDerivWithinAt E L (Herm K S) n ∧ ∀ X ∈ Herm K S, L X = ∑ i, (trace (Y i * X i)).re

/-- **The law.** At every time each bit turns by `i η dz/dt = Y z`, `Y` the slope of the energy at the site
where the bit is. The sites of the bits and the energy may change with time in any way. -/
def Turning (η : ℝ) (m : B → ℝ) (site : ℝ → B → S) (E : ℝ → (S → Matrix K K ℂ) → ℝ)
    (z : ℝ → B → K → ℂ) : Prop :=
  ∀ t, ∃ Y, IsSlope (E t) (dens m (site t) (z t)) Y ∧ ∀ b, ∃ z' : K → ℂ,
    HasDerivAt (fun τ => z τ b) z' t ∧ (Complex.I * η) • z' = Y (site t b) *ᵥ z t b

/-! ## 2. The slopes of an energy that treats all colours alike -/

omit [Fintype K] [DecidableEq K] in
theorem colour_herm (z : K → ℂ) : (colour z).IsHermitian := by
  unfold colour Matrix.IsHermitian
  rw [conjTranspose_vecMulVec, star_star]

omit [Fintype K] [DecidableEq K] [Fintype S] in
theorem dens_herm (m : B → ℝ) (site : B → S) (z : B → K → ℂ) : dens m site z ∈ Herm K S := by
  intro i
  unfold dens Matrix.IsHermitian
  rw [conjTranspose_sum]
  refine Finset.sum_congr rfl fun b _ => ?_
  split_ifs
  · rw [conjTranspose_smul, (colour_herm (z b)).eq, star_trivial]
  · exact conjTranspose_zero

section
open scoped Matrix.Norms.L2Operator

omit [DecidableEq S] in
/-- **Key step.** If the energy does not change when all colours are turned together, then its slopes and
the charges obey `Σ_i (Y_i n_i - n_i Y_i) = 0`. -/
theorem slopes_commute_in_sum {E : (S → Matrix K K ℂ) → ℝ} (hE : AllColoursAlike E)
    {n Y : S → Matrix K K ℂ} (hn : n ∈ Herm K S) (hY : IsSlope E n Y) :
    ∑ i, (Y i * n i - n i * Y i) = 0 := by
  obtain ⟨hY1, L, hL, hL'⟩ := hY
  set C : Matrix K K ℂ := ∑ i, (Y i * n i - n i * Y i) with hC
  have hCs : Cᴴ = -C := by
    rw [hC, conjTranspose_sum, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [conjTranspose_sub, conjTranspose_mul, conjTranspose_mul, (hY1 i).eq, (hn i).eq]
    abel
  -- turn all colours by exp (s C)
  set U : ℝ → Matrix K K ℂ := fun s => NormedSpace.exp (s • C) with hU
  have hUu : ∀ s, U s ∈ unitaryGroup K ℂ := by
    intro s
    let _ : NormedAlgebra ℚ (Matrix K K ℂ) := NormedAlgebra.restrictScalars ℚ ℂ (Matrix K K ℂ)
    refine NormedSpace.exp_mem_unitary_of_mem_skewAdjoint ?_
    rw [skewAdjoint.mem_iff, star_smul, star_trivial, star_eq_conjTranspose, hCs, smul_neg]
  have hU0 : U 0 = 1 := by rw [hU]; simp
  have hUd : HasDerivAt U C 0 := by
    have := hasDerivAt_exp_smul_const (𝕂 := ℝ) C 0
    simpa using this
  have hUd' : HasDerivAt (fun s => (U s)ᴴ) (-C) 0 := by
    have := hUd.star
    rw [star_eq_conjTranspose, hCs] at this
    exact this
  have hγ : HasDerivAt (fun s i => U s * n i * (U s)ᴴ) (fun i => C * n i - n i * C) 0 := by
    rw [hasDerivAt_pi]
    intro i
    have := (hUd.mul_const (n i)).fun_mul hUd'
    refine this.congr_deriv ?_
    simp only [hU0, conjTranspose_one, mul_one, one_mul, mul_neg]
    abel
  have hmem : ∀ s, (fun i => U s * n i * (U s)ᴴ) ∈ Herm K S := by
    intro s i
    exact isHermitian_mul_mul_conjTranspose (U s) (hn i)
  have h0 : (fun i => U 0 * n i * (U 0)ᴴ) = n := by
    funext i; rw [hU0, conjTranspose_one, one_mul, mul_one]
  have hcomp := hL.comp_hasDerivAt_of_eq (f := fun s i => U s * n i * (U s)ᴴ) (0 : ℝ) hγ
    (Eventually.of_forall hmem) h0.symm
  have hconst : (E ∘ fun s i => U s * n i * (U s)ᴴ) = fun _ => E n := by
    funext s; exact hE (U s) (hUu s) n hn
  rw [hconst] at hcomp
  have hzero := hcomp.unique (hasDerivAt_const (0 : ℝ) (E n))
  have hX : (fun i => C * n i - n i * C) ∈ Herm K S := by
    intro i
    show (C * n i - n i * C)ᴴ = C * n i - n i * C
    rw [conjTranspose_sub, conjTranspose_mul, conjTranspose_mul, (hn i).eq, hCs]
    rw [mul_neg, neg_mul]; abel
  rw [hL' _ hX, ← Complex.re_sum] at hzero
  have htr : ∑ i, trace (Y i * (C * n i - n i * C)) = trace (Cᴴ * C) := by
    have h1 : ∀ i, trace (Y i * (C * n i - n i * C)) = -trace ((Y i * n i - n i * Y i) * C) := by
      intro i
      rw [mul_sub, sub_mul, trace_sub, trace_sub, ← mul_assoc, ← mul_assoc, trace_mul_cycle (Y i) C (n i)]
      ring
    rw [Finset.sum_congr rfl fun i _ => h1 i, Finset.sum_neg_distrib, ← trace_sum, ← Finset.sum_mul, ← hC,
      hCs, neg_mul, trace_neg]
  rw [htr] at hzero
  have hpos := (posSemidef_conjTranspose_mul_self C).trace_nonneg
  have : trace (Cᴴ * C) = 0 := Complex.ext hzero (Complex.nonneg_iff.mp hpos).2.symm
  exact trace_conjTranspose_mul_self_eq_zero_iff.mp this

end

/-! ## 3. The charge of each colour is kept -/

/-- Grouping the bits by site. -/
theorem sum_by_site (m : B → ℝ) (site : B → S) (z : B → K → ℂ) (Y : S → Matrix K K ℂ) :
    ∑ i, (Y i * dens m site z i - dens m site z i * Y i) =
      ∑ b, m b • (Y (site b) * colour (z b) - colour (z b) * Y (site b)) := by
  unfold dens
  have h1 : ∀ i, Y i * (∑ b, if site b = i then m b • colour (z b) else 0) -
      (∑ b, if site b = i then m b • colour (z b) else 0) * Y i =
      ∑ b, if site b = i then m b • (Y i * colour (z b) - colour (z b) * Y i) else 0 := by
    intro i
    rw [Finset.mul_sum, Finset.sum_mul, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun b _ => ?_
    split_ifs
    · rw [mul_smul_comm, smul_mul_assoc, smul_sub]
    · simp
  rw [Finset.sum_congr rfl fun i _ => h1 i, Finset.sum_comm]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [Finset.sum_ite_eq]
  simp

/-- **T3, first part: `Q` is constant in time.** For any number of bits, sites and colours, any masses, any
motion of the bits from site to site, and any energy that treats all colours alike, also one that changes
with time. -/
theorem total_kept {η : ℝ} (hη : η ≠ 0) {m : B → ℝ} {site : ℝ → B → S}
    {E : ℝ → (S → Matrix K K ℂ) → ℝ} (hE : ∀ t, AllColoursAlike (E t)) {z : ℝ → B → K → ℂ}
    (h : Turning η m site E z) (t t' : ℝ) : total m (z t) = total m (z t') := by
  have key : ∀ a c, ∀ t, HasDerivAt (fun τ => total m (z τ) a c) 0 t := by
    intro a c t
    obtain ⟨Y, hY, hz⟩ := h t
    choose z' hz' hlaw using hz
    have hsum := slopes_commute_in_sum (hE t) (dens_herm m (site t) (z t)) hY
    rw [sum_by_site] at hsum
    have hk : Complex.I * (η : ℂ) ≠ 0 := mul_ne_zero Complex.I_ne_zero (Complex.ofReal_ne_zero.mpr hη)
    have hks : star (Complex.I * (η : ℂ)) = -(Complex.I * η) := by
      simp [Complex.conj_ofReal]
    -- the change of z z†
    have hd : ∀ b, (Complex.I * (η : ℂ)) • (vecMulVec (z' b) (star (z t b)) + vecMulVec (z t b) (star (z' b))) =
        Y (site t b) * colour (z t b) - colour (z t b) * Y (site t b) := by
      intro b
      have h1 : (Complex.I * (η : ℂ)) • vecMulVec (z' b) (star (z t b)) = Y (site t b) * colour (z t b) := by
        rw [colour, mul_vecMulVec, ← hlaw b, smul_vecMulVec]
      have h2 : (Complex.I * (η : ℂ)) • vecMulVec (z t b) (star (z' b)) = -(colour (z t b) * Y (site t b)) := by
        have h3 : star (Y (site t b) *ᵥ z t b) = star (z t b) ᵥ* Y (site t b) := by
          rw [star_mulVec, (hY.1 (site t b)).eq]
        rw [colour, vecMulVec_mul, ← h3, ← hlaw b, star_smul, hks, neg_smul, vecMulVec_neg, neg_neg,
          vecMulVec_smul]
      rw [smul_add, h1, h2, sub_eq_add_neg]
    have hzero : ∑ b, m b • (vecMulVec (z' b) (star (z t b)) + vecMulVec (z t b) (star (z' b))) = 0 := by
      have h1 : (Complex.I * (η : ℂ)) • ∑ b, m b • (vecMulVec (z' b) (star (z t b)) +
          vecMulVec (z t b) (star (z' b))) = 0 := by
        rw [Finset.smul_sum, ← hsum]
        refine Finset.sum_congr rfl fun b _ => ?_
        rw [smul_comm, hd b]
      exact (smul_eq_zero.mp h1).resolve_left hk
    have hent := congrFun (congrFun hzero a) c
    have hder : HasDerivAt (fun τ => ∑ b, (m b : ℂ) * (z τ b a * star (z τ b c)))
        (∑ b, (m b : ℂ) * (z' b a * star (z t b c) + z t b a * star (z' b c))) t := by
      refine HasDerivAt.fun_sum fun b _ => ?_
      have h1 := (hasDerivAt_pi.mp (hz' b)) a
      have h2 := ((hasDerivAt_pi.mp (hz' b)) c).star
      exact (h1.fun_mul h2).const_mul _
    have e1 : (fun τ => total m (z τ) a c) = fun τ => ∑ b, (m b : ℂ) * (z τ b a * star (z τ b c)) := by
      funext τ
      simp [total, colour, Matrix.sum_apply, vecMulVec_apply]
    have e2 : ∑ b, (m b : ℂ) * (z' b a * star (z t b c) + z t b a * star (z' b c)) = 0 := by
      rw [← Matrix.zero_apply (α := ℂ) a c, ← hent]
      simp [Matrix.sum_apply, vecMulVec_apply, mul_add]
    rw [e1]
    exact hder.congr_deriv e2
  ext a c
  exact is_const_of_deriv_eq_zero (fun t => (key a c t).differentiableAt) (fun t => (key a c t).deriv) t t'

/-- How much matter there is in the colour `c`: `Σ_b m_b |⟨c, z_b⟩|²`. -/
def inColour (m : B → ℝ) (z : B → K → ℂ) (c : K → ℂ) : ℝ := ∑ b, m b * ‖star c ⬝ᵥ z b‖ ^ 2

omit [DecidableEq K] in
theorem inColour_eq (m : B → ℝ) (z : B → K → ℂ) (c : K → ℂ) :
    (inColour m z c : ℂ) = star c ⬝ᵥ (total m z *ᵥ c) := by
  unfold inColour total
  rw [sum_mulVec, dotProduct_sum, Complex.ofReal_sum]
  refine Finset.sum_congr rfl fun b _ => ?_
  rw [smul_mulVec, colour, vecMulVec_mulVec, dotProduct_smul]
  have h1 : star (z b) ⬝ᵥ c = star (star c ⬝ᵥ z b) := star_dotProduct _ _
  rw [h1]
  simp only [dotProduct_smul, Complex.real_smul, MulOpposite.smul_eq_mul_unop, MulOpposite.unop_op,
    Complex.ofReal_mul, Complex.ofReal_pow]
  rw [← Complex.mul_conj' (star c ⬝ᵥ z b)]
  rfl

/-- **The matter in each fixed colour is the same at all times.** -/
theorem inColour_kept {η : ℝ} (hη : η ≠ 0) {m : B → ℝ} {site : ℝ → B → S}
    {E : ℝ → (S → Matrix K K ℂ) → ℝ} (hE : ∀ t, AllColoursAlike (E t)) {z : ℝ → B → K → ℂ}
    (h : Turning η m site E z) (c : K → ℂ) (t t' : ℝ) : inColour m (z t) c = inColour m (z t') c := by
  have h1 := inColour_eq m (z t) c
  have h2 := inColour_eq m (z t') c
  rw [total_kept hη hE h t t', ← h2] at h1
  exact_mod_cast h1

/-! ## 4. Two halos never become one -/

omit [DecidableEq K] in
/-- How a charge of one colour acts. -/
theorem colour_between (r : ℝ) (c x y : K → ℂ) :
    star x ⬝ᵥ ((r • colour c) *ᵥ y) = r * ((star x ⬝ᵥ c) * (star c ⬝ᵥ y)) := by
  rw [smul_mulVec, colour, vecMulVec_mulVec, dotProduct_smul, dotProduct_smul, Complex.real_smul]
  rfl

omit [DecidableEq K] in
/-- Two colours at right angles to each other never hold more of a third one than all of it. -/
theorem two_colours_bound {a b : K → ℂ} (ha : star a ⬝ᵥ a = 1) (hb : star b ⬝ᵥ b = 1)
    (hab : star a ⬝ᵥ b = 0) (c : K → ℂ) :
    ‖star c ⬝ᵥ a‖ ^ 2 + ‖star c ⬝ᵥ b‖ ^ 2 ≤ (star c ⬝ᵥ c).re := by
  obtain ⟨p, hp⟩ : ∃ p, star a ⬝ᵥ c = p := ⟨_, rfl⟩
  obtain ⟨q, hq⟩ : ∃ q, star b ⬝ᵥ c = q := ⟨_, rfl⟩
  have hp' : star c ⬝ᵥ a = star p := by rw [← hp]; exact star_dotProduct c a
  have hq' : star c ⬝ᵥ b = star q := by rw [← hq]; exact star_dotProduct c b
  have hba : star b ⬝ᵥ a = 0 := by rw [star_dotProduct, hab, star_zero]
  have h := dotProduct_star_self_nonneg (c - p • a - q • b)
  have e : star (c - p • a - q • b) ⬝ᵥ (c - p • a - q • b) =
      star c ⬝ᵥ c - (p * star p + q * star q) := by
    simp only [star_sub, star_smul, sub_dotProduct, dotProduct_sub, smul_dotProduct, dotProduct_smul,
      smul_eq_mul, ha, hb, hab, hba, hp, hq, hp', hq']
    ring
  have hn : ∀ w : ℂ, w * star w = ((‖w‖ ^ 2 : ℝ) : ℂ) := fun w => by
    rw [Complex.ofReal_pow, ← Complex.mul_conj' w]; rfl
  rw [e, hn, hn] at h
  have h2 := (Complex.nonneg_iff.mp h).1
  rw [Complex.sub_re, ← Complex.ofReal_add, Complex.ofReal_re] at h2
  rw [hp', hq', norm_star, norm_star]
  linarith

omit [DecidableEq K] in
/-- What is in the colour `c` if all charge together is that of two halos. -/
theorem inColour_of_two {m : B → ℝ} {z : B → K → ℂ} {M1 M2 : ℝ} {a b : K → ℂ}
    (h0 : total m z = M1 • colour a + M2 • colour b) (c : K → ℂ) :
    inColour m z c = M1 * ‖star c ⬝ᵥ a‖ ^ 2 + M2 * ‖star c ⬝ᵥ b‖ ^ 2 := by
  have h1 := inColour_eq m z c
  have h2 := inColour_eq ![M1, M2] ![a, b] c
  have h3 : total ![M1, M2] ![a, b] = M1 • colour a + M2 • colour b := by simp [total, Fin.sum_univ_two]
  rw [h0, ← h3, ← h2] at h1
  have h4 : inColour m z c = inColour ![M1, M2] ![a, b] c := by exact_mod_cast h1
  rw [h4]
  simp [inColour, Fin.sum_univ_two]

/-- **No colour ever holds more matter than the larger of the two halos had.** `c` is any colour, a unit
vector or not; the matter in it is `inColour`, and it is never above `max M1 M2` times `|c|²`. -/
theorem larger_halo_is_the_cap {η : ℝ} (hη : η ≠ 0) {m : B → ℝ} {site : ℝ → B → S}
    {E : ℝ → (S → Matrix K K ℂ) → ℝ} (hE : ∀ t, AllColoursAlike (E t)) {z : ℝ → B → K → ℂ}
    (h : Turning η m site E z) {t0 M1 M2 : ℝ} {a b : K → ℂ} (ha : star a ⬝ᵥ a = 1)
    (hb : star b ⬝ᵥ b = 1) (hab : star a ⬝ᵥ b = 0) (hM1 : 0 ≤ M1)
    (h0 : total m (z t0) = M1 • colour a + M2 • colour b) (c : K → ℂ) (t : ℝ) :
    inColour m (z t) c ≤ max M1 M2 * (star c ⬝ᵥ c).re := by
  rw [inColour_kept hη hE h c t t0, inColour_of_two h0]
  have h1 := two_colours_bound ha hb hab c
  have h2 := sq_nonneg ‖star c ⬝ᵥ a‖
  have h3 := sq_nonneg ‖star c ⬝ᵥ b‖
  have h4 : 0 ≤ max M1 M2 := hM1.trans (le_max_left _ _)
  calc M1 * ‖star c ⬝ᵥ a‖ ^ 2 + M2 * ‖star c ⬝ᵥ b‖ ^ 2
      ≤ max M1 M2 * ‖star c ⬝ᵥ a‖ ^ 2 + max M1 M2 * ‖star c ⬝ᵥ b‖ ^ 2 :=
        add_le_add (mul_le_mul_of_nonneg_right (le_max_left _ _) h2)
          (mul_le_mul_of_nonneg_right (le_max_right _ _) h3)
    _ = max M1 M2 * (‖star c ⬝ᵥ a‖ ^ 2 + ‖star c ⬝ᵥ b‖ ^ 2) := by ring
    _ ≤ max M1 M2 * (star c ⬝ᵥ c).re := mul_le_mul_of_nonneg_left h1 h4

/-- **T3, second part: two halos never become one.** If all charge together is that of two halos of masses
`M1`, `M2` and colours `a`, `b` at right angles, then at no time, before or after, do all bits share one
colour. -/
theorem two_halos_never_one {η : ℝ} (hη : η ≠ 0) {m : B → ℝ} {site : ℝ → B → S}
    {E : ℝ → (S → Matrix K K ℂ) → ℝ} (hE : ∀ t, AllColoursAlike (E t)) {z : ℝ → B → K → ℂ}
    (h : Turning η m site E z) {t0 M1 M2 : ℝ} {a b : K → ℂ} (ha : star a ⬝ᵥ a = 1)
    (hb : star b ⬝ᵥ b = 1) (hab : star a ⬝ᵥ b = 0) (hM1 : 0 < M1) (hM2 : 0 < M2)
    (h0 : total m (z t0) = M1 • colour a + M2 • colour b) (t : ℝ) :
    ¬ ∃ c : K → ℂ, ∀ b, ∃ l : ℂ, z t b = l • c := by
  rintro ⟨c, hc⟩
  choose l hl using hc
  have hn : ∀ w : ℂ, w * star w = ((‖w‖ ^ 2 : ℝ) : ℂ) := fun w => by
    rw [Complex.ofReal_pow, ← Complex.mul_conj' w]; rfl
  have hQ : total m (z t) = (∑ b, m b * ‖l b‖ ^ 2) • colour c := by
    unfold total
    rw [Finset.sum_smul]
    refine Finset.sum_congr rfl fun b _ => ?_
    have : colour (z t b) = ‖l b‖ ^ 2 • colour c := by
      rw [hl b, colour, star_smul, smul_vecMulVec, vecMulVec_smul, smul_smul, hn, colour]
      ext i j
      simp [Complex.real_smul]
    rw [this, smul_smul]
  rw [total_kept hη hE h t t0, h0] at hQ
  set M := ∑ b, m b * ‖l b‖ ^ 2
  have hba : star b ⬝ᵥ a = 0 := by rw [star_dotProduct, hab, star_zero]
  have both : ∀ x y : K → ℂ, (M1 : ℂ) * ((star x ⬝ᵥ a) * (star a ⬝ᵥ y)) +
      M2 * ((star x ⬝ᵥ b) * (star b ⬝ᵥ y)) = M * ((star x ⬝ᵥ c) * (star c ⬝ᵥ y)) := by
    intro x y
    rw [← colour_between, ← colour_between, ← colour_between, ← dotProduct_add, ← add_mulVec, hQ]
  have e1 := both a a
  have e2 := both b b
  have e3 := both a b
  rw [ha, hab] at e1
  rw [hb, hba] at e2
  rw [hab, ha, hb] at e3
  have e4 : (M1 : ℂ) * M2 = 0 := by
    have f1 : (M1 : ℂ) = M * (star a ⬝ᵥ c * star c ⬝ᵥ a) := by rw [← e1]; ring
    have f2 : (M2 : ℂ) = M * (star b ⬝ᵥ c * star c ⬝ᵥ b) := by rw [← e2]; ring
    have f3 : (M : ℂ) * (star a ⬝ᵥ c * star c ⬝ᵥ b) = 0 := by rw [← e3]; ring
    rw [f1, f2]
    linear_combination (M * (star b ⬝ᵥ c * star c ⬝ᵥ a)) * f3
  have e5 : M1 * M2 = 0 := by exact_mod_cast e4
  exact (mul_pos hM1 hM2).ne' e5

/-! ## 5. One halo never splits -/

omit [DecidableEq K] in
theorem colour_posSemidef (z : K → ℂ) : (colour z).PosSemidef := posSemidef_vecMulVec_self_star z

omit [DecidableEq K] in
/-- **T3, third part: a one-colour halo cannot split.** Positive semidefinite matrices that sum to `M a a†`
are each a multiple of `a a†`, and not a negative one. -/
theorem one_colour_cannot_split {ι : Type*} [Fintype ι] {N : ι → Matrix K K ℂ}
    (hN : ∀ i, (N i).PosSemidef) {M : ℝ} {a : K → ℂ} (ha : star a ⬝ᵥ a = 1)
    (h : ∑ i, N i = M • colour a) (i : ι) : ∃ l : ℝ, 0 ≤ l ∧ N i = l • colour a := by
  -- what is at right angles to a is sent to nil
  have kill : ∀ x, star a ⬝ᵥ x = 0 → N i *ᵥ x = 0 := by
    intro x hx
    have h1 : ∑ j, star x ⬝ᵥ (N j *ᵥ x) = 0 := by
      rw [← dotProduct_sum, ← sum_mulVec, h, colour_between, hx, mul_zero, mul_zero]
    have h2 := (Finset.sum_eq_zero_iff_of_nonneg fun j _ => (hN j).dotProduct_mulVec_nonneg x).mp h1 i
      (Finset.mem_univ i)
    exact ((hN i).dotProduct_mulVec_zero_iff x).mp h2
  obtain ⟨l, hl⟩ : ∃ l, star a ⬝ᵥ (N i *ᵥ a) = l := ⟨_, rfl⟩
  have hl0 : 0 ≤ l := hl ▸ (hN i).dotProduct_mulVec_nonneg a
  have hlr : l = (l.re : ℂ) := Complex.ext rfl (by rw [Complex.ofReal_im]; exact (Complex.nonneg_iff.mp hl0).2.symm)
  -- a itself is stretched
  have hNa : N i *ᵥ a = l • a := by
    have h1 : star a ⬝ᵥ (N i *ᵥ a - l • a) = 0 := by
      rw [dotProduct_sub, hl, dotProduct_smul, ha, smul_eq_mul, mul_one, sub_self]
    have h2 := kill _ h1
    have h3 : star (N i *ᵥ a - l • a) ⬝ᵥ (N i *ᵥ a - l • a) = 0 := by
      have h4 : star (N i *ᵥ a - l • a) ⬝ᵥ (N i *ᵥ a) = 0 := by
        rw [dotProduct_mulVec]
        have : star (N i *ᵥ a - l • a) ᵥ* N i = star (N i *ᵥ (N i *ᵥ a - l • a)) := by
          rw [star_mulVec, (hN i).isHermitian.eq]
        rw [this, h2, star_zero, zero_dotProduct]
      have h5 : star (N i *ᵥ a - l • a) ⬝ᵥ a = 0 := by rw [star_dotProduct, h1, star_zero]
      rw [dotProduct_sub, h4, dotProduct_smul, h5, smul_zero, sub_zero]
    exact sub_eq_zero.mp (dotProduct_star_self_eq_zero.mp h3)
  refine ⟨l.re, (Complex.nonneg_iff.mp hl0).1, ext_iff_mulVec.mpr fun y => ?_⟩
  have h1 : N i *ᵥ (y - (star a ⬝ᵥ y) • a) = 0 := by
    refine kill _ ?_
    rw [dotProduct_sub, dotProduct_smul, ha, smul_eq_mul, mul_one, sub_self]
  rw [mulVec_sub, mulVec_smul, hNa, sub_eq_zero] at h1
  rw [h1, smul_mulVec, colour, vecMulVec_mulVec]
  funext j
  simp only [Pi.smul_apply, smul_eq_mul, MulOpposite.smul_eq_mul_unop, MulOpposite.unop_op, Complex.real_smul]
  rw [← hlr]; ring

/-- **A one-colour halo stays one colour**, at all times and at all sites, under every energy that treats
all colours alike. -/
theorem one_colour_stays {η : ℝ} (hη : η ≠ 0) {m : B → ℝ} (hm : ∀ b, 0 < m b) {site : ℝ → B → S}
    {E : ℝ → (S → Matrix K K ℂ) → ℝ} (hE : ∀ t, AllColoursAlike (E t)) {z : ℝ → B → K → ℂ}
    (h : Turning η m site E z) {t0 : ℝ} {a : K → ℂ} (ha : star a ⬝ᵥ a = 1)
    (h0 : ∀ b, ∃ l : ℂ, z t0 b = l • a) (t : ℝ) (b : B) : ∃ l : ℂ, z t b = l • a := by
  choose l hl using h0
  have hn : ∀ w : ℂ, w * star w = ((‖w‖ ^ 2 : ℝ) : ℂ) := fun w => by
    rw [Complex.ofReal_pow, ← Complex.mul_conj' w]; rfl
  have hQ : total m (z t0) = (∑ b, m b * ‖l b‖ ^ 2) • colour a := by
    unfold total
    rw [Finset.sum_smul]
    refine Finset.sum_congr rfl fun b _ => ?_
    have : colour (z t0 b) = ‖l b‖ ^ 2 • colour a := by
      rw [hl b, colour, star_smul, smul_vecMulVec, vecMulVec_smul, smul_smul, hn, colour]
      ext i j
      simp [Complex.real_smul]
    rw [this, smul_smul]
  rw [total_kept hη hE h t0 t] at hQ
  have hpos : ∀ b, (m b • colour (z t b)).PosSemidef := fun b => (colour_posSemidef (z t b)).smul (hm b).le
  obtain ⟨k, _, hk⟩ := one_colour_cannot_split hpos ha hQ b
  refine ⟨star a ⬝ᵥ z t b, ?_⟩
  set d := z t b - (star a ⬝ᵥ z t b) • a with hd
  have h1 : star a ⬝ᵥ d = 0 := by
    rw [hd, dotProduct_sub, dotProduct_smul, ha, smul_eq_mul, mul_one, sub_self]
  have h2 : star d ⬝ᵥ z t b * star (z t b) ⬝ᵥ d = 0 := by
    have h3 := colour_between (m b) (z t b) d d
    rw [hk, colour_between, h1, mul_zero, mul_zero] at h3
    have h4 : (m b : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (hm b).ne'
    exact (mul_eq_zero.mp h3.symm).resolve_left h4
  have h5 : star d ⬝ᵥ z t b = 0 := by
    have h6 : star (z t b) ⬝ᵥ d = star (star d ⬝ᵥ z t b) := star_dotProduct _ _
    rw [h6] at h2
    rcases mul_eq_zero.mp h2 with h7 | h7
    · exact h7
    · exact star_eq_zero.mp h7
  have h6 : star d ⬝ᵥ d = 0 := by
    have h7 : star d ⬝ᵥ a = 0 := by rw [star_dotProduct, h1, star_zero]
    nth_rewrite 2 [hd]
    rw [dotProduct_sub, h5, dotProduct_smul, h7, smul_zero, sub_zero]
  exact sub_eq_zero.mp (dotProduct_star_self_eq_zero.mp h6)

/-! ## 6. Any two colours, however near to each other -/

omit [DecidableEq K] in
/-- Under the law the length of each bit's vector is kept: unit vectors stay unit vectors. -/
theorem length_kept {η : ℝ} (hη : η ≠ 0) {m : B → ℝ} {site : ℝ → B → S}
    {E : ℝ → (S → Matrix K K ℂ) → ℝ} {z : ℝ → B → K → ℂ} (h : Turning η m site E z) (b : B) (t t' : ℝ) :
    star (z t b) ⬝ᵥ z t b = star (z t' b) ⬝ᵥ z t' b := by
  have key : ∀ t, HasDerivAt (fun τ => star (z τ b) ⬝ᵥ z τ b) 0 t := by
    intro t
    obtain ⟨Y, hY, hz⟩ := h t
    obtain ⟨z', hz', hlaw⟩ := hz b
    have hk : Complex.I * (η : ℂ) ≠ 0 := mul_ne_zero Complex.I_ne_zero (Complex.ofReal_ne_zero.mpr hη)
    have hks : star (Complex.I * (η : ℂ)) = -(Complex.I * η) := by simp [Complex.conj_ofReal]
    have hd : HasDerivAt (fun τ => star (z τ b) ⬝ᵥ z τ b) (star z' ⬝ᵥ z t b + star (z t b) ⬝ᵥ z') t := by
      have : HasDerivAt (fun τ => ∑ i, star (z τ b i) * z τ b i)
          (∑ i, (star (z' i) * z t b i + star (z t b i) * z' i)) t := by
        refine HasDerivAt.fun_sum fun i _ => ?_
        have h1 := hasDerivAt_pi.mp hz' i
        exact h1.star.fun_mul h1
      refine this.congr_deriv ?_
      simp [dotProduct, Finset.sum_add_distrib]
    refine hd.congr_deriv ?_
    have h1 : (Complex.I * (η : ℂ)) * (star (z t b) ⬝ᵥ z') = star (z t b) ⬝ᵥ (Y (site t b) *ᵥ z t b) := by
      rw [← hlaw, dotProduct_smul, smul_eq_mul]
    have h2 : (Complex.I * (η : ℂ)) * (star z' ⬝ᵥ z t b) = -(star (z t b) ⬝ᵥ (Y (site t b) *ᵥ z t b)) := by
      have h3 : star (Y (site t b) *ᵥ z t b) ⬝ᵥ z t b = star (z t b) ⬝ᵥ (Y (site t b) *ᵥ z t b) := by
        rw [star_mulVec, (hY.1 (site t b)).eq, dotProduct_mulVec]
      rw [← h3, ← hlaw, star_smul, hks, smul_dotProduct, smul_eq_mul, neg_mul, neg_neg]
    have h4 : (Complex.I * (η : ℂ)) * (star z' ⬝ᵥ z t b + star (z t b) ⬝ᵥ z') = 0 := by
      rw [mul_add, h1, h2, neg_add_cancel]
    exact (mul_eq_zero.mp h4).resolve_left hk
  exact is_const_of_deriv_eq_zero (fun t => (key t).differentiableAt) (fun t => (key t).deriv) t t'

/-- **Two different colours never become one, however near they are to each other.** Let all masses be
positive. If at one time two bits have colours that are not multiples of each other, then at no time do all
bits share one colour. (No right angle is asked for, and no two big halos.) -/
theorem two_colours_never_one {η : ℝ} (hη : η ≠ 0) {m : B → ℝ} (hm : ∀ b, 0 < m b) {site : ℝ → B → S}
    {E : ℝ → (S → Matrix K K ℂ) → ℝ} (hE : ∀ t, AllColoursAlike (E t)) {z : ℝ → B → K → ℂ}
    (h : Turning η m site E z) {t0 : ℝ} {b1 b2 : B} (h1 : ¬ ∃ l : ℂ, z t0 b2 = l • z t0 b1)
    (h2 : ¬ ∃ l : ℂ, z t0 b1 = l • z t0 b2) (t : ℝ) : ¬ ∃ c : K → ℂ, ∀ b, ∃ l : ℂ, z t b = l • c := by
  rintro ⟨c, hc⟩
  have hz0 : z t0 b1 ≠ 0 := fun h0 => h2 ⟨0, by rw [h0, zero_smul]⟩
  have hc0 : c ≠ 0 := by
    rintro rfl
    obtain ⟨l, hl⟩ := hc b1
    rw [smul_zero] at hl
    have := length_kept hη h b1 t t0
    rw [hl, dotProduct_zero] at this
    exact hz0 (dotProduct_star_self_eq_zero.mp this.symm)
  -- the same colour as a unit vector
  have hpos : 0 < star c ⬝ᵥ c := lt_of_le_of_ne (dotProduct_star_self_nonneg c)
    fun h0 => hc0 (dotProduct_star_self_eq_zero.mp h0.symm)
  obtain ⟨hr, hi⟩ := Complex.pos_iff.mp hpos
  set r : ℝ := (star c ⬝ᵥ c).re with hrdef
  have hcr : star c ⬝ᵥ c = (r : ℂ) := Complex.ext rfl (by rw [Complex.ofReal_im]; exact hi.symm)
  have hsq : ((√r : ℝ) : ℂ) * ((√r : ℝ) : ℂ) = (r : ℂ) := by
    rw [← Complex.ofReal_mul, Real.mul_self_sqrt hr.le]
  have hs0 : ((√r : ℝ) : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (Real.sqrt_pos.mpr hr).ne'
  set a : K → ℂ := ((√r : ℝ) : ℂ)⁻¹ • c with ha
  have hau : star a ⬝ᵥ a = 1 := by
    have hst : star (((√r : ℝ) : ℂ)⁻¹) = ((√r : ℝ) : ℂ)⁻¹ := by
      rw [star_inv₀]; congr 1; exact Complex.conj_ofReal _
    rw [ha, star_smul, smul_dotProduct, dotProduct_smul, hcr, hst, smul_eq_mul, smul_eq_mul, ← hsq]
    field_simp
  have hca : ∀ b, ∃ l : ℂ, z t b = l • a := by
    intro b
    obtain ⟨l, hl⟩ := hc b
    refine ⟨l * ((√r : ℝ) : ℂ), ?_⟩
    rw [hl, ha, smul_smul, mul_assoc, mul_inv_cancel₀ hs0, mul_one]
  obtain ⟨l1, hl1⟩ := one_colour_stays hη hm hE h hau hca t0 b1
  obtain ⟨l2, hl2⟩ := one_colour_stays hη hm hE h hau hca t0 b2
  have hl10 : l1 ≠ 0 := by rintro rfl; rw [zero_smul] at hl1; exact hz0 hl1
  refine h1 ⟨l2 / l1, ?_⟩
  have h3 : l2 / l1 * l1 = l2 := div_mul_cancel₀ _ hl10
  rw [hl2, hl1, smul_smul (l2 / l1) l1 a, h3]

end
end LCC26
