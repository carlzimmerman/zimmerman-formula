import Mathlib

/-!
# OVL1, wrong twins: the true file, the proofs that the twins are false, then one altered copy of each main theorem with the same proof.
Every copy named `_WRONG` must fail, and nothing else may. The last section lets Lean check that each refutation refutes exactly its twin.

Lean certifies that the conclusions follow from the premises. It does not certify the premises, and it does not certify that nature uses this energy.
`b`, `c` = Newton's pull of ordinary matter and of cold dark energy; `y` = the pull the cold part feels; `y + u` = the pull ordinary matter and light feel; `a` = the law's scale `a₀` (FITTED).

1. `max_rule`, `one_static`: the energy `Fc(y) + F(y + u)` has one static solution for parallel pulls, and in it ordinary matter feels `max (law b) (b + c)`: the law or Newton's pull of everything,
   never both added. The two energies add up to Newton's (`energy_sum`), and there is no jump at the edge (`edge`).
2. `energy_fixed`: that rule fixes the energy on parallel pulls; nothing is left to choose there.
3. `energy_strictConvex`, `one_solution`, and with the threshold `energyT_strictConvex`, `one_solutionT`: for pulls in any directions the energy is strictly convex, so an arrangement of matter has at most one static solution (stated cell by cell).
4. `lapse_sign`, `lapse_floor`: what the field energy adds to the lapse equation is never negative; with a threshold it has a small floor.
5. `swap_unseen`, `one_coupling`: if ordinary and cold matter always fall alike, the law can only read their sum. A law that reads ordinary matter alone needs unequal fall somewhere.
6. The threshold: `mix_opens` (without one the law opens in well mixed matter at every total pull below `a f / (1 - f)`), `threshold_rule`, `mix_locked` and `least_threshold`
   (`a (1 - √(1 - f))²` is the least threshold that leaves well mixed matter to Newton at every pull), `beyond_reach` (its price: the law ends where ordinary matter's own pull falls to `s`).
7. The fork, for ANY local field energy of the two pulls (and of further local fields without sources of their own), convex or not, whose state is the one of least energy.
   `same_cold`, `light_in_mix`: of two places with the same pull from cold dark energy, ordinary matter and light are pulled at least as hard where there is more ordinary matter. This is the TOTAL pull, along the added one.
   Well mixed matter has more of it than the outskirts of a galaxy that keeps its halo, so a law that acts in the outskirts acts in the cosmic web. `fork_total`: if the web is left to Newton, the outskirts get at most `(q - p) / (1 + p)` more than Newton's pull.
   `share_rises`, `share_fork`, `fork_price`: the same for the extra pull `u` alone, at equal total Newton pull. They say nothing about the total.
   "More ordinary matter" means matter that feeds the extra field. `share_window`, `no_window`: for this law the web is left to Newton and the outskirts feel the law, at the same total pull `T`, exactly when `a f / (1 - f) ≤ T < a p / (1 - p)` (`f` = the web's share, `p` = the outskirts').
   That window is empty when `f ≥ p`, so when all ordinary matter counts, and open if only matter settled in galaxies does.
   Outside the premises of 7: energies that change with cosmic time or read a gradient of the field (a range), new fields with sources of their own, and places where the local fluxes are not Newton's pulls.
8. `web_closes`: whatever direction the web pulls from, the field at a place stays Newton's exactly when the total pull there is at least the law's own pull `law b`. So round a galaxy the law reaches only as far as its own pull beats the web's.
9. `no_blind_law`: no two functions `C`, `G` give `r C(k/r^2) + r^3 G(k/r^2) = k^2` for all `k`, `r`. ONLY THIS ALGEBRA IS PROVED. Its use: the flux of one potential whose energy cannot see a uniform outside pull has this form round a flat curve, so such a law cannot have speed to the fourth power in step with the mass. `blind_flux` proves the form for energies of second derivatives; for Newton's and the two Galileon terms it is checked by computer algebra (`ovl1_blind_check.py`); that there are no other blind energies is an assumption. Two potentials, higher derivatives and a dependence on time are not covered.

Not covered: the wave count, growth, the range term, how much light is bent, all data.
-/

open Real Set
open scoped RealInnerProductSpace

noncomputable section

namespace OVL1

/-! ## 1. The two energies and the rule for parallel pulls -/

/-- the law: pull on ordinary matter when Newton's pull of ordinary matter is b (form B, scale a) -/
def law (a b : ℝ) : ℝ := b / 2 + √(b ^ 2 / 4 + a * b)
/-- flux of ordinary matter's energy at total pull T: the Newton pull the law turns into T -/
def dF (a T : ℝ) : ℝ := T ^ 2 / (a + T)
/-- flux of the cold part's energy at its own pull y -/
def dFc (a y : ℝ) : ℝ := a * y / (a + y)
/-- field energy of ordinary matter -/
def F (a x : ℝ) : ℝ := x ^ 2 / 2 - a * x + a ^ 2 * log (1 + x / a)
/-- field energy of the cold part -/
def Fc (a x : ℝ) : ℝ := a * x - a ^ 2 * log (1 + x / a)

/-- the two fluxes add up to Newton's -/
theorem flux_sum {a x : ℝ} (ha : 0 < a) (hx : 0 ≤ x) : dF a x + dFc a x = x := by
  unfold dF dFc; have h : a + x ≠ 0 := by positivity
  field_simp; ring

/-- the two energies add up to Newton's -/
theorem energy_sum (a x : ℝ) : F a x + Fc a x = x ^ 2 / 2 := by unfold F Fc; ring

theorem F_deriv {a x : ℝ} (ha : 0 < a) (hx : 0 ≤ x) : HasDerivAt (F a) (dF a x) x := by
  have h1 : (1:ℝ) + x / a ≠ 0 := by positivity
  have h2 : HasDerivAt (fun x : ℝ => 1 + x / a) (1 / a) x := by simpa using ((hasDerivAt_id x).div_const a).const_add 1
  have h3 := ((((hasDerivAt_id x).pow 2).div_const 2).sub ((hasDerivAt_id x).const_mul a)).add ((h2.log h1).const_mul (a ^ 2))
  unfold F dF; refine (h3.congr_deriv ?_).congr_of_eventuallyEq (Filter.Eventually.of_forall fun y => ?_)
  · have h4 : a + x ≠ 0 := by positivity
    have h5 : a ≠ 0 := ha.ne'
    simp only [id]; field_simp; ring
  · simp [id]

theorem Fc_deriv {a x : ℝ} (ha : 0 < a) (hx : 0 ≤ x) : HasDerivAt (Fc a) (dFc a x) x := by
  have h := (((hasDerivAt_id x).pow 2).div_const 2).sub (F_deriv ha hx)
  have e : Fc a = fun y => (id y) ^ 2 / 2 - F a y := by funext y; have := energy_sum a y; simp only [id]; linarith
  rw [e]; refine h.congr_deriv ?_
  have := flux_sum ha hx; simp only [id]; push_cast; linarith

theorem dF_strictMono {a : ℝ} (ha : 0 < a) : StrictMonoOn (dF a) (Ici 0) := by
  intro x hx y hy hxy
  have hx' : 0 ≤ x := hx
  have hy' : 0 < y := lt_of_le_of_lt hx' hxy
  unfold dF; rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_pos (sub_pos.2 hxy) hy', mul_nonneg hx' hy'.le, mul_pos ha (sub_pos.2 hxy), mul_nonneg (mul_nonneg hx' hy'.le) (sub_pos.2 hxy).le, mul_pos (mul_pos ha (sub_pos.2 hxy)) hy', mul_nonneg (mul_pos ha (sub_pos.2 hxy)).le hx']

theorem dFc_strictMono {a : ℝ} (ha : 0 < a) : StrictMonoOn (dFc a) (Ici 0) := by
  intro x hx y hy hxy
  have hx' : 0 ≤ x := hx
  have hy' : 0 < y := lt_of_le_of_lt hx' hxy
  unfold dFc; rw [div_lt_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_pos (mul_pos ha ha) (sub_pos.2 hxy)]

theorem law_nonneg {a b : ℝ} (hb : 0 ≤ b) : 0 ≤ law a b := by unfold law; positivity

/-- the law undoes ordinary matter's flux -/
theorem law_inverse {a b : ℝ} (ha : 0 < a) (hb : 0 ≤ b) : dF a (law a b) = b := by
  have hs : √(b ^ 2 / 4 + a * b) ^ 2 = b ^ 2 / 4 + a * b := sq_sqrt (by positivity)
  have hl := law_nonneg (a := a) hb
  unfold dF; rw [div_eq_iff (by positivity)]; unfold law; nlinarith [hs]

theorem law_unique {a b T : ℝ} (ha : 0 < a) (hb : 0 ≤ b) (hT : 0 ≤ T) (h : dF a T = b) : T = law a b :=
  (dF_strictMono ha).injOn hT (law_nonneg hb) (h.trans (law_inverse ha hb).symm)

theorem law_le_iff {a b y : ℝ} (ha : 0 < a) (hb : 0 ≤ b) (hy : 0 ≤ y) : law a b ≤ y ↔ b ≤ dF a y := by
  rw [← (dF_strictMono ha).le_iff_le (law_nonneg hb) hy, law_inverse ha hb]

/-- the law's extra pull is the cold flux at the law's own pull -/
theorem extra_pull {a b : ℝ} (ha : 0 < a) (hb : 0 ≤ b) : law a b - b = dFc a (law a b) := by
  have h1 := flux_sum ha (law_nonneg (a := a) hb); have h2 := law_inverse ha hb; linarith

/-- the static equations for parallel pulls: total flux, and ordinary matter's flux with the lock at u = 0 -/
def Solves (a b c y u : ℝ) : Prop :=
  0 ≤ y ∧ 0 ≤ u ∧ dFc a y + dF a (y + u) = b + c ∧ ((0 < u ∧ dF a (y + u) = b) ∨ (u = 0 ∧ b ≤ dF a y))

/-- the cold part's own pull -/
def coldPull (a b c : ℝ) : ℝ := if law a b ≤ b + c then b + c else a * c / (a - c)

theorem dFc_lt {a y : ℝ} (ha : 0 < a) (hy : 0 ≤ y) : dFc a y < a := by
  unfold dFc; rw [div_lt_iff₀ (by positivity)]; nlinarith

theorem dFc_inv {a c : ℝ} (ha : 0 < a) (_hc : 0 ≤ c) (hca : c < a) : dFc a (a * c / (a - c)) = c := by
  have h : a - c ≠ 0 := by linarith
  have h2 : a + a * c / (a - c) ≠ 0 := by
    have : 0 ≤ a * c / (a - c) := div_nonneg (by positivity) (by linarith)
    positivity
  unfold dFc; rw [div_eq_iff h2]; field_simp; ring

/-- THE RULE: for every b > 0 and c >= 0 there is one static solution, ordinary matter feels the stronger of the law's pull and Newton's pull of both, and the cold part feels `coldPull` -/
theorem max_rule {a b c y u : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c) :
    Solves a b c y u ↔ (y = coldPull a b c ∧ y + u = max (law a b) (b + c)) := by
  have hlaw := law_nonneg (a := a) hb.le
  have hx := extra_pull ha hb.le
  constructor
  · rintro ⟨hy, hu, htot, (⟨hu0, hbar⟩ | ⟨rfl, hlock⟩)⟩
    · have hT : y + u = law a b := law_unique ha hb.le (by linarith) hbar
      have hcy : dFc a y = c := by linarith
      have hyl : y < law a b := by linarith
      have hlt : c < law a b - b := by rw [hx, ← hcy]; exact dFc_strictMono ha hy hlaw hyl
      have hca : c < a := hcy ▸ dFc_lt ha hy
      have hn : ¬ law a b ≤ b + c := by linarith
      refine ⟨?_, by rw [hT, max_eq_left (by linarith)]⟩
      unfold coldPull; rw [ite_eq_right hn]
      have h5 : (0:ℝ) ≤ a * c / (a - c) := div_nonneg (by positivity) (by linarith)
      exact (dFc_strictMono ha).injOn hy h5 (hcy.trans (dFc_inv ha hc hca).symm)
    · rw [add_zero] at htot
      have hyy : y = b + c := by have := flux_sum ha hy; linarith
      have hl : law a b ≤ b + c := by rw [← hyy]; exact (law_le_iff ha hb.le hy).2 hlock
      refine ⟨?_, by rw [add_zero, hyy, max_eq_right hl]⟩
      unfold coldPull; rw [ite_eq_left hl, hyy]
  · rintro ⟨h1, h2⟩
    unfold coldPull at h1
    by_cases hl : law a b ≤ b + c
    · rw [ite_eq_left hl] at h1; rw [max_eq_right hl] at h2
      have hu : u = 0 := by linarith
      subst hu; subst h1
      have hy : 0 ≤ b + c := by linarith
      refine ⟨hy, le_rfl, ?_, Or.inr ⟨rfl, (law_le_iff ha hb.le hy).1 hl⟩⟩
      rw [add_zero]; have := flux_sum ha hy; linarith
    · rw [ite_eq_right hl] at h1; push Not at hl; rw [max_eq_left hl.le] at h2
      have hcl : c < dFc a (law a b) := by linarith
      have hca : c < a := hcl.trans (dFc_lt ha hlaw)
      have hy : 0 ≤ y := by rw [h1]; exact div_nonneg (by positivity) (by linarith)
      have hcy : dFc a y = c := by rw [h1]; exact dFc_inv ha hc hca
      have hyl : y < law a b := by
        by_contra hge; push Not at hge
        have := (dFc_strictMono ha).monotoneOn hlaw hy hge; linarith
      refine ⟨hy, by linarith, ?_, Or.inl ⟨by linarith, ?_⟩⟩
      · rw [h2, law_inverse ha hb.le, hcy]; ring
      · rw [h2, law_inverse ha hb.le]

/-- one and only one static solution -/
theorem one_static {a b c : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c) : ∃! p : ℝ × ℝ, Solves a b c p.1 p.2 := by
  refine ⟨(coldPull a b c, max (law a b) (b + c) - coldPull a b c), (max_rule ha hb hc).2 ⟨rfl, by ring⟩, ?_⟩
  rintro ⟨y, u⟩ h
  obtain ⟨h1, h2⟩ := (max_rule ha hb hc).1 h
  simp only at h1 h2; ext
  · exact h1
  · simp only; linarith

/-- the cold part is never pulled less than Newton asks for the cold part alone, and never more than ordinary matter -/
theorem cold_between {a b c y u : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c) (h : Solves a b c y u) : c ≤ y ∧ y ≤ y + u := by
  refine ⟨?_, by linarith [h.2.1]⟩
  have h1 := ((max_rule ha hb hc).1 h).1
  unfold coldPull at h1
  by_cases hl : law a b ≤ b + c
  · rw [ite_eq_left hl] at h1; linarith
  · rw [ite_eq_right hl] at h1; push Not at hl
    have hca : c < a := by have := extra_pull ha hb.le; have := dFc_lt ha (law_nonneg (a := a) hb.le); linarith
    rw [h1, le_div_iff₀ (by linarith)]; nlinarith

/-- no jump: at the edge of the lock the two expressions for the cold part's pull agree -/
theorem edge {a b : ℝ} (ha : 0 < a) (hb : 0 < b) : a * (law a b - b) / (a - (law a b - b)) = law a b := by
  have hl := law_nonneg (a := a) hb.le
  rw [extra_pull ha hb.le]
  have h : a - dFc a (law a b) ≠ 0 := by have := dFc_lt ha hl; linarith
  rw [div_eq_iff h]; unfold dFc
  have h2 : a + law a b ≠ 0 := by positivity
  field_simp; ring

/-! ## 2. The rule fixes the energy -/

/-- a function whose derivative vanishes inside an interval takes equal values at its ends -/
theorem flat_ends {f : ℝ → ℝ} {p q : ℝ} (hpq : p ≤ q) (hc : ContinuousOn f (Icc p q)) (hd : ∀ x ∈ Ioo p q, HasDerivAt f 0 x) : f q = f p := by
  rcases eq_or_lt_of_le hpq with rfl | h
  · rfl
  · obtain ⟨c, _, hc2⟩ := exists_hasDerivAt_eq_slope f (fun _ => 0) h hc hd
    have h3 : q - p ≠ 0 := by linarith
    have : f q - f p = 0 := by rw [eq_comm, div_eq_iff h3] at hc2; linarith
    linarith

/-- THE ENERGY IS FIXED BY THE RULE. Let W(gb, gc) be any energy of the two pulls such that (1) ordinary matter follows the law whenever its pull is the stronger one, whatever the cold part does, and (2) when both are pulled alike the whole is Newton's. Then W = F(gb) + Fc(gc). -/
theorem energy_fixed {a : ℝ} (ha : 0 < a) (W : ℝ → ℝ → ℝ) (h0 : W 0 0 = 0)
    (hlaw : ∀ gc, 0 ≤ gc → ∀ gb, gc < gb → HasDerivAt (fun x => W x gc) (dF a gb) gb)
    (hcont : ∀ gc, 0 ≤ gc → ContinuousOn (fun x => W x gc) (Ici gc))
    (hnewton : ∀ g, 0 < g → HasDerivAt (fun x => W x x) g g) (hcontd : ContinuousOn (fun x => W x x) (Ici 0)) :
    ∀ gc, 0 ≤ gc → ∀ gb, gc ≤ gb → W gb gc = F a gb + Fc a gc := by
  intro gc hgc gb hgb
  have cF : ContinuousOn (F a) (Ici 0) := fun x hx => (F_deriv ha hx).continuousAt.continuousWithinAt
  have e1 := flat_ends (f := fun x => W x gc - F a x) hgb
    (((hcont gc hgc).mono Icc_subset_Ici_self).sub (cF.mono fun x hx => hgc.trans hx.1))
    (fun x hx => by have h := (hlaw gc hgc x hx.1).sub (F_deriv ha (hgc.trans hx.1.le)); rw [sub_self] at h; exact h)
  have e2 := flat_ends (f := fun x => W x x - x ^ 2 / 2) hgc
    ((hcontd.mono Icc_subset_Ici_self).sub (by fun_prop))
    (fun x hx => by
      have h1 : HasDerivAt (fun x : ℝ => x ^ 2 / 2) x x := by simpa using ((hasDerivAt_id x).pow 2).div_const 2
      have h := (hnewton x hx.1).sub h1; rw [sub_self] at h; exact h)
  have e3 := energy_sum a gc
  simp only [h0] at e1 e2; norm_num at e2; linarith

/-! ## 3. All directions: one solution at most -/

section Directions
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

theorem F_strictConvex {a : ℝ} (ha : 0 < a) : StrictConvexOn ℝ (Ici 0) (F a) := by
  refine StrictMonoOn.strictConvexOn_of_deriv (convex_Ici 0) (fun x hx => (F_deriv ha hx).continuousAt.continuousWithinAt) ?_
  rw [interior_Ici]; intro x hx y hy hxy
  have hx' : (0:ℝ) < x := hx
  have hy' : (0:ℝ) < y := hy
  rw [(F_deriv ha hx'.le).deriv, (F_deriv ha hy'.le).deriv]
  exact dF_strictMono ha (mem_Ici.2 hx'.le) (mem_Ici.2 hy'.le) hxy

theorem Fc_strictConvex {a : ℝ} (ha : 0 < a) : StrictConvexOn ℝ (Ici 0) (Fc a) := by
  refine StrictMonoOn.strictConvexOn_of_deriv (convex_Ici 0) (fun x hx => (Fc_deriv ha hx).continuousAt.continuousWithinAt) ?_
  rw [interior_Ici]; intro x hx y hy hxy
  have hx' : (0:ℝ) < x := hx
  have hy' : (0:ℝ) < y := hy
  rw [(Fc_deriv ha hx'.le).deriv, (Fc_deriv ha hy'.le).deriv]
  exact dFc_strictMono ha (mem_Ici.2 hx'.le) (mem_Ici.2 hy'.le) hxy

theorem F_strictMono {a : ℝ} (ha : 0 < a) : StrictMonoOn (F a) (Ici 0) := by
  refine strictMonoOn_of_deriv_pos (convex_Ici 0) (fun x hx => (F_deriv ha hx).continuousAt.continuousWithinAt) ?_
  rw [interior_Ici]; intro x hx
  have hx' : 0 < x := hx
  rw [(F_deriv ha hx'.le).deriv]; unfold dF; positivity

theorem Fc_strictMono {a : ℝ} (ha : 0 < a) : StrictMonoOn (Fc a) (Ici 0) := by
  refine strictMonoOn_of_deriv_pos (convex_Ici 0) (fun x hx => (Fc_deriv ha hx).continuousAt.continuousWithinAt) ?_
  rw [interior_Ici]; intro x hx
  have hx' : 0 < x := hx
  rw [(Fc_deriv ha hx'.le).deriv]; unfold dFc; positivity

/-- the field energy of the two pulls, for any directions: y = the cold part's pull, u = what ordinary matter feels beyond it -/
def U (a : ℝ) (p : E × E) : ℝ := Fc a ‖p.1‖ + F a (‖p.1‖ + ‖p.2‖)

/-- STRICTLY CONVEX for every pair of directions, so no arrangement of matter has two static solutions -/
theorem energy_strictConvex {a : ℝ} (ha : 0 < a) : StrictConvexOn ℝ univ (U (E := E) a) := by
  refine ⟨convex_univ, ?_⟩
  rintro ⟨y₁, u₁⟩ - ⟨y₂, u₂⟩ - hne s t hs ht hst
  have hN : ‖s • y₁ + t • y₂‖ ≤ s * ‖y₁‖ + t * ‖y₂‖ := by
    calc _ ≤ ‖s • y₁‖ + ‖t • y₂‖ := norm_add_le _ _
      _ = _ := by rw [norm_smul, norm_smul, Real.norm_of_nonneg hs.le, Real.norm_of_nonneg ht.le]
  have hM : ‖s • u₁ + t • u₂‖ ≤ s * ‖u₁‖ + t * ‖u₂‖ := by
    calc _ ≤ ‖s • u₁‖ + ‖t • u₂‖ := norm_add_le _ _
      _ = _ := by rw [norm_smul, norm_smul, Real.norm_of_nonneg hs.le, Real.norm_of_nonneg ht.le]
  have a1 := norm_nonneg y₁
  have a2 := norm_nonneg y₂
  have b1 := norm_nonneg u₁
  have b2 := norm_nonneg u₂
  have n0 := norm_nonneg (s • y₁ + t • y₂)
  have m0 := norm_nonneg (s • u₁ + t • u₂)
  have cy : (0:ℝ) ≤ s * ‖y₁‖ + t * ‖y₂‖ := by positivity
  have cu : (0:ℝ) ≤ s * ‖u₁‖ + t * ‖u₂‖ := by positivity
  have P1 : Fc a ‖s • y₁ + t • y₂‖ ≤ Fc a (s * ‖y₁‖ + t * ‖y₂‖) := (Fc_strictMono ha).monotoneOn n0 cy hN
  have P2 : Fc a (s * ‖y₁‖ + t * ‖y₂‖) ≤ s * Fc a ‖y₁‖ + t * Fc a ‖y₂‖ := (Fc_strictConvex ha).convexOn.2 a1 a2 hs.le ht.le hst
  have e : s * ‖y₁‖ + t * ‖y₂‖ + (s * ‖u₁‖ + t * ‖u₂‖) = s * (‖y₁‖ + ‖u₁‖) + t * (‖y₂‖ + ‖u₂‖) := by ring
  have c1 : (0:ℝ) ≤ ‖y₁‖ + ‖u₁‖ := by positivity
  have c2 : (0:ℝ) ≤ ‖y₂‖ + ‖u₂‖ := by positivity
  have d1 : (0:ℝ) ≤ ‖s • y₁ + t • y₂‖ + ‖s • u₁ + t • u₂‖ := add_nonneg n0 m0
  have d2 : (0:ℝ) ≤ s * (‖y₁‖ + ‖u₁‖) + t * (‖y₂‖ + ‖u₂‖) := by positivity
  have Q1 : F a (‖s • y₁ + t • y₂‖ + ‖s • u₁ + t • u₂‖) ≤ F a (s * (‖y₁‖ + ‖u₁‖) + t * (‖y₂‖ + ‖u₂‖)) :=
    (F_strictMono ha).monotoneOn (mem_Ici.2 d1) (mem_Ici.2 d2) (by linarith)
  have Q2 : F a (s * (‖y₁‖ + ‖u₁‖) + t * (‖y₂‖ + ‖u₂‖)) ≤ s * F a (‖y₁‖ + ‖u₁‖) + t * F a (‖y₂‖ + ‖u₂‖) := (F_strictConvex ha).convexOn.2 c1 c2 hs.le ht.le hst
  simp only [U, Prod.fst_add, Prod.snd_add, Prod.smul_fst, Prod.smul_snd, smul_eq_mul]
  by_cases hy : y₁ = y₂
  · -- the extra pulls differ
    have hu : u₁ ≠ u₂ := fun h => hne (by rw [hy, h])
    have key : F a (‖s • y₁ + t • y₂‖ + ‖s • u₁ + t • u₂‖) < s * F a (‖y₁‖ + ‖u₁‖) + t * F a (‖y₂‖ + ‖u₂‖) := by
      by_cases hn : ‖u₁‖ = ‖u₂‖
      · have h1 : ‖s • u₁ + t • u₂‖ < ‖u₂‖ := norm_combo_lt_of_ne hn.le le_rfl hu hs ht hst
        have h2 : s * (‖y₁‖ + ‖u₁‖) + t * (‖y₂‖ + ‖u₂‖) = ‖y₂‖ + ‖u₂‖ := by rw [hy, hn]; rw [← add_mul, hst, one_mul]
        have h3 : s * ‖y₁‖ + t * ‖y₂‖ = ‖y₂‖ := by rw [hy, ← add_mul, hst, one_mul]
        refine lt_of_lt_of_le ((F_strictMono ha) (mem_Ici.2 d1) (mem_Ici.2 d2) ?_) Q2
        rw [h2]; linarith
      · refine lt_of_le_of_lt Q1 ((F_strictConvex ha).2 c1 c2 ?_ hs ht hst)
        rw [hy]; intro h; exact hn (by linarith)
    linarith
  · have key : Fc a ‖s • y₁ + t • y₂‖ < s * Fc a ‖y₁‖ + t * Fc a ‖y₂‖ := by
      by_cases hn : ‖y₁‖ = ‖y₂‖
      · have h1 : ‖s • y₁ + t • y₂‖ < ‖y₂‖ := norm_combo_lt_of_ne hn.le le_rfl hy hs ht hst
        have h3 : s * ‖y₁‖ + t * ‖y₂‖ = ‖y₂‖ := by rw [hn, ← add_mul, hst, one_mul]
        refine lt_of_lt_of_le ((Fc_strictMono ha) n0 cy ?_) P2
        rw [h3]; exact h1
      · exact lt_of_le_of_lt P1 ((Fc_strictConvex ha).2 a1 a2 hn hs ht hst)
    linarith

/-- cell by cell: configurations `v`, pulls `G v` in each cell with weight `w`, sources `ℓ`, range term `q` (convex), any strictly convex field energy. At most one configuration of least energy -/
lemma one_min {V ι : Type*} [AddCommGroup V] [Module ℝ V] [Fintype ι] {Φ : E × E → ℝ} (hΦ : StrictConvexOn ℝ univ Φ) (G : V →ₗ[ℝ] (ι → E × E)) (hG : Function.Injective G)
    (w : ι → ℝ) (hw : ∀ i, 0 < w i) (ℓ : V →ₗ[ℝ] ℝ) (q : V → ℝ) (hq : ConvexOn ℝ univ q) {v₁ v₂ : V}
    (h₁ : IsMinOn (fun v => ∑ i, w i * Φ (G v i) - ℓ v + q v) univ v₁) (h₂ : IsMinOn (fun v => ∑ i, w i * Φ (G v i) - ℓ v + q v) univ v₂) : v₁ = v₂ := by
  by_contra hne
  have hpos : (0:ℝ) < 1 / 2 := by norm_num
  have hs : (1:ℝ) / 2 + 1 / 2 = 1 := by norm_num
  obtain ⟨i₀, hi₀⟩ : ∃ i, G v₁ i ≠ G v₂ i := by
    by_contra h; push Not at h; exact hne (hG (funext h))
  set m : V := (1 / 2 : ℝ) • v₁ + (1 / 2 : ℝ) • v₂ with hm
  have gm : ∀ i, G m i = (1 / 2 : ℝ) • G v₁ i + (1 / 2 : ℝ) • G v₂ i := fun i => by simp [hm, map_add, map_smul]
  have hle : ∀ i, w i * Φ (G m i) ≤ w i * (1 / 2 * Φ (G v₁ i) + 1 / 2 * Φ (G v₂ i)) := fun i => by
    refine mul_le_mul_of_nonneg_left ?_ (hw i).le
    rw [gm i]; exact hΦ.convexOn.2 (mem_univ _) (mem_univ _) hpos.le hpos.le hs
  have hlt : w i₀ * Φ (G m i₀) < w i₀ * (1 / 2 * Φ (G v₁ i₀) + 1 / 2 * Φ (G v₂ i₀)) := by
    refine mul_lt_mul_of_pos_left ?_ (hw i₀)
    rw [gm i₀]; exact hΦ.2 (mem_univ _) (mem_univ _) hi₀ hpos hpos hs
  have hsum := Finset.sum_lt_sum (fun i _ => hle i) ⟨i₀, Finset.mem_univ _, hlt⟩
  have hsplit : ∑ i, w i * (1 / 2 * Φ (G v₁ i) + 1 / 2 * Φ (G v₂ i)) = 1 / 2 * ∑ i, w i * Φ (G v₁ i) + 1 / 2 * ∑ i, w i * Φ (G v₂ i) := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]; exact Finset.sum_congr rfl fun i _ => by ring
  have hl : ℓ m = 1 / 2 * ℓ v₁ + 1 / 2 * ℓ v₂ := by simp [hm, map_add, map_smul]
  have hqq : q m ≤ 1 / 2 * q v₁ + 1 / 2 * q v₂ := by
    have h := hq.2 (mem_univ v₁) (mem_univ v₂) hpos.le hpos.le hs
    rw [← hm] at h; simpa only [smul_eq_mul] using h
  have k1 := h₁ (mem_univ m)
  have k2 := h₂ (mem_univ m)
  simp only [mem_ofPred_eq] at k1 k2
  linarith

/-- the whole static problem of the first equation has at most one configuration of least energy -/
theorem one_solution {V ι : Type*} [AddCommGroup V] [Module ℝ V] [Fintype ι] {a : ℝ} (ha : 0 < a) (G : V →ₗ[ℝ] (ι → E × E)) (hG : Function.Injective G)
    (w : ι → ℝ) (hw : ∀ i, 0 < w i) (ℓ : V →ₗ[ℝ] ℝ) (q : V → ℝ) (hq : ConvexOn ℝ univ q) {v₁ v₂ : V}
    (h₁ : IsMinOn (fun v => ∑ i, w i * U a (G v i) - ℓ v + q v) univ v₁) (h₂ : IsMinOn (fun v => ∑ i, w i * U a (G v i) - ℓ v + q v) univ v₂) : v₁ = v₂ := by
  exact one_min (energy_strictConvex ha) G hG w hw ℓ q hq h₁ h₂
end Directions

/-! ## 4. The lapse equation -/

/-- what a field energy leaves in the lapse equation: half of pull times flux, less the energy -/
def hF (a x : ℝ) : ℝ := x * dF a x / 2 - F a x
def hFc (a y : ℝ) : ℝ := y * dFc a y / 2 - Fc a y

/-- the two remainders cancel when the two kinds of matter are pulled alike -/
theorem remainder_sum {a x : ℝ} (ha : 0 < a) (hx : 0 ≤ x) : hF a x + hFc a x = 0 := by
  have h1 := flux_sum ha hx
  have h2 := energy_sum a x
  unfold hF hFc; linear_combination x / 2 * h1 - h2

theorem hF_deriv {a x : ℝ} (ha : 0 < a) (hx : 0 ≤ x) : HasDerivAt (hF a) (a * x ^ 2 / (2 * (a + x) ^ 2)) x := by
  have h0 : a + x ≠ 0 := by positivity
  have h1 : HasDerivAt (fun t : ℝ => a + t) 1 x := by simpa using (hasDerivAt_id x).const_add a
  have h2 : HasDerivAt (fun t : ℝ => t ^ 2) (2 * x) x := by simpa using (hasDerivAt_pow 2 x)
  have h3 := h2.div h1 h0
  have h4 := (((hasDerivAt_id x).mul h3).div_const 2).sub (F_deriv ha hx)
  refine (h4.congr_deriv ?_).congr_of_eventuallyEq (Filter.Eventually.of_forall fun t => ?_)
  · simp only [id, Pi.div_apply]; unfold dF; field_simp; ring
  · simp [hF, dF, id]

theorem hF_mono {a : ℝ} (ha : 0 < a) : MonotoneOn (hF a) (Ici 0) := by
  refine monotoneOn_of_deriv_nonneg (convex_Ici 0) (fun x hx => (hF_deriv ha hx).continuousAt.continuousWithinAt) (fun x hx => ?_) (fun x hx => ?_)
  · rw [interior_Ici] at hx; exact (hF_deriv ha (le_of_lt hx)).differentiableAt.differentiableWithinAt
  · rw [interior_Ici] at hx; rw [(hF_deriv ha (le_of_lt hx)).deriv]; have hx' : 0 < x := hx; positivity

/-- FIRST EQUATION: what the field energy adds to the lapse equation is never negative -/
theorem lapse_sign {a y u : ℝ} (ha : 0 < a) (hy : 0 ≤ y) (hu : 0 ≤ u) : 0 ≤ hFc a y + hF a (y + u) := by
  have h1 := remainder_sum ha hy
  have h2 := hF_mono ha (mem_Ici.2 hy) (mem_Ici.2 (by linarith)) (by linarith : y ≤ y + u)
  linarith

/-- SECOND EQUATION: with a threshold a σ^2 it can be negative, but never below this floor -/
theorem lapse_floor {a σ y u : ℝ} (ha : 0 < a) (hσ : 0 ≤ σ) (hσ1 : σ < 1) (hy : 0 ≤ y) (hu : 0 ≤ u) :
    -(2 * a ^ 2 * σ ^ 3 / (1 - σ)) ≤ 4 * (hFc a y + hF a (y + u)) - 2 * (a * σ ^ 2) * u := by
  have h1σ : 0 < 1 - σ := by linarith
  set w : ℝ := a * σ / (1 - σ) with hw
  have hw0 : 0 ≤ w := by positivity
  have hfl : 2 * a ^ 2 * σ ^ 3 / (1 - σ) = 2 * (a * σ ^ 2) * w := by rw [hw]; field_simp
  rw [hfl]
  rcases le_total u w with h | h
  · have h2 := lapse_sign ha hy hu
    have h3 : 0 ≤ 2 * (a * σ ^ 2) * (w - u) := mul_nonneg (by positivity) (by linarith)
    linarith
  · have hr := remainder_sum ha hy
    have m1 := hF_mono ha (mem_Ici.2 hy) (mem_Ici.2 (by linarith)) (by linarith : y ≤ y + w)
    have key : MonotoneOn (fun x => hF a x - a * σ ^ 2 / 2 * x) (Ici w) := by
      have hd : ∀ x, w ≤ x → HasDerivAt (fun x => hF a x - a * σ ^ 2 / 2 * x) (a * x ^ 2 / (2 * (a + x) ^ 2) - a * σ ^ 2 / 2) x := fun x hx => by
        have := (hF_deriv ha (hw0.trans hx)).sub ((hasDerivAt_id x).const_mul (a * σ ^ 2 / 2)); rw [mul_one] at this; exact this
      refine monotoneOn_of_deriv_nonneg (convex_Ici w) (fun x hx => (hd x hx).continuousAt.continuousWithinAt) (fun x hx => ?_) (fun x hx => ?_)
      · rw [interior_Ici] at hx; exact (hd x (le_of_lt hx)).differentiableAt.differentiableWithinAt
      · rw [interior_Ici] at hx; rw [(hd x (le_of_lt hx)).deriv]
        have hx1 : w < x := hx
        have hx0 : 0 < x := lt_of_le_of_lt hw0 hx1
        have h5 : σ * (a + x) ≤ x := by
          have : a * σ < x * (1 - σ) := by rw [hw, div_lt_iff₀ h1σ] at hx1; exact hx1
          linarith
        have h6 : (σ * (a + x)) ^ 2 ≤ x ^ 2 := pow_le_pow_left₀ (by positivity) h5 2
        rw [sub_nonneg, div_le_div_iff₀ (by norm_num) (by positivity)]
        nlinarith [mul_le_mul_of_nonneg_left h6 ha.le]
    have m2 := key (mem_Ici.2 (by linarith : w ≤ y + w)) (mem_Ici.2 (by linarith : w ≤ y + u)) (by linarith : y + w ≤ y + u)
    simp only at m2
    nlinarith

/-! ## 5. Equal fall means the law reads the sum -/

/-- EQUAL FALL MEANS THE LAW READS THE SUM. Any energy E(b, c) of ordinary matter b and cold matter c spread over places i, with potentials pb, pc (its derivatives, so action = reaction). If the two kinds always fall alike (their potentials differ by the same amount at every place), then ordinary matter
and cold matter can be swapped place for place, the amount of each kept, and nothing changes: not the energy, not the potential. A law that reads ordinary matter only is not among these. -/
theorem swap_unseen {ι : Type*} [Fintype ι] (E : (ι → ℝ) → (ι → ℝ) → ℝ) (pb pc : (ι → ℝ) → (ι → ℝ) → ι → ℝ)
    (hE : ∀ b c δ ε, HasDerivAt (fun t : ℝ => E (b + t • δ) (c + t • ε)) (∑ i, (pb b c i * δ i + pc b c i * ε i)) 0)
    (fall : ∀ b c i j, pb b c i - pb b c j = pc b c i - pc b c j) (b c δ : ι → ℝ) (hδ : ∑ i, δ i = 0) :
    E (b + δ) (c - δ) = E b c ∧ pb (b + δ) (c - δ) = pb b c := by
  have swap : ∀ b c : ι → ℝ, E (b + δ) (c - δ) = E b c := by
    intro b c
    have hzero : ∀ b c : ι → ℝ, ∑ i, (pb b c i * δ i + pc b c i * (-δ) i) = 0 := by
      intro b c
      rcases isEmpty_or_nonempty ι with h | ⟨⟨i₀⟩⟩
      · simp
      · have : ∀ i, pb b c i * δ i + pc b c i * (-δ) i = (pb b c i₀ - pc b c i₀) * δ i := fun i => by
          have := fall b c i i₀
          simp only [Pi.neg_apply]; linear_combination δ i * this
        rw [Finset.sum_congr rfl fun i _ => this i, ← Finset.mul_sum, hδ, mul_zero]
    have hd : ∀ t : ℝ, HasDerivAt (fun t : ℝ => E (b + t • δ) (c + t • (-δ))) 0 t := by
      intro t
      have h1 := hE (b + t • δ) (c + t • (-δ)) δ (-δ)
      rw [hzero] at h1
      have h2 : HasDerivAt (fun s : ℝ => s - t) 1 t := by simpa using (hasDerivAt_id t).sub_const t
      have h3 : HasDerivAt (fun s : ℝ => E (b + t • δ + (s - t) • δ) (c + t • (-δ) + (s - t) • (-δ))) (0 * 1) t :=
        HasDerivAt.comp (h₂ := fun r : ℝ => E (b + t • δ + r • δ) (c + t • (-δ) + r • (-δ))) t (by simpa using h1) h2
      simp only [zero_mul] at h3
      refine h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun s => ?_)
      have e1 : ∀ x δ : ι → ℝ, x + t • δ + (s - t) • δ = x + s • δ := fun x δ => by rw [add_assoc, ← add_smul]; congr 2; ring
      simp only [e1]
    have hc := is_const_of_deriv_eq_zero (fun t => (hd t).differentiableAt) (fun t => (hd t).deriv) 1 0
    simpa [sub_eq_add_neg] using hc
  refine ⟨swap b c, ?_⟩
  classical
  funext i
  have h1 := hE (b + δ) (c - δ) (Pi.single i 1) 0
  have h2 := hE b c (Pi.single i 1) 0
  have e : (fun t : ℝ => E (b + δ + t • Pi.single i 1) (c - δ + t • (0 : ι → ℝ))) = fun t : ℝ => E (b + t • Pi.single i 1) (c + t • (0 : ι → ℝ)) := by
    funext t
    have := swap (b + t • Pi.single i 1) c
    rw [smul_zero, add_zero, add_zero, ← this]; congr 1; abel
  rw [e] at h1
  have := h1.unique h2
  simpa [Pi.single_apply, Finset.sum_add_distrib, Finset.sum_ite_eq', mul_ite] using this

/-- the smallest case, two far bodies in a weak field: pulls K per unit of ordinary (b) and cold (c) matter. Action = reaction and equal fall leave one number: the pull reads b + c -/
theorem one_coupling {Kbb Kbc Kcb Kcc : ℝ} (react : ∀ b c : ℝ, b * (Kbc * c) = c * (Kcb * b)) (fall : ∀ b c : ℝ, Kbb * b + Kbc * c = Kcb * b + Kcc * c) :
    ∀ b c : ℝ, Kbb * b + Kbc * c = Kbb * (b + c) := by
  have h1 := react 1 1
  have h2 := fall 1 0
  have h3 := fall 0 1
  intro b c; have : Kbc = Kbb := by linarith
  rw [this]; ring

/-! ## 6. The second equation: a threshold -/

/-- the static equations for parallel pulls with a threshold s under the law: the field energy gains s times the size of the extra pull -/
def SolvesT (a s b c y u : ℝ) : Prop :=
  0 ≤ y ∧ 0 ≤ u ∧ dFc a y + dF a (y + u) = b + c ∧ ((0 < u ∧ dF a (y + u) + s = b) ∨ (u = 0 ∧ b ≤ dF a y + s))

/-- the law with its threshold -/
def lawT (a s b : ℝ) : ℝ := law a (max (b - s) 0)

theorem law_zero (a : ℝ) : law a 0 = 0 := by unfold law; simp

theorem dF_nonneg {a T : ℝ} (ha : 0 < a) (hT : 0 ≤ T) : 0 ≤ dF a T := by unfold dF; positivity

/-- at or below the threshold the pulls are locked: Newton's law for the sum -/
theorem below_threshold {a s b c y u : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c) (hbs : b ≤ s) : SolvesT a s b c y u ↔ (u = 0 ∧ y = b + c) := by
  constructor
  · rintro ⟨hy, hu, htot, (⟨hu0, hbar⟩ | ⟨rfl, _⟩)⟩
    · have h : 0 < dF a (y + u) := by unfold dF; have : 0 < y + u := by linarith
                                      positivity
      linarith
    · rw [add_zero] at htot; have := flux_sum ha hy; exact ⟨rfl, by linarith⟩
  · rintro ⟨rfl, rfl⟩
    have hy : 0 ≤ b + c := by linarith
    refine ⟨hy, le_rfl, ?_, Or.inr ⟨rfl, by linarith [dF_nonneg ha hy]⟩⟩
    rw [add_zero]; have := flux_sum ha hy; linarith

/-- above the threshold the problem is the first equation's with s moved from ordinary to cold matter -/
theorem shift {a s b c y u : ℝ} : SolvesT a s b c y u ↔ Solves a (b - s) (c + s) y u := by
  unfold SolvesT Solves
  constructor
  · rintro ⟨h1, h2, h3, (⟨h4, h5⟩ | ⟨h4, h5⟩)⟩
    · exact ⟨h1, h2, by linarith, Or.inl ⟨h4, by linarith⟩⟩
    · exact ⟨h1, h2, by linarith, Or.inr ⟨h4, by linarith⟩⟩
  · rintro ⟨h1, h2, h3, (⟨h4, h5⟩ | ⟨h4, h5⟩)⟩
    · exact ⟨h1, h2, by linarith, Or.inl ⟨h4, by linarith⟩⟩
    · exact ⟨h1, h2, by linarith, Or.inr ⟨h4, by linarith⟩⟩

/-- THE RULE WITH A THRESHOLD: one static solution; ordinary matter feels the stronger of the law (its pull counted from the threshold) and Newton's pull of both -/
theorem threshold_rule {a s b c : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (hb : 0 < b) (hc : 0 ≤ c) :
    ∃ y u : ℝ, SolvesT a s b c y u ∧ y + u = max (lawT a s b) (b + c) ∧ ∀ y' u', SolvesT a s b c y' u' → y' = y ∧ u' = u := by
  by_cases hbs : b ≤ s
  · refine ⟨b + c, 0, (below_threshold ha hb hc hbs).2 ⟨rfl, rfl⟩, ?_, fun y' u' h => ?_⟩
    · unfold lawT; rw [max_eq_right (by linarith : b - s ≤ 0), law_zero, max_eq_right (by linarith), add_zero]
    · obtain ⟨h1, h2⟩ := (below_threshold ha hb hc hbs).1 h; exact ⟨h2, h1⟩
  · push Not at hbs
    have hb' : 0 < b - s := by linarith
    have hc' : 0 ≤ c + s := by linarith
    refine ⟨coldPull a (b - s) (c + s), max (law a (b - s)) (b - s + (c + s)) - coldPull a (b - s) (c + s), shift.2 ((max_rule ha hb' hc').2 ⟨rfl, by ring⟩), ?_, fun y' u' h => ?_⟩
    · unfold lawT; rw [max_eq_left hb'.le, show b - s + (c + s) = b + c by ring]; ring
    · obtain ⟨h1, h2⟩ := (max_rule ha hb' hc').1 (shift.1 h); exact ⟨h1, by linarith⟩

/-- WITHOUT A THRESHOLD the law opens in well mixed matter (share f of it ordinary) at every total pull below a f / (1 - f): 0.185 a0 for the cosmic mix -/
theorem mix_opens {a f T : ℝ} (ha : 0 < a) (hf : 0 < f) (hf1 : f < 1) (hT : 0 < T) : T < law a (f * T) ↔ T < a * f / (1 - f) := by
  have h := law_le_iff ha (mul_pos hf hT).le hT.le
  rw [← not_le, h, not_le, lt_div_iff₀ (by linarith)]; unfold dF; rw [div_lt_iff₀ (by positivity)]
  constructor
  · intro h1; nlinarith
  · intro h1; nlinarith [mul_pos hT (sub_pos.2 h1)]

/-- THE WINDOW: two places, the web with share f and a galaxy's outskirts with share p of matter that feeds the law, at the same total Newton pull T. The web is left to Newton and the outskirts feel the law
exactly when T lies between the two opening points -/
theorem share_window {a f p T : ℝ} (ha : 0 < a) (hf : 0 < f) (hf1 : f < 1) (hp : 0 < p) (hp1 : p < 1) (hT : 0 < T) :
    (law a (f * T) ≤ T ∧ T < law a (p * T)) ↔ (a * f / (1 - f) ≤ T ∧ T < a * p / (1 - p)) := by
  rw [← not_lt, mix_opens ha hf hf1 hT, not_lt, mix_opens ha hp hp1 hT]

/-- NO WINDOW IF THE WEB HAS THE LARGER SHARE: then, wherever the web is left to Newton, so are the outskirts at the same pull. With all ordinary matter counted this is the case -/
theorem no_window {a f p T : ℝ} (ha : 0 < a) (hp : 0 < p) (hpf : p ≤ f) (hT : 0 < T) (web : law a (f * T) ≤ T) : law a (p * T) ≤ T := by
  have hf : 0 < f := lt_of_lt_of_le hp hpf
  rw [law_le_iff ha (mul_pos hf hT).le hT.le] at web
  rw [law_le_iff ha (mul_pos hp hT).le hT.le]
  exact le_trans (mul_le_mul_of_nonneg_right hpf hT.le) web

/-- the least threshold for a share q ^ 2 of cold matter (q = square root of 1 - f, f = the share of ordinary matter) -/
def sMin (a q : ℝ) : ℝ := a * (1 - q) ^ 2

/-- WELL MIXED MATTER STAYS NEWTONIAN AT EVERY PULL: with s = a (1 - sqrt(1 - f))^2, matter of which a share f = 1 - q^2 is ordinary never opens the law -/
theorem mix_locked {a q T : ℝ} (ha : 0 < a) (hT : 0 ≤ T) : lawT a (sMin a q) ((1 - q ^ 2) * T) ≤ T := by
  unfold lawT; rw [law_le_iff ha (le_max_right _ _) hT]
  refine max_le ?_ (dF_nonneg ha hT)
  unfold dF sMin; rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (a * (1 - q) - q * T)]

/-- AND IT IS THE LEAST: any smaller threshold lets the law open in the same mix at the total pull T = a (1 - q) / q -/
theorem least_threshold {a q s : ℝ} (ha : 0 < a) (hq : 0 < q) (hq1 : q < 1) (hs : s < sMin a q) :
    a * (1 - q) / q < lawT a s ((1 - q ^ 2) * (a * (1 - q) / q)) := by
  have hT : 0 < a * (1 - q) / q := div_pos (mul_pos ha (by linarith)) hq
  have e : dF a (a * (1 - q) / q) = (1 - q ^ 2) * (a * (1 - q) / q) - sMin a q := by
    unfold dF sMin
    have h1 : a + a * (1 - q) / q ≠ 0 := by positivity
    have h2 : a + a * (1 - q) / q = a / q := by field_simp; ring
    rw [h2]; field_simp; ring
  by_contra h; push Not at h
  unfold lawT at h; rw [law_le_iff ha (le_max_right _ _) hT.le, e] at h
  have := le_max_left ((1 - q ^ 2) * (a * (1 - q) / q) - s) 0
  linarith

/-- its reach ends: where ordinary matter's own Newton pull is at or below s the law is off, whatever the cold matter does -/
theorem beyond_reach {a s b c y u : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c) (hbs : b ≤ s) (h : SolvesT a s b c y u) : y + u = b + c := by
  obtain ⟨h1, h2⟩ := (below_threshold ha hb hc hbs).1 h; linarith

section DirectionsT
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- the threshold keeps the field energy strictly convex for every pair of directions -/
theorem energyT_strictConvex {a s : ℝ} (ha : 0 < a) (hs : 0 ≤ s) : StrictConvexOn ℝ univ (fun p : E × E => U a p + s * ‖p.2‖) := by
  have h : ConvexOn ℝ univ (fun p : E × E => s * ‖p.2‖) := by
    refine ⟨convex_univ, ?_⟩
    rintro ⟨y₁, u₁⟩ - ⟨y₂, u₂⟩ - p t hp ht _
    simp only [Prod.snd_add, Prod.smul_snd, smul_eq_mul]
    have h1 : ‖p • u₁ + t • u₂‖ ≤ p * ‖u₁‖ + t * ‖u₂‖ := by
      calc _ ≤ ‖p • u₁‖ + ‖t • u₂‖ := norm_add_le _ _
        _ = _ := by rw [norm_smul, norm_smul, Real.norm_of_nonneg hp, Real.norm_of_nonneg ht]
    nlinarith [mul_le_mul_of_nonneg_left h1 hs]
  exact (energy_strictConvex ha).add_convexOn h

/-- the static problem of the second equation, with its threshold term, has at most one configuration of least energy as well -/
theorem one_solutionT {V ι : Type*} [AddCommGroup V] [Module ℝ V] [Fintype ι] {a s : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (G : V →ₗ[ℝ] (ι → E × E)) (hG : Function.Injective G)
    (w : ι → ℝ) (hw : ∀ i, 0 < w i) (ℓ : V →ₗ[ℝ] ℝ) (q : V → ℝ) (hq : ConvexOn ℝ univ q) {v₁ v₂ : V}
    (h₁ : IsMinOn (fun v => ∑ i, w i * (U a (G v i) + s * ‖(G v i).2‖) - ℓ v + q v) univ v₁) (h₂ : IsMinOn (fun v => ∑ i, w i * (U a (G v i) + s * ‖(G v i).2‖) - ℓ v + q v) univ v₂) : v₁ = v₂ := by
  exact one_min (energyT_strictConvex ha hs) G hG w hw ℓ q hq h₁ h₂
end DirectionsT

/-! ## 7. The fork that every local field energy faces -/

section Fork
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type*}

/-- the field picks its state by least energy: at Newton pulls `N` (all matter) and `P` (ordinary matter) the pulls `y`, `u` and any further local fields `w` minimise `H y u w - N y - P u`. The cold part feels `y`, ordinary matter and light feel `y + u` -/
def Picks (H : E → E → W → ℝ) (N P y u : E) (w : W) : Prop := ∀ (y' u' : E) (w' : W), H y u w - ⟪N, y⟫ - ⟪P, u⟫ ≤ H y' u' w' - ⟪N, y'⟫ - ⟪P, u'⟫

/-- pulls never answer backwards, for any energy `H` at all, convex or not -/
theorem picks_monotone {H : E → E → W → ℝ} {N₁ P₁ y₁ u₁ N₂ P₂ y₂ u₂ : E} {w₁ w₂ : W} (h₁ : Picks H N₁ P₁ y₁ u₁ w₁) (h₂ : Picks H N₂ P₂ y₂ u₂ w₂) :
    0 ≤ ⟪N₁ - N₂, y₁ - y₂⟫ + ⟪P₁ - P₂, u₁ - u₂⟫ := by
  have a := h₁ y₂ u₂ w₂
  have b := h₂ y₁ u₁ w₁
  simp only [inner_sub_left, inner_sub_right]; linarith

/-- two places with the same pull from cold dark energy, `N₁ - P₁ = N₂ - P₂`: along the added ordinary pull, ordinary matter and light are pulled at least as hard where there is more of it. Any energy, any directions; `y + u` is the TOTAL pull -/
theorem same_cold {H : E → E → W → ℝ} {N₁ P₁ y₁ u₁ N₂ P₂ y₂ u₂ : E} {w₁ w₂ : W} (h₁ : Picks H N₁ P₁ y₁ u₁ w₁) (h₂ : Picks H N₂ P₂ y₂ u₂ w₂) (same : N₁ - P₁ = N₂ - P₂) :
    ⟪P₂ - P₁, y₁ + u₁⟫ ≤ ⟪P₂ - P₁, y₂ + u₂⟫ := by
  have h := picks_monotone h₁ h₂
  have e : N₁ - N₂ = P₁ - P₂ := by rw [sub_eq_sub_iff_add_eq_add] at same ⊢; rw [same, add_comm]
  rw [e] at h
  simp only [inner_sub_left, inner_sub_right, inner_add_right] at h ⊢; linarith

/-- THE FORK. Outskirts of a galaxy that keeps its halo: cold pull `c`, ordinary pull `p c`. Well mixed matter at the same cold pull: ordinary pull `q c` with `p < q` (`q = 1/5.41`). Whatever the energy, light and ordinary matter in the mix are pulled at least as hard as in the outskirts. So a law that acts in the outskirts acts in the cosmic web -/
theorem light_in_mix {H : E → E → W → ℝ} {p q : ℝ} {c y u ym um : E} {w wm : W} (out : Picks H (c + p • c) (p • c) y u w) (mix : Picks H (c + q • c) (q • c) ym um wm) (less : p < q) :
    ⟪c, y + u⟫ ≤ ⟪c, ym + um⟫ := by
  have h := same_cold out mix (by rw [add_sub_cancel_right, add_sub_cancel_right])
  rw [← sub_smul, inner_smul_left, inner_smul_left] at h
  simp only [conj_trivial] at h
  exact le_of_mul_le_mul_left h (sub_pos.2 less)

/-- the same as a bound: if ordinary matter and light in the mix feel Newton's pull `(1 + q) c`, then in the outskirts they feel at most that, so at most `(q - p) / (1 + p)` more than Newton's pull there -/
theorem fork_total {H : E → E → W → ℝ} {p q : ℝ} {c y u ym um : E} {w wm : W} (out : Picks H (c + p • c) (p • c) y u w) (mix : Picks H (c + q • c) (q • c) ym um wm) (less : p < q) (newton : ym + um = c + q • c) :
    ⟪c, y + u⟫ ≤ (1 + q) * ‖c‖ ^ 2 := by
  have h := light_in_mix out mix less
  have e : ⟪c, c + q • c⟫ = (1 + q) * ‖c‖ ^ 2 := by rw [inner_add_right, inner_smul_right, real_inner_self_eq_norm_sq]; ring
  rw [newton, e] at h; exact h

/-- the extra pull `u` alone, at the same TOTAL Newton pull `N`: it never falls when the share of ordinary matter rises -/
theorem share_rises {H : E → E → W → ℝ} {f p : ℝ} {N y u ym um : E} {w wm : W} (mix : Picks H N (f • N) ym um wm) (h : Picks H N (p • N) y u w) (less : p < f) : ⟪N, u⟫ ≤ ⟪N, um⟫ := by
  have h1 := picks_monotone h mix
  rw [sub_self, inner_zero_left, zero_add, ← sub_smul, inner_smul_left, inner_sub_right] at h1
  simp only [conj_trivial] at h1
  by_contra hu; push Not at hu
  nlinarith [mul_pos (sub_pos.2 less) (sub_pos.2 hu)]

/-- if the mix feels no extra pull at `N`, a smaller share feels none along `N` either. This is about `u`, the pull beyond the cold part's, not about the total -/
theorem share_fork {H : E → E → W → ℝ} {f p : ℝ} {N y u ym : E} {w wm : W} (mix : Picks H N (f • N) ym 0 wm) (h : Picks H N (p • N) y u w) (less : p < f) : ⟪N, u⟫ ≤ 0 :=
  (share_rises mix h less).trans_eq (inner_zero_right N)

/-- the same read the other way round: where ordinary matter with less than its cosmic share is pulled harder than the cold part, the mix has an extra pull at that `N` as well -/
theorem fork_price {H : E → E → W → ℝ} {f p : ℝ} {N y u : E} {w : W} (h : Picks H N (p • N) y u w) (less : p < f) (hu : 0 < ⟪N, u⟫) : ∀ ym wm, ¬ Picks H N (f • N) ym 0 wm :=
  fun _ _ hm => absurd (share_fork hm h less) (not_le.2 hu)
end Fork

/-! ## 8. The web's own pull ends the law round a galaxy, and one potential cannot be blind to it -/

section WebPull
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]

/-- a function with a rising slope lies on or above its tangents -/
lemma above_tangent {f g : ℝ → ℝ} (hd : ∀ x, 0 ≤ x → HasDerivAt f (g x) x) (hm : StrictMonoOn g (Ici 0)) {n T : ℝ} (hn : 0 ≤ n) (hT : 0 ≤ T) : f n + g n * (T - n) ≤ f T := by
  rcases lt_trichotomy n T with h | h | h
  · obtain ⟨c, hc, e⟩ := exists_hasDerivAt_eq_slope f g h (fun x hx => (hd x (hn.trans hx.1)).continuousAt.continuousWithinAt) (fun x hx => hd x (hn.trans hx.1.le))
    have h1 : g n < g c := hm (mem_Ici.2 hn) (mem_Ici.2 (hn.trans hc.1.le)) hc.1
    rw [eq_div_iff (by linarith)] at e
    nlinarith
  · subst h; simp
  · obtain ⟨c, hc, e⟩ := exists_hasDerivAt_eq_slope f g h (fun x hx => (hd x (hT.trans hx.1)).continuousAt.continuousWithinAt) (fun x hx => hd x (hT.trans hx.1.le))
    have h1 : g c < g n := hm (mem_Ici.2 (hT.trans hc.1.le)) (mem_Ici.2 hn) hc.2
    rw [eq_div_iff (by linarith)] at e
    nlinarith

/-- and strictly below the tangent drawn at the far end -/
lemma below_end_tangent {f g : ℝ → ℝ} (hd : ∀ x, 0 ≤ x → HasDerivAt f (g x) x) (hm : StrictMonoOn g (Ici 0)) {n T : ℝ} (hn : 0 ≤ n) (h : n < T) : f T - f n < g T * (T - n) := by
  obtain ⟨c, hc, e⟩ := exists_hasDerivAt_eq_slope f g h (fun x hx => (hd x (hn.trans hx.1)).continuousAt.continuousWithinAt) (fun x hx => hd x (hn.trans hx.1.le))
  have h1 : g c < g T := hm (mem_Ici.2 (hn.trans hc.1.le)) (mem_Ici.2 (hn.trans h.le)) hc.2
  rw [eq_div_iff (by linarith)] at e
  nlinarith

/-- THE WEB'S PULL ENDS THE LAW: at a place where all matter pulls with `N` and the matter that feeds the law pulls with `b`, in any two directions, the field stays Newton's (cold pull `N`, no extra pull) exactly when `N` is at least as strong as the
law's pull `law b`. So round a galaxy the law reaches only as far as its own pull there beats the web's -/
theorem web_closes {a : ℝ} (ha : 0 < a) (N b : E) : Picks (fun y u (_ : Unit) => U a (y, u)) N b N 0 () ↔ law a ‖b‖ ≤ ‖N‖ := by
  have eN : ⟪N, N⟫ = ‖N‖ ^ 2 := real_inner_self_eq_norm_sq N
  constructor
  · intro h
    by_contra hlt; push Not at hlt
    have hn := norm_nonneg N
    have hb : 0 < ‖b‖ := by
      rcases (norm_nonneg b).lt_or_eq with h0 | h0
      · exact h0
      · exfalso; rw [← h0] at hlt; have : law a 0 = 0 := by unfold law; simp
        linarith
    set T := law a ‖b‖ with hTdef
    have hdT : dF a T = ‖b‖ := law_inverse ha hb.le
    have h2 := below_end_tangent (f := F a) (g := dF a) (fun x hx => F_deriv ha hx) (dF_strictMono ha) hn hlt
    have h1 := h N (((T - ‖N‖) / ‖b‖) • b) ()
    have nu : ‖((T - ‖N‖) / ‖b‖) • b‖ = T - ‖N‖ := by
      rw [norm_smul, Real.norm_of_nonneg (div_nonneg (by linarith) hb.le)]; field_simp
    have iu : ⟪b, ((T - ‖N‖) / ‖b‖) • b⟫ = (T - ‖N‖) * ‖b‖ := by
      rw [inner_smul_right, real_inner_self_eq_norm_sq]; field_simp
    simp only [U, norm_zero, add_zero, inner_zero_right, sub_zero, nu, iu] at h1
    rw [show ‖N‖ + (T - ‖N‖) = T by ring] at h1
    rw [hdT] at h2
    nlinarith
  · intro h y' u' _
    have hb : ‖b‖ ≤ dF a ‖N‖ := (law_le_iff ha (norm_nonneg b) (norm_nonneg N)).1 h
    have h1 := above_tangent (f := F a) (g := dF a) (fun x hx => F_deriv ha hx) (dF_strictMono ha) (norm_nonneg N) (add_nonneg (norm_nonneg y') (norm_nonneg u'))
    have h2 := above_tangent (f := Fc a) (g := dFc a) (fun x hx => Fc_deriv ha hx) (dFc_strictMono ha) (norm_nonneg N) (norm_nonneg y')
    have fs := flux_sum ha (norm_nonneg N)
    have es := energy_sum a ‖N‖
    have i1 := real_inner_le_norm N y'
    have i2 := real_inner_le_norm b u'
    have i3 := mul_le_mul_of_nonneg_right hb (norm_nonneg u')
    simp only [U, norm_zero, add_zero, inner_zero_right, sub_zero, eN]
    have key : dF a ‖N‖ * (‖y'‖ + ‖u'‖ - ‖N‖) + dFc a ‖N‖ * (‖y'‖ - ‖N‖) = ‖N‖ * (‖y'‖ - ‖N‖) + dF a ‖N‖ * ‖u'‖ := by
      have : dFc a ‖N‖ = ‖N‖ - dF a ‖N‖ := by linarith
      rw [this]; ring
    nlinarith
end WebPull

/-- the flux of an energy that reads only second derivatives of its potential: for the potential `k log r` the stresses along and across are functions `α`, `β` of `k / r ^ 2` alone, and `r ^ 2` times the outward flux is `r` times a function of
`k / r ^ 2` -/
lemma blind_flux {α : ℝ → ℝ} (β : ℝ → ℝ) {α' k r : ℝ} (hr : 0 < r) (h : HasDerivAt α α' (k / r ^ 2)) :
    ∃ d, HasDerivAt (fun s => α (k / s ^ 2)) d r ∧ r ^ 2 * (d + 2 / r * (α (k / r ^ 2) - β (k / r ^ 2))) = r * (-2 * (k / r ^ 2) * α' + 2 * (α (k / r ^ 2) - β (k / r ^ 2))) := by
  have h0 : r ≠ 0 := hr.ne'
  have h1 : HasDerivAt (fun s : ℝ => k / s ^ 2) (-(2 * k / r ^ 3)) r := by
    have h2 := ((hasDerivAt_pow 2 r).inv (pow_ne_zero 2 h0)).const_mul k
    refine (h2.congr_deriv ?_).congr_of_eventuallyEq (Filter.Eventually.of_forall fun s => ?_)
    · field_simp; norm_num; ring
    · simp [div_eq_mul_inv]
  refine ⟨α' * -(2 * k / r ^ 3), h.comp r h1, ?_⟩
  field_simp

/-- NO LAW THAT IS BLIND TO AN OUTSIDE PULL, from one potential, the algebra. Assumed, not proved: an energy that cannot see a uniform pull is one of second derivatives (`blind_flux`), or Newton's or one of the Galileon terms. Round a mass with a flat curve (potential `k log r`) its flux through a sphere of
radius `r` is `r` or `r ^ 3` times a function of `k / r ^ 2`. The flux has to be the mass, the same at every radius, and the law has `k ^ 2 = G M a₀`. No two functions do that for every mass -/
theorem no_blind_law : ¬ ∃ C G : ℝ → ℝ, ∀ k r : ℝ, 0 < k → 0 < r → r * C (k / r ^ 2) + r ^ 3 * G (k / r ^ 2) = k ^ 2 := by
  rintro ⟨C, G, h⟩
  have h1 := h 1 1 one_pos one_pos
  have h2 := h 4 2 (by norm_num) (by norm_num)
  have h3 := h 9 3 (by norm_num) (by norm_num)
  norm_num at h1 h2 h3
  linarith

/-! ## Every wrong twin is false -/

set_option linter.unusedVariables false

/-! ### Examples in numbers. They also show that the premises can hold. -/

lemma law_six : law 6 1 = 3 := (law_unique (by norm_num) (by norm_num) (by norm_num) (by unfold dF; norm_num)).symm

lemma solves_six : Solves 6 1 0 0 3 := ⟨le_rfl, by norm_num, by unfold dFc dF; norm_num, Or.inl ⟨by norm_num, by unfold dF; norm_num⟩⟩

lemma solvesT_three : SolvesT 3 (1 / 2) 1 0 (3 / 5) (9 / 10) := ⟨by norm_num, by norm_num, by unfold dFc dF; norm_num, Or.inl ⟨by norm_num, by unfold dF; norm_num⟩⟩

lemma picks_square (N P : ℝ) : Picks (fun (y u : ℝ) (_ : Unit) => (y ^ 2 + u ^ 2) / 2) N P N P () := by
  intro y' u' _; simp only [RCLike.inner_apply, conj_trivial]; nlinarith [sq_nonneg (y' - N), sq_nonneg (u' - P)]

lemma mul_le_abs (P u : ℝ) {k : ℝ} (hP : |P| ≤ k) : u * P ≤ k * |u| := by
  calc u * P ≤ |u * P| := le_abs_self _
    _ = |u| * |P| := abs_mul _ _
    _ ≤ |u| * k := mul_le_mul_of_nonneg_left hP (abs_nonneg _)
    _ = k * |u| := mul_comm _ _

lemma picks_abs (N P : ℝ) (hP : |P| ≤ 1) : Picks (fun (y u : ℝ) (_ : Unit) => y ^ 2 / 2 + |u|) N P N 0 () := by
  intro y' u' _; simp only [RCLike.inner_apply, conj_trivial, abs_zero]
  have h1 := mul_le_abs P u' hP
  nlinarith [sq_nonneg (y' - N)]

/-- an energy with a kink at y = 2, u = 0: that state is picked at every pull up to 10 -/
lemma picks_kink (N P : ℝ) (hN : |N| ≤ 10) (hP : |P| ≤ 10) : Picks (fun (y u : ℝ) (_ : Unit) => 10 * |y - 2| + 10 * |u|) N P 2 0 () := by
  intro y' u' _; simp only [RCLike.inner_apply, conj_trivial, sub_self, abs_zero]
  have h1 := mul_le_abs P u' hP
  have h2 := mul_le_abs N (y' - 2) hN
  nlinarith

theorem flux_sum_false : ¬ (∀ {a x : ℝ} (ha : 0 < a) (hx : 0 ≤ x),
    dF a x + dFc a x = 2 * x) := by
  intro h
  have h1 := h (a := 1) (x := 1) one_pos zero_le_one; rw [flux_sum one_pos zero_le_one] at h1; norm_num at h1

theorem energy_sum_false : ¬ (∀ (a x : ℝ),
    F a x + Fc a x = x ^ 2) := by
  intro h
  have h1 := h 1 1; rw [energy_sum] at h1; norm_num at h1

theorem law_inverse_false : ¬ (∀ {a b : ℝ} (ha : 0 < a) (hb : 0 ≤ b),
    dF a (law a b) = 2 * b) := by
  intro h
  have h1 := h (a := 1) (b := 1) one_pos zero_le_one; rw [law_inverse one_pos zero_le_one] at h1; norm_num at h1

theorem extra_pull_false : ¬ (∀ {a b : ℝ} (ha : 0 < a) (hb : 0 ≤ b),
    law a b - b = dF a (law a b)) := by
  intro h
  have h1 := h (a := 6) (b := 1) (by norm_num) (by norm_num); rw [law_six] at h1; unfold dF at h1; norm_num at h1

theorem max_rule_false : ¬ (∀ {a b c y u : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c),
    Solves a b c y u ↔ (y = coldPull a b c ∧ y + u = min (law a b) (b + c))) := by
  intro h
  have h1 := ((h (a := 6) (b := 1) (c := 0) (y := 0) (u := 3) (by norm_num) one_pos le_rfl).1 solves_six).2
  rw [law_six, min_eq_right (by norm_num)] at h1; norm_num at h1

theorem one_static_false : ¬ (∀ {a b c : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c),
    ∃! p : ℝ × ℝ, (Solves a b c p.1 p.2 ∧ 0 < p.2)) := by
  intro h
  obtain ⟨p, ⟨hp, hpos⟩, -⟩ := h (a := 1) (b := 1) (c := 1) one_pos one_pos zero_le_one
  obtain ⟨h1, h2⟩ := (max_rule one_pos one_pos zero_le_one).1 hp
  have hl : law 1 1 ≤ 1 + 1 := (law_le_iff one_pos zero_le_one (by norm_num)).2 (by unfold dF; norm_num)
  unfold coldPull at h1; rw [ite_eq_left hl] at h1; rw [max_eq_right hl] at h2; linarith

theorem cold_between_false : ¬ (∀ {a b c y u : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c) (h : Solves a b c y u),
    b + c ≤ y ∧ y ≤ y + u) := by
  intro h
  have h1 := (h (a := 6) (b := 1) (c := 0) (by norm_num) one_pos le_rfl solves_six).1; norm_num at h1

theorem edge_false : ¬ (∀ {a b : ℝ} (ha : 0 < a) (hb : 0 < b),
    a * (law a b - b) / (a - (law a b - b)) = 2 * law a b) := by
  intro h
  have h1 := h (a := 6) (b := 1) (by norm_num) one_pos; rw [edge (by norm_num) one_pos, law_six] at h1; norm_num at h1

theorem energy_fixed_false : ¬ (∀ {a : ℝ} (ha : 0 < a) (W : ℝ → ℝ → ℝ) (h0 : W 0 0 = 0)
    (hlaw : ∀ gc, 0 ≤ gc → ∀ gb, gc < gb → HasDerivAt (fun x => W x gc) (dF a gb) gb)
    (hcont : ∀ gc, 0 ≤ gc → ContinuousOn (fun x => W x gc) (Ici gc))
    (hnewton : ∀ g, 0 < g → HasDerivAt (fun x => W x x) g g) (hcontd : ContinuousOn (fun x => W x x) (Ici 0)),
    ∀ gc, 0 ≤ gc → ∀ gb, gc ≤ gb → W gb gc = F a gb + 2 * Fc a gc) := by
  intro h
  have h1 := h (a := 1) one_pos (fun gb gc => F 1 gb + Fc 1 gc) (by simp [F, Fc])
    (fun gc hgc gb hgb => (F_deriv one_pos (hgc.trans hgb.le)).add_const _)
    (fun gc hgc x hx => ((F_deriv one_pos (hgc.trans hx)).continuousAt.add continuousAt_const).continuousWithinAt)
    (fun g hg => by have h2 := (F_deriv one_pos hg.le).add (Fc_deriv one_pos hg.le); rw [flux_sum one_pos hg.le] at h2; exact h2)
    (fun x hx => ((F_deriv one_pos hx).continuousAt.add (Fc_deriv one_pos hx).continuousAt).continuousWithinAt) 1 zero_le_one 1 le_rfl
  have h3 : Fc 1 0 < Fc 1 1 := Fc_strictMono one_pos (mem_Ici.2 le_rfl) (mem_Ici.2 zero_le_one) one_pos
  have h4 : Fc 1 0 = 0 := by simp [Fc]
  linarith

theorem energy_strictConvex_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {a : ℝ} (ha : 0 < a),
    StrictConcaveOn ℝ univ (U (E := E) a)) := by
  intro h
  have hne : ((1:ℝ), (0:ℝ)) ≠ ((-1:ℝ), (0:ℝ)) := fun e => by have := congrArg Prod.fst e; norm_num at this
  exact absurd ((h (E := ℝ) (a := 1) one_pos).2 (mem_univ _) (mem_univ _) hne (by norm_num : (0:ℝ) < 1 / 2) (by norm_num : (0:ℝ) < 1 / 2) (by norm_num)) (not_lt.2 ((energy_strictConvex (E := ℝ) (a := 1) one_pos).2 (mem_univ _) (mem_univ _) hne (by norm_num : (0:ℝ) < 1 / 2) (by norm_num : (0:ℝ) < 1 / 2) (by norm_num)).le)

theorem one_solution_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {V ι : Type} [AddCommGroup V] [Module ℝ V] [Fintype ι] {a : ℝ} (ha : 0 < a) (G : V →ₗ[ℝ] (ι → E × E)) (hG : ∀ v, G v = G v)
    (w : ι → ℝ) (hw : ∀ i, 0 < w i) (ℓ : V →ₗ[ℝ] ℝ) (q : V → ℝ) (hq : ConvexOn ℝ univ q) {v₁ v₂ : V}
    (h₁ : IsMinOn (fun v => ∑ i, w i * U a (G v i) - ℓ v + q v) univ v₁) (h₂ : IsMinOn (fun v => ∑ i, w i * U a (G v i) - ℓ v + q v) univ v₂),
    v₁ = v₂) := by
  intro h
  have h1 := h (E := ℝ) (V := ℝ) (ι := Unit) (a := 1) one_pos 0 (fun _ => rfl) (fun _ => 1) (fun _ => one_pos) 0 (fun _ => 0) (convexOn_const 0 convex_univ) (v₁ := 0) (v₂ := 1)
    (isMinOn_iff.2 fun v _ => by simp) (isMinOn_iff.2 fun v _ => by simp)
  norm_num at h1

theorem remainder_sum_false : ¬ (∀ {a x : ℝ} (ha : 0 < a) (hx : 0 ≤ x),
    hF a x + hFc a x = x ^ 2 / 2) := by
  intro h
  have h1 := h (a := 1) (x := 1) one_pos zero_le_one; rw [remainder_sum one_pos zero_le_one] at h1; norm_num at h1

theorem lapse_sign_false : ¬ (∀ {a y u : ℝ} (ha : 0 < a) (hy : 0 ≤ y) (hu : 0 ≤ u),
    hFc a y + hF a (y + u) ≤ 0) := by
  intro h
  have h1 := h (a := 1) (y := 0) (u := 1) one_pos le_rfl zero_le_one
  have h2 := Real.log_two_lt_d9
  have e : Real.log (1 + 1) = Real.log 2 := by norm_num
  unfold hFc hF F Fc dF dFc at h1; simp only [zero_add, zero_div, div_one, add_zero, Real.log_one, mul_zero, e] at h1; norm_num at h1; linarith

theorem swap_unseen_false : ¬ (∀ {ι : Type} [Fintype ι] (E : (ι → ℝ) → (ι → ℝ) → ℝ) (pb pc : (ι → ℝ) → (ι → ℝ) → ι → ℝ)
    (hE : ∀ b c δ ε, HasDerivAt (fun t : ℝ => E (b + t • δ) (c + t • ε)) (∑ i, (pb b c i * δ i + pc b c i * ε i)) 0)
    (fall : ∀ b c i j, pb b c i - pb b c j = pc b c i - pc b c j) (b c δ : ι → ℝ) (hδ : ∑ i, δ i = 0),
    E (b + δ) (c + δ) = E b c ∧ pb (b + δ) (c - δ) = pb b c) := by
  intro h
  have h1 := (h (ι := Fin 2) (fun b c => (b 0 + c 0) ^ 2 / 2) (fun b c i => if i = 0 then b 0 + c 0 else 0) (fun b c i => if i = 0 then b 0 + c 0 else 0)
    (fun b c δ ε => by
      have h2 : HasDerivAt (fun t : ℝ => b 0 + t * δ 0 + (c 0 + t * ε 0)) (1 * δ 0 + 1 * ε 0) 0 := (((hasDerivAt_id (0:ℝ)).mul_const (δ 0)).const_add (b 0)).add (((hasDerivAt_id (0:ℝ)).mul_const (ε 0)).const_add (c 0))
      have h3 := (h2.pow 2).div_const 2
      refine h3.congr_deriv ?_
      simp [Fin.sum_univ_two]; ring) (fun b c i j => rfl) 0 0 ![1, -1] (by simp [Fin.sum_univ_two])).1
  norm_num at h1

theorem one_coupling_false : ¬ (∀ {Kbb Kbc Kcb Kcc : ℝ} (react : ∀ b c : ℝ, b * (Kbc * c) = c * (Kcb * b)) (fall : ∀ b c : ℝ, Kbb * b + Kbc * c = Kcb * b + Kcc * c),
    ∀ b c : ℝ, Kbb * b + Kbc * c = Kbb * (b + 2 * c)) := by
  intro h
  have h1 := h (Kbb := 1) (Kbc := 1) (Kcb := 1) (Kcc := 1) (fun b c => by ring) (fun b c => by ring) 0 1; norm_num at h1

theorem mix_opens_false : ¬ (∀ {a f T : ℝ} (ha : 0 < a) (hf : 0 < f) (hf1 : f < 1) (hT : 0 < T),
    T < law a (f * T) ↔ T < a * f) := by
  intro h
  have h1 := (h (a := 1) (f := 1 / 2) (T := 3 / 4) one_pos (by norm_num) (by norm_num) (by norm_num)).1 ((mix_opens (a := 1) (f := 1 / 2) (T := 3 / 4) one_pos (by norm_num) (by norm_num) (by norm_num)).2 (by norm_num))
  norm_num at h1

theorem share_window_false : ¬ (∀ {a f p T : ℝ} (ha : 0 < a) (hf : 0 < f) (hf1 : f < 1) (hp : 0 < p) (hp1 : p < 1) (hT : 0 < T),
    (law a (f * T) ≤ T ∧ T < law a (p * T)) ↔ (a * f / (1 - f) ≤ T ∧ T < a * p)) := by
  intro h
  have w := (share_window (a := 1) (f := 1 / 10) (p := 1 / 2) (T := 3 / 4) one_pos (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)).2 ⟨by norm_num, by norm_num⟩
  have h1 := ((h (a := 1) (f := 1 / 10) (p := 1 / 2) (T := 3 / 4) one_pos (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)).1 w).2
  norm_num at h1

theorem no_window_false : ¬ (∀ {a f p T : ℝ} (ha : 0 < a) (hp : 0 < p) (hpf : f ≤ p) (hT : 0 < T) (web : law a (f * T) ≤ T),
    law a (p * T) ≤ T) := by
  intro h
  have w := (share_window (a := 1) (f := 1 / 10) (p := 1 / 2) (T := 3 / 4) one_pos (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)).2 ⟨by norm_num, by norm_num⟩
  have h1 := h (a := 1) (f := 1 / 10) (p := 1 / 2) (T := 3 / 4) one_pos (by norm_num) (by norm_num) (by norm_num) w.1
  exact absurd h1 (not_le.2 w.2)

theorem threshold_rule_false : ¬ (∀ {a s b c : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (hb : 0 < b) (hc : 0 ≤ c),
    ∃ y u : ℝ, SolvesT a s b c y u ∧ y + u = min (lawT a s b) (b + c) ∧ ∀ y' u', SolvesT a s b c y' u' → y' = y ∧ u' = u) := by
  intro h
  obtain ⟨y, u, h1, h2, -⟩ := h (a := 6) (s := 0) (b := 1) (c := 0) (by norm_num) le_rfl one_pos le_rfl
  have h3 : Solves 6 1 0 y u := by have := shift.1 h1; simpa using this
  have h4 := ((max_rule (by norm_num) one_pos le_rfl).1 h3).2
  rw [law_six] at h4
  have h5 := le_max_left (3:ℝ) (1 + 0)
  have h6 := min_le_right (lawT 6 0 1) (1 + 0)
  linarith

theorem mix_locked_false : ¬ (∀ {a q T : ℝ} (ha : 0 < a) (hT : 0 ≤ T),
    lawT a (sMin a q / 2) ((1 - q ^ 2) * T) ≤ T) := by
  intro h
  have h1 := h (a := 1) (q := 1 / 2) (T := 1 * (1 - 1 / 2) / (1 / 2)) one_pos (by norm_num)
  have h2 := least_threshold (a := 1) (q := 1 / 2) (s := sMin 1 (1 / 2) / 2) one_pos (by norm_num) (by norm_num) (by unfold sMin; norm_num)
  linarith

theorem least_threshold_false : ¬ (∀ {a q s : ℝ} (ha : 0 < a) (hq : 0 < q) (hq1 : q < 1) (hs : s < 2 * sMin a q),
    a * (1 - q) / q < lawT a s ((1 - q ^ 2) * (a * (1 - q) / q))) := by
  intro h
  have h1 := h (a := 1) (q := 1 / 2) (s := sMin 1 (1 / 2)) one_pos (by norm_num) (by norm_num) (by unfold sMin; norm_num)
  have h2 := mix_locked (a := 1) (q := 1 / 2) (T := 1 * (1 - 1 / 2) / (1 / 2)) one_pos (by norm_num)
  linarith

theorem beyond_reach_false : ¬ (∀ {a s b c y u : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c) (hbs : b ≤ 2 * s) (h : SolvesT a s b c y u),
    y + u = b + c) := by
  intro h
  have h1 := h (a := 3) (s := 1 / 2) (b := 1) (c := 0) (by norm_num) one_pos le_rfl (by norm_num) solvesT_three; norm_num at h1

theorem energyT_strictConvex_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {a s : ℝ} (ha : 0 < a) (hs : 0 ≤ s),
    StrictConcaveOn ℝ univ (fun p : E × E => U a p + s * ‖p.2‖)) := by
  intro h
  have hne : ((1:ℝ), (0:ℝ)) ≠ ((-1:ℝ), (0:ℝ)) := fun e => by have := congrArg Prod.fst e; norm_num at this
  exact absurd ((h (E := ℝ) (a := 1) (s := 0) one_pos le_rfl).2 (mem_univ _) (mem_univ _) hne (by norm_num : (0:ℝ) < 1 / 2) (by norm_num : (0:ℝ) < 1 / 2) (by norm_num)) (not_lt.2 ((energyT_strictConvex (E := ℝ) (a := 1) (s := 0) one_pos le_rfl).2 (mem_univ _) (mem_univ _) hne (by norm_num : (0:ℝ) < 1 / 2) (by norm_num : (0:ℝ) < 1 / 2) (by norm_num)).le)

theorem one_solutionT_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {V ι : Type} [AddCommGroup V] [Module ℝ V] [Fintype ι] {a s : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (G : V →ₗ[ℝ] (ι → E × E)) (hG : ∀ v, G v = G v)
    (w : ι → ℝ) (hw : ∀ i, 0 < w i) (ℓ : V →ₗ[ℝ] ℝ) (q : V → ℝ) (hq : ConvexOn ℝ univ q) {v₁ v₂ : V}
    (h₁ : IsMinOn (fun v => ∑ i, w i * (U a (G v i) + s * ‖(G v i).2‖) - ℓ v + q v) univ v₁) (h₂ : IsMinOn (fun v => ∑ i, w i * (U a (G v i) + s * ‖(G v i).2‖) - ℓ v + q v) univ v₂),
    v₁ = v₂) := by
  intro h
  have h1 := h (E := ℝ) (V := ℝ) (ι := Unit) (a := 1) (s := 0) one_pos le_rfl 0 (fun _ => rfl) (fun _ => 1) (fun _ => one_pos) 0 (fun _ => 0) (convexOn_const 0 convex_univ) (v₁ := 0) (v₂ := 1)
    (isMinOn_iff.2 fun v _ => by simp) (isMinOn_iff.2 fun v _ => by simp)
  norm_num at h1

theorem lapse_floor_false : ¬ (∀ {a σ y u : ℝ} (ha : 0 < a) (hσ : 0 ≤ σ) (hσ1 : σ < 1) (hy : 0 ≤ y) (hu : 0 ≤ u),
    0 ≤ 4 * (hFc a y + hF a (y + u)) - 2 * (a * σ ^ 2) * u) := by
  intro h
  have h1 := h (a := 1) (σ := 1 / 2) (y := 0) (u := 1) one_pos (by norm_num) (by norm_num) le_rfl zero_le_one
  have h2 := Real.log_two_gt_d9
  have e : Real.log (1 + 1) = Real.log 2 := by norm_num
  unfold hFc hF F Fc dF dFc at h1; simp only [zero_add, zero_div, div_one, add_zero, Real.log_one, mul_zero, e] at h1; norm_num at h1; linarith

theorem picks_monotone_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type} {H : E → E → W → ℝ} {N₁ P₁ y₁ u₁ N₂ P₂ y₂ u₂ : E} {w₁ w₂ : W} (h₁ : Picks H N₁ P₁ y₁ u₁ w₁) (h₂ : Picks H N₂ P₂ y₂ u₂ w₂),
    0 < ⟪N₁ - N₂, y₁ - y₂⟫ + ⟪P₁ - P₂, u₁ - u₂⟫) := by
  intro h
  have h1 := h (picks_square 0 0) (picks_square 0 0); simp at h1

theorem same_cold_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type} {H : E → E → W → ℝ} {N₁ P₁ y₁ u₁ N₂ P₂ y₂ u₂ : E} {w₁ w₂ : W} (h₁ : Picks H N₁ P₁ y₁ u₁ w₁) (h₂ : Picks H N₂ P₂ y₂ u₂ w₂) (same : N₁ + P₁ = N₂ + P₂),
    ⟪P₂ - P₁, y₁ + u₁⟫ ≤ ⟪P₂ - P₁, y₂ + u₂⟫) := by
  intro h
  have h1 := h (picks_abs 2 0 (by norm_num)) (picks_abs 1 1 (by norm_num)) (by norm_num)
  simp only [RCLike.inner_apply, conj_trivial] at h1; norm_num at h1

theorem light_in_mix_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type} {H : E → E → W → ℝ} {p q : ℝ} {c y u ym um : E} {w wm : W} (out : Picks H (c + p • c) (p • c) y u w) (mix : Picks H (c + q • c) (q • c) ym um wm) (less : q < p),
    ⟪c, y + u⟫ ≤ ⟪c, ym + um⟫) := by
  intro h
  have h1 := h (E := ℝ) (H := fun (y u : ℝ) (_ : Unit) => (y ^ 2 + u ^ 2) / 2) (p := 1) (q := 0) (c := 1) (y := 2) (u := 1) (ym := 1) (um := 0) (by simpa [one_add_one_eq_two] using picks_square 2 1) (by simpa using picks_square 1 0) one_pos
  simp only [RCLike.inner_apply, conj_trivial] at h1; norm_num at h1

theorem fork_total_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type} {H : E → E → W → ℝ} {p q : ℝ} {c y u ym um : E} {w wm : W} (out : Picks H (c + p • c) (p • c) y u w) (mix : Picks H (c + q • c) (q • c) ym um wm) (less : p < q) (newton : ym + um = c + q • c),
    ⟪c, y + u⟫ ≤ (1 + p) * ‖c‖ ^ 2) := by
  intro h
  have h1 := h (E := ℝ) (H := fun (y u : ℝ) (_ : Unit) => 10 * |y - 2| + 10 * |u|) (p := 0) (q := 1) (c := 1) (y := 2) (u := 0) (ym := 2) (um := 0) (by simpa using picks_kink 1 0 (by norm_num) (by norm_num)) (by simpa [one_add_one_eq_two] using picks_kink 2 1 (by norm_num [abs_of_pos]) (by norm_num)) one_pos (by simp [one_add_one_eq_two])
  simp only [RCLike.inner_apply, conj_trivial] at h1; norm_num at h1

theorem share_rises_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type} {H : E → E → W → ℝ} {f p : ℝ} {N y u ym um : E} {w wm : W} (mix : Picks H N (f • N) ym um wm) (h : Picks H N (p • N) y u w) (less : f < p),
    ⟪N, u⟫ ≤ ⟪N, um⟫) := by
  intro h
  have h1 := h (E := ℝ) (H := fun (y u : ℝ) (_ : Unit) => (y ^ 2 + u ^ 2) / 2) (f := 0) (p := 1) (N := 1) (y := 1) (u := 1) (ym := 1) (um := 0) (by simpa using picks_square 1 0) (by simpa using picks_square 1 1) one_pos
  simp only [RCLike.inner_apply, conj_trivial] at h1; norm_num at h1

theorem share_fork_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type} {H : E → E → W → ℝ} {f p : ℝ} {N y u ym : E} {w wm : W} (mix : Picks H N (f • N) ym 0 wm) (h : Picks H N (p • N) y u w) (less : f < p),
    ⟪N, u⟫ ≤ 0) := by
  intro h
  have h1 := h (E := ℝ) (H := fun (y u : ℝ) (_ : Unit) => (y ^ 2 + u ^ 2) / 2) (f := 0) (p := 1) (N := 1) (y := 1) (u := 1) (ym := 1) (by simpa using picks_square 1 0) (by simpa using picks_square 1 1) one_pos
  simp only [RCLike.inner_apply, conj_trivial] at h1; norm_num at h1

theorem fork_price_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type} {H : E → E → W → ℝ} {f p : ℝ} {N y u : E} {w : W} (h : Picks H N (p • N) y u w) (less : p < f) (hu : 0 ≤ ⟪N, u⟫),
    ∀ ym wm, ¬ Picks H N (f • N) ym 0 wm) := by
  intro h
  exact h (E := ℝ) (H := fun (y u : ℝ) (_ : Unit) => y ^ 2 / 2 + |u|) (f := 1 / 2) (p := 0) (N := 1) (y := 1) (u := 0) (by simpa using picks_abs 1 0 (by norm_num)) (by norm_num) (by simp) 1 ()
    (by simpa using picks_abs 1 (1 / 2) (by rw [abs_of_pos] <;> norm_num))

theorem web_closes_false : ¬ (∀ {E : Type} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {a : ℝ} (ha : 0 < a) (N b : E),
    Picks (fun y u (_ : Unit) => U a (y, u)) N b N 0 () ↔ law a ‖b‖ ≤ 2 * ‖N‖) := by
  intro h
  have h1 : (3:ℝ) / 2 = law 1 (9 / 10) := law_unique one_pos (by norm_num) (by norm_num) (by unfold dF; norm_num)
  have h2 := (h (E := ℝ) (a := 1) one_pos (1:ℝ) (9 / 10 : ℝ)).2 (by rw [Real.norm_of_nonneg (by norm_num : (0:ℝ) ≤ 9 / 10), ← h1]; norm_num)
  have h3 := (web_closes (E := ℝ) (a := 1) one_pos (1:ℝ) (9 / 10 : ℝ)).1 h2
  rw [Real.norm_of_nonneg (by norm_num : (0:ℝ) ≤ 9 / 10), ← h1] at h3
  norm_num at h3

theorem no_blind_law_false : ¬ (¬ ∃ C G : ℝ → ℝ, ∀ k r : ℝ, 0 < k → 0 < r → r * C (k / r ^ 2) + r ^ 3 * G (k / r ^ 2) = k * r) := by
  intro h
  refine h ⟨fun _ => 0, fun q => q, fun k r _ hr => ?_⟩
  have h0 : r ≠ 0 := hr.ne'
  field_simp; ring

/-! ## Wrong twins -/

theorem flux_sum_WRONG {a x : ℝ} (ha : 0 < a) (hx : 0 ≤ x) : dF a x + dFc a x = 2 * x := by
  unfold dF dFc; have h : a + x ≠ 0 := by positivity
  field_simp; ring

theorem energy_sum_WRONG (a x : ℝ) : F a x + Fc a x = x ^ 2 := by unfold F Fc; ring

theorem law_inverse_WRONG {a b : ℝ} (ha : 0 < a) (hb : 0 ≤ b) : dF a (law a b) = 2 * b := by
  have hs : √(b ^ 2 / 4 + a * b) ^ 2 = b ^ 2 / 4 + a * b := sq_sqrt (by positivity)
  have hl := law_nonneg (a := a) hb
  unfold dF; rw [div_eq_iff (by positivity)]; unfold law; nlinarith [hs]

theorem extra_pull_WRONG {a b : ℝ} (ha : 0 < a) (hb : 0 ≤ b) : law a b - b = dF a (law a b) := by
  have h1 := flux_sum ha (law_nonneg (a := a) hb); have h2 := law_inverse ha hb; linarith

theorem max_rule_WRONG {a b c y u : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c) :
    Solves a b c y u ↔ (y = coldPull a b c ∧ y + u = min (law a b) (b + c)) := by
  have hlaw := law_nonneg (a := a) hb.le
  have hx := extra_pull ha hb.le
  constructor
  · rintro ⟨hy, hu, htot, (⟨hu0, hbar⟩ | ⟨rfl, hlock⟩)⟩
    · have hT : y + u = law a b := law_unique ha hb.le (by linarith) hbar
      have hcy : dFc a y = c := by linarith
      have hyl : y < law a b := by linarith
      have hlt : c < law a b - b := by rw [hx, ← hcy]; exact dFc_strictMono ha hy hlaw hyl
      have hca : c < a := hcy ▸ dFc_lt ha hy
      have hn : ¬ law a b ≤ b + c := by linarith
      refine ⟨?_, by rw [hT, max_eq_left (by linarith)]⟩
      unfold coldPull; rw [ite_eq_right hn]
      have h5 : (0:ℝ) ≤ a * c / (a - c) := div_nonneg (by positivity) (by linarith)
      exact (dFc_strictMono ha).injOn hy h5 (hcy.trans (dFc_inv ha hc hca).symm)
    · rw [add_zero] at htot
      have hyy : y = b + c := by have := flux_sum ha hy; linarith
      have hl : law a b ≤ b + c := by rw [← hyy]; exact (law_le_iff ha hb.le hy).2 hlock
      refine ⟨?_, by rw [add_zero, hyy, max_eq_right hl]⟩
      unfold coldPull; rw [ite_eq_left hl, hyy]
  · rintro ⟨h1, h2⟩
    unfold coldPull at h1
    by_cases hl : law a b ≤ b + c
    · rw [ite_eq_left hl] at h1; rw [max_eq_right hl] at h2
      have hu : u = 0 := by linarith
      subst hu; subst h1
      have hy : 0 ≤ b + c := by linarith
      refine ⟨hy, le_rfl, ?_, Or.inr ⟨rfl, (law_le_iff ha hb.le hy).1 hl⟩⟩
      rw [add_zero]; have := flux_sum ha hy; linarith
    · rw [ite_eq_right hl] at h1; push Not at hl; rw [max_eq_left hl.le] at h2
      have hcl : c < dFc a (law a b) := by linarith
      have hca : c < a := hcl.trans (dFc_lt ha hlaw)
      have hy : 0 ≤ y := by rw [h1]; exact div_nonneg (by positivity) (by linarith)
      have hcy : dFc a y = c := by rw [h1]; exact dFc_inv ha hc hca
      have hyl : y < law a b := by
        by_contra hge; push Not at hge
        have := (dFc_strictMono ha).monotoneOn hlaw hy hge; linarith
      refine ⟨hy, by linarith, ?_, Or.inl ⟨by linarith, ?_⟩⟩
      · rw [h2, law_inverse ha hb.le, hcy]; ring
      · rw [h2, law_inverse ha hb.le]

theorem one_static_WRONG {a b c : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c) : ∃! p : ℝ × ℝ, (Solves a b c p.1 p.2 ∧ 0 < p.2) := by
  refine ⟨(coldPull a b c, max (law a b) (b + c) - coldPull a b c), (max_rule ha hb hc).2 ⟨rfl, by ring⟩, ?_⟩
  rintro ⟨y, u⟩ h
  obtain ⟨h1, h2⟩ := (max_rule ha hb hc).1 h
  simp only at h1 h2; ext
  · exact h1
  · simp only; linarith

theorem cold_between_WRONG {a b c y u : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c) (h : Solves a b c y u) : b + c ≤ y ∧ y ≤ y + u := by
  refine ⟨?_, by linarith [h.2.1]⟩
  have h1 := ((max_rule ha hb hc).1 h).1
  unfold coldPull at h1
  by_cases hl : law a b ≤ b + c
  · rw [ite_eq_left hl] at h1; linarith
  · rw [ite_eq_right hl] at h1; push Not at hl
    have hca : c < a := by have := extra_pull ha hb.le; have := dFc_lt ha (law_nonneg (a := a) hb.le); linarith
    rw [h1, le_div_iff₀ (by linarith)]; nlinarith

theorem edge_WRONG {a b : ℝ} (ha : 0 < a) (hb : 0 < b) : a * (law a b - b) / (a - (law a b - b)) = 2 * law a b := by
  have hl := law_nonneg (a := a) hb.le
  rw [extra_pull ha hb.le]
  have h : a - dFc a (law a b) ≠ 0 := by have := dFc_lt ha hl; linarith
  rw [div_eq_iff h]; unfold dFc
  have h2 : a + law a b ≠ 0 := by positivity
  field_simp; ring

theorem energy_fixed_WRONG {a : ℝ} (ha : 0 < a) (W : ℝ → ℝ → ℝ) (h0 : W 0 0 = 0)
    (hlaw : ∀ gc, 0 ≤ gc → ∀ gb, gc < gb → HasDerivAt (fun x => W x gc) (dF a gb) gb)
    (hcont : ∀ gc, 0 ≤ gc → ContinuousOn (fun x => W x gc) (Ici gc))
    (hnewton : ∀ g, 0 < g → HasDerivAt (fun x => W x x) g g) (hcontd : ContinuousOn (fun x => W x x) (Ici 0)) :
    ∀ gc, 0 ≤ gc → ∀ gb, gc ≤ gb → W gb gc = F a gb + 2 * Fc a gc := by
  intro gc hgc gb hgb
  have cF : ContinuousOn (F a) (Ici 0) := fun x hx => (F_deriv ha hx).continuousAt.continuousWithinAt
  have e1 := flat_ends (f := fun x => W x gc - F a x) hgb
    (((hcont gc hgc).mono Icc_subset_Ici_self).sub (cF.mono fun x hx => hgc.trans hx.1))
    (fun x hx => by have h := (hlaw gc hgc x hx.1).sub (F_deriv ha (hgc.trans hx.1.le)); rw [sub_self] at h; exact h)
  have e2 := flat_ends (f := fun x => W x x - x ^ 2 / 2) hgc
    ((hcontd.mono Icc_subset_Ici_self).sub (by fun_prop))
    (fun x hx => by
      have h1 : HasDerivAt (fun x : ℝ => x ^ 2 / 2) x x := by simpa using ((hasDerivAt_id x).pow 2).div_const 2
      have h := (hnewton x hx.1).sub h1; rw [sub_self] at h; exact h)
  have e3 := energy_sum a gc
  simp only [h0] at e1 e2; norm_num at e2; linarith

section TwinE
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type*}

theorem energy_strictConvex_WRONG {a : ℝ} (ha : 0 < a) : StrictConcaveOn ℝ univ (U (E := E) a) := by
  refine ⟨convex_univ, ?_⟩
  rintro ⟨y₁, u₁⟩ - ⟨y₂, u₂⟩ - hne s t hs ht hst
  have hN : ‖s • y₁ + t • y₂‖ ≤ s * ‖y₁‖ + t * ‖y₂‖ := by
    calc _ ≤ ‖s • y₁‖ + ‖t • y₂‖ := norm_add_le _ _
      _ = _ := by rw [norm_smul, norm_smul, Real.norm_of_nonneg hs.le, Real.norm_of_nonneg ht.le]
  have hM : ‖s • u₁ + t • u₂‖ ≤ s * ‖u₁‖ + t * ‖u₂‖ := by
    calc _ ≤ ‖s • u₁‖ + ‖t • u₂‖ := norm_add_le _ _
      _ = _ := by rw [norm_smul, norm_smul, Real.norm_of_nonneg hs.le, Real.norm_of_nonneg ht.le]
  have a1 := norm_nonneg y₁
  have a2 := norm_nonneg y₂
  have b1 := norm_nonneg u₁
  have b2 := norm_nonneg u₂
  have n0 := norm_nonneg (s • y₁ + t • y₂)
  have m0 := norm_nonneg (s • u₁ + t • u₂)
  have cy : (0:ℝ) ≤ s * ‖y₁‖ + t * ‖y₂‖ := by positivity
  have cu : (0:ℝ) ≤ s * ‖u₁‖ + t * ‖u₂‖ := by positivity
  have P1 : Fc a ‖s • y₁ + t • y₂‖ ≤ Fc a (s * ‖y₁‖ + t * ‖y₂‖) := (Fc_strictMono ha).monotoneOn n0 cy hN
  have P2 : Fc a (s * ‖y₁‖ + t * ‖y₂‖) ≤ s * Fc a ‖y₁‖ + t * Fc a ‖y₂‖ := (Fc_strictConvex ha).convexOn.2 a1 a2 hs.le ht.le hst
  have e : s * ‖y₁‖ + t * ‖y₂‖ + (s * ‖u₁‖ + t * ‖u₂‖) = s * (‖y₁‖ + ‖u₁‖) + t * (‖y₂‖ + ‖u₂‖) := by ring
  have c1 : (0:ℝ) ≤ ‖y₁‖ + ‖u₁‖ := by positivity
  have c2 : (0:ℝ) ≤ ‖y₂‖ + ‖u₂‖ := by positivity
  have d1 : (0:ℝ) ≤ ‖s • y₁ + t • y₂‖ + ‖s • u₁ + t • u₂‖ := add_nonneg n0 m0
  have d2 : (0:ℝ) ≤ s * (‖y₁‖ + ‖u₁‖) + t * (‖y₂‖ + ‖u₂‖) := by positivity
  have Q1 : F a (‖s • y₁ + t • y₂‖ + ‖s • u₁ + t • u₂‖) ≤ F a (s * (‖y₁‖ + ‖u₁‖) + t * (‖y₂‖ + ‖u₂‖)) :=
    (F_strictMono ha).monotoneOn (mem_Ici.2 d1) (mem_Ici.2 d2) (by linarith)
  have Q2 : F a (s * (‖y₁‖ + ‖u₁‖) + t * (‖y₂‖ + ‖u₂‖)) ≤ s * F a (‖y₁‖ + ‖u₁‖) + t * F a (‖y₂‖ + ‖u₂‖) := (F_strictConvex ha).convexOn.2 c1 c2 hs.le ht.le hst
  simp only [U, Prod.fst_add, Prod.snd_add, Prod.smul_fst, Prod.smul_snd, smul_eq_mul]
  by_cases hy : y₁ = y₂
  · -- the extra pulls differ
    have hu : u₁ ≠ u₂ := fun h => hne (by rw [hy, h])
    have key : F a (‖s • y₁ + t • y₂‖ + ‖s • u₁ + t • u₂‖) < s * F a (‖y₁‖ + ‖u₁‖) + t * F a (‖y₂‖ + ‖u₂‖) := by
      by_cases hn : ‖u₁‖ = ‖u₂‖
      · have h1 : ‖s • u₁ + t • u₂‖ < ‖u₂‖ := norm_combo_lt_of_ne hn.le le_rfl hu hs ht hst
        have h2 : s * (‖y₁‖ + ‖u₁‖) + t * (‖y₂‖ + ‖u₂‖) = ‖y₂‖ + ‖u₂‖ := by rw [hy, hn]; rw [← add_mul, hst, one_mul]
        have h3 : s * ‖y₁‖ + t * ‖y₂‖ = ‖y₂‖ := by rw [hy, ← add_mul, hst, one_mul]
        refine lt_of_lt_of_le ((F_strictMono ha) (mem_Ici.2 d1) (mem_Ici.2 d2) ?_) Q2
        rw [h2]; linarith
      · refine lt_of_le_of_lt Q1 ((F_strictConvex ha).2 c1 c2 ?_ hs ht hst)
        rw [hy]; intro h; exact hn (by linarith)
    linarith
  · have key : Fc a ‖s • y₁ + t • y₂‖ < s * Fc a ‖y₁‖ + t * Fc a ‖y₂‖ := by
      by_cases hn : ‖y₁‖ = ‖y₂‖
      · have h1 : ‖s • y₁ + t • y₂‖ < ‖y₂‖ := norm_combo_lt_of_ne hn.le le_rfl hy hs ht hst
        have h3 : s * ‖y₁‖ + t * ‖y₂‖ = ‖y₂‖ := by rw [hn, ← add_mul, hst, one_mul]
        refine lt_of_lt_of_le ((Fc_strictMono ha) n0 cy ?_) P2
        rw [h3]; exact h1
      · exact lt_of_le_of_lt P1 ((Fc_strictConvex ha).2 a1 a2 hn hs ht hst)
    linarith

end TwinE

section TwinE
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type*}

theorem one_solution_WRONG {V ι : Type*} [AddCommGroup V] [Module ℝ V] [Fintype ι] {a : ℝ} (ha : 0 < a) (G : V →ₗ[ℝ] (ι → E × E)) (hG : ∀ v, G v = G v)
    (w : ι → ℝ) (hw : ∀ i, 0 < w i) (ℓ : V →ₗ[ℝ] ℝ) (q : V → ℝ) (hq : ConvexOn ℝ univ q) {v₁ v₂ : V}
    (h₁ : IsMinOn (fun v => ∑ i, w i * U a (G v i) - ℓ v + q v) univ v₁) (h₂ : IsMinOn (fun v => ∑ i, w i * U a (G v i) - ℓ v + q v) univ v₂) : v₁ = v₂ := by
  exact one_min (energy_strictConvex ha) G hG w hw ℓ q hq h₁ h₂

end TwinE

theorem remainder_sum_WRONG {a x : ℝ} (ha : 0 < a) (hx : 0 ≤ x) : hF a x + hFc a x = x ^ 2 / 2 := by
  have h1 := flux_sum ha hx
  have h2 := energy_sum a x
  unfold hF hFc; linear_combination x / 2 * h1 - h2

theorem lapse_sign_WRONG {a y u : ℝ} (ha : 0 < a) (hy : 0 ≤ y) (hu : 0 ≤ u) : hFc a y + hF a (y + u) ≤ 0 := by
  have h1 := remainder_sum ha hy
  have h2 := hF_mono ha (mem_Ici.2 hy) (mem_Ici.2 (by linarith)) (by linarith : y ≤ y + u)
  linarith

theorem swap_unseen_WRONG {ι : Type*} [Fintype ι] (E : (ι → ℝ) → (ι → ℝ) → ℝ) (pb pc : (ι → ℝ) → (ι → ℝ) → ι → ℝ)
    (hE : ∀ b c δ ε, HasDerivAt (fun t : ℝ => E (b + t • δ) (c + t • ε)) (∑ i, (pb b c i * δ i + pc b c i * ε i)) 0)
    (fall : ∀ b c i j, pb b c i - pb b c j = pc b c i - pc b c j) (b c δ : ι → ℝ) (hδ : ∑ i, δ i = 0) :
    E (b + δ) (c + δ) = E b c ∧ pb (b + δ) (c - δ) = pb b c := by
  have swap : ∀ b c : ι → ℝ, E (b + δ) (c - δ) = E b c := by
    intro b c
    have hzero : ∀ b c : ι → ℝ, ∑ i, (pb b c i * δ i + pc b c i * (-δ) i) = 0 := by
      intro b c
      rcases isEmpty_or_nonempty ι with h | ⟨⟨i₀⟩⟩
      · simp
      · have : ∀ i, pb b c i * δ i + pc b c i * (-δ) i = (pb b c i₀ - pc b c i₀) * δ i := fun i => by
          have := fall b c i i₀
          simp only [Pi.neg_apply]; linear_combination δ i * this
        rw [Finset.sum_congr rfl fun i _ => this i, ← Finset.mul_sum, hδ, mul_zero]
    have hd : ∀ t : ℝ, HasDerivAt (fun t : ℝ => E (b + t • δ) (c + t • (-δ))) 0 t := by
      intro t
      have h1 := hE (b + t • δ) (c + t • (-δ)) δ (-δ)
      rw [hzero] at h1
      have h2 : HasDerivAt (fun s : ℝ => s - t) 1 t := by simpa using (hasDerivAt_id t).sub_const t
      have h3 : HasDerivAt (fun s : ℝ => E (b + t • δ + (s - t) • δ) (c + t • (-δ) + (s - t) • (-δ))) (0 * 1) t :=
        HasDerivAt.comp (h₂ := fun r : ℝ => E (b + t • δ + r • δ) (c + t • (-δ) + r • (-δ))) t (by simpa using h1) h2
      simp only [zero_mul] at h3
      refine h3.congr_of_eventuallyEq (Filter.Eventually.of_forall fun s => ?_)
      have e1 : ∀ x δ : ι → ℝ, x + t • δ + (s - t) • δ = x + s • δ := fun x δ => by rw [add_assoc, ← add_smul]; congr 2; ring
      simp only [e1]
    have hc := is_const_of_deriv_eq_zero (fun t => (hd t).differentiableAt) (fun t => (hd t).deriv) 1 0
    simpa [sub_eq_add_neg] using hc
  refine ⟨swap b c, ?_⟩
  classical
  funext i
  have h1 := hE (b + δ) (c - δ) (Pi.single i 1) 0
  have h2 := hE b c (Pi.single i 1) 0
  have e : (fun t : ℝ => E (b + δ + t • Pi.single i 1) (c - δ + t • (0 : ι → ℝ))) = fun t : ℝ => E (b + t • Pi.single i 1) (c + t • (0 : ι → ℝ)) := by
    funext t
    have := swap (b + t • Pi.single i 1) c
    rw [smul_zero, add_zero, add_zero, ← this]; congr 1; abel
  rw [e] at h1
  have := h1.unique h2
  simpa [Pi.single_apply, Finset.sum_add_distrib, Finset.sum_ite_eq', mul_ite] using this

theorem one_coupling_WRONG {Kbb Kbc Kcb Kcc : ℝ} (react : ∀ b c : ℝ, b * (Kbc * c) = c * (Kcb * b)) (fall : ∀ b c : ℝ, Kbb * b + Kbc * c = Kcb * b + Kcc * c) :
    ∀ b c : ℝ, Kbb * b + Kbc * c = Kbb * (b + 2 * c) := by
  have h1 := react 1 1
  have h2 := fall 1 0
  have h3 := fall 0 1
  intro b c; have : Kbc = Kbb := by linarith
  rw [this]; ring

theorem mix_opens_WRONG {a f T : ℝ} (ha : 0 < a) (hf : 0 < f) (hf1 : f < 1) (hT : 0 < T) : T < law a (f * T) ↔ T < a * f := by
  have h := law_le_iff ha (mul_pos hf hT).le hT.le
  rw [← not_le, h, not_le, lt_div_iff₀ (by linarith)]; unfold dF; rw [div_lt_iff₀ (by positivity)]
  constructor
  · intro h1; nlinarith
  · intro h1; nlinarith [mul_pos hT (sub_pos.2 h1)]

theorem share_window_WRONG {a f p T : ℝ} (ha : 0 < a) (hf : 0 < f) (hf1 : f < 1) (hp : 0 < p) (hp1 : p < 1) (hT : 0 < T) :
    (law a (f * T) ≤ T ∧ T < law a (p * T)) ↔ (a * f / (1 - f) ≤ T ∧ T < a * p) := by
  rw [← not_lt, mix_opens ha hf hf1 hT, not_lt, mix_opens ha hp hp1 hT]

theorem no_window_WRONG {a f p T : ℝ} (ha : 0 < a) (hp : 0 < p) (hpf : f ≤ p) (hT : 0 < T) (web : law a (f * T) ≤ T) : law a (p * T) ≤ T := by
  have hf : 0 < f := lt_of_lt_of_le hp hpf
  rw [law_le_iff ha (mul_pos hf hT).le hT.le] at web
  rw [law_le_iff ha (mul_pos hp hT).le hT.le]
  exact le_trans (mul_le_mul_of_nonneg_right hpf hT.le) web

theorem threshold_rule_WRONG {a s b c : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (hb : 0 < b) (hc : 0 ≤ c) :
    ∃ y u : ℝ, SolvesT a s b c y u ∧ y + u = min (lawT a s b) (b + c) ∧ ∀ y' u', SolvesT a s b c y' u' → y' = y ∧ u' = u := by
  by_cases hbs : b ≤ s
  · refine ⟨b + c, 0, (below_threshold ha hb hc hbs).2 ⟨rfl, rfl⟩, ?_, fun y' u' h => ?_⟩
    · unfold lawT; rw [max_eq_right (by linarith : b - s ≤ 0), law_zero, max_eq_right (by linarith), add_zero]
    · obtain ⟨h1, h2⟩ := (below_threshold ha hb hc hbs).1 h; exact ⟨h2, h1⟩
  · push Not at hbs
    have hb' : 0 < b - s := by linarith
    have hc' : 0 ≤ c + s := by linarith
    refine ⟨coldPull a (b - s) (c + s), max (law a (b - s)) (b - s + (c + s)) - coldPull a (b - s) (c + s), shift.2 ((max_rule ha hb' hc').2 ⟨rfl, by ring⟩), ?_, fun y' u' h => ?_⟩
    · unfold lawT; rw [max_eq_left hb'.le, show b - s + (c + s) = b + c by ring]; ring
    · obtain ⟨h1, h2⟩ := (max_rule ha hb' hc').1 (shift.1 h); exact ⟨h1, by linarith⟩

theorem mix_locked_WRONG {a q T : ℝ} (ha : 0 < a) (hT : 0 ≤ T) : lawT a (sMin a q / 2) ((1 - q ^ 2) * T) ≤ T := by
  unfold lawT; rw [law_le_iff ha (le_max_right _ _) hT]
  refine max_le ?_ (dF_nonneg ha hT)
  unfold dF sMin; rw [le_div_iff₀ (by positivity)]
  nlinarith [sq_nonneg (a * (1 - q) - q * T)]

theorem least_threshold_WRONG {a q s : ℝ} (ha : 0 < a) (hq : 0 < q) (hq1 : q < 1) (hs : s < 2 * sMin a q) :
    a * (1 - q) / q < lawT a s ((1 - q ^ 2) * (a * (1 - q) / q)) := by
  have hT : 0 < a * (1 - q) / q := div_pos (mul_pos ha (by linarith)) hq
  have e : dF a (a * (1 - q) / q) = (1 - q ^ 2) * (a * (1 - q) / q) - sMin a q := by
    unfold dF sMin
    have h1 : a + a * (1 - q) / q ≠ 0 := by positivity
    have h2 : a + a * (1 - q) / q = a / q := by field_simp; ring
    rw [h2]; field_simp; ring
  by_contra h; push Not at h
  unfold lawT at h; rw [law_le_iff ha (le_max_right _ _) hT.le, e] at h
  have := le_max_left ((1 - q ^ 2) * (a * (1 - q) / q) - s) 0
  linarith

theorem beyond_reach_WRONG {a s b c y u : ℝ} (ha : 0 < a) (hb : 0 < b) (hc : 0 ≤ c) (hbs : b ≤ 2 * s) (h : SolvesT a s b c y u) : y + u = b + c := by
  obtain ⟨h1, h2⟩ := (below_threshold ha hb hc hbs).1 h; linarith

section TwinE
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type*}

theorem energyT_strictConvex_WRONG {a s : ℝ} (ha : 0 < a) (hs : 0 ≤ s) : StrictConcaveOn ℝ univ (fun p : E × E => U a p + s * ‖p.2‖) := by
  have h : ConvexOn ℝ univ (fun p : E × E => s * ‖p.2‖) := by
    refine ⟨convex_univ, ?_⟩
    rintro ⟨y₁, u₁⟩ - ⟨y₂, u₂⟩ - p t hp ht _
    simp only [Prod.snd_add, Prod.smul_snd, smul_eq_mul]
    have h1 : ‖p • u₁ + t • u₂‖ ≤ p * ‖u₁‖ + t * ‖u₂‖ := by
      calc _ ≤ ‖p • u₁‖ + ‖t • u₂‖ := norm_add_le _ _
        _ = _ := by rw [norm_smul, norm_smul, Real.norm_of_nonneg hp, Real.norm_of_nonneg ht]
    nlinarith [mul_le_mul_of_nonneg_left h1 hs]
  exact (energy_strictConvex ha).add_convexOn h

end TwinE

section TwinE
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type*}

theorem one_solutionT_WRONG {V ι : Type*} [AddCommGroup V] [Module ℝ V] [Fintype ι] {a s : ℝ} (ha : 0 < a) (hs : 0 ≤ s) (G : V →ₗ[ℝ] (ι → E × E)) (hG : ∀ v, G v = G v)
    (w : ι → ℝ) (hw : ∀ i, 0 < w i) (ℓ : V →ₗ[ℝ] ℝ) (q : V → ℝ) (hq : ConvexOn ℝ univ q) {v₁ v₂ : V}
    (h₁ : IsMinOn (fun v => ∑ i, w i * (U a (G v i) + s * ‖(G v i).2‖) - ℓ v + q v) univ v₁) (h₂ : IsMinOn (fun v => ∑ i, w i * (U a (G v i) + s * ‖(G v i).2‖) - ℓ v + q v) univ v₂) : v₁ = v₂ := by
  exact one_min (energyT_strictConvex ha hs) G hG w hw ℓ q hq h₁ h₂

end TwinE

theorem lapse_floor_WRONG {a σ y u : ℝ} (ha : 0 < a) (hσ : 0 ≤ σ) (hσ1 : σ < 1) (hy : 0 ≤ y) (hu : 0 ≤ u) :
    0 ≤ 4 * (hFc a y + hF a (y + u)) - 2 * (a * σ ^ 2) * u := by
  have h1σ : 0 < 1 - σ := by linarith
  set w : ℝ := a * σ / (1 - σ) with hw
  have hw0 : 0 ≤ w := by positivity
  have hfl : 2 * a ^ 2 * σ ^ 3 / (1 - σ) = 2 * (a * σ ^ 2) * w := by rw [hw]; field_simp
  rw [hfl]
  rcases le_total u w with h | h
  · have h2 := lapse_sign ha hy hu
    have h3 : 0 ≤ 2 * (a * σ ^ 2) * (w - u) := mul_nonneg (by positivity) (by linarith)
    linarith
  · have hr := remainder_sum ha hy
    have m1 := hF_mono ha (mem_Ici.2 hy) (mem_Ici.2 (by linarith)) (by linarith : y ≤ y + w)
    have key : MonotoneOn (fun x => hF a x - a * σ ^ 2 / 2 * x) (Ici w) := by
      have hd : ∀ x, w ≤ x → HasDerivAt (fun x => hF a x - a * σ ^ 2 / 2 * x) (a * x ^ 2 / (2 * (a + x) ^ 2) - a * σ ^ 2 / 2) x := fun x hx => by
        have := (hF_deriv ha (hw0.trans hx)).sub ((hasDerivAt_id x).const_mul (a * σ ^ 2 / 2)); rw [mul_one] at this; exact this
      refine monotoneOn_of_deriv_nonneg (convex_Ici w) (fun x hx => (hd x hx).continuousAt.continuousWithinAt) (fun x hx => ?_) (fun x hx => ?_)
      · rw [interior_Ici] at hx; exact (hd x (le_of_lt hx)).differentiableAt.differentiableWithinAt
      · rw [interior_Ici] at hx; rw [(hd x (le_of_lt hx)).deriv]
        have hx1 : w < x := hx
        have hx0 : 0 < x := lt_of_le_of_lt hw0 hx1
        have h5 : σ * (a + x) ≤ x := by
          have : a * σ < x * (1 - σ) := by rw [hw, div_lt_iff₀ h1σ] at hx1; exact hx1
          linarith
        have h6 : (σ * (a + x)) ^ 2 ≤ x ^ 2 := pow_le_pow_left₀ (by positivity) h5 2
        rw [sub_nonneg, div_le_div_iff₀ (by norm_num) (by positivity)]
        nlinarith [mul_le_mul_of_nonneg_left h6 ha.le]
    have m2 := key (mem_Ici.2 (by linarith : w ≤ y + w)) (mem_Ici.2 (by linarith : w ≤ y + u)) (by linarith : y + w ≤ y + u)
    simp only at m2
    nlinarith

section TwinE
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type*}

theorem picks_monotone_WRONG {H : E → E → W → ℝ} {N₁ P₁ y₁ u₁ N₂ P₂ y₂ u₂ : E} {w₁ w₂ : W} (h₁ : Picks H N₁ P₁ y₁ u₁ w₁) (h₂ : Picks H N₂ P₂ y₂ u₂ w₂) :
    0 < ⟪N₁ - N₂, y₁ - y₂⟫ + ⟪P₁ - P₂, u₁ - u₂⟫ := by
  have a := h₁ y₂ u₂ w₂
  have b := h₂ y₁ u₁ w₁
  simp only [inner_sub_left, inner_sub_right]; linarith

end TwinE

section TwinE
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type*}

theorem same_cold_WRONG {H : E → E → W → ℝ} {N₁ P₁ y₁ u₁ N₂ P₂ y₂ u₂ : E} {w₁ w₂ : W} (h₁ : Picks H N₁ P₁ y₁ u₁ w₁) (h₂ : Picks H N₂ P₂ y₂ u₂ w₂) (same : N₁ + P₁ = N₂ + P₂) :
    ⟪P₂ - P₁, y₁ + u₁⟫ ≤ ⟪P₂ - P₁, y₂ + u₂⟫ := by
  have h := picks_monotone h₁ h₂
  have e : N₁ - N₂ = P₁ - P₂ := by rw [sub_eq_sub_iff_add_eq_add] at same ⊢; rw [same, add_comm]
  rw [e] at h
  simp only [inner_sub_left, inner_sub_right, inner_add_right] at h ⊢; linarith

end TwinE

section TwinE
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type*}

theorem light_in_mix_WRONG {H : E → E → W → ℝ} {p q : ℝ} {c y u ym um : E} {w wm : W} (out : Picks H (c + p • c) (p • c) y u w) (mix : Picks H (c + q • c) (q • c) ym um wm) (less : q < p) :
    ⟪c, y + u⟫ ≤ ⟪c, ym + um⟫ := by
  have h := same_cold out mix (by rw [add_sub_cancel_right, add_sub_cancel_right])
  rw [← sub_smul, inner_smul_left, inner_smul_left] at h
  simp only [conj_trivial] at h
  exact le_of_mul_le_mul_left h (sub_pos.2 less)

end TwinE

section TwinE
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type*}

theorem fork_total_WRONG {H : E → E → W → ℝ} {p q : ℝ} {c y u ym um : E} {w wm : W} (out : Picks H (c + p • c) (p • c) y u w) (mix : Picks H (c + q • c) (q • c) ym um wm) (less : p < q) (newton : ym + um = c + q • c) :
    ⟪c, y + u⟫ ≤ (1 + p) * ‖c‖ ^ 2 := by
  have h := light_in_mix out mix less
  have e : ⟪c, c + q • c⟫ = (1 + q) * ‖c‖ ^ 2 := by rw [inner_add_right, inner_smul_right, real_inner_self_eq_norm_sq]; ring
  rw [newton, e] at h; exact h

end TwinE

section TwinE
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type*}

theorem share_rises_WRONG {H : E → E → W → ℝ} {f p : ℝ} {N y u ym um : E} {w wm : W} (mix : Picks H N (f • N) ym um wm) (h : Picks H N (p • N) y u w) (less : f < p) : ⟪N, u⟫ ≤ ⟪N, um⟫ := by
  have h1 := picks_monotone h mix
  rw [sub_self, inner_zero_left, zero_add, ← sub_smul, inner_smul_left, inner_sub_right] at h1
  simp only [conj_trivial] at h1
  by_contra hu; push Not at hu
  nlinarith [mul_pos (sub_pos.2 less) (sub_pos.2 hu)]

end TwinE

section TwinE
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type*}

theorem share_fork_WRONG {H : E → E → W → ℝ} {f p : ℝ} {N y u ym : E} {w wm : W} (mix : Picks H N (f • N) ym 0 wm) (h : Picks H N (p • N) y u w) (less : f < p) : ⟪N, u⟫ ≤ 0 :=
  (share_rises mix h less).trans_eq (inner_zero_right N)

end TwinE

section TwinE
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type*}

theorem fork_price_WRONG {H : E → E → W → ℝ} {f p : ℝ} {N y u : E} {w : W} (h : Picks H N (p • N) y u w) (less : p < f) (hu : 0 ≤ ⟪N, u⟫) : ∀ ym wm, ¬ Picks H N (f • N) ym 0 wm :=
  fun _ _ hm => absurd (share_fork hm h less) (not_le.2 hu)

end TwinE

section TwinE
variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {W : Type*}

theorem web_closes_WRONG {a : ℝ} (ha : 0 < a) (N b : E) : Picks (fun y u (_ : Unit) => U a (y, u)) N b N 0 () ↔ law a ‖b‖ ≤ 2 * ‖N‖ := by
  have eN : ⟪N, N⟫ = ‖N‖ ^ 2 := real_inner_self_eq_norm_sq N
  constructor
  · intro h
    by_contra hlt; push Not at hlt
    have hn := norm_nonneg N
    have hb : 0 < ‖b‖ := by
      rcases (norm_nonneg b).lt_or_eq with h0 | h0
      · exact h0
      · exfalso; rw [← h0] at hlt; have : law a 0 = 0 := by unfold law; simp
        linarith
    set T := law a ‖b‖ with hTdef
    have hdT : dF a T = ‖b‖ := law_inverse ha hb.le
    have h2 := below_end_tangent (f := F a) (g := dF a) (fun x hx => F_deriv ha hx) (dF_strictMono ha) hn hlt
    have h1 := h N (((T - ‖N‖) / ‖b‖) • b) ()
    have nu : ‖((T - ‖N‖) / ‖b‖) • b‖ = T - ‖N‖ := by
      rw [norm_smul, Real.norm_of_nonneg (div_nonneg (by linarith) hb.le)]; field_simp
    have iu : ⟪b, ((T - ‖N‖) / ‖b‖) • b⟫ = (T - ‖N‖) * ‖b‖ := by
      rw [inner_smul_right, real_inner_self_eq_norm_sq]; field_simp
    simp only [U, norm_zero, add_zero, inner_zero_right, sub_zero, nu, iu] at h1
    rw [show ‖N‖ + (T - ‖N‖) = T by ring] at h1
    rw [hdT] at h2
    nlinarith
  · intro h y' u' _
    have hb : ‖b‖ ≤ dF a ‖N‖ := (law_le_iff ha (norm_nonneg b) (norm_nonneg N)).1 h
    have h1 := above_tangent (f := F a) (g := dF a) (fun x hx => F_deriv ha hx) (dF_strictMono ha) (norm_nonneg N) (add_nonneg (norm_nonneg y') (norm_nonneg u'))
    have h2 := above_tangent (f := Fc a) (g := dFc a) (fun x hx => Fc_deriv ha hx) (dFc_strictMono ha) (norm_nonneg N) (norm_nonneg y')
    have fs := flux_sum ha (norm_nonneg N)
    have es := energy_sum a ‖N‖
    have i1 := real_inner_le_norm N y'
    have i2 := real_inner_le_norm b u'
    have i3 := mul_le_mul_of_nonneg_right hb (norm_nonneg u')
    simp only [U, norm_zero, add_zero, inner_zero_right, sub_zero, eN]
    have key : dF a ‖N‖ * (‖y'‖ + ‖u'‖ - ‖N‖) + dFc a ‖N‖ * (‖y'‖ - ‖N‖) = ‖N‖ * (‖y'‖ - ‖N‖) + dF a ‖N‖ * ‖u'‖ := by
      have : dFc a ‖N‖ = ‖N‖ - dF a ‖N‖ := by linarith
      rw [this]; ring
    nlinarith

end TwinE

theorem no_blind_law_WRONG : ¬ ∃ C G : ℝ → ℝ, ∀ k r : ℝ, 0 < k → 0 < r → r * C (k / r ^ 2) + r ^ 3 * G (k / r ^ 2) = k * r := by
  rintro ⟨C, G, h⟩
  have h1 := h 1 1 one_pos one_pos
  have h2 := h 4 2 (by norm_num) (by norm_num)
  have h3 := h 9 3 (by norm_num) (by norm_num)
  norm_num at h1 h2 h3
  linarith

/-! ## Each refutation refutes exactly its twin -/

example : ¬ type_of% @flux_sum_WRONG := flux_sum_false
example : ¬ type_of% @energy_sum_WRONG := energy_sum_false
example : ¬ type_of% @law_inverse_WRONG := law_inverse_false
example : ¬ type_of% @extra_pull_WRONG := extra_pull_false
example : ¬ type_of% @max_rule_WRONG := max_rule_false
example : ¬ type_of% @one_static_WRONG := one_static_false
example : ¬ type_of% @cold_between_WRONG := cold_between_false
example : ¬ type_of% @edge_WRONG := edge_false
example : ¬ type_of% @energy_fixed_WRONG := energy_fixed_false
example : ¬ type_of% @energy_strictConvex_WRONG.{0} := energy_strictConvex_false
example : ¬ type_of% @one_solution_WRONG.{0,0,0} := one_solution_false
example : ¬ type_of% @remainder_sum_WRONG := remainder_sum_false
example : ¬ type_of% @lapse_sign_WRONG := lapse_sign_false
example : ¬ type_of% @swap_unseen_WRONG.{0} := swap_unseen_false
example : ¬ type_of% @one_coupling_WRONG := one_coupling_false
example : ¬ type_of% @mix_opens_WRONG := mix_opens_false
example : ¬ type_of% @share_window_WRONG := share_window_false
example : ¬ type_of% @no_window_WRONG := no_window_false
example : ¬ type_of% @threshold_rule_WRONG := threshold_rule_false
example : ¬ type_of% @mix_locked_WRONG := mix_locked_false
example : ¬ type_of% @least_threshold_WRONG := least_threshold_false
example : ¬ type_of% @beyond_reach_WRONG := beyond_reach_false
example : ¬ type_of% @energyT_strictConvex_WRONG.{0} := energyT_strictConvex_false
example : ¬ type_of% @one_solutionT_WRONG.{0,0,0} := one_solutionT_false
example : ¬ type_of% @lapse_floor_WRONG := lapse_floor_false
example : ¬ type_of% @picks_monotone_WRONG.{0,0} := picks_monotone_false
example : ¬ type_of% @same_cold_WRONG.{0,0} := same_cold_false
example : ¬ type_of% @light_in_mix_WRONG.{0,0} := light_in_mix_false
example : ¬ type_of% @fork_total_WRONG.{0,0} := fork_total_false
example : ¬ type_of% @share_rises_WRONG.{0,0} := share_rises_false
example : ¬ type_of% @share_fork_WRONG.{0,0} := share_fork_false
example : ¬ type_of% @fork_price_WRONG.{0,0} := fork_price_false
example : ¬ type_of% @web_closes_WRONG.{0} := web_closes_false
example : ¬ type_of% @no_blind_law_WRONG := no_blind_law_false

end OVL1
