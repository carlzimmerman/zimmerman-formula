/-
TIDN_Law: how far a small cluster can hold its stars, by Newton and by the galaxies' law g^2/(a0+g) = gN (paper TIDN, sections 1 and 4).
Certifies the mathematics, not the physics, no measurement and no verdict. Inputs as in TIDN_Tide, and the law taken from the cluster's own pull alone.
Numbers taken as given: G = 0.00430091 pc (km/s)^2 per solar mass, A = 15.3 and B = -11.9 km/s/kpc, a0 = 2.888 and 3.4905 (km/s)^2/pc (9.36 and 11.3 e-11 m/s^2), kept apart.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import Mathlib
import TIDN_Tide
open Real Filter Topology Set
namespace TIDN
noncomputable section

/-! ### Newton's tidal radius. `GM`: Newton's constant times the mass of the cluster -/
/-- `rN` is the distance at which Newton's pull equals the tide's: GM / rN^2 = T rN -/
def IsTidalRadius (GM T rN : ℝ) : Prop := 0 < rN ∧ GM / rN ^ 2 = T * rN

theorem tidal_radius {GM T : ℝ} (hG : 0 < GM) (hT : 0 < T) (rN : ℝ) : IsTidalRadius GM T rN ↔ rN = (GM / T) ^ (1 / 3 : ℝ) := by
  have hq : 0 < GM / T := by positivity
  have h3 : ((GM / T) ^ (1 / 3 : ℝ)) ^ 3 = GM / T := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul hq.le]; norm_num
  have hp : 0 < (GM / T) ^ (1 / 3 : ℝ) := by positivity
  constructor
  · rintro ⟨h, e⟩
    have : rN ^ 3 = GM / T := by
      rw [div_eq_iff (by positivity)] at e
      rw [eq_div_iff hT.ne']; linarith
    rw [← h3] at this
    exact (pow_left_inj₀ h.le hp.le (by norm_num)).1 this
  · rintro rfl
    refine ⟨hp, ?_⟩
    rw [div_eq_iff (by positivity)]
    have : T * (GM / T) = GM := by field_simp
    calc GM = T * ((GM / T) ^ (1 / 3 : ℝ)) ^ 3 := by rw [h3, this]
      _ = _ := by ring

/-- THE TIDE AGAINST THE PULL OF A POINT. If all the mass sat in the middle, the stretch over the cluster's own pull would go as the cube of the distance -/
theorem tide_over_pull {GM T rN r : ℝ} (hG : 0 < GM) (h : IsTidalRadius GM T rN) (hr : 0 < r) : T * r / (GM / r ^ 2) = (r / rN) ^ 3 := by
  obtain ⟨h0, e⟩ := h
  have e' : GM = T * rN * rN ^ 2 := by rw [div_eq_iff (by positivity)] at e; exact e
  have hT : 0 < T := by
    by_contra hc
    push Not at hc
    have : T * rN * rN ^ 2 ≤ 0 := by have := mul_nonneg (neg_nonneg.2 hc) (by positivity : 0 ≤ rN * rN ^ 2); nlinarith
    linarith
  rw [e']; field_simp

/-- for a point of mass: a 64th at a quarter of the tidal radius, an eighth at half of it. In a cluster that is spread out the share is larger (`tide_in_a_spread_cluster`), and the squeeze is larger than the stretch (`squeeze_near_the_sun`) -/
theorem quarter_and_half {GM T rN : ℝ} (hG : 0 < GM) (h : IsTidalRadius GM T rN) :
    T * (rN / 4) / (GM / (rN / 4) ^ 2) = 1 / 64 ∧ T * (rN / 2) / (GM / (rN / 2) ^ 2) = 1 / 8 := by
  have h0 := h.1
  constructor
  · rw [tide_over_pull hG h (by positivity)]; field_simp; norm_num
  · rw [tide_over_pull hG h (by positivity)]; field_simp; norm_num

/-- THE TIDE AGAINST THE PULL OF A SPREAD CLUSTER. In Plummer's cluster of the scale b the pull at the distance r is GM r/(r^2 + b^2)^(3/2). The stretch over it is the cube of the root of r^2 + b^2 over the tidal radius of the whole mass: toward the middle it goes to the cube of b/rN, not to zero. (rN is the tidal radius of a point of the same mass; the spread cluster's own pull equals the tide's a little further in.) -/
theorem tide_in_a_spread_cluster {GM T rN b r : ℝ} (hG : 0 < GM) (h : IsTidalRadius GM T rN) (hr : 0 < r) : T * r / (GM * r / √(r ^ 2 + b ^ 2) ^ 3) = (√(r ^ 2 + b ^ 2) / rN) ^ 3 := by
  obtain ⟨h0, e⟩ := h
  have hs : 0 < √(r ^ 2 + b ^ 2) := Real.sqrt_pos.2 (by positivity)
  have e' : GM = T * rN ^ 3 := by rw [div_eq_iff (by positivity)] at e; rw [e]; ring
  have hT : T ≠ 0 := by rintro rfl; rw [zero_mul] at e'; exact hG.ne' e'
  rw [e']; field_simp

/-- with b = 0.23 of the tidal radius (half of the mass then lies inside about 0.3 of it) the stretch at a quarter of the tidal radius is a 26th to a 25th of the pull. (Near the Sun the squeeze is 3.4 times the stretch.) -/
theorem spread_cluster_at_a_quarter {GM T rN : ℝ} (hG : 0 < GM) (h : IsTidalRadius GM T rN) :
    1 / 26 < T * (rN / 4) / (GM * (rN / 4) / √((rN / 4) ^ 2 + (0.23 * rN) ^ 2) ^ 3) ∧ T * (rN / 4) / (GM * (rN / 4) / √((rN / 4) ^ 2 + (0.23 * rN) ^ 2) ^ 3) < 1 / 25 := by
  have h0 := h.1
  rw [tide_in_a_spread_cluster hG h (by positivity)]
  have e : √((rN / 4) ^ 2 + (0.23 * rN) ^ 2) / rN = √0.1154 := by
    rw [show (rN / 4) ^ 2 + (0.23 * rN) ^ 2 = 0.1154 * rN ^ 2 by ring, Real.sqrt_mul (by norm_num), Real.sqrt_sq h0.le]; field_simp
  rw [e]
  have lo : 0.3397 < √(0.1154 : ℝ) := by apply Real.lt_sqrt_of_sq_lt; norm_num
  have hi : √(0.1154 : ℝ) < 0.3398 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  constructor
  · calc (1 : ℝ) / 26 < 0.3397 ^ 3 := by norm_num
      _ < _ := pow_lt_pow_left₀ lo (by norm_num) (by norm_num)
  · calc √(0.1154 : ℝ) ^ 3 < 0.3398 ^ 3 := pow_lt_pow_left₀ hi (by positivity) (by norm_num)
      _ < _ := by norm_num

/-! ### Newton's pull as a round pull of `Path`: the pull of the whole mass from where it all lies further in -/
/-- Newton's pull over the distance, as a function of the distance squared, and its depth -/
def kN (GM s : ℝ) : ℝ := GM / (√s) ^ 3
def PN (GM s : ℝ) : ℝ := -GM / √s

theorem PN_slope (GM : ℝ) {s : ℝ} (hs : 0 < s) : HasDerivAt (PN GM) (kN GM s / 2) s := by
  have h := (Real.hasDerivAt_sqrt hs.ne').fun_inv (Real.sqrt_pos.2 hs).ne' |>.const_mul (-GM)
  have e : PN GM = fun s => -GM * (√s)⁻¹ := by funext s; unfold PN; rw [div_eq_mul_inv]
  rw [e]
  refine h.congr_deriv ?_
  have := Real.sqrt_pos.2 hs
  unfold kN
  field_simp

/-- Newton's two doors stand at the tidal radius, for a cluster whose mass all lies inside it -/
theorem newtons_doors {GM T rN : ℝ} (h : IsTidalRadius GM T rN) : kN GM (rN ^ 2) = T := by
  obtain ⟨h0, e⟩ := h
  unfold kN
  rw [Real.sqrt_sq h0.le]
  rw [div_eq_iff (by positivity)] at e ⊢
  rw [e]; ring

/-- energy of a star at rest at Newton's door: minus three halves of GM / rN -/
theorem newtons_door_energy {GM T rN : ℝ} (h : IsTidalRadius GM T rN) : PN GM (rN ^ 2) - T * rN ^ 2 / 2 = -(3 / 2) * (GM / rN) := by
  obtain ⟨h0, e⟩ := h
  unfold PN
  rw [Real.sqrt_sq h0.le]
  have : T * rN ^ 2 = GM / rN := by
    rw [div_eq_iff (by positivity)] at e
    rw [eq_div_iff h0.ne', e]; ring
  rw [this]; ring

/-- THE LAST SURFACE. For a cluster whose mass all lies further in than the places named: a star at rest that has just the energy of the door sits, on the line of the turning through the middle, at two thirds of the tidal radius. So the last closed surface is longer by 3 to 2 along the line to the Galaxy's centre than along the turning. Out of the disc, where the squeeze n2 is above zero, it reaches less far than two thirds. -/
theorem last_surface {GM T rN : ℝ} (hG : 0 < GM) (h : IsTidalRadius GM T rN) :
    (∀ y, 0 < y → (PN GM (y ^ 2) = PN GM (rN ^ 2) - T * rN ^ 2 / 2 ↔ y = 2 / 3 * rN)) ∧
    (∀ z n2, 0 < z → 0 < n2 → n2 * z ^ 2 / 2 + PN GM (z ^ 2) = PN GM (rN ^ 2) - T * rN ^ 2 / 2 → z < 2 / 3 * rN) := by
  have h0 := h.1
  rw [newtons_door_energy h]
  constructor
  · intro y hy
    unfold PN
    rw [Real.sqrt_sq hy.le]
    constructor
    · intro e
      field_simp at e
      linarith
    · rintro rfl
      field_simp
  · intro z n2 hz hn e
    unfold PN at e
    rw [Real.sqrt_sq hz.le] at e
    have h1 : 0 < n2 * z ^ 2 / 2 := by positivity
    have h2 : -(3 / 2) * (GM / rN) - -GM / z > 0 := by linarith
    have h3 : GM / z - 3 / 2 * (GM / rN) > 0 := by have : -GM / z = -(GM / z) := by ring
                                                   rw [this] at h2; linarith
    have h4 : 3 / 2 * (GM / rN) < GM / z := by linarith
    have h5 : 3 / 2 * (GM / rN) = GM / (2 / 3 * rN) := by field_simp
    rw [h5, div_lt_div_iff_of_pos_left hG (by positivity) hz] at h4
    exact h4

/-! ### The galaxies' law, taken from the cluster's own pull alone -/
/-- `g` is what the law makes of Newton's pull `gN`: g^2 / (a0 + g) = gN -/
def Law (a0 gN g : ℝ) : Prop := 0 < g ∧ g ^ 2 / (a0 + g) = gN

theorem law_solved {a0 gN g : ℝ} (ha : 0 < a0) (hN : 0 < gN) : Law a0 gN g ↔ g = (gN + √(gN ^ 2 + 4 * a0 * gN)) / 2 := by
  have hr : 0 < gN ^ 2 + 4 * a0 * gN := by positivity
  have hs := Real.sqrt_pos.2 hr
  have hq := Real.sq_sqrt hr.le
  constructor
  · rintro ⟨h, e⟩
    rw [div_eq_iff (by positivity)] at e
    have : (2 * g - gN) ^ 2 = gN ^ 2 + 4 * a0 * gN := by linear_combination 4 * e
    have hp : 0 ≤ 2 * g - gN := by
      by_contra hc
      push Not at hc
      nlinarith [mul_pos hN ha, mul_pos hN h]
    rw [← this, Real.sqrt_sq hp]; ring
  · rintro rfl
    refine ⟨by positivity, ?_⟩
    rw [div_eq_iff (by positivity)]
    nlinarith

/-- the law's pull is never weaker than the square root of a0 gN, nor than Newton's -/
theorem law_at_least {a0 gN g : ℝ} (ha : 0 < a0) (hN : 0 < gN) (h : Law a0 gN g) : √(a0 * gN) ≤ g ∧ gN < g := by
  obtain ⟨h0, e⟩ := h
  rw [div_eq_iff (by positivity)] at e
  constructor
  · apply Real.sqrt_le_iff.2 ⟨h0.le, ?_⟩
    nlinarith [mul_pos hN h0]
  · nlinarith [mul_pos hN ha]

/-- THE LAW'S DOOR. It stands where the law's pull equals the tide's, at the r with r^4 = rN^3 (r + a0/T): beyond rN times the fourth root of a0/(T rN). (All the mass lies further in.) -/
theorem laws_door {a0 GM T rN r : ℝ} (ha : 0 < a0) (hT : 0 < T) (h : IsTidalRadius GM T rN) (hr : 0 < r) :
    (Law a0 (GM / r ^ 2) (T * r) ↔ r ^ 4 = rN ^ 3 * (r + a0 / T)) ∧ (Law a0 (GM / r ^ 2) (T * r) → rN * (a0 / (T * rN)) ^ (1 / 4 : ℝ) < r) := by
  obtain ⟨h0, e⟩ := h
  have e' : GM = T * rN * rN ^ 2 := by rw [div_eq_iff (by positivity)] at e; exact e
  have first : Law a0 (GM / r ^ 2) (T * r) ↔ r ^ 4 = rN ^ 3 * (r + a0 / T) := by
    unfold Law
    rw [div_eq_div_iff (by positivity) (by positivity), e']
    have k : rN ^ 3 * (r + a0 / T) = (T * rN * rN ^ 2 * (a0 + T * r)) / T ^ 2 := by field_simp; ring
    rw [k, eq_div_iff (by positivity)]
    constructor
    · rintro ⟨-, q⟩; linarith
    · intro q; exact ⟨by positivity, by linarith⟩
  refine ⟨first, fun l => ?_⟩
  have q := first.1 l
  have hx : 0 < a0 / (T * rN) := by positivity
  have h4 : ((a0 / (T * rN)) ^ (1 / 4 : ℝ)) ^ 4 = a0 / (T * rN) := by
    rw [← Real.rpow_natCast, ← Real.rpow_mul hx.le]; norm_num
  have : (rN * (a0 / (T * rN)) ^ (1 / 4 : ℝ)) ^ 4 < r ^ 4 := by
    rw [mul_pow, h4, q]
    have : rN ^ 4 * (a0 / (T * rN)) = rN ^ 3 * (a0 / T) := by field_simp
    rw [this]
    have : 0 < rN ^ 3 * r := by positivity
    nlinarith
  exact lt_of_pow_lt_pow_left₀ 4 hr.le this

/-- there is one such door, and only one -/
theorem laws_door_is_one {a0 GM T rN : ℝ} (ha : 0 < a0) (hT : 0 < T) (h : IsTidalRadius GM T rN) : ∃! r, 0 < r ∧ Law a0 (GM / r ^ 2) (T * r) := by
  have h0 := h.1
  have c0 : 0 < a0 / T := by positivity
  set c := a0 / T with hc
  have big : ∀ r, 0 < r → r ^ 4 = rN ^ 3 * (r + c) → rN < r := fun r hr e => by
    by_contra hx
    push Not at hx
    have : r ^ 3 ≤ rN ^ 3 := pow_le_pow_left₀ hr.le hx 3
    nlinarith [mul_pos (pow_pos h0 3) c0, mul_le_mul_of_nonneg_right this hr.le]
  have grows : ∀ r s, 0 < r → r < s → rN < r → r ^ 4 = rN ^ 3 * (r + c) → s ^ 4 = rN ^ 3 * (s + c) → False := fun r s hr hs hb e e' => by
    have k1 : rN ^ 3 < r ^ 3 := pow_lt_pow_left₀ hb h0.le (by norm_num)
    have k2 : r ^ 3 < s ^ 3 := pow_lt_pow_left₀ hs hr.le (by norm_num)
    have k3 : r * (r ^ 3 - rN ^ 3) < s * (s ^ 3 - rN ^ 3) := mul_lt_mul hs (by linarith) (by linarith) (by linarith)
    nlinarith
  have cont : Continuous fun r : ℝ => r ^ 4 - rN ^ 3 * (r + c) := by fun_prop
  have there : (0 : ℝ) ∈ (fun r : ℝ => r ^ 4 - rN ^ 3 * (r + c)) '' (Icc rN (rN + c)) := by
    apply intermediate_value_Icc (by linarith) cont.continuousOn
    constructor
    · have := mul_pos (pow_pos h0 3) c0; show rN ^ 4 - rN ^ 3 * (rN + c) ≤ 0; nlinarith
    · have : 0 ≤ (rN + c) ^ 4 - rN ^ 3 * (rN + c + c) := by
        have : (rN + c) ^ 4 - rN ^ 3 * (rN + c + c) = 2 * rN ^ 3 * c + 6 * rN ^ 2 * c ^ 2 + 4 * rN * c ^ 3 + c ^ 4 := by ring
        rw [this]; positivity
      exact this
  obtain ⟨r, ⟨r1, -⟩, r2⟩ := there
  have r0 : 0 < r := h0.trans_le r1
  have r3 : r ^ 4 = rN ^ 3 * (r + c) := by simp only at r2; linarith
  refine ⟨r, ⟨r0, (laws_door ha hT h r0).1.2 r3⟩, ?_⟩
  rintro s ⟨s0, l⟩
  have s3 := (laws_door ha hT h s0).1.1 l
  rcases lt_trichotomy s r with q | q | q
  · exact (grows s r s0 q (big s s0 s3) s3 r3).elim
  · exact q
  · exact (grows r s r0 q (big r r0 r3) r3 s3).elim

/-! ### A star that such a pull would hold -/
/-- Conditions: the stretch and the squeeze are not below zero; the cluster's pull is round, inward everywhere and the same at all times; from rN outward it is at least what the law makes of the whole mass, which lies inside rN; the star never passes through the exact middle. If it is once within rN and
slower than `vmax`, then it never reaches D, as long as vmax^2/2 + n2 rN^2/2 + T D^2/2 is below sqrt(a0 GM) times log(D/rN) -/
theorem law_holds {T W n2 : ℝ} {k P x y z u v w : ℝ → ℝ} (p : Path T W n2 k x y z u v w) (hT : 0 ≤ T) (hn : 0 ≤ n2)
    {a0 GM rN D vmax t0 : ℝ} (ha : 0 < a0) (hG : 0 < GM) (h0 : 0 < rN) (hD : rN < D)
    (depth : ∀ s, 0 < s → HasDerivAt P (k s / 2) s) (apart : ∀ t, 0 < x t ^ 2 + y t ^ 2 + z t ^ 2)
    (inward : ∀ s, 0 < s → 0 ≤ k s) (law : ∀ r, rN ≤ r → ∃ g, Law a0 (GM / r ^ 2) g ∧ g ≤ k (r ^ 2) * r)
    (near : x t0 ^ 2 + y t0 ^ 2 + z t0 ^ 2 ≤ rN ^ 2) (slow : u t0 ^ 2 + v t0 ^ 2 + w t0 ^ 2 ≤ vmax ^ 2)
    (enough : vmax ^ 2 / 2 + n2 * rN ^ 2 / 2 + T * D ^ 2 / 2 < √(a0 * GM) * log (D / rN)) (t : ℝ) :
    x t ^ 2 + y t ^ 2 + z t ^ 2 < D ^ 2 := by
  have hD0 : 0 < D := h0.trans hD
  -- the depth between rN and D
  have step : P (rN ^ 2) + √(a0 * GM) * log (D / rN) ≤ P (D ^ 2) := by
    have mono : MonotoneOn (fun s => P s - √(a0 * GM) * (log s / 2)) (Ici (rN ^ 2)) := by
      apply monotoneOn_of_deriv_nonneg (convex_Ici _)
      · intro s hs
        have : 0 < s := lt_of_lt_of_le (by positivity) hs
        exact ((depth s this).sub (((Real.hasDerivAt_log this.ne').div_const 2).const_mul _)).continuousAt.continuousWithinAt
      · intro s hs
        rw [interior_Ici] at hs
        have : 0 < s := lt_of_lt_of_le (by positivity) (le_of_lt hs)
        exact ((depth s this).sub (((Real.hasDerivAt_log this.ne').div_const 2).const_mul _)).differentiableAt.differentiableWithinAt
      · intro s hs
        rw [interior_Ici] at hs
        have hs0 : 0 < s := lt_of_lt_of_le (by positivity) (le_of_lt hs)
        rw [((depth s hs0).fun_sub (((Real.hasDerivAt_log hs0.ne').div_const 2).const_mul _)).deriv]
        have hr : rN ≤ √s := Real.le_sqrt_of_sq_le (le_of_lt hs)
        obtain ⟨g, hg, hk⟩ := law (√s) hr
        have hsq := Real.sq_sqrt hs0.le
        have hsp := Real.sqrt_pos.2 hs0
        have hl := (law_at_least ha (by positivity) hg).1
        rw [hsq] at hk hl
        have e : √(a0 * (GM / s)) = √(a0 * GM) / √s := by rw [← mul_div_assoc, Real.sqrt_div (by positivity)]
        rw [e] at hl
        have : √(a0 * GM) / √s ≤ k s * √s := hl.trans hk
        have h2 : √(a0 * GM) ≤ k s * s := by
          rw [div_le_iff₀ hsp] at this
          calc √(a0 * GM) ≤ k s * √s * √s := this
            _ = k s * (√s ^ 2) := by ring
            _ = k s * s := by rw [hsq]
        have h3 : √(a0 * GM) * (s⁻¹ / 2) ≤ k s / 2 := by
          have : √(a0 * GM) * (s⁻¹ / 2) = √(a0 * GM) / s / 2 := by field_simp
          rw [this]
          have : √(a0 * GM) / s ≤ k s := by rw [div_le_iff₀ hs0]; exact h2
          linarith
        linarith
    have := mono (show rN ^ 2 ∈ Ici (rN ^ 2) from mem_Ici.2 le_rfl) (show D ^ 2 ∈ Ici (rN ^ 2) from by
      simp only [mem_Ici]; nlinarith) (by nlinarith)
    simp only at this
    rw [Real.log_pow, Real.log_pow] at this
    rw [Real.log_div hD0.ne' h0.ne']
    push_cast at this
    linarith
  -- inside rN the depth only grows outward
  have low : P (x t0 ^ 2 + y t0 ^ 2 + z t0 ^ 2) ≤ P (rN ^ 2) := by
    have mono : MonotoneOn P (Ioi 0) := by
      apply monotoneOn_of_deriv_nonneg (convex_Ioi _)
      · intro s hs; exact (depth s hs).continuousAt.continuousWithinAt
      · intro s hs; rw [interior_Ioi] at hs; exact (depth s hs).differentiableAt.differentiableWithinAt
      · intro s hs
        rw [interior_Ioi] at hs
        rw [(depth s hs).deriv]
        have := inward s hs
        linarith
    exact mono (apart t0) (show (0 : ℝ) < rN ^ 2 by positivity) near
  refine held p hT hn (fun t => depth _ (apart t)) (lt_of_le_of_lt near (by nlinarith)) ?_ t
  unfold energy
  have hz : z t0 ^ 2 ≤ rN ^ 2 := by nlinarith [sq_nonneg (x t0), sq_nonneg (y t0)]
  nlinarith [mul_nonneg hT (sq_nonneg (x t0)), mul_le_mul_of_nonneg_left hz hn]

/-- by Newton, for a cluster whose mass lies inside half the tidal radius: a star at half the tidal radius, beside the middle along the turning, has the energy of the door if and only if its speed is at least the square root of GM / rN. (Having that energy is not yet leaving.) -/
theorem newton_door_energy_at_half {GM T n2 rN : ℝ} (h : IsTidalRadius GM T rN) {x y z u v w : ℝ → ℝ} {t : ℝ} (hx : x t = 0) (hy : y t = rN / 2) (hz : z t = 0) :
    PN GM (rN ^ 2) - T * rN ^ 2 / 2 ≤ energy T n2 (PN GM) x y z u v w t ↔ GM / rN ≤ u t ^ 2 + v t ^ 2 + w t ^ 2 := by
  rw [newtons_door_energy h]
  have h0 := h.1
  have e : PN GM (x t ^ 2 + y t ^ 2 + z t ^ 2) = -(2 * (GM / rN)) := by
    unfold PN
    have : x t ^ 2 + y t ^ 2 + z t ^ 2 = (rN / 2) ^ 2 := by rw [hx, hy, hz]; ring
    rw [this, Real.sqrt_sq (by positivity)]
    field_simp
  unfold energy
  rw [e, hx, hz]
  constructor <;> intro q <;> linarith

/-- by Newton, for a cluster whose mass lies inside half the tidal radius: a star at half the tidal radius, in whatever direction, has at least the energy of the door if its speed squared is at least 5/4 of GM / rN. (Having that energy is not yet leaving.) -/
theorem newton_lets_go_at_half {GM T n2 rN : ℝ} (hT : 0 ≤ T) (hn : 0 ≤ n2) (h : IsTidalRadius GM T rN) {x y z u v w : ℝ → ℝ} {t : ℝ} (at_half : x t ^ 2 + y t ^ 2 + z t ^ 2 = (rN / 2) ^ 2)
    (fast : 5 / 4 * (GM / rN) ≤ u t ^ 2 + v t ^ 2 + w t ^ 2) : PN GM (rN ^ 2) - T * rN ^ 2 / 2 ≤ energy T n2 (PN GM) x y z u v w t := by
  rw [newtons_door_energy h]
  obtain ⟨h0, h1⟩ := h
  have e : PN GM (x t ^ 2 + y t ^ 2 + z t ^ 2) = -(2 * (GM / rN)) := by
    unfold PN
    rw [at_half, Real.sqrt_sq (by positivity)]
    field_simp
  have k : T * rN ^ 2 = GM / rN := by
    rw [eq_div_iff h0.ne']; rw [div_eq_iff (by positivity)] at h1; rw [h1]; ring
  have hx : T * x t ^ 2 ≤ T * (rN / 2) ^ 2 := mul_le_mul_of_nonneg_left (by nlinarith [sq_nonneg (y t), sq_nonneg (z t)]) hT
  unfold energy
  rw [e]
  nlinarith [mul_nonneg hn (sq_nonneg (z t))]

/-! ### Numbers, with the Sun's A and B taken as given -/
/-- the stretch near the Sun, in (km/s)^2 per square parsec -/
def Tsun : ℝ := 4 * 0.0153 * (0.0153 + 0.0119)
/-- Newton's constant times `M` suns -/
def GMsun (M : ℝ) : ℝ := 0.00430091 * M

theorem cube_of {GM rN : ℝ} (h : IsTidalRadius GM Tsun rN) : rN ^ 3 = GM / Tsun := by
  obtain ⟨h0, e⟩ := h
  have : (0 : ℝ) < Tsun := by unfold Tsun; norm_num
  rw [div_eq_iff (by positivity)] at e
  rw [eq_div_iff this.ne']; linarith

/-- 250 suns: the tidal radius is 8.64 pc; Newton's pull there is a0/201 and a0/243 -/
theorem doors_250 {rN : ℝ} (h : IsTidalRadius (GMsun 250) Tsun rN) :
    (8.644 < rN ∧ rN < 8.645) ∧ (200.5 < 2.888 / (Tsun * rN) ∧ 2.888 / (Tsun * rN) < 201.5) ∧ (242.5 < 3.4905 / (Tsun * rN) ∧ 3.4905 / (Tsun * rN) < 243.5) := by
  have c := cube_of h
  have h0 := h.1
  have lo : 8.644 < rN := by
    apply lt_of_pow_lt_pow_left₀ 3 h0.le
    rw [c]; unfold GMsun Tsun; norm_num
  have hi : rN < 8.645 := by
    apply lt_of_pow_lt_pow_left₀ 3 (by norm_num)
    rw [c]; unfold GMsun Tsun; norm_num
  have ht : (0 : ℝ) < Tsun * rN := by unfold Tsun; positivity
  refine ⟨⟨lo, hi⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩⟩
  · rw [lt_div_iff₀ ht]; unfold Tsun; nlinarith
  · rw [div_lt_iff₀ ht]; unfold Tsun; nlinarith
  · rw [lt_div_iff₀ ht]; unfold Tsun; nlinarith
  · rw [div_lt_iff₀ ht]; unfold Tsun; nlinarith

/-- 250 suns, by Newton: a star that passes at half the tidal radius with 0.4 km/s in the turning frame has at least the energy of the door, in whatever direction it stands from the middle. (The 250 suns lie further in.) -/
theorem newton_lets_go_250 {n2 rN : ℝ} (hn : 0 ≤ n2) (h : IsTidalRadius (GMsun 250) Tsun rN) {x y z u v w : ℝ → ℝ} {t : ℝ} (at_half : x t ^ 2 + y t ^ 2 + z t ^ 2 = (rN / 2) ^ 2)
    (fast : 0.4 ^ 2 ≤ u t ^ 2 + v t ^ 2 + w t ^ 2) : PN (GMsun 250) (rN ^ 2) - Tsun * rN ^ 2 / 2 ≤ energy Tsun n2 (PN (GMsun 250)) x y z u v w t := by
  refine newton_lets_go_at_half (by unfold Tsun; norm_num) hn h at_half (le_trans ?_ fast)
  obtain ⟨⟨lo, -⟩, -, -⟩ := doors_250 h
  have h0 := h.1
  rw [← mul_div_assoc, div_le_iff₀ h0]
  unfold GMsun
  nlinarith

/-- from 80 to 2,900 suns, for either a0, Newton's pull at the doors is 88 to 355 times below a0. (Nine in ten of the clusters of the paper weigh between 80 and 2,900 suns.) -/
theorem doors_80_to_2900 {M rN a0 : ℝ} (h1 : 80 ≤ M) (h2 : M ≤ 2900) (h : IsTidalRadius (GMsun M) Tsun rN) (ha : a0 = 2.888 ∨ a0 = 3.4905) :
    88 < a0 / (Tsun * rN) ∧ a0 / (Tsun * rN) < 355 := by
  have c := cube_of h
  have h0 := h.1
  have hT : (0 : ℝ) < Tsun := by unfold Tsun; norm_num
  have lo : 5.912 < rN := by
    apply lt_of_pow_lt_pow_left₀ 3 h0.le
    rw [c, lt_div_iff₀ hT]; unfold GMsun Tsun; nlinarith
  have hi : rN < 19.6 := by
    apply lt_of_pow_lt_pow_left₀ 3 (by norm_num)
    rw [c, div_lt_iff₀ hT]; unfold GMsun Tsun; nlinarith
  have ht : (0 : ℝ) < Tsun * rN := by positivity
  rcases ha with rfl | rfl
  · constructor
    · rw [lt_div_iff₀ ht]; unfold Tsun; nlinarith
    · rw [div_lt_iff₀ ht]; unfold Tsun; nlinarith
  · constructor
    · rw [lt_div_iff₀ ht]; unfold Tsun; nlinarith
    · rw [div_lt_iff₀ ht]; unfold Tsun; nlinarith

/-- at Newton's doors of 250 suns the law would make the pull 14.6 to 14.8 and 16.0 to 16.2 times stronger -/
theorem law_factor_250 {rN g g' : ℝ} (h : IsTidalRadius (GMsun 250) Tsun rN) (hg : Law 2.888 (Tsun * rN) g) (hg' : Law 3.4905 (Tsun * rN) g') :
    (14.6 * (Tsun * rN) < g ∧ g < 14.8 * (Tsun * rN)) ∧ (16.0 * (Tsun * rN) < g' ∧ g' < 16.2 * (Tsun * rN)) := by
  obtain ⟨⟨lo, hi⟩, ⟨a1, a2⟩, ⟨b1, b2⟩⟩ := doors_250 h
  have h0 := h.1
  have ht : (0 : ℝ) < Tsun * rN := by unfold Tsun; positivity
  obtain ⟨g0, e⟩ := hg
  obtain ⟨g0', e'⟩ := hg'
  rw [div_eq_iff (by positivity)] at e e'
  set q := Tsun * rN with hq
  rw [lt_div_iff₀ ht] at a1 b1
  rw [div_lt_iff₀ ht] at a2 b2
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩⟩
  · by_contra hc; push Not at hc; nlinarith [mul_pos ht g0, mul_nonneg g0.le (sub_nonneg.2 hc)]
  · by_contra hc; push Not at hc; nlinarith [mul_pos ht g0, mul_nonneg g0.le (sub_nonneg.2 hc)]
  · by_contra hc; push Not at hc; nlinarith [mul_pos ht g0', mul_nonneg g0'.le (sub_nonneg.2 hc)]
  · by_contra hc; push Not at hc; nlinarith [mul_pos ht g0', mul_nonneg g0'.le (sub_nonneg.2 hc)]

/-- the law's doors of 250 suns stand at 32.6 to 32.8 pc and at 34.2 to 34.3 pc, where Newton's stand at 8.64 pc -/
theorem laws_doors_250 {rN r r' : ℝ} (h : IsTidalRadius (GMsun 250) Tsun rN) (hr : 0 < r) (hr' : 0 < r')
    (l : Law 2.888 (GMsun 250 / r ^ 2) (Tsun * r)) (l' : Law 3.4905 (GMsun 250 / r' ^ 2) (Tsun * r')) :
    (32.6 < r ∧ r < 32.8) ∧ (34.2 < r' ∧ r' < 34.3) := by
  have hT : (0 : ℝ) < Tsun := by unfold Tsun; norm_num
  have c := cube_of h
  have e := (laws_door (by norm_num) hT h hr).1.1 l
  have e' := (laws_door (by norm_num) hT h hr').1.1 l'
  rw [c] at e e'
  have k1 : GMsun 250 / Tsun = 645.922 + (GMsun 250 / Tsun - 645.922) := by ring
  have b1 : 645.9 < GMsun 250 / Tsun := by unfold GMsun Tsun; norm_num
  have b2 : GMsun 250 / Tsun < 645.95 := by unfold GMsun Tsun; norm_num
  have d1 : (1734.9 : ℝ) < 2.888 / Tsun := by unfold Tsun; norm_num
  have d2 : 2.888 / Tsun < 1734.95 := by unfold Tsun; norm_num
  have d3 : (2096.8 : ℝ) < 3.4905 / Tsun := by unfold Tsun; norm_num
  have d4 : 3.4905 / Tsun < 2096.9 := by unfold Tsun; norm_num
  set c0 := GMsun 250 / Tsun
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩⟩
  · by_contra hc; push Not at hc
    have h1 : r ^ 4 ≤ 32.6 ^ 3 * r := by have : r ^ 3 ≤ 32.6 ^ 3 := pow_le_pow_left₀ hr.le hc 3
                                         nlinarith
    nlinarith [mul_pos hr (by linarith : (0 : ℝ) < c0)]
  · by_contra hc; push Not at hc
    have h1 : 32.8 ^ 3 * r ≤ r ^ 4 := by have : (32.8 : ℝ) ^ 3 ≤ r ^ 3 := pow_le_pow_left₀ (by norm_num) hc 3
                                         nlinarith
    nlinarith [mul_pos hr (by linarith : (0 : ℝ) < c0)]
  · by_contra hc; push Not at hc
    have h1 : r' ^ 4 ≤ 34.2 ^ 3 * r' := by have : r' ^ 3 ≤ 34.2 ^ 3 := pow_le_pow_left₀ hr'.le hc 3
                                           nlinarith
    nlinarith [mul_pos hr' (by linarith : (0 : ℝ) < c0)]
  · by_contra hc; push Not at hc
    have h1 : 34.3 ^ 3 * r' ≤ r' ^ 4 := by have : (34.3 : ℝ) ^ 3 ≤ r' ^ 3 := pow_le_pow_left₀ (by norm_num) hc 3
                                           nlinarith
    nlinarith [mul_pos hr' (by linarith : (0 : ℝ) < c0)]

/-- 250 SUNS UNDER THE LAW, a0 = 2.888 or 3.4905. Conditions: all 250 suns lie within Newton's tidal radius (8.64 pc); their pull is round, inward and the same at all times; the squeeze is at most 0.0062 (it is 0.0056 for a tenth of a solar mass per cubic parsec);
the star never passes through the exact middle. If it is once within that radius and slower than 1.5 km/s in the turning frame, it never gets 33 pc away. This is a wall; it does not say how the cluster grows inside it -/
theorem law_keeps_250 {W n2 : ℝ} {k P x y z u v w : ℝ → ℝ} (p : Path Tsun W n2 k x y z u v w) (hn : 0 ≤ n2) (hn2 : n2 ≤ 0.0062)
    {a0 rN t0 : ℝ} (ha : a0 = 2.888 ∨ a0 = 3.4905) (h : IsTidalRadius (GMsun 250) Tsun rN)
    (depth : ∀ s, 0 < s → HasDerivAt P (k s / 2) s) (apart : ∀ t, 0 < x t ^ 2 + y t ^ 2 + z t ^ 2)
    (inward : ∀ s, 0 < s → 0 ≤ k s) (law : ∀ r, rN ≤ r → ∃ g, Law a0 (GMsun 250 / r ^ 2) g ∧ g ≤ k (r ^ 2) * r)
    (near : x t0 ^ 2 + y t0 ^ 2 + z t0 ^ 2 ≤ rN ^ 2) (slow : u t0 ^ 2 + v t0 ^ 2 + w t0 ^ 2 ≤ 1.5 ^ 2) (t : ℝ) :
    x t ^ 2 + y t ^ 2 + z t ^ 2 < 33 ^ 2 := by
  obtain ⟨⟨lo, hi⟩, -, -⟩ := doors_250 h
  have h0 := h.1
  have a1 : 2.888 ≤ a0 := by rcases ha with rfl | rfl <;> norm_num
  have a2 : 0 < a0 := by linarith
  refine law_holds p (by unfold Tsun; norm_num) hn a2 (by unfold GMsun; norm_num) h0 (by linarith) depth apart inward law near slow ?_ t
  have s1 : 1.762 ≤ √(a0 * GMsun 250) := by
    apply Real.le_sqrt_of_sq_le
    unfold GMsun; nlinarith
  have s2 : 1.33 ≤ log (33 / rN) := by
    have e : 33 / rN = 2 ^ 2 * (33 / (4 * rN)) := by field_simp; norm_num
    have hp : 0 < 33 / (4 * rN) := by positivity
    rw [e, Real.log_mul (by norm_num) hp.ne', Real.log_pow]
    have l2 := Real.log_two_gt_d9
    have l3 := Real.one_sub_inv_le_log_of_pos hp
    have l4 : (33 / (4 * rN))⁻¹ ≤ 1.048 := by
      rw [inv_div, div_le_iff₀ (by norm_num)]; linarith
    push_cast
    linarith
  have s3 : 1.762 * 1.33 ≤ √(a0 * GMsun 250) * log (33 / rN) := mul_le_mul s1 s2 (by norm_num) (by positivity)
  have s4 : rN ^ 2 ≤ 8.645 ^ 2 := pow_le_pow_left₀ h0.le hi.le 2
  have s5 : n2 * rN ^ 2 ≤ 0.0062 * 8.645 ^ 2 := mul_le_mul hn2 s4 (by positivity) (by norm_num)
  unfold Tsun
  norm_num at s3 s5 ⊢
  linarith

/-- the conditions of `law_keeps_250` do not contradict each other: with the turning, the stretch and the squeeze near the Sun a star can go round by x = 4.5 cos(0.1296 t), y = 4 sin(0.1296 t) in an even pull of 0.02472768 times the distance. (This is for a0 = 2.888; for 3.4905 the pull named would be too weak. Such a pull grows without end and belongs to no cluster; it stands here for the logic alone.) -/
theorem law_keeps_250_is_not_empty {rN : ℝ} (h : IsTidalRadius (GMsun 250) Tsun rN) : ∃ (k P x y z u v w : ℝ → ℝ), Path Tsun 0.0272 0.0056 k x y z u v w ∧
    (∀ s, 0 < s → HasDerivAt P (k s / 2) s) ∧ (∀ t, 0 < x t ^ 2 + y t ^ 2 + z t ^ 2) ∧ (∀ s, 0 < s → 0 ≤ k s) ∧
    (∀ r, rN ≤ r → ∃ g, Law 2.888 (GMsun 250 / r ^ 2) g ∧ g ≤ k (r ^ 2) * r) ∧
    x 0 ^ 2 + y 0 ^ 2 + z 0 ^ 2 ≤ rN ^ 2 ∧ u 0 ^ 2 + v 0 ^ 2 + w 0 ^ 2 ≤ 1.5 ^ 2 ∧ (x 0 = 4.5 ∧ x (π / 0.1296) = -4.5) := by
  obtain ⟨⟨lo, hi⟩, -, -⟩ := doors_250 h
  have h0 := h.1
  have hl : ∀ t : ℝ, HasDerivAt (fun t : ℝ => 0.1296 * t) 0.1296 t := fun t => by simpa using (hasDerivAt_id t).const_mul (0.1296 : ℝ)
  refine ⟨fun _ => 0.02472768, fun s => 0.01236384 * s, fun t => 4.5 * cos (0.1296 * t), fun t => 4 * sin (0.1296 * t), fun _ => 0,
    fun t => -(0.5832 * sin (0.1296 * t)), fun t => 0.5184 * cos (0.1296 * t), fun _ => 0, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · constructor <;> intro t
    · exact ((hl t).cos.const_mul 4.5).congr_deriv (by ring)
    · exact ((hl t).sin.const_mul 4).congr_deriv (by ring)
    · exact hasDerivAt_const t (0 : ℝ)
    · exact (((hl t).sin.const_mul 0.5832).fun_neg).congr_deriv (by unfold Tsun; ring)
    · exact ((hl t).cos.const_mul 0.5184).congr_deriv (by ring)
    · exact (hasDerivAt_const t (0 : ℝ)).congr_deriv (by ring)
  · intro s _
    exact ((hasDerivAt_id' s).const_mul 0.01236384).congr_deriv (by norm_num)
  · intro t
    have := Real.sin_sq_add_cos_sq (0.1296 * t)
    simp only
    nlinarith [sq_nonneg (cos (0.1296 * t)), sq_nonneg (sin (0.1296 * t))]
  · intro s _; norm_num
  · intro r hr
    have r0 : 0 < r := h0.trans_le hr
    have r1 : 8.644 < r := lo.trans_le hr
    have gN : 0 < GMsun 250 / r ^ 2 := by unfold GMsun; positivity
    refine ⟨_, (law_solved (by norm_num) gN).2 rfl, ?_⟩
    have l := (law_solved (a0 := 2.888) (by norm_num) gN).2 rfl
    set g := (GMsun 250 / r ^ 2 + √((GMsun 250 / r ^ 2) ^ 2 + 4 * 2.888 * (GMsun 250 / r ^ 2))) / 2
    obtain ⟨g0, e⟩ := l
    rw [div_eq_iff (by positivity)] at e
    by_contra hc
    push Not at hc
    have e2 : g ^ 2 * r ^ 2 = GMsun 250 * (2.888 + g) := by rw [e]; field_simp
    have a1 : (8.644 : ℝ) ^ 2 < r ^ 2 := pow_lt_pow_left₀ r1 (by norm_num) (by norm_num)
    have b1 : 0.02472768 * 8.644 < g := by nlinarith
    have b2 : (0.02472768 * 8.644) ^ 2 < g ^ 2 := pow_lt_pow_left₀ b1 (by norm_num) (by norm_num)
    have b3 : g ^ 2 * 8.644 ^ 2 < g ^ 2 * r ^ 2 := mul_lt_mul_of_pos_left a1 (by positivity)
    rw [e2] at b3
    unfold GMsun at b3
    norm_num at b1 b2 b3
    nlinarith
  · simp only [mul_zero, cos_zero, sin_zero]; nlinarith
  · simp only [mul_zero, cos_zero, sin_zero]; norm_num
  · refine ⟨by simp, ?_⟩
    have : (0.1296 : ℝ) * (π / 0.1296) = π := by field_simp
    simp only [this, cos_pi]; ring

end
end TIDN
