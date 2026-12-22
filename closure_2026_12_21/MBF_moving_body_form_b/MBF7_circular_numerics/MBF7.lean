/-
MBF7: hosted bodies on circular orbits (FROZEN_CRITERIA_CIRCULAR_ADDENDUM.md C4, open lane).
Certified here:
  (1) a circular orbit in the host's field, g = Omega^2 R0 with Omega ≠ 0, gives g / Omega^2 = R0 (the push on the
      charge in the co-rotating frame is Omega^2 R0 = g_ext);
  (2) C1(a): a free element of charge, which moves on a straight line in the host's frame while the body circles,
      has separation s(theta)^2 = (1 - cos theta)^2 + (theta - sin theta)^2 (units of R0, theta = Omega t); its
      derivative is 2 theta (1 - cos theta) (HasDerivAt), which is >= 0 for theta >= 0, so s^2 is monotone on
      [0, ∞): the turning push does not fold a free element back;
  (3) C1(c, d): rational brackets on Omega t_f and sqrt(r / R0) from the printed inputs of mbf7_systems.out
      (generated section).
Premises visible as hypotheses; Lean certifies that the conclusions follow, not the premises.
Information only; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
Build: cd fable_independent_2026/lean_2026 && lake env lean <this file>
-/
import Mathlib

namespace MBF7

/-- (1) circular orbit: g = Omega^2 R0 and Omega ≠ 0 give g / Omega^2 = R0 -/
theorem circ_push_radius (g Om R0 : ℝ) (hOm : Om ≠ 0) (hg : g = Om ^ 2 * R0) : g / Om ^ 2 = R0 := by
  have h2 : Om ^ 2 ≠ 0 := pow_ne_zero 2 hOm
  rw [hg]; field_simp

/-- the free element's separation (units of R0) at phase theta -/
noncomputable def s2 (θ : ℝ) : ℝ := (1 - Real.cos θ) ^ 2 + (θ - Real.sin θ) ^ 2

/-- (2a) d(s^2)/dtheta = 2 theta (1 - cos theta) -/
theorem s2_hasDerivAt (θ : ℝ) : HasDerivAt s2 (2 * θ * (1 - Real.cos θ)) θ := by
  have h1 : HasDerivAt (fun x => 1 - Real.cos x) (Real.sin θ) θ := by
    simpa using (Real.hasDerivAt_cos θ).const_sub 1
  have h2 : HasDerivAt (fun x => x - Real.sin x) (1 - Real.cos θ) θ :=
    (hasDerivAt_id' θ).sub (Real.hasDerivAt_sin θ)
  have h := (h1.mul h1).add (h2.mul h2)
  have e : s2 = ((fun x => 1 - Real.cos x) * fun x => 1 - Real.cos x) + (fun x => x - Real.sin x) * fun x => x - Real.sin x := by
    funext x; simp only [s2, Pi.add_apply, Pi.mul_apply]; ring
  rw [e]
  exact h.congr_deriv (by ring)

/-- (2b) the derivative is non-negative for theta >= 0 -/
theorem s2_deriv_nonneg (θ : ℝ) (hθ : 0 ≤ θ) : 0 ≤ 2 * θ * (1 - Real.cos θ) := by
  have hc : Real.cos θ ≤ 1 := Real.cos_le_one θ
  exact mul_nonneg (mul_nonneg (by norm_num) hθ) (by linarith)

/-- (2c) so s^2 is monotone on [0, ∞): the separation never returns -/
theorem s2_monotoneOn : MonotoneOn s2 (Set.Ici 0) := by
  have hd : ∀ x, HasDerivAt s2 (2 * x * (1 - Real.cos x)) x := s2_hasDerivAt
  apply monotoneOn_of_deriv_nonneg (convex_Ici 0)
  · exact (fun x _ => (hd x).continuousAt.continuousWithinAt)
  · exact (fun x _ => (hd x).differentiableAt.differentiableWithinAt)
  · intro x hx
    rw [interior_Ici] at hx
    rw [(hd x).deriv]
    exact s2_deriv_nonneg x (le_of_lt hx)

/-- (2d) and s^2 > 0 for theta > 0 (the element has left the body) -/
theorem s2_pos (θ : ℝ) (hθ : 0 < θ) : 0 < s2 θ := by
  unfold s2
  have hs : Real.sin θ < θ := Real.sin_lt hθ
  have : 0 < (θ - Real.sin θ) ^ 2 := by positivity
  nlinarith [sq_nonneg (1 - Real.cos θ)]

-- BEGIN GENERATED (mbf7_lean_inputs.py from mbf7_systems.json)
/-- WB canonical at 10 kAU: Omega in [0.0033089, 0.003309] per t_M, plunge t_f (c5) = 2 t_M, so Omega t_f in [0.0066178, 0.006618] and below 1/5 -/
theorem omtf_c5_WB_canonical (Om : ℝ) (h1 : (33089 / 10000000 : ℝ) ≤ Om) (h2 : Om ≤ (3309 / 1000000 : ℝ)) :
    (33089 / 5000000 : ℝ) ≤ Om * (2 : ℝ) ∧ Om * (2 : ℝ) ≤ (3309 / 500000 : ℝ) ∧ Om * (2 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- WB canonical at 10 kAU: Omega in [0.0033089, 0.003309] per t_M, plunge t_f (settle) = 3 t_M, so Omega t_f in [0.0099267, 0.009927] and below 1/5 -/
theorem omtf_settle_WB_canonical (Om : ℝ) (h1 : (33089 / 10000000 : ℝ) ≤ Om) (h2 : Om ≤ (3309 / 1000000 : ℝ)) :
    (99267 / 10000000 : ℝ) ≤ Om * (3 : ℝ) ∧ Om * (3 : ℝ) ≤ (9927 / 1000000 : ℝ) ∧ Om * (3 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- WB canonical at 10 kAU: r/R0 in [5.91231e-06, 5.91232e-06], so sqrt(r/R0) in [0.002431, 0.002432] (C1(d): no internal resonance at the physical rate) -/
theorem sqrt_rR0_WB_canonical (x : ℝ) (h1 : (591231 / 100000000000 : ℝ) ≤ x) (h2 : x ≤ (4619 / 781250000 : ℝ)) :
    (2431 / 1000000 : ℝ) ≤ Real.sqrt x ∧ Real.sqrt x ≤ (38 / 15625 : ℝ) := by
  constructor
  · rw [Real.le_sqrt' (by norm_num)]; nlinarith [show (2431 / 1000000 : ℝ) ^ 2 ≤ (591231 / 100000000000 : ℝ) by norm_num]
  · rw [Real.sqrt_le_left (by norm_num)]; nlinarith [show (4619 / 781250000 : ℝ) ≤ (38 / 15625 : ℝ) ^ 2 by norm_num]

/-- Pal4 canonical at 15.9 pc: Omega in [0.0020539, 0.002054] per t_M, plunge t_f (c5) = 12 t_M, so Omega t_f in [0.0246468, 0.024648] and below 1/5 -/
theorem omtf_c5_Pal4_canonical (Om : ℝ) (h1 : (20539 / 10000000 : ℝ) ≤ Om) (h2 : Om ≤ (1027 / 500000 : ℝ)) :
    (61617 / 2500000 : ℝ) ≤ Om * (12 : ℝ) ∧ Om * (12 : ℝ) ≤ (3081 / 125000 : ℝ) ∧ Om * (12 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- Pal4 canonical at 15.9 pc: Omega in [0.0020539, 0.002054] per t_M, plunge t_f (settle) = 20 t_M, so Omega t_f in [0.041078, 0.04108] and below 1/5 -/
theorem omtf_settle_Pal4_canonical (Om : ℝ) (h1 : (20539 / 10000000 : ℝ) ≤ Om) (h2 : Om ≤ (1027 / 500000 : ℝ)) :
    (20539 / 500000 : ℝ) ≤ Om * (20 : ℝ) ∧ Om * (20 : ℝ) ≤ (1027 / 25000 : ℝ) ∧ Om * (20 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- Pal4 canonical at 15.9 pc: r/R0 in [0.000152737, 0.000152738], so sqrt(r/R0) in [0.012358, 0.012359] (C1(d): no internal resonance at the physical rate) -/
theorem sqrt_rR0_Pal4_canonical (x : ℝ) (h1 : (152737 / 1000000000 : ℝ) ≤ x) (h2 : x ≤ (76369 / 500000000 : ℝ)) :
    (6179 / 500000 : ℝ) ≤ Real.sqrt x ∧ Real.sqrt x ≤ (12359 / 1000000 : ℝ) := by
  constructor
  · rw [Real.le_sqrt' (by norm_num)]; nlinarith [show (6179 / 500000 : ℝ) ^ 2 ≤ (152737 / 1000000000 : ℝ) by norm_num]
  · rw [Real.sqrt_le_left (by norm_num)]; nlinarith [show (76369 / 500000000 : ℝ) ≤ (12359 / 1000000 : ℝ) ^ 2 by norm_num]

/-- Pal3 canonical at 20.2 pc: Omega in [0.0022872, 0.0022873] per t_M, plunge t_f (c5) = 12 t_M, so Omega t_f in [0.0274464, 0.0274476] and below 1/5 -/
theorem omtf_c5_Pal3_canonical (Om : ℝ) (h1 : (2859 / 1250000 : ℝ) ≤ Om) (h2 : Om ≤ (22873 / 10000000 : ℝ)) :
    (8577 / 312500 : ℝ) ≤ Om * (12 : ℝ) ∧ Om * (12 : ℝ) ≤ (68619 / 2500000 : ℝ) ∧ Om * (12 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- Pal3 canonical at 20.2 pc: Omega in [0.0022872, 0.0022873] per t_M, plunge t_f (settle) = 20 t_M, so Omega t_f in [0.045744, 0.045746] and below 1/5 -/
theorem omtf_settle_Pal3_canonical (Om : ℝ) (h1 : (2859 / 1250000 : ℝ) ≤ Om) (h2 : Om ≤ (22873 / 10000000 : ℝ)) :
    (2859 / 62500 : ℝ) ≤ Om * (20 : ℝ) ∧ Om * (20 : ℝ) ≤ (22873 / 500000 : ℝ) ∧ Om * (20 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- Pal3 canonical at 20.2 pc: r/R0 in [0.000205702, 0.000205703], so sqrt(r/R0) in [0.014342, 0.014343] (C1(d): no internal resonance at the physical rate) -/
theorem sqrt_rR0_Pal3_canonical (x : ℝ) (h1 : (102851 / 500000000 : ℝ) ≤ x) (h2 : x ≤ (205703 / 1000000000 : ℝ)) :
    (7171 / 500000 : ℝ) ≤ Real.sqrt x ∧ Real.sqrt x ≤ (14343 / 1000000 : ℝ) := by
  constructor
  · rw [Real.le_sqrt' (by norm_num)]; nlinarith [show (7171 / 500000 : ℝ) ^ 2 ≤ (102851 / 500000000 : ℝ) by norm_num]
  · rw [Real.sqrt_le_left (by norm_num)]; nlinarith [show (205703 / 1000000000 : ℝ) ≤ (14343 / 1000000 : ℝ) ^ 2 by norm_num]

/-- Draco canonical at 257 pc: Omega in [0.0065468, 0.0065469] per t_M, plunge t_f (c5) = 14 t_M, so Omega t_f in [0.0916552, 0.0916566] and below 1/5 -/
theorem omtf_c5_Draco_canonical (Om : ℝ) (h1 : (16367 / 2500000 : ℝ) ≤ Om) (h2 : Om ≤ (65469 / 10000000 : ℝ)) :
    (114569 / 1250000 : ℝ) ≤ Om * (14 : ℝ) ∧ Om * (14 : ℝ) ≤ (458283 / 5000000 : ℝ) ∧ Om * (14 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- Draco canonical at 257 pc: Omega in [0.0065468, 0.0065469] per t_M, plunge t_f (settle) = 26 t_M, so Omega t_f in [0.170217, 0.170219] and below 1/5 -/
theorem omtf_settle_Draco_canonical (Om : ℝ) (h1 : (16367 / 2500000 : ℝ) ≤ Om) (h2 : Om ≤ (65469 / 10000000 : ℝ)) :
    (212771 / 1250000 : ℝ) ≤ Om * (26 : ℝ) ∧ Om * (26 : ℝ) ≤ (851097 / 5000000 : ℝ) ∧ Om * (26 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- Draco canonical at 257 pc: r/R0 in [0.00313414, 0.00313415], so sqrt(r/R0) in [0.055983, 0.055984] (C1(d): no internal resonance at the physical rate) -/
theorem sqrt_rR0_Draco_canonical (x : ℝ) (h1 : (156707 / 50000000 : ℝ) ≤ x) (h2 : x ≤ (62683 / 20000000 : ℝ)) :
    (55983 / 1000000 : ℝ) ≤ Real.sqrt x ∧ Real.sqrt x ≤ (3499 / 62500 : ℝ) := by
  constructor
  · rw [Real.le_sqrt' (by norm_num)]; nlinarith [show (55983 / 1000000 : ℝ) ^ 2 ≤ (156707 / 50000000 : ℝ) by norm_num]
  · rw [Real.sqrt_le_left (by norm_num)]; nlinarith [show (62683 / 20000000 : ℝ) ≤ (3499 / 62500 : ℝ) ^ 2 by norm_num]

/-- WB alt at 10 kAU: Omega in [0.0028708, 0.0028709] per t_M, plunge t_f (c5) = 2 t_M, so Omega t_f in [0.0057416, 0.0057418] and below 1/5 -/
theorem omtf_c5_WB_alt (Om : ℝ) (h1 : (7177 / 2500000 : ℝ) ≤ Om) (h2 : Om ≤ (28709 / 10000000 : ℝ)) :
    (7177 / 1250000 : ℝ) ≤ Om * (2 : ℝ) ∧ Om * (2 : ℝ) ≤ (28709 / 5000000 : ℝ) ∧ Om * (2 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- WB alt at 10 kAU: Omega in [0.0028708, 0.0028709] per t_M, plunge t_f (settle) = 4 t_M, so Omega t_f in [0.0114832, 0.0114836] and below 1/5 -/
theorem omtf_settle_WB_alt (Om : ℝ) (h1 : (7177 / 2500000 : ℝ) ≤ Om) (h2 : Om ≤ (28709 / 10000000 : ℝ)) :
    (7177 / 625000 : ℝ) ≤ Om * (4 : ℝ) ∧ Om * (4 : ℝ) ≤ (28709 / 2500000 : ℝ) ∧ Om * (4 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- WB alt at 10 kAU: r/R0 in [5.91231e-06, 5.91232e-06], so sqrt(r/R0) in [0.002431, 0.002432] (C1(d): no internal resonance at the physical rate) -/
theorem sqrt_rR0_WB_alt (x : ℝ) (h1 : (591231 / 100000000000 : ℝ) ≤ x) (h2 : x ≤ (4619 / 781250000 : ℝ)) :
    (2431 / 1000000 : ℝ) ≤ Real.sqrt x ∧ Real.sqrt x ≤ (38 / 15625 : ℝ) := by
  constructor
  · rw [Real.le_sqrt' (by norm_num)]; nlinarith [show (2431 / 1000000 : ℝ) ^ 2 ≤ (591231 / 100000000000 : ℝ) by norm_num]
  · rw [Real.sqrt_le_left (by norm_num)]; nlinarith [show (4619 / 781250000 : ℝ) ≤ (38 / 15625 : ℝ) ^ 2 by norm_num]

/-- Pal4 alt at 15.9 pc: Omega in [0.0018718, 0.0018719] per t_M, plunge t_f (c5) = 12 t_M, so Omega t_f in [0.0224616, 0.0224628] and below 1/5 -/
theorem omtf_c5_Pal4_alt (Om : ℝ) (h1 : (9359 / 5000000 : ℝ) ≤ Om) (h2 : Om ≤ (18719 / 10000000 : ℝ)) :
    (28077 / 1250000 : ℝ) ≤ Om * (12 : ℝ) ∧ Om * (12 : ℝ) ≤ (56157 / 2500000 : ℝ) ∧ Om * (12 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- Pal4 alt at 15.9 pc: Omega in [0.0018718, 0.0018719] per t_M, plunge t_f (settle) = 20 t_M, so Omega t_f in [0.037436, 0.037438] and below 1/5 -/
theorem omtf_settle_Pal4_alt (Om : ℝ) (h1 : (9359 / 5000000 : ℝ) ≤ Om) (h2 : Om ≤ (18719 / 10000000 : ℝ)) :
    (9359 / 250000 : ℝ) ≤ Om * (20 : ℝ) ∧ Om * (20 : ℝ) ≤ (18719 / 500000 : ℝ) ∧ Om * (20 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- Pal4 alt at 15.9 pc: r/R0 in [0.000152737, 0.000152738], so sqrt(r/R0) in [0.012358, 0.012359] (C1(d): no internal resonance at the physical rate) -/
theorem sqrt_rR0_Pal4_alt (x : ℝ) (h1 : (152737 / 1000000000 : ℝ) ≤ x) (h2 : x ≤ (76369 / 500000000 : ℝ)) :
    (6179 / 500000 : ℝ) ≤ Real.sqrt x ∧ Real.sqrt x ≤ (12359 / 1000000 : ℝ) := by
  constructor
  · rw [Real.le_sqrt' (by norm_num)]; nlinarith [show (6179 / 500000 : ℝ) ^ 2 ≤ (152737 / 1000000000 : ℝ) by norm_num]
  · rw [Real.sqrt_le_left (by norm_num)]; nlinarith [show (76369 / 500000000 : ℝ) ≤ (12359 / 1000000 : ℝ) ^ 2 by norm_num]

/-- Pal3 alt at 20.2 pc: Omega in [0.0020762, 0.0020763] per t_M, plunge t_f (c5) = 12 t_M, so Omega t_f in [0.0249144, 0.0249156] and below 1/5 -/
theorem omtf_c5_Pal3_alt (Om : ℝ) (h1 : (10381 / 5000000 : ℝ) ≤ Om) (h2 : Om ≤ (20763 / 10000000 : ℝ)) :
    (31143 / 1250000 : ℝ) ≤ Om * (12 : ℝ) ∧ Om * (12 : ℝ) ≤ (62289 / 2500000 : ℝ) ∧ Om * (12 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- Pal3 alt at 20.2 pc: Omega in [0.0020762, 0.0020763] per t_M, plunge t_f (settle) = 22 t_M, so Omega t_f in [0.0456764, 0.0456786] and below 1/5 -/
theorem omtf_settle_Pal3_alt (Om : ℝ) (h1 : (10381 / 5000000 : ℝ) ≤ Om) (h2 : Om ≤ (20763 / 10000000 : ℝ)) :
    (114191 / 2500000 : ℝ) ≤ Om * (22 : ℝ) ∧ Om * (22 : ℝ) ≤ (228393 / 5000000 : ℝ) ∧ Om * (22 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- Pal3 alt at 20.2 pc: r/R0 in [0.000205702, 0.000205703], so sqrt(r/R0) in [0.014342, 0.014343] (C1(d): no internal resonance at the physical rate) -/
theorem sqrt_rR0_Pal3_alt (x : ℝ) (h1 : (102851 / 500000000 : ℝ) ≤ x) (h2 : x ≤ (205703 / 1000000000 : ℝ)) :
    (7171 / 500000 : ℝ) ≤ Real.sqrt x ∧ Real.sqrt x ≤ (14343 / 1000000 : ℝ) := by
  constructor
  · rw [Real.le_sqrt' (by norm_num)]; nlinarith [show (7171 / 500000 : ℝ) ^ 2 ≤ (102851 / 500000000 : ℝ) by norm_num]
  · rw [Real.sqrt_le_left (by norm_num)]; nlinarith [show (205703 / 1000000000 : ℝ) ≤ (14343 / 1000000 : ℝ) ^ 2 by norm_num]

/-- Draco alt at 257 pc: Omega in [0.0059404, 0.0059405] per t_M, plunge t_f (c5) = 16 t_M, so Omega t_f in [0.0950464, 0.095048] and below 1/5 -/
theorem omtf_c5_Draco_alt (Om : ℝ) (h1 : (14851 / 2500000 : ℝ) ≤ Om) (h2 : Om ≤ (11881 / 2000000 : ℝ)) :
    (14851 / 156250 : ℝ) ≤ Om * (16 : ℝ) ∧ Om * (16 : ℝ) ≤ (11881 / 125000 : ℝ) ∧ Om * (16 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- Draco alt at 257 pc: Omega in [0.0059404, 0.0059405] per t_M, plunge t_f (settle) = 28 t_M, so Omega t_f in [0.166331, 0.166334] and below 1/5 -/
theorem omtf_settle_Draco_alt (Om : ℝ) (h1 : (14851 / 2500000 : ℝ) ≤ Om) (h2 : Om ≤ (11881 / 2000000 : ℝ)) :
    (103957 / 625000 : ℝ) ≤ Om * (28 : ℝ) ∧ Om * (28 : ℝ) ≤ (83167 / 500000 : ℝ) ∧ Om * (28 : ℝ) < 1 / 5 := by
  refine ⟨by nlinarith, by nlinarith, by nlinarith⟩

/-- Draco alt at 257 pc: r/R0 in [0.00313414, 0.00313415], so sqrt(r/R0) in [0.055983, 0.055984] (C1(d): no internal resonance at the physical rate) -/
theorem sqrt_rR0_Draco_alt (x : ℝ) (h1 : (156707 / 50000000 : ℝ) ≤ x) (h2 : x ≤ (62683 / 20000000 : ℝ)) :
    (55983 / 1000000 : ℝ) ≤ Real.sqrt x ∧ Real.sqrt x ≤ (3499 / 62500 : ℝ) := by
  constructor
  · rw [Real.le_sqrt' (by norm_num)]; nlinarith [show (55983 / 1000000 : ℝ) ^ 2 ≤ (156707 / 50000000 : ℝ) by norm_num]
  · rw [Real.sqrt_le_left (by norm_num)]; nlinarith [show (62683 / 20000000 : ℝ) ≤ (3499 / 62500 : ℝ) ^ 2 by norm_num]

-- END GENERATED

end MBF7

#print axioms MBF7.circ_push_radius
#print axioms MBF7.s2_hasDerivAt
#print axioms MBF7.s2_deriv_nonneg
#print axioms MBF7.s2_monotoneOn
#print axioms MBF7.s2_pos
#print axioms MBF7.omtf_settle_Draco_canonical
#print axioms MBF7.sqrt_rR0_Draco_canonical
