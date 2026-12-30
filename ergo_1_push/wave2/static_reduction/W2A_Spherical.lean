import W2A_Algebra

/-!
# W2A — spherical reduction of the record's field equation, and the non-spherical boundary
-/

namespace W2A

open Real Filter Topology

noncomputable section

/-- `r^2` times the difference between the push flux `mu(g/a0) g` and the
Newtonian pull `g_N`. -/
def fluxDiff (p : Params) (g gN : ℝ → ℝ) : ℝ → ℝ :=
  fun r => r ^ 2 * (mu p.eps (g r / p.a0) * g r - gN r)

/-- SPHERICAL REDUCTION. If the radial flux difference has zero derivative off the
origin, is continuous up to the origin, and vanishes there (no point flux at the
centre), then it vanishes identically: `mu(g/a0) g = g_N` pointwise. This is the
exact sense in which the record's nonlocal equation reduces to the algebraic
relation in spherical symmetry. -/
theorem spherical_reduction (p : Params) {g gN : ℝ → ℝ}
    (hcont : ∀ R : ℝ, 0 < R → ContinuousOn (fluxDiff p g gN) (Set.Icc 0 R))
    (h0 : fluxDiff p g gN 0 = 0)
    (hdiff : ∀ r : ℝ, 0 < r → DifferentiableAt ℝ (fluxDiff p g gN) r)
    (hderiv : ∀ r : ℝ, 0 < r → deriv (fluxDiff p g gN) r = 0) :
    ∀ r : ℝ, 0 < r → mu p.eps (g r / p.a0) * g r = gN r := by
  intro r hr
  have hdiffOn : DifferentiableOn ℝ (fluxDiff p g gN) (Set.Ioi (0 : ℝ)) :=
    fun x hx => (hdiff x hx).differentiableWithinAt
  have hzeroOn : Set.EqOn (deriv (fluxDiff p g gN)) 0 (Set.Ioi (0 : ℝ)) :=
    fun x hx => hderiv x hx
  have hconstOn : ∀ x ∈ Set.Ioi (0 : ℝ),
      fluxDiff p g gN x = fluxDiff p g gN (r / 2) :=
    fun x hx => isOpen_Ioi.is_const_of_deriv_eq_zero (x := x) (y := r / 2)
      isPreconnected_Ioi hdiffOn hzeroOn hx (by simp only [Set.mem_Ioi]; linarith)
  have hmem : Set.Icc (0 : ℝ) r ∈ 𝓝[Set.Ioi 0] 0 := by
    rw [mem_nhdsWithin_iff_exists_mem_nhds_inter]
    refine ⟨Set.Iio r, isOpen_Iio.mem_nhds hr, ?_⟩
    intro x hx
    exact ⟨le_of_lt hx.2, le_of_lt hx.1⟩
  have htend0 : Tendsto (fluxDiff p g gN) (𝓝[Set.Ioi 0] 0) (𝓝 (fluxDiff p g gN 0)) :=
    ((hcont r hr) 0 ⟨le_refl 0, hr.le⟩).mono_of_mem_nhdsWithin hmem
  have heq : (fluxDiff p g gN) =ᶠ[𝓝[Set.Ioi 0] 0] (fun _ => fluxDiff p g gN (r / 2)) := by
    filter_upwards [self_mem_nhdsWithin] with x hx
    exact hconstOn x hx
  have htendc : Tendsto (fluxDiff p g gN) (𝓝[Set.Ioi 0] 0) (𝓝 (fluxDiff p g gN (r / 2))) :=
    tendsto_const_nhds.congr' heq.symm
  have huniq : fluxDiff p g gN 0 = fluxDiff p g gN (r / 2) := tendsto_nhds_unique htend0 htendc
  have hfr : fluxDiff p g gN r = 0 := by
    rw [hconstOn r hr, ← huniq]; exact h0
  have hr2 : r ^ 2 ≠ 0 := pow_ne_zero 2 hr.ne'
  have hz : r ^ 2 * (mu p.eps (g r / p.a0) * g r - gN r) = 0 := hfr
  rcases mul_eq_zero.mp hz with h | h
  · exact absurd h hr2
  · linarith

/-- In spherical symmetry, once the flux identity holds, the outer-branch law holds
wherever `g >= 0`. -/
theorem outerLaw_of_spherical (p : Params) {g gN : ℝ → ℝ}
    (h : ∀ r : ℝ, 0 < r → mu p.eps (g r / p.a0) * g r = gN r)
    (hg : ∀ r : ℝ, 0 < r → 0 ≤ g r) (r : ℝ) (hr : 0 < r) :
    outerLaw p.a0 p.eps (gN r) (g r) := by
  have h1 := h r hr
  have h2 := mu_flux_eq p (hg r hr)
  unfold outerLaw
  rw [← h1, h2]

/-! ## The non-spherical boundary: an exact counterexample

On `R^2 \ {0}` take the vortex Newtonian field
`g_N = (-y, x)/s`, `s = sqrt(x^2 + y^2)`, with `|g_N| = 1`, and the field
`g = 2 g_N`, with `|g| = 2`. With `a0 = 994/503` and `eps = 3/1000` (the record's eps)
one has `mu(|g|/a0) = 1/2`, so `mu(|g|/a0) g = g_N` exactly: the pointwise algebraic
prescription is met. Both fields are divergence-free (vacuum). But `g` has nonzero
curl (`2/5` at `(3,4)`), so it is not a gradient field: it is not the static field
`g = -grad Phi` of the record's AQUAL equation. -/

def vN1 (x y : ℝ) : ℝ := -y / Real.sqrt (x ^ 2 + y ^ 2)
def vN2 (x y : ℝ) : ℝ := x / Real.sqrt (x ^ 2 + y ^ 2)
def v1 (x y : ℝ) : ℝ := 2 * vN1 x y
def v2 (x y : ℝ) : ℝ := 2 * vN2 x y

lemma vortex_norm {x y : ℝ} (h : x ^ 2 + y ^ 2 ≠ 0) :
    Real.sqrt (v1 x y ^ 2 + v2 x y ^ 2) = 2 := by
  have hpos : 0 < x ^ 2 + y ^ 2 := by positivity
  have hs : Real.sqrt (x ^ 2 + y ^ 2) ≠ 0 := (Real.sqrt_pos.mpr hpos).ne'
  have hsq : Real.sqrt (x ^ 2 + y ^ 2) ^ 2 = x ^ 2 + y ^ 2 := Real.sq_sqrt hpos.le
  have hval : v1 x y ^ 2 + v2 x y ^ 2 = 4 := by
    unfold v1 v2 vN1 vN2
    field_simp [hs]
    nlinarith [hsq]
  rw [hval]
  norm_num

lemma vortex_mu {x y : ℝ} (h : x ^ 2 + y ^ 2 ≠ 0) :
    mu (3 / 1000) (Real.sqrt (v1 x y ^ 2 + v2 x y ^ 2) / (994 / 503)) * v1 x y = vN1 x y ∧
    mu (3 / 1000) (Real.sqrt (v1 x y ^ 2 + v2 x y ^ 2) / (994 / 503)) * v2 x y = vN2 x y := by
  have hnorm := vortex_norm h
  have hmu : mu (3 / 1000) (Real.sqrt (v1 x y ^ 2 + v2 x y ^ 2) / (994 / 503)) = 1 / 2 := by
    rw [hnorm]
    unfold mu
    norm_num
  rw [hmu]
  constructor
  · unfold v1; ring
  · unfold v2; ring

/-! ### Two exact derivative computations on the vortex at `(3, 4)` -/

lemma hasDerivAt_lin_div_sqrt (c k t0 : ℝ) (hk : 0 < t0 ^ 2 + k) :
    HasDerivAt (fun t : ℝ => c * t / Real.sqrt (t ^ 2 + k))
      (c / Real.sqrt (t0 ^ 2 + k)
        - c * t0 ^ 2 / ((t0 ^ 2 + k) * Real.sqrt (t0 ^ 2 + k))) t0 := by
  have hpos : 0 < Real.sqrt (t0 ^ 2 + k) := Real.sqrt_pos.mpr hk
  have hs : Real.sqrt (t0 ^ 2 + k) ≠ 0 := hpos.ne'
  have hsq : Real.sqrt (t0 ^ 2 + k) ^ 2 = t0 ^ 2 + k := Real.sq_sqrt hk.le
  have h1 : HasDerivAt (fun t : ℝ => t ^ 2 + k) (2 * t0) t0 := by
    simpa using ((hasDerivAt_id t0).pow 2).add_const k
  have h2 : HasDerivAt (fun t : ℝ => Real.sqrt (t ^ 2 + k))
      (t0 / Real.sqrt (t0 ^ 2 + k)) t0 := by
    have h := h1.sqrt hk.ne'
    have hval : (2 * t0) / (2 * Real.sqrt (t0 ^ 2 + k))
        = t0 / Real.sqrt (t0 ^ 2 + k) := by
      field_simp
    rw [hval] at h
    exact h
  have hnum : HasDerivAt (fun t : ℝ => c * t) c t0 := by
    simpa using (hasDerivAt_id t0).const_mul c
  have h := hnum.div h2 hs
  have hval : (c * Real.sqrt (t0 ^ 2 + k)
        - c * t0 * (t0 / Real.sqrt (t0 ^ 2 + k))) / Real.sqrt (t0 ^ 2 + k) ^ 2
      = c / Real.sqrt (t0 ^ 2 + k)
        - c * t0 ^ 2 / ((t0 ^ 2 + k) * Real.sqrt (t0 ^ 2 + k)) := by
    field_simp [hs]
    rw [hsq]
  rw [hval] at h
  exact h

lemma hasDerivAt_const_div_sqrt (c k t0 : ℝ) (hk : 0 < t0 ^ 2 + k) :
    HasDerivAt (fun t : ℝ => c / Real.sqrt (t ^ 2 + k))
      (-(c * t0) / ((t0 ^ 2 + k) * Real.sqrt (t0 ^ 2 + k))) t0 := by
  have hpos : 0 < Real.sqrt (t0 ^ 2 + k) := Real.sqrt_pos.mpr hk
  have hs : Real.sqrt (t0 ^ 2 + k) ≠ 0 := hpos.ne'
  have hsq : Real.sqrt (t0 ^ 2 + k) ^ 2 = t0 ^ 2 + k := Real.sq_sqrt hk.le
  have h1 : HasDerivAt (fun t : ℝ => t ^ 2 + k) (2 * t0) t0 := by
    simpa using ((hasDerivAt_id t0).pow 2).add_const k
  have h2 : HasDerivAt (fun t : ℝ => Real.sqrt (t ^ 2 + k))
      (t0 / Real.sqrt (t0 ^ 2 + k)) t0 := by
    have h := h1.sqrt hk.ne'
    have hval : (2 * t0) / (2 * Real.sqrt (t0 ^ 2 + k))
        = t0 / Real.sqrt (t0 ^ 2 + k) := by
      field_simp
    rw [hval] at h
    exact h
  have h := (hasDerivAt_const t0 c).div h2 hs
  have hval : (0 * Real.sqrt (t0 ^ 2 + k)
        - c * (t0 / Real.sqrt (t0 ^ 2 + k))) / Real.sqrt (t0 ^ 2 + k) ^ 2
      = -(c * t0) / ((t0 ^ 2 + k) * Real.sqrt (t0 ^ 2 + k)) := by
    field_simp [hs]
    rw [hsq]
    ring
  rw [hval] at h
  exact h

/-- the curl-type combination `d/dx g_2(.,4) - d/dy g_1(3,.)` equals `2/5` -/
lemma vortex_curl :
    deriv (fun x : ℝ => 2 * x / Real.sqrt (x ^ 2 + 16)) 3
      - deriv (fun y : ℝ => -2 * y / Real.sqrt (y ^ 2 + 9)) 4 = 2 / 5 := by
  have hA := hasDerivAt_lin_div_sqrt 2 16 3 (by norm_num)
  have hB := hasDerivAt_lin_div_sqrt (-2) 9 4 (by norm_num)
  rw [hA.deriv, hB.deriv]
  have h25 : Real.sqrt (3 ^ 2 + 16) = 5 := by
    rw [show (3 : ℝ) ^ 2 + 16 = (5 : ℝ) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  have h25' : Real.sqrt (4 ^ 2 + 9) = 5 := by
    rw [show (4 : ℝ) ^ 2 + 9 = (5 : ℝ) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  rw [h25, h25']
  norm_num

lemma vortex_not_curl_free :
    deriv (fun x : ℝ => 2 * x / Real.sqrt (x ^ 2 + 16)) 3
      - deriv (fun y : ℝ => -2 * y / Real.sqrt (y ^ 2 + 9)) 4 ≠ 0 := by
  rw [vortex_curl]
  norm_num

/-- the divergence-type combination `d/dx gN_1(.,4) + d/dy gN_2(3,.)` is `0`: vacuum -/
lemma vortex_div :
    deriv (fun x : ℝ => -4 / Real.sqrt (x ^ 2 + 16)) 3
      + deriv (fun y : ℝ => 3 / Real.sqrt (y ^ 2 + 9)) 4 = 0 := by
  have hA := hasDerivAt_const_div_sqrt (-4) 16 3 (by norm_num)
  have hB := hasDerivAt_const_div_sqrt 3 9 4 (by norm_num)
  rw [hA.deriv, hB.deriv]
  have h25 : Real.sqrt (3 ^ 2 + 16) = 5 := by
    rw [show (3 : ℝ) ^ 2 + 16 = (5 : ℝ) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  have h25' : Real.sqrt (4 ^ 2 + 9) = 5 := by
    rw [show (4 : ℝ) ^ 2 + 9 = (5 : ℝ) ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
  rw [h25, h25']
  norm_num

end

end W2A
