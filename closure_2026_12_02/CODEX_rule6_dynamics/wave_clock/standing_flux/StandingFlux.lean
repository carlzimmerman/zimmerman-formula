import Mathlib

namespace StandingFlux

/-! Source: RESULT.md, “The first smooth switch” and “Native circular-speed test”.
The local trace data below use geometric units, K = 4πG, x = A/a₀, t = B r,
Ap = A'/B, and qi = Q·𝒦'(Q). A smooth aligned-to-tilted transition on the
inactive branch, or the smooth-blend zero-divergence endpoint, motivates the
stated inputs (QX17 E2–E4, QX17D R2). Their derivation from the action, the
regular-center existence theorem and the finite galaxy sample are separate.
The analytic proof uses mathlib's Real.hasDerivAt_log and the real mean value
theorem strictMonoOn_of_deriv_pos. -/

/-- Reduced radial inputs at a regular standing interface. The divergence
field uses P=A/(K(1+x)) and its first derivative on the aligned trace. -/
structure Trace where
  (K a0 t A Ap x w qi Pi W d pd e pr pt Sb L : ℝ)
  hK : 0 < K
  ha : 0 < a0
  ht : 0 < t
  hx : 0 < x
  acceleration : A = a0*x
  circular : w = t*A
  timelike : w < 1
  divergence : Ap + (2*A/t)*(1+x) = K*Pi*(1+x)^2
  flux : qi/2 + K*Pi = 0
  energy : e = W - pd
  radial : pr = -e
  tangential : pt = d - e
  potential : K*W = a0^2*(Real.log (1+x) - x/(1+x))
  force : K*d = a0^2*x^2/(1+x)
  lapse : Ap + 2*A/t + A^2 = K*(Sb+e+pr+2*pt) - L

noncomputable def metricTerm (a x w : ℝ) : ℝ :=
  a^2*(2*x^3/w - x^2 + 2*(x-Real.log (1+x)))

private noncomputable def remainder (x : ℝ) : ℝ :=
  2*x^3/3 - x^2 + 2*x - 2*Real.log (1+x)

private theorem remainder_derivative (x : ℝ) (hx : 0 ≤ x) :
    HasDerivAt remainder (2*x^3/(1+x)) x := by
  have hx1 : 0 < 1+x := by linarith
  have hl := (Real.hasDerivAt_log hx1.ne').comp x
    ((hasDerivAt_id x).const_add (1 : ℝ))
  have h := (((((hasDerivAt_pow 3 x).const_mul 2).div_const 3).sub
    (hasDerivAt_pow 2 x)).add ((hasDerivAt_id x).const_mul 2)).sub (hl.const_mul 2)
  apply h.congr_deriv
  field_simp
  ring

/-- The strict cubic logarithm bound for every positive, including
arbitrarily small, acceleration. -/
theorem cubic_log_bound (x : ℝ) (hx : 0 < x) :
    0 < 2*x^3/3 - x^2 + 2*x - 2*Real.log (1+x) := by
  have hm : StrictMonoOn remainder (Set.Ici 0) := by
    apply strictMonoOn_of_deriv_pos (convex_Ici 0)
    · intro t ht
      exact (remainder_derivative t ht).continuousAt.continuousWithinAt
    · intro t ht
      rw [interior_Ici] at ht
      have hp : 0 < t := ht
      rw [(remainder_derivative t hp.le).deriv]
      positivity
  have h := hm (show (0:ℝ) ∈ Set.Ici 0 by simp) hx.le hx
  simpa [remainder] using h

/-- Use both explicit native Legendre shapes. -/
theorem force_minus_potential (s : Trace) :
    s.K*(s.d-s.W) = s.a0^2*(s.x-Real.log (1+s.x)) := by
  have hden : 0 < 1+s.x := by linarith [s.hx]
  rw [mul_sub, s.force, s.potential]
  field_simp
  ring

/-- Eliminate the proper radial acceleration derivative from flux, divergence,
principal stresses and the lapse Einstein equation. -/
theorem interface_identity (s : Trace) :
    s.L = s.K*s.Sb + 2*s.K*s.pd + s.qi/2*(1+s.x)^2 +
      metricTerm s.a0 s.x s.w := by
  have hg : s.a0^2*(2*s.x^3/s.w) = 2*s.A/s.t*s.x := by
    rw [s.circular, s.acceleration]
    field_simp [s.ht.ne', s.ha.ne', s.hx.ne']
  have hs := s.lapse
  rw [s.radial,s.tangential,s.energy] at hs
  have hdiv := s.divergence
  have hpi : s.K*s.Pi = -(s.qi/2) := by linarith [s.flux]
  rw [hpi] at hdiv
  have hsq : s.A^2 = s.a0^2*s.x^2 := by rw [s.acceleration, mul_pow]
  unfold metricTerm
  linear_combination hs - hdiv + 2*force_minus_potential s - hg - hsq

/-- The geometric contribution strictly exceeds its cubic floor. The floor
is positive for a subluminal circular orbit, independently of B and r. -/
theorem metric_floor (a x w : ℝ) (ha : 0 < a) (hx : 0 < x)
    (hw : 0 < w) (htimelike : w < 1) :
    0 < 2*a^2*x^3*(1/w-1/3) ∧ 2*a^2*x^3*(1/w-1/3) < metricTerm a x w := by
  constructor
  · have hinv : 1 < 1/w := (lt_div_iff₀ hw).2 (by linarith)
    have hdiff : 0 < 1/w-1/3 := by linarith
    positivity
  · have h := mul_pos (sq_pos_of_pos ha) (cubic_log_bound x hx)
    have hid : metricTerm a x w - 2*a^2*x^3*(1/w-1/3) =
        a^2*(2*x^3/3-x^2+2*x-2*Real.log (1+x)) := by unfold metricTerm; ring
    rw [← hid] at h
    exact sub_pos.mp h

/-- Strict bound on the ordinary active gravitational density. The sign
required of qi is that of the kinetic sector, independently of total charge. -/
theorem ordinary_trace_ceiling (s : Trace) (hp : 0 ≤ s.pd) (hi : 0 ≤ s.qi) :
    s.K*s.Sb < s.L := by
  have hw : 0 < s.w := by rw [s.circular, s.acceleration]; exact mul_pos s.ht (mul_pos s.ha s.hx)
  obtain ⟨hp1,hp2⟩ := metric_floor _ _ _ s.ha s.hx hw s.timelike
  have hpd : 0 ≤ 2*s.K*s.pd := by have := s.hK; positivity
  have hqi : 0 ≤ s.qi/2*(1+s.x)^2 := by positivity
  linarith only [hp1.trans hp2, hpd, hqi, interface_identity s]

/-- In particular zero Λ with nonnegative ordinary active density is
incompatible with a positive-acceleration timelike circular orbit at the switch. -/
theorem zero_lambda_excluded (s : Trace) (hp : 0 ≤ s.pd) (hi : 0 ≤ s.qi)
    (hb : 0 ≤ s.Sb) (hz : s.L = 0) : False := by
  have hg := mul_nonneg s.hK.le hb
  linarith only [ordinary_trace_ceiling s hp hi, hg, hz]

/-- With nonnegative ordinary active density, the measurable speed alone
sets a strict lower bound on the radial metric, with no curvature expansion. -/
theorem radial_metric_floor (s : Trace) (B r : ℝ) (hB : 0 < B) (hr : 0 < r)
    (ht : s.t = B*r) (hp : 0 ≤ s.pd) (hi : 0 ≤ s.qi) (hb : 0 ≤ s.Sb) :
    2*s.w^2*(1-s.w/3)/(s.a0*r^3*s.L) < B^3 := by
  have ha := s.ha
  have hw : 0 < s.w := by rw [s.circular,s.acceleration]; exact mul_pos s.ht (mul_pos ha s.hx)
  have hsb := mul_nonneg s.hK.le hb
  have hL := hsb.trans_lt (ordinary_trace_ceiling s hp hi)
  have hpd : 0 ≤ 2*s.K*s.pd := by have := s.hK; positivity
  have hqi : 0 ≤ s.qi/2*(1+s.x)^2 := by positivity
  have h := (metric_floor _ _ _ ha s.hx hw s.timelike).2
  have hLgt : 2*s.a0^2*s.x^3*(1/s.w-1/3) < s.L := by
    linarith only [h, interface_identity s, hpd, hqi, hsb]
  have hx : s.x = s.w/(s.a0*B*r) := by
    rw [s.circular, s.acceleration, ht]
    field_simp
  have hrep : 2*s.a0^2*s.x^3*(1/s.w-1/3) =
      (2*s.w^2*(1-s.w/3))/(s.a0*r^3*B^3) := by
    rw [hx]
    field_simp
  rw [hrep] at hLgt
  have hd : 0 < s.a0*r^3*B^3 := by positivity
  have he := (div_lt_iff₀ hd).mp hLgt
  apply (div_lt_iff₀ (show 0 < s.a0*r^3*s.L by positivity)).mpr
  linarith only [he]

/-- Local nonvacuity at the smooth zero-kinetic-charge endpoint. This is a
consistent interface jet, with no claim of extension to a global solution. -/
theorem admissible_jet : ∃ s : Trace, s.qi=0 ∧ s.pd=0 ∧ s.Sb=0 := by
  let s : Trace := {
    K := 1, a0 := 1, t := 1/2, A := 1, Ap := -8, x := 1, w := 1/2,
    qi := 0, Pi := 0, W := Real.log 2-1/2, d := 1/2, pd := 0,
    e := Real.log 2-1/2, pr := -(Real.log 2-1/2), pt := 1-Real.log 2,
    Sb := 0, L := 5-2*Real.log 2,
    hK := by norm_num, ha := by norm_num, ht := by norm_num, hx := by norm_num,
    acceleration := by norm_num, circular := by norm_num, timelike := by norm_num,
    divergence := by norm_num, flux := by norm_num, energy := by ring, radial := rfl,
    tangential := by ring, potential := by norm_num, force := by norm_num, lapse := by ring }
  exact ⟨s,rfl,rfl,rfl⟩

#print axioms cubic_log_bound
#print axioms force_minus_potential
#print axioms interface_identity
#print axioms metric_floor
#print axioms ordinary_trace_ceiling
#print axioms zero_lambda_excluded
#print axioms radial_metric_floor
#print axioms admissible_jet

end StandingFlux
