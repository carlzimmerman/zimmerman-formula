import Unheld
import Bridge
import Mathlib.Analysis.Calculus.ContDiff.Deriv
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum

/-!
# QW5_Premises — the reverse direction: solution -> H1-H6 premises

Lane QW5_MOVING_BRIDGE (qwen_4_push wave 2026-12-12), WAVE5.md CLOSURE step 4, re-aimed:
astra_63_push/Bridge.lean (commit a1c1173e52) already proves H1-H6 -> Unheld.snapshot ->
f >= 99/100. This module attacks the OTHER direction: which of the frozen H1-H6 premises are
consequences of the moving spherical P != 0 slice of the QW4_MOVING_ACTION sector, which are
class regularity, which are free data, and which need the one named obligation (the moving
P-elimination, QW4_MOVING_ACTION REPORT section 7 item 2).

The frozen slice images (astra_63_push/THEORY.md, equations in the "The calculation" block):

  (T1) p = (Q - C)/(local radius)^2, |p| < 1          -- signed law, LOCAL radius r = R u
  (T2) S_s = -R (a_c + g) = -R a0 p/(1-|p|) = R (K/mu^2) rho_s   -- force law + rho lock (B3)
  (T3) C_s = -4 pi R^3 u^2 rho / M                     -- charge definition C_r = 4 pi r^2 rho/M
  (T4) K = 4 pi G, b = mu R, x^2 = R^2 a0/(G M), u = 1 - s, r = R u

H2 normalization (frozen correction): (T1) with the fixed outer x = R/r_M reads
p x^2 u^2 = Q - C (Astra's slice form, already used by Astra63.Moving hP). The frozen H2 as
printed, p x^2 = Q - C, is its u = 1 (s = 0) instance. Both coincide at s = 0 exactly; together
in the interior away from s = 0 they force p = 0 (h2_exclusive below). This module never
combines them away from s = 0.

Information only; adopts nothing; changes no gate word.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled.
-/

open Set
namespace QW5

noncomputable section

abbrev I : Set ℝ := Icc 0 (1 / 25)

/-- (T3) in functional form: the s-derivative of the enclosed carrier. -/
def chargeRate (M R : ℝ) (rho : ℝ → ℝ) : ℝ → ℝ :=
  fun t => -(4 * Real.pi * R ^ 3 * (1 - t) ^ 2 * rho t) / M

/-- Derivative of the charge rate: the second s-derivative of C is fixed by rho and rho'. -/
theorem hasDerivAt_chargeRate {M R : ℝ} {rho rho' : ℝ → ℝ} {s : ℝ}
    (hrho : HasDerivAt rho (rho' s) s) :
    HasDerivAt (chargeRate M R rho)
      (8 * Real.pi * R ^ 3 * (1 - s) * rho s / M - 4 * Real.pi * R ^ 3 * (1 - s) ^ 2 * rho' s / M) s := by
  have d1 : HasDerivAt (fun t : ℝ => (1 - t) ^ 2) (-2 * (1 - s)) s := by
    refine (((hasDerivAt_id' s).const_sub 1).pow 2).congr_deriv ?_
    norm_num
  have d2 : HasDerivAt (fun t : ℝ => (1 - t) ^ 2 * rho t)
      ((-2 * (1 - s)) * rho s + (1 - s) ^ 2 * rho' s) s := d1.mul hrho
  have d3 : HasDerivAt (fun y : ℝ => (-(4 * Real.pi * R ^ 3) / M) * ((1 - y) ^ 2 * rho y))
      ((-(4 * Real.pi * R ^ 3) / M) * ((-2 * (1 - s)) * rho s + (1 - s) ^ 2 * rho' s)) s :=
    d2.const_mul (-(4 * Real.pi * R ^ 3) / M)
  have hfun : chargeRate M R rho =
      fun y : ℝ => (-(4 * Real.pi * R ^ 3) / M) * ((1 - y) ^ 2 * rho y) := by
    funext y
    unfold chargeRate
    ring
  rw [hfun]
  exact d3.congr_deriv (by ring)

/-- **H3 is DERIVED-SLICE.** The s-form radial equation of the frozen family follows from the
charge definition (T3), the rho-lock + signed force law (T2), the physical signed law (T1 in
Astra's normalization, `hsigned`), the subcap `|p| < 1`, and the chart constants (T4).
The two Slice inputs that are NOT consequences of T3/T4 -- the force law and the signed law --
are exactly the named P-elimination obligation; they enter here as hypotheses `hforce`,
`hsigned` and nowhere else. -/
theorem h3_sform {K G a0 M R mu b x J : ℝ} {C Q p rho rho' : ℝ → ℝ} {s : ℝ}
    (hM : M ≠ 0) (hG : G ≠ 0)
    (hK : K = 4 * Real.pi * G) (hb : b = mu * R) (hx2 : x ^ 2 = R ^ 2 * a0 / (G * M))
    (hcharge : deriv C = chargeRate M R rho)
    (hrho : ∀ t, HasDerivAt rho (rho' t) t)
    (hforce : ∀ t ∈ I, rho' t = (mu ^ 2 * R * a0 / K) * (p t / (1 - |p t|)))
    (hsigned : ∀ t ∈ I, Q t - C t = p t * x ^ 2 * (1 - t) ^ 2)
    (hcap : ∀ s ∈ I, |p s| < 1)
    (hs : s ∈ I) :
    deriv (deriv C) s + 2 * deriv C s / (1 - s) = -b ^ 2 * (Q s - C s) / (1 - |p s|) + J := by
  have hu : 1 - s ≠ 0 := by linarith [hs.2]
  have h1 : deriv C s = -(4 * Real.pi * R ^ 3 * (1 - s) ^ 2 * rho s) / M := by
    rw [hcharge]; rfl
  have h2 : deriv (deriv C) s =
      8 * Real.pi * R ^ 3 * (1 - s) * rho s / M - 4 * Real.pi * R ^ 3 * (1 - s) ^ 2 * rho' s / M := by
    rw [hcharge]
    exact (hasDerivAt_chargeRate (hrho s)).deriv
  have hden : (1 : ℝ) - |p s| ≠ 0 := by
    have h := hcap s hs
    have hpos : 0 < 1 - |p s| := by linarith
    linarith
  rw [h2, h1, hforce s hs, hsigned s hs, hb, hK, hx2]
  field_simp
  ring

/-- **H4b is DERIVED-SLICE.** Nonnegative carrier density plus the charge definition make the
enclosed carrier nonincreasing in s (equivalently C_r >= 0). -/
theorem antitone_of_density {M R : ℝ} {C rho : ℝ → ℝ}
    (hM : 0 < M) (hR : 0 < R)
    (hcharge : deriv C = chargeRate M R rho)
    (hdens : ∀ t ∈ I, 0 ≤ rho t)
    (hcont : ContinuousOn C I)
    (hdiff : DifferentiableOn ℝ C (interior I)) :
    AntitoneOn C I := by
  have hderiv : ∀ t ∈ interior I, deriv C t ≤ 0 := by
    intro t ht
    have htI : t ∈ I := interior_subset ht
    rw [hcharge]
    unfold chargeRate
    have hpos : 0 ≤ 4 * Real.pi * R ^ 3 * (1 - t) ^ 2 * rho t / M := by
      have h1 : 0 ≤ (1 - t) ^ 2 := sq_nonneg _
      have h2 : 0 ≤ 4 * Real.pi * R ^ 3 := by positivity
      exact div_nonneg (mul_nonneg (mul_nonneg h2 h1) (hdens t htI)) hM.le
    have hneg : -(4 * Real.pi * R ^ 3 * (1 - t) ^ 2 * rho t) / M
        = -(4 * Real.pi * R ^ 3 * (1 - t) ^ 2 * rho t / M) := by ring
    rw [hneg]
    linarith
  have hmono : MonotoneOn (fun t => -C t) I := by
    refine monotoneOn_of_deriv_nonneg (convex_Icc _ _) hcont.neg hdiff.neg ?_
    intro t ht
    have := hderiv t ht
    simpa using this
  intro a ha b hb hab
  have := hmono ha hb hab
  simpa using this

/-- At s = 0 (u = 1) the physical interior law and the frozen H2 are the same instance. -/
theorem h2_edge {x : ℝ} {Q C p : ℝ → ℝ} (h : p 0 * x ^ 2 * (1 - 0) ^ 2 = Q 0 - C 0) :
    p 0 * x ^ 2 = Q 0 - C 0 := by
  simpa using h

/-- **The H2 correction.** The frozen interior identity (p x^2 = Q - C) and the physical one
(p x^2 u^2 = Q - C) cannot both hold at a point with s != 0 and x != 0: together they force
zero polarization. This is why the two normalizations are carried separately and never
combined away from the outer edge. -/
theorem h2_exclusive {x : ℝ} {Q C p : ℝ → ℝ} {s : ℝ}
    (hx : x ≠ 0) (hs : s ∈ I) (hne : s ≠ 0)
    (hfrozen : p s * x ^ 2 = Q s - C s)
    (hphysical : p s * x ^ 2 * (1 - s) ^ 2 = Q s - C s) :
    p s = 0 := by
  have hx2 : x ^ 2 ≠ 0 := pow_ne_zero 2 hx
  have hu2 : (1 - s) ^ 2 - 1 ≠ 0 := by
    have hs0 : 0 < s := lt_of_le_of_ne hs.1 (Ne.symm hne)
    have h1 : (1 - s) ^ 2 < 1 := by nlinarith [hs0, hs.2]
    intro hcon
    linarith
  have hzero : p s * (x ^ 2 * ((1 - s) ^ 2 - 1)) = 0 := by
    linear_combination hphysical - hfrozen
  rcases mul_eq_zero.mp hzero with h | h
  · exact h
  · exact absurd h (mul_ne_zero hx2 hu2)

/-- **The composed reverse chain.** From the moving-sector slice data -- the charge
definition (T3), rho and rho', density nonnegativity, the signed force law (T2) and the
physical signed law (T1 in Astra's normalization) [these two are the one named P-elimination
obligation], the H1 class regularity, and the free data (q, T, f, admissibility, numeric
bounds) -- the lane concludes f >= 99/100 through the record's Astra63.Bridge.spherical, which
is consumed exactly as handed off and not reproved. -/
theorem solution_to_infall {K G a0 M R mu b x T q f : ℝ}
    {C Q p rho rho' : ℝ → ℝ}
    (hM : 0 < M) (hR : 0 < R) (hG : G ≠ 0)
    (hK : K = 4 * Real.pi * G) (hb : b = mu * R) (hx2 : x ^ 2 = R ^ 2 * a0 / (G * M))
    (h2C : ∀ s ∈ I, ContDiffAt ℝ 2 C s)
    (hcharge : deriv C = chargeRate M R rho)
    (hrho : ∀ t, HasDerivAt rho (rho' t) t)
    (hforce : ∀ t ∈ I, rho' t = (mu ^ 2 * R * a0 / K) * (p t / (1 - |p t|)))
    (hsigned : ∀ s ∈ I, p s * x ^ 2 * (1 - s) ^ 2 = Q s - C s)
    (hcap : ∀ s ∈ I, |p s| < 1)
    (hdens : ∀ s ∈ I, 0 ≤ rho s)
    (hq : ∀ s ∈ I, q ≤ Q s) (hinner : 0 ≤ C (1 / 25))
    (hQ0 : Q 0 = T - 1) (hb200 : 200 ≤ b) (hx112 : 112 ≤ x) (hT119 : 119 ≤ T)
    (hq120 : q ≤ 120) (hgap : T - 1 - q ≤ 104 / 100)
    (h6 : (1 - f) * T * (1 - |p 0|) = p 0 * x ^ 2) :
    99 / 100 ≤ f := by
  have hcont : ContinuousOn C I := fun s hs => (h2C s hs).continuousAt.continuousWithinAt
  have hdiff : DifferentiableOn ℝ C (interior I) := fun s hs =>
    ((h2C s (interior_subset hs)).differentiableAt (by norm_num)).differentiableWithinAt
  have hmono : AntitoneOn C I :=
    antitone_of_density hM hR hcharge hdens hcont hdiff
  have h3 : ∀ s ∈ I, deriv (deriv C) s + 2 * deriv C s / (1 - s) =
      -b ^ 2 * (Q s - C s) / (1 - |p s|) :=
    fun s hs => h3_sform hM.ne' hG hK hb hx2 hcharge hrho hforce
      (fun t ht => (hsigned t ht).symm) hcap hs
  exact Astra63.Bridge.spherical h2C (fun s hs => ⟨hsigned s hs, hcap s hs⟩) h3
    ⟨hq, hmono, hinner⟩ ⟨hQ0, hb200, hx112, hT119, hq120, hgap⟩ h6

/-- Non-vacuity witness for the composed reverse chain. The constant model
C = Q = 118 (zero carrier density, zero polarization, f = 1) satisfies every hypothesis of
`solution_to_infall` with exact rational data b = 200, x = 112, q = 118, T = 119 and
G = 1/(4 pi), K = 1, a0 = 112^2/(4 pi), mu = 200, R = M = 1. It certifies only that the
premise set is satisfiable; the NONZERO-polarization instance is the bridge_examples family
(astra_63_push/bridge_examples.py, spherical branch), certified in exact rational arithmetic by
qw5_audit_bridge.py (qw5_bridge_exact.out), not in Lean. -/
theorem witness_solution_to_infall : (99 : ℝ) / 100 ≤ 1 := by
  have h := solution_to_infall (K := 1) (G := 1 / (4 * Real.pi)) (a0 := 12544 / (4 * Real.pi))
    (M := 1) (R := 1) (mu := 200) (b := 200) (x := 112) (T := 119) (q := 118) (f := 1)
    (C := fun _ => 118) (Q := fun _ => 118) (p := fun _ => 0)
    (rho := fun _ => 0) (rho' := fun _ => 0)
    (by norm_num) (by norm_num) (by positivity)
    (by field_simp) (by norm_num) (by field_simp; norm_num)
    (fun s _ => contDiffAt_const)
    (by funext t; simp [chargeRate])
    (fun t => hasDerivAt_const t 0)
    (fun t _ => by simp)
    (fun s _ => by simp)
    (fun s _ => by norm_num)
    (fun s _ => le_refl 0)
    (fun s _ => le_refl 118) (by norm_num)
    (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num)
    (by simp)
  exact h

#print axioms hasDerivAt_chargeRate
#print axioms h3_sform
#print axioms antitone_of_density
#print axioms h2_edge
#print axioms h2_exclusive
#print axioms solution_to_infall
#print axioms witness_solution_to_infall
end
end QW5

/-!
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts
nothing; changes no gate word.
-/
