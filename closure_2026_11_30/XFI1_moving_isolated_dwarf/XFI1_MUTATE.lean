/-
XFI1 algebra certificate. Lane: an isolated galaxy moving through the cosmic khronon,
folder closure_2026_11_30/XFI1_moving_isolated_dwarf. Written 2026-11-30 with the lane.
MUTATE twin: a false variant inside each theorem; this file must FAIL to compile, with an error inside each theorem.
It certifies only algebraic steps the lane uses; not the physics, and no number, label or verdict.
  law_gt_newton: the law g = (gN + sqrt(gN^2 + 4 gN a0))/2 exceeds gN for gN, a0 > 0.
  law_solves: that g solves g^2 / (a0 + g) = gN.
  closure_fixed_point: with gq = g a0/(a0 + g), the Legendre field gq / (1 - gq/a0) equals g.
  newton_part: g - gq = g^2/(a0 + g).
  frame_balance: -gN - gq + gq/(1 - gq/a0) = 0 when gN = g^2/(a0 + g) (the v -> 0 identity: the static law is a fixed point).
  displaced_pull: gq/(1 - gq/a0) - gq = gq^2/(a0 - gq) for gq < a0.
  gpar_mass, gpar_speed: G M/(a V^2) scales as M and as V^-2.
  vf4_mass: G M a0 scales as M; deep_deflection: (sqrt(G M a0)/r) r / V^2 = sqrt(G M a0)/V^2.
  relvel_decay: a1 v1 = a2 v2 (no source) gives v2 = v1 a1/a2.
  zero_wind: the advected profile s(x - V t) at V = 0 is s.
  no_stagnation: w^2 = V^2 - 2 phi with phi < 0 gives w^2 > V^2.
  swept_reads_newton: with g_dyn = gN the retained fraction (g_dyn - gN)/(g - gN) is 0.
kappa = 1/2 and 5.41 FITTED; not theory closed. Adopts nothing.
Cold dark energy is a gravitating field component, never a particle.
-/
import Mathlib

theorem law_gt_newton (gN a0 : ℝ) (h1 : 0 < gN) (h2 : 0 < a0) :
    gN + 1 < (gN + Real.sqrt (gN^2 + 4*gN*a0)) / 2 := by
  have : gN < Real.sqrt (gN^2 + 4*gN*a0) := by
    rw [Real.lt_sqrt h1.le]; nlinarith
  linarith

theorem law_solves (gN a0 : ℝ) (h1 : 0 < gN) (h2 : 0 < a0) :
    let g := (gN + Real.sqrt (gN^2 + 4*gN*a0)) / 2
    g^2 / (a0 + g) = 2*gN := by
  intro g
  have hs : Real.sqrt (gN^2 + 4*gN*a0) ^ 2 = gN^2 + 4*gN*a0 := Real.sq_sqrt (by positivity)
  have hpos : 0 < a0 + g := by
    have : 0 ≤ Real.sqrt (gN^2 + 4*gN*a0) := Real.sqrt_nonneg _
    show 0 < a0 + (gN + Real.sqrt (gN^2 + 4*gN*a0)) / 2; linarith
  rw [div_eq_iff hpos.ne']
  show ((gN + Real.sqrt (gN^2 + 4*gN*a0)) / 2)^2 = gN * (a0 + (gN + Real.sqrt (gN^2 + 4*gN*a0)) / 2)
  nlinarith [hs]

theorem closure_fixed_point (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) :
    (g*a0/(a0+g)) / (1 - (g*a0/(a0+g))/a0) = g + a0 := by
  have h1 : a0 + g ≠ 0 := by positivity
  have h2 : a0 ≠ 0 := ha.ne'
  have h3 : 1 - (g*a0/(a0+g))/a0 = a0/(a0+g) := by field_simp; ring
  rw [h3]; field_simp

theorem newton_part (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) :
    g - g*a0/(a0+g) = g^2/(a0+2*g) := by
  have h1 : a0 + g ≠ 0 := by positivity
  field_simp; ring

theorem frame_balance (g a0 : ℝ) (hg : 0 < g) (ha : 0 < a0) :
    -(g^2/(a0+g)) + g*a0/(a0+g) + (g*a0/(a0+g)) / (1 - (g*a0/(a0+g))/a0) = 0 := by
  rw [closure_fixed_point g a0 hg ha]
  have h1 : a0 + g ≠ 0 := by positivity
  field_simp; ring

theorem displaced_pull (gq a0 : ℝ) (ha : 0 < a0) (hlt : gq < a0) :
    gq/(1 - gq/a0) - gq = gq^2/(a0 + gq) := by
  have h1 : a0 - gq ≠ 0 := by linarith
  have h2 : a0 ≠ 0 := ha.ne'
  have h3 : 1 - gq/a0 = (a0 - gq)/a0 := by field_simp
  rw [h3]; field_simp; ring

theorem gpar_mass (G M a V k : ℝ) : G*(k*M)/(a*V^2) = k^2*(G*M/(a*V^2)) := by ring

theorem gpar_speed (G M a V k : ℝ) (hk : k ≠ 0) (hV : V ≠ 0) (ha : a ≠ 0) :
    G*M/(a*(k*V)^2) = (G*M/(a*V^2))/k := by
  field_simp

theorem vf4_mass (G M a0 k : ℝ) : G*(k*M)*a0 = k^4*(G*M*a0) := by ring

theorem deep_deflection (G M a0 r V : ℝ) (hr : r ≠ 0) :
    (Real.sqrt (G*M*a0)/r) * r / V^2 = Real.sqrt (G*M*a0) / V := by
  field_simp

theorem relvel_decay (a1 a2 v1 v2 : ℝ) (ha2 : a2 ≠ 0) (h : a1*v1 = a2*v2) : v2 = v1*a2/a1 := by
  field_simp; linarith

theorem zero_wind (s : ℝ → ℝ) (t : ℝ) : (fun x => s (x - 1*t)) = s := by
  funext x; simp

theorem no_stagnation (w V phi : ℝ) (h : w^2 = V^2 - 2*phi) (hphi : phi < 0) : w^2 < V^2 := by
  rw [h]; linarith

theorem swept_reads_newton (gN g : ℝ) : (gN - gN)/(g - gN) = 1 := by simp
