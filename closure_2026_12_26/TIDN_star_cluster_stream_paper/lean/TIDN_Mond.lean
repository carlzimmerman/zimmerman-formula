/-
TIDN_Mond: what is left of MOND inside a small cluster when the pull of the whole Galaxy acts there too (paper TIDN, section 5).
Certifies the mathematics, not the physics, no measurement and no verdict. Inputs taken as given: the field equations of the two theories (Bekenstein and Milgrom 1984; Milgrom 2010), an outside pull that is even across the
cluster and far stronger than the cluster's own: all is the first order in the cluster's pull over the outside pull. Measured numbers, taken as given: a turning of 27.2 km/s/kpc at 8,178 pc from the centre; a0 = 2.888 and 3.4905 (km/s)^2/pc. x runs along the outside pull. mue, nue: the two functions at the outside pull; L, K: their slopes there, both taken on logarithms.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* are FITTED.
-/
import Mathlib
open Real Filter Topology Set MeasureTheory
namespace TIDN
noncomputable section

/-! ### 1. The uneven equation -/
/-- UNEVEN. mu(|g|/a0) g changes, for a small addition h to the outside pull ge, by mue (h + L <e,h> e), with e the direction of ge and L = x mu'(x)/mu(x) at x = |ge|/a0: one plus L times as much along the outside pull as across it. With an even outside pull its divergence is mue ((1+L) d2/dx2 + d2/dy2 + d2/dz2) of the depth, the left side of the uneven equation below;
with nue and K in the place of mue and L, and Newton's pull in the place of g, the same step gives the second theory's equation in `depthM_solves`. (This last step, the divergence, is only said here, not written out.) -/
theorem uneven {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E] {mu : ℝ → ℝ} {a0 mu' : ℝ} (ge : E) (h0 : ge ≠ 0) (ha : 0 < a0) (hmu : HasDerivAt mu mu' (‖ge‖ / a0)) (hp : mu (‖ge‖ / a0) ≠ 0) (h : E) :
    HasDerivAt (fun t : ℝ => mu (‖ge + t • h‖ / a0) • (ge + t • h))
      (mu (‖ge‖ / a0) • (h + ((‖ge‖ / a0) * mu' / mu (‖ge‖ / a0) * inner ℝ (‖ge‖⁻¹ • ge) h) • (‖ge‖⁻¹ • ge))) 0 := by
  have n0 : ‖ge‖ ≠ 0 := norm_ne_zero_iff.2 h0
  have hl : HasDerivAt (fun t : ℝ => ge + t • h) h 0 := by simpa using ((hasDerivAt_id (0 : ℝ)).smul_const h).const_add ge
  have hs : HasDerivAt (fun t : ℝ => ‖ge + t • h‖ ^ 2) (2 * inner ℝ ge h) 0 := by simpa using hl.norm_sq
  have hn : HasDerivAt (fun t : ℝ => ‖ge + t • h‖) (inner ℝ ge h / ‖ge‖) 0 := by
    have := hs.sqrt (by simp [h0])
    simp only [Real.sqrt_sq (norm_nonneg _), zero_smul, add_zero] at this
    refine this.congr_deriv ?_
    field_simp
  have hx := hn.div_const a0
  have hmu0 : HasDerivAt mu mu' (‖ge + (0 : ℝ) • h‖ / a0) := by simpa using hmu
  have hc := hmu0.comp (0 : ℝ) hx
  refine (hc.fun_smul hl).congr_deriv ?_
  simp only [Function.comp_apply, zero_smul, add_zero, smul_add, smul_smul, inner_smul_left, conj_trivial]
  congr 1
  congr 1
  field_simp

/-! ### 2. The pull of a small mass in Bekenstein and Milgrom's theory -/
def dx (F : ℝ → ℝ → ℝ → ℝ) (x y z : ℝ) : ℝ := deriv (fun x => F x y z) x
def dy (F : ℝ → ℝ → ℝ → ℝ) (x y z : ℝ) : ℝ := deriv (fun y => F x y z) y
def dz (F : ℝ → ℝ → ℝ → ℝ) (x y z : ℝ) : ℝ := deriv (fun z => F x y z) z

/-- one over the root of a t^2 + b, and its first two slopes -/
theorem root_slope {a b t : ℝ} (h : 0 < a * t ^ 2 + b) : HasDerivAt (fun t => 1 / √(a * t ^ 2 + b)) (-(a * t) / √(a * t ^ 2 + b) ^ 3) t := by
  have h1 : HasDerivAt (fun t : ℝ => a * t ^ 2 + b) (a * (2 * t)) t := by simpa using ((hasDerivAt_pow 2 t).const_mul a).add_const b
  have h2 := (h1.sqrt h.ne').fun_inv (Real.sqrt_pos.2 h).ne'
  have e : (fun t => 1 / √(a * t ^ 2 + b)) = fun t => (√(a * t ^ 2 + b))⁻¹ := by funext t; rw [one_div]
  rw [e]
  refine h2.congr_deriv ?_
  have := Real.sqrt_pos.2 h
  field_simp

theorem root_slope2 {a b t : ℝ} (h : 0 < a * t ^ 2 + b) :
    HasDerivAt (fun t => -(a * t) / √(a * t ^ 2 + b) ^ 3) (-a / √(a * t ^ 2 + b) ^ 3 + 3 * a ^ 2 * t ^ 2 / √(a * t ^ 2 + b) ^ 5) t := by
  have h1 : HasDerivAt (fun t : ℝ => a * t ^ 2 + b) (a * (2 * t)) t := by simpa using ((hasDerivAt_pow 2 t).const_mul a).add_const b
  have hs := Real.sqrt_pos.2 h
  have h2 := (h1.sqrt h.ne').fun_pow 3
  have h3 : HasDerivAt (fun t : ℝ => -(a * t)) (-a) t := by simpa using ((hasDerivAt_id' t).const_mul a).fun_neg
  refine (h3.fun_div h2 (by positivity)).congr_deriv ?_
  field_simp
  push_cast
  ring

theorem open_around {a b t : ℝ} (h : 0 < a * t ^ 2 + b) : ∀ᶠ s in 𝓝 t, 0 < a * s ^ 2 + b :=
  (by fun_prop : Continuous fun s : ℝ => a * s ^ 2 + b).continuousAt.eventually_const_lt h |>.mono fun _ h => h

theorem root_twice {a b t : ℝ} (c : ℝ) (h : 0 < a * t ^ 2 + b) :
    deriv (fun s => deriv (fun s => c * (1 / √(a * s ^ 2 + b))) s) t = c * (-a / √(a * t ^ 2 + b) ^ 3 + 3 * a ^ 2 * t ^ 2 / √(a * t ^ 2 + b) ^ 5) := by
  have e : (fun s => deriv (fun s => c * (1 / √(a * s ^ 2 + b))) s) =ᶠ[𝓝 t] fun s => c * (-(a * s) / √(a * s ^ 2 + b) ^ 3) := by
    filter_upwards [open_around h] with s hs
    exact ((root_slope hs).const_mul c).deriv
  rw [e.deriv_eq]
  exact ((root_slope2 h).const_mul c).deriv

/-- depth of the pull of a small mass at the middle, in the uneven equation -/
def depthBM (GM mue L x y z : ℝ) : ℝ := -(GM / mue) * (1 / √(x ^ 2 + (1 + L) * (y ^ 2 + z ^ 2)))

/-- it solves the uneven equation everywhere off the middle -/
theorem depthBM_solves {GM mue L : ℝ} (hL : 0 < 1 + L) {x y z : ℝ} (off : x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0) :
    (1 + L) * dx (dx (depthBM GM mue L)) x y z + dy (dy (depthBM GM mue L)) x y z + dz (dz (depthBM GM mue L)) x y z = 0 := by
  have hq : 0 < x ^ 2 + (1 + L) * (y ^ 2 + z ^ 2) := by
    rcases off with h | h | h
    · have := pow_pos (abs_pos.2 h) 2; rw [sq_abs] at this; nlinarith [mul_nonneg hL.le (add_nonneg (sq_nonneg y) (sq_nonneg z))]
    · have := pow_pos (abs_pos.2 h) 2; rw [sq_abs] at this; nlinarith [mul_pos hL this, mul_nonneg hL.le (sq_nonneg z), sq_nonneg x]
    · have := pow_pos (abs_pos.2 h) 2; rw [sq_abs] at this; nlinarith [mul_pos hL this, mul_nonneg hL.le (sq_nonneg y), sq_nonneg x]
  have X : dx (dx (depthBM GM mue L)) x y z = -(GM / mue) * (-1 / √(x ^ 2 + (1 + L) * (y ^ 2 + z ^ 2)) ^ 3 + 3 * 1 ^ 2 * x ^ 2 / √(x ^ 2 + (1 + L) * (y ^ 2 + z ^ 2)) ^ 5) := by
    have := root_twice (a := 1) (b := (1 + L) * (y ^ 2 + z ^ 2)) (t := x) (-(GM / mue)) (by linarith)
    simp only [one_mul] at this
    unfold dx depthBM
    rw [this]
  have Y : dy (dy (depthBM GM mue L)) x y z = -(GM / mue) * (-(1 + L) / √(x ^ 2 + (1 + L) * (y ^ 2 + z ^ 2)) ^ 3 + 3 * (1 + L) ^ 2 * y ^ 2 / √(x ^ 2 + (1 + L) * (y ^ 2 + z ^ 2)) ^ 5) := by
    have e : ∀ s : ℝ, x ^ 2 + (1 + L) * (s ^ 2 + z ^ 2) = (1 + L) * s ^ 2 + (x ^ 2 + (1 + L) * z ^ 2) := fun s => by ring
    have := root_twice (a := 1 + L) (b := x ^ 2 + (1 + L) * z ^ 2) (t := y) (-(GM / mue)) (by rw [← e]; exact hq)
    unfold dy depthBM
    simp only [e]
    exact this
  have Z : dz (dz (depthBM GM mue L)) x y z = -(GM / mue) * (-(1 + L) / √(x ^ 2 + (1 + L) * (y ^ 2 + z ^ 2)) ^ 3 + 3 * (1 + L) ^ 2 * z ^ 2 / √(x ^ 2 + (1 + L) * (y ^ 2 + z ^ 2)) ^ 5) := by
    have e : ∀ s : ℝ, x ^ 2 + (1 + L) * (y ^ 2 + s ^ 2) = (1 + L) * s ^ 2 + (x ^ 2 + (1 + L) * y ^ 2) := fun s => by ring
    have := root_twice (a := 1 + L) (b := x ^ 2 + (1 + L) * y ^ 2) (t := z) (-(GM / mue)) (by rw [← e]; exact hq)
    unfold dz depthBM
    simp only [e]
    exact this
  rw [X, Y, Z]
  have hs := Real.sq_sqrt hq.le
  have hp := Real.sqrt_pos.2 hq
  set w := √(x ^ 2 + (1 + L) * (y ^ 2 + z ^ 2)) with hw
  have k : w ^ 2 = x ^ 2 + (1 + L) * (y ^ 2 + z ^ 2) := hs
  have e : (1 + L) * (-(GM / mue) * (-1 / w ^ 3 + 3 * 1 ^ 2 * x ^ 2 / w ^ 5)) + -(GM / mue) * (-(1 + L) / w ^ 3 + 3 * (1 + L) ^ 2 * y ^ 2 / w ^ 5) + -(GM / mue) * (-(1 + L) / w ^ 3 + 3 * (1 + L) ^ 2 * z ^ 2 / w ^ 5) =
      -(GM / mue) * (3 * (1 + L)) * ((x ^ 2 + (1 + L) * (y ^ 2 + z ^ 2)) / w ^ 5 - 1 / w ^ 3) := by ring
  rw [e, ← k]
  have : w ^ 2 / w ^ 5 = 1 / w ^ 3 := by field_simp
  rw [this]; ring

/-- the slope of that depth on the plane at c across the outside pull, r away from the line through the mass -/
theorem slope_on_the_plane {GM mue L c r : ℝ} (hL : 0 < 1 + L) (hc : 0 < c) :
    dx (depthBM GM mue L) c r 0 = GM / mue * (c / √(c ^ 2 + (1 + L) * r ^ 2) ^ 3) := by
  have h := ((root_slope (a := 1) (b := (1 + L) * r ^ 2) (t := c) (by positivity)).const_mul (-(GM / mue))).deriv
  have e : (fun x => depthBM GM mue L x r 0) = fun x => -(GM / mue) * (1 / √(1 * x ^ 2 + (1 + L) * r ^ 2)) := by
    funext x; unfold depthBM; congr 3; ring
  unfold dx; rw [e, h]; simp only [one_mul]; ring

/-- and it belongs to the mass M: through a plane at c > 0 across the outside pull go 2 pi GM of the lines of mue ((1+L) d/dx, d/dy, d/dz) of the depth, as many as of Newton's. (So an added mass at the middle would show. That no other depth of the same mass solves the equation, if it goes as one over the distance near the mass, is not proved here.) -/
theorem depthBM_mass {GM mue L c : ℝ} (hL : 0 < 1 + L) (hm : mue ≠ 0) (hc : 0 < c) :
    ∫ r in Ioi (0 : ℝ), 2 * π * r * (mue * ((1 + L) * dx (depthBM GM mue L) c r 0)) = 2 * π * GM := by
  simp_rw [slope_on_the_plane hL hc]
  have hq : ∀ r : ℝ, 0 < (1 + L) * r ^ 2 + c ^ 2 := fun r => by positivity
  have key : ∫ r in Ioi (0 : ℝ), (1 + L) * r / √((1 + L) * r ^ 2 + c ^ 2) ^ 3 = 0 - -(1 / c) := by
    have d : ∀ r ∈ Ici (0 : ℝ), HasDerivAt (fun r => -(1 / √((1 + L) * r ^ 2 + c ^ 2))) ((1 + L) * r / √((1 + L) * r ^ 2 + c ^ 2) ^ 3) r := by
      intro r _
      refine (root_slope (hq r)).fun_neg.congr_deriv ?_
      ring
    have lim : Tendsto (fun r => -(1 / √((1 + L) * r ^ 2 + c ^ 2))) atTop (𝓝 0) := by
      have h1 : Tendsto (fun r : ℝ => √((1 + L) * r ^ 2 + c ^ 2)) atTop atTop :=
        Real.tendsto_sqrt_atTop.comp (tendsto_atTop_add_const_right _ _ ((tendsto_pow_atTop (by norm_num)).const_mul_atTop hL))
      have := (h1.inv_tendsto_atTop).neg
      simpa [one_div] using this
    rw [integral_Ioi_of_hasDerivAt_of_nonneg' d (fun r hr => by have := hq r; have := Real.sqrt_pos.2 this; have : 0 < r := hr; positivity) lim]
    have : √((1 + L) * (0 : ℝ) ^ 2 + c ^ 2) = c := by rw [show (1 + L) * (0 : ℝ) ^ 2 + c ^ 2 = c ^ 2 by ring, Real.sqrt_sq hc.le]
    rw [this]
  have e : ∀ r : ℝ, 2 * π * r * (mue * ((1 + L) * (GM / mue * (c / √(c ^ 2 + (1 + L) * r ^ 2) ^ 3)))) = 2 * π * GM * c * ((1 + L) * r / √((1 + L) * r ^ 2 + c ^ 2) ^ 3) := by
    intro r
    rw [add_comm (c ^ 2)]
    have := Real.sqrt_pos.2 (hq r)
    field_simp
  simp_rw [e]
  rw [integral_const_mul, key]
  field_simp
  ring

/-- THE TWO PULLS. At the distance r the pull is GM/(mue r^2) along the outside pull, and that over the root of 1 + L across it -/
theorem pulls_BM {GM mue L r : ℝ} (hL : 0 < 1 + L) (hr : 0 < r) :
    dx (depthBM GM mue L) r 0 0 = GM / mue / r ^ 2 ∧ dy (depthBM GM mue L) 0 r 0 = GM / mue / r ^ 2 / √(1 + L) ∧ dz (depthBM GM mue L) 0 0 r = GM / mue / r ^ 2 / √(1 + L) := by
  have hs := Real.sqrt_pos.2 hL
  have hq := Real.sq_sqrt hL.le
  have w : √((1 + L) * r ^ 2 + 0) = √(1 + L) * r := by rw [add_zero, Real.sqrt_mul hL.le, Real.sqrt_sq hr.le]
  refine ⟨?_, ?_, ?_⟩
  · have e : (fun x => depthBM GM mue L x 0 0) = fun x => -(GM / mue) * (1 / √(1 * x ^ 2 + 0)) := by funext x; unfold depthBM; congr 3; ring
    unfold dx; rw [e, ((root_slope (a := 1) (b := 0) (t := r) (by positivity)).const_mul _).deriv]
    rw [show (1 : ℝ) * r ^ 2 + 0 = r ^ 2 by ring, Real.sqrt_sq hr.le]
    field_simp
  · have e : (fun y => depthBM GM mue L 0 y 0) = fun y => -(GM / mue) * (1 / √((1 + L) * y ^ 2 + 0)) := by funext y; unfold depthBM; congr 3; ring
    unfold dy; rw [e, ((root_slope (a := 1 + L) (b := 0) (t := r) (by positivity)).const_mul _).deriv, w]
    rw [mul_pow, show √(1 + L) ^ 3 = √(1 + L) * √(1 + L) ^ 2 by ring, hq]
    field_simp
  · have e : (fun z => depthBM GM mue L 0 0 z) = fun z => -(GM / mue) * (1 / √((1 + L) * z ^ 2 + 0)) := by funext z; unfold depthBM; congr 3; ring
    unfold dz; rw [e, ((root_slope (a := 1 + L) (b := 0) (t := r) (by positivity)).const_mul _).deriv, w]
    rw [mul_pow, show √(1 + L) ^ 3 = √(1 + L) * √(1 + L) ^ 2 by ring, hq]
    field_simp

/-! ### 3. A settled cluster is drawn out -/
theorem slope_scaled (F : ℝ → ℝ) (c s x : ℝ) : deriv (fun x => F (s * x) / c) x = s * deriv F (s * x) / c := by
  rw [deriv_div_const, deriv_comp_mul_left]; simp [smul_eq_mul]

theorem scaled_x (psi : ℝ → ℝ → ℝ → ℝ) (a c x y z : ℝ) : dx (fun x y z => psi (a * x) y z / c) x y z = a * dx psi (a * x) y z / c := slope_scaled (fun x => psi x y z) _ _ _
theorem scaled_xx (psi : ℝ → ℝ → ℝ → ℝ) (a c x y z : ℝ) : dx (dx fun x y z => psi (a * x) y z / c) x y z = a * (a * dx (dx psi) (a * x) y z) / c := by
  have e : (fun x => dx (fun x y z => psi (a * x) y z / c) x y z) = fun x => (fun u => a * dx psi u y z) (a * x) / c := by funext x; rw [scaled_x]
  have t := slope_scaled (fun u => a * dx psi u y z) c a x
  rw [deriv_const_mul_field] at t
  show deriv (fun x => dx (fun x y z => psi (a * x) y z / c) x y z) x = _
  rw [e]
  exact t
theorem scaled_y (psi : ℝ → ℝ → ℝ → ℝ) (a c x y z : ℝ) : dy (fun x y z => psi (a * x) y z / c) x y z = dy psi (a * x) y z / c := by unfold dy; rw [deriv_div_const]
theorem scaled_yy (psi : ℝ → ℝ → ℝ → ℝ) (a c x y z : ℝ) : dy (dy fun x y z => psi (a * x) y z / c) x y z = dy (dy psi) (a * x) y z / c := by
  have e : (dy fun x y z => psi (a * x) y z / c) = fun x y z => dy psi (a * x) y z / c := by funext x y z; exact scaled_y _ _ _ _ _ _
  rw [e]; exact scaled_y (dy psi) _ _ _ _ _
theorem scaled_z (psi : ℝ → ℝ → ℝ → ℝ) (a c x y z : ℝ) : dz (fun x y z => psi (a * x) y z / c) x y z = dz psi (a * x) y z / c := by unfold dz; rw [deriv_div_const]
theorem scaled_zz (psi : ℝ → ℝ → ℝ → ℝ) (a c x y z : ℝ) : dz (dz fun x y z => psi (a * x) y z / c) x y z = dz (dz psi) (a * x) y z / c := by
  have e : (dz fun x y z => psi (a * x) y z / c) = fun x y z => dz psi (a * x) y z / c := by funext x y z; exact scaled_z _ _ _ _ _ _
  rw [e]; exact scaled_z (dz psi) _ _ _ _ _

/-- a cluster in balance: stars per volume rho, depth psi, pressure p, the same in all directions; the depth follows from the stars by m ((1+l) d2/dx2 + d2/dy2 + d2/dz2) psi = 4 pi G rho. Newton's gravity: m = 1, l = 0. The uneven pull: m = mue, l = L -/
structure Balance (GN m l : ℝ) (rho psi p : ℝ → ℝ → ℝ → ℝ) : Prop where
  source : ∀ x y z, m * ((1 + l) * dx (dx psi) x y z + dy (dy psi) x y z + dz (dz psi) x y z) = 4 * π * GN * rho x y z
  bx : ∀ x y z, dx p x y z = -(rho x y z * dx psi x y z)
  bY : ∀ x y z, dy p x y z = -(rho x y z * dy psi x y z)
  bz : ∀ x y z, dz p x y z = -(rho x y z * dz psi x y z)

/-- drawn out by s along x, with as many stars as before -/
def drawnRho (s : ℝ) (rho : ℝ → ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ → ℝ := fun x y z => rho (s⁻¹ * x) y z / s
def drawnPsi (mue s : ℝ) (psi : ℝ → ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ → ℝ := fun x y z => psi (s⁻¹ * x) y z / (mue * s)
def drawnP (mue s : ℝ) (p : ℝ → ℝ → ℝ → ℝ) : ℝ → ℝ → ℝ → ℝ := fun x y z => p (s⁻¹ * x) y z / (mue * s ^ 2)

/-- DRAWN OUT, ITS HEART TOO. A cluster is in balance in Newton's gravity if and only if its copy that is drawn out along the outside pull by the root of 1 + L is in balance in the uneven pull. And every balance in the uneven pull is such a copy (`no_others`, below).
Balance is meant as in `Balance`: the equation of pressure, with a pressure alike in all directions; the first theory; no tide. Slopes are Lean's, which are 0 where there is none; so read it for a depth with two continuous slopes and a pressure with one, which the stretch keeps.
`Balance` does not ask for a finite mass. That Newton's clusters are round holds for a density that is nowhere below zero, has a finite mass and falls away outward; it is a known theorem and not proved here -/
theorem drawn_out {GN L mue : ℝ} (hL : 0 < 1 + L) (hm : 0 < mue) {rho psi p : ℝ → ℝ → ℝ → ℝ} :
    Balance GN 1 0 rho psi p ↔ Balance GN mue L (drawnRho √(1 + L) rho) (drawnPsi mue √(1 + L) psi) (drawnP mue √(1 + L) p) := by
  have s0 := Real.sqrt_pos.2 hL
  have s2 : √(1 + L) ^ 2 = 1 + L := Real.sq_sqrt hL.le
  set s := √(1 + L) with hs
  have back : ∀ x : ℝ, s⁻¹ * (s * x) = x := fun x => by field_simp
  unfold drawnRho drawnPsi drawnP
  constructor
  · rintro ⟨h, h1, h2, h3⟩
    refine ⟨fun x y z => ?_, fun x y z => ?_, fun x y z => ?_, fun x y z => ?_⟩
    · rw [scaled_xx, scaled_yy, scaled_zz, ← s2]
      have := h (s⁻¹ * x) y z
      rw [show 4 * π * GN * (rho (s⁻¹ * x) y z / s) = 4 * π * GN * rho (s⁻¹ * x) y z / s by ring, ← this]
      field_simp
      ring
    · rw [scaled_x, scaled_x, h1]; field_simp
    · rw [scaled_y, scaled_y, h2]; field_simp
    · rw [scaled_z, scaled_z, h3]; field_simp
  · rintro ⟨h, h1, h2, h3⟩
    refine ⟨fun x y z => ?_, fun x y z => ?_, fun x y z => ?_, fun x y z => ?_⟩
    · have := h (s * x) y z
      rw [scaled_xx, scaled_yy, scaled_zz, back, ← s2] at this
      field_simp at this
      linarith
    · have := h1 (s * x) y z
      rw [scaled_x, scaled_x, back] at this
      field_simp at this
      linarith
    · have := h2 (s * x) y z
      rw [scaled_y, scaled_y, back] at this
      field_simp at this
      linarith
    · have := h3 (s * x) y z
      rw [scaled_z, scaled_z, back] at this
      field_simp at this
      linarith

/-- AND NO OTHERS. Every balance in the uneven pull is a copy, drawn out by the root of 1 + L, of a balance in Newton's gravity -/
theorem no_others {GN L mue : ℝ} (hL : 0 < 1 + L) (hm : 0 < mue) {rho psi p : ℝ → ℝ → ℝ → ℝ} (b : Balance GN mue L rho psi p) :
    ∃ rho0 psi0 p0, Balance GN 1 0 rho0 psi0 p0 ∧ rho = drawnRho √(1 + L) rho0 ∧ psi = drawnPsi mue √(1 + L) psi0 ∧ p = drawnP mue √(1 + L) p0 := by
  have s0 := Real.sqrt_pos.2 hL
  set s := √(1 + L) with hs
  have back : ∀ x : ℝ, s * (s⁻¹ * x) = x := fun x => by field_simp
  have e1 : rho = drawnRho s (fun x y z => s * rho (s * x) y z) := by funext x y z; unfold drawnRho; simp only [back]; field_simp
  have e2 : psi = drawnPsi mue s (fun x y z => mue * s * psi (s * x) y z) := by funext x y z; unfold drawnPsi; simp only [back]; field_simp
  have e3 : p = drawnP mue s (fun x y z => mue * s ^ 2 * p (s * x) y z) := by funext x y z; unfold drawnP; simp only [back]; field_simp
  refine ⟨_, _, _, ?_, e1, e2, e3⟩
  rw [drawn_out hL hm, ← hs, ← e1, ← e2, ← e3]
  exact b

/-- a round cluster that is drawn out by s is longer by s along x at every density: in its middle as at its edge -/
theorem longer_everywhere {s : ℝ} (hs : 0 < s) (F : ℝ → ℝ) (a : ℝ) :
    drawnRho s (fun x y z => F (x ^ 2 + y ^ 2 + z ^ 2)) (s * a) 0 0 = drawnRho s (fun x y z => F (x ^ 2 + y ^ 2 + z ^ 2)) 0 a 0 ∧
    drawnRho s (fun x y z => F (x ^ 2 + y ^ 2 + z ^ 2)) (s * a) 0 0 = drawnRho s (fun x y z => F (x ^ 2 + y ^ 2 + z ^ 2)) 0 0 a := by
  have back : s⁻¹ * (s * a) = a := by field_simp
  unfold drawnRho
  simp only [back]
  constructor <;> congr 2 <;> ring

/-- the squares of the speeds, pressure over density, are those of Newton's cluster divided by mue s. (Near the Sun mue s is 0.78 and 0.74, so they are larger, by 1.28 and 1.35: as much as the pull across in `numbers_near_the_sun`.) -/
theorem drawn_out_speeds {mue s : ℝ} (hm : 0 < mue) (hs : 0 < s) (rho p : ℝ → ℝ → ℝ → ℝ) (x y z : ℝ) :
    drawnP mue s p x y z / drawnRho s rho x y z = p (s⁻¹ * x) y z / rho (s⁻¹ * x) y z / (mue * s) := by
  unfold drawnP drawnRho; field_simp

/-! ### 4. The pull of a small mass in Milgrom's second theory -/
theorem root_power {b t : ℝ} (n : ℕ) (h : 0 < t ^ 2 + b) : HasDerivAt (fun t => 1 / √(t ^ 2 + b) ^ n) (-(n * t) / √(t ^ 2 + b) ^ (n + 2)) t := by
  have hs := Real.sqrt_pos.2 h
  have h1 : HasDerivAt (fun t : ℝ => t ^ 2 + b) (2 * t) t := by simpa using (hasDerivAt_pow 2 t).add_const b
  have h2 := ((h1.sqrt h.ne').fun_pow n).fun_inv (by positivity)
  have e : (fun t => 1 / √(t ^ 2 + b) ^ n) = fun t => (√(t ^ 2 + b) ^ n)⁻¹ := by funext t; rw [one_div]
  rw [e]
  refine h2.congr_deriv ?_
  rcases n with _ | n
  · simp
  · simp only [Nat.add_sub_cancel]
    field_simp
    ring

theorem milgrom_twice {A B C b t : ℝ} (h : 0 < t ^ 2 + b) :
    deriv (fun s => deriv (fun s => A * (1 / √(s ^ 2 + b) ^ 1) + (B * s ^ 2 + C) * (1 / √(s ^ 2 + b) ^ 3)) s) t =
    (-A + 2 * B) / √(t ^ 2 + b) ^ 3 - 3 * t ^ 2 * (-A + 2 * B) / √(t ^ 2 + b) ^ 5 - 3 * (3 * B * t ^ 2 + C) / √(t ^ 2 + b) ^ 5 + 15 * t ^ 2 * (B * t ^ 2 + C) / √(t ^ 2 + b) ^ 7 := by
  have near : ∀ᶠ s in 𝓝 t, 0 < s ^ 2 + b := (by fun_prop : Continuous fun s : ℝ => s ^ 2 + b).continuousAt.eventually_const_lt h |>.mono fun _ h => h
  have e : (fun s => deriv (fun s => A * (1 / √(s ^ 2 + b) ^ 1) + (B * s ^ 2 + C) * (1 / √(s ^ 2 + b) ^ 3)) s) =ᶠ[𝓝 t]
      fun s => (-A + 2 * B) * s * (1 / √(s ^ 2 + b) ^ 3) + -3 * (B * s ^ 3 + C * s) * (1 / √(s ^ 2 + b) ^ 5) := by
    filter_upwards [near] with s hs
    have p : HasDerivAt (fun s : ℝ => B * s ^ 2 + C) (B * (2 * s)) s := by simpa using ((hasDerivAt_pow 2 s).const_mul B).add_const C
    rw [(((root_power 1 hs).const_mul A).fun_add (p.fun_mul (root_power 3 hs))).deriv]
    push_cast
    ring
  rw [e.deriv_eq]
  have p1 : HasDerivAt (fun s : ℝ => (-A + 2 * B) * s) (-A + 2 * B) t := by simpa using (hasDerivAt_id' t).const_mul (-A + 2 * B)
  have p2 : HasDerivAt (fun s : ℝ => -3 * (B * s ^ 3 + C * s)) (-3 * (B * (3 * t ^ 2) + C)) t := by
    have := (((hasDerivAt_pow 3 t).const_mul B).fun_add ((hasDerivAt_id' t).const_mul C)).const_mul (-3)
    simpa using this
  rw [((p1.fun_mul (root_power 3 h)).fun_add (p2.fun_mul (root_power 5 h))).deriv]
  push_cast
  ring

/-- Newton's depth, and the depth in Milgrom's second theory: nue times Newton's, and K/2 more of it times the square of the share that lies across the outside pull -/
def depthN (GM x y z : ℝ) : ℝ := -GM * (1 / √(x ^ 2 + (y ^ 2 + z ^ 2)) ^ 1)
def depthM (GM nue K x y z : ℝ) : ℝ := -(nue * GM) * (1 / √(x ^ 2 + (y ^ 2 + z ^ 2)) ^ 1) * (1 + K / 2 * ((y ^ 2 + z ^ 2) / (x ^ 2 + (y ^ 2 + z ^ 2))))

theorem sum_pos {x y z : ℝ} (off : x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0) : 0 < x ^ 2 + (y ^ 2 + z ^ 2) := by
  rcases off with h | h | h
  · have := pow_pos (abs_pos.2 h) 2; rw [sq_abs] at this; nlinarith [sq_nonneg y, sq_nonneg z]
  · have := pow_pos (abs_pos.2 h) 2; rw [sq_abs] at this; nlinarith [sq_nonneg x, sq_nonneg z]
  · have := pow_pos (abs_pos.2 h) 2; rw [sq_abs] at this; nlinarith [sq_nonneg x, sq_nonneg y]

theorem depthM_eq (GM nue K x y z : ℝ) :
    depthM GM nue K x y z = -(nue * GM * (1 + K / 2)) * (1 / √(x ^ 2 + (y ^ 2 + z ^ 2)) ^ 1) + nue * GM * (K / 2) * x ^ 2 * (1 / √(x ^ 2 + (y ^ 2 + z ^ 2)) ^ 3) := by
  unfold depthM
  rcases eq_or_ne (x ^ 2 + (y ^ 2 + z ^ 2)) 0 with h | h
  · have hx : x ^ 2 = 0 := by nlinarith [sq_nonneg x, sq_nonneg y, sq_nonneg z]
    rw [h, hx]; simp
  · have hq : 0 < x ^ 2 + (y ^ 2 + z ^ 2) := lt_of_le_of_ne (by positivity) (Ne.symm h)
    have hs := Real.sqrt_pos.2 hq
    have k := Real.sq_sqrt hq.le
    have e : (y ^ 2 + z ^ 2) / (x ^ 2 + (y ^ 2 + z ^ 2)) = 1 - x ^ 2 / √(x ^ 2 + (y ^ 2 + z ^ 2)) ^ 2 := by rw [k]; field_simp; ring
    rw [e]
    field_simp
    ring

/-- it solves that theory's equation off the middle: Laplace of the depth = nue (Laplace + K times the second slope along the outside pull) of Newton's depth -/
theorem depthM_solves {GM nue K x y z : ℝ} (off : x ≠ 0 ∨ y ≠ 0 ∨ z ≠ 0) :
    dx (dx (depthM GM nue K)) x y z + dy (dy (depthM GM nue K)) x y z + dz (dz (depthM GM nue K)) x y z =
    nue * ((dx (dx (depthN GM)) x y z + dy (dy (depthN GM)) x y z + dz (dz (depthN GM)) x y z) + K * dx (dx (depthN GM)) x y z) := by
  have hq := sum_pos off
  set A := -(nue * GM * (1 + K / 2)) with hA
  set B := nue * GM * (K / 2) with hB
  have ey : ∀ s : ℝ, x ^ 2 + (s ^ 2 + z ^ 2) = s ^ 2 + (x ^ 2 + z ^ 2) := fun s => by ring
  have ez : ∀ s : ℝ, x ^ 2 + (y ^ 2 + s ^ 2) = s ^ 2 + (x ^ 2 + y ^ 2) := fun s => by ring
  have X := milgrom_twice (A := A) (B := B) (C := 0) (b := y ^ 2 + z ^ 2) (t := x) hq
  have Y := milgrom_twice (A := A) (B := 0) (C := B * x ^ 2) (b := x ^ 2 + z ^ 2) (t := y) (by rw [← ey]; exact hq)
  have Z := milgrom_twice (A := A) (B := 0) (C := B * x ^ 2) (b := x ^ 2 + y ^ 2) (t := z) (by rw [← ez]; exact hq)
  have X0 := milgrom_twice (A := -GM) (B := 0) (C := 0) (b := y ^ 2 + z ^ 2) (t := x) hq
  have Y0 := milgrom_twice (A := -GM) (B := 0) (C := 0) (b := x ^ 2 + z ^ 2) (t := y) (by rw [← ey]; exact hq)
  have Z0 := milgrom_twice (A := -GM) (B := 0) (C := 0) (b := x ^ 2 + y ^ 2) (t := z) (by rw [← ez]; exact hq)
  have fx : dx (dx (depthM GM nue K)) x y z = deriv (fun s => deriv (fun s => A * (1 / √(s ^ 2 + (y ^ 2 + z ^ 2)) ^ 1) + (B * s ^ 2 + 0) * (1 / √(s ^ 2 + (y ^ 2 + z ^ 2)) ^ 3)) s) x := by
    unfold dx; simp only [depthM_eq, add_zero, ← hA, ← hB]
  have fy : dy (dy (depthM GM nue K)) x y z = deriv (fun s => deriv (fun s => A * (1 / √(s ^ 2 + (x ^ 2 + z ^ 2)) ^ 1) + (0 * s ^ 2 + B * x ^ 2) * (1 / √(s ^ 2 + (x ^ 2 + z ^ 2)) ^ 3)) s) y := by
    unfold dy; simp only [depthM_eq, zero_mul, zero_add, ← hA, ← hB, ey]
  have fz : dz (dz (depthM GM nue K)) x y z = deriv (fun s => deriv (fun s => A * (1 / √(s ^ 2 + (x ^ 2 + y ^ 2)) ^ 1) + (0 * s ^ 2 + B * x ^ 2) * (1 / √(s ^ 2 + (x ^ 2 + y ^ 2)) ^ 3)) s) z := by
    unfold dz; simp only [depthM_eq, zero_mul, zero_add, ← hA, ← hB, ez]
  have gx : dx (dx (depthN GM)) x y z = deriv (fun s => deriv (fun s => -GM * (1 / √(s ^ 2 + (y ^ 2 + z ^ 2)) ^ 1) + (0 * s ^ 2 + 0) * (1 / √(s ^ 2 + (y ^ 2 + z ^ 2)) ^ 3)) s) x := by
    unfold dx depthN; simp only [zero_mul, add_zero]
  have gy : dy (dy (depthN GM)) x y z = deriv (fun s => deriv (fun s => -GM * (1 / √(s ^ 2 + (x ^ 2 + z ^ 2)) ^ 1) + (0 * s ^ 2 + 0) * (1 / √(s ^ 2 + (x ^ 2 + z ^ 2)) ^ 3)) s) y := by
    unfold dy depthN; simp only [zero_mul, add_zero, ey]
  have gz : dz (dz (depthN GM)) x y z = deriv (fun s => deriv (fun s => -GM * (1 / √(s ^ 2 + (x ^ 2 + y ^ 2)) ^ 1) + (0 * s ^ 2 + 0) * (1 / √(s ^ 2 + (x ^ 2 + y ^ 2)) ^ 3)) s) z := by
    unfold dz depthN; simp only [zero_mul, add_zero, ez]
  rw [fx, fy, fz, gx, gy, gz, X, Y, Z, X0, Y0, Z0, ← ey, ← ez]
  have hs := Real.sqrt_pos.2 hq
  have k := Real.sq_sqrt hq.le
  set w := √(x ^ 2 + (y ^ 2 + z ^ 2)) with hw
  have k5 : 1 / w ^ 3 = (x ^ 2 + (y ^ 2 + z ^ 2)) / w ^ 5 := by rw [← k]; field_simp
  have k7 : 1 / w ^ 5 = (x ^ 2 + (y ^ 2 + z ^ 2)) / w ^ 7 := by rw [← k]; field_simp
  have c3 : ∀ a : ℝ, a / w ^ 3 = a * (x ^ 2 + (y ^ 2 + z ^ 2)) ^ 2 / w ^ 7 := fun a => by rw [← k]; field_simp
  have c5 : ∀ a : ℝ, a / w ^ 5 = a * (x ^ 2 + (y ^ 2 + z ^ 2)) / w ^ 7 := fun a => by rw [← k]; field_simp
  simp only [c3, c5]
  rw [hA, hB]
  ring

/-- the two pulls in that theory: nue GM/r^2 along the outside pull, and 1 + K/2 times that across it -/
theorem pulls_M {GM nue K r : ℝ} (hr : 0 < r) :
    dx (depthM GM nue K) r 0 0 = nue * GM / r ^ 2 ∧ dy (depthM GM nue K) 0 r 0 = nue * GM / r ^ 2 * (1 + K / 2) ∧ dz (depthM GM nue K) 0 0 r = nue * GM / r ^ 2 * (1 + K / 2) := by
  have hq : (0 : ℝ) < r ^ 2 + 0 := by positivity
  have w : √(r ^ 2 + 0) = r := by rw [add_zero, Real.sqrt_sq hr.le]
  have near : ∀ᶠ s in 𝓝 r, (s : ℝ) ≠ 0 := eventually_ne_nhds hr.ne'
  have base := root_power (b := 0) 1 hq
  rw [w] at base
  refine ⟨?_, ?_, ?_⟩
  · have e : (fun x => depthM GM nue K x 0 0) = fun x => -(nue * GM) * (1 / √(x ^ 2 + 0) ^ 1) := by funext x; unfold depthM; simp
    unfold dx; rw [e, (base.const_mul _).deriv]; field_simp; push_cast; ring
  · have e : (fun y => depthM GM nue K 0 y 0) =ᶠ[𝓝 r] fun y => -(nue * GM) * (1 + K / 2) * (1 / √(y ^ 2 + 0) ^ 1) := by
      filter_upwards [near] with y hy
      unfold depthM
      have : ((0 : ℝ) ^ 2 + (y ^ 2 + 0 ^ 2)) = y ^ 2 + 0 := by ring
      rw [this, show (y ^ 2 + (0 : ℝ) ^ 2) = y ^ 2 + 0 by ring, div_self (by simpa using hy)]; ring
    unfold dy; rw [e.deriv_eq, (base.const_mul _).deriv]; field_simp; push_cast; ring
  · have e : (fun z => depthM GM nue K 0 0 z) =ᶠ[𝓝 r] fun z => -(nue * GM) * (1 + K / 2) * (1 / √(z ^ 2 + 0) ^ 1) := by
      filter_upwards [near] with z hz
      unfold depthM
      have : ((0 : ℝ) ^ 2 + (0 ^ 2 + z ^ 2)) = z ^ 2 + 0 := by ring
      rw [this, show ((0 : ℝ) ^ 2 + z ^ 2) = z ^ 2 + 0 by ring, div_self (by simpa using hz)]; ring
    unfold dz; rw [e.deriv_eq, (base.const_mul _).deriv]; field_simp; push_cast; ring

/-- the lines through a plane, for a depth that falls as the n-th power -/
theorem through_the_plane {c : ℝ} (hc : 0 < c) (n : ℕ) (hn : n ≠ 0) :
    IntegrableOn (fun r => r * (1 / √(r ^ 2 + c ^ 2) ^ (n + 2))) (Ioi 0) ∧ ∫ r in Ioi (0 : ℝ), r * (1 / √(r ^ 2 + c ^ 2) ^ (n + 2)) = 1 / (n * c ^ n) := by
  have hq : ∀ r : ℝ, 0 < r ^ 2 + c ^ 2 := fun r => by positivity
  have n0 : (n : ℝ) ≠ 0 := by exact_mod_cast hn
  have d : ∀ r ∈ Ici (0 : ℝ), HasDerivAt (fun r => -(1 / n) * (1 / √(r ^ 2 + c ^ 2) ^ n)) (r * (1 / √(r ^ 2 + c ^ 2) ^ (n + 2))) r := by
    intro r _
    refine ((root_power n (hq r)).const_mul (-(1 / (n : ℝ)))).congr_deriv ?_
    have := Real.sqrt_pos.2 (hq r)
    field_simp
  have pos : ∀ r ∈ Ioi (0 : ℝ), 0 ≤ r * (1 / √(r ^ 2 + c ^ 2) ^ (n + 2)) := fun r hr => by have : 0 < r := hr; positivity
  have lim : Tendsto (fun r => -(1 / (n : ℝ)) * (1 / √(r ^ 2 + c ^ 2) ^ n)) atTop (𝓝 0) := by
    have h1 : Tendsto (fun r : ℝ => √(r ^ 2 + c ^ 2) ^ n) atTop atTop :=
      (tendsto_pow_atTop hn).comp (Real.tendsto_sqrt_atTop.comp (tendsto_atTop_add_const_right _ _ (tendsto_pow_atTop (by norm_num))))
    have := h1.inv_tendsto_atTop.const_mul (-(1 / (n : ℝ)))
    simpa [one_div] using this
  refine ⟨integrableOn_Ioi_deriv_of_nonneg' d pos lim, ?_⟩
  rw [integral_Ioi_of_hasDerivAt_of_nonneg' d pos lim]
  have : √((0 : ℝ) ^ 2 + c ^ 2) = c := by rw [show (0 : ℝ) ^ 2 + c ^ 2 = c ^ 2 by ring, Real.sqrt_sq hc.le]
  rw [this]
  field_simp
  ring

/-- slope of the second theory's depth on the plane at c -/
theorem slope_on_the_plane_M {GM nue K c r : ℝ} (hc : 0 < c) :
    dx (depthM GM nue K) c r 0 = nue * GM * ((1 + 3 * K / 2) * c * (1 / √(r ^ 2 + c ^ 2) ^ (1 + 2)) - 3 * K / 2 * c ^ 3 * (1 / √(r ^ 2 + c ^ 2) ^ (3 + 2))) := by
  have hq : 0 < c ^ 2 + (r ^ 2 + 0 ^ 2) := by positivity
  have e : (fun x => depthM GM nue K x r 0) = fun x => -(nue * GM * (1 + K / 2)) * (1 / √(x ^ 2 + (r ^ 2 + 0 ^ 2)) ^ 1) + nue * GM * (K / 2) * x ^ 2 * (1 / √(x ^ 2 + (r ^ 2 + 0 ^ 2)) ^ 3) := by
    funext x; exact depthM_eq _ _ _ _ _ _
  have p : HasDerivAt (fun x : ℝ => nue * GM * (K / 2) * x ^ 2) (nue * GM * (K / 2) * (2 * c)) c := by simpa using (hasDerivAt_pow 2 c).const_mul (nue * GM * (K / 2))
  unfold dx
  rw [e, (((root_power 1 hq).const_mul _).fun_add (p.fun_mul (root_power 3 hq))).deriv]
  rw [show r ^ 2 + c ^ 2 = c ^ 2 + (r ^ 2 + 0 ^ 2) by ring]
  have := Real.sqrt_pos.2 hq
  push_cast
  field_simp
  ring

/-- and it belongs to the mass M: through a plane at c > 0 across the outside pull go 2 pi GM nue (1 + K) of the lines of its pull. As many go through it of its source, nue (gN + K <e,gN> e) with gN Newton's pull, whose part along the outside pull is nue (1 + K) times Newton's. (So an added mass at the middle would show. That no other depth of the same mass solves the equation, if it goes as one over the distance near the mass, is not proved here.) -/
theorem depthM_mass {GM nue K c : ℝ} (hc : 0 < c) :
    ∫ r in Ioi (0 : ℝ), 2 * π * r * dx (depthM GM nue K) c r 0 = nue * (1 + K) * (2 * π * GM) ∧
    ∫ r in Ioi (0 : ℝ), 2 * π * r * (nue * (1 + K) * dx (depthN GM) c r 0) = nue * (1 + K) * (2 * π * GM) := by
  obtain ⟨i1, v1⟩ := through_the_plane hc 1 one_ne_zero
  obtain ⟨i3, v3⟩ := through_the_plane hc 3 three_ne_zero
  have flux : ∀ nue K : ℝ, ∫ r in Ioi (0 : ℝ), 2 * π * r * dx (depthM GM nue K) c r 0 = nue * (1 + K) * (2 * π * GM) := by
    intro nue K
    have e : ∀ r : ℝ, 2 * π * r * dx (depthM GM nue K) c r 0 = 2 * π * (nue * GM) * (1 + 3 * K / 2) * c * (r * (1 / √(r ^ 2 + c ^ 2) ^ (1 + 2))) - 2 * π * (nue * GM) * (3 * K / 2) * c ^ 3 * (r * (1 / √(r ^ 2 + c ^ 2) ^ (3 + 2))) := by
      intro r; rw [slope_on_the_plane_M hc]; ring
    simp_rw [e]
    rw [integral_sub (i1.const_mul _) (i3.const_mul _), integral_const_mul, integral_const_mul, v1, v3]
    push_cast
    field_simp
    ring
  refine ⟨flux nue K, ?_⟩
  have n : depthN GM = depthM GM 1 0 := by funext x y z; unfold depthN depthM; ring
  have := flux 1 0
  rw [← n] at this
  have e : ∀ r : ℝ, 2 * π * r * (nue * (1 + K) * dx (depthN GM) c r 0) = nue * (1 + K) * (2 * π * r * dx (depthN GM) c r 0) := fun r => by ring
  simp_rw [e]
  rw [integral_const_mul, this]; ring

/-! ### 5. The law of equation (2), and the numbers near the Sun -/
/-- for g^2/(a0+g) = gN the first theory's function is x/(1+x), and its slope on logarithms is L = 1/(1+x) -/
theorem law_L {x : ℝ} (hx : 0 < x) : ∃ d, HasDerivAt (fun x : ℝ => x / (1 + x)) d x ∧ x * d / (x / (1 + x)) = 1 / (1 + x) := by
  have h : HasDerivAt (fun x : ℝ => x / (1 + x)) ((1 * (1 + x) - x * 1) / (1 + x) ^ 2) x := (hasDerivAt_id' x).fun_div ((hasDerivAt_id' x).const_add 1) (by positivity)
  exact ⟨_, h, by field_simp; ring⟩

/-- the second theory's function for the same law is 1/2 + sqrt(1/4 + 1/y), at y = x^2/(1+x) it is (1+x)/x, and its slope on logarithms is K = -1/(2+x) -/
theorem law_K {x : ℝ} (hx : 0 < x) : 1 / 2 + √(1 / 4 + 1 / (x ^ 2 / (1 + x))) = (1 + x) / x ∧
    ∃ d, HasDerivAt (fun y : ℝ => 1 / 2 + √(1 / 4 + 1 / y)) d (x ^ 2 / (1 + x)) ∧ x ^ 2 / (1 + x) * d / ((1 + x) / x) = -(1 / (2 + x)) := by
  have r : √(1 / 4 + 1 / (x ^ 2 / (1 + x))) = (2 + x) / (2 * x) := by
    rw [show 1 / 4 + 1 / (x ^ 2 / (1 + x)) = ((2 + x) / (2 * x)) ^ 2 by field_simp; ring, Real.sqrt_sq (by positivity)]
  refine ⟨by rw [r]; field_simp; ring, ?_⟩
  have hy : 0 < x ^ 2 / (1 + x) := by positivity
  have h1 : HasDerivAt (fun y : ℝ => 1 / 4 + 1 / y) (-(1 / (x ^ 2 / (1 + x)) ^ 2)) (x ^ 2 / (1 + x)) := by
    have := (hasDerivAt_inv hy.ne').const_add (1 / 4 : ℝ)
    simpa [one_div] using this
  have h2 := (h1.sqrt (by positivity)).const_add (1 / 2 : ℝ)
  refine ⟨_, h2, ?_⟩
  rw [r]
  field_simp

/-- with the numbers taken as given, the Galaxy's pull at the Sun, (27.2 km/s/kpc)^2 times 8,178 pc, is 2.09 to 2.10 and 1.73 to 1.74 times a0. The pull inside a small cluster is then 1.47 to 1.48 and 1.57 to 1.58 times Newton's along the line to the Galaxy's centre,
1.28 to 1.29 and 1.34 to 1.36 times across it in the first theory, and the drawn-out clusters of `drawn_out` are longer along that line by 15.0 to 15.1 and 16.8 to 17.0 per cent; in the second theory the two pulls of a point differ by 13.8 to 14.0 per cent (first a0;
what a whole cluster does in that theory is not proved here) -/
theorem numbers_near_the_sun {x x' : ℝ} (h : x = 0.0272 ^ 2 * 8178 / 2.888) (h' : x' = 0.0272 ^ 2 * 8178 / 3.4905) :
    (2.09 < x ∧ x < 2.10) ∧ (1.73 < x' ∧ x' < 1.74) ∧
    (1.47 < (1 + x) / x ∧ (1 + x) / x < 1.48) ∧ (1.57 < (1 + x') / x' ∧ (1 + x') / x' < 1.58) ∧
    (1.28 < (1 + x) / x / √(1 + 1 / (1 + x)) ∧ (1 + x) / x / √(1 + 1 / (1 + x)) < 1.29) ∧ (1.34 < (1 + x') / x' / √(1 + 1 / (1 + x')) ∧ (1 + x') / x' / √(1 + 1 / (1 + x')) < 1.36) ∧
    (1.150 < √(1 + 1 / (1 + x)) ∧ √(1 + 1 / (1 + x)) < 1.151) ∧ (1.168 < √(1 + 1 / (1 + x')) ∧ √(1 + 1 / (1 + x')) < 1.170) ∧
    (1.138 < 1 / (1 + -(1 / (2 + x)) / 2) ∧ 1 / (1 + -(1 / (2 + x)) / 2) < 1.140) := by
  have a1 : 2.09 < x := by rw [h]; norm_num
  have a2 : x < 2.10 := by rw [h]; norm_num
  have b1 : 1.73 < x' := by rw [h']; norm_num
  have b2 : x' < 1.74 := by rw [h']; norm_num
  have x0 : 0 < x := by linarith
  have x0' : 0 < x' := by linarith
  have r1 : 1.150 < √(1 + 1 / (1 + x)) := by rw [h]; apply Real.lt_sqrt_of_sq_lt; norm_num
  have r2 : √(1 + 1 / (1 + x)) < 1.151 := by rw [h, Real.sqrt_lt' (by norm_num)]; norm_num
  have q1 : 1.168 < √(1 + 1 / (1 + x')) := by rw [h']; apply Real.lt_sqrt_of_sq_lt; norm_num
  have q2 : √(1 + 1 / (1 + x')) < 1.170 := by rw [h', Real.sqrt_lt' (by norm_num)]; norm_num
  have u1 : 1.47 < (1 + x) / x := by rw [lt_div_iff₀ x0]; linarith
  have u2 : (1 + x) / x < 1.48 := by rw [div_lt_iff₀ x0]; linarith
  have v1 : 1.57 < (1 + x') / x' := by rw [lt_div_iff₀ x0']; linarith
  have v2 : (1 + x') / x' < 1.58 := by rw [div_lt_iff₀ x0']; linarith
  have w1 : 1.476 < (1 + x) / x := by rw [lt_div_iff₀ x0]; linarith
  have rp : 0 < √(1 + 1 / (1 + x)) := by linarith
  have qp : 0 < √(1 + 1 / (1 + x')) := by linarith
  refine ⟨⟨a1, a2⟩, ⟨b1, b2⟩, ⟨u1, u2⟩, ⟨v1, v2⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨r1, r2⟩, ⟨q1, q2⟩, ?_, ?_⟩
  · rw [lt_div_iff₀ rp]; nlinarith
  · rw [div_lt_iff₀ rp]; nlinarith
  · rw [lt_div_iff₀ qp]; nlinarith
  · rw [div_lt_iff₀ qp]; nlinarith
  · rw [h]; norm_num
  · rw [h]; norm_num

/-- the so-called standard law x / sqrt(1 + x^2) has the slope L = 1/(1+x^2) on logarithms: below 1/(1+x) where x is above 1, as it is at the Sun -/
theorem standard_law {x : ℝ} (hx : 0 < x) : ∃ d, HasDerivAt (fun x : ℝ => x / √(1 + x ^ 2)) d x ∧ x * d / (x / √(1 + x ^ 2)) = 1 / (1 + x ^ 2) := by
  have hq : 0 < 1 + x ^ 2 := by positivity
  have hs := Real.sqrt_pos.2 hq
  have k := Real.sq_sqrt hq.le
  have h1 : HasDerivAt (fun x : ℝ => 1 + x ^ 2) (2 * x) x := by simpa using (hasDerivAt_pow 2 x).const_add 1
  have h := (hasDerivAt_id' x).fun_div (h1.sqrt hq.ne') hs.ne'
  refine ⟨_, h, ?_⟩
  set w := √(1 + x ^ 2)
  have k' : 1 + x ^ 2 = w ^ 2 := k.symm
  rw [k']
  field_simp
  linarith

/-- with the standard law the clusters of `drawn_out` are drawn out by 0.59 to 0.60 (first a0) and 0.69 to 0.70 (second) of what the law of equation (2) gives -/
theorem standard_law_near_the_sun {x x' : ℝ} (h : x = 0.0272 ^ 2 * 8178 / 2.888) (h' : x' = 0.0272 ^ 2 * 8178 / 3.4905) :
    (0.59 < (√(1 + 1 / (1 + x ^ 2)) - 1) / (√(1 + 1 / (1 + x)) - 1) ∧ (√(1 + 1 / (1 + x ^ 2)) - 1) / (√(1 + 1 / (1 + x)) - 1) < 0.60) ∧
    (0.69 < (√(1 + 1 / (1 + x' ^ 2)) - 1) / (√(1 + 1 / (1 + x')) - 1) ∧ (√(1 + 1 / (1 + x' ^ 2)) - 1) / (√(1 + 1 / (1 + x')) - 1) < 0.70) := by
  have r1 : 1.1502 < √(1 + 1 / (1 + x)) := by rw [h]; apply Real.lt_sqrt_of_sq_lt; norm_num
  have r2 : √(1 + 1 / (1 + x)) < 1.1503 := by rw [h, Real.sqrt_lt' (by norm_num)]; norm_num
  have q1 : 1.1686 < √(1 + 1 / (1 + x')) := by rw [h']; apply Real.lt_sqrt_of_sq_lt; norm_num
  have q2 : √(1 + 1 / (1 + x')) < 1.1688 := by rw [h', Real.sqrt_lt' (by norm_num)]; norm_num
  have s1 : 1.0888 < √(1 + 1 / (1 + x ^ 2)) := by rw [h]; apply Real.lt_sqrt_of_sq_lt; norm_num
  have s2 : √(1 + 1 / (1 + x ^ 2)) < 1.0889 := by rw [h, Real.sqrt_lt' (by norm_num)]; norm_num
  have t1 : 1.1178 < √(1 + 1 / (1 + x' ^ 2)) := by rw [h']; apply Real.lt_sqrt_of_sq_lt; norm_num
  have t2 : √(1 + 1 / (1 + x' ^ 2)) < 1.1180 := by rw [h', Real.sqrt_lt' (by norm_num)]; norm_num
  have p1 : 0 < √(1 + 1 / (1 + x)) - 1 := by linarith
  have p2 : 0 < √(1 + 1 / (1 + x')) - 1 := by linarith
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩⟩
  · rw [lt_div_iff₀ p1]; linarith
  · rw [div_lt_iff₀ p1]; linarith
  · rw [lt_div_iff₀ p2]; linarith
  · rw [div_lt_iff₀ p2]; linarith

/-! ### 6. A cluster in balance -/
/-- Plummer's cluster, in units in which G, its mass and its scale are 1: density, depth, pressure -/
def plRho (x y z : ℝ) : ℝ := 3 / (4 * π) * (1 / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 5)
def plPsi (x y z : ℝ) : ℝ := -1 * (1 / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 1)
def plP (x y z : ℝ) : ℝ := 1 / (8 * π) * (1 / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 6)

theorem pl_y (x y z : ℝ) : x ^ 2 + (y ^ 2 + z ^ 2 + 1) = y ^ 2 + (x ^ 2 + z ^ 2 + 1) := by ring
theorem pl_z (x y z : ℝ) : x ^ 2 + (y ^ 2 + z ^ 2 + 1) = z ^ 2 + (x ^ 2 + y ^ 2 + 1) := by ring
theorem pl_pos (x y z : ℝ) : 0 < x ^ 2 + (y ^ 2 + z ^ 2 + 1) := by positivity

theorem plPsi_twice (x y z : ℝ) :
    dx (dx plPsi) x y z = 1 / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 3 - 3 * x ^ 2 / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 5 ∧
    dy (dy plPsi) x y z = 1 / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 3 - 3 * y ^ 2 / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 5 ∧
    dz (dz plPsi) x y z = 1 / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 3 - 3 * z ^ 2 / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 5 := by
  refine ⟨?_, ?_, ?_⟩
  · have := milgrom_twice (A := -1) (B := 0) (C := 0) (b := y ^ 2 + z ^ 2 + 1) (t := x) (pl_pos x y z)
    simp only [zero_mul, add_zero] at this
    unfold dx plPsi; rw [this]; ring
  · have := milgrom_twice (A := -1) (B := 0) (C := 0) (b := x ^ 2 + z ^ 2 + 1) (t := y) (by positivity)
    simp only [zero_mul, add_zero] at this
    unfold dy plPsi; simp only [pl_y]; rw [this]; ring
  · have := milgrom_twice (A := -1) (B := 0) (C := 0) (b := x ^ 2 + y ^ 2 + 1) (t := z) (by positivity)
    simp only [zero_mul, add_zero] at this
    unfold dz plPsi; simp only [pl_z]; rw [this]; ring

/-- it is in balance in Newton's gravity, so the conditions of `drawn_out` can be met -/
theorem a_cluster_in_balance : (∀ x y z, 0 < plRho x y z) ∧ Balance 1 1 0 plRho plPsi plP := by
  have hp := Real.pi_pos
  have X : ∀ x y z, dx plPsi x y z = x / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 3 := fun x y z => by
    unfold dx plPsi; rw [((root_power 1 (pl_pos x y z)).const_mul (-1)).deriv]; push_cast; ring
  have Y : ∀ x y z, dy plPsi x y z = y / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 3 := fun x y z => by
    unfold dy plPsi; simp only [pl_y]; rw [((root_power 1 (b := x ^ 2 + z ^ 2 + 1) (t := y) (by positivity)).const_mul (-1)).deriv]; push_cast; ring
  have Z : ∀ x y z, dz plPsi x y z = z / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 3 := fun x y z => by
    unfold dz plPsi; simp only [pl_z]; rw [((root_power 1 (b := x ^ 2 + y ^ 2 + 1) (t := z) (by positivity)).const_mul (-1)).deriv]; push_cast; ring
  have PX : ∀ x y z, dx plP x y z = -(6 / (8 * π)) * x / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 8 := fun x y z => by
    unfold dx plP; rw [((root_power 6 (pl_pos x y z)).const_mul (1 / (8 * π))).deriv]; push_cast; ring
  have PY : ∀ x y z, dy plP x y z = -(6 / (8 * π)) * y / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 8 := fun x y z => by
    unfold dy plP; simp only [pl_y]; rw [((root_power 6 (b := x ^ 2 + z ^ 2 + 1) (t := y) (by positivity)).const_mul (1 / (8 * π))).deriv]; push_cast; ring
  have PZ : ∀ x y z, dz plP x y z = -(6 / (8 * π)) * z / √(x ^ 2 + (y ^ 2 + z ^ 2 + 1)) ^ 8 := fun x y z => by
    unfold dz plP; simp only [pl_z]; rw [((root_power 6 (b := x ^ 2 + y ^ 2 + 1) (t := z) (by positivity)).const_mul (1 / (8 * π))).deriv]; push_cast; ring
  refine ⟨fun x y z => ?_, fun x y z => ?_, fun x y z => ?_, fun x y z => ?_, fun x y z => ?_⟩
  · have := Real.sqrt_pos.2 (pl_pos x y z); unfold plRho; positivity
  · obtain ⟨XX, YY, ZZ⟩ := plPsi_twice x y z
    rw [XX, YY, ZZ]
    unfold plRho
    have k := Real.sq_sqrt (pl_pos x y z).le
    have w := Real.sqrt_pos.2 (pl_pos x y z)
    set a := √(x ^ 2 + (y ^ 2 + z ^ 2 + 1))
    have c3 : 1 / a ^ 3 = a ^ 2 / a ^ 5 := by field_simp
    rw [c3, k]
    field_simp
    ring
  · have w := Real.sqrt_pos.2 (pl_pos x y z); rw [PX, X]; unfold plRho; field_simp; ring
  · have w := Real.sqrt_pos.2 (pl_pos x y z); rw [PY, Y]; unfold plRho; field_simp; ring
  · have w := Real.sqrt_pos.2 (pl_pos x y z); rw [PZ, Z]; unfold plRho; field_simp; ring

end
end TIDN
