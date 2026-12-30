import W2A_All

/-!
# W2A — deliberately false twins

Each `theorem bad_*` below is a changed form of a frozen target, together with a
proof attempt that uses the true target. Each one must be refused by Lean in its
own source block. The errors are reported by `build.py`.
-/

namespace W2A

open Real

theorem bad_outer_direction (p : Params) {gN D E : ℝ} (hD0 : p.D0 ≤ D)
    (hS : Static p.a0 p.D0 p.eps gN D E) :
    outerLaw p.a0 p.eps gN (p.a0 * E) ↔ E ≤ Ec p.D0 := by
  rw [outerLaw_iff p hD0 hS]
  exact Iff.rfl

theorem bad_outer_threshold (p : Params) {gN D E : ℝ} (hD0 : p.D0 ≤ D)
    (hD : D < Dthr p.D0 p.eps) (hS : Static p.a0 p.D0 p.eps gN D E) :
    outerLaw p.a0 p.eps gN (p.a0 * E) := by
  exact outerLaw_false_below p hD0 hD hS

theorem bad_signed_no_below (p : Params) {gN D E : ℝ}
    (hS : Static p.a0 p.D0 p.eps gN D E) : p.a0 * p.D0 ≤ gN := by
  exact static_no_below p hS

theorem bad_dead_only_neg (p : Params) {gN : ℝ} (h1 : -p.a0 * p.D0 < gN) (h2 : gN ≤ 0) :
    ¬ (0 < Eactive p gN) := by
  exact (static_two_of_neg p h1 h2).2.2

theorem bad_outer_defect_zero (p : Params) {gN D E : ℝ} (hD0 : p.D0 ≤ D)
    (hS : Static p.a0 p.D0 p.eps gN D E) (hE : E < Ec p.D0) :
    (p.a0 * E) ^ 2 / (p.a0 + p.a0 * E) - p.eps * (p.a0 * E) - gN = 0 := by
  exact (outer_defect_pos p hD0 hS hE).ne

theorem bad_transition_wrong (p : Params) {gN D E : ℝ} (hD0 : p.D0 ≤ D)
    (hD : D ≤ Dthr p.D0 p.eps) (hS : Static p.a0 p.D0 p.eps gN D E) :
    E = D / p.eps := by
  rw [transition_E p hD0 hD hS]
  exact rfl

theorem bad_vortex_curlfree :
    deriv (fun x : ℝ => 2 * x / Real.sqrt (x ^ 2 + 16)) 3
      - deriv (fun y : ℝ => -2 * y / Real.sqrt (y ^ 2 + 9)) 4 = 0 := by
  exact vortex_not_curl_free

theorem bad_canonical_no_factor {c G H Om a0 : ℝ} (hc : 0 < c) (hG : 0 < G) (hH : 0 < H)
    (hOm : 0 < Om) (ha0 : a0 = c * Real.sqrt (G * rhoLambda G H Om) / 2) :
    a0 = c * H / Z := by
  exact a0_canonical hc hG hH hOm ha0

theorem bad_pool_footings {c G H Om a0can a0alt : ℝ} (hc : 0 < c) (hG : 0 < G) (hH : 0 < H)
    (hOm : 0 < Om) (hcan : a0can = c * Real.sqrt (G * rhoLambda G H Om) / 2)
    (halt : a0alt = c * Real.sqrt (G * rhoCrit G H) / 2) :
    a0can = a0alt := by
  exact footing_ratio hc hG hH hOm hcan halt

theorem bad_Gfun_antitone (p : Params) {x y : ℝ} (hx : 0 ≤ x) (hy : 0 ≤ y) (hxy : x < y) :
    Gfun p y ≤ Gfun p x := by
  exact le_of_lt (Gfun_strictMonoOn p (Set.mem_Ici.mpr hx) (Set.mem_Ici.mpr hy) hxy)

theorem bad_active_zero_at_zero (p : Params) : Eactive p 0 = 0 := by
  have h := active_unique p (le_refl (0 : ℝ)) (Gfun_zero p)
  exact h.symm

theorem bad_Z_sq : Z ^ 2 = 16 * Real.pi / 3 := by
  exact Z_sq

end W2A
