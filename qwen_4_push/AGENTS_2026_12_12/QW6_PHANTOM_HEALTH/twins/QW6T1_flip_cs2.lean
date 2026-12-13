import QW6PhantomHealth

/-!
TWIN T1 (must FAIL on content): the sign of `c_s^2` flipped on the record's ghost band.

The twin asserts `0 < c_s^2` for `-2/3 < eps < 0`, `0 < alpha < 2` — the branch on which the
record's own `DRV1.ghost_if_eps_neg` puts the ghost.  It is FALSE: `QW6.cs2_neg_ghost_band`
proves the opposite, and the record's formula gives `eps (2 - alpha)/(alpha (2 + 3 eps)) < 0`
there.  No proof exists; this file must not compile.
-/

namespace QW6

theorem twin_cs2_pos_ghost_band (eps alpha : ℝ) (h1 : -(2 / 3) < eps) (h2 : eps < 0)
    (ha : 0 < alpha) (ha2 : alpha < 2) : 0 < cs2 eps alpha := by
  unfold cs2
  positivity

end QW6

-- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
