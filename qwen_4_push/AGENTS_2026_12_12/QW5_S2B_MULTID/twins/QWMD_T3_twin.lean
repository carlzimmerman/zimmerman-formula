import QWMD_Space
-- TWIN T3: `emb` is claimed to be a STRICT expansion by 2 on the interval class. The lane proves
-- the isometry `||emb x|| = ||x||`. Must FAIL.
namespace QW5.S2bMulti
example (x : H (Set.Ioo (0 : ℝ) 1)) : ‖emb (Set.Ioo (0 : ℝ) 1) x‖ = 2 * ‖x‖ :=
  emb_norm x
end QW5.S2bMulti
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
