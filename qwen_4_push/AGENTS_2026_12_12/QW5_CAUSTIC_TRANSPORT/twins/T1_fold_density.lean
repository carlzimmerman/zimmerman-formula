import QW5CT_Core
namespace QW5.CausticTransport
/-- TWIN T1 (must FAIL to compile): drop the Jacobian measure and read a finite density
at a fold, `J = 0` with a nonzero shell mass.  The map is critical there; no finite
density exists (Core: `no_density_at_fold`). -/
example : ∃ N : ℝ, N * ((0 : ℝ) * (1 / 2400)) = (1 / 2400) :=
  ⟨1, by norm_num⟩
end QW5.CausticTransport
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
