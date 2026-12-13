import QW5CT_Core
namespace QW5.CausticTransport
/-- CONTROL CT1 (must COMPILE): the twin T1 with its mutation undone — at `J = 0` with
a nonzero shell mass there is no finite density. -/
example : ¬ ∃ N : ℝ, N * ((0 : ℝ) * (1 / 2400)) = (1 / 2400) :=
  no_density_at_fold (1 / 2400) (1 / 2400) 0 (by norm_num) (by norm_num) rfl
end QW5.CausticTransport
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
