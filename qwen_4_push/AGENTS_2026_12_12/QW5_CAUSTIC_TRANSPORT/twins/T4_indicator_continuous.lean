import QW5CT_Core
namespace QW5.CausticTransport
/-- TWIN T4 (must FAIL to compile): treat the indicator as continuous in `R`, so that
`Q(R + eps) = Q(R)`.  A shell sits exactly at `R + eps`; the inclusive convention counts
it and the charge jumps by exactly its mass. -/
example : enclosed (fun _ : Fin 2 => (1 : ℝ)) ![0.5, 2.5] (1.5 + 1.0)
    = enclosed (fun _ : Fin 2 => (1 : ℝ)) ![0.5, 2.5] 1.5 := by
  simp [enclosed, Fin.sum_univ_two] <;> norm_num
end QW5.CausticTransport
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
