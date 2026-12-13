import QW5CT_Core
namespace QW5.CausticTransport
/-- CONTROL CT4 (must COMPILE): the twin T4 with its mutation undone — the charge at
`R + eps` is the charge at `R` plus exactly the mass of the shell on `R + eps`. -/
example : enclosed (fun _ : Fin 2 => (1 : ℝ)) ![0.5, 2.5] (2.5)
    = enclosed (fun _ : Fin 2 => (1 : ℝ)) ![0.5, 2.5] 1.5 + 1 := by
  simp only [enclosed, Fin.sum_univ_two]
  norm_num
end QW5.CausticTransport
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
