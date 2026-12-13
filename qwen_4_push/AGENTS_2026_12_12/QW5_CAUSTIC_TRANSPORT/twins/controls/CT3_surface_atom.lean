import QW5CT_Core
namespace QW5.CausticTransport
/-- CONTROL CT3 (must COMPILE): the twin T3 with its mutation undone — at a shell exactly
on the surface the inclusive charge is the strict charge plus that shell's mass. -/
example : enclosed (fun _ : Fin 2 => (1 : ℝ)) ![0.5, 1.5] 1.5
    = enclosedStrict (fun _ : Fin 2 => (1 : ℝ)) ![0.5, 1.5] 1.5 + 1 := by
  simp only [enclosed, enclosedStrict, Fin.sum_univ_two]
  norm_num
end QW5.CausticTransport
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
