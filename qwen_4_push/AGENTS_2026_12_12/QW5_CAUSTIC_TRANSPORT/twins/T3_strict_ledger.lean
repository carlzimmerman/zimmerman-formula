import QW5CT_Core
namespace QW5.CausticTransport
/-- TWIN T3 (must FAIL to compile): read the enclosed charge with the strict convention
`r_i < R`, dropping the atom on the surface.  At a shell exactly on `R` the strict charge
misses by exactly that shell's mass (Core: `enclosed_strict_add_surface`). -/
example : enclosed (fun _ : Fin 2 => (1 : ℝ)) ![0.5, 1.5] 1.5
    = enclosedStrict (fun _ : Fin 2 => (1 : ℝ)) ![0.5, 1.5] 1.5 := by
  simp [enclosed, enclosedStrict, Fin.sum_univ_two] <;> norm_num
end QW5.CausticTransport
/- qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never
   pooled; adopts nothing; changes no gate word. -/
