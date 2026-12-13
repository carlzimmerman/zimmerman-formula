import QW4S18_Integrated

/-!
# Twin 2 (must FAIL to compile): the (4.61) boundary term kept at `f = 0`

The static chart ends at `f = 0`, so a boundary term could sit there.  The claim below keeps it: it says the
matter flux `J_b = -gam F'(0) sqrt(-g) g^{bc} dP_c` vanishes on the horizon `f = 0` of the ENLARGED chart,
which would make a boundary term at `f = 0` harmless.  It is false: `f = 0` is interior to the enlarged chart,
`sgcf` is regular there, and the flux is `gam F'(0) sin(theta) r^2 dP_0 + ...` with no factor of `f`.  The
proof cannot close.  The flux's INTEGRAL does vanish, but by compact support inside the chart, not by a
condition at `f = 0` (control `C2_flux_divergence_zero`).

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no
gate word.
-/

noncomputable section
namespace QW4S18

open BHS1.A5 BHS1.A6 BHS1.A7
open scoped ContDiff

theorem twin_flux_vanishes_at_horizon (gam dF0 : ℝ) (δ : Var) (b : Fin 4) {x : X}
    (hf : fS M Lam (x 1) = 0) : Jfl gam dF0 (vS s M Lam) δ b x = 0 := by
  simp only [Jfl, sgcf, Fin.sum_univ_four, Matrix.cons_val]
  ring_nf

end QW4S18
