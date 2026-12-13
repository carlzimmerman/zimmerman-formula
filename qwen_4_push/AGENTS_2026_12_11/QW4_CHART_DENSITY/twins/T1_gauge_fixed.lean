import QW4CD_Main

/-!
# Twin T1 — MUST FAIL TO COMPILE

Lane QW4_CHART_DENSITY, wave 2026-12-11. Carl's decision (2026-12-11). Information only; adopts nothing;
changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

The mutation: the gauge-fixed density presented as the unfixed chart density. `RsIso` is the Ricci scalar of
the isotropic metric with A = B and R = r B (`Rs_iso_link` proves that on the slice R = r A the unfixed `RsU`
IS `RsIso`). The twin claims the equality OFF the slice, at the generic rational jet G1 where R = 7/4 but
r A = 5/2. The claim is false; `norm_num` must fail here, and it does.
-/

namespace QW4CD

/-- T1 (must fail): the unfixed Ricci scalar equals the gauge-fixed one at a jet with R != r A. -/
theorem t1_gauge_fixed_as_unfixed :
    RsU (3 / 2) (1 / 2) (-(1 / 3)) (5 / 2) (-(1 / 4)) (2 / 7) (7 / 4) (3 / 5) (-(2 / 9))
      = RsIso (3 / 2) (1 / 2) (-(1 / 3)) (5 / 2) (-(1 / 4)) (2 / 7) 1 := by
  norm_num [RsU, RsIso]

end QW4CD

/-! qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word. -/
