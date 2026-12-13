# QW4_B7_NOVIKRUSAL — DEPARTURES

Departures from `FROZEN_CRITERIA.md` (`427eb60aaa`). None changes a threshold, a word or a statement's
content; each is a statement-shape or representation decision, printed here.

- **D1. The exact-obstruction theorem carries no differentiability hypothesis.** `no_unit_rate_clock` is
  stated for an arbitrary `T : R -> R -> R` (`not forall U V, xiT M T U V = 1`), because the obstruction is
  that the coefficients of both derivatives in `xi = (V d_V - U d_U)/(4M)` vanish at `U = V = 0`. The frozen
  form (a clock `T` with partial derivatives at `B`) is a special case; the compiled statement is stronger,
  not weaker.
- **D2. Lane definitions for the record's objects, with the record's name proved equal.** `fS`, `phi`,
  `Omega`, `xiU`, `xiV`, `xiT`, `TK` are defined in the lane module; `fS_eq_record` proves
  `fS M r = BHS1H.A5.fS M 0 r`, so every statement about `fS` is a statement about the record's function.
  `BHS1.H.Covariant` and `BHS1.H.Bifurcation` are in the Lean import closure (2 record modules, anchors
  unchanged), so this is a naming convention, not a substitution.
- **D3. A local substitution in the two `r`-derivative proofs.** In `hasDerivAt_Uk_r` and
  `hasDerivAt_Vk_r` the final algebraic step introduces `s = sqrt(r/(2M) - 1)` with the proof-local
  hypothesis `s^2 = r/(2M) - 1` (from `Real.sq_sqrt`). The compiled statement is about A10's `Uk`/`Vk` with
  no extra hypothesis; the substitution is internal.
- **D4. Representation of `exp(-1)`.** `Omega_two_M` states `Omega M (2*M) = 16*M^2/Real.exp 1` (Lean's
  normal form for `16 M^2 e^{-1}`); `Omega_one_two` specialises to `M = 1`. No number changes.
- **D5. The 2-D Schwarzschild Ricci is a labelled control, not a residual.** In two dimensions the angular
  part contributes, so the 2-D Ricci of `-f dt^2 + dr^2/f` is `2M(2M-r)/r^4` and is *not* expected to
  vanish; `novikov_verify.py` prints it as a control. The criterion's `Ric = 0` is met by the 4-D Ricci
  (`Ric_schwarzschild_4d`, all 16 components exactly `0`), which is the physical statement, and by the pullback
  argument for the Novikov chart. The count of required-zero residuals is 17, all zero.
- **D6. A closed form found while computing.** The series of `r` as a function of `w = U V` turned out to be
  `r = 2M(1 + W(-w/e))` (Lambert `W`), with `a_1 = -2M/e`, `a_2 = -2M/e^2`, ... This is a recorded discovery,
  not part of the frozen criteria; it is what makes the inverse-function step concrete.
- **D7. Region names are a convention.** `I = {U<0, V>0}`, `III = {U>0, V<0}` (exteriors, `w < 0`) and
  `II = {U>0, V>0}`, `IV = {U<0, V<0}` (interiors, `w > 0`), pinned by `w = U V = -phi(r)`; no statement
  depends on the names, only on the sign of `w`.
- **D8. Reading A's extension at `B` is paper-grade.** The field-equation densities are smooth functionals
  and vanish on the dense chart domain `r != 2M`; their vanishing at `B` is continuity in the regular
  chart. The criteria said T15 is paper; it stays paper (O3 names the Lean step).
- **D9. The `Lambda > 0` sample is numerical.** The two horizon radii and `kappa_h` in section 5 of the
  report come from 40-digit `nroots` on the cubic, labelled as a sample; the section's word is OPEN and no
  proved statement depends on those numbers.
- **D10. Peak memory is `ru_maxrss` of `RUSAGE_CHILDREN`** (bytes on macOS), reported in MiB. No wall-time
  or memory threshold was frozen, so this is a reading.

- **D11. Three frozen Lean names were added as thin theorems after the first result commit.** The criteria's
  T10 and T11 named `static_clock_gradient_zero`, `TK_Q_sq` and `TK_Q_ne_one`; they are now compiled under
  exactly those names (the first over `invariant_clock_gradient_zero`, the last two as one-line theorems over
  `TK_timelike`'s identity and `TK_Q_at_B_ne_one`). No statement, threshold, number or word changed; the
  axiom-audit count moved from 32 to 35 theorems and the peak memory reading of the rerun is 6074.2 MiB
  (the report and the results JSON carry the rerun's values).

No twin passed and no control failed: no criterion was wrong, so no first kill fired.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
