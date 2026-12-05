# X14B DEPARTURES (append-only; each entry committed alone before it is used)

## D1 (2026-12-05): C5' needs a phase normalisation m

FROZEN_CRITERIA.md section 1 wrote C5' as Qt = (Y_rho + rho^2 Q^2)/rho_0^2. That is not dimensionally consistent: with
Phi = rho e^{i tau} and tau the clock (a time), Y_rho = -g^{mn} d rho d rho carries 1/length^2 relative to rho^2 Q^2.
The pasted form is consistent only with a phase normalisation m (inverse length), Phi = rho e^{i m tau}, so

    Qt = (Y_rho / m^2 + rho^2 Q^2) / rho_0^2,

as the wave_clock lane writes its complex field (closure_2026_12_02/CODEX_rule6_dynamics/wave_clock/covariant/RESULT.md:17-21).
The graded form uses this; m is listed under N as a constant the pasted text hides. No line, threshold or other class
changes. Disclosure: a development run of the script (not committed, work/run1.log) already used this form before this
entry was written; its C5' numbers are the ones the scored run will reproduce.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
