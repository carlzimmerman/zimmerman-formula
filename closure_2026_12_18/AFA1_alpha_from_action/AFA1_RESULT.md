# AFA1 result — no action-level route tested fixes alpha = 1

2026-12-18. Charter `FROZEN_CRITERIA.md` committed alone (local `feddc32be2`) before the script.
Script `afa1_alpha_routes.py`: normal **7/7 PASS** (exit 0); MUTATE (`KAPPA_AFA1_MUTATE=1`, the
hbar omega = k_B T definition relabelled as dynamical) **5/7**, Z5/Z6 fail as declared (exit 1).
Lean `AFA1.lean` 7 theorems, exit 0, no warnings; `AFA1_MUTATE.lean` exit 1 with an error inside
each of its 7 theorems. Information only; no gate word moves; frozen v3s kappa = 1/2 FITTED;
footings never pooled.

**Verdict: `ALPHA-IS-A-CHOICE`.**

## Table (alpha; kappa = alpha/2)

| route | alpha | offset from 1 | kappa |
|---|---|---|---|
| T6 hbar omega = k_B T (definitional; this is TVP-T) | 1 | 0 | 1/2 |
| D2 Verlinde (2017), a_M = cH/6 | sqrt(8 pi/27) = 0.96480 | -3.52 % | 0.4824 |
| T5d free field, mean wavenumber of the phi^2 spectrum, 2 zeta(3)/zeta(2) | 1.46153 | +46.2 % | 0.731 |
| T5c free field, rms wavenumber of phi, sqrt(2 pi^2/5) | 1.98692 | +98.7 % | 0.993 |
| T5b free field, mean energy per quantum, pi^4/(30 zeta(3)) | 2.70118 | +170 % | 1.351 |
| T5a free field, Wien peak in omega | 2.82144 | +182 % | 1.411 |
| T5e free field, mean wavenumber of the (grad phi)^2 spectrum, 4 zeta(5)/zeta(4) | 3.83223 | +283 % | 1.916 |
| T1 Unruh-DeWitt detector matched to T_dS | 2 pi | +528 % | pi |
| T2 de Sitter horizon surface gravity | 2 pi | +528 % | pi |
| T3 first Matsubara (KMS) frequency | 2 pi | +528 % | pi |
| T4 Deser-Levin crossover | 2 pi | +528 % | pi |
| D1 vacuum inertia after Milgrom (1999), a0 = 2cH | sqrt(128 pi/3) = 11.578 | +1058 % | 5.79 |
| C1 TVP-1 field normalisation | free (a coupling) | — | — |

T5 closed forms agree with direct integration of the Bose spectra to 3.6e-15.

## Reading

- Every route that comes from an action's kinematics (an Unruh detector, the horizon's surface
  gravity from the Euclidean Einstein-Hilbert action, the KMS period, the Deser-Levin formula)
  gives **alpha = 2 pi**, kappa = pi. The 2 pi is the period of the thermal circle; it is not
  optional in any of them.
- The free thermal field's own intrinsic scales give alpha from 1.46 to 3.83, none equal to 1.
  None of them is exactly 1, and a family of such statistics would hit 1 only if tuned.
- The TVP-1 field's normalisation is a free coupling: any alpha is possible, so the action of
  TVP-1 alone does not fix it.
- The nearest non-definitional route is Verlinde's emergent-gravity scale, 3.5 % below 1, from a
  different construction (an elastic dark-energy medium with its own d-dependent factor 1/6).
- **alpha = 1 is exactly the statement hbar omega = k_B T**, i.e. "c times the temperature in
  natural units" without the 2 pi of the thermal circle. That is a choice of which thermal
  frequency is the acceleration scale (T rather than the Matsubara frequency 2 pi T), not a
  consequence of any action tested here. TVP-T should be described that way: a normalisation
  choice, with the kinematic alternative (2 pi) giving kappa = pi.
- What a real derivation would now have to do: produce a factor 1/(2 pi) relative to every
  horizon-kinematic scale, i.e. explain why the a0 bath scale is T and not 2 pi T.

## Limits

- The route list is the one frozen in the charter; it is not exhaustive. The verdict says no
  route *tested* fixes alpha = 1; it does not prove that no action can.
- D1 is the vacuum-inertia model as written in the charter, after Milgrom (1999); his own
  normalisation conventions may differ.
- The zeta-function values are numerical (agreeing with direct integration); the Lean file
  certifies only the algebraic alphas and their non-equality to 1.
