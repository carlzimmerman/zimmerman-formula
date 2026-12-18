# TTH1 result — the thermal-time clock gives alpha = 1, kappa = 1/2 (an equivalent reading of TVP-T; see correction)

2026-12-18. Charter `FROZEN_CRITERIA.md` committed alone (local `c48d887e45`) before the script and Lean.
`tth1_thermal_time.py`: normal **7/7 PASS** (exit 0). MUTATE (`KAPPA_TTH1_MUTATE=1`, rapidity used as the
clock, the 2 pi dropped): **0/7**, exit 1; the six declared failures Z0-Z5 all fire, and Z6 fails too
(its wording is empty when the word flips; not declared, disclosed here). Lean `TTH1.lean`: 6 theorems,
exit 0, no warnings, axioms {propext, Classical.choice, Quot.sound} (`axioms.txt`); `TTH1_MUTATE.lean`:
exit 1 with an error inside each of its 6 theorems (no theorem uses another). Information only; no gate
word moves; frozen v3s kappa = 1/2 FITTED; footings never pooled (a0 reproduced on each separately).

**Verdict: `THERMAL-TIME-GIVES-ALPHA-ONE`.** Published on Zenodo as its own paper: DOI 10.5281/zenodo.25399051 (receipt `TTH1_record.json`).

## The result

The modular flow of a thermal state (Tomita-Takesaki) has a parameter s fixed by the state itself (KMS at
inverse temperature 1 in s). Bisognano-Wichmann: rapidity = 2 pi s. So the modular clock runs at

  ds/dtau = (surface gravity) / (2 pi c |xi|),

and the thermal time hypothesis (Connes-Rovelli 1994) gives T = (hbar/k_B) ds/dtau. With one and the same
normalisation this reproduces, exactly (sympy zero; Lean):

| guard | modular clock gives | standard value |
|---|---|---|
| G1 Rindler wedge | hbar a/(2 pi c k_B) | Unruh |
| G2 de Sitter origin | hbar H/(2 pi k_B) | Gibbons-Hawking |
| G3 static observer at radius r | hbar H/(2 pi k_B sqrt(1 - H^2 r^2)) = sqrt(a^2 + c^2H^2) hbar/(2 pi c k_B) | Tolman = Deser-Levin |

At the de Sitter origin the clock rate is ds/dtau = H/(2 pi). Taking the acceleration scale as the speed of
light times this rate,

  **a_T = c ds/dtau = cH/(2 pi)  =>  alpha = 1,  kappa = 1/2**

(with the TVP-3 moment ratio sqrt(3 pi/8) and Friedmann). a0 from the clock equals the record's a0 on both
footings to 1e-12. The geometric alternative, c times the rapidity rate, gives alpha = 2 pi, kappa = pi.

## Why this is the circumference and why the 1 is not tuned

HOL1 showed that anything counting radians around the thermal circle lands on a rational multiple of
2 pi and can never give 1 (pi is irrational). The modular parameter is the one standard clock that counts
**whole KMS periods**: one unit of s is one full turn of the Euclidean thermal circle. That is exactly the
circumference rule NRM1 isolated. Its normalisation is not chosen: it is fixed by the KMS condition, and
the guards check it against three temperatures that have nothing to do with a0.

## What this does and does not establish

- **Does:** it replaces the bare choice alpha = 1 (TVP-T) by a definite physical identification with no
  free number: **the a0 clock is the vacuum's thermal-time (modular) clock.** Within that identification
  kappa = 1/2 follows, and the alternative (the rapidity clock) is the Unruh value pi.
- **Does not:** derive the identification from an action. Why inertia or the MOND scale should read the
  modular clock rather than the rapidity clock is the remaining postulate. The guards confirm the modular
  normalisation; they do not by themselves test the identification, since T = (hbar/k_B) ds/dtau holds
  for any thermal state.
- **New relative to the record:** the June modular-temperature route (opus_48_extended_research, graded
  STRUCTURAL-BRIDGE) matched temperatures (modular = Deser-Levin). It did not use the modular clock's
  normalisation to fix alpha, and did not connect it to the circumference rule or to the pi-irrationality
  obstruction. That connection is this lane's content.

kappa = 1/2 now reads: derived given TVP-1, the thermal-time identification (in place of TVP-T) and TVP-3.
Frozen v3s stays FITTED. No gate word moves.

## Limits

- One observer class per guard (Rindler, dS origin, dS static at r); boosted or freely falling observers
  in de Sitter are not separately checked.
- The thermal time hypothesis is a hypothesis about time in quantum gravity, not established physics.
- TVP-1 and the quantum TVP-3 reading (TCV1) are unchanged inputs.

## Correction (2026-12-18, version 1.1)

See `CORRECTION_v1_1.md`. The identification a_T = c ds/dtau is TVP-T restated (identical for every T under the thermal time hypothesis); the temperature guards test only the modular normalisation, and the rapidity identification passes them too; the irrationality obstruction is moved into the clock's definition, not evaded. Above, read "no tuned number" and "cannot have been chosen" as withdrawn. The paper was republished as version 1.1 with a new title and a correction section.
