# TTH1 — the thermal-time clock: does the vacuum's own modular clock fix alpha = 1? (frozen criteria)

Written and committed alone, 2026-12-18, before any script, Lean file, number or output of this lane.
Information only. Adopts nothing; no gate word moves; frozen v3s kappa = 1/2 FITTED unchanged; footings
never pooled.

## Idea

AFA1, NRM1 and HOL1 (closure_2026_12_18) show alpha = 1 needs a clock that counts **whole thermal
periods**, not radians; every geometric or periodic mechanism tested counts radians (HOL1: pi irrational).

One standard object does count whole periods: the **modular flow** of a thermal state (Tomita-Takesaki).
Its parameter s is normalised by the state itself (the state is KMS at inverse temperature 1 in s; no
free constant). Bisognano-Wichmann: for the Minkowski vacuum on a Rindler wedge the modular flow is the
boost by rapidity 2 pi s. The **thermal time hypothesis** (Connes-Rovelli 1994) reads physical time off
this flow; temperature is then T = (hbar/k_B) ds/dtau, the rate of modular parameter per proper time.
The record already shows the de Sitter modular temperature equals the Deser-Levin temperature
(opus_48_extended_research, agentWW, STRUCTURAL-BRIDGE). What has not been tested is the rate itself:
**ds/dtau counts KMS periods, so c ds/dtau may be the circumference-rule scale.**

## Proposal under test

**TVP-T as thermal time:** a_T = c (ds/dtau), the speed of light times the vacuum's modular-clock rate
at the observer.

## Routes and guards

- **TT1 de Sitter static patch, origin**: modular flow = static-time Killing flow with dtau/ds = 2 pi/H
  (surface gravity H). alpha = a_T / (cH/2 pi).
- **TT2 geometric alternative**: c times the Killing (rapidity) rate per proper time, cH. Expected 2 pi.
- **Guard G1 (normalisation not tuned)**: the same normalisation on a Rindler wedge (dtau/ds = 2 pi c/a)
  must give T = (hbar/k_B) ds/dtau = hbar a/(2 pi c k_B), the Unruh temperature, exactly.
- **Guard G2**: at the de Sitter origin it must give Gibbons-Hawking hbar H/(2 pi k_B).
- **Guard G3**: for a static observer at radius r (Tolman, |xi| = sqrt(1 - H^2 r^2)) it must give the
  Deser-Levin temperature sqrt(a^2 + c^2 H^2) hbar/(2 pi c k_B) with a = c H^2 r/sqrt(1 - H^2 r^2).
- **kappa**: with alpha from TT1, kappa = alpha/2 under the TVP-3 dictionary (KR22).

The guards fix the modular normalisation from quantities outside the a0 problem, so a TT1 value of 1
cannot have been chosen to hit 1/2.

## Verdict words (rule only)

- **THERMAL-TIME-GIVES-ALPHA-ONE** if TT1 gives |alpha - 1| < 1e-12 and G1, G2, G3 all hold exactly
  (sympy zero) with one and the same normalisation.
- **THERMAL-TIME-FAILS** otherwise.

Either way the result states the status honestly: a_T = c ds/dtau is a **physical identification**
(the a0 clock is the thermal-time clock). It has no free number, but it is not derived from an action;
kappa = 1/2 then rests on TVP-1, this identification and TVP-3. No gate word moves.

## Checks (normal must pass all; exit 1 on any failure)

- Z0 G1 symbolic zero.  Z1 G2 symbolic zero.  Z2 G3 symbolic zero for all 0 < Hr < 1.
- Z3 TT1 alpha = 1 (symbolic), TT2 alpha = 2 pi.
- Z4 kappa from TT1 via Friedmann and the moment ratio = 1/2 (symbolic), on both footings numerically.
- Z5 verdict from the rule only.
- Z6 wording names the identification as a postulate and says no gate word moves.

## Declared MUTATE (KAPPA_TTH1_MUTATE=1)

Modular parameter replaced by rapidity (dtau/ds = c/a, i.e. the 2 pi dropped). Expected: G1, G2, G3 fail
(temperatures off by 2 pi), TT1 gives 2 pi, the word becomes THERMAL-TIME-FAILS: Z0, Z1, Z2, Z3, Z4, Z5
fail; exit 1.

## Lean

`TTH1.lean`: modular Rindler rate gives Unruh T; de Sitter origin rate gives Gibbons-Hawking T and
a_T = cH/(2 pi), alpha = 1; the rapidity normalisation gives alpha = 2 pi. False twin `TTH1_MUTATE.lean`.

## Files

`FROZEN_CRITERIA.md` (this, committed alone), `tth1_thermal_time.py`, `tth1_thermal_time.out`,
`tth1_thermal_time_MUTATE.out`, `tth1_results.json`, `tth1_results_MUTATE.json`, `TTH1.lean`,
`TTH1_MUTATE.lean`, `compile.txt`, `compile_MUTATE.txt`, `axioms.txt`, `TTH1_RESULT.md`.
