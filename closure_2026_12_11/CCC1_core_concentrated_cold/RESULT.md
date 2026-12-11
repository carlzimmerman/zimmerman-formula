# CCC1 RESULT: a core-concentrated cold component gated off in galaxies. NEW ASSUMPTION; FAILS on both footings, not fragile

Criteria `FROZEN_CRITERIA.md` (commit 0a4372ee08, alone, before any script or number). Carl's decision (2026-12-11).
Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; mu_K/H = 1.72 not used.
Footings never pooled. No network; only record inputs on disk; no raw data committed. Departures D1-D6 in
`DEPARTURES.md`.

## Words

| footing | Step 1 | grade (primary: additive, X-COP fit, gate v_Phi) | brackets (Salpeter, L, K2, GM) | final |
|---|---|---|---|---|
| canonical | NEW ASSUMPTION | **FAILS** (SLACS Chabrier not fixed; G13a not all 15 keys; G-OUT-all BROKEN) | all FAIL (G-OUT-all broken in every cell) | **NEW ASSUMPTION; FAILS (SLACS, G13a, G-OUT-all)** |
| alt | NEW ASSUMPTION | **FAILS** (same, plus G-OUT-Mall, G-OUT-T2, G-OUT-M2 at f* 0.0615) | all FAIL | **NEW ASSUMPTION; FAILS (SLACS, G13a, G-OUT-all)** |

Fixed: X-COP (in-sample, fitted) and the G13a line G-OUT-M3 in all four cells on both footings. Not broken: SPARC/G10a,
the KiDS RAR, KiDS G11a W1, HUDs (the gate is zero there by construction, so these are the law alone). The MUTATE
bites hard. Not FRAGILE: no bracket changes the word.

## Step 1: what action (A) allows (section 1 of the criteria)

**NEW ASSUMPTION.** The shape is derivable: in the held class the carrier is rho = rho_0 - (m/K)(Phi - Phi_0)
(FDP1 A2), densest where the potential is deepest, with the Helmholtz core pi/mu (FXG13 A5). The gate is not in (A):
m is one constant, uniform in space (FDP1 A1), the law holds iff mu_K = 0 on the region (FPC1), and the keyed-stiffness
routes are closed (potential depth PJ1 0/756, local density OSP2, velocity STV1, time and expansion keys CTS1/SHL1,
TKS1, FLK1). A core inside SLACS's R_E would need mu >= ~630 per Mpc in a galaxy class whose KiDS halo needs <= 1.00 /
0.765. Transport is forbidden (FDP1 A1: no gain inside a free-falling shell; FDP1: no transfer), and ungated free fall is
excluded in galaxies (DCS1) and breaks the cluster inner band at full budget (CCB1). Gate variable named: the depth of
the baryonic central potential, v_Phi = sqrt(-Phi_b(0)).

## The gate (anchored before any fit)

| set | v_Phi (km/s) | gated on |
|---|---|---|
| SPARC (175) | median 77, max **559.4 (UGC 09133)** | 0 by construction |
| KiDS bins (SLACS line at the upper edges 10.3-11.0) | 397, 442, 474, 509 (K2: 522-670) | 0 |
| HUDs (105, upper estimate) | max 60 | 0 |
| SLACS (70) | Chabrier median 581 (331-786); Salpeter 772 | Chabrier 42, Salpeter 66 (K2 13 / 59; GM 30 / 58) |
| X-COP (7) | 904-1224 | 7 |
| G13a chain (652 cluster entries) | median 516 | 272 (K2 156-162; GM 640) |

v_th = 559.4 km/s, set by SPARC. K2 threshold 669.7, GM threshold M_b,tot 2.69e11 Msun. The SLACS line is
log v_Phi = 1.008 + 0.1545 log M_* (rms 0.060 dex). Most G13a cluster entries lie below the galaxy threshold on the
chain's own baryon profiles: the gate switches the core off in 58 % of them.

## The fit (X-COP line rows, 7 clusters, 35 rows)

| footing | reading | eta | s | a (median) | X-COP mean / rms | budget |
|---|---|---|---|---|---|---|
| canonical | law alone | - | - | - | +0.468 / 0.476 FAIL | - |
| canonical | additive | 10.73 | 2.17 | 785 kpc | +0.0005 / 0.059 PASS (fitted) | MET (D2) |
| canonical | law source (L) | 5.29 | 1.60 | 578 kpc | +0.0004 / 0.062 PASS (fitted) | MET |
| alt | law alone | - | - | - | +0.435 / 0.444 FAIL | - |
| alt | additive | 9.72 | 2.29 | 753 kpc | +0.0005 / 0.058 PASS (fitted) | MET (D2) |
| alt | law source (L) | 4.38 | 1.63 | 537 kpc | +0.0004 / 0.062 PASS (fitted) | MET |

X-COP inside 0.1-0.7 R500 is short by 0.47 / 0.43 dex with the law alone. The fitted component is not a tight core: its
scale is 0.5-0.8 Mpc (half-mass radius about 1.3-1.9 Mpc), so it is spread through R500. Budget: eta <= 5.41 is
sufficient but fails for the additive fit; the frozen inequality itself, M_c(<r_ta) <= 5.41 M_b(<r_ta), holds in every
gated G13a cluster (ratio median 0.42 / 0.38, max 0.46 / 0.42; M_b(<r_ta)/M_b(<R500) median 4.09) (D2).

## Hold-out predictions (no refit)

**SLACS (V band; SLX1's word).**

| footing | IMF | law alone | core (additive, primary) | core (L) | K2 | GM |
|---|---|---|---|---|---|---|
| canonical | Chabrier | z -4.32 UNDER (M/M_E 0.537) | **z -1.92 [-3.03, -1.32] UNDER (0.715)** | -2.15 UNDER | -3.88 UNDER | -2.52 UNDER |
| canonical | Salpeter | z -0.95 MATCHES (0.857) | z +0.68 MATCHES (1.174) | +0.60 MATCHES | +0.63 | +0.62 |
| alt | Chabrier | z -3.96 UNDER (0.559) | **z -1.81 [-2.88, -1.23] UNDER (0.725)** | -2.07 UNDER | -3.54 UNDER | -2.29 UNDER |
| alt | Salpeter | z -0.73 MATCHES (0.884) | z +0.71 MATCHES (1.190) | +0.63 MATCHES | +0.69 | +0.68 |

The core moves SLACS Chabrier about halfway (M_pred/M_E 0.54 -> 0.72) but does not reach. Salpeter matched already with
the law alone; the core does not spoil it.

**G13a (15 keys, |Z| <= 2; f* 0.034 / 0.0615, h0672 / h0686).**

| footing | model | keys passing (four cells) | G-OUT-M3 | G-IN-Mall | G-MID-b | G-OUT-all |
|---|---|---|---|---|---|---|
| canonical | base (record) | 12, 12 | +4.41 / +4.07 | -0.50 | +1.07 | +0.82 |
| canonical | law alone | 10, 11, 10, 11 | +4.76 / +4.26 | +1.29 | +3.04 | -0.97 |
| canonical | **core, additive** | 14, 14, 13, 13 | **-1.18 / -1.37, -1.43 / -1.60** | -0.37 | +0.71 | **-2.88 / -2.95, -3.00 / -3.08** |
| canonical | core, L | 10, 10, 9, 10 | -3.48 .. -3.85 | -0.47 | +0.53 | -3.68 .. -3.90 |
| canonical | K2 | 13, 13, 14, 13 | +0.21 .. -0.18 | +0.23 | +0.98 | -2.15 .. -2.35 |
| canonical | GM | 9, 10, 8, 9 | -1.18 .. -1.60 | -1.65 | +1.85 | -4.18 .. -4.38 |
| alt | **core, additive** | 12, 13, 11, 12 | **-1.51 / -1.69, -1.76 / -1.93** | -0.39 | +0.85 | **-3.30 / -3.38, -3.43 / -3.51** |
| alt | core, L | 8, 9, 8, 8 | -3.77 .. -4.13 | -0.50 | +0.66 | -4.09 .. -4.31 |
| alt | K2 | 14, 13, 14, 13 | -0.23 .. -0.61 | +0.19 | +1.10 | -2.63 .. -2.84 |
| alt | GM | 7, 7, 7, 7 | -1.51 .. -1.93 | -1.60 | +1.90 | -4.49 .. -4.71 |

The core cures what MMR1 located (G-OUT-M3, G-MID-T3 +4.67 -> +0.60, G-MID-b, G-OUT-b), but it overshoots the
all-cluster outer stack G-OUT-all in every cell and every bracket, and on alt also G-OUT-Mall (-2.57 .. -2.82), G-OUT-T2
and at f* 0.0615 G-OUT-M2. The base passes G-OUT-all (+0.82) and so does the law alone (-0.97): the core breaks it.

P2 (information only; fit on G13a canonical h0672 f* 0.034): the best grid point eta 8, s 2 still fails G-OUT-all on
its own cell (14/15). Predicted from it: X-COP +0.051 / 0.077 FAIL canonical, +0.004 / 0.059 PASS alt; SLACS Chabrier
z -2.35 / -1.79 UNDER. No grid point passes all 15 keys on the fitting cell.

## Controls (must not break; the law alone as reference)

| control | law alone | core (gated) | MUTATE (core forced into galaxies) |
|---|---|---|---|
| G10a (line 0.0660) | 0.05409 / 0.05372 PASS | identical | additive 0.1618 / 0.1645, L 0.1730 / 0.1752: **BITES (FAILS)** |
| KiDS RAR (line 94.98) | 268.58 / 207.79 FAILS | identical (dchi2 0) | +38.4 / +85.2 (L +739 / +859) |
| KiDS G11a W1 (line 73.68) | 113.74 / 126.79 FAILS | identical | 375.0 / 440.5 (L 3126 / 3273) |
| raw K1000 W1 | not run: no KiDS bin gated on, identical by construction (Lean `gate_zero_model_eq`) | | |
| HUDs (G10c) | no HUD gated on: identical | | |
| G-MID-b | +3.04 (fails) | +0.71 .. +1.03 pass | |
| G-OUT-all | -0.97 pass | **-2.88 .. -3.51 BROKEN** | |

The law alone already fails the KiDS RAR and G11a W1 rows; the core leaves them as they are.

## Plain summary

A gated core is not something (A) can make, so it was tested as a new assumption. The gate works where it was set:
a central-potential threshold at the deepest SPARC galaxy keeps every galaxy, KiDS bin and HUD unchanged, while forcing
the same component into galaxies breaks SPARC badly. Fitted on X-COP, the component wants to be large (about 10 times
the baryons within R500, or 5 as a law source) and spread over half a megaparsec or more, not a tight core. Carried to
the other data without refitting, it moves SLACS about halfway at Chabrier (still short) and fixes the clusters' top
mass tercile, but it then overshoots the all-cluster outer stack in every cell. Many lower-mass clusters lie below the
galaxy threshold and stay unfixed; those above it overshoot. A single gated component does not put the right amount
in both the massive cores and the cluster stack at once.

## Checks

| check | result |
|---|---|
| K0-SLACS (SLX1 medians of F_* B) | 0.5367 / 0.5588, 0.8571 / 0.8836: PASS; SLX1's K0a-d PASS |
| K0-KiDS | rule-6 199.1117588282 / 195.8266541520 PASS; law alone 113.736 / 126.795 PASS |
| K0-G13a | base M3 4.408134 / 4.073681 PASS; LAW cells equal MMR1's to 0 (f* 0.034, 0.0615) |
| K0-X-COP | base line 0.01289 PASS; this lane's 35 rows equal the chain's rows exactly; d formula to 1e-16 |
| K0-SPARC | MMR1 median R 0.9824 / 0.9043 PASS; DCS1's law-only G10a rms and KiDS RAR chi2 exact |
| K-zero | eta = 0 gives the law-only numbers exactly (G10a, KiDS RAR, X-COP, G13a all keys) |
| K-cyl, K-Phi | Hernquist cylinder to 2e-7; Phi(0) = G M / a to 5e-7 |
| MUTATE | G10a 0.162 / 0.164 > 0.0660 on both footings: BITES |
| Lean `CCC1.lean` | 10 theorems (gate_zero_model_eq, eta_zero_model_eq, hern_nonneg, hern_le_one, frac_mono, hern_mono, core_bounded, budget_sufficient, threshold_excludes, gate_on_raises), standard three axioms, 0 sorry, 0 warnings (`ccc1_axioms.out`); twin `mutate/CCC1_MUTATE.lean` exit 1 (`ccc1_mutate_lean.out`); built with `build_ccc1.sh` standalone, lakefile not edited |
| peak RSS | KiDS 1.56 GB; main 0.13 GB; chain < 0.1 GB per worker |

## Files

`ccc1_main.py` / `.json` / `.out` (gates, fit, SLACS, G10a, KiDS RAR, MUTATE, P2 predictions); `ccc1_clusters.py` /
`.json` / `.out` (G13a K0s, core runs, P2 grid); `ccc1_cluster_brackets.py` / `.json` / `.out` (K2, GM on G13a);
`ccc1_kids.py` / `.json` / `.out` (G11a W1); `CCC1.lean`, `mutate/CCC1_MUTATE.lean`, `build_ccc1.sh`; `run_*.txt`.

## Limits

- The gate is a new assumption; this says where a component would have to sit, not that (A) makes it.
- Spherical, isolated law, no external field. KiDS stacks carry no sizes; their gate comes from the SLACS line.
- The remainder of the 5.41 share is not laid out or graded. X-COP's own M_b(<r_ta) was not computed (D2).
