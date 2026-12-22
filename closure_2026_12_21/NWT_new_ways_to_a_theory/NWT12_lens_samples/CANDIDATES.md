# NWT12 CANDIDATES: why form B fits one isolated-lens sample and fails another

Committed alone, before any new number. Spec: `../AMENDMENT_NWT8_17_A1.md` ("New NWT12") and sections 2 and 3 of
`../FROZEN_CRITERIA_NWT8_17.md`. Information only: adopts nothing, moves no gate word; the rule on which data the gate uses
stays. kappa = 1/2, 5.41 and L* FITTED. Footings canonical (a0 9.3603e-11) and alt (1.1312e-10 m/s^2), never pooled.

NOT BLIND: every stored number quoted below was read first. New here: the two samples on one footing, one switch at a time.

## 0. Record check

Single repairs of the KiDS row were tried in LIP1, LIP2, LSI1, MMR1, HFG1, KLG1, ISO1, RAW11, GPC1, G11R1, GLX1, WEB1, EFG1,
CRL1, TAE1, FXG11, KSI1, KSI2, KSY1, RHOC2/G11a and QW11. None puts the KiDS stack and Li et al.'s stack on one footing and
switches the differences between them. So the word is not ALREADY DONE.

## 1. The two samples and the record's numbers (log10 data / model; canonical / alt)

| | sample K: KiDS-1000 isolated (Brouwer et al. 2021), 181,477 lenses, 4 mass bins | sample S: Li et al. 2026, 1-Mpc spectroscopic veto, 66,218 lenses, one stack |
|---|---|---|
| 0.5-1.1 Mpc (G1M) | +0.185 / +0.181 | +0.002 / -0.003 |
| 1.3-2.7 Mpc (G3M) | +0.273 / +0.272 | -0.027 / -0.028 |
| chi2 | 199.1 / 195.8 on 48 (line 73.68) | 27.0 / 19.7 on 15 (words SPLIT) |

Sample S's lens masses are not published; LIP1 rebuilt them from the DESI DR1 group catalogue (265,669 lenses).

## 2. One footing

Same radius groups (0.08-0.13, 0.15-0.25, 0.28-0.45, 0.5-1.1, 1.3-2.7 Mpc), same estimator (GLS amplitude per group with that
sample's covariance), same model code (ISO1's harness with rule 6, variant c). Model form on both: lens term plus the host term
at c_F 0.013, no neighbour term (LIP1's form). LCDM beside it: LIP2's line L3 (Moster relation, 0.15 dex scatter, NFW cut at
R200c, two-halo term, host term, catalogue masses) with the same code on both samples.

Disagreement per group: D = log10(A_K) - log10(A_S), error from both covariances (between groups too). T = D C^-1 D on 5 groups.

A switch or set CARRIES the disagreement if |D| <= 2 sigma at G1M and at G3M, and T has p >= 0.01.
Printed beside, always: each sample's own chi2 and groups after the switch, whether K then meets 73.68, and whether the
samples meet by K coming down to form B or by S going up away from it.

## 3. The causes, in order, with sizes

A size comes from a published or stored number, never from a fit of form B. Each is applied the same way to form B and LCDM.

| id | difference | size and source | what would refute it as the single cause |
|---|---|---|---|
| NB | the record's K model has a neighbour term, S's has none | term on / off (ISO1's recount). "Off" is the one footing | D unchanged |
| MASS | the +0.095 dex shift was measured for KiDS LePhare masses against GAMA (EMR1). LIP1 also put it on DESI masses, which already sit +0.067 above KiDS | S's lens masses lowered by 0.067 dex (GPC1: 27,588 matched lenses, median -0.067, NMAD 0.166) | it moves all radii alike, so the inner groups must then still agree |
| MIX | K is cut at log M* 11.0 and split in four; S reaches 12 | K's four bins combined with S's rebuilt mass fractions (above 11.0 goes to bin 4) | a split of S by mass showing no trend |
| WEIGHT | S's stack is weighted; LIP1 used equal weights | weights D_l^p, p set so that the rebuilt mean redshift is the published 0.1941 | the 2-Mpc sample's published 0.2144 missed by the same p by more than 0.02 |
| CUT | K's rule clears 3 Mpc, S's 1 Mpc | S's 2-Mpc veto stack, with its own rebuilt lens population | inner groups off |
| LEAK | K's isolation uses photometric redshifts, S's spectroscopic | Li et al.'s published noisy-minus-spectroscopic profile (their injection test, with covariance) subtracted from K's data; variant: divide by noisy / spectroscopic | LSI1's photo-z twin on KiDS shear; KSI1's matched lenses |
| SAT | K contains satellites, S only group centrals | c_F 0.013 -> 0.141 in K's model (KSI1: 3,879 of 27,588 matched lenses are group satellites). Check: KSI1's measured shift on removing them, -0.112 +- 0.054 dex at G1M | KSI1's matched set M keeps its satellites and shows no gap |
| ZRANGE | K's median lens redshift is near 0.3, S's 0.19 | K at G1M replaced by the z < 0.25 half: -0.047 / -0.046 dex (KSI2). G3M not readable there, left alone | the two halves of KSI2 agree (they do, within 1 sigma) |
| SHEAR | different surveys and calibrations | K lowered by 0.018 dex (the 0 to 4 % range in RAW11's ledger), the closing direction | cross-survey calibration better than 1 % |
| ZERR | redshift errors in radius and critical density | K lowered by 0.010 dex at G1M and G3M (the largest RAW11 sweep value, either catalogue), the closing direction | as printed by RAW11 |
| HOT | hot gas round the lenses | 0.5 M* added to every lens in both samples (record's bracket, not data; form B only, since LCDM's halo mass already holds it) | it moves both samples, so D should hardly change |
| RADII | bin centres against bin averages | model averaged over each bin's area in both samples | D unchanged |
| COV | K's covariance is shape noise only | GPC1's C-AUG (KiDS-1000 recipe) in place of the registered one. Not the gate's covariance | the outer groups still off |

LEAK and SAT overlap (a leaked satellite is both), so no set may hold both.

## 4. Order of work and the words

1. Rebuild S's 1-Mpc and 2-Mpc populations and cache them. 2. Model tables. 3. Each switch alone, from the one footing.
4. Every allowed set of switches; the smallest sets that carry are listed and the number tried is printed.

Words, per footing, for form B:
- **ONE CAUSE FOUND**: one switch alone carries, and no stored test speaks against it as single cause at 2 sigma or more.
- **SEVERAL NEEDED**: no such single switch, but some allowed set carries.
- **REAL CONFLICT**: no allowed set carries.
- **NOT EVALUABLE**: a control fails.

If a single switch carries but a stored test speaks against it, it is named and goes into the SEVERAL count, not ONE. The stored
tests are fixed here: KSI1's M (G1M -0.026 / -0.029 +- 0.07 against the full sample's +0.185 / +0.181, with 14 % satellites and photo-z
isolation) counts against LEAK and SAT; LSI1's photo-z twin (-0.94 sigma, wrong sign) counts against LEAK if the published size
is excluded there at 2 sigma. KSY1's ladder (-0.179 +- 0.026 dex around host-free lenses) is printed as evidence for LEAK.
A word about agreement between samples is not a pass of the gate. LCDM gets the same table and its own reading. If a cause
helps only one of the two models, that is said.

## 5. Controls and mutations

- C1: ISO1's chi2 199.1117588282 / 195.8266541520 reproduced to 1e-9. C2: LIP1's five amplitudes to 1e-3.
- C3: LIP2's stored L3 model on S to 1 %. C4: rebuilt 1-Mpc sample 265,669 lenses exactly.
- C5: a planted D (0.1 dex at G1M) is recovered to 1e-6. C6: GPC1's C-AUG chi2 117.8 / 118.9 to 0.1.
- MUTATE: K's data replaced by model x S's own amplitudes (no conflict planted), and K's outer groups raised by 10^0.6 (conflict
  planted). At least one must change the word; the run exits 1.
- Lean: the two exact statements used (a common factor on data and model leaves D alone; the word rule on the printed numbers).

## 6. Expected, written now

SEVERAL NEEDED 0.55, REAL CONFLICT 0.25, ONE CAUSE FOUND 0.1, NOT EVALUABLE 0.1. MASS should close about a third of the outer gap by moving S
up, not K down. LEAK should be the largest single lever at 0.5-1.1 Mpc. HOT, RADII, ZERR and SHEAR should be small.
