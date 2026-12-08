# CDR1 frozen criteria: can the cold-to-baryon ratio 5.41 be derived from the dark-energy sector?

Committed alone, before any CDR1 script or derivation number. Information only: adopts nothing, changes no gate
word. kappa = 1/2 and 5.41 are FITTED. Both footings, never pooled. No new fetch. The cold component is called
cold dark energy. The SM bridge stays walled: no fine-structure or particle-mass expressions are tried.

## 0. Question

Carl's form B carries a pressureless component at R = Omega_c / Omega_b = 5.410 (canonical) / 5.412 (alt), fitted to
the CMB (F1A, `closure_2026_11_07/F1A_primary_cmb_audit/RESULT.md`, G3 row). Can R follow from the dark-energy sector
(a0 = kappa c sqrt(G rho_DE), rho_DE constant, kappa) plus a stated physical postulate, rather than being fitted?

## 1. Routes already on record (not re-run; listed with their fate)

| route | lane | fate on record |
|---|---|---|
| R as an integration constant of the adopted action (clock charge) | R541 NOTE (closure_2026_11_10) | NOT DERIVED; FREE (primordial initial condition) |
| clock-matter coupling | R541A | EXCLUDED / EXCLUDED |
| early potential V(tau) | R541B | TRADES / TRADES |
| Gauss-Bonnet source (made in inflation) | R541C | EXCLUDED / EXCLUDED |
| baryon-current co-genesis | R541D | EXCLUDED / EXCLUDED |
| B-L escape | R541E | EXCLUDED / EXCLUDED |
| relation hunt, 1,084 pure + 2,856 cosmological expressions | R541 NOTE | 5 hits vs 5.35 expected; 3 vs 5.35 (chance level) |
| law's own halo cap, 16 native scales; cosmic Verlinde-type | R541 NOTE | none matches; 745 / 900 Mpc; hand 2.41 |
| amount from the fold | OUT3 | AMOUNT NOT DERIVED (misses by 18.5 band widths) |
| epoch fixing the amount; formation ledger; residual history | FINAL2 / FINAL15 / FINAL7F | NO POWER; FAILS / FAILS; NO STRUCTURE |
| older no-go / chance-level scans | CFG288 A2, C2, CFG360, CFG642 | NO-GO; CHANCE-LEVEL |
| Path A two-phase dark medium (amount, scale, decay, mixed cold) | PA1, PA2, PA4, PA13, PA20, PA21 (particle_path_a/) | no single mass; PA4 CONTRADICTED / CONTRADICTED; PA21 FAILS THE FOREST, NO CANDIDATE |

Nothing below repeats these. The new candidates use only the a0 relation, the law nu(y) = 1/2 + sqrt(1/4 + 1/y),
flat FRW, and the turnaround structure behind rule 6.

## 2. Inputs (on record, per footing)

- F1A B2 best fit: omega_b 0.02236 / 0.02234, omega_c 0.1209 / 0.1209, h 0.674 / 0.674. R_fit = 5.410 / 5.412.
- Omega_b = omega_b / h^2; Omega_L = 1 - (omega_b + omega_c) / h^2 (flat, radiation neglected today).
- a0: 9.3603e-11 (canonical) / 1.1312e-10 (alt) m s^-2. H0 = 100 h km/s/Mpc. c, G in SI.
- Measured uncertainty: sigma_R = 0.065 (Planck's standard 5.364 +- 0.065 on record, R541 NOTE line 39; F1A states
  none). LAND means |R_pred - R_fit| <= 2 sigma_R = 0.130, per footing.

## 3. Frozen candidate list (5 primaries, 31 formulas in all)

Notation: g_H(X) = (1/2) Omega_X H0 c is the Newtonian field of a uniform density Omega_X at the Hubble radius c/H0;
at the de Sitter radius c/(H0 sqrt Omega_L) it is g_H(X) / sqrt(Omega_L). s is a numerical factor on a0.

- **P1 cosmic a0 condition (all matter, measured Omega_L).** Postulate: the mean Newtonian field of all matter at the
  Hubble radius equals the law's scale: g_H(m) = s a0. Then Omega_m = 2 s a0 / (c H0), R = Omega_m / Omega_b - 1.
  Primary s = 1, Hubble radius. Variants: s in {1/(2 pi), 1/2, 1, 2, 2 pi} x radius {Hubble, de Sitter}: 10.
- **P2 same, self-consistent flat.** Omega_m = 2 s kappa_eff sqrt(3 (1 - Omega_m) / (8 pi)), with
  kappa_eff = a0 / (c sqrt(G rho_crit Omega_L)) fixed per footing from the inputs; R = Omega_m / Omega_b - 1.
  Primary s = 1. Variants: s in the same 5 values: 5.
- **P3 cold dark energy = the law's phantom of the baryons at the cosmic scale.** Postulate: the cold component is the
  law's extra field of the cosmic baryons, R = nu(y) - 1 with y = g_H(b) / (s a0). Primary s = 1, Hubble radius.
  Variants: s 5 values x radius 2: 10.
- **P4 fixed share of dark energy today.** Postulate: rho_c = f rho_DE now, R = f Omega_L / Omega_b.
  Primary f = kappa = 1/2. Variants: f in {kappa, kappa^2}: 2. Flag on record before any number: a present-day ratio
  of a diluting and a constant density cannot be a law (it holds at one epoch only); P4 can at most be COINCIDENCE ONLY.
- **P5 turnaround (rule 6's structure).** Postulate: the matter in a halo per unit baryon equals the spherical-collapse
  density contrast at turnaround in an Einstein-de Sitter background, (3 pi / 4)^2 = 9 pi^2 / 16, so
  1 + R = 9 pi^2 / 16. Variants: identification {1 + R, R} x contrast {9 pi^2 / 16 (turnaround), 18 pi^2 (virial)}: 4.

Total formulas tried: 10 + 5 + 10 + 2 + 4 = **31**. No formula is added after the first number. Primaries are the
five factor-free statements above; every other formula is a variant and counts only for look-elsewhere.

## 4. Words (per footing, then lane word)

- **DERIVED**: a PRIMARY lands on both footings AND (i) it follows from an equation on record or the stated postulate
  with no number tuned to 5.41, AND (ii) it names a second number not used in its construction (e.g. R at another
  epoch, a0's normalisation, Omega_m) that is checked against a number on record within that number's stated error.
- **COINCIDENCE ONLY**: any formula (primary or variant) lands but DERIVED fails; recorded with the look-elsewhere
  count: 31 formulas, chance per formula p = 2 * 0.130 / (5.41 * ln 30) for a ratio log-uniform on [1, 30], expected
  chance landings 31 p.
- **NO ROUTE ON RECORD**: no formula lands on either footing.
- Lane word: DERIVED only if DERIVED on both footings; otherwise COINCIDENCE ONLY if any landing on either footing;
  otherwise NO ROUTE ON RECORD. Per-footing words reported separately.

## 5. Method and controls

- One sympy script `cdr1.py`, run once (nice), writes `cdr1.json` / `cdr1.out`: each formula symbolically, then
  numbers per footing; per-formula LAND flags; word.
- K1 (units): a0 = kappa c sqrt(G rho_DE) with kappa = 1/2 must return a0 within 1 % of 9.3603e-11 on the canonical
  inputs; else NOT EVALUABLE.
- MUTATE: replace R_fit by 2 x 5.41 in the landing test; the word must change if any formula lands, and must stay NO
  ROUTE if none lands within the mutated band (reported either way).
- Lean certificate `CDR1.lean` on integer twins (values x 1e4) of every primary's landing test and the lane word:
  exit 0; mutant `CDR1_MUTATE.lean` with the landing inequality reversed: exit 1.
- By-hand guesses recorded in RESULT.md only after the run is NOT allowed; guesses (if any) go in this file. Guess:
  NO ROUTE ON RECORD for the primaries; the P5 variant R = 9 pi^2 / 16 near but outside the band.
