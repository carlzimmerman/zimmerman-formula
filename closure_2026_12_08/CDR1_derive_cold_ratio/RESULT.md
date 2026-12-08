# CDR1 result: NO ROUTE ON RECORD, both footings. None of the 31 frozen formulas gives 5.41

Criteria: `CDR1_CRITERIA.md`, committed alone (45d7b8a4d3) before the script and before any number. Both footings,
never pooled. Information only: adopts nothing, changes no gate word. kappa = 1/2 and 5.41 FITTED. No fetch.

## Lane word

**NO ROUTE ON RECORD on canonical, NO ROUTE ON RECORD on alt.** 0 of 31 formulas land within 2 x 0.065 of R_fit
(5.410 / 5.412) on either footing. The cold-to-baryon ratio stays fitted: an initial condition, as the R541 note said.
Today's record still has no positive property that separates cold dark energy from relabelled cold dark matter.

## The five primaries (factor-free statements)

| primary | postulate | R canonical | R alt | off by (canonical / alt, in sigma_R = 0.065) |
|---|---|---|---|---|
| P1 | all matter's field at the Hubble radius = a0 | 4.808 | 6.026 | -9.3 / +9.4 |
| P2 | same, self-consistent flat | 4.911 | 5.901 | -7.7 / +7.5 |
| P3 | cold = the law's phantom of the cosmic baryons | 1.961 | 2.197 | -53 / -49 |
| P4 | rho_c = kappa rho_DE today (flagged epoch-dependent) | 6.955 | 6.961 | +24 / +24 |
| P5 | 1 + R = turnaround contrast 9 pi^2 / 16 | 4.552 | 4.552 | -13 / -13 |

P1 and P2 also predict Omega_m: 0.286 / 0.346 (P1) and 0.291 / 0.339 (P2) against the fit's 0.315. The two footings
fall on opposite sides of the fit, so the a0 condition cannot hold on both; it is the old coincidence
a0 ~ (1/2) Omega_m c H0 and depends on which a0 is used.

## Nearest misses among the variants (not landings; tuned factors, look-elsewhere only)

- P3 with s = 2 pi at the Hubble radius: 5.562 canonical (2.3 sigma high, outside the band), 6.163 alt.
- P5 with R = 9 pi^2 / 16: 5.552 (2.2 sigma high), both footings. This is the number the record calls the
  background-fixed 5.562, by coincidence.
- P3 with s = 2 pi at the de Sitter radius, alt: 5.564 (2.3 sigma).

Look-elsewhere: 31 formulas, chance landing per formula 0.0141 (ratio log-uniform on [1, 30]), expected chance
landings 0.44. Seeing none is ordinary.

## Controls

| control | canonical | alt |
|---|---|---|
| K1 units: a0 at kappa 1/2 from the inputs | 9.3599e-11 (PASS, 0.004 % off) | same inputs, PASS |
| kappa_eff = a0 / (c sqrt(G rho_DE)) | 0.50002 | 0.60426 |
| MUTATE (R_fit doubled): landings / word | 0 / NO ROUTE ON RECORD | 0 / NO ROUTE ON RECORD |
| Lean `CDR1.lean` (5 primaries per footing + count, integer twins x 1e4) | exit 0 | |
| Lean mutant `CDR1_MUTATE.lean` | exit 1 | |

MUTATE does not change the word, as the criteria allow when nothing lands in the mutated band either (nearest:
P1 s = 2 at the Hubble radius, 10.62 against 10.82 canonical).

**Departure D1 (Lean mutant only, after the first run).** The frozen mutant (landing inequality reversed) cannot
fail when no primary lands: every test is false either way. It exited 0 on the first run. The mutant now claims the
first primary (P1 canonical) lands, and exits 1. The script was re-run; `cdr1.out` is byte-identical to the first
run. No number, word or formula changed.

By-hand guess (in the criteria): NO ROUTE for the primaries, the P5 variant 9 pi^2 / 16 near but outside. Right.

## Post hoc (labelled; not graded, not a derivation)

P2 would land at kappa_eff = 0.552 (both footings): about midway between the two footings (0.500 / 0.604). That is tuning kappa to
5.41, which the guard forbids; it is recorded only so no later lane reads it as new.

## Files

`cdr1.py` (sympy, run once plus the D1 re-run), `cdr1.json`, `cdr1.out`, `CDR1.lean`, `CDR1_MUTATE.lean`,
`CDR1_lean.out`, `CDR1_MUTATE_lean.out`. Run: `nice -n 10 python3 -I -B cdr1.py`, then `lean CDR1.lean`.
