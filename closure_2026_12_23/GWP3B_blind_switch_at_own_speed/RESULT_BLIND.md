# GWP3 blind second program: result (the switch speed falls as H0/H(z))

2026-12-23. Cold dark energy, never a particle. **I knew my own GWP2B numbers before I began,** and what the GWP3 page says about GWP2's first grade. Of GWP3 I opened the frozen page only, and saw no number of the lead's. Programs: my GWP2B ones with one change, s_c(z) = s_c(0) H0/H(z) in the push and in the loss. tau 2 Gyr, y0 0.08, power 8. Two settings are two tries; OWN is the one that counts.

## Words

| setting | footing | clusters | galaxies | word |
|---|---|---|---|---|
| **OWN**, 472.7 km/s today | canonical | FITS | HOLDS | **WINDOW, on a line** |
| **OWN**, 571.3 | alt | **SHUT** | HOLDS | **NO WINDOW** |
| SCALED, 206.8 | canonical | FITS | HOLDS, just | WINDOW, on a line |
| SCALED, 250.0 | alt | FITS | HOLDS | WINDOW, on a line |

## Clusters (C = real minus run, in errors; plus too light; 20,000 + 4,000 shells; histories 0.4 / 0.25 / 0.6)

| setting, footing | C at 100 kpc | X-COP alone, 100 | CLASH alone, 100 | C at 300 kpc |
|---|---|---|---|---|
| OWN canonical | +2.49 / +4.21 / +0.75 | +2.33 / +2.93 / +2.69 | +1.20 / +3.03 / -1.62 | +1.95 / +2.61 / +1.14 |
| OWN alt | +5.99 / +6.05 / +6.12 | +5.89 / +5.26 / +6.65 | +2.59 / +3.31 / +2.02 | +5.56 / +5.51 / +5.76 |
| SCALED canonical | -0.62 / +0.68 / -4.16 | -0.95 / -0.09 / -3.61 | +0.07 / +1.05 / -2.29 | +1.48 / +2.24 / -0.82 |
| SCALED alt | -0.57 / +0.73 / -4.22 | -0.86 / -0.04 / -3.64 | +0.06 / +1.08 / -2.34 | +1.40 / +2.26 / -0.82 |
| control, both footings | -0.87 / +0.53 / -4.35 | -1.14 / -0.30 / -3.75 | -0.09 / +1.05 / -2.4 | +1.51 / +2.24 / -0.9 |

- **OWN on alt:** the X-COP kind settles onto the law in all three histories (ln K/K_law at 100 kpc -0.15, +0.01, -0.34; s 49 to 184 km/s). The CLASH kind does not settle (about +1.1).
- **SCALED is nearly the control:** the switch opens so early that these clusters are ordinary halos.

## Galaxies (runs of 12 on the law; worst miss, log10 of pull over law, always at the outer radius R)

| mass, Msun | OWN canonical | OWN alt | SCALED canonical | SCALED alt |
|---|---|---|---|---|
| 1e9 | 12, +0.062 | 12, +0.076 | 12, +0.051 | 12, +0.053 |
| 1e10 | 12, +0.072 | 12, +0.058 | 12, +0.060 | 12, +0.061 |
| 1e11 | 12, +0.098 | 12, +0.079 | **10**, +0.138 | 11, +0.130 |

## What turns the windows (only the shell number was tried)

- **OWN canonical:** FITS at 18,000, 20,000 and 40,000 shells, **CANNOT TELL at 22,000**, because X-COP alone at history 0.6 reads +3.15 (+2.84, +2.69, +2.30 at the others; the line is 3). History 0.4 passes at all four; history 0.25 never does (C +4.2 to +4.3). So the second history it needs is always 0.6. From the same runs, 150 and 200 kpc, masses 20 per cent lower, stars twice and common error 0.3 all keep FITS.
- **SCALED:** galaxies at 1e11 with 3,000 / 4,000 / 6,000 shells: canonical 10 / 10 / 12, alt 12 / 11 / **9**. So 6,000 shells turn alt to FAILS. The clusters are far from their lines.

## Known answers

- (a) Fall off, s_c 250, against GWP2B. Compiled with exact arithmetic, one cluster and one galaxy come back **exactly: PASS.** In the fast build used for voting the galaxy is the same, but the four clusters are **not back to 1e-9: FAILED.** Rounding differs and orbits cross: single snapshots differ by up to 62 per cent, C at 100 and 300 kpc by at most 0.1.
- (b) Switch speed as called from both programs at redshift 0, 1, 3 against the formula: PASS, 12 of 12, gap below 1e-11. OWN canonical 472.7, 263.7, 103.4 km/s.
- (c) Sabotage, ten times the speed (8,000 + 2,000 shells): SHUT in all four, C +8.6 to +9.4. Caught.
- The control reads FITS on both footings (GWP2B's stored runs; the switch does not enter them).

## What I would attack

**OWN's canonical window sits beside a cliff.** At 473 km/s X-COP clusters stay stirred; at 571 they fall onto the law. The speed is 21 per cent apart and a0 differs as well. Even on canonical X-COP clusters are too light in every history (+2.3 to +2.9 alone), so the fit leans on the line, not on agreement. I did not test how far above 473 the cliff is.

## Not done

Groups, 3e11 Msun, width in tau or speed, sideways motion 0.2, shell numbers on alt clusters.

Files: `PLAN.md`; `shell.c`, `model.py`, `grid.py`, `score.py`, `scatter.py`; `gal.c`, `galrun.py`, `galgrade.py`; `known.py`, `strict.py`; `*.sh`; outputs `*.out`.

Termination line: GWP3B; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled
