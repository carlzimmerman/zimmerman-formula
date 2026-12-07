PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA12 result: the second DS grader repair fixed T2 (for DS2), T5 and the solver, but T6 still does not bite

Criteria, diagnosis and code: `CRITERIA.md`, `DIAGNOSIS.md`, `pa12.py`, committed alone first (9de1224045), before any
DS residual on SPARC. Run: `pa12.py MUTATE`, then `pa12.py ALL` -> `pa12_A.out` / `pa12_A.json`, `cache/`, `twin_*.json`,
`run_*.log`. Post-result information: `pa12_info.py` -> `pa12_info.out` / `.json`. Lean: `PA12.lean` exit 0,
`PA12_MUTATE.lean` exit 1 (`compile*.txt`).

## Word (both footings; halo rows use no a0): NOT EVALUABLE (grader not trusted)

**The exact remaining failure is T6, the cross-section twin.** On real half A, DS2 M-Du none at zero scatter, sigma x 10
moves the free-Upsilon pooled rms from 0.0968 to 0.0986, a 1.9 % move against the 5 % rule. Every other trust check now
passes. No DS word is read, the Monte Carlo was not run, and half B stays unread.

| check | result |
|---|---|
| S1 fast solver vs exhaustive search, 160 random cases (>= 159) | PASS 160 / 160 (MUTATE twin, offset window -4..0: 7 / 160, bites) |
| S2 independent ODE (DOP853) at 40 adopted roots (<= 0.01) | PASS, worst 0.0064 |
| T1 zero cross section returns D (1e-6) | PASS (0.0, none and AC) |
| T2 >= 99 % matchings solved, per row | DS2: 8 / 8 rows PASS (99.89 to 100 %). DS1: 8 / 8 rows FAIL (89.9 to 94.5 %), every unsolved case "no converged root" (a few AC cases: root rejected by the sanity filter) |
| T3 mock recovery +- 0.03 | PASS: 0.118 vs 0.107 (0.10), 0.192 vs 0.193 (0.20), 0.277 vs 0.280 (0.30) |
| T4 planted pass, G* | PASS: free 0.0191 at U 0.50; fixed-Upsilon 0.0194 |
| T5 planted fail (halo +0.5 dex), G* | PASS (it FAILS G*): free part still 0.0516 at U 0.70, fixed-Upsilon 0.1167 |
| T6 twins move rms >= 5 % | FAIL: sigma x 10 1.9 %; c +0.3 dex 53.7 % (bites); abundance +0.3 dex 37.5 % (bites) |

## What the repair did

- **T2, the solver.** PA10's unsolved cases came from branch mixing at a fold of the mass condition, a 100 kpc radial
  grid that clipped r1, and no validity check on roots (`DIAGNOSIS.md`). With 2-D cell bracketing, a 1000 kpc grid and
  r1 <= r200, DS2 solves 99.89 to 100 % (PA10: 18 to 86 %).
- **T2 for DS1.** DS1 still leaves 445 to 818 of 8099 cases per row unsolved. They sit in bulge- or baryon-dominated
  discs (NGC7814, UGC03546, NGC3521, NGC2903, NGC5033, UGC06973, UGC08699, and others at high Upsilon), where no
  candidate polishes to a root. Pre-freeze least squares left max residual 2e-3 to 0.18 there. The fast and exhaustive
  searches agree on every sampled case, so this reads as no isothermal matching for constant 1 cm^2/g in those discs,
  not as a solver miss (not proved). T2 is kept as written, so the DS1 rows are NOT EVALUABLE row by row.
- **T5, the gate.** The free per-galaxy Upsilon absorbed the +0.5 dex halo mass. The joint gate G* adds rms at fixed
  Upsilon 0.5 <= 0.0660, and the planted fail now fails, by its fixed-Upsilon part only (0.1167).
- **T6, not fixed.** The twin now runs on solved matchings rather than the D fallback (91.5 % solved for the x 10
  twin, 690 cases on the fallback, all in 14 bulge or massive discs), and the model curve moves. The pooled rms still
  hardly moves.

## Why T6 still does not bite (POST RESULT, information only; `pa12_info.py`; no word changed)

DS2 M-Du none, zero scatter, base vs sigma x 10:
- The halo acceleration at the data radii (Upsilon 0.5) moves by a median 0.060 dex per galaxy; the total acceleration
  by 0.033 dex; more than 0.03 dex in 53 % of galaxies.
- Free-Upsilon rms: 0.0968 -> 0.0986 (1.9 %). Fixed-Upsilon rms: 0.1737 -> 0.1752 (0.8 %).

So the cross section does enter the compiled curves at about the size of a core change. But both curves sit far from
the data, at about 0.10 dex free and 0.17 dex fixed, so the pooled rms is dominated by misfit that the cross section
does not touch, and the free Upsilon absorbs part of what it does touch. Read both ways at equal strength:
- **Grader reading.** A 5 % rms rule cannot show that the cross section enters when the model misses by about 0.1 dex
  for other reasons. T6 tests rms sensitivity, not compiler sensitivity.
- **Dark-medium reading.** On these galaxies, in this class, the cored inner region is not where DS misfits. Changing
  the cross section tenfold does not change how badly the row fits.

## Information only (no word; the grader is not trusted)

Zero-scatter rows: free-Upsilon rms / U, then fixed-Upsilon rms; the 0.0660 line. D on the same row beside.

| row | none | AC |
|---|---|---|
| DS1 M-DM | 0.1126 / 0.42, 0.1927 (D 0.1115) | 0.1170 / 0.30, 0.2261 (D 0.1141) |
| DS1 M-Du | 0.0971 / 0.56, 0.1691 (D 0.0956) | 0.0970 / 0.34, 0.1912 (D 0.0904) |
| DS1 B-DM | 0.1061 / 0.43, 0.2113 (D 0.1180) | 0.1089 / 0.30, 0.2375 (D 0.1194) |
| DS1 B-Du | 0.0912 / 0.60, 0.1883 (D 0.1012) | 0.0906 / 0.37, 0.2040 (D 0.0938) |
| DS2 M-DM | 0.1119 / 0.44, 0.2019 (D 0.1115) | 0.1141 / 0.30, 0.2660 (D 0.1141) |
| DS2 M-Du | 0.0968 / 0.57, 0.1737 (D 0.0956) | 0.0912 / 0.37, 0.2218 (D 0.0904) |
| DS2 B-DM | 0.1189 / 0.43, 0.2505 (D 0.1180) | 0.1198 / 0.30, 0.3117 (D 0.1194) |
| DS2 B-Du | 0.1026 / 0.56, 0.2146 (D 0.1012) | 0.0949 / 0.35, 0.2639 (D 0.0938) |

- No DS row comes under 0.0660 on either part of G*. The lowest is 0.0906 free (DS1 B-Du AC, a T2-failing row); the
  lowest fixed is 0.1691.
- Even fully solved, DS rows sit within about 0.01 of the D (NFW / AC) halo on the same row.
- On the g_b < 0.1 a0 subset the rows read 0.130 to 0.187 (free).
- **Form B graded by G* (like for like).** Canonical: free 0.050746 at U 0.57, PASSES T2.SPARC; fixed-Upsilon 0.1195;
  G* FAILS. Alt: free 0.051658 at U 0.52, PASSES; fixed-Upsilon 0.1056; G* FAILS. Subset: 0.0769 / 0.1153 and
  0.0788 / 0.1178. **The fixed-Upsilon part of G* fails the record's own law on half A**, so G* with the 0.0660 line
  reused is a gate that form B does not pass either. G* was frozen without this number, and the result is reported as
  it fell. Any future use of G* as a word-bearing gate needs its own line, set before seeing the candidates.
- **The outside claim**, not verified and not adopted: an isothermal Jeans SIDM benchmark at 3 cm^2/g with full
  M200 / c200 scatter gives 0.167 dex scatter. The Monte Carlo was not run, so there is no like-for-like number here. The
  nearest record numbers are the DS2 zero-scatter rows, which read 0.091 to 0.120 free and 0.174 to 0.312 at fixed
  Upsilon 0.5. These are rms of log g residuals at zero halo scatter, not a scatter of halo draws, so they are not the
  same quantity.

## Owner's condition

The medium must be unlike baryonic matter. DS meets this if its scattering mediator is not a standard-model field and
it is no mirror copy of ordinary matter; that is a stated property of the class, as in PA7 / PA10.

## Open

- A T6 that tests compiler sensitivity directly, for example the median |Delta log g| of the model at the data radii
  against a frozen floor, would bite here (0.033 dex total, 0.060 dex halo). It would have to be frozen in a new lane
  before any DS row is read, since this lane has now seen the numbers.
- A word-bearing fixed-Upsilon line would need setting blind; form B fails 0.0660 at fixed Upsilon.
- DS1's no-matching discs need a stated rule in the class (for example "the halo stays NFW where no isothermal
  matching exists") before DS1 rows can be evaluable.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
