# SFA1 RESULT: a symmetric filter action for the law

**Frozen word: NOT EVALUABLE** on both footings and both members. Control KR failed in stage 2 (peak RSS 3.115 GB
against the frozen 3.0 GB line). Everything below is the reading beside that word, under departures D1 and D2
(`SFA1_DEPARTURES.md`, committed alone after stage 2 and before this file; stage 2's numbers were seen first).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Changes no gate word. Adopts nothing. Non-relativistic only.

## The reading, in one paragraph

The law read on a low-pass-filtered Newtonian potential, with the filter on both the source side and the response
side, comes from an action, adds no propagating field and has no contact instability. Its rows are the action's own:
there is no screen function, so no extra term is left out. On the record's unchanged lines the **local second-order
member (Y1) has NO WINDOW on either footing**: where the pooled band is met the planets fail by 1.8 to 3.5 times.
The **Gaussian member (GA) MEETS EVERY LINE on canonical at one grid length**, ell = 6.49 kAU (0.0315 pc), and has
**NO WINDOW on alt**: its nearest miss holds every row except the sixteen-population band, 1.1911 against a floor
of 1.1917. No grid length earns the word on both footings. It is not a pass.

## The action

    L = rho (v^2/2 - Phi) - (1 / 8 pi G) [ 2 grad Phi . grad phi - |grad phi|^2 - a0^2 Q(|grad K phi|^2 / a0^2) ]

Q' = nu - 1 with the record's nu(y) = 1/2 + sqrt(1/4 + 1/y); K a self-adjoint low-pass filter with one length ell.
Field equations: laplacian phi = 4 pi G rho and Phi = phi_N + K Phi_ph[K phi_N]. With K = 1 it is the record's
QUMOND form. Members: Y1, K^ = 1/(1 + k^2 ell^2); GA, K^ = exp(-k^2 ell^2 / 2). ell FITTED; kernel CHOSEN.

This is the record's 2026-09-04 coherence-length law made symmetric. AX1 set the once-filtered form aside because
it "has no action"; ARA6 graded a fixed length only in v3s's interior shape.

## Rows (stage 2, run once; 17 lengths from 3.16 to 31.6 kAU)

Lines: bins chi2 <= 14.067; Cassini Q2 <= Park's 5.2e-27 s^-2; worst of Earth, Mars, Saturn <= 1; pooled estimator
in Arm A's band, 1.1614 to 1.1814 canonical and 1.1917 to 1.2267 alt, on four populations (S4) and on sixteen (EXT).

| member, footing | ell (kAU) | chi2 | Q2 / Park | worst planet | S4 | EXT | reading |
|---|---|---|---|---|---|---|---|
| GA canonical | 5.62 | 10.63 | 0.496 | 1.30 | 1.1919 | not run | planets and band fail |
| **GA canonical** | **6.49** | **11.73** | **0.325** | **0.845** | **1.1744** | **1.1780 +- 0.0047** | **every line** |
| GA canonical | 7.50 | 13.20 | 0.212 | 0.549 | 1.1544 | 1.1555 | band fails (below) |
| GA alt | 6.49 | 12.92 | 0.380 | 1.03 | 1.2369 | not run | planets and band fail |
| GA alt | 7.50 | 13.43 | 0.248 | 0.670 | 1.2150 | 1.1911 +- 0.0056 | EXT 0.0006 below the band |
| Y1 canonical | 4.87 | 8.12 | 1.31 | 3.53 | 1.1731 | not run | Park and planets fail |
| Y1 canonical | 7.50 | 12.96 | 0.375 | 0.972 | 1.1169 | 1.1192 | band fails (below) |
| Y1 alt | 6.49 | 10.58 | 0.670 | 1.83 | 1.1950 | not run | planets fail |
| Y1 alt | 8.66 | 13.82 | 0.286 | 0.771 | 1.1425 | 1.1242 | band fails (below) |

The full grid is in `sfa1_stage2.out`. EXT was run only where bins, Hees and planets already held, since the word
needs every row.

- **GA canonical at 6.49 kAU:** p = 0.110, inner four / outer three bins 9.16 / 2.57; Q2 0.188 x Hees; planets
  Earth 0.071, Mars 0.663, Saturn 0.845; S4 populations 1.1925, 1.1500, 1.1850, 1.1700. The total Gaussian width
  is sqrt(2) ell = 9.18 kAU = 0.0445 pc. It is the only grid point of the 68 that earns the word.
- **Why Y1 has no window:** its softer kernel needs a longer ell to clear Saturn (first at 7.50 / 8.66 kAU), and by
  then the pooled estimator has fallen under the band (1.117 / 1.143 against floors 1.1614 / 1.1917).
- **SPARC bound (R5, analytic, not re-run):** 2 (ell / R)^2 = 7.4e-6 at the largest ell and R = 80 pc; holds.

## Health rows

As printed by stage 2 the health word is **NOT HEALTHY**: H2 and H3a print FAILS for the Gaussian member, on
double-precision underflow of exp(-k^2 ell^2 / 2). Under D2 (`sfa1_d2.py`, logarithms, nothing else computed):

- H1 convexity: nu - 1 > 0 and d[y(nu - 1)]/dy > 0 on y from 1e-6 to 1e6. Holds.
- H2 filter: 0 < K^ <= 1 for both members. Holds (D2).
- H3a contact speed: zero for both members (GQS1's screen: 0.26 to 0.34 km/s). Holds (D2).
- H3b: growth^2 <= 4 pi G rho0 nu at every k. Holds.
- H3c, GQS1's cold medium (10 K, mu 2.33, n_H2 1e4 cm^-3 and rho0 = T*/(4 pi G)): pressureless growth over the
  Newtonian Jeans rate is 1.22 to 1.26 at k ell = 0.1, 1.06 to 1.10 at k ell = 1, and 1.0000 at k ell >= 10. No
  wavenumber above the law's own Jeans line grows.
- H4: in Y1's local form no field carries a time derivative; the velocity Hessian is the zero matrix (sympy).

**Reading under D2: HEALTHY (NON-RELATIVISTIC)** for both members. Below ell the theory is Newtonian.

## Controls

Stage 1: K0 to K6, MUTATE and TWR1's own KP, K0b, K2 pass (see `sfa1_stage1.out`). MUTATE: the single-Yukawa
(hedgehog) shape at 0.09 pc exceeds the Mars line by 1,838 / 2,245; the symmetric Y1 at the same ell sits at
0.064 / 0.078 of its worst planet line. Stage 2: KR fails (3.115 GB). Lean: `SFA1.lean` exit 0 (row counts
meeting every line: Y1 0 / 0, GA 1 canonical and 0 alt, on Park and on Hees); `SFA1_MUTATE.lean` exit 1.

## Where the by-hand guess was wrong

The criteria guessed a thin Gaussian window near ell 8 to 9 kAU. The planets' floor came out where estimated
(ell about 6.2 / 6.6 kAU), but the band is met only next to that floor, so the canonical point sits at 6.49 kAU
with Saturn at 0.845, and alt has none on this grid. Y1 has none, as guessed.

## Limits

- The lane word is NOT EVALUABLE; the reading is under D1 and D2 and was written after the numbers were seen.
- Non-relativistic only. The relativistic completion is not graded here.
- One grid point on one footing. The grid step is a factor 1.155 in ell, and the band moves by about 0.02 per
  step, so the grid can step over a window or over its absence. A finer grid is an addendum with its own criteria.
- Margins: Saturn at 0.845; S4 0.007 inside the band's top, EXT 0.0034 inside it (0.7 standard errors) on one draw
  of sixteen; chi2 11.73 against 14.07 with 9.2 of it in the inner four bins.
- ell is fitted and the kernel chosen. The member that works is the Gaussian, whose local form needs an
  infinite-order operator; the second-order local member does not work.
- The pair convention (one body of the pair's total mass) is the record's, not re-derived for the filter.
- Outer globular clusters are far larger than ell and see the unscreened law (P4R1: Pal 4's rejection NOT ROBUST).
- DR4's bins fit Newton plus a flat offset (5.14) better than this row; the excess may be contamination.
- Only G2's rows, the Sun's rows and the SPARC bound are graded for this action. No gate word changes; G2 stays
  FAILS for form B as adopted. Whether any screen replaces form B's is Carl's decision.

## What would change the reading

1. A finer ell grid for GA between 6.49 and 7.50 kAU on both footings (alt's miss is 0.0006 on an estimator with
   standard error 0.0056, and alt's S4 and EXT differ by 0.024).
2. A local kernel between Y1 and GA, K^ = (1 + k^2 ell^2 / p)^-p with p >= 2.
3. The relativistic lift: the filter on the preferred frame's spatial Laplacian, and whether the constraint
   elimination keeps the kinetic form congruent to the unscreened one.
4. G6 (outer globulars) graded for this completion.

## Files

`SFA1_CRITERIA.md`, `sfa1.py` (sha256 ceac6b728fc924dc), `sfa1_stage1.out|json`, `sfa1_stage1_MUTATE.out|json`,
`sfa1_stage2.out|json`, `SFA1_DEPARTURES.md`, `sfa1_d2.py`, `sfa1_d2.out|json`, `sfa1_make_lean.py`, `SFA1.lean`,
`SFA1_MUTATE.lean`, `SFA1_lean.out`, `SFA1_MUTATE_lean.out`.
