# MSB1 RESULT: is the filtered phantom's boost kept for moving wide binaries and galaxies?

## Files

- Criteria: `MSB1_CRITERIA.md` (origin 2130c52cfe), frozen and committed alone before any script or number.
- Code: `msb1.py`.
- Runs: `run_msb1.txt`, `run_msb1_MUTATE.txt`.
- Numbers: `msb1.json`, `msb1_MUTATE.json`.
- Certificate: `MSB1.lean`, `MSB1_MUTATE.lean`, from `msb1_lean.py`.
- Superseded runs, kept: `run_msb1_kb2_grid40.txt` (D1) and `run_msb1_kpc_unit_bug.txt` (D3).

Information only: adopts nothing and changes no gate word. G2, G8 and every G row are unchanged. kappa = 1/2, 5.41 and
ell are FITTED. Footings are never pooled. No particle. No fetch.

## Words (graded reading)

Graded reading: c = w; binaries at 370 km/s and r = 5, 10, 20 and 30 kAU; galaxies at 600 km/s and r = 1, 3, 10 and
30 kpc.

| footing | word | cells passing | BB pass | BG pass |
|---|---|---|---|---|
| canonical | **BOOST KEPT IN PART** | 92 of 660 | 212 | 114 |
| alt | **BOOST KEPT IN PART** | 92 of 660 | 212 | 92 |

The surviving cells are exactly the window cells with **lambda_s >= 3.16e-5**: 23 per lambda_s row, at 3.16e-5,
5.62e-5, 1e-4 and 1.78e-4. Every one of them passes.
- Their kappa runs from 1e-12 to 3.16e-7, which is the window's own kappa range at that lambda_s.
- All 92 also pass MSP1's planet rows (joint 92 of 660).

The by-hand guess's word, KEPT IN PART, was right. Its numbers were wrong:
- The guess was lambda_s ≳ 2e-6, about 1/3 of the window, cut by the binaries. In fact the survivors are 14 % of
  the window.
- The binaries cut at lambda_s >= 1.78e-6 (212 cells). The **galaxies set the cut**, one decade higher.

## What the numbers show (canonical; alt is alike)

**Binaries at 370 km/s.** B follows MSP1's tidal multiplier in shape:

| lambda_s | B at 5 to 30 kAU |
|---|---|
| ≲ 1e-9 | 0.0000 to 0.03: the boost is almost wholly removed |
| 3.16e-7 | 1.35 to 1.75: resonance |
| >= 1.78e-6 | within 0.10 of 1 (alt 1.0986 at 30 kAU) |
| >= 1e-5 | within 0.016 of 1 |

**Galaxies at 600 km/s.** Three regimes:

1. **Low lambda_s (<= 1e-7, 353 cells).** The band's negative rho~ protects large radii: B = 1.000 at 10 to 30 kpc and
   0.99 at 3 kpc. At 1 kpc the boost drops to B = 0.70 to 0.95 (0.74 to 0.90 alt). This is where k^2 v^2 K is
   comparable to |rho~| (|s| ≈ 2). The binaries fail here anyway.
2. **Middle band (lambda_s 1.78e-6 to 1.78e-5).** V crosses zero inside the galaxy range: 1/k_c = 0.81 kpc x
   (1.78e-6 / lambda_s)^(-1/2), i.e. 0.8 to 2.5 kpc. The resonance lies there too. B swings from -0.47 to 2.2 between
   radii, so the boost is lost and sometimes reversed.
   - Converged: doubling the grid on 18 cells per footing in this band moves B by at most 3.7e-4.
3. **lambda_s >= 3.16e-5.** |B - 1| <= 0.05 at every galaxy radius. The cell passes.

## Information (not graded)

| reading | canonical | alt |
|---|---|---|
| c = 0.5 | 92 | 92 |
| c = 1 | 69 | 46 (lambda_s >= 1e-4) |
| binaries and galaxies at 300 km/s | 139 (lambda_s >= 1e-5; BG 448) | 115 (lambda_s >= 1.78e-5) |
| galaxies at 1,000 km/s | 92 | 46 |

- Every reading is KEPT IN PART.
- **Along and across v.** The l = 2 term is large in the swinging band: B_par - B reaches 4.1 (canonical) and 8.2
  (alt). In the surviving cells it is small. The criteria did not grade it.
- **Grid doubling.** On the 4 pre-registered cells per footing, the largest change in B is 7.3e-4 (canonical) and
  3.0e-4 (alt). On 18 cells per footing in the swinging band it is 3.7e-4 and 3.2e-4.

## What this means, in one line

On this member's window, moving systems keep the boost only at the stiff-clock end, lambda_s >= 3.16e-5: 92 of 660
cells, all also clear of MSP1's planet lines.

Below that, either the binaries lose their boost (lambda_s ≲ 1e-6) or the galaxies' inner kpc swing (1.8e-6 to
1.8e-5). This is a frozen-Fourier linear estimate (section 9 of the criteria) and changes no G row. A narrowed window
for the member would be Carl's decision.

## Controls

All five pass:

| control | test | result |
|---|---|---|
| KB1 | v = 0 | B = 1 exactly in every cell |
| KB2 | j1 quadrature against the analytic Gaussian at 0.5, 5, 30 kAU and 1, 30 kpc | 4.1e-9 |
| KB3 | PV mu-average | 1.6e-7 |
| KB4 | stiff clock | 4.8e-10 |
| KB5 | reproduces MSP1's M_zz | 3.0e-14 |

The window was regenerated: 660 and 660.

## MUTATE

With S_v x 10, both footings read **BOOST LOST FOR MOVING SYSTEMS (0 of 660)**, as the criteria require.

## Departures

- **D1.** The first run failed KB2 at 1.3e-6 (bar 1e-6) at 30 "kpc" with 40 points per period, before any graded
  number. The step was set to 80 points per period, inside the criteria's "at least 40". The run is kept as
  `run_msb1_kb2_grid40.txt`.
- **D3 (units bug, found after graded numbers were read).**
  - `KPC_KAU` was 206.26, which is kAU per **pc**. The "galaxy" row was computed at 1 to 30 pc.
  - That run read KEPT IN PART, 163 / 139 cells. Its binary numbers are valid; its galaxy numbers are not.
  - It is kept as `run_msb1_kpc_unit_bug.txt`.
  - How it was found: a galaxy B that was flat to four digits across radii was checked before the RESULT was
    written. The check showed V's zero crossing at k ell = 4.2e-5, i.e. 0.8 kpc, which those radii could not reach.
  - Fixed to 206,264.8 kAU per kpc. The criteria's own by-hand scale (0.6 kpc at 1e-6) was right; the code was wrong.
- **D2 (method, forced by D3).**
  - The problem: at true 30 kpc, r/ell = 8.9e5. The frozen grid (log to k ell = 1e-3, then uniform with >= 40 points
    per period to 8) needs about 7e7 points per evaluation, which cannot be done over 1,320 cells and five readings.
  - The replacement, for every radius: k ell runs over a log grid of 400,001 points from 1e-9 to 8. Below k r = 1,
    the trapezoid rule. Above it, the kernel is written as A sin + B cos and integrated with the Filon rule, exactly
    for the oscillation with S interpolated piecewise-linearly.
  - Checks:
    - KB2 passes at 4e-9 at 1 and 30 kpc.
    - The binary B values reproduce the superseded Simpson run to 1.2e-5.
    - The grid-doubling checks are above.
- **Spurious warnings.** macOS's BLAS prints divide-by-zero warnings inside `@` on this machine. Every B is finite and
  the controls pass; the warnings are left in the run logs.

## Lean

`MSB1.lean` re-derives each word from (cells passing, 660): 92 -> 1 (KEPT IN PART) on both footings.
- `lean MSB1.lean` exits 0.
- `MSB1_MUTATE.lean` claims other words and exits 1.
- It checks the word arithmetic only.

## Limits

- **The model.**
  - A frozen-Fourier linear phantom (c constant over the band), not the law's nu at each radius.
  - B is a ratio of linear phantoms.
  - Single speeds.
  - Orientation-averaged, with the l = 2 term as information only.
  - No EFE geometry.
- **The rows.**
  - The ±0.10 lines are this lane's, not data fits.
  - The galaxy row covers four radii only; the swinging band's pattern between them is not sampled.
- **What it does not do.** Changes no G row and adopts nothing.
