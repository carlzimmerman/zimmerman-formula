# TWR1 result: CQ1's tidal window reopens, and G2 lands in Arm A's band, but only in a narrow slice next to the SPARC edge

2026-12-08. Criteria: `TWR1_CRITERIA.md`, committed alone first (origin 5f5e75bbb7). Script: `twr1.py`, which writes
`twr1.out` / `twr1.json` (372 s, single thread, peak RSS 1.83 GB). MUTATE wrote `twr1_MUTATE.*`.

Status: information only. No gate word changes; any change is Carl's. kappa = 1/2 and 5.41 FITTED. The footings are
never pooled (canonical a0 9.3603e-11, alt 1.1312e-10 m/s^2). Nothing is adopted.

## Words

| family | footing | word | where G2 is in band |
|---|---|---|---|
| (i) tidal threshold T* | canonical | **WINDOW, G2 IN BAND** | T* about 3.2e-26 to 4.0e-26 s^-2; bisection point 3.65e-26 gives **1.1787** (band 1.1614-1.1814) |
| (i) | alt | **WINDOW, G2 IN BAND** | only at the window's floor, T* = 2.98e-26 (SPARC edge): **1.2262** (band 1.1917-1.2267) |
| (ii) Vainshtein ell | canonical | **WINDOW, G2 IN BAND** | ell about 49-54 kpc (same sphere as (i) for a point mass) |
| (ii) | alt | **WINDOW, G2 IN BAND** | only at ell = 56.3 kpc, the window's edge |

The words are the same on Park's Cassini line (5.2e-27) and on Hees's (9.0e-27, the frozen line). The extended set of
16 independent populations gives the same word in every cell, so no cell is flagged FRAGILE. Its in-band points:
canonical 1.1698 at 3.16e-26; alt 1.1939-1.2233 at 2.98e-26 to 4.2e-26.

**G6, explicitly.** This screen leaves Pal 4 unscreened: its tide is 1.17e-29, far below T*. G6 therefore reads P4R1's
unscreened-law cells:

| footing | central cell | justified corner |
|---|---|---|
| canonical | Delta chi2 **+15.09, NEWTON PREFERRED** (rejects) | **-0.92**, p_R 0.325, **FORM B CONSISTENT** |
| alt | **+17.08, NEWTON PREFERRED** (rejects) | **-0.62**, p_R 0.253, **FORM B CONSISTENT** |

## The window and the pooled gamma

The window runs from the SPARC line up to Cassini. The lower bound is SPARC: UGC 4483 has r_screen <= 0.1 r_M. The
upper bound is G1 at Hees's line.

| | canonical | alt |
|---|---|---|
| window, T* (s^-2), Hees line | **[2.24e-26, 5.45e-25]** | **[2.98e-26, 4.78e-25]** |
| window, T* (s^-2), Park's line | [2.24e-26, 3.99e-25] | [2.98e-26, 3.51e-25] |
| window, ell (kpc), family (ii), Hees line | 13.2-64.9 | 14.1-56.3 |
| Sun's x_s,min on Hees's line | 0.6607 r_M = 5,259 AU | 0.7586 r_M = 5,493 AU |

Pooled gamma_inf, as the mean of CW1's four PQ populations (the ones that gave S4), with common random numbers:

| point | canonical | alt |
|---|---|---|
| bare law (T* = 0; S4 replay) | 1.1494 | 1.2081 |
| window low end (SPARC edge) | 1.1344 (84.9 % of pairs screened) | **1.2262** (82.5 %) |
| in-band point | **1.1787** at 3.65e-26 | **1.2262** at 2.98e-26 |
| window centre (geometric mean of the ends) | 1.2425 at 1.11e-25 | 1.3137 at 1.19e-25 |
| window high end (Hees) | 1.2612 at 5.45e-25 (50 %) | 1.3319 at 4.78e-25 (52 %) |
| largest value in the window | 1.2687 at 3.2e-25 | 1.3394 at 3.2e-25 |
| Arm A band | 1.1614-1.1814 | 1.1917-1.2267 |
| G15 data, gamma-hat (sigma_tot) | 1.1375 (0.0629) | 1.1575 (0.0572) |
| z of the in-band point against G15's data | +0.66 | +1.20 |

**How the pooled gamma behaves.** It is not monotone in T*. Across most of the window it sits ABOVE the band, up to
1.27 / 1.34. The in-band slice is about a factor of 1.2 wide in T* on canonical. On alt it is the window's floor itself.
Per-realisation spreads are 0.004-0.03, and the two independent sets differ by up to 0.03 in level on alt. Both of
those are comparable to the band's width (0.020 / 0.035).

**Why a screen raises the estimator.** At the in-band point, 80-85 % of pairs lie inside their r_s and are exactly
Newtonian. The rest, roughly beyond 13-15 kAU, carry the full bare-law boost. The frozen estimator pins kappa on the
high-acceleration bins and fits one declared shape. It reads a Newtonian inside plus a boosted outside as a larger
gamma_inf than the smooth bare law gives. CW1 saw the same effect for its fixed widths (E55 1.214, HALF 1.219, against
PQ 1.149). This raise is a property of the estimator. It is not the data preferring a step. The step-shaped binned
profile this screen predicts was not compared with DR4's binned data here.

**Variants (information).**
- **V1** (the heavier star's mass alone): the screen is smaller and gamma is higher. The canonical window floor reads
  1.1794, in band. Alt sits above the band throughout (1.26-1.34).
- **V2** (the phantom density zeroed instead of F, so no surface layer): **0.99-1.09 everywhere**, below the band.
  - The result depends on CQ1's construction. Zeroing F keeps the outer monopole through a surface layer (Gauss).
  - Zeroing the density removes that monopole, and the binaries go almost Newtonian.

## Gate ledger: this screen against form B, row by row

| gate | form B (decision 12-07n) | this screen at its in-band point | basis |
|---|---|---|---|
| G1 Cassini | PASSES (Q2 1.9e-34, L* 24 pc) | **PASSES**. Q2 is at most 4.1e-28 below T* 1.2e-25, against 9.0e-27. At the Hees end Q2 = 8.3e-27 (0.92 of the line) | this run, CW1 / CQ1 solver |
| G2 wide binaries | **FAILS** (Newtonian, gamma_v - 1 = 8.1e-6) | **IN BAND**, in a narrow slice: 1.1787 canonical, 1.2262 alt | this run, registered pipeline |
| G3 planets (monopole) | PASSES (Mars 0.173 of its line) | **PASSES**, anomaly exactly 0 (no enclosed phantom inside r_s, which is at least 5,259 AU). Quadrupole beside: Q2 r at Saturn is at most 5.8e-16 below T* 1.2e-25, but 1.19e-14 at the Hees end, which is G1's quantity | this run |
| G6 outer globulars | PASSES by construction (L* >= D10's floor) | **central NEWTON PREFERRED (FAILS) / corner FORM B CONSISTENT** | P4R1 read; Pal 14 not an equilibrium test (PAL1) |
| G10a SPARC | PASSES (rms 0.0563 / 0.0558) | **read as the law's, not re-run**. The window floor is exactly r_screen = 0.1 r_M for UGC 4483. At the in-band point the smallest galaxies are screened to 0.085 r_M (canonical) and 0.1 r_M (alt) | CQ1 rows |
| G12 Milky Way curve | PASSES (by the letter, without power) | the same reading, since the midplane tide 9.1e-30 is far below T*. Not re-run | CQ1 rows |
| G16 vertical field | NOT DECIDED | the same, since the screen is inactive there. Not re-run | — |
| G0, G4, G5, G8, G9, G14 | as decided for form B | **not graded**: no action is built for this screen | — |

In short: against form B, this screen trades G2 (FAILS to in band) for G6 (a constructed pass that now depends on
Pal 4's corner). G1 and G3 stay clean. G10a holds only on the SPARC line's one-decade reading of "≪".

## What this is and is not

- **This is a STATIC weak-field kill test** of the screen CQ1 built. CQ1's construction zeroes F inside r_s with a hard
  edge, keyed on the Newtonian tidal tensor.
- **No relativistic action producing this screen is built here.** G0, G4, G5, G8, G9 and G14 are open for it.
- **The screen's health is an open item.** A tidal-keyed screen puts second derivatives of the Newtonian potential
  into the action, which raises higher-derivative and ghost questions. The hard edge would need a smooth replacement,
  and the in-band slice may not survive that.
- **"Survived the kill test" is not a pass of the gates.** NOT DECIDED is not PASSES either.

## What would have to be true for it to become a candidate

1. **An action** whose static weak-field limit gives this screen, with the F-zeroing structure (the monopole kept by
   the surface layer). The density-zeroing variant V2 does not reach the band. The action must also pass G0, G4, G5,
   G8, G9 and G14, and its health with tidal (second-derivative) keying must be shown.
2. **The SPARC grader re-run** with the screen at T* of about 3-4e-26. The in-band slice sits at or next to the SPARC
   line: alt's only in-band point is the line itself, so any tightening of "≪" below 0.1 r_M closes alt.
3. **Pal 4's corner reading** accepted as the G6 row, or new Pal 4 data (P4R1: the MF-slope M/L is load-bearing).
4. **DR4's binned profile** (O16 / the separation bins) consistent with a step, Newtonian inside about 13-15 kAU and
   the bare law outside. The pooled estimator alone cannot tell a step from a smooth boost.
5. **More realisations, or the data's own error model**, to show the slice is not realisation noise. The slice's
   width in gamma is comparable to the spread between realisations.

## Checks

| check | result |
|---|---|
| KG | PASS: the screened l = 0 coefficient equals the unscreened one outside r_s and is 0 inside; g_r,0 = a_0 at the nodes (difference 0) |
| K0a | PASS: plain Cassini 6.063 / 6.601 x Park, equal to cq1.json (rel 0) |
| K0b | PASS: PQ through TWR1's screen at r_s = 0 reproduces every CW1 realisation (abs difference 0); means 1.1494 / 1.2081 (S4 1.149 / 1.208). All six forms replay to 0 |
| K1 | PASS: x_s,min at Park's line is 0.732825 / 0.841395, equal to cq1.json (rel 0) |
| K2 | PASS: a planted all-Newtonian screen reproduces CW1's N (abs difference 0), 1.0019 / 1.0100. On the grid populations it reads 0.9925 / 1.0131 |
| KP | PASS: patched make_population is bit-identical on all 10 original keys, with the same rng state |
| KR | PASS: peak RSS 1.83 GB |
| MUTATE | see below |
| Lean | `TWR1.lean`: 20 theorems (8 windows, 8 words, 4 G6 cells), exit 0. `TWR1_MUTATE.lean` (canonical (i) Hees word flipped to W.below): exit 1 |

**MUTATE bites.** With the screen's inequality reversed (F zeroed outside rscr; a pair screened iff r_3D > r_s):
- **K1 FAILS**: x_s,min goes to the grid edge, 1e5 r_M.
- **K0b FAILS**: the bare-law replay reads 0.9925 / 1.0144.
- **K2 FAILS**: planted Newton reads 1.1631 / 1.2025.
- Every window closes, and every word reads NOT EVALUABLE. Exit 1.

The first MUTATE run crashed after printing all of this (departure D1, `DEPARTURES.md`). The rerun, with one guard on
G3 for a closed window, wrote `twr1_MUTATE.*`.

## Files

| file | what it is |
|---|---|
| `TWR1_CRITERIA.md` | frozen criteria |
| `twr1.py` | the script (CW1's solver plus CQ1's one line; pipeline imported read only; make_population plus three returned keys) |
| `twr1.out`, `twr1.json`, `run_main.log` | the main run |
| `twr1_MUTATE.out`, `twr1_MUTATE.json`, `run_mutate.log` (first run, crashed after its words), `run_mutate2.log` | the MUTATE runs |
| `DEPARTURES.md` | D1 |
| `twr1_lean.py` | writes the Lean files from twr1.json |
| `TWR1.lean`, `TWR1_lean.out` | the Lean certificate and its output |
| `TWR1_MUTATE.lean`, `TWR1_MUTATE_lean.out` | the flipped-word mutant and its output |

Inputs are read only, pinned by SHA-256: cw1.py b3be0ab9…, wide_binary_pipeline.py 7c884e0e…, cq1.json 66b8da50…,
p4r1.json 93e73682…. cw1.json (161d6bc9…) and outcome_map_dr4.out (0d93ee95…) were hashed at run time and printed.
