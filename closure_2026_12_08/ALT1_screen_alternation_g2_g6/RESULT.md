# ALT1 RESULT: one-variable screen alternation, G2 vs G6

**Under G6's central reading (Pal 4 NEWTON), the result is ALTERNATES IN EVERY VARIABLE, on both footings.**
- No graded local variable admits a one-switch screen. Each variable either needs 3 switches or has no screen at all.
- **Under P4R1's justified corner (Pal 4 law-consistent), the result is ONE-SWITCH VARIABLE EXISTS: size, density, T, g_int, on both footings.**
- So no screen with one switch in one variable passes G2 and G6's central reading together. Which of the two passes is decided by Pal 4's data alone, not by a choice of screen.

Information only. This adopts nothing and changes no gate word. kappa = 1/2 and 5.41 are FITTED. Footings are never pooled. No new fetch was made.

Criteria: `ALT1_CRITERIA.md`, committed alone before any script or number (see the commit log). Script `alt1.py` was run once (`alt1.out`). The MUTATE run is `alt1_MUTATE.out`.

## Bands (log10 SI, canonical; alt differs only in Pal 4's g_ext and in the SPARC selection)

| class | state | size (m) | mass (kg) | T = 2GM/r^3 (s^-2) | g_int (m/s^2) | g_int/g_ext |
|---|---|---|---|---|---|---|
| SS, Mercury-Saturn | N | 10.76-12.16 | 30.30 | -16.05 to -11.86 | -4.19 to -1.40 | 5.53-8.32 |
| WB, 2-30 kAU, 0.5-2.5 Msun | L | 14.48-15.65 | 30.00-30.70 | -26.83 to -22.61 | -11.48 to -8.43 | -1.76 to +1.29 |
| Pal 4 | N (a) / L (b) | 17.61-17.69 | 34.34-34.92 | -28.60 to -27.78 | -11.21 to -10.47 | -0.31 to +0.68 |
| dwarfs (24) | L | 18.57-19.81 | 35.77-38.61 | -31.81 to -29.03 | -12.87 to -10.45 | NE (M31 satellites have no field on record) |
| SPARC outermost, g_bar < a0 (153) | L | 19.52-21.52 | 38.00-41.86 | -32.90 to -29.83 | -12.08 to -10.08 | NE |

Mean density and orbital time follow the same order as T.

## Minimal switch counts, reading (a): G6 central

Both footings give the same counts.

| variable | count | order / reason | without SS |
|---|---|---|---|
| size | **3** | SS < WB < Pal 4 < dwarfs < SPARC (N L N L) | 2 |
| mass | **NO SCREEN** | the Sun's 1 Msun lies inside the binaries' 0.5-2.5 Msun | 2 |
| density, T (and orbital time) | **3** | SPARC < dwarfs < Pal 4 < WB < SS | 2 |
| g_int | **NO SCREEN** | Pal 4 overlaps the outer binaries and the dwarf/SPARC outskirts | NO SCREEN |
| g_tot (actual MW field) | **2** | partial: dwarfs and SPARC NE; adding them cannot lower it | 1 |
| g_int/g_ext | **NO SCREEN** | Pal 4 (0.5-4.8) sits inside the binaries' 0.02-20 | NO SCREEN |

**Reading (b), P4R1's corner:**
- size, density, T and g_int each read 1 switch: Newton only for the Solar System.
- g_tot and g_int/g_ext read 1 only on a partial set, so they are NOT EVALUABLE.
- mass still has NO SCREEN.

## Conclusions

- **Pal 4 lies between the binaries and the galaxies on every ordering variable.** In size, density and T it sits strictly between them. In g_int and g_int/g_ext it overlaps the binaries outright. The hypothesis holds.
- With the Solar System kept, every variable needs at least 3 switches or has no screen. With the Solar System set aside, the minimum is 2.
- This generalises CQ1's mass-scaled no-window and the L* Pal 4 squeeze. It explains why RGT2's form B-G trades G2 for G6.
- **The resulting closure path:** two completions, each at 10 passes.
  - Form B's L* screen: G6 PASSES, G2 FAILS.
  - A G2-passing screen (SGS1/TWR1 class): G2 meets its line, G6 reads the central NEWTON PREFERRED.
  - Only data separates them: Pal 4's velocity dispersion and mass function (P4R1: the MF-slope M/L is load-bearing), and DR4's gamma-hat beyond 2.2-2.75 sigma.
- Not covered: screens that switch on two variables, or on non-local quantities (environment, history). A two-variable screen, for example size AND g_ext, is not excluded here.

## Controls

| control | result |
|---|---|
| C1 drop Pal 4 | ONE-SWITCH VARIABLE EXISTS: size, density, T, g_int (consistent with TWR1 ba60603452 and CQ1). PASS |
| C2 planted, Pal 4 extreme | count 1. PASS |
| MUTATE (binaries NEWTON) | reading (a) word flips to ONE-SWITCH VARIABLE EXISTS: size, mass, density, T. Bites |
| NGC 2419 = NEWTON sensitivity | size and density still 3; the acceleration variables still have NO SCREEN. No word |
| Lean `ALT1.lean` | 28 theorems by `decide` from milli-dex twins rounded outward: exit 0 |
| Lean `ALT1_MUTATE.lean` | one count +1: exit 1 |

## Inputs (all already on origin/main)

- **Globulars:** D10 `d10_native_lstar.out` (3ac0573063), giving L_V, r_h,l, R_bin, R_GC. The MW bracket E_lo..E_hi and its g_mw form are taken verbatim, and Pal 4's x_e is reproduced exactly (0.0747-0.1346 / 0.0678-0.1178).
- **Pal 4 Upsilon:** 0.60 (CFG332 MF-slope K) to 1.6 x 10^0.15.
- **Binaries:** CW1/CQ1 mass grid and separation range, with GPRI 1.9e-10.
- **Dwarfs and SPARC:** CQ1's own loaders verbatim. The dwarfs number 24, of which 9 are MW satellites. Of 155 SPARC galaxies, 153 have outermost g_bar < a0 on each footing.
- **Crater II** is not in the record's dwarf set and was not added.
- **SPARC g_ext:** no per-galaxy field is on record, so these cells are NE.
