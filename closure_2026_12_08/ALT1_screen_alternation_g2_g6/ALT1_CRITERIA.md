# ALT1 frozen criteria: can ONE switch in ONE local variable pass G2 and G6 together?

Committed alone, before any ALT1 script or number. Information only: adopts nothing, changes no gate word.
No new web fetch of any kind; every value is read from files already on origin/main (listed in section 2).
kappa = 1/2 and 5.41 are FITTED. Footings never pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2.
The law is nu = 1/2 + sqrt(1/4 + 1/y). The cold sector is cold dark energy.

Not blind: by hand the lane expects alternation (Newton / law / Newton / law) in size and in density for G6's central
reading, and a one-switch screen in size and density under P4R1's corner. Those hand readings are stated here so the
result cannot be read as a surprise.

## 1. Question

A one-variable screen is a rule "Newton where V is in some set S, the law elsewhere" for one local variable V. Its
switch count is the number of state changes along the V axis. Is there a V in which a screen with ONE switch gives
every class its required state (section 2) at once? This generalises the length-only "Pal 4 squeeze" (D10, CQ1 iii),
TWR1 (ba60603452: the tidal window reopens once the globulars are dropped) and RGT2 (6ccb88ffcd, A1 d326cfd950: form
B-G trades G2 for G6).

## 2. Classes, required states, inputs (each object evaluated at its own characteristic radius r)

| class | required state | r | M | g_ext (actual field) | source on origin/main |
|---|---|---|---|---|---|
| SS: Solar System, Mercury to Saturn (G3 planets; G1 Cassini at Saturn 9.58 AU) | NEWTON | 0.387-9.58 AU | 1 Msun | 1.9e-10 (CQ1/CW1 primary actual field) | CQ1 `cq1.json` G1_G2 planets list; TWR1 criteria G1/G3 lines |
| WB: DR4 wide binaries, G2 | LAW | 2-30 kAU (G2's range) | pair mass 0.5-2.5 Msun (CW1/CQ1 mass grid `MASSES`) | 1.9e-10 | CQ1 `cw1_copy.py` (MASSES, S_KAU, GPRI) |
| P4: Pal 4, G6 | NEWTON under G6's central reading (P4R1 central +15.09 / +17.08 NEWTON PREFERRED); LAW-CONSISTENT under P4R1's justified corner (95a814004c, -0.92 / -0.62) | 13.13-15.88 pc (R_bin to r_h,l) | Ups_V L_V, L_V 1.838e4, Ups 0.60 (CFG332 MF-slope K) to 1.6 x 10^0.15 (SPS prior +1 sigma) | x_e a0 over D10's E_lo..E_hi bracket per footing | D10 `d10_native_lstar.out` (3ac0573063); CFG332 route2 ups_mf; P4R1 criteria |
| N2419: NGC 2419 | FREE (D10/PAL1: control only, FORM B CONSISTENT, anisotropy not modelled); a Newton sensitivity reading is printed | 19.76 pc | Ups 1.02-1.6 x 10^0.15 times L_V 5.021e5 | D10 bracket | D10; PAL1 RESULT |
| P14: Pal 14 | NOT EVALUABLE (PAL1: TIDES, E1 fails 400/400); not counted, printed | 27.51-27.63 pc | Ups 0.87-2.26 times L_V 1.156e4 | D10 bracket | D10; PAL1 |
| DW: dwarf satellites (CQ1's 24, CZ5 selection; Crater II is not in that set and is not added) | LAW (CQ1: unscreened at r_h) | Plummer a = R2 | (Ups 2..3) L_V + 1.33 M_HI | MW satellites: D10's g_mw(D, M_b, a0) over E_lo..E_hi; M31 satellites: NOT EVALUABLE for g_ext variables | `real_research/data/dsph/mcconnachie2012_dsph.csv` via CQ1's loader verbatim |
| SP: SPARC outermost point, galaxies whose outermost g_bar < a0 (per footing) | LAW | R_out (last point passing CQ1/KT19's quality cut) | M(<R_out) = V_bar^2 R_out / G, Ups_disc 0.5, Ups_bul 0.7 (CQ1's loader) | NOT EVALUABLE (no per-galaxy field on record in this lane's inputs) | `real_research/data/sparc_data/*_rotmod.dat`, `SPARC_Lelli2016c.mrt` via CQ1's loader |

## 3. Variables

Per object: band [min, max] over its r range, mass range and field range, per footing.

1. size r
2. mass M
3. mean density rho = 3M / (4 pi r^3)
4. internal tidal invariant T = 2 G M / r^3 (CQ1/TWR1 point-mass convention, host tide excluded)
5. internal acceleration g_int = G M / r^2
6. total acceleration g_tot = sqrt(g_int^2 + g_ext^2), g_ext the Milky Way's ACTUAL field (orthogonal-mean proxy)
7. ratio g_int / g_ext
8. information only, not graded: number of stars N ~ M / 0.5 Msun (binaries 2, Sun 1), and orbital time
   t = 2 pi sqrt(r^3 / G M). T, rho and t are monotone in one another (T = 8 pi G rho / 3, t ~ T^-1/2), so they
   share one ordering; they are listed separately as asked.

## 4. Counting

Per variable per footing: the classes with a required state (NEWTON or LAW; FREE and NOT EVALUABLE skipped) are
sorted by their band's lower edge in log V. If any NEWTON band overlaps any LAW band (closed intervals in log V), the
variable has NO SCREEN (count = infinity). Otherwise the minimal switch count is the number of state changes along the
sorted list. A class whose cell is NOT EVALUABLE in that variable is left out; since adding a class can never lower the
count or remove an overlap, a partial count >= 2 or NO SCREEN stands, and a partial count <= 1 is NOT EVALUABLE for
that variable. The count with SS set aside is printed beside.

## 5. Words (per Pal 4 reading, per footing)

- **ALTERNATES IN EVERY VARIABLE** (each variable listed with its min count, NO SCREEN = infinity): no graded variable
  (1-7) admits a screen with <= 1 switch.
- **ONE-SWITCH VARIABLE EXISTS: <names>**: some graded variable has count <= 1 with every required class evaluated.
- **NOT EVALUABLE**: neither of the above (a variable is <= 1 only on a partial set).

Read under (a) G6 central (P4 = NEWTON) and (b) P4R1's corner (P4 = LAW). If (a) ALTERNATES and (b) has a one-switch
variable, the lane states: G2 and G6 cannot both pass under any one-switch one-variable screen; only Pal 4's data
decides which passes.

## 6. Controls

- **C1 drop Pal 4** (reading a): a one-switch variable must appear (consistent with TWR1 and CQ1's "without the
  globulars, a mass-scaled screen fits"). Fails -> the lane exits 1.
- **C2 planted variable** with classwise constant values P4 0, SS 1, WB 2, DW 3, SP 4 (Pal 4 extreme): the counter
  must return 1 switch in reading (a). Fails -> exit 1.
- **MUTATE**: WB's state set to NEWTON (`ALT1_MUTATE=1`); the reading (a) word must change. Written to separate
  outputs (`alt1_MUTATE.*`).
- **N2419 sensitivity**: NGC 2419 set to NEWTON, counts printed; forms no word.
- **Lean**: the switch counts and every overlap are re-derived by `decide` from integer twins (log10 values in
  milli-dex, rounded outward); `ALT1.lean` exits 0, `ALT1_MUTATE.lean` (one count changed) exits 1.

## 7. Outputs

`alt1.py` (run once, under nice), `alt1.json`, `alt1.out`, `alt1_MUTATE.*`, `ALT1.lean`, `ALT1_MUTATE.lean` with
their `.out`, `RESULT.md`.
