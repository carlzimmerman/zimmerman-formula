# FXG10 RESULT: NO ROUTE. No arm makes G10c pass with the 10 passing gates kept, on either footing

2026-12-10. Criteria `FROZEN_CRITERIA.md` committed alone first (16b59d5bb4 local). Departures D1-D5 in `DEPARTURES.md`.
Carl's decision (2026-12-10). Information only: adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings canonical a0 = 9.3603e-11, alt 1.1312e-10 m/s^2, never pooled. Cold dark energy is a gravitating field
component, never a particle. Not blind (section 0 of the criteria lists what was known).

## Words

| arm | mechanism + frozen proxy | G10c canonical | G10c alt |
|---|---|---|---|
| K, row-keyed (any s(k)) | Lean pair/median no-go + matched gaps, six key sets, rows at R_HI | K1 K2 K5 **OPEN** (no SPARC partner), K3 K4 **EXCLUDED**, K6 **OPEN** | same |
| K under D2 (post hoc, 3 r_h) | same, HUDs on the record's 3 r_h chain | **all six EXCLUDED** | **all six EXCLUDED** |
| N, charge conservation | free branch, conserved charge as dust, retention 1, perfect split | **FAILS** (-0.657) | **FAILS** (-0.657) |
| S, SHELL1 constraint | carrier split at fixed N, shift 0 | **FAILS** (-0.647) | **FAILS** (-0.686) |
| H, P18 holder | GR on every row | **FAILS** (+0.190 but SPARC +0.613) | **FAILS** |
| D, data stack | RAW10 + GPB1 central + EFH1 (A) | **DOES NOT REACH** (-0.419) | **DOES NOT REACH** (-0.457) |
| **lane** | | **NO ROUTE** | **NO ROUTE** |

Card impact: none. The tally stays 10 PASSES / 4 FAILS (G2, G10c, G11a, G13a) / 2 NOT DECIDED / 1 NO-GO (Lean `tally`).
Priors against outcome: K1 EXCLUDED 0.95 (OPEN frozen / EXCLUDED D2), K2 0.7 (same), K3 0.9 (EXCLUDED), K4 0.6
(EXCLUDED), K5 0.5 (OPEN / EXCLUDED D2), K6 0.6 (OPEN / EXCLUDED D2); N FAILS 0.95 (FAILS); S 0.99 (FAILS); H 0.99
(FAILS); D 0.9 (DOES NOT REACH); NO ROUTE 0.9 (NO ROUTE).

## The physics question: what keeps cold dark energy out of HUDs?

Nothing derived from action (A), or from the minimal extensions on record, does.

1. **The charge has nowhere to go (Arm N).** The gravitating cold charge is N = rho + P_x (DJN1; SHELL1 E1: the source is
   rho_b + N). It changes inside R_out only by a flux, and the action has no outlet (DJN1). On the free branch it moves
   as dust, so a HUD keeps what its region brought: 5.79 M_b inside R_out (median, BFG1's reference layout).
   - G10c needs a retention lambda_req = 0.165 (canonical and alt), i.e. at most 0.95 M_b kept inside R_out. At that
     retention canonical passes all five words; alt still fails its SPARC median, which the record already fails.
   - So 83.5 % of the charge would have to leave the HUDs and stay in SPARC. No term in the record moves it.
   - Lean: `no_outlet`, `retention_monotone`, `retention_short`.
2. **The SHELL1 constraint keeps the charge where it is (Arm S).** rho Phi + K rho^2 / (2m) = const has a real static
   root in every shallow enough well (Lean `shallow_root`: the discriminant stays positive once 2 k rho0 |Phi| <
   k^2 r rho0^2). So HUD wells hold their cold density; SHELL1's no-root shells are the deep ones, and there the motion
   is inward. Moving charge between carriers at fixed N changes the source by exactly zero (Lean `carrier_split`), so
   the G10c shift is 0.
3. **The holder removes the law everywhere it acts (Arm H).** HCK1's completion H gives GR at linear order for any
   source moving relative to the cosmic frame, and every galaxy moves. HUDs then read +0.190 (passes the line), but the
   SPARC median goes to +0.613 and the SPARC points to +0.435 (rms 0.523, against the law's +0.015 / 0.177).
   **G10a BREAKS.** The holder cannot split HUDs from SPARC by any rule it carries.
4. **No present-day key separates them (Arm K).** The mechanisms the brief names (late formation, low surface density,
   high spin, gas fraction) are keys s(k). Lean `pair_invariance`, `pair_bound`, `count_split`, `median_below`:
   - with equal keys, a mechanism cannot change the HUD-minus-partner difference;
   - if more than half the HUDs have a partner whose kept residual is <= +0.10 and whose gap is < -0.20, the HUD median
     sits below -0.10.
   On the data:
   - **K3 (depth y) and K4 (y, f_gas): EXCLUDED.** 105 and 104 HUDs matched; 96 and 88 pinned; median gap -0.649 /
     -0.639; the slack a pinned HUD would need inside one box is 0.51 / 0.47 dex.
   - **K1, K2, K5 (mass, radius in r_M, gas fraction, stellar surface density): OPEN, but only because no SPARC point
     exists there.** The G10c rows sit at x = R / r_M ~ 20, and no SPARC point reaches log x 1.1.
   - D2 re-reads the same galaxies at 3 r_h, on the record's own chain, where the most favourable flat-curve speed is
     used. There all six key sets are EXCLUDED on both footings: pinned 94 / 87 / 95 / 91 / 77 / 56 of 105, gaps -0.65
     to -0.73 dex, except K6 at -0.353. One key-only mechanism cannot lift the HUDs at R_HI and leave them 0.65 dex low
     at 3 r_h.
   - A key on x alone (the law fading beyond ~15 r_M) is the only form the frozen path leaves untouched. Galaxy-galaxy
     lensing, which the record passes with the law out to x >> 20, rules it out. That is argued, not regraded.
   - **K6 (orbit count, gas fraction)** is OPEN on the frozen path: 32 matched, median one galaxy, gap -0.03. Its N_orb
     is built from the observed speed, so the key partly selects on the outcome (BIF1's "identity"). Under D2 it is
     EXCLUDED (56 pinned).
5. **The data side does not reach the line (Arm D).** Stacking only the disjoint lifts that can be graded (GPB1 central,
   EFH1 reading A) gives -0.419 / -0.457. As information, never a word: GPB1's best corner plus FMX1's paired +0.17
   gives -0.037 / -0.073. Those two overlap in tilt, and FMX1 is NOT EVALUABLE.

So the brief's candidates do not survive:
- charge conservation keeps the charge in;
- SHELL1 holds it in place;
- the holder turns off the law in SPARC too;
- every observable key meets SPARC partners 0.65 dex higher.

What is left is history that no present-day observable traces, or the data (resolved HI at >= 5 beams: HI105 /
MeerKAT, the VLA 20A-095 cube on hold). Both are outside this lane.

## Passing gates each arm touches

| arm | G10a SPARC | G1 / G3 | lensing (G9, G11b/c) | BBN | G14 CMB |
|---|---|---|---|---|---|
| K | n/a (no member) | n/a | n/a | n/a | n/a |
| N (perfect split) | UNCHANGED (SPARC rows locked; G10c's SPARC medians identical, computed) | UNCHANGED (argued, Sun locked, BFG1) | UNCHANGED (argued) | UNCHANGED (argued, FRW clock free, rule 3) | UNCHANGED (argued) |
| S | UNCHANGED (shift 0, Lean) | UNCHANGED | UNCHANGED | UNCHANGED | UNCHANGED |
| H | **BREAKS** (computed: Newton +0.435, rms 0.523) | UNCHANGED (GR) | BREAKS (argued) | UNCHANGED (argued) | UNCHANGED (argued) |
| D | data side, no gate touched | | | | |

On alt, G10c's SPARC median (-0.0404 against [-0.034, +0.031]) already fails in the record. So no HUD-only mechanism can
pass G10c on alt.

## Controls

| control | result |
|---|---|
| K0 record medians -0.6466 / -0.6862 | PASS |
| K1 CDT1 replication | FAIL by letter on the frozen path (0 matched, D2/D5); PASS under D2 (103, -0.694) |
| K2 planted (HUD D := K1 partner median) | 0 pinned: PASS |
| K3 Arm N lambda 0 / 1 and Arm H against BFG1's JSON | exact (difference 0): PASS (D3) |
| MUTATE (HUD D -> Newton residual), D2 path | K1 pinned 94 -> 20 / 14, EXCLUDED -> OPEN: BITES (D4) |
| Lean `FXG10.lean` | exit 0; axioms propext, Quot.sound only; 0 sorry |
| Lean `FXG10_MUTATE.lean` (L2 without G10a, half not majority, K3 claimed OPEN) | 3 errors, exit 1: BITES |

## Files and reproduce

`fxg10.py` writes `fxg10.json` / `.out` (frozen), `fxg10_D2.*` and `fxg10_MUTATE_newton*.*`. Run logs are `run_*.txt`.
`FXG10.lean` and `FXG10_MUTATE.lean` write `*_lean.out`. Each run takes under 1 s at 80 MB.

    python3 -I -B fxg10.py; FXG10_SPEC=D2 python3 -I -B fxg10.py
    FXG10_MUTATE=newton python3 -I -B fxg10.py; FXG10_SPEC=D2 FXG10_MUTATE=newton python3 -I -B fxg10.py
    lean FXG10.lean; lean FXG10_MUTATE.lean    # the second must fail
