PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.

# PA21 build notes (script `pa21.py`, stage 1 only run)

kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.

## FLAGGED FIRST: stage 1 reads NOT READY (two controls fail as written)

The controls were built to the letter and run once each (plain and MUTATE). Two fail their frozen lines on both footings.
No rule was changed, and stage 2 was not run. Stage 2 refuses to run while `pa21_stage1.json` says `ready: false`.

1. **K3 (start) FAILS: 0.130 / 0.129 (canonical / alt) against the line 0.10.** a_i = 1.5 a_H and 4 a_H move T^2 at the
   bins by less than 1e-3. w_c = 0 at the start moves them by 13 %. The planted case was f = 0.5, x0 = 1, with the mix and
   the all-cold reference both started with w_c = 0, as section 3 says ("the all-cold reference starts the same way").
   A by-hand reading of why: a mode that starts at rest (w = 0) in the radiation era is still at rest when matter takes
   over. Its growing-mode share then depends on the growth exponents. For the reference that share is 3/5. For a matter
   mix where only half clusters (p+ = 0.651, p- = -1.151) it is -p- / (p+ - p-) = 0.639. The ratio is 1.065 in T, about
   1.13 in T^2, which is the 13 % seen. So the 10 % line is crossed by physics in the planted case, not by a numerical
   problem (the a_i changes and the K2 tolerance checks are near zero).
2. **K5 (twins on A) FAILS on its f = 0.001 twin: it reads UNDECIDED, not PASS.** Bins run 0.99248 to 0.99465 and
   T^2(k5) is 0.99215 / 0.99207 at z 3 / 2, against the PASS line 0.99519 (alt: 0.99214 / 0.99206). The f = 0.5, x0 = 1
   twin reads FAIL as required. The x0 of the f = 0.001 twin is not fixed by the criteria; I used x0 = 1, the planted
   pair's value. As information only, the same twin at x0 = 0.5 also reads UNDECIDED (T^2(k5) 0.99237 / 0.99229). A
   by-hand check agrees: with a share f that does not cluster, matter-era growth goes as a^(1 - 3f/5). From equality to
   z = 3 that is ln(a) of about 6.7, so T^2 is about exp(-1.2 f x 6.7), which is 0.992 at f = 0.001. In this model, PASS
   at k5 needs f of about 6e-4 or less. The twin's expected word does not match what the model does.

Neither failure is a case where a criterion could not be implemented. Both are controls, implemented as written, that do
not meet their lines. Whether to amend K3's line or start, or K5's planted f, is Carl's decision. Any amendment would be
committed alone before stage 2.

Also worth knowing: **K2's slaving test (1e3 against 1e5) is empty at the bins and at k5.** In the planted case J_h never
goes above about 30 there, so the fermion fluid is never slaved at A's points and the two thresholds give the same
numbers (difference 0). As information, where slaving does act (grader B's grid at z 2 to 4.6, all k) the largest
relative change in T^2 is 1.3e-3 / 8.2e-4. The control passes as written.

## Results of stage 1 (`pa21_stage1.out`, `pa21_stage1.json`)

| control | value | line | word |
|---|---|---|---|
| K0 pins (19 files, criteria prefixes), quoted lines, X22 slices, T2_53 | T2_53 = 0.99518849 | 0.99519 +- 5e-6 | PASS |
| K1 solver against X22's `grow` (k5 + six bins, z 3 and 2) | max abs dT^2 = 1.06e-8; T^2(k5) 0.998 / 0.989 | 1e-4; X22 printed 0.998 / 0.989 | PASS |
| K2 f = 0 (A points and B's whole KG x ZG grid, both footings) | 0 | 1e-8 | PASS |
| K2 fermion speed 0 (f 0.5, x0 0.5, INHERIT) | 2.1e-8 | 1e-6 | PASS |
| K2 slaving 1e3 vs 1e5 (f 0.5, x0 1) | 0 (empty at the bins, see above) | < 1e-3 rel | PASS |
| K2 rtol 1e-8 vs 1e-10 | 8.4e-8 rel | < 1e-4 | PASS |
| K3 a_i 1.5 / 4 a_H; w_c = 0 | 0.000 / 0.000; 0.130 (alt 0.129) | < 0.10 | **FAIL** |
| K4 data md5, 755 points; T = 1 gives 0 and refit 0; FRZ1 3 keV | md5 ok, 755; 0, 0; 3775.031 / 3772.608 against stored 3775.031 / 3772.608 (rel 0) | 1 % | PASS |
| K5 f 0.5, x0 1 -> FAIL; f 0.001 -> PASS | FAIL; **UNDECIDED** | | **FAIL** |

MUTATE (`pa21_stage1_MUTATE.out`, c_h = 0): the planted f = 0.5 twin reads PASS (T = 1), K5 fails and the stage reads NOT
READY, so the mutation **BITES**.

Stage 1: 44 s wall (37 s for MUTATE), peak RSS 0.63 GB (0.62 GB for MUTATE), one thread, niced. The two grader-B pipeline
loads take most of that time and all of the memory (about 0.5 GB each; the first is freed before the second). One
transfer grid on KG x ZG takes about 1 s.

Run commands (from the lane folder):

    OMP_NUM_THREADS=1 nice python3 -I -B pa21.py stage1
    OMP_NUM_THREADS=1 nice python3 -I -B pa21.py stage1 --mutate
    OMP_NUM_THREADS=1 nice python3 -I -B pa21.py stage2 --dry   # planted f = 0.5, x0 = 1; writes only pa21_dry.out
    OMP_NUM_THREADS=1 nice python3 -I -B pa21.py stage2         # NOT RUN; refuses unless stage 1 is READY

**The --dry flag was used once** to exercise the stage-2 code paths. It ran in 51 s with peak 0.66 GB and wrote only
`pa21_dry.out`. Dry mode uses share 0.5 and central x0 1 in place of PA20's share and x0 = 0.5. Its I1 grid is cut down
to {0.001, 0.5} and bisected between them. I2 runs at f = 0.5. No value at PA20's real share (0.671 / 0.624) was computed
on any footing. Dry mode skips the stage-1 READY check (and only dry mode does), because stage 1 is NOT READY. Expected
time for the real stage 2: about 3 to 5 minutes (about 6 extra transfer grids and refits per footing on top of the dry
run).

## How each piece taken from another lane was read

Every file is pinned by its full sha256 in `PIN` (19 files). The prefixes in the criteria are checked against them (K0).
Paths are relative to the repo root.

- **X22** (`rebuild_2026_10_22/X22_cosmic_dust_window/x22_cosmic_dust_window.py`). This script runs on import, so only
  these source slices are exec'd, each found exactly once, with `MUT = False`:
  the constants, line 69 to line 80 (`OB946 = 0.0493`, `OC946 = 5.364 * OB946`, `OM946`, `HH = 0.674`, `FC, FB`);
  `runs346 = ...` to `KB346 = r346("sw5_canon", "3.0")[0]` (lines 101 to 112), with `L346` loaded from the pinned
  `real_research/g03_audit_2026/L346_switch_forest_gate_results.json` (X22's `rd()` of the same file);
  lines 128 to 148, ending at `T2_53 = float(T2cut(K5, alpha_wdm(5.3)))` (the L319 line, `K5`, `alpha_wdm`, `T2cut`);
  `def forest_class` (lines 154 to 163); and `OL946 = 1.0 - OM946` through `grow` (lines 479 to 507, `SRC = 1.5`).
  X22's check lines that write `RES` or call `check()` are left out. c_need for K1 is X22's stored
  `step3B.per_footing.canonical["3.0"].cs_z0_kms` = 190.014 km/s in `x22_cosmic_dust_window_results.json`, which is
  `CSNEED["canonical"]` in its source (line 584, `c0 = CSNEED[f]`). It is read, because recomputing it needs SPARC. The
  form c_s(a) = c_need a^(p - 1/2) is X22's line 586.
- **PA20** (`pa20.py`). Loaded by `importlib.util.spec_from_file_location` after a sha check, as pa20.py loads pa19.py.
  Only `b2_f(x)` (line 59, the mean beta^2 over the sea) is used, so c_h = c sqrt(b2_f(x) / 3). `b2_f` does not depend on
  PA20's MUT flag. It agrees with quadrature to 1.6e-12. From `pa20_stage2.json` `per_foot[foot]`: `share`,
  `one_plus_zF`, `x_max`; K0 checks share = need / 5.41.
- **Grader B.** FRZ5's own prefix is exec'd: `frz5_refit.py` from its top to the line before `# ---- reading G`
  (line 163), with `sys.argv = ["frz5_refit.py", foot]` and stdout swallowed. That prefix runs FRZ4's grading prefix
  (with FRZ5's own replacement of the `frz4_tables` import), which runs FRZ3R's prefix (lines 1 to 52), which loads
  SS1's `ss1_cosmo.py` up to `# ==== run` and builds the F1A B2 cold CLASS reference. FRZ3R's lines 22 to 38 match
  FRZ1's lines 30 to 56 in all but variable names: `SS1_FOOT`, the exec'd prefix, `forest_setup`, the same
  `MB.set({...})` dict, and `ns["M"] = MB; ns["REFBG"] = BGB`. K4 checks the equivalence by number: FRZ1's 3 keV
  cut-off gives FRZ1's stored MUTATE Delta chi^2 exactly. The 3 keV code is FRZ1's lines 83 to 85, exec'd from FRZ1's
  source (dedented). No file is written by any of these prefixes. The SIGTERM handler is reset after loading, so nothing
  partial can be dumped into SS1's folder.
- **The 755-point ratio.** FRZ5's `r_case_C` (frz5_refit.py line 83) uses the same computation as `forest_eval`'s `r`
  (ss1_cosmo.py line 236) whenever `bg` is the reference background, which it always is here (`BGB` is `REFBG`). So B2
  feeds FRZ5's `refit` the exact r that `forest_eval` computes for B1. To get it, the source of `forest_eval`
  (ss1_cosmo.py lines 228 to 238) is exec'd into the pipeline's namespace as `forest_eval_r`, with one textual change:
  the return dict also carries `r=r.copy()`. K4 checks that it gives the same Delta chi^2 as `forest_eval` (3 keV case)
  and that FRZ5's whitened chi^2 of that r matches to 4e-16.
- **B2 words.** FRZ5's `refit(r)` is used with its defaults, which are reading P (A, alpha, R free per bin), `PRI` and
  R0 = 79 ckpc. FRZ5's frozen shift rule is its `honest` flag (FROZEN_CRITERIA.md section 6). The words: Delta chi^2
  > 4 gives FAILS AFTER REFIT; <= 4 and honest gives PASSES AFTER REFIT; <= 4 and not honest gives HOLDS ONLY WITH A
  PARAMETER AT ITS BOUND OR BEYOND THE FROZEN SHIFT.
- **I3 line.** `COLD_SECTOR_SPEC_2026-10-24.md` line 28 is printed as it stands: "| R1 | Dust-like from z ≈ 1100 at the
  cosmic abundance | Ω_c/Ω_b = 5.364 | ...". The criteria quote it with "~"; the file has "≈". K0 checks the file's
  text.

## Choices the criteria did not fix

1. omega_r = omega_gamma (1 + 3.044 x 7/8 x (4/11)^(4/3)), with omega_gamma from T_cmb 2.7255 K in SI: 4.18258e-5
   (photons 2.47298e-5).
2. Grader A's omega_Lambda is X22's own OL946 h^2, as the criteria say. With radiation added, E^2(a = 1) is above h^2 by
   omega_r (relative 9e-5). Grader B's omega_Lambda is h^2 - omega_b - omega_d - omega_r (flat), with F1A's per-footing
   h, omega_b, omega_d.
3. SMOOTH's cold-field term: inj_c = (phi' / (1 - phi)) delta_c as written, with no matching term on w_c (none is
   written).
4. Baryons: delta_b = w_b = 0 until a = 1/1091, then free. For modes that start after 1/1091 (k below about 0.005 per
   Mpc) they are free from the start, at zero.
5. A-lenient: at a = 1e-3, delta = w = a for the cold field and the baryons (X22's start), fermions at zero, then the
   central INHERIT model, with radiation still in the background. The reference starts the same way at f = 0.
6. K1: the "one cold fluid" is this solver's fermion slot with f = 1, phi constant, slaving off and omega_r = 0, so the
   cold-field slot has no weight. delta_m = (omega_d delta_h + omega_b delta_b) / omega_m, the same as X22's
   FC y0 + FB y2.
7. K2 and K3 use the planted f = 0.5, x0 = 1 (K2's speed-zero test uses x0 = 0.5, as written). K5's f = 0.001 twin uses
   x0 = 1 (see the flag above).
8. Slaving status is fixed per segment. The segment edges are a_f, 1/1091, and the crossings of J_h(a) = threshold,
   found in advance with brentq, since J_h depends on a only. On release, delta_h is set to the slaved value and
   w_h = 0. LSODA, rtol 1e-8, atol 1e-12, with t_eval landing exactly on the output redshifts and on each segment end.
9. Grader B grid: one integration per k for all 120 ZG outputs. T = 1 for outputs before a mode's start, which happens
   only for k below about 1.1e-4 per Mpc at z near 20 and is never inside the forest's columns.
10. I1: "largest f on the grid" is reported for each grader (A PASS, A not FAIL, B1 PASS, B2 PASS, B2 not FAIL). The
    bisection on A starts between the largest grid f that meets the test (or 0) and the next grid f that does not.
    It assumes the word is monotone in f and stops at a relative width of 1e-4.
11. I3: computed with grader B's per-footing constants at the central x0. The Jeans wavenumber is
    k_J = sqrt(1.5 Omega_m(a)) a H / c_h (all matter). The mean speed over the sea is <beta> = x (r + 2) / (r + 1)^2,
    with r = sqrt(1 + x^2), checked against quadrature to 2e-16. The free-streaming horizon is the integral of
    <v> dt / a from a_f to 1/1090 (zero if a_f is later). l = (2 pi / lambda) D_M, with D_M from the same E^2.
12. I4: grader A's constants. The crossing redshift is the lowest z >= 2 at which k_J falls below the bin; k_J falls
    with z in the matter era.
13. `lean_ints`: each value is given both as `dn` (floor) and `up` (ceil) of value x scale. dn is for "above a line"
    claims and up is for "below a line" claims, so one integer pair covers both sides of a PASS interval. The line
    2000000 (bin above 2.0, part of `forest_class`) is added to the list given.
14. The first line uses PA21's own three outcomes. "HOLDS ONLY WITH ..." on B2 gives NOT DECIDED; it is not counted as
    a fail the way FRZ5's own label counts it.
15. FRZ5's brackets and twins are not run: the criteria ask for reading P and the shift rule only.
16. JSON files cannot have the banner as their first line and still be JSON. As in PA20, `banner` is the first key and
    `kappa` is stated in each json.

## Ambiguities noted

- K5's f = 0.001 twin: x0 is not given, and the expected PASS is not reachable at the 0.99519 line in this model at
  x0 = 1 or 0.5.
- K3: whether w_c = 0 applies to the reference as well. Section 3 says the reference starts the same way, so it does.

## Departure D1 (DEPARTURES.md), added 2026-12-08

`--d1` puts D1 into effect exactly as written, and nothing more. The frozen stage-1 outputs (`pa21_stage1.*`) are left
untouched.

- `stage1 --d1 [--mutate]` writes `pa21_stage1_D1.out`, `pa21_stage1_D1.json` and `pa21_stage1_D1_MUTATE.out`.
  - **K3:** only the a_i sub-tests (1.5 and 4 a_H) carry the 0.10 line. The w_c = 0 sub-test is still printed but is no
    longer a READY line.
  - **K5:** three twins, all at x0 = 1. f = 2e-4 must read PASS, f = 0.001 must read UNDECIDED, f = 0.5 must read FAIL.
  - **MUTATE:** as before (fermion pressure off).
- `stage2 --d1` needs `pa21_stage1_D1.json` READY and writes `pa21_stage2.out` and `pa21_stage2.json`.
  - Every word it prints carries "under D1". Each footing's first line reads "frozen word NOT EVALUABLE (stage 1 as
    frozen NOT READY: K3, K5); reading under D1: ...".
  - **Start row (new):** grader A's word is recomputed with w_c = 0 at the start, for the mix and the reference alike,
    for every graded A case: central, x_max, x0 = 0.1 and SMOOTH. A-lenient is left out because it has its own start
    at a = 1e-3. A word that changes reads FRAGILE (START), and that is also appended to the A robustness word.
  - **`lean_ints`:** keeps the earlier entries and adds `A_word_code` (FAIL 0, UNDECIDED 1, PASS 2) and a `start_row`
    entry: the central case's bins and T^2(k5) times 1e6 (dn / up), plus word codes per case for both starts.
- `stage2` without `--d1` still refuses, because the frozen `pa21_stage1.json` is NOT READY.
- `stage2 --d1 --dry` (planted f = 0.5, x0 = 1) writes only `pa21_dry_D1.out`. It was run once to exercise the new code.

Stage 1 under D1 reads **READY** on both footings: K0 to K5 pass. The a_i sub-tests change T^2 by 0.000, and the w_c = 0
sub-test, printed only, by 0.130. The K5 twins:

| twin (x0 = 1) | canonical | alt | must read |
|---|---|---|---|
| f = 2e-4 | PASS: bins 0.99849 to 0.99893, T^2(k5) 0.99843 / 0.99841 | PASS: T^2(k5) 0.99842 / 0.99841 | PASS |
| f = 0.001 | UNDECIDED: T^2(k5) 0.99215 / 0.99207 | UNDECIDED: T^2(k5) 0.99214 / 0.99206 | UNDECIDED |
| f = 0.5 | FAIL | FAIL | FAIL |

MUTATE under D1: all twins read PASS, K5 fails and the stage reads NOT READY, so the mutation **BITES**.

Stage 1 under D1: 43 s wall, peak RSS 0.66 GB (MUTATE 36 s, 0.64 GB).

Stage 2 has not been run in any graded form.
