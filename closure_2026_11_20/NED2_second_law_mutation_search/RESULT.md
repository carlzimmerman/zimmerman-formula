kappa = 1/2 FITTED; not theory closed. Adopts nothing. A search and a screen, not a construction.

# NED2 RESULT: a numeric mutation search for the second law (2026-11-20)

Sheet: SLR1 `REQUIREMENTS.md`, hash checked equal to its SEAL. Criteria sealed before any script
(`SEAL.md`, sha256 ecb4a36f...). `AMENDMENT_A1.md` was written while coding, before any script was run. `AMENDMENT_A2.md`
is POST HOC (a first audit of the survivors; it sets no frozen label). Untracked; nothing committed. Footings canonical /
alt, never pooled. Cold dark energy is a gravitating field component, never a particle.

**A survivor of this engine is a candidate to audit, not a result. Nothing here says the data favour the framework.**

## Verdict (frozen rule)

**SURVIVOR PENDING AUDIT / SURVIVOR PENDING AUDIT** (canonical / alt). Calibration passed in full.

- 23,806 formulas graded; 15,536 of them use a section-4 key and are labelled S4. Of the 8,270 open formulas, 135 / 131
  fail no gated row and have a decided settled surface; **130 do so on both footings** (75 distinct keys in up to five
  forms). 128 of the 130 carry a negative power of the local baryon density.
- By the sheet's own section 6 every one of them is **PARTIAL (W1 ONLY)**: no stiffness key answers W2 (amount) or
  W3 (compactness).
- **First audit pass (post hoc, A2): 62 of the 130 remain** (37 distinct keys). They are two mechanisms, each the
  product of two keys that SLR2b killed one at a time (section "What survives").
- Every survivor rests on the reference layout, a borrowed profile calibrated on N-body runs of cold matter. With the
  rows that need it switched off, the engine cannot name a survivor at all.

## Calibration (all rows as required on both footings; `calibration.out`)

| id | hand-screened key | hand label | engine, canonical | engine, alt |
|---|---|---|---|---|
| C1 | K1(a1) the unchanged constant | FAILS AT W1 | FAILS AT W1g, -6.95 dex | FAILS AT W1g, -7.07 dex |
| C2 | K1(b) the regularising term's window (mu 0.2245 / 0.2138) | FAILS AT H2 | fails H1 then H2; w(z 3400) 0.99987 | same; 0.99988 |
| C3 | K2-N, orbits since the latch | FAILS AT H7 / H9 | FAILS AT H7/H9, -0.202 dex | -0.238 dex |
| C4 | K3, delta_b | FAILS AT H7 / H9 | FAILS AT H7/H9, -0.165 dex | -0.163 dex |
| C5 | K4, rho_b | FAILS AT H6 | FAILS AT H6, -0.447 dex | -0.484 dex |
| C6 | K5-A, exp(-u) | FAILS AT H12 | FAILS AT H12, -9.1 dex | -8.9 dex |
| C7 | K5-B, 1/(1+u) and (1+u)^(-1/2) | FAILS AT H12 | FAILS AT H12, -21.5 and -46.9 dex | -21.7 and -47.7 dex |
| C8 | K5-C, the clamped flat gate F3C | PARTIAL (W1 ONLY), FRAGILE; window [-2.1, 0.4] / [-2.1, 0.6] | PARTIAL (W1 ONLY), FRAGILE; [-2.1, 0.4] | PARTIAL (W1 ONLY), FRAGILE; [-2.1, 0.6] |
| C9 | K2-T, time since the latch | PARTIAL (W1 ONLY); H7, H8, H9 NOT DECIDED | the same | the same |
| C10 | K5-A', 1 - tanh u, raw stiffness | PARTIAL (W1 ONLY), FRAGILE; [-2.3, -0.4] / [-2.3, -0.3] | the same, [-2.3, -0.4] | the same, [-2.3, -0.3] |
| P1 | cold dust in the linear cosmology | passes today | passes H1, H2, H3, H4, H5, H6, H7lin, H13 | same |
| P2 | the law's layout in a slow galaxy | passes today | passes W1g (KiDS, SPARC ceilings) and H10 | same |
| P3 | the two joined by fiat | none | passes all 13 gated rows | same |
| N1 | planted nonsense, switch inverted | none | FAILS AT H1 | FAILS AT H1 |
| N2 | planted nonsense, random table (two forms) | none | FAILS AT H1 | FAILS AT H1 |

- So the six keys the hand screens killed (K1, K2-N, K3, K4, K5-A, K5-B) die at the same rows, and the two partials
  (K5-C, K2-T) come back as partials. The two windows match the hand screen to the grid step.
- Known answers KA1-KA9 all pass (growth integrator, FLD1 radii, the phantom mass 59.502, w(z 3400), CP02's two examples,
  the gate derivatives against sympy to 9e-10, E1's FRW threshold 9.495, the reference halo, K4's band z 3.22-7.96).
- Twins, each run alone, all bite on both footings. M1 (ceilings x 1e8): C1 passes W1g. M2 (soft value x 1e7 in the
  growth rows): C5 passes H6. M3 (edges swapped): K2-N and K3 read as survivors, so the settled-radius pair is what
  kills them. M4 (FRW pole line removed): C6 no longer fails.
- C5's number differs from SLR2b's (T^2 0.30 here, 0.53 there): SLR2b softened the dust only inside the density band,
  this grammar's gates are monotone, so the dust stays soft from z 8 to today. Same row.

## The kill map (8,270 open formulas; first failing gate, canonical / alt; `report.out`, `kill_classes.json`)

| gate | formulas | what it is, as a class statement |
|---|---|---|
| ILL-DEFINED | 1,157 | a ratio of two quantities that both vanish on the Hubble flow (Pi, time since the latch, orbits) has no value there |
| H1 (cold share at the CMB) | 3,253 / 3,254 | wrong orientation: any key that is soft on the early mean background. Every key with a negative power of Pi, of the time since the latch or of the orbit count, and most with a positive power of rb or a negative power of db |
| H2, H4, H5, H6 (early dust, seeds, growth) | 383 / 382 | keys that follow the mean density: a pure density key (K4's class, 17 of 17) goes soft on the mean background where it must still cluster |
| H7/H9 (settled radius: forest against KiDS) | 1,199 / 1,204 | **every self-similar key**: orbits (17 of 17), delta_b, and every product of these with each other, with the clock offset or with the law's halo density (Pi with orbits, with delta_b or with rho_b to a positive power: 75 of 75 each). A key that names the same fraction of the turnaround radius at every epoch cannot be inside 0.72 R_fold at z 2.2-2.8 and outside 1.0 R_fold at z 0.3 |
| H8rc (RC100 discs) | 156 / 155 | keys whose soft region is too small at z 2.29; with H7/H9 it closes Pi over rho_b (75 of 75), and with the early rows every purely time-like ratio rb^-a db^a (17 of 17) |
| H12 (health) | 131 | Pi to the first power with a convex gate (FRW pole), Pi to the power 1/2 (not smooth at Pi = 0), and smooth non-flat Pi gates whose band is not coercive in a halo |
| W1g | 1 | the gate that never shuts |
| no gated row fails | 1,990 / 1,986 | 1,855 PARTIAL on both footings, 130 survivors on both, 6 on one footing only |

- **Partials (1,855).** 1,764 contain the time since the latch: its surface is only an upper bound, so H7/H9 and H8rc
  read NOT DECIDED, exactly as for K2-T. The other 91 are built from the law's halo density with or without the clock
  offset: they cannot say where the layout stops (rows NOT GATED). The five pure-Pi ones are flat or FERMI gates, all
  FRAGILE like F3C. None is new beyond the two partial families the hand screens found.
- **181 of 273 families are dead**: every graded member fails (`kill_classes.json`, each with its deciding rows).
- **With the reference layout's rows off** (H7/H9, H8rc, bracket B2), 3,090 / 3,089 of the 8,270 open formulas fail no
  gated row. So the static and linear rows alone pass more than a third of the grammar; the settled-radius rows do the
  discriminating, and they are built on the borrowed profile.
- H7lin, H10 and H13 are never the first failing gate.

## What survives, and the first audit pass (A2, post hoc; `audit.out`, `sens.out`, `check.out`)

The frozen gates start at 30 kpc for these keys and read the galaxy side in the lowest gas bracket while the settled
surface is read on the reference layout. A2 adds four checks: R (the surface on 3,000 radii, not 51), A (one density
field: W1g in the reference layout's own baryons), B (soft at SPARC's measured mean baryon densities inside R_last),
C (SV5's T0.2 on the mean background today).

| check | no gated row fails: canonical | alt | both |
|---|---|---|---|
| frozen gates | 130 | 130 | 130 |
| R | 130 | 128 | 128 |
| R + A | 85 | 84 | 83 |
| R + B | 65 | 63 | 63 |
| R + C | 129 | 127 | 127 |
| all four | 64 | 62 | **62** |

- **Dropped: the 37 formulas of rho_b with the clock offset** (0 of 37 remain) and the 10 of Pi with both. They are soft only
  where baryons are thin and stiff inside the galaxy: they fail at SPARC's densities.
- **What remains is two mechanisms.** In both, a collapse indicator is divided by the local baryon density in units
  of rho_DE, so the threshold loosens as the universe dilutes.
  1. **A tilted collapse key** (14 formulas, 5 keys, plus decorated ones): X = delta_b^p (rho_DE / mean baryon
     density at the clock time)^q, q / p from 1/3 to 2. Simplest member db^2 / rb = delta_b rho_DE / mean baryon
     density, STEP: the clock stands where delta_b >= about 21 to 41 times (1+z)^3. One fitted constant,
     log10 X_c in [2.46, 2.76] / [2.62, 2.92]. The mean background itself stays stiff until a is about 2.7 to 3.4.
  2. **Orbits over density** (19 formulas, 4 keys, plus decorated ones): X = N_orb^b (rho_DE / rho_b)^a. Simplest
     member No^2 / rb, STEP: log10 X_c in [-1.76, -1.46] / [-1.57, -1.27], about one orbit at the KiDS edge.
- Each mechanism is the product of two keys SLR2b killed singly: K3 times a time factor, and K2-N times K4.
- **Independent check** (`ned2_check.py`, its own FLD1 reader and halo model, root finding, no grid): db^2 / rb at
  log10 X_c 2.7 gives f = R_set / R_fold of 1.64 / 1.90 at z 0.3, 0.39-0.51 / 0.49-0.61 at z 2.2-2.8, 0.47 / 0.58 at
  z 2.29. It agrees with the engine. The settled radius grows 3.5 to 3.7 times in units of R_fold between z 2.5 and
  0.3; SRH1 found post hoc that such a tilt opens the window, and this is a formula that has it.
- **Windows are narrow.** Median width 0.2 dex in X_c, largest 0.8; 20 of 124 are a single grid point. Below, the
  forest edge binds (z 2.2, log M_b 10); above, the RC100 edge (z 2.29, log M_b 10.45). KiDS has room to spare.
- **Sensitivity (reported).** Strict forest masses (log M_b 8-11): 42 of 62 remain (mechanism 1: 12 of 14; mechanism
  2: 19 of 19; the decorated ones mostly go). Orbit profile exponent 1 or 2 instead of my 3/2: 51 and 53 of 62 remain
  (mechanism 2: 13 and 14 of 19). The orbit profile is mine, not the record's.
- **Solar System** with the solar wind's density at Saturn (FROM MEMORY, PROVISIONAL): all 62 read soft. Reported only.

**What an audit must settle before either is more than a candidate** (each could kill it):
1. **Is a time factor a section-4 key?** Mechanism 1 reads cosmic time through the mean baryon density. My dedup
   labels a key S4 when time enters as H(t) and leaves it open when it enters as db / rb; that is inconsistent.
   255 S4 formulas would read as survivors on the same gates; 182 of them carry a power of H(t), 143 of those with
   orbits or delta_b. On the strict reading mechanism 1 is S4 and only mechanism 2 is left. The sheet closes time-ONLY switches; the owner or
   the lead decides the reading.
2. **The reference layout.** Replace it by a framework-native baryon profile and redo H7/H9 and H8rc; then the
   forest at flux level and KiDS with the key's own R_set(z, M), not constant-f edges.
3. **Health.** No principal symbol is on record for a dust term gated by rho_b, delta_b or an orbit field; explicit
   time breaks the shift symmetry.
4. **Formation.** The gates take both end states as given. Nothing shows a falling clock obeying the key comes to
   stand (COL1's breakdown is untouched).
5. **W2, W3 and every T row.** Not answered, not computed. Dense gas-rich systems are soft under both mechanisms,
   so clusters stay at the law's level (T1 is not moved).

## Look-elsewhere (frozen null; `search_summary.json`)

- Tried: 23,806 formulas, 51.4 million configurations per footing (two values of mu, every X_c, four gas brackets).
- Shuffled-gate null on six regime blocks with simplified threshold gates, all 90 assignments enumerated. The real
  assignment passes 376 / 347 open formulas. The other 89 pass 36.3 / 34.6 on average (median 0, maximum 376 / 347);
  the real one ranks 3rd, tied with two assignments that only swap the two stiff lines.
- Regrouped by which two blocks must be soft (A2): the other 14 pairs pass 22 on average and 95 at most.
- **So about 20 to 40 formulas would pass an arbitrary pattern through the grammar's freedom alone, and the real
  pattern passes about ten times that.** The full frozen gates cut the 376 / 347 to 135 / 131, the audit pass to
  64 / 62. A pass is common here (1.6 % of open formulas), so it is a statement about a family, not a rare event.
- The null cannot test the environment tables themselves: a pass means the key follows the regime structure those
  tables encode.

## What was NOT GATED

- For every candidate: W2 (amount; AMW1's reading noted, no gate computes delivery), W3 (compactness), H11 (Bullet),
  H14 (exchange with dark energy), H4 inside a collapsing minihalo, H7 at flux level, H9 beyond the soft region,
  H8's contraction response, health beyond the listed tests, every T row.
- For keys with rho_b or delta_b (all survivors): H10 (it needs a density from memory), the static-halo part of H12,
  and, in the frozen gates, anything inside 30 kpc (A2's check B looks there).
- For keys built only from Pi and the clock offset: H7/H9 and H8rc.

## Section-4 keys (concordance, reported only)

Of 15,536 S4 formulas, 2,287 fail no gated row on both footings. The numeric gates do not see why the record closed
them: TK1's breakdown at turnaround, AKD1's ill-posedness, SV5's late-stiffening table. A key that merely names the
state (theta = 0 where the clock stands) passes static and linear gates trivially. The strict dedup is what stops
them, and the engine is blind to dynamics.

## The design constraint this puts on the second law

1. **The key must not be self-similar.** Every key that is a function of the collapse stage alone fails the
   forest-against-KiDS pair, in every product tried. The standing region must grow from at most 0.72 R_fold at
   z 2.2-2.8 to at least 1.0 R_fold at z 0.3, while reaching 0.39 R_fold in heavier discs at z 2.29.
2. **So the switch must know the epoch**, and in this grammar the only open way is a density that dilutes, measured
   against rho_DE, the one scale the law already has. Explicit time does the same and is closed or adjacent to closed.
3. **The key must also be soft inside the galaxy**, which removes thin-baryon keys and leaves keys that rise with
   density at fixed epoch.
4. **A state quantity cannot place the edge.** Pi and the clock offset can separate stiff from soft (W1) but never
   say where the layout stops.
5. **None of this touches the amount or compactness walls**, and none of it is derived: each survivor is a
   postulated gate with one fitted constant on the dust term of action (A).

## Disclosures

- A1 before any run: 0/0 keys are ILL-DEFINED; the SURVIVOR line governs where it overlapped PARTIAL as sealed; twin M4
  reworded. A2 post hoc. The scripts ran unchanged from first calibration to the end of the search; the audit added
  optional inputs to `ned2_core.grade` afterwards (hashes of the code as run: `code_sha_at_search.txt`).
- Re-run: the whole search was run again after the audit options were added (`--tag rerun`). `search_log_rerun.jsonl` is
  byte-identical to `search_log.jsonl` (sha256 6a715285...), so the log reproduces and the added options change nothing
  when absent. The audit, the sensitivity runs and the independent check were each run once.
- My expectation before numbers: calibration passes (it did); survivors unlikely (20 %; there are 130); if any, Pi with
  a negative power of rb. That guess was wrong: all 75 of Pi over rho_b fail.
- Limits: static spherical halos, point baryon masses, the linear web as the mean background, monotone gates only,
  mu at 1 and 10 times the BBN line, X_c in 0.1 dex steps, the clock offset on FRW at its ungated value, FRAGILE read
  leniently in the growth rows, H7lin gated where SLR2b only reported it (it never decided a label).
- The crossover step added one survivor (rb, db, orbits and the clock offset together; the audit pass drops it) and
  otherwise only larger products of the same quantities (722 of its 725 children are NOT DECIDED partials).
- No Lean (a search, not a deposit). Nothing downloaded.

## Reproduce (from this folder; one process, one thread)

    OMP_NUM_THREADS=1 nice -n 15 python3 ned2_run.py calib
    for m in M1 M2 M3 M4; do OMP_NUM_THREADS=1 nice -n 15 python3 ned2_run.py calib --mutate $m; done
    OMP_NUM_THREADS=1 nice -n 15 python3 ned2_run.py search --tag rerun     # writes *_rerun files beside the originals
    python3 ned2_report.py
    OMP_NUM_THREADS=1 nice -n 15 python3 ned2_audit.py
    OMP_NUM_THREADS=1 nice -n 15 python3 ned2_sens.py
    python3 ned2_check.py

## Files and compute

`FROZEN_CRITERIA.md`, `SEAL.md`, `AMENDMENT_A1.md`, `AMENDMENT_A2.md`; `ned2_core.py` (environments and gates),
`ned2_run.py` (calibration, twins, search, null); `calibration.out / .json`, `calibration_MUTATE_M1-M4.out / .json`;
`search_log.jsonl` (23,806 lines, 11 MB), `search_summary.json`, `kill_classes.json`, `dead_classes.json` (SLR1
section 4 as the dedup list), `search.out`, `run_search.txt`, the `*_rerun` copies; `ned2_report.py` -> `report.out`; `ned2_audit.py`,
`ned2_audit_lib.py` -> `audit.out / .json`; `ned2_sens.py` -> `sens.out / .json`; `ned2_check.py` -> `check.out`.
Compute from the stage logs: calibration 2.3 s, twins 1.7-2.4 s each, search 441 s, audit 284 s, sensitivity 120 s,
check under 10 s, re-run 435 s; about 22 minutes in all. Peak memory 1.54 GB (measured on the re-run). One thread,
nice 15. 24 MB written with the re-run's copies.

kappa = 1/2 FITTED; not theory closed. Adopts nothing. A search and a screen, not a construction.
