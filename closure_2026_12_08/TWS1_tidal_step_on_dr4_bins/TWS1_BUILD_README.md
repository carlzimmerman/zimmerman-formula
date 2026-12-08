# TWS1 build notes: readings and choices made while implementing TWS1_CRITERIA.md

The criteria were not edited. Every choice below is one the criteria left open; none touches the data side.

## Taken from source text (sliced and exec'd after the SHA-256 pins match; nothing retyped)

- `ara6.py`: the data block (`FOOT` ... the K0 regex read of `wb_score_dr4.out`), the population block
  (`PL = C.load_pipeline()` ... `SYS = ...`, including EST for both footings and ARA6's K1p identity), `sepbins`, `chi2`.
- `twr1.py`: its constants line (A0, T_HOST = 9.078628914060305e-30), the CW1 solver build (`SRC = open(...cw1.py)` ...
  `class Screened`), and `SPQ` + `gam_pair` (field-zeroing screen, V1, V2).
- `cw1.py` is read only through TWR1's own slices, with the pin in `twr1.json["pins"]` checked; the frozen pipeline's pin
  (also in `twr1.json`) is checked too.

## Readings

1. **Units.** ARA6's `popF` gives `r3d` in m, `Mt`, `M1` in Msun, `g_true` in m/s^2 (= G Mt MSUN / r3d^2). TWR1's
   `gam_pair` takes exactly those (its r_s in m from `GP`, `MSP`). TWR1 sets `GP, MSP = wbp.G, wbp.MSUN` from the frozen
   pipeline; here they are `PL["G"], PL["MSUN"]`, the same pinned file exec'd by `XR22_common.load_pipeline`.
   x = (g_true / a0)^-1/2 = r_3D / sqrt(G M_tot / a0), with TWR1's A0 (9.3603e-11 / 1.1312e-10).
2. **V1 is available.** `make_population_full` returns `M1`; M2 = clip(q M1, 0.15) with q <= 1 and M1 >= 0.45, so M1 is
   the heavier star's mass (asserted at run time).
3. **BARE** is computed directly as gamma_PQ,avg(x) (no screen), not through `gam_pair(T = 0)`, so that K3's
   "r_s = 0 equals BARE" compares two different paths and fails under MUTATE.
4. **MUTATE** flips only `gam_pair`'s pair inequality (TWR1's own pair-rule mutation, `MUT` in its namespace). The solver
   build is made with `MUT = False` in both runs: SPQ has rscr = 0, so CQ1's in-solver line never acts on gamma_PQ,avg.
5. **K2** reproduces CW1's stored `cw1.json["curves"]["<foot>|1.9e-10|M<m>|PQ"]["avg"]` (M 0.5, 1, 1.5, 2.5; both footings)
   at CW1's stored x, to 1e-12 relative, and CW1's printed `PQ avg` row at M 1.0 Msun, g_obs 1.9e-10 in `cw1.out` to its
   three printed decimals. g_obs 1.9e-10 is GPRI, the field SPQ is built at, so this is gamma_PQ,avg itself.
   Plus: with r_s = 0 the per-pair boost equals the unscreened gamma_PQ,avg exactly.
6. **T* scan grid**: `twr1.json["G2"][foot]["rows"]` with lo <= T <= hi of `windows["<foot>|i|hees"]` (lo[1], hi[1]);
   TWR1's pooled gamma at each point is `mean` (S4 set) and `ext_mean` (16-population set). The canonical frozen point is
   TWR1's bisection point (`words["canonical|i|hees"]["bisect"]`), not a grid row; its pooled gamma (1.1787) is read there.
   The alt frozen point is the window floor and is a grid row.
7. **Shares outside r_s** per bin: binned on ARA6's projected separation (s_obs / KAU) only, without the v-tilde cap that
   `sepbins` also applies (the cap depends on the template). r_s for the shares is recomputed with TWR1's formula;
   control KS checks it reproduces `gam_pair`'s own screened fraction exactly. V2 uses the same r_s as STEP, so its
   shares are STEP's.

## Choices (stated before any graded number)

- **Power mocks:** one 20,000 x 7 standard-normal matrix from `default_rng(8)`, shared by every alternative and both
  footings (common random numbers). power_A = fraction with p < 0.05 (`scipy.stats.chi2.sf`, 7 dof) against STEP; the same
  draw around STEP gives the true-model pass rate. Control KC checks the vectorised chi2 equals ARA6's exec'd `chi2`.
- **Second population (K4, twins):** `make_population_full(PL, 1_500_000, default_rng(20261217), rng_orient=default_rng(20261239))`,
  binned by ARA6's `sepbins` source exec'd with `EST[foot].pop` bound to it.
- **Twins** go through `grade_all`, the function stage 2 runs on DR4. Data: the second seed's STEP (clean, and plus one
  noise draw `default_rng(9)` x SB) must read STEP FITS; the second seed's clean BARE must read DOES NOT FIT where the lane
  is POWERED against BARE. The noisy planted BARE (same draw) is printed as information: one draw can pass with
  probability 1 - power.
- **Blindness:** stage 1 binds ARA6's `chi2` to DR4's r_b only through a guard that accepts the NEWTON and SMOOTH labels.
- **Stage 2** re-reads DR4's bins by ARA6's pattern, requires them equal to stage 1's, refuses unless
  `tws1_stage1.json` says ready (and is not a MUTATE run) and refuses if `tws1_stage2.json` exists. It writes integer
  twins (chi2 x 1e4, p x 1e6, Delta x 1e4, the 95 % critical value x 1e4) for the Lean table.

## STOP: KR cannot pass with ARA6's population block taken as written (stage 1 NOT READY)

Every other control passes (K0, K1, K2, K3, K4, KS, KC, TWINS); only KR fails: peak RSS 2.60 to 2.96 GB over four runs
(line 2 GB). The run's own RSS markers put the peak inside ARA6's population block (0.09 GB before, 2.34 to 2.46 GB after),
before any lane code runs. A separate probe (scratch, read only) shows the cause: one `RegisteredEstimator` alone peaks at
1.82 GB, because the frozen pipeline's `model_medians` bootstraps 100 x n indices per bin on the 1.5 M master. ARA6's slice
builds two (one per footing) plus `popF`. TWR1 stayed under 2 GB (1.83) because it used a 1e6 master and never built EST.

`sepbins` uses only `EST[foot].pop`, and `.mod` is never read in this lane. There are two ways on, and Carl rules on them:
- (a) accept KR as a stated departure at about 3 GB (the machine has 64 GB), with the code unchanged; or
- (b) build the two estimator populations with the frozen `P["make_population"](1_500_000, default_rng(20261216), dr4=True)`,
  the same call `RegisteredEstimator.__init__` makes, without `model_medians`. Keep ARA6's `popF`, its K1p identity and
  `sepbins` as they are. Expected peak about 1 GB. Every template is bit-identical, because `.pop` is the same array.
  The cost: the population slice is no longer exec'd verbatim.
`tws1_stage1.json` currently says `ready: false`, so stage 2 refuses to run.
