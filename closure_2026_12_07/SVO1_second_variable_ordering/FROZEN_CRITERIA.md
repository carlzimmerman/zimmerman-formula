# SVO1 FROZEN CRITERIA: does one listed second variable order form B's class-level misses?

Diagnostic lane. Record data only (tables already on disk, no fetch). Committed alone before any within-class trend is
computed. Any later change is a dated entry in `DEPARTURES.md`, committed alone before use. Nothing is adopted,
re-graded or relabelled here.

## Blindness, stated plainly

NOT BLIND to the class-level misses (SPARC about 0, gas-rich UDGs about -0.65, AGC 114905 -0.73, ellipticals +0.210 /
+0.189, clusters failing high) or to any trend an earlier lane read. Earlier reads known before freezing:
- G10b's "FG1 tilt" (QX11): the trend, inside SPARC, of each galaxy's refit stellar mass-to-light ratio (Upsilon)
  against its flat rotation speed Vflat, on the action's exact AQUAL field (+0.170 canonical, +0.090 alt; line 0.15).
  It is a trend of a fitted M/L against velocity, not of the residual r used here.
- QX20 (plain law, before form B): NO SINGLE VARIABLE over M_b, v_obs, f_gas, g_N/a0, r/r_M, depth; hot systems
  (ellipticals, groups, X-COP) sit +0.32 to +0.37 dex above SPARC at matched values; UDGs (Coma) under-predicted.
  QX20 did not test a within-class slope against the across-class slope, and did not use the gas-rich UDGs.
- CDT1: 101 of 105 HUDs have SPARC rows at matched M_b and R / r_M; difference -0.64 dex (canonical).
- QX18: inside the 7 ellipticals no trend with log Mvir or log L_K (Spearman +0.11, -0.07).
Blind only to the within-class slopes of r against X1-X5 not read before.

## Footings

canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2 (the values in CDT1 / UDP1 and QX18). Each footing is
computed and worded separately, never pooled.

## Classes, points, residuals

Point = one system. r = log10(g_obs / g_pred) at the system's graded radii, as the class's own lane computed it
(positive = theory predicts too little). Form B at these radii: the cold share counted once is capped by the law
(CDT1 column R0); rule 6 applies the law unscaled inside the third caustic, which contains every graded radius here,
so the form-B prediction is the law. The script prints max |R0 - LAW| per class as a check. Second table: law-only r
(CDT1 column LAW; QX18's law).

- **D (discs):** UDP1's 153 "R5 SPARC control" rows (SPARC Q < 3, i >= 30, last three rotmod points), via CDT1's own
  machinery (UDP1 and CDT1 code executed read-only up to their output stage, nothing written). r = mean over the three
  points. Error = UDP1's s_B for the row. Note: G10a graded the SPARC RAR rms (0.0563 / 0.0558) on full curves at a
  fitted Upsilon on QX8's exact field; the ledger quotes no class mean in dex for D. The per-system D residuals on disk
  are CDT1's control rows; the reproduction target for D is CDT1's printed control median (-0.003 canonical, -0.040 alt).
- **U (gas-rich ultra-diffuse):** the 105 ALFALFA HUDs (Leisman+2017 via UDP1, with HIW1's central observed-side
  correction as CDT1 applies it) plus AGC 114905 (resolved), 106 systems. Error = UDP1's s_B. Reproduction: HUD median
  -0.65 canonical (ledger, CDT1 RESULT:23) / -0.686 alt (CDT1 output); AGC 114905 -0.73 canonical (ledger) / -0.765 alt.
  FRIDA's 9 are not in the ledger's G10c line and are not used.
- **E (ellipticals):** QX18's 7 Humphrey+2006 X-ray ellipticals, Kroupa, gas neglected; r = mean of the offsets at 2,
  4, 8 Re. QX18 grades a class mean with a galaxy-to-galaxy error and quotes no per-galaxy error, so the per-system
  error is the class's galaxy-to-galaxy standard deviation (QX18's err_galaxy x sqrt 7), floor 0.05. Reproduction:
  class mean +0.210 canonical / +0.189 alt (ledger G10d).
- **C (clusters):** G13a grades a stacked KiDS outer-shear key in Z (OTA1: 3.08-3.64), not a per-system residual in
  dex; the per-system X-COP residual under the same rule is +0.013 / +0.005 (OTA1, passing). No per-system dex residual
  reproduces the G13a miss, so **C is NOT EVALUABLE** for this lane, fixed now, before any number.

Error floor 0.05 dex on every point. Reproduction gate: a class whose recomputed statistic (median for U as CDT1 grades
it; mean for E as QX18 grades it; median for D as CDT1 prints it) differs from the target by more than 0.02 dex is NOT
EVALUABLE.

## Variables (computed only from columns on disk; per footing where a0 enters)

Characteristic radius R_c: D the mean of the three graded radii; U the graded radius (HUD 3 r_h; AGC 114905 9.9 kpc);
E the geometric mean of 2, 4, 8 Re (= 4 Re).
- X1 log10 V (km/s): D mean observed V over the three points; U the observed rotation speed the row grades (HUD
  W50 / (2 x 0.866) with HIW1's correction applied as half its dex shift; AGC 114905 26.9); E the observed circular
  speed sqrt(G M_obs(r) / r) from QX18's NFW+stars mass, mean of log over the three radii. X1 shares the observed
  velocity with r (built-in correlation; stated).
- X2 log10(g_N / a0) at the graded radii: D log of the mean g_N over the three points (UDP1's gint); U g_N at R_c;
  E mean over the three radii of log(G M_star,Kroupa(<r) / r^2 / a0).
- X3 log10 R_c (kpc).
- X4 log10 M_b (Msun): D M_star + 1.33 M_HI (CDT1); U M_star + M_gas (UDP1); E Kroupa M_star total (gas neglected).
- X5 gas fraction 1 - M_star / M_b; E is 0 (gas neglected, as graded).
- X6 hot = 1 (E), cold = 0 (D, U). No T2; X6 cannot pass alone.
A variable is scored only with at least 3 evaluable classes including D.

## Tests

- **T1 (one line across classes):** weighted least squares r = alpha + beta X over all points of the evaluable
  classes, weights w_i = (1 / s_i^2) / sum over the point's class of (1 / s_j^2), so each class carries equal total
  weight. Passes if every class's weighted mean residual after the fit has |mean| <= 0.10 dex. sigma(beta): bootstrap,
  500 draws resampling systems within each class, seed 20261207.
- **T2 (same slope inside):** per class, WLS slope b_k with weights 1 / s_i^2; error s_k = formal WLS error x
  max(1, sqrt(chi^2 / dof)). A class has power if n >= 8, X range (max - min) >= 0.5 dex (X5: >= 0.3) and
  s_k <= |beta| / 2. Every powered class must have |b_k - beta| <= 2 s_k. D must have power, else T2 is NOT EVALUABLE
  for that variable.
- **Variable word:** PASSES if T1 passes and T2 passes (D powered). FAILS if T1 fails, or T1 passes and a powered class
  disagrees. NOT EVALUABLE if fewer than 3 classes including D, or T1 passes and D lacks power. X6 can at most read
  "T1 PASSES (no T2)".
- **Matched-input row:** for each pair of evaluable classes, the systems of each class with at least one system of the
  other class within 0.2 dex in X2; matched weighted mean r of each side, sigma = max(WLS error of the mean, sd / sqrt n)
  (n = 1: WLS error). SAME INPUT, DIFFERENT MISS if some pair differs by more than 0.10 dex at >= 2 sigma; else NOT
  SHOWN. A pair with no matched system on either side is reported as NO OVERLAP.

## Controls (all must behave, else the word is NOT EVALUABLE)

- **Decoy:** X = (first 8 hex digits of sha256(name)) / 16^8, scaled to span 1 dex; it must not PASS.
- **Shuffle:** for every variable X1-X5, X shuffled within class (seed 20261207); the shuffled variable must not PASS.
- **Planted mock:** r_mock = 0.30 x X4 + Gaussian noise at each point's own error (seed 20261207), real X4; scored as
  above it must PASS T1 and T2 and return beta within 2 sigma(beta) of 0.30.

## Word per footing

ONE LISTED VARIABLE ORDERS THE MISSES (name it; if several pass, list them and add NOT UNIQUE) / NO LISTED VARIABLE
ORDERS THE MISSES (with any NOT EVALUABLE variables listed beside it) / NOT EVALUABLE (say why: fewer than 3 classes
including D pass the reproduction gate, or a control misbehaves).

## Information only, labelled POST HOC (never graded)

A class-offsets-only fit (class means, within-class rms); the best pair of variables by the largest |class mean| after
a two-variable fit under T1's weights.

## Files

`svo1.py` (run `python3 -I -B svo1.py`; numpy; reads read-only; writes only `svo1.json`, `svo1.out` here), `RESULT.md`,
optional Lean check with a `_MUTATE` twin.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
