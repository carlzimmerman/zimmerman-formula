# DR4NF1 frozen criteria: why the DR4CS1 shell's near half reads high and its far half reads Newton-like

POST HOC, information only. Nothing here changes a registered word: DR4CS1 stays UNDECIDED on both footings; the 250 pc
labels stay UNDECIDED. Nothing is adopted. kappa = 1/2 FITTED. Footings (canonical a0 = 9.36e-11, alt a0 = 1.13e-10 m s^-2)
are never pooled. Statistical errors only, unless a systematic is stated beside a number. No sentence of this lane says the
data confirm, support, rule out or close anything. No network, no new data. Later changes go in an append-only
`DEPARTURES.md`.

## 0. Disclosure (what was seen before this file was frozen)

- DR4CS1's `RESULT.md` (gamma-hat on R 1.0525 / 1.0450, UNDECIDED both footings), including its information row: near half
  (250-375 pc, 7,115 pairs) 1.1525 +- 0.046 / 1.1475 +- 0.044; far half (375-500 pc, 5,996 pairs) 0.9750 +- 0.034 /
  1.0025 +- 0.040; mock Newton references 0.977 / 0.984.
- DR4CS1's registered conditioned mock predictions `post_build/out/cs1_predictions_mocks.json` (R = 64), whose near / far
  rows were read: H0 gamma near 0.9768 (SD 0.036) / 0.9765, far 0.9843 (SD 0.046) / 0.9827 (SD 0.050); planted T' near
  1.1076 (SD 0.044) / 1.1260, far 1.1186 (SD 0.049) / 1.1373. These were seen; this lane recomputes them on its own seeds.
- The slice pair counts (pairs only, no velocity): 250 pc catalogue < 125 / 125-190 / 190-250 pc: 1,510 / 2,680 / 3,226;
  shell 250-310 / 310-375 / 375-440 / 440-500 pc: 3,469 / 3,646 / 3,292 / 2,704.
- The 250 pc registered result (1.1375 / 1.1575) and the frozen pipeline's code. No slice, matched subset, degraded
  subset or parallax-shifted subset had been fitted when this file was committed.

## 1. Inputs (read-only)

- Shell: `real_research/data/widebinaries/dr4cs1_post/aug/wide_binaries_cs1_shell_aug.csv` (non-velocity columns, in_C1,
  ruwe_max) joined one to one by (source_id1, source_id2) to `real_research/data/widebinaries/dr4cs1_shell/sealed/
  wide_binaries_cs1_shell_sealed_velocity.csv` (unsealed once by DR4CS1 at 12:33 UTC; no longer sealed). Star columns from
  the shell's `stage_A.npz` and `stage_G_corr_primary.npz` (as DR4CS1's post-build reads them).
- 250 pc: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv`; star columns from
  `real_research/data/widebinaries/dr4_extract/stage_A.npz` and `stage_G_corr_primary.npz`.
- Code imported read-only, unchanged: DR4CS1's `cs1_harness.py` (frozen fit `gamma_fit`, DP8 `rb_stat`) and `cs1_mocks.py`
  (conditioned mock skies `conditioned_sky`, orbit pool, hypotheses), DR4NZ1's `nz1_run.py`, the frozen pipeline. This lane
  never edits them, never runs `dr4_release_day.sh` or DR4CS1's scoring command, and writes only in its own folder and the
  session scratchpad.

## 2. The fit (both footings, every subset)

gamma-hat of a subset = `cs1_harness.gamma_fit(gN, vt, foot, np.random.default_rng(20261203), mask)` (the frozen pipeline's
`bin_medians` boot 200 + `fit_gamma` on its GRID with main()'s model medians), exactly as DR4CS1 printed its halves; gN = G M_tot
/ s^2 and vt = v_perp / sqrt(G M_tot / s) as `cs1_score.arrays`. r_b = `cs1_harness.rb_stat` (DP8's weighted seven-bin mean).

**Identity check (must hold before any other number is read):** this code reproduces DR4CS1's printed halves (1.1525,
0.9750 canonical; 1.1475, 1.0025 alt) to 1e-4. **Independent second path:** the frozen pipeline CLI
(`prep_2026/gaia_dr4_prep/wide_binary_pipeline.py --catalog <half.csv>`, main()'s own rng stream, scratch CSV outside the
repository) on each half; agreement means |CLI - fast| <= 0.5 x the fast fit's sigma_fit, per half and footing.

## 3. Mock skies (this lane's own seeds)

Conditioned mock skies exactly as DR4CS1 (`cs1_mocks.conditioned_sky`, its velocity model, its builder-cut conditioning,
dwin (250, 500) for the shell and (0, 250) for the 250 pc catalogue), R = 64 realisations per sample, seeds 20261204000 + k
(shell) and 20261204100 + k (250 pc), fit stream 20261204500 + k, selection stream [seed, 77, hypothesis index].
Hypotheses (velocity factor on each mock orbit's true relative velocity):

- `H0`: Newton (pm-error factor 1.0); fitted on both footings.
- `T_<foot>`: the 250 pc-size boost, the pipeline's shape `gamma_of_y(g_true / a0, T_f, y_extN(a0))`, T_f = 1.1375 / 1.1575
  (distance-independent); fitted on its own footing.
- `TR_<foot>` (planted trend, twin only): the same shape with gamma_inf(d) = 1 + (T_f - 1) (500 - d) / 250 (T_f at 250 pc,
  1 at 500 pc, 1 + 2(T_f - 1) at 0); fitted on its own footing.

Reference of any subset = the mean over realisations of the H0 mock gamma-hat (or r_b) of that same subset; its noise = the
realisation SD. Per-subset T' = mean of T_<foot>.

## 4. Item 1: recovery per half

Per half and footing: H0 mean and SD; T' mean, SD; bias T' - T_f; the fraction of T realisations reading at or below the
data's half value (information). **FAR HALF CANNOT RECOVER A BOOST** (per footing) if (T'_far - gamma_N,far) /
SD_far(H0) < 2. Otherwise the word is not given for that footing.

## 5. Item 2: distance slices (edges fixed here)

250 pc catalogue: [0, 125), [125, 190), [190, 250) pc. Shell: [250, 310), [310, 375), [375, 440), [440, 500] pc. Per slice and
footing: gamma-hat, sigma_fit, the slice's own conditioned Newton reference gamma_N,i (H0 of that slice, its own sample's
mocks), delta_i = gamma-hat_i - gamma_N,i, sigma_i = max(sigma_fit_i, SD_i(H0)); also gamma-hat_i - T'_i (information).
Slope: weighted least squares of delta_i on the slice's median distance (per 100 pc), with intercept, weights 1 / sigma_i^2,
slope error from the weights (scaled by sqrt(chi2/dof) only if that exceeds 1; both printed). z = slope / error.
**TREND WITH DISTANCE PRESENT** |z| >= 3; **NO TREND** |z| < 2; **UNDECIDED** otherwise. Per footing.

## 6. Item 3: what differs between the halves, matching and degrading

Comparison table (median and 16 / 84 % per half; no word): observed velocity S/N v_perp / sigma_v (velocity-based,
information only), expected S/N q = v_c / sigma_v with v_c = sqrt(G M_tot / s) and sigma_v = 4.74047 (d / kpc)
sqrt((e_pmra1^2 + e_pmra2^2 + e_pmdec1^2 + e_pmdec2^2) / 2) km/s (non-velocity), parallax and pm errors, G of both stars,
RUWE max, angular separation theta = 1000 s_kAU / d_pc arcsec, log10 R_chance, total mass, share of pairs with a radial
velocity for at least one / both stars, and edge fractions: fainter star's parallax S/N in [40, 50); s within 2-2.5 or
25-30 kAU; M_tot within 10 % of 0.464 or 4.31; the pair's parallax-consistency ratio |1000/p1 - 1000/p2| / min(4 sd, 8) >
0.75; analytic sigma_vt / threshold (0.1 max(1, vt / 2), with the observed vt) in (0.6, 1].

Matching (far half restricted to the near half's distribution, by rejection, seed 20261204, no duplicates): deciles of the
union (near + far) of (a) q, (b) theta, (c) G of the fainter star; a far pair in decile j is kept with probability
w_j / max(w), w_j = (near fraction in j) / (far fraction in j). Each matched far subset gets its own mock reference (the
mask is non-velocity, so it is passed to the mocks as a subset).

Degrading (near half to the far half's velocity errors): near pairs ranked by sigma_vt = sigma_v / v_c receive the far half's
sigma_vt at the same quantile as target; each near pair's vt becomes |vt (cos phi, sin phi) + n| with n a 2-D Gaussian of
SD sqrt(max(0, target^2 - own^2)) per component and phi uniform. Data: mean over 16 draws (seeds 20261204600 + j), the
fit's sigma_fit and the draw SD printed; mocks: the same recipe applied once per realisation to the H0 and T skies, giving
the degraded subset's reference.

Gap (per footing): G0 = (gamma_near - ref_near) - (gamma_far - ref_far). For a recipe giving G1 (matched far or degraded
near replacing its half), closure = G0 - G1 and its noise sigma_move = the realisation SD of the same change on the H0 mocks.
**FAR-HALF DROP FOLLOWS MEASUREMENT QUALITY** (per footing) if at least one recipe gives closure >= G0 / 2 and closure >= 2
sigma_move. **NEAR-FAR GAP NOT EXPLAINED** if neither this word nor FAR HALF CANNOT RECOVER A BOOST holds on that footing.

## 7. Item 4: parallax zero point (data only, information)

Every star's parallax shifted by +0.044 and by -0.044 mas (OCR1): d' = 1000 / (1000 / d + delta); s and v_perp scale with
d' / d; masses re-derived by the pipeline's `mass_of_MG(MG_of_mass(M) - 5 log10(d' / d))`; no cut re-applied (pairs that
would enter or leave are not modelled; stated). Delta gamma-hat per half and footing; references unchanged.

## 8. Item 5 (information rows)

r_b per half (data, H0 reference, T reference); C1 (in_C1) per half: gamma-hat both footings and r_b, with H0 / T references
of the C1-near / C1-far subsets.

## 9. Twins (must bite; reported pass / fail, a failure is printed beside the words and not hidden)

- **No-trend twin:** on T_<foot> mocks (distance-independent boost), the section-5 slope per realisation (the same sigma_i
  rule, references from H0): pass if |mean z| < 1 and at most 10 % of realisations have |z| >= 3.
- **Trend twin:** on TR_<foot> mocks: pass if mean z <= -3 and the mean slope is negative.
- **Mutated slice:** on the real data, v_perp x 1.10 in [375, 440) only: pass if that slice's delta rises by >= 3 sigma_i and
  every other slice's gamma-hat is unchanged exactly.
- **Identity** (section 2) and **second path** (section 2).

## 10. Words and the result

RESULT.md leads with the words per footing (section 4, 6, 5), then a plain paragraph answering: which half should be believed,
or the data cannot say. Compute: `caffeinate -i nice -n 17 python3 -I -B`, at most 6 processes, checkpoints on disk, under 8 GB.
