# DR4TS2 frozen criteria: dynamical signatures that could split a gravity boost from hidden companions

**POST HOC, information only. The registered Gaia DR4 wide-binary label stays UNDECIDED on both footings whatever this lane
reads.** kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Nothing this lane
writes says the data confirm, support, rule out, prove, favour or close anything.

Committed alone, after `INVENTORY.md` (7e46e5c9a3, non-velocity columns only) and before any script that forms a velocity,
data or mock. Every change after this commit goes in an append-only `DEPARTURES.md`, each entry committed alone before it is
used, saying which numbers had been seen. Commit order: these criteria; code; forecasts (mock skies only); the data run, once;
RESULT.md.

## 0. Multiple comparisons, stated up front

Five tests (S1-S5) give six graded statistics (S2 has two: the edge E and the edge-to-median shape K). Each statistic is
graded against four boost readings (TP6 and BL, each on the canonical and the alt footing, never pooled), so the lane gives
**24 graded words**. At a 2-sigma line about one word in twenty can cross by chance (about 1.2 of 24). Every word is
reported, whatever it reads, together with the U and V numbers and the companion brackets HI and LO. No test, footing or
template is dropped after the data are seen.

## 1. Data, pools, forward model

- Samples U (d < 250 pc, 23,524 pairs) and V (250-500 pc, 27,418 pairs), loaded by `fa2_lib.load()` and
  `fa2_lib.transformed2(sample)` at a = 1, b = 0 (DR4FA2's configuration P0), read-only imports. Per pair the data give
  vtilde (`vt`), the projected separation, the photometric masses and distance as the builder forms them, the relative
  proper motion (dE, dN) and the catalogue position angle `pa_deg`.
- Pools by the catalogue separation s0: wide W = 2 <= s0 < 30 kAU (graded); close 0.3 <= s0 < 2 kAU (information only,
  where every reading's boost is negligible). vtilde < 6 (the pipeline's VTCAP) in every median and every edge.
- Mock skies: `td1_lib.sky_cx` (read-only import) with this lane's seeds: Newton + Gaia noise + perspective, every sky
  conditioned on the catalogue cuts; companions from DR4TR1's populations (`tr1_core.pop_of`, default detector switches);
  a template multiplies the true relative velocity at the orbit's true 3-D separation. New templates (section 3) enter through
  a template hook in this lane's code that falls back to `td1_lib.template_factor` for the registered ones; check K1 below
  makes sure the hook changes nothing for them.
- Seeds: sky k of family f in sample t has seed SEED[t] + 1000 FAMIDX[f] + k with SEED = {U: 20261205100, V: 20261205300};
  orbit / noise redraws use default_rng([seed, 77, 0]), companions default_rng([seed, 500 + FAMIDX[f]]).

## 2. The excess and the matched split (shared by S1, S3, S5)

- Reference: REF = 32 Newton skies with no companions and no template, per sample.
- Excess of a set of pairs X in realisation r (data or a mock sky): Delta = median(vt_r[X]) / median(vt of all REF skies on
  the pairs X, pooled) - 1.
- Cells: five equal-count bins of log10 g_N (photometric total mass, projected separation; fa2_lib.quantities "lg"), edges
  from the pool's pairs, per sample. These are non-velocity.
- Split statistic for groups A and B (defined without velocities): per cell c, Delta_A,c and Delta_B,c; common weights
  w_c = (pairs of A and B in c) / (pairs of A and B in the pool), the same for both groups (matched in log g_N); a cell with
  fewer than 20 pairs in either group is dropped and the weights renormalised. T = sum_c w_c (Delta_B,c - Delta_A,c).
- Combination of U and V: T = w_U T_U + w_V T_V with w_t proportional to 1 / sigma_fore,t^2, the weights fixed at the forecast
  stage (section 5) and reused unchanged for the data. U and V are printed beside every combined number.
- Errors of the data: bootstrap over pairs, 200 resamples within each sample (pairs carry their cells and labels; REF fixed),
  added in quadrature to the reference noise sigma_ref = SD of the statistic computed against four disjoint REF subsets of
  eight skies, divided by 2.

## 3. The two readings (mock families), per sample

| family | content | skies per sample | role |
|---|---|---|---|
| REF | Newton, no companions | 32 | reference |
| N | Newton, no companions, other seeds | 24 | known answer; forecast sigma |
| C | Newton + DR4TR1's central companion population | 24 | companion reading (graded) |
| HI, LO | Newton + DR4TR1's HI / LO corners | 12 each | companion brackets (printed) |
| TP6c, TP6a | the slight boost TP6, gamma_of_y(g_N,true / a0, 1.0725 / 1.0900, y_extN(a0)), constant field, no companions | 12 each | boost reading for S1, S2, S4 |
| BLc, BLa | the bare law (sqrt of ARA5's mu-averaged Arm A force boost at the true 3-D separation), constant field, no companions | 12 each | boost reading for S1, S2, S4 |
| TPxc, TPxa, BLxc, BLxa | the same templates with the external field at each pair's position (below), field at the Sun 1.778e-10 m/s^2 | 12 each | boost reading for S3, S5 |
| TPyc, TPya, BLyc, BLya | the same with the field at the Sun 2.078e-10 m/s^2 | 8 each | information only |
| K10 | velocity factor exactly 1.10 for every pair, no companions | 12 | known answer |

a0 enters only the templates: canonical and alt as the pipeline codes them (wide_binary_pipeline A0_CAN 9.36e-11, A0_ALT
1.13e-10; the record's 9.3603e-11 / 1.1312e-10 differ by 0.003 % / 0.1 %). Footings are never pooled: each template reading is
graded on its own footing.

**The external field at a pair's position (the unscreened law's prescription, for TPx / BLx / TPy / BLy).** The law's
external field enters through the Newtonian-equivalent field eta = eta_newton(g_ext, a0) (ARA5's Arm A solver) or
y_E = y_newt_from_obs(g_ext / a0) (the pipeline's TP6 shape). Here g_ext = g_sun sqrt((R0 / R)^2 + (K_z(|Z|)^2 -
K_z(Z_sun)^2) / g_sun^2), with R, Z from the pair's l, b, d (R0 = 8122 pc, Z_sun = 20.8 pc), the in-plane field of a flat
rotation curve (proportional to 1 / R) and the vertical field of the Kuijken-Gilmore form K_z(Z) = 2 pi G (Sigma0 Z / sqrt(Z^2 +
D^2) + 2 F Z), Sigma0 = 48 Msun pc^-2, D = 180 pc, F = 0.01 Msun pc^-3 (a stated model, not fitted). The Arm A solver is
built on a grid of g_ext and interpolated linearly in g_ext; at g_ext = g_sun the grid has a node, and check K3 requires the
node to equal `cs1_mocks.boost_of("H2_<foot>")` and the TP6 shape to equal `td1_lib.template_factor(("TP6", foot))` to 1e-10.

## 4. The tests (all splits defined without velocities)

**S1 mass ratio at matched internal acceleration.** q = min(M1, M2) / max(M1, M2) (photometric). Groups: bottom and top q
tercile of the wide pool (edges per sample). T1 = Delta(top q) - Delta(bottom q), matched in log g_N (section 2). Printed:
the middle tercile, the close pool. A law that depends on acceleration predicts T1 near 0 at matched g_N; companion and
astrometric effects can depend on q. The forecast says how much, in this model.

**S2 the escape-speed edge.** For a realisation's wide-pool vtilde values (< 6): a density on a grid 0-4 in steps of 0.005,
the histogram smoothed with a Gaussian of SD 0.06; the peak is the maximum on 0.1-3; the edge v_e is the first grid value
above the peak where the density falls below 0.25 x peak (linear interpolation between grid values). Calibrated edge
**E = sqrt(2) v_e / v_e(REF pooled)**, where v_e(REF pooled) is the edge of all 32 REF skies pooled on the same pairs: Newton
pairs with Gaia noise read sqrt(2) by construction (the noise model deconvolved by forward modelling). Second graded
statistic, the shape **K = [v_e / v_e(REF)] / [median(vt) / median(vt REF)] - 1**: the edge shift relative to the median
shift. A coherent boost rescales the whole distribution (K near 0); companions add a tail and may move the edge and the median
differently. Both graded, both combined over U and V as in section 2.

**S3 height above the plane.** |Z| = |d sin b + Z_sun|. Groups: |Z| below and above the wide pool's median |Z| (per sample).
T3 = Delta(high |Z|) - Delta(low |Z|), matched in log g_N. Boost reading: TPx / BLx (the vertical field lowers the boost a
little at high |Z|). Companion reading: C (the model's companions do not depend on |Z| except through distance and
magnitude). **Not modelled, stated here:** disruption and softening of the outer orbit by stellar encounters (older,
kinematically hotter pairs at high |Z| are more often perturbed; such pairs move faster than bound Newtonian orbits at the
widest separations) and a metallicity or age dependence of the inner-companion fraction (thick-disc and metal-poor stars carry
more close companions in published surveys). Either would make T3 positive in a Newtonian sky; neither is in the forward
model, so a non-zero T3 that neither modelled reading predicts is left open and is printed as such.

**S4 the angle between separation and relative velocity, joint with vtilde.** Per pair cos psi = (dE sin pa + dN cos pa) /
hypot(dE, dN) (pa from North through East). Graded statistic **A4 = mean |cos psi| over wide-pool pairs with vt / median(vt)
in [1.3, 3.0)** in the realisation (median over its wide pool, vt < 6), minus the same quantity of the REF skies (the mean over
the 32 skies of each sky's own A-value). A pure rescaling of velocities leaves this band and the angles unchanged, so a
coherent boost predicts A4 near 0 (a separation-dependent boost slightly otherwise); random kicks from inner companions
randomise the direction of the fast pairs. Printed: the fixed band vt in [1.0, 2.5); the band [0, 0.7) x median. This extends
DR4EC1 (which fitted the eccentricity law from the whole angle distribution) and does not repeat it. All mocks use thermal
eccentricities while DR4EC1 measured alpha near 1.4; this shifts every reading alike and is stated in the result.

**S5 Galactocentric radius.** R from l, b, d (R0 = 8122 pc). Groups: R below and above the wide pool's median R (per sample).
T5 = Delta(inner) - Delta(outer), matched in log g_N. Boost reading: TPx / BLx (inner pairs sit in a stronger field and get a
smaller boost: T5 < 0). Companion reading: C. **The forecast is computed and written first**, with the honest lever arm (the
mean R0 / R of each half and the resulting mean g_ext of each half). If the forecast separation is below 2 sigma, the word is
NO POWER, and the result states the number of pairs (and the distance volume at the present density) that would give 2 and 3
sigma: N_k = N_now (k sigma_fore / |mu_B - mu_C|)^2.

## 5. Forecast before data (mock skies only)

For each graded statistic, sample and family: the mean over the family's skies, its SD and SEM (no bootstrap). sigma_fore,t =
SD over the N skies (each against the full REF) added in quadrature to sigma_ref computed on N sky 0 (section 2). The U / V
combination weights are fixed here. Combined: mu (each family), sigma_fore = sqrt(w_U^2 sigma_fore,U^2 + w_V^2
sigma_fore,V^2). For each boost reading B (TP6c, TP6a, BLc, BLa; for S3 / S5 their x versions) against the companion reading
C: **separation = |mu_B - mu_C| / sigma_fore**. Below 2: **NO POWER** for that word, fixed before the data; the data number is
still reported with that label. The HI and LO separations are printed beside. The forecast file is committed before any
data number.

## 6. Known answers and twins (gating)

- **KA1 (N skies):** for every graded statistic, the N family's combined mean lies within 2.5 SEM of its null value (0 for
  T1, T3, T5, K, A4; sqrt(2) for E).
- **KA2 (K10 skies):** wide-pool median excess Delta within 0.01 of +0.10; E / sqrt(2) within 0.025 of 1.10; |K| < 0.03;
  |A4| within 2.5 SEM of 0 and below 0.02; T1, T3, T5 within 2.5 SEM of 0.
- **KA3 (planted boost moves the edge by the forecast amount):** for BLc and BLa, the mean E of skies 0-5 and of skies 6-11
  agree within 2.5 of their combined SEM, and the E shift of the BL family relative to N agrees in sign with the BL family's
  median shift.
- **K1 (hook):** with the template hook installed, sky_cx for the N family's sky 0 and for TP6c / BLc sky 0 equals the
  unpatched call bit for bit. **K3:** section 3's node check.
- **Twins on the data (once, with the data run):** TW-S (S1, S3, S5): the split labels shuffled within each log g_N cell, 100
  shuffles per sample: the combined mean of T within 2.5 standard errors of 0 and the shuffle SD between 0.7 and 1.4 times the
  bootstrap SD. TW-E (S2): 100 random halvings of each sample's wide pool: the mean of E(half 1) - E(half 2) within 2.5
  standard errors of 0, the SD between 0.7 and 1.4 times 2 sigma_boot(E) (same for K). TW-A (S4): the position angles
  shuffled among the wide-pool pairs in the data and, with the same permutation, in every REF sky: the combined A4 of 20
  shuffles has mean within 2.5 standard errors of 0.
- A failed known answer or twin turns that test's words into **NO WORD (check failed)**; the frozen rule's reading is printed
  beside it as information. A failed K1 or K3 stops the lane before any forecast.

## 7. The data, once per test, and the words

Data statistic T_d with sigma_d (section 2). For a boost reading B and the companion reading C:
1. Forecast separation below 2: **NO POWER**.
2. If |mu_B - mu_C| / sigma_d < 2 (the data's error larger than the forecast's): **NO POWER**.
3. Otherwise z_B = (T_d - mu_B) / sqrt(sigma_d^2 + SEM_B^2) and z_C = (T_d - mu_C) / sqrt(sigma_d^2 + SEM_C^2):
   |z_B| < 2 and |z_C| >= 2: **AS A BOOST PREDICTS**; |z_C| < 2 and |z_B| >= 2: **AS COMPANIONS PREDICT**; otherwise
   **BETWEEN**, with the qualifier "within 2 sigma of both" or "outside both, beyond the boost side / beyond the companion
   side" as it falls.
The words for HI and LO in place of C are printed as information. Both readings are written at equal strength, with what cuts
against each. The words are about the model readings as built (the registered templates, DR4TR1's companion populations,
thermal eccentricities); they are not words about gravity.

## 8. Budget and machine

At most 2 processes under `caffeinate -i nice -n 17`, at most 2 GB resident each; before each heavy stage `memory_pressure`
reads at least 30 % free (else wait); free disk checked before each stage and during long ones, never below 154 GB (decimal);
`work/` (git-ignored) under 2 GB. Skies are written one part file per sky, atomically (tmp then rename), reruns skip finished
parts, SIGTERM exits cleanly. About 488 skies at about 1-3 s CPU each. If time runs short, sky counts drop by a departure
committed before the affected stage, keeping S1, S2 and S5's forecast. No network, no fetch, no download. Every output header
carries: POST HOC, information only; registered Gaia DR4 wide-binary label UNDECIDED on both footings.

## 9. S6 feasibility notes (no data run)

Written in RESULT.md from INVENTORY.md's counts and the record: (a) white-dwarf + main-sequence pairs: presence in the extract,
pairs at 2-30 kAU, the WD mass model needed, the forecast error on the excess from the pair count (error scaling of the
wide-pool excess with 1 / sqrt(n)); (b) the RPC1 resolved pairs: internal acceleration against a0, what they can calibrate
(the absolute mass / velocity scale beside DR4JM1's k = 1.038 +- 0.005 and RPC1's 1.070 +- 0.013) and what table is on disk;
(c) an epoch split of the 66-month astrometry: what it would need, and what DR4PMA1's catalogue-level proxy reads. The epoch
data are never read or listed by this lane.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
