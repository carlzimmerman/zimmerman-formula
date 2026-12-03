A THIRD SHELL CANNOT CHANGE THE ANSWER: beyond 500 pc the clean set (cleanest RUWE third, brightest third, > 4 arcsec) holds no 0.3-2 kAU pair at all, so its rise cannot be formed there; the DR4CP1 contamination ladder with a 500-700 or 500-1000 pc shell added recovers a true slight-boost (TP6) rise under companions in 22-23 or 18-19 of 100 mock skies (18 of 100 now), 5-11 of 100 once the between-sample scatter is counted. Recommendation: AGAINST the fetch.

# DR4TS1 power forecast: a third Gaia DR4 wide-binary distance shell beyond 500 pc

**POWER FORECAST, written before any pre-registration or fetch.** No network, no fetch. No velocity of any pair at d >= 500 pc
was formed, read or summarised: the counting script reads only non-velocity columns, and a key guard refuses `pmra`, `pmdec`,
`radial_velocity` and stage F's `Xc`. All third-shell velocities in this lane are synthetic, from mock skies built on moved
sample-V templates. kappa = 1/2 FITTED. Footings never pooled. Nothing adopted. No sentence here says data confirm, support or
rule out a theory. Every model assumption is marked PROVISIONAL (list at the end). Owner request relayed 2026-12-03 about 17:50
UTC: "swing the third distance shell".

**The question a third shell must answer** (from DR4UX1 / DR4CP1): does a rise of r_b with separation, of the slight-boost
(TP6) size, survive in clean, bright pairs? With all pairs the rise is already there (DR4UX1: +0.032 +- 0.008, RISE PRESENT), but
companions make the same rise. The two clean-pair readings are the DR4CP1 ladder (R0 +0.017 +- 0.021, 18 of 100 power) and the
DR4CP1 clean set (+0.036 +- 0.032).

## 1. Counts (no new data; anchored on real counts)

Rise sample = DR4UX1's cuts (G < 17 both, parallax S/N >= 40 both, cut 5, RUWE < 1.4, ipd <= 2, mass range, A_V, RV screen,
triple search, R_chance; cuts 12 and 15 off). Registered sample R = the gamma-hat chain (2-30 kAU, cuts 12, 13, 15 added).
Clean = DR4CP1's definition (own RUWE and fainter-G lowest terciles, > 4 arcsec, Q2).

| window | close 0.3-2 kAU | mid 2-30 kAU | far 30-100 | registered R | clean close | clean mid |
|---|---|---|---|---|---|---|
| U 0-250 pc (published) | 14,899 | 8,409 | 216 | 7,416 | 827 | 819 |
| V 250-500 pc (published) | 10,944 | 15,360 | 1,114 | 13,111 | 238 | 1,527 |
| slab 500-560 pc (REAL non-velocity count x V's velocity-cut fraction 0.96) | 946 | 2,800 | 227 | - | **0** | 351 before Q2 |
| 500-700 pc (model, slab-calibrated) | 2,100 | 7,617 | 630 | 6,093 | **0** | 411 |
| 500-1000 pc (model, slab-calibrated) | 2,679 | 12,139 | 1,047 | 9,415 | **0** | 546 |
| 700-1000 pc (model) | 579 | 4,523 | 417 | 3,322 | **0** | - |

The model (1/Vmax over the 27,418 V templates moved along their lines of sight) is checked twice on real counts: it predicts the
real 500-560 pc slab to 0.97 / 0.98 / 1.03 (close / mid / far, real over model), and V's near half predicts V's far half to within
1 % (close 3,619 vs 3,664; mid 7,236 vs 7,195) and 11 % (far). Variants move the 500-1000 counts by 3-4 % (thin + thick disc,
errors x 1.073); a 30 % better angular completeness is disfavoured by the slab (real/model 0.78 for close pairs).

**What kills pairs beyond 500 pc** (`ts1_counts.out`, `ts1_model.out`):
- **Cut 5 (|d1 - d2| < min(4 sd, 8 pc)).** It passes 63 % of the S/N-passing pairs at 250-500 pc and 45 % at 500-560 pc. At
  1,000 pc two G = 15 stars have sd about 28 pc, so the 8 pc cap passes about 23 %.
- **Parallax S/N >= 40 both** needs sigma_plx <= 25 / d mas: 0.036 mas at 700 pc (G below about 16.2 at the DR4 median error),
  0.025 mas at 1,000 pc (G below about 15.4). With G < 17 the survivors are heavier pairs: median total mass 1.91 / 2.00 Msun
  against 1.54 in V. Their accelerations are higher, so the TP6-size rise in the ladder statistic drops to +0.022 (T) from +0.027.
- **Angle.** For pairs passing the non-velocity cuts the measured completeness is 50 % at 2.6 arcsec, 25 % at 2.0 and 2 % at 1.0
  (logistic fit over 20-560 pc, t50 2.61 arcsec, width 0.25 in ln theta; 1.96 arcsec without the RUWE and ipd cuts, so most of the
  loss is those two cuts acting on blends). At 500-1000 pc 0.3-2 kAU is 0.3-4 arcsec. The close pool falls to about 2,100-2,700
  pairs, 86 % of them at 1-2 kAU (14 synthetic pairs at 0.3-0.5 kAU in 500-700 pc).
- **Blends in the close pool.** 52 % of the real slab's close pairs (1.1-4.0 arcsec) lie above V's top RUWE-tercile edge, against
  22 % of its 2-30 kAU pairs (49 % for V's own close pairs, so this is V's problem, a little worse). The close level, which the
  ladder uses as each cell's contamination, may track blending as much as companions there (PROVISIONAL reading).
- **The clean cut loses its power to see companions.** The RUWE excess of a companion scales with the wobble (1/d) over the
  per-scan error (worse for fainter G), so the low-RUWE third is less clean beyond 500 pc. This is modelled as the CMPv / BCMPv
  scenarios below.
- **The > 4 arcsec clean cut** means s > 2 kAU at d > 500 pc: **no clean close pair exists in any third shell** (0 in the real
  slab as well). An information variant at > 2 arcsec keeps 57 (500-700) / 83 (500-1000) clean close pairs.
- R_chance: no loss trend inside 250-500 pc (R < 0.01 in 98.7-99.4 % of the needed pairs, rising slightly with distance).

## 2. Power (mock skies of DR4CP1's machinery; U and V exactly as DR4CP1 analysed them)

The third shells are run through DR4CP1's conditioned per-pair skies (sx1_run / sr1_skies / cp1_common imported unchanged, with
the conditioning window moved to [500, D_out)), 64 main and 100 twin skies per hypothesis. U and V enter through DR4CP1's own
`prep` and skies. Check RC: the U + V ladder on DR4CP1's skies reprints DR4CP1's power exactly (18 / 2 / 54 of 100): PASS.
The third shell's errors cannot come from a data bootstrap, so they are its sky scatter x kappa = 1.30 (V's data-bootstrap over
sky-scatter variance; cells 0.89-2.13).

Rows: RISE SURVIVES (ladder) or RISE PRESENT (all-pairs rise), canonical / alt, out of 100 skies.

| statistic and scenario | U + V now | + T 500-700 | + T 500-1000 | T alone (700 / 1000) |
|---|---|---|---|---|
| **Ladder R0, TP6 boost + companions (DR4CP1 model)** | **18 / 18** | **23 / 23** | **19 / 19** | 10 / 5 |
| Ladder, TP6 + companions, T companions follow V's RUWE rank | 18 | 22 / 22 | 18 / 18 | 15 / 4 |
| Ladder, companions alone (false alarm; DR4CP1 / V-rank) | 2 | 1 / 1 | 0 / 0 | 3-4 / 1 |
| Ladder, TP6 alone (no contamination; runaway fits) | 54 | 55 | 49 | 33 / 33 |
| Ladder, Newton (false alarm) | 3 | 3 | 6 | 15 / 19 (slope not identified, D-CP1-01) |
| Ladder sigma(R0), median | 0.021 | 0.0185 | 0.019 | 0.054-0.073 |
| Ladder, TP6 + companions, tau 0.018 | 6 | 8-11 | 5-8 | - |
| Ladder, TP6 + companions, DR4UG1 tau (0.038 / 0.026) | - | 0 / 3 | 0 / 2 | - |
| **Clean-set rise (DR4CP1 definition)** | sigma 0.032 | **not formable (0 close pairs)** | **not formable** | - |
| Clean-set rise, information variant > 2 arcsec in T | sigma 0.032 | sigma 0.031 | sigma 0.030 | sigma 0.10 / 0.09 |
| All-pairs rise word (DR4UX1), TP6 + companions | 74 | 79 | 69 | sigma 0.022 / 0.016 |
| All-pairs rise word, companions alone (DR4CP1 model) | 0 | 0 | 0 | - |
| All-pairs rise word, TP6 + companions, tau 0.018 | 2 | 9 | 5 | - |

- **The ladder gains 10-13 % in sigma(R0) (0.021 to 0.0185-0.019) and 0-5 skies in 100 of power.** To read a TP6-size rise at
  3 sigma, sigma(R0) must be at most 0.0089 (0.027 / 3). That needs about 5.6 times U + V's information, and a third shell adds
  20-29 %. Alone, a third shell cannot run the ladder: on Newton skies it prints RISE SURVIVES 15-19 times in 100,
  because its cells barely spread in contamination (DR4CP1's D-CP1-01).
- **The all-pairs rise word** already reads RISE PRESENT on the data. Its false-alarm rate depends on the companion model: 0 of
  100 under DR4CP1's RUWE-linked companions, but 15 of 20 under DR4UX1's COMP (V alone), with TP6 and companion amplitudes
  correlated at -0.97 (DR4UX1 W3). A third shell does not separate the two; it is not the open question.
- **Between-sample scatter (tau).** DR4UG1 found sub-samples scattering beyond their errors by 0.107 / 0.073 in gamma. Carried
  into the rise through the TP6 template, that is 0.038 / 0.026. U against V in the DR4UX1 rise gives tau = 0.018
  (DerSimonian-Laird). With K disjoint samples the combined error cannot fall below tau / sqrt(K): 0.0104 for K = 3 at
  tau = 0.018, above the 0.0089 / 0.0108 that 3 sigma at TP6 size needs, **however many pairs the third shell holds**. Every row
  above drops to 0-11 of 100 once tau is counted.
- **Registered gamma-hat (analytic, PROVISIONAL)**, with sigma_fit = s1 / sqrt(N_R), s1 from the shell, and the shell's
  sigma_sys. The third shell's own registered-style label reads ABOVE NEWTON under a true TP6 with probability 0.07-0.17. That
  label is UNDECIDED in most skies, as both existing samples are. Combined over U + V + T without tau, P(ABOVE NEWTON | TP6) goes
  0.24 to 0.40-0.46 (canonical) and 0.39 to 0.60-0.66 (alt). With DR4UG1's tau it is 0.03 / 0.11, and the floor
  tau / sqrt(3) = 0.062 / 0.042 sits above the needed 0.024 / 0.030. Gamma-hat above companion-free Newton mocks is also not the
  clean-pair answer: companions raise it too (DR4UG1, DR4CS1 C1).

**How a combination would be done, and why it is allowed.** Words are never pooled across footings: every number above is per
footing (canonical and alt print separately; the rise and R0 carry no a0, so only the TP6 reference differs). Across samples a
combination is legitimate because the shells are disjoint in distance (no shared pair, independent noise), each sample is scored
against its own conditioned Newton mocks, and the statistic is the same. But the U + V combinations of DR4UX1 and DR4CP1 were
post hoc. A third-shell lane would have to freeze its combination before any third-shell velocity exists. Three parts would be
frozen: (i) the joint DR4CP1 ladder over every cell of every sample (one R0, one slope; effective variance; errors x sqrt(chi2 /
dof)); (ii) the DR4UX1 fixed-effect rise with a consistency chi2 and SAMPLES DISAGREE at p < 0.0124; (iii) a random-effects
version with tau fixed in advance, printed beside it or as the headline. This lane shows that (iii) caps the answer.

## 3. Cost (`ts1_cost.out`; scaled from DR4CS1's measured records)

| | 500-700 pc | 500-1000 pc |
|---|---|---|
| base-extract WHERE | parallax > 1.250 mas | parallax > 0.875 mas |
| rows (21.3 M now) | 40-43 M | 76-91 M |
| W1 base extract | 93-160 GB (the off-plane row groups were already all read at 1.75 mas: 2,175 of 6,100, against 2,168 at 3.5) | 93-160 GB |
| W2 multiple-star ids / DR3 neighbourhood / VET1 / W3 cones | 2.4 / 6.6-13 / 4.1-8.3 / 5.1-8.1 GB | 2.4 / 6.6-21 / 4.1-14 / 7.1-12.5 GB |
| **total transfer** | **111-192 GB** | **113-210 GB** |
| download | 0.6 h (12-02 rate) to 11 h (12-03 degraded rate) | 0.6-12 h |
| build to the sealed catalogue / score | 11-18 h / about 1 h | 21-38 h / about 1 h |
| DR3 proper motions (Q3, release-day session, owner login) | about 0.41 M ids, archive queue-limited | about 0.53 M ids |
| disk kept (244 GB free now) | 33-47 GB | 63-98 GB |

## 4. What would change the answer

The open question is about contamination inside the clean, bright pairs we already have. Most of the clean close pool is at
d < 250 pc (U 827, V 238, beyond 500 pc none). More pairs where companions are harder to see cannot shrink that. The tools that
can:
- **Multi-epoch ground RVs** of both stars in the clean pairs. They find inner companions directly and add the third velocity
  component.
- **High-resolution imaging** (AO / speckle) of the bright clean pairs. It finds companions at 0.05-1 arcsec that Gaia blends.
- **Epoch astrometry**: the DR4 epoch screen (DR4EA1), and **DR5** (longer baseline, smaller errors, more acceleration
  solutions; DR5 clean-subset pre-registration DOI 10.5281/zenodo.24764094). These screen companions in U and V themselves.
- **Finding the cause of the sub-sample scatter** (DR4UG1). While tau is about 0.1 / 0.07 in gamma, no pair count decides.

Recommendation: do not fetch a third shell for this question. If it is fetched for other reasons, its combination rule (section 2)
must be frozen first, and its clean set needs a new angular rule, which would be a new definition.

## Checks

RC (DR4CP1 power reproduced exactly: 18 / 2 / 54 of 100) PASS. Slab check 0.97 / 0.98 / 1.03. Near-to-far check within 1 %
(close, mid). A session-scratch diagnostic (not in git) found every one of V's 27,418 pairs in stage D and passing this lane's
non-velocity cuts, so the 0.96 ratio is the velocity-acting cuts alone.
Mock skies: at most 6 pairs left unresolved after 25 redraws in any sky.

## PROVISIONAL assumptions

1. Third-shell pairs are sample-V templates moved outward (masses, separations, sky directions, error ratios, companion
   populations kept). Pairs absent from V are not represented.
2. Angular completeness C(theta) is the logistic fitted at 20-560 pc, used down to 0.3 arcsec. ΔG dependence is ignored.
3. Vertical profile: single exponential, h 314 pc, z0 +15 pc, fitted to M_G 3.5-5.5 field stars. A thin + thick variant moves
   the counts by 1-3 %.
4. DR4 median error-vs-G relation (each star's error ratio kept), stated errors. The x 1.073 variant moves counts by 3-4 %.
5. Velocity-acting cut fractions (RV screen, triple search, R_chance) are V's (0.96).
6. Cut-15 model: sigma_vt = 4.74 d sigma_dmu / v_c (0.898 at V's distances against the measured 0.887). Cuts 12 / 13 take V's
   registered fraction (13,111 / 15,360).
7. RUWE excess diluted by (d0 / d) sigma(G0) / sigma(G); RVs kept only for G < 16.
8. Companion models: DR4CP1's (RUWE rank, 0.100 km/s per axis, mu 0.26), and the V-rank variant for T.
9. kappa = 1.30 for the third shell's bootstrap errors.
10. tau: 0.018 (U against V, DerSimonian-Laird), and DR4UG1's 0.107 / 0.073 carried through the TP6 template.
11. Gamma-hat: Gaussian; sigma_fit = s1 / sqrt(N_R) with s1 from the shell; sigma_sys from the shell's (b); companion-free.
12. Cost: transfers scaled from DR4CS1's records; rows from the extract's local slope (1.84-2.09 in log D); build time
    proportional to rows (x 1.5 high); download rates 3.07 and 0.29 GB/min.

## Files

`ts1_counts.py/.out/.json` (non-velocity counts, C(theta), vertical profile, error medians, R_chance trend),
`ts1_model.py/.out/.json` (forward model, checks, calibrated counts, synthetic samples), `ts1_skies.py` (third-shell mock
skies), `ts1_power.py/.out/.json` (RC, ladder, all-pairs rise, clean set, gamma-hat), `ts1_cost.py/.out/.json`. Synthetic samples
and skies are in the session scratch, not in git. Compute: counts 2.5 min, model 7 s, skies 4 processes under 35 s each, power
2 min.

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. No registered label changes; the 250 pc labels and DR4CS1 stay
UNDECIDED.
