# DGA1 — audit of the assumptions under the DESI groups quiescence lead (frozen criteria)

Committed alone, before any script, table or number of this lane exists. Never edited after the
commit; every change goes in `DEPARTURES.md` with its reason.

Information only. Not a gate row; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L*
FITTED; footings (canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10 m/s^2) never pooled.

## Question

The record (QW18-QW31, note GQS1, closure attempt of 2026-12-17) reports, on the DESI DR1 BGS group
catalogue v1.0, that at fixed stellar mass a group's satellite quiescent fraction s_q predicts its
velocity-dispersion residual under form B (Model S +0.0570 dex/SD, z +25.17, n 9,855; Model E
+0.0543, z +14.63), and reads the mean offset (+0.238 dex) as hot gas from 235 X-ray-matched groups.
Those lanes were run by other agents and rest on choices made by the catalogue's authors. This lane
asks: **does the slope survive (i) an independent re-implementation and (ii) the catalogue-level
assumptions the earlier lanes did not test?** It also grades whether the 235 X-ray groups can stand
for the rest.

## What the catalogue assumes (read before this file; sources in the report)

A1. Group membership, IS_SAT, P_SAT, M_HALO: halo-based finder (Tinker self-calibrated), LCDM halo
    mass function, NFW profile, virial velocity window; **colour-dependent** satellite threshold
    and central weight. Record: finder-free sigma (QW21). Untested: s_q still uses IS_SAT.
A2. QUIESCENT: fibre-spectrum Dn4000 against a luminosity-dependent threshold, g-r < 0.65 forced
    star-forming; unreliable for faint galaxies. Untested: a definition without the flag.
A3. Flux limit r < 19.5, no volume limit; the authors correct group luminosity by a factor that
    grows with redshift. Record: redshift entered as one linear covariate. Untested: a
    volume-limited sample, redshift bins, a non-linear redshift control, a planted-null mock.
A4. 20.7 % of targets have no spectrum, preferentially in dense regions, and carry assigned
    redshifts and looked-up masses. Record: velocities use Z_ASSIGNED_FLAG == 0 only; the aperture
    mass also uses only those rows. Untested: the mass those rows leave out.
A5. Redshift precision about 10 km/s; no per-galaxy error in the catalogue. Untested: a
    quiescent-only error.
A6. eRASS1 gas masses inside an R500 fixed by a lensing-calibrated mass and a halo mass function;
    235 of the groups are X-ray detected. Untested: whether those 235 are typical.

Scout counts taken before this file, from the catalogue columns alone (no dispersion, residual or
fit computed): 2,229,741 rows; 15,910 groups with >= 5 rows at Z_ASSIGNED_FLAG == 0; of these with
median z in [0.02, z_hi]: 1,005 (0.06), 1,936 (0.08), 3,222 (0.10), 6,803 (0.15), 13,329 (0.25).

## Data (on disk, outside version control, read-only; hashes verified first)

- `_external_data/desi_dr1_bgs_groups_v1.0/bgs-groups-dr1-v1.0.fits`, sha256
  `fa209a94993c9500ef04960b367ec55dcc799e9a3d0ac00bf2af762add39368b`.
- `_external_data/erass1_clusters_bulbul2024/erass1cl_primary_v3.2.fits` (hash printed).

## Own pipeline P (written from the criteria texts of QW18/QW21/QW24/QW26; imports no record code)

1. Group list: rows sharing IGRP; velocity members Z_ASSIGNED_FLAG == 0; N_spec >= 5; z_grp = median
   z; 0.02 <= z_grp <= 0.25; v = c (z - z_grp)/(1 + z_grp); three passes of 3 sigma_gap clipping;
   >= 5 survive; gapper sigma in [50, 1500] km/s; centre = circular-median RA and median Dec of the
   survivors. Distances: flat, Omega_m = 0.3, H0 = 70.
2. Finder-free measurement: tracers = every row with Z_ASSIGNED_FLAG == 0; 500 kpc projected
   aperture; z_c re-centred three times to the median z of tracers with |v| < 1000 km/s; window
   |v| < 1000 km/s (count N0); three passes of 3 sigma_gap clipping; N_ap >= 5; sigma_fw = gapper,
   in [50, 1500]; M_ap = sum WEIGHT x 10^LOGMSTAR over survivors; R_ap,rms = projected rms radius.
3. bias_fw: truncated-Gaussian mocks with the same clipping, from a pre-computed table in
   (N0, sigma) (400 mocks per node, own seed), not 50 mocks per group. Declared departure.
4. r = log10 sigma_fw - log10 sigma_law(M_ap) - bias_fw, sigma_law^4 = (4/81) G M_ap a0; regime cut
   G M_ap / R_ap,rms^2 < 0.5 a0.
5. s_q = WEIGHT-weighted QUIESCENT fraction of the IS_SAT survivors (>= 1 needed).
6. **Model S**: r ~ 1 + lM + lM^2 + N_ap + log10 N_ap + z(lgR) + z(lgR)^2 + z(zc) + z(s_q), z(.)
   standardised over the kept rows. s = coefficient on z(s_q); SE = delete-one jackknife over
   HEALPix nside-8 RING pixels of the group centre; z = s/SE.

## Tests (each per footing)

**T0 reproduction.** REPRODUCED if own Model S s is within 15 % of 0.0570, z >= 15, n within 5 % of
9,855, and the QW21 form (F4 of all survivors, no lgR/zc terms) is within 15 % of 0.0655. Else
NOT-REPRODUCED; the later tests still run and the lane word carries the flag. s_S below is the own
Model S coefficient.

**T1 volume limit** (A3). For z_max in {0.10, 0.15}: DMk95 = 95th percentile of APP_MAG_R -
ABS_MAG_R over spectroscopic rows with |Z - z_max| <= 0.005; M_lim = 19.5 - DMk95 - 0.10. Re-run P
with tracers restricted to ABS_MAG_R <= M_lim, on list groups with z_grp <= z_max and final
z_c <= z_max; everything (N, M_ap, s_q, R, sigma) from those tracers. s_ref = Model S on the
flux-limited measurement of the same groups. Words: NO-DATA (n < 500); SURVIVES-VL (z >= 5, s > 0);
ABSORBED-VL (s + 2 SE < 0.5 s_ref); UNDERPOWERED-CONSISTENT (z < 5 and |s - s_ref| <= 2 SE);
WEAKENED-VL otherwise.

**T2 redshift** (A2, A3). (a) Model S inside each z_c quartile, global standardisation: Z-STABLE if
all four s > 0 with z >= 3 and max - min <= 3 sqrt(SE_max^2 + SE_min^2); Z-TREND if a weighted
linear fit of s on median z_c has |z| >= 3; MIXED otherwise. (b) Model S + z(zc)^2 + z(zc)^3:
SURVIVES (z >= 5), ABSORBED (z < 2), PARTIAL otherwise.

**T3 fibre completeness** (A4). c = N_spec / (N_spec + N_nospec) counting all rows inside the
500 kpc projected aperture at any redshift. (a) Model S + z(c). (b) Model S with M_ap -> M_ap / c
throughout (law, regime cut, lM). (c) Model S on groups with c >= 0.9 (NO-DATA if n < 1000;
ABSORBED if s + 2 SE < 0.5 s_S). (d) Model S with M_ap -> M_ap + sum WEIGHT x 10^LOGMSTAR of the
non-spectroscopic rows in the aperture that share the modal IGRP of the survivors.
SURVIVES-COMPLETENESS if z >= 5 and s > 0 in (a), (b), (d) and (c) is not ABSORBED;
ABSORBED-BY-COMPLETENESS if z < 2 in any of (a), (b), (d) or (c) is ABSORBED; PARTIAL otherwise.

**T4a pipeline null** (planted null on the real groups). For every list group replace the window
tracers' velocities by Gaussian draws of SD 10^0.25 sigma_law(M_win) truncated at 1000 km/s, M_win
the mass of the N0 window tracers; run P unchanged. 20 realisations. PIPELINE-CLEAN if
|mean s| <= 0.10 s_S; PIPELINE-ARTEFACT if mean s >= 0.5 s_S; PIPELINE-PARTIAL otherwise.
**T4c planted signal.** The same with SD multiplied by 10^(0.0570 z(s_q,real)); 5 realisations;
RECOVERS if mean s / 0.0570 is in [0.7, 1.3], else the recovery fraction is quoted beside every
coefficient of this lane.

**T4b flux-limit null** (A3; law-abiding groups with real member populations, seen deeper in
redshift). Parents: list groups with z_c <= z_par (0.08; second declared run 0.06), members = the
real survivors with ABS_MAG_R <= M_par, M_par the faintest magnitude complete at z_par (T1 rule);
>= 5 members. Truth: M_true = sum WEIGHT x 10^LOGMSTAR of the members; each member gets a velocity
from a Gaussian of SD 10^0.25 sigma_law(M_true) truncated at 1000 km/s. Observation at each
z' in {0.10, 0.12, 0.14, 0.16, 0.18, 0.20, 0.22, 0.24} (and at the parent's own z): keep a member
if ABS_MAG_R + DMk_class(z') <= 19.5, DMk_class the median APP_MAG_R - ABS_MAG_R at |Z - z'| <=
0.005 for its QUIESCENT class; then P's clipping, N >= 5, sigma range, M_ap, s_q, R (positions in
kpc unchanged), z_c = z', bias table, regime cut, Model S on the stacked mock rows; jackknife by
the parent's pixel. 20 velocity realisations. NO-DATA if < 300 parents or < 1,500 mock rows;
FLUX-LIMIT-CLEAN if mean s <= 0.2 s_S; FLUX-LIMIT-ARTEFACT if mean s >= 0.5 s_S;
FLUX-LIMIT-PARTIAL otherwise. Printed: the mock's zc and log N coefficients beside the real ones.

**T5 quiescence without the flag** (A2). s_q,col = WEIGHT-weighted fraction of IS_SAT survivors
with G_R above the median G_R of spectroscopic rows in their 0.5-mag ABS_MAG_R bin. Model S with
z(s_q,col). COLOUR-ROBUST (z >= 5, s > 0); FLAG-DEPENDENT (z < 2); PARTIAL otherwise.

**T6 satellites without the finder** (A1). s_q,ff = WEIGHT-weighted QUIESCENT fraction of all
survivors except the most massive. Model S with z(s_q,ff). FINDER-FREE-ROBUST (z >= 5, s > 0);
FINDER-DEPENDENT (z < 2); PARTIAL otherwise.

**T7 redshift error** (A5; information). Add Gaussian noise of 20, 40, 80 km/s to quiescent tracers
only (5 realisations each), re-run P, fit the change of s as k eps^2. eps* = sqrt(s_S / k).
Z-ERROR-NEGLIGIBLE if k <= 0 or eps* >= 50 km/s (five times the stated precision);
Z-ERROR-POSSIBLE otherwise.

**T8 hot gas** (A6). Match: eRASS1 system within 500 kpc projected and |BEST_Z - z_c| <= 0.01,
MGAS500 > 0, nearest if several. NO-DATA if < 100 matched.
- G1: each matched group against its 5 nearest unmatched kept groups in standardised (lM, log N_ap,
  z_c); Delta r = mean stars-only r of matched minus controls, bootstrap SE (1,000).
  XRAY-REPRESENTATIVE (|Delta r| < 0.03 and < 2 SE); XRAY-HOTTER (>= 0.03 and >= 2 SE);
  XRAY-COLDER (<= -0.03 and <= -2 SE); MIXED otherwise.
- G2: r_gas with M_ap + M_gas in the law, on the matched groups: GAS-CLOSES-MATCHED (|median| <=
  0.05), GAS-SHORT (> 0.05), GAS-OVERSHOOTS (< -0.05); bootstrap interval printed.
- G3 (printed): matched fraction, median M_gas / M_ap, Spearman of M_gas / M_ap with s_q.

## Controls

- K1: 200 permutations of z(s_q) in Model S: z >= 5 in 0/200, z >= 3 in <= 10/200. Else VOID.
- MUTATE (declared, separate output files): in T4b the truth is broken on purpose, SD multiplied by
  10^(0.0570 z(s_q,parent)). The MUTATE mean s must exceed the normal mean s by >= 0.0114 (one
  sided). If it does not, the flux-limit mock cannot see a slope and T4b is VOID.

## Lane words (per footing)

Slope: **NOT-REPRODUCED** (T0 fails) · **ARTEFACT-FOUND** (any of T1 ABSORBED-VL at either cut, T2b
ABSORBED, T3 ABSORBED-BY-COMPLETENESS, T4a PIPELINE-ARTEFACT, T4b FLUX-LIMIT-ARTEFACT, T5
FLAG-DEPENDENT, T6 FINDER-DEPENDENT) · **SURVIVES-AUDIT** (T0 REPRODUCED; T1 SURVIVES-VL at one cut
at least and neither cut ABSORBED or WEAKENED; T2b SURVIVES; T3 SURVIVES-COMPLETENESS; T4a
PIPELINE-CLEAN; T4b FLUX-LIMIT-CLEAN or NO-DATA, said so; T5 COLOUR-ROBUST; T6 FINDER-FREE-ROBUST)
· **PARTLY-ARTEFACT** otherwise, with the share of s_S each test removes.
Gas: the G1 and G2 words, reported as they are.

## Not tested here

Whether the slope is hot gas that tracks quiescence, a dark halo, or a second argument of the law;
orbit anisotropy; an independent group catalogue. A surviving slope is still a pointer only.
