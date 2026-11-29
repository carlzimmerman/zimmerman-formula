# TRG1 FROZEN CRITERIA: archival redshift-independent distances for the HUD low, and the distance escape for AGC 242019

Frozen 2026-11-19 20:15 EST, before any catalogue, archive or literature look-up is run and before any look-up result is
used in a law comparison. TEST lane. Adopts nothing, relabels nothing, touches no scorecard and no sealed file (MIR1's
PREDICTION_AGC242019.md and SEAL.md are read, never edited). kappa = 1/2 FITTED; not theory closed. Cold dark energy is
a gravitating field component, never a particle. Footings canonical (a0 9.3603e-11) and alt (a0 1.1312e-10), never
pooled. Not blind: HIW1's numbers (HUD median -0.647 central canonical) and MIR1's sealed window are known.

## Rows searched

- H: the 105 ALFALFA HUDs of HIW1 (Leisman+2017 rows not in FRIDA I), at the Leisman positions and catalogue Dist.
- F: the 12 FRIDA I objects (the 9-10 HIW1 FRIDA rows plus AGC 114905, AGC 198477), AGC 242019 among them.
- M: the Mirashi six (UGC 6438, UGC 7983, UGC 9500, AGC 191707, AGC 220901, AGC 733302), positions resolved by name.

## Search protocol (all of it is run for every row; a failed service is logged, not silently skipped)

S1 NED-D: NED's redshift-independent distance service per object name (AGC / UGC designations); every entry is
   recorded with its method and reference code.
S2 VizieR cone searches, radius 30 arcsec around each position, in: Cosmicflows-4 (Tully+2023, J/ApJ/944/94),
   Cosmicflows-3 (J/AJ/152/50), EDD TRGB compilation (Anand+2021, J/AJ/162/80), Updated Nearby Galaxy Catalog
   (J/AJ/145/101). If a catalogue id is unknown or unreachable, logged as such.
S3 MAST: CAOM cone search for HST and JWST science observations within 3 arcmin of each position (programme, instrument,
   aperture/detector, filter, exposure time, whether the target position lies in the footprint). Hubble Source
   Catalog (HSC v3) cone, radius 1 arcmin, for any row with HST imaging. HLSP products listed if present.
S4 Literature: arXiv API full-text-free search (title/abstract) for "TRGB" / "tip of the red giant branch" / "distance"
   combined with each object that has HST/JWST coverage, plus AGC 242019 and AGC 114905 by name; WebSearch only as a
   pointer, numbers from it are PROVISIONAL.
Downloads: at most 150 MB in total, into `_external_data/trg1/`, read with `python3 -I`. Catalogue queries preferred over
images. No image is downloaded unless S3 finds HST/JWST imaging deep enough (see TRGB section).

## Distance classes

- PRIMARY (graded): TRGB, Cepheids, SBF, SN Ia, masers, RR Lyrae, eclipsing binaries, measured on the object itself.
- GROUP (reported, FLAGGED, graded only on a separate flagged line): a CF4 / NED group distance whose value rests on
  primary distances of other members.
- CIRCULAR (reported, never graded): Tully-Fisher, baryonic TF, fundamental plane, any distance that assumes a
  mass-velocity scaling relation; it assumes the relation the residual tests.
- FLOW (baseline, never a rescue): Hubble-flow and flow-model distances, including the catalogue Dist itself.

## Residual with a new distance (prediction side and data side unchanged; chain reused read-only)

H and F rows: HIW1's central chain (`hiw1.py` imported read-only: stat inclination q0 0.35, R_t 0.5 R50, sigma 8, ADC
on, H0 70), with the row's distance replaced by D: masses x (D/D_cat)^2, radii x (D/D_cat) (done through the chain's own
distance scale factor, the H0 slot: H0_eff = 70 D_cat / D). Delta = log10(g_obs / g_pred), dex in g.
M rows: MIR1's `mir1.py` evaluate() imported read-only at its central corner, with its distance factor f = D / D0
(dex in V, as MIR1 reports).
AGC 242019 additionally: MIR1's sealed window and grading rule, unchanged (PASSES / FAILS / NO VERDICT, both footings).

## Words (per object with a PRIMARY distance D_T +- sigma_T; both footings must agree, else NO VERDICT (FOOTING))

sigma_Delta,D = |Delta(D_T + sigma_T) - Delta(D_T - sigma_T)| / 2 (distance part only; HIW1 graded the conversion).
- DISTANCE RESCUES: Delta(D_T) + 2 sigma_Delta,D >= -0.10 and Delta(D_T) - 2 sigma_Delta,D <= +0.10.
- DOES NOT RESCUE: Delta(D_T) + 2 sigma_Delta,D < -0.10 (still low), or Delta(D_T) - 2 sigma_Delta,D > +0.10
  (overshoots; written DOES NOT RESCUE (HIGH)).
- NO VERDICT: footings disagree, or the catalogue-distance residual is already >= -0.10 (nothing to rescue: NO VERDICT
  (NOT LOW)).
- NOT EVALUABLE: no PRIMARY distance exists for the object (the expected word for most rows).
- FRAGILE flag: the word flips when D_T moves by +-1 sigma_T, or when the inclination estimator is UDP1's i = 60 deg
  instead of the central one, or H0 67 / 74 in the residual chain.

## Population (H rows, 105)

P1. Needed factor: f_need = D_needed / D_cat for the central canonical median to reach -0.10 and 0.
P2. Monte Carlo (2000 draws, seed 19): each row's distance D = (V_flow - v_pec) / 70 with V_flow = 70 D_cat and
    v_pec ~ N(0, sigma_v), sigma_v in {200, 250, 300} km/s (independent per row), plus a coherent term (one common
    N(0, 300) km/s offset for all rows; and separately a common scale error N(0, 5 %)), floor D >= 1 Mpc. The class
    median of Delta is recomputed per draw (the Delta-D dependence is taken from the chain itself, checked by KA3).
    A CF4 flow-model distance per row, if S2 returns one, is used as a further variant (median with CF4 distances).
Population word (both footings): DISTANCE RESCUES if the 2.5 percentile of the shifted median is >= -0.10;
DOES NOT RESCUE if the 97.5 percentile is < -0.10; NO VERDICT otherwise. Reported: the sigma_v (independent) that would
be needed for the 97.5 percentile to reach -0.10.

## TRGB (only if S3 finds HST/JWST imaging of a row deep enough)

Depth needed: M_TRGB(F814W) = -4.05 (blue, metal-poor), so m_TRGB = mu - 4.05; a detection needs the photometry
complete (>= 50 %) to at least m_TRGB + 0.5. For AGC 242019 at the window (12.3-17.5 Mpc, mu 30.45-31.21) m_TRGB =
26.4-27.2; at the flow distance (30.8 Mpc, mu 32.44) m_TRGB = 28.4.
Frozen method (if attempted): stars from the HSC (or HLSP) catalogue within 1.5 r_e of the centre, colour cut
0.8 <= F606W - F814W <= 1.6 (or the JWST equivalent), background from an equal-area annulus 3-5 r_e subtracted,
Gaussian-smoothed luminosity function (GLF, sigma = photometric error), Sobel edge kernel [-1, 0, +1] on the 0.05 mag
binned smoothed LF, edge = strongest response brighter than the 50 % completeness limit minus 0.3 mag; uncertainty by
500 bootstrap resamples. Extinction from SFD x 0.86. TRGB KA: the same code on HSC photometry of a galaxy with a
published HST TRGB (chosen from the Anand+2021 list with HSC coverage) must land within 0.15 mag of the published tip.
If the photometry does not reach m_TRGB + 0.5: NOT EVALUABLE, with the depth needed stated.

## Hand estimate (written before any look-up)

In HIW1's chain g_N = G M / R^2 is distance-free (M ~ D^2, R ~ D) and V_c is distance-free, so g_obs = V^2/R ~ 1/D and
Delta(D) = Delta(D_cat) - log10(D / D_cat) (in V for M rows: -0.5 log10). The HUD median -0.647 needs the HUDs to be on
average 10^-0.647 = 0.225 of the catalogue distance (factor 4.4 closer); to reach -0.10, factor 3.5 closer. HUD cz is
1800-8400 km/s (median 5400); sigma_v 250 km/s is about 5 % in distance, so independent peculiar velocities move the
median by about 0.01 dex and a coherent 300 km/s offset by about 0.03 dex: expected population word DOES NOT RESCUE.
Primary distances: expected none for the HUDs (median 79 Mpc, mu 34.5, m_TRGB about 30.5, beyond HST); AGC 242019 is the
only row near enough for an HST TRGB and none is known to UDL1 / MIR1. Expected per-object word NOT EVALUABLE.

## Known-answer checks (all must pass before any graded word)

KA1 The imported chain reproduces HIW1's D_B_can_central for 3 HUDs (AGC 322019, AGC 103796, AGC 113790) at the
    catalogue distance to within 2e-3 dex.
KA2 MIR1 evaluate() at f = 1 reproduces mir1_table.csv Delta_central for AGC 191707 (canonical) to within 2e-3.
KA3 Distance scaling: for 3 HUDs, Delta(D_cat / 2) - Delta(D_cat) = +0.301 +- 0.01 dex (g); for AGC 191707 the MIR1 chain
    gives +0.151 +- 0.01 dex (V).
KA4 (TRGB, only if attempted) as above.

## MUTATE (must bite)

M1 law nu = 1 (form B -> Newton): the H rows' Delta must equal Newton's to 1e-9 and the population word must change
   (Newton is HIGH in HIW1).
M2 planted distance: feeding each H row a fake PRIMARY distance D_T = D_cat x 10^Delta_cat (sigma_T 5 %) must give
   DISTANCE RESCUES for every row; feeding D_T = D_cat must give DOES NOT RESCUE for every row with Delta_cat + 2
   sigma_Delta,D < -0.10. A grader that cannot produce both words fails M2 and no word is issued.
M3 AGC 242019 planted TRGB at 14.5 +- 0.7 Mpc must PASS both footings; at 30 +- 1.5 must FAIL both (MIR1's worked example).

## Amendments

Any change after freezing goes in AMENDMENTS.md, dated, before the result it affects.
