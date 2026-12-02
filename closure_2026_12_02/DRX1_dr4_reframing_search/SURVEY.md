# DRX1 survey: where can Gaia DR4 split form B from LCDM's own prediction?

2026-12-02 (release day). Survey only: no Gaia DR4 row, no outside kinematic row and no dispersion profile was read
for it. kappa = 1/2 and 5.41 FITTED. Footings canonical (a0 = 9.3603e-11 m/s^2) / alt (1.1312e-10), never pooled.
Rule 6 stays ADOPTED. Adopts nothing. Cold dark energy is the record's name for a gravitating field component, not a
particle. Look-up values from memory are PROVISIONAL.

## Verdict in one line

**Nothing reaches a clean 3 sigma.** The best available is new: the outer-to-inner dispersion ratio of nearby
massive globular clusters, where form B's screening length L* (21.7-27.0 pc canonical, 22.9-24.6 pc alt, CQ1) sits
inside the cluster. Forecast 2.5 to 4.5 sigma combined over the best 6 to 8 clusters, limited by modelling
systematics, and one-sided: it can exclude form B's REST reading, it cannot confirm it. Everything else is at or
below about 1.5 sigma, or has no computable form-B prediction.

## What the record says form B is, where it matters here

- The law g^2 / (a0 + g) = g_N acts above the screening length L*; below it v3s's stiffness screens (CQ1 window,
  D10 floor 21.7 / 22.9 pc, CFG820 bound from NGC 2419, Pal 4, Pal 14). Wide binaries (s <= 0.15 pc) are Newtonian
  (CQ2: gamma - 1 <= 4.5e-5), exactly as LCDM.
- CQ2 states two readings for a small system: REST (static hedgehog; gamma - 1 = (s/L*)^2 F) and MOVE (a moving
  system carries no hedgehog; Newton exactly). The globular lanes D10 and CFG820 used REST with the Milky Way's
  external field. Under MOVE every cluster test below is Newton and gives no split.
- External field: the owner's 11-12 decision fixes the Milky Way's own environment (actual-field reading). For a
  system inside the Milky Way the field is the Milky Way's field at that system (as D10 used).
- Master task list row 73 (MW25, open / globular clusters and tidal tails): "no computed prediction ... later lane".
  So the cluster test below is new to the record.

## Ranking

Separation = |form B - LCDM| / total error, forecast before any data. "Screened" = whether form B is screened at
the scale that carries the signal.

| rank | test | form B (both footings) | LCDM's own prediction | DR4 role + outside data | forecast | screened? |
|---|---|---|---|---|---|---|
| 1 | **Nearby globular clusters: outer / inner dispersion ratio** (NEW) | ratio raised over Newton by 6-9 % (47 Tuc, NGC 3201, NGC 4372, omega Cen, NGC 4833), 4-5 % (M4, M22, NGC 6752, NGC 6397), canonical / alt in `survey_gc_forecast.out` | Newton (no dark matter in globular clusters; the cluster's own light / mass profile) | DR4 proper motions of members (both components, 66 months); Baumgardt's compiled line-of-sight profiles beside | **2.5-4.5 sigma combined**, about 2-3 per cluster; systematics-limited (profile shape, anisotropy, mass segregation, tides); one-sided | no: the signal sits at 2-4 rh_l, 8-30 pc, at and above L*; under MOVE, yes (no split) |
| 2 | LMC reflex on the outer halo | 21-28 km/s (RFX1 R1 / R2) | 30-45 km/s for an LMC of 1-2e11 | DR4 PMs of 50-120 kpc halo stars + DESI MWS / H3 RVs | about 1-1.5 sigma: published measurements already spread 24-44 km/s | n/a |
| 3 | LMC rotation curve | 86-93 km/s at 5-8 kpc for M* 2.7e9 (law, actual Milky Way field at 50 kpc) | 94-108 km/s (NFW, M200 1-2e11, c-M relation) | DR4 LMC PMs + HI | about 1 sigma: the stellar mass (+-30 %) moves form B by +-7 % (`survey_lmc_forecast.out`) | no |
| 4 | Local midplane density / K_z | phantom about 0.44 rho_b in the plane | rho_DM about 0.01 | KZD1 (running) | KZD1: 0-0.5 sigma on shape; the retired PD 1.8-2 | no |
| 5 | Outer rotation curve / quasar glide | | | OCR1 0.7 sigma; QAC1 1-3 sigma, hurts every model alike | as frozen | no |
| 6 | Milky Way dwarfs: sigma vs external field with DR4 orbits | boosts +6.6 to +8.5 % (MW27) | stripped halos | DR4 orbits + published dispersions | power 58-84 % at 3 sigma, but MW27 is RETIRED THEORY in TASKS; rows 35-37 already graded | no |
| 7 | LMC satellites bound to the LMC (Car II, Car III, Hyi I, Hor I) | LMC effective mass about 2.5e10 (LMC1) | 1-2e11 | DR4 PMs + outside RVs | 1-2 sigma, and only through a chance-coincidence model that needs LCDM's own satellite phase space | n/a |
| 8 | Stream tracks (GD-1, Pal 5): potential flattening | law's phantom disc | near-spherical halo | DR4 PMs + DESI MWS / S5 | below 1 sigma at R 14-20 kpc (halo-dominated on both; KZD1 found no vertical separation nearer in) | no |
| 9 | Escape speed at the Sun | about 550 km/s (log potential to the field takeover near 800 kpc) | 530 +- 30 | DR4 high-velocity tail | below 1 sigma | no |
| 10 | Pal 5 / outer-cluster tail asymmetry | unscreened at r_J 50-100 pc > L*: MOND-like asymmetric escape expected | bar / subhalo, model-dependent | DR4 + S5 | not computable today: no frozen form-B N-body code | partly |
| 11 | Open-cluster tail asymmetry (Hyades, Praesepe; Kroupa+22 style) | Newtonian: r_J about 10 pc < L*, escape is screened; the cluster's pull beyond L* is about 2 % of the tide, raised by about 30 % | Newtonian, symmetric | DR4 | **0 sigma by construction**: form B = LCDM here | yes |
| 12 | Wide binaries | Newton (gamma 1.000) | Newton | release chain | **0 sigma**: identical | yes |
| 13 | dSph internal proper-motion dispersions | | | DR4 per-star PM errors at G 19-20 are about 100 km/s at 76 kpc, against sigma about 9 km/s | not measurable with DR4 (needs HST / JWST) | no |
| 14 | M31 / M33 proper motions + HI | | | DR4 bulk PM | no gravity lever beyond the timing argument (CFG522 / CFG548) | n/a |
| 15 | Satellite plane / orbital poles | no prediction (form B has no satellite-formation rule) | about 0.1-1 % frequency | DR4 PMs | no form-B number to split | n/a |

## Why rank 1 is the only candidate near 3 sigma

- In the Milky Way, at kpc scales, form B is the law and LCDM's halo is tuned to the same rotation curve, so every
  galactic observable reached so far differs by a few per cent at most (KZD1, OCR1, QAC1, LFL1).
- Below L*, form B is Newton, like LCDM (wide binaries, open clusters).
- At 8-30 pc in clusters with no dark matter in LCDM, form B switches from screened to the law in the Milky Way's
  field (x_e 2-4.7 near the Sun). That makes the dispersion profile rise against Newton's. With L* in the record's
  window the rise is larger than with no screening at all for the low-concentration clusters (NGC 3201: +8.1 % with
  L* against +2.3 % with L* = 0), so the shape is form B's own, not plain MOND's.
- The signal is 4-9 % in a ratio that DR4 measures to about 1-1.5 % (statistics) per rich cluster; the Newtonian
  reference carries about 2-3 % of model systematics (density profile, anisotropy, mass segregation, potential
  escapers). Mass segregation and the bright tracers make Newton's outer ratio lower, not higher, so they do not
  mimic form B; potential escapers do, which is why the outer annulus stops at 0.3 r_t.

## What goes forward

- **DRX1a: nearby globular clusters, DR4 proper-motion dispersion ratio, form B (REST) vs Newton.** Criteria frozen
  and committed alone before any DR4 row or any dispersion profile is read. Labelled as the best available, forecast
  2.5-4.5 sigma, one-sided.
- Nothing else is frozen: no other candidate reaches 2 sigma with a computable form-B prediction.

## Files

- `survey_gc_forecast.py` / `.out`: the cluster forecast (D10's solver imported unedited; structural columns only of
  `real_research/data/globular_clusters/baumgardt_gc_parameters.tsv`; crude flat 230 km/s Milky Way field).
- `survey_lmc_forecast.py` / `.out`: the LMC rotation forecast.
- Record read for the ranking: CQ1, CQ2, D10, CFG820, H5, X3 (screening); LMC1, RFX1 (LMC); KZD1, OCR1, QAC1, BMS1,
  RPC1 notes; DR4TL1 TASKS.md rows 56, 73, 74; FORM6.
