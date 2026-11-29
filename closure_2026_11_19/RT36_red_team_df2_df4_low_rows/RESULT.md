# RT36 RESULT: red team of the data behind row 36 (DF2, DF4, NGC 147, IC 1613)

2026-11-19. TEST lane, POST HOC red-team readings under `FROZEN_CRITERIA.md` (written before any corrected
comparison). Adopts nothing, relabels no lane, changes no scorecard word. kappa = 1/2 FITTED; not theory closed.
Cold dark energy is a gravitating field component, never a particle. Footings canonical / alt, never pooled.
Run: `python3 -I rt36.py` (6 s) -> `rt36.out`, `rt36.json`. Literature inputs are PROVISIONAL web look-ups.
The external-field rule search is EFR1's; here it is a short check only.

## Words (canonical / alt)

| object | baseline R (dex) | central data-side reading | red-team max (compatible) | word |
|---|---|---|---|---|
| DF2 | -0.743 / -0.781 | -0.546 / -0.584, R+2s -0.031 / -0.069 (closes 0.27 / 0.25 of gap) | -0.104 / -0.142, R+2s +0.35 / +0.31 | **NO VERDICT, FRAGILE** |
| DF4 | -0.943 / -0.981 | -0.918 / -0.956, R+2s -0.23 / -0.27 (closes 0.03) | -0.581 / -0.619, R+2s -0.081 / -0.120 | **FAIL STANDS** |
| NGC 147 | -0.554 / -0.585 | -0.445 / -0.477, R+2s -0.23 / -0.26 (closes 0.20) | -0.090 / -0.123, R+2s +0.13 / +0.09 | **NO VERDICT** (both edges needed) |
| IC 1613 | -0.535 / -0.573 | -0.347 / -0.385, R+2s -0.12 / -0.16 (closes 0.35) | -0.020 / -0.059, R+2s +0.21 / +0.17 | **NO VERDICT, FRAGILE** (canonical) |

No object is FAIL EXPLAINED: no central reading closes half its gap. The scorecard row's FAILS is not overturned;
three of four objects reach 2 sigma only at bracket edges.

## Effect sizes (dex in g, + = toward the law; canonical, alt within 0.04)

**DF2** (gap 0.743). Tracer / dispersion: MUSE stars 10.8 (Emsellem 2019) +0.21; GCs+PNe 10.6 +0.19; KCWI stars 8.4
(Danieli 2019) -0.01; Fahrion 2025 16 GCs 14.86 +0.49, but 8.63 (+0.01) if its single highest-velocity GC is an
interloper: **one GC decides the sign** (FRAGILE). Small-N: if the law's 20.0 km/s were true, 10 GCs give an ML
dispersion <= 8.5 with P = 0.022 / 0.016; median bias of the 10-GC ML estimator 0.12 dex low. Distance: TRGB 21.7 Mpc
-0.035 (wrong way); 13 Mpc +0.19 (excluded by TRGB); 16.2 Mpc (GC-dynamics, circular) +0.09. Upsilon_V 1.8 +0.02,
1.2 +0.12. Rotation 5 km/s (edge) +0.13. Tracer radius (GCs, deep-regime V_f/sqrt(gamma), gamma 3 to 5) -0.12 to +0.10.
Equilibrium: no tidal features to 30.9 mag/arcsec^2 (Golini 2024). B reaches only if r_J <= 0.5 r_1/2 (remnant R -0.32)
to 0.25 r_1/2 (-0.02), i.e. a 3D passage within 19 kpc of NGC 1052 (projected today 79 kpc).

**DF4** (gap 0.943). Fiducial 6.3 combines 7 GCs (4.2, -0.35) and 34 h KCWI stars 8.0 (+0.21, Shen 2023); small-N on
the GCs alone P = 0.020 under the law. Distance TRGB 20.0 +- 1.6: +-0.035; 13.5 Mpc +0.17 (excluded). Upsilon 1.2 +0.12.
Max compatible: -0.58, R+2s -0.08. Equilibrium: tidal tails confirmed (Montes 2020, Keim 2022, Golini 2024; ~7 % of
stars). Under B tails need r_J ~ r_1/2: a 3D distance <= 24 kpc from NGC 1052 (impossible: projected 165) or <= 11 to
17 kpc from NGC 1035 (baryons 0.5 to 3e10, PROVISIONAL; projected 21 kpc at 20 Mpc, but its velocity differs by ~200
km/s and its distance is not tied to DF4's). A remnant cut to 0.25 r_1/2 reads -0.24 +- 0.35 (consistent); Newton
-0.10. That route needs a past pericentre inside the projected separation AND that form B's stripped phantom stays
stripped, a theory question the data cannot settle. It is the only route left for DF4.

**NGC 147** (gap 0.554). Rotation omitted by the build: Geha 2010 v_max 17 +- 2 vs sigma 16 (rising to 8 R_e):
+0.025 / +0.08 / +0.33 (low / central / edge). Upsilon_V 1.8 +0.03, 1.2 +0.14. Needs both edges. Tidal tails
(Crnojevic 2014) say tides act now, while B's r_J is >= 5 r_1/2: B's tidal model, not only its law, is strained here.

**IC 1613** (gap 0.535). The build's Upsilon_V = 2 is wrong-footed for a star-forming dIrr: 0.8 +0.21, 0.5 +0.32
(colour-based ~1.0 gives ~+0.15; PROVISIONAL). Gas (8.1e7 Msun total, 0.35 inside r_1/2) -0.03. Stellar rotation
(Wheeler 2017 v/sigma 0.48, Taibi 2024 confirms) +0.05 central, +0.25 edge. Upsilon 0.5 alone flips canonical (FRAGILE).
No host; tides cannot act.

## External field (short check; full rule search is EFR1)

1D approximation, actual-field reading. Field needed for R+2s = 0 vs field present at projected distance (a0):
DF2 0.116 vs 0.166 (fixed if 3D distance <= ~113 kpc; sigma_pred 13.3); DF4 0.116 vs 0.077 from NGC 1052 (0.20 only if
NGC 1035 is co-distant); NGC 147 1.7 vs 0.18 (10x short); IC 1613 0.20 vs <= 0.056 (4x short). So an EFE can at most
fix DF2 and possibly DF4; it cannot fix NGC 147 or IC 1613 at all. Against row 35: the MW ultra-faints see a larger
field (median 0.22 a0) and a far larger e/g_int (median 8 vs 0.26 to 1.2 for row 36). A threshold in e_ext turns the
field on for 52 of 56 row-35 rows; in e/g_int, 56 of 56 (or 9 of 56 the other way, which misses DF2's physics). Only a
threshold in the dwarf's own g_int (on if >= 0.14 a0) separates (0 of 56), and it runs against the EFE's physics
(the field matters least where g_int is high). Same host, opposite signs: NGC 147 at -0.55 vs M31's bright dwarfs
median +0.22. No monotone, physical, frozen rule satisfies rows 35 and 36 together in this check.

## LambdaCDM, equal scrutiny

DF2 / DF4 are at least as hard for LambdaCDM: a normal NFW halo predicts ~30 km/s for DF4 (Shen 2023) against 8;
it needs near-total halo stripping (DF2 shows no tidal features) or a collision origin (the bullet-dwarf trail,
disputed). NGC 147 and IC 1613 are routine for LambdaCDM (Geha 2010 needs modest dark matter, M/L_V 4.2). The
gas-rich UDGs (FRD1, AGC 114905) are low against both.

## Sources (PROVISIONAL)

Emsellem et al. 2019 (arXiv 1812.07345); Fahrion et al. 2025 A&A 697 A145 (arXiv 2503.03404); Shen et al. 2021
(arXiv 2104.03319) and 2023 ApJ 957 6 (arXiv 2309.08592); Danieli et al. 2020 (arXiv 1910.07529); Montes et al. 2020
(arXiv 2010.09719); Golini et al. 2024 A&A 684 A99 (arXiv 2402.04304); Geha et al. 2010 (arXiv 0911.3654); Wheeler et
al. 2017 (arXiv 1511.01095); Taibi et al. 2024 (arXiv 2402.01631); Kirby et al. 2014 (arXiv 1401.1208).

## Limits

Analytic Plummer law and estimator re-implemented from RB2's df_E (baseline reproduces RB2 / RB2R to 0.002 dex for
DF2 / DF4 and NGC 147 / IC 1613 canonical); NGC 147 / IC 1613 errors widened to RB2R's s. GC velocity errors in the
small-N Monte Carlo are assumed (3 to 10 km/s). Rotation enters as sigma_eff^2 = sigma^2 + k v^2 with a bracket on k
and on the luminosity-weighted v. Nothing downloaded; `_external_data/rt36/` is empty.
