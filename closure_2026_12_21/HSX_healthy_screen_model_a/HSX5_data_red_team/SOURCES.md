# HSX5 SOURCES: every datum traced

Literature was read on the web (no download, no data fetch). Data are the files on disk the record already used.

## Clusters (Q3a)

Disk: `real_research/data/globular_clusters/baumgardt_gc_parameters.tsv` and `baumgardt_gc_veldisp_profiles.tsv`
(Baumgardt's online catalogue, retrieved by the record 2026-09-03; header names Baumgardt & Hilker 2018 MNRAS 478 1520,
Baumgardt & Vasiliev 2021, Baumgardt et al. 2020, 2023).

| datum | Pal 3 | Crater (Laevens 1) | Pyxis | source of the number | red-team note |
|---|---|---|---|---|---|
| sigma_los (km/s), +up/-low | 1.70 +0.38/-0.30 | 1.96 +0.99/-0.71 | 1.24 +0.23/-0.18 (65"), 0.87 +0.22/-0.17 (193") | Baumgardt veldis page, type "RV" = Baumgardt 2017 MNRAS 464 2174 and Baumgardt & Hilker 2018 "plus updates" | the record symmetrises the error (mean of up and low) |
| number of stars | 22 | 33 | 23, 20 (43 in all) | same table | BH2018 listed Pal 3 with 14 members; the 22 come from the later updates (spectra not named on the page) |
| underlying spectra | ESO / Keck archives (BH2018 section 2: FLAMES, UVES, X-Shooter, FEROS, FORS2; DEIMOS, HIRES, NIRSPEC) | Voggel et al. 2016 MNRAS 460 3384 (MUSE, 26 members, 2.04 +2.19/-1.06, instrumental error 2.27 km/s per star, velocity gradient seen); Kirby et al. 2015 (DEIMOS, consistent with zero); Bonifacio et al. 2015 (two X-Shooter stars) | Palma, Kunkel & Majewski 2000 (6 giants, the first RV); later archive data in BH2018 (43 members, chi2_r 0.62) | as listed | Crater's per-star error exceeds its dispersion: the dispersion is a deconvolution, binaries cannot be resolved |
| binaries | BH2018: single-epoch stars kept; stars removed only when repeated measurements disagree (p < 5 per cent); members by P_i > 0.01 from an iterative velocity clip; no binary correction | same | same | BH2018 section 2 | unseen binaries inflate the measured sigma; modelled here by PAL1's CFG334 generator (unclipped, so generous) |
| distance (kpc) | 94.84 +- 3.23 | 147.23 +- 4.27 | 36.53 +- 0.66 | catalogue (Baumgardt & Vasiliev 2021) | 1 sigma corners run |
| R_GC (kpc) | 98.17 | 147.00 | 38.61 | catalogue | scaled with distance in the distance corners |
| r_h, light (pc) | 20.16 | 19.56 | 17.05 | catalogue | Plummer scale = r_h as in SHO31 |
| L_V | mass / (M/L) of the catalogue: 1.85e4/1.45, 1.21e4/1.29, 3.22e4/2.41 | | | catalogue | the record's route (SHO31) |
| M/L_V used | 1.6, 0.15 dex (SHO31; SPS for old metal-poor) | | | record | corners 1.0 and 2.2; the catalogue's dynamical M/L (1.45, 1.29, 2.41) is a Newtonian N-body fit, so printed as circular |
| MF slope (catalogue) | -1.14 +- 0.25 | -1.52 +- 0.23 | -1.44 +- 0.16 | catalogue | none is as depleted as Pal 4 (-0.34), so the Pal 4 route to M/L 0.60 (P4R1 P2) has no analogue here; low M/L only hurts model A |
| tidal radius (pc) | 229.7 | 245.8 | 132.8 | catalogue | r_t / r_h 11, 13, 8: the bins (24", 21", 65" and 193" = 11, 15, 12 and 34 pc) lie well inside; tides not modelled |
| Milky Way field | PAL1's g_of (E_lo / E_mid / E_hi; actual-field reading, Carl's convention of 11-12) converted to the Newtonian key X | | | `closure_2026_12_07/PAL1_outer_halo_globulars/pal1.py` | E corners run |
| Pal 4 (comparison) | 0.88 +0.20/-0.17, N 23, D 101.39, r_h 15.88 pc | | | catalogue; P4R1 for the likelihood | |
| Pal 14 (information) | 0.71 +0.18/-0.14, N 16 (catalogue); Jordi et al. 2009 AJ 137 4586: 0.38 +- 0.12 from 16 stars | | | | Pal 14 asks for the switch (law 1.41); it was left out of SHO31's split after the table was seen |

## Dwarfs (Q3b)

Disk: `real_research/data/dsph/lvd_dwarf_mw.csv` (Local Volume Database; columns vlos_sigma, _em, _ep, _ul, rhalf_physical,
M_V, distance_gc, ref_vlos). Each dwarf's dispersion reference as given in that table:

| dwarf | sigma (km/s) | reference (LVD ref_vlos) | note from the record / literature |
|---|---|---|---|
| Bootes II | 1.92 -0.60 +0.77 | Geha 2026 ApJ 999 140 | earlier larger single-epoch values (Koch et al. 2009) were later attributed to a binary |
| Carina III | 5.6 -2.1 +4.3 | Li et al. 2018 ApJ 857 145 | four members; LMC satellite candidate |
| Horologium I | 4.9 -0.9 +2.8 | Koposov et al. 2015 ApJ 811 62 | five members; LMC satellite candidate |
| Hydrus I | 2.7 -0.43 +0.51 | Koposov et al. 2018 MNRAS 479 5343 | LMC satellite candidate |
| Leo V | 3.37 -1.04 +1.72 | Geha 2026 | the one EXCLUDES case on Ups 4 rests on the symmetrised error |
| Pegasus IV | 3.33 -0.86 +1.19 | Geha 2026 | |
| Pictor II | 3.5 -0.9 +1.1 | Pace 2025 OJAp 8 112 | |
| Reticulum II | 3.6 -0.7 +1.0 | Walker et al. 2015 ApJ 808 108 | |
| Segue 1 | 3.97 -0.86 +0.97 | Geha 2026 | multi-epoch programmes exist for Segue 1 |
| Tucana V | 1.2 -0.6 +0.9 | Hansen et al. 2024 ApJ 968 21 | |
| Willman 1 | 4.7 -1.3 +1.5 | Chiu et al. 2026 ApJ 1002 55 | |
| upper limits | Aquarius III < 3.5, Draco II < 2.6, Phoenix II < 21.2, Segue 2 < 2.1, Triangulum II < 3.5, Tucana III < 1.5 | LVD | information only |

The law's dwarf shortfall on record: RB2 (`closure_2026_11_09/RB2_form_b_hosted_rows/RESULT.md`): MW ultra-faints, law with
the external field +1.57 / +1.56 dex (XF1 C2 statistic, no Ups, anisotropy or membership budget; SE2's joint budget read
the law-alone ultra-faint cell EXPLAINED). KSD1 and RB2 record the tidal arguments; no tidal model is run here.

## Field (Q3c)

- Band solver: `prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py` (copied as `hsx5_band.py`, one change: the field),
  pipeline `wide_binary_pipeline.py` (GEXT_PHYS = 1.9 A0_CAN = 1.778e-10, A0_ALT 1.13e-10).
- G2 estimator: SFA1 preamble (`closure_2026_12_08/SFA1_symmetric_filter_action/sfa1.py`), exec'd read-only, as SHO31.
- Fields: 1.778e-10 (G1's text and the band); 1.90e-10 (the committed pair estimator); 2.32 +- 0.16e-10 (the Sun's
  measured pull, Gaia EDR3, as SHO31 quotes it).
- Lines: G1 Q2 <= 5.2e-27 s^-2 (Park et al.); G3 Saturn's pull line 6.9e-15 m/s^2, Mars 1.40e-15 (`hsx5_own.py`, from SHO31).
