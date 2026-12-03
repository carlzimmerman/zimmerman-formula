# LNG1 SURVEY (2026-12-02): where the record has scored LCDM's own predictions, ranked by tension after escapes

Lane LNG1 ("a no-go for LCDM"). Same rules of engagement for both sides: LCDM is scored on its PREDICTIONS (published
recipes and simulations fixed before the data), never on a fit tuned to the data it is tested on. kappa = 1/2 and 5.41
are FITTED. Rule 6 stays ADOPTED. Form B on both footings, never pooled. Adopts nothing. No new data or computation
went into this file. Every number below is quoted from a committed record file (path given) or from a named published
paper. Published numbers were checked by web search on 2026-12-02 and are PROVISIONAL.

"Separates?" asks whether form B and LCDM predict different values. A no-go for LCDM helps the framework only where
form B passes.

## Ranked table (largest tension that survives its escapes first)

| # | quantity | LCDM prediction (source; fitted or predicted) | data | raw tension | strongest escape | knob or predicted? | after escapes | separates? |
|---|---|---|---|---|---|---|---|---|
| 1 | El Gordo pair speed and mass at z = 0.87 | Jubilee LCDM pair statistics (Asencio+2021/2023), predicted | Kim+2021 lensing M200 2.13e15; V_infall >= 2500 km/s from hydro fits to the X-ray morphology (Zhang+15 class) | chi 4.12 / 4.94 / 5.10 at V_infall 1500 / 2300 / 2500 (`real_research/merger_infall_2026/L370_boosted_infall_mergers.out`, El Gordo block) | lower V_infall (no hydro run reproduces the morphology below about 2500, but none has been searched at low speed with the revised mass); the tail beyond v~ 1.7 is an extrapolation (no Jubilee pair is that fast); a 2026 halo-maximum study (arXiv 2605.08353) puts El Gordo inside the 5-sigma mass envelope | mass and speed are data-side inputs, not LCDM knobs; the tail is an extrapolation | 4.1-5.1 local; after look-elsewhere over the ~15 tensions scored here, about 3.5-4.6. Not a no-go | NO: the record's framework construction is just as rare (chi 3.9-5.0; Delta chi -0.58 to +0.01, L370 A3/A4). Not computed for form B itself |
| 2 | H0 (local ladder vs CMB-anchored LCDM) | Planck LCDM 67.4 +- 0.5 (fitted to the CMB, then predicted locally) | SH0ES 73.0 +- 1.0; record's own CMB fit: 3.70 sigma (4.24 with tau prior) (`closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/RESULT.md`) | 3.7-4.2 (record), about 5-6 (literature) | data side: TRGB / JAGB ladders (CCHP 69.8 +- 1.7 to 70.4) sit between; Pantos and Perivolaropoulos 2026 (arXiv 2601.00650) find the split is "ladder vs everything else" | data-side disagreement, not an LCDM knob | 1.3-5 depending on which ladder; NOT a no-go | NO: shared by form B (its background is LCDM's; STANDING: kappa = 1/2 at Planck H0 is degenerate with 0.461 at SH0ES H0) |
| 3 | Satellite planes (MW, M31, Cen A) | LCDM-analogue frequency in DMO/hydro sims (Pawlowski & Kroupa; Mueller+18), predicted | Gaia proper motions, Cen A velocities | per system about 0.1-2 % (MW 2 % in Sawala+23, below 0.1 % in TNG for orbital poles; Cen A under 0.5 %); joint about 3-4 sigma | MW plane may be transient (Sawala+23); look-elsewhere over the plane statistics chosen after the fact | statistic choice is post hoc on both sides | about 2.5-3.5 | UNKNOWN: no lane scores LCDM; CFG391 scores the law only; no form-B number |
| 4 | Growth index gamma | 0.55 (GR) | compilation gamma 0.633 +- 0.024 | -3.22 for Planck LCDM (`closure_2026_11_19/DPV1_desi_pv_lowz_growth/RESULT.md`) | the PV papers' own gamma puts GR within 1 sigma | data-side compilation choice | about 1-3 | NO: shared by form B |
| 5 | DESI DR2 w0-wa vs Lambda | w = -1 (Lambda) | DESI DR2 BAO + CMB (+ SNe) | 3.1 (BAO+CMB), 2.8-4.2 with SNe (DESI); record: Delta AIC 5.65 / -1.46 (CSA1) | DES-SN5YR recalibration (Dovekie) removes most of the SN pull; Bayesian 2.2 (arXiv 2603.05472) | data side | about 2-3 | NO: form B ties a0 to rho_DE but its background is set by the same data |
| 6 | RC100 high-z discs, redshift trend | non-evolving NFW, predicted | RC100 | +3.0 (`real_research/rc100_audit_2026/L331_rc100_fairness_audit.out`) | RC100 baryons are halo-fit-derived (CFG303); z-growing cores are a free function | the baryons are fitted with a halo | about 1-2 | partly (framework +0.9) but on halo-derived baryons |
| 7 | RAR low-acceleration slope (SPARC, g_bar < 1e-11) | LCDM + DC14 feedback cores + Moster13 abundance matching, published recipes (`campaign_fresh_gravity/CFG477_lcdm_dc14_rar/`), predicted given baryons | SPARC 163 galaxies, Q <= 2 | slope 0.754 (mock 95 % range 0.657-0.858) vs data 0.605: about 2.7 (mock spread only) | other feedback recipes (NIHAO, coreNFW), other SHMRs; data side: Upsilon, distances, inclinations | feedback recipe is a published, calibrated prescription; the choice among recipes is an escape | not yet scored with data errors: THE FROZEN TEST OF THIS LANE | YES: form B's slope is fixed by the law with no halo freedom |
| 8 | SLUGGS ellipticals | Moster + Duffy NFW | SLUGGS | -2.44 / -2.16 (`campaign_fresh_gravity/CFG69_lcdm_comparator.out`) | M_h x3 gives -5.3, x1/3 +0.6; JAM calibration 0.0 | halo normalisation is an AM choice | about 0-2 | weak |
| 9 | Super spirals | AM halo | Ogle+ super spirals | z_9 +2.26 (law +2.34) (`campaign_fresh_gravity/CFG68_lcdm_super_spirals.out`) | lensing-mass halo relation gives +0.77 | AM choice | about 1 | NO (law same) |
| 10 | S8 | Planck LCDM | KiDS, DES | 2.31 / 1.03 in the record's HMcode x BAHAMAS likelihood (CFG592); KiDS-Legacy 2025 is consistent with Planck | baryonic feedback in the power spectrum | feedback is calibrated | about 0-1 | NOT DIAGNOSTIC for the framework (CFG592 MU2 fails) |
| 11 | Gaia DR4 wide binaries | Newton, gamma 1.000 | DR4, 7,416 pairs | +2.19 / +2.75 with full error (`closure_2026_12_02/CLOSURE_STATEMENT_GAIA_DR4_2026-12-02.md`); UNDECIDED | excess tracks RUWE; cleanest third 1.065 / 1.078 | data-side (hidden companions) | about 1 | NO: form B predicts 1.000 too |
| 12 | Quasar glide / solar acceleration (QAC1) | LFL1's predicted halo band 2.087-2.519e-10 | DR4 g_R 2.668 +- 0.120e-10 | LCDM CONSISTENT, d 1.25-1.80; form B EXCLUDED (d 3.1-4.4) (`closure_2026_12_02/QAC1_quasar_solar_acceleration/RESULT.md`) | glide 20-28 % above every direct V_c^2/R0 | data side | LCDM passes | YES, against form B, not LCDM |

## Large numbers that are NOT LCDM no-gos (why they are set aside)

- **HUD wall, LCU1: z -14 to -16 against LCDM, 1.27 dex halo deficit, binomial P 6e-60**
  (`closure_2026_11_19/LCU1_lcdm_on_hud_wall/RESULT.md`). It is set aside because form B (-0.647), MOND (-0.699) and every
  LCDM recipe (-0.60 to -0.68) miss by the same 0.65 dex. 23 of 105 HUDs sit below baryons-only Newton. A miss shared by
  every gravity theory points first at the data: inclinations (bounded at +0.07 to +0.23 dex), non-equilibrium HI, and
  3 r_h point-mass baryons. A test that kills every theory is a data problem until shown otherwise. Same rules both sides.
- **CFG23 KiDS vs Local Group control, "~7.4 sigma"** (`campaign_fresh_gravity/CFG23_lcdm_control.out`). The
  machinery itself "shortchanges standard NFW halos at R >= 0.6 Mpc" (CFG25), and the control fails KiDS outright. So
  this is a fault of the pipeline, not a prediction.
- **CFG476, dark-matter-only RAR** (rms 0.205 vs 0.099). No LCDM proponent predicts a feedback-free RAR. With DC14,
  CFG477 reads MARGINAL.
- **CFG548 Local Group timing, Z +2.3 / +2.8**: the lane's own verdict is NOT DIAGNOSTIC, the known timing-vs-flow
  tension.

## Where LCDM was scored and passed (kept beside the table, same weight)

LCDM passed: the KiDS early/late split (-0.44 sigma, CFG67); MW ultra-faints (+0.61, CFG69); X-ray ellipticals (+0.49,
CFG79); SLACS (+0.36, CFG80); X-ray groups (+0.25, CFG81); the CMB, where form B ties (CSA1, chi2 3732.755 vs
3732.756); BAO (0.47 sigma); low-z f sigma8; cluster outer shapes (SPL1, within 1.1); quasar seed timing (TIED, QSG2);
isolated-galaxy lensing (not separated, ILC1/HGE1); the MW rotation curve on DR4 (LEVEL, LFL1 / DR4MWV1); QAC1
(CONSISTENT). On the 73 matched SPARC dwarfs both models fit (LCU1).

## Ranking after escapes, and the choice of test

1. El Gordo, 3.5-4.6 after look-elsewhere. It does not separate: the framework's own construction is as rare. Its
   inputs are one object's published mass and a hydro-inferred speed, with no new raw data to run here.
2. Satellite planes, about 2.5-3.5. The statistic is chosen post hoc, and there is no form-B number.
3. H0, 1.3-5 depending on the ladder. Shared with form B.
4. RAR low-acceleration slope, about 2.7 on mock spread alone, before data errors.

Nothing in the record or the checked literature reaches 5 sigma against LCDM's own prediction after its escapes on a
quantity where form B differs. Of the items that SEPARATE form B from LCDM and that can be run on raw data in this
checkout, the strongest is #7, the RAR low-acceleration slope on SPARC. LNG1 freezes that test, over a frozen grid of
LCDM's published feedback recipes and abundance-matching relations, with data-side errors. It uses the most favourable
LCDM recipe as the after-escape number and applies look-elsewhere over the 15 items above. El Gordo stays the largest
number on record. It goes into the statement as the best number, not as a no-go.

Sources (literature, provisional): Asencio, Banik & Kroupa 2023 (arXiv 2308.00744); arXiv 2605.08353; Riess et al.
(SH0ES); Freedman et al. (CCHP); arXiv 2601.00650; DESI DR2 (arXiv 2503.14738) and arXiv 2603.05472; Mueller+2018
(arXiv 1802.00081); Sales & Navarro 2023 (arXiv 2303.10190); Pawlowski 2023 review (arXiv 2312.01830); Ludlow+2017,
Keller & Wadsley 2017, Dutton+2019 NIHAO XVIII (arXiv 1902.06751).
