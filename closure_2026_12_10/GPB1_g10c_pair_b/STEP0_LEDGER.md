# GPB1 step 0 (2026-12-10): every G10c lane on record, and which data assumptions behind the HUD speeds are untested

Lane GPB1 (gap pair B of OCS1, `closure_2026_12_10/OCS1_outside_charge_class/`, origin fc200b60f0): G10c (the
faint gas-rich ultra-diffuse galaxies, HUDs, rotate too slowly for the law) against the equivalence principle.
Id checked free (`ls closure_2026_12_*/`, `git log --oneline origin/main -400 | grep GPB1`: none). Written before any
GPB1 code or number. Information only; adopts nothing; changes no gate word. kappa = 1/2 and 5.41 FITTED. Footings
canonical a0 9.3603e-11 / alt 1.1312e-10 m/s^2, never pooled. Cold dark energy is a gravitating field component.
Carl's decision (2026-12-10, `closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md`) made G0b a no-go;
G10c is one of the honest open gaps.

## A. G10c lanes on record (verdict as each lane printed it; canonical / alt)

| lane | folder | what it did | verdict |
|---|---|---|---|
| UDP1 | closure_2026_11_19/UDP1_udg_population_host_field | 105 HUDs, i 60, point mass at 3 r_h | -0.698 / -0.735 |
| HIW1 | closure_2026_11_19/HIW1_udg_hi_width_red_team | width -> V_c forward model (R_t, sigma, asymmetric drift, i selection W50^-3/4) | NO VERDICT; HUD central -0.647, best corner -0.419 |
| INC2 | closure_2026_11_19/INC2_udg_inclination_selection | inclination selection bias | CANNOT (FRAGILE toward PARTLY) |
| TRG1 | closure_2026_11_19/TRG1_hud_archival_distances | archival distances | DISTANCE DOES NOT RESCUE |
| LCU1 | closure_2026_11_19/LCU1_lcdm_on_hud_wall | LCDM on the HUD wall | LCDM FAILS LOW (-0.661 R1+NFW) |
| RTG10 | closure_2026_12_03/RTG10_red_team_g10_rows | red team of G10 source data | G10c FAILS / FAILS |
| HCR1 | closure_2026_12_08/HCR1_hud_joint_corner | every justified red-team correction jointly | STANDS / STANDS, -0.422 / -0.459 [.., -0.285 / -0.323]; LCDM -0.361 FAILS LOW |
| RAW10 | closure_2026_12_09/RAW10_g10c_raw_hi | raw ALFALFA spectra + raw DR10 images, own steps (91 HUDs) | STANDS / STANDS, -0.507 [-0.569, -0.379] / -0.545 [-0.606, -0.416] |
| SMR1 | closure_2026_12_09/SMR1_hi_size_mass_radius_g10c | each HUD at its own HI size-mass radius | PASSES at 3 R_HI, FAILS like-for-like at SPARC's 0.92 R_HI (convention-driven) |
| ORI1 | closure_2026_12_09/ORI1_orientation_free_g10c | orientation-free population fit with selection | PARTIAL / PARTIAL (letter NOT EVALUABLE): all-HI-aligned -0.20 / -0.23; data-calibrated ~50 % aligned ~-0.41 / -0.44 |
| RHC1 | closure_2026_12_09/RHC1_resolved_hud_kinematics | 3-D forward model on Gault+2021 cubes | NOT EVALUABLE; cubes read -0.79 / -0.83, deeper than single dish by -0.28 |
| FMX1 | closure_2026_12_09/FMX1_controlled_hud_forward_model | controlled 3-D FM v5 | no RESULT on record; v5a K2 FAIL (DDO168 0.214) |
| TLT1 | closure_2026_12_10/TLT1_hud_tilt_audit | tilt audit on the Gault cubes | NOT EVALUABLE / NOT EVALUABLE; tilt part, not all |
| RAW_CUBE | deepseek_push/AGENTS_2026_12_10/RAW_CUBE | AGC 114905 raw VLA 17A-210 C+D | CONFIRMS THE CENTRAL TILT; -0.837 / -0.876 |
| RAW_CUBE2 | closure_2026_12_10/RAW_CUBE2_17a210_huds | AGC 114905 re-measure (C+D); other HUD EBs requested | i 25 +- 4; -0.837 / -0.876 (measure only, no RESULT) |
| MLS1 | closure_2026_12_09/MLS1_mals_cube_agc748816 | AGC 748816 MALS cube | NOT EVALUABLE (cube not public) |
| HLD1 | closure_2026_12_09/HLD1_holdout_survivor_test | hold-out of SRF2 formulas; FRIDA rows | survivors are unit artefacts; G10c FAILS / FAILS; FRIDA -0.346 / -0.384 |
| SRF2 | closure_2026_12_09/SRF2_speed_free_symbolic_regression | speed-free symbolic regression | no survivor robust to units / noise |
| VFR1 | closure_2026_12_09/VFR1_speed_free_regrade | SR_LAW regraded without measured speed | NO SURVIVOR WITHOUT MEASURED SPEED |
| EFH1 | closure_2026_12_09/EFH1_hud_external_field | external field on the HUDs | NO / NO (HUDs in weaker fields than SPARC) |
| SOC1 | closure_2026_12_09/SOC1_stars_only_coupling | boost sourced by stars only | MOVES / MOVES (-0.17), fails the tidal-dwarf hold-out; no action |
| LAW1 | closure_2026_12_09/LAW1_varying_law_search | varying law nu(y, X) | NO MEMBER BEATS FORM B |
| LAW2 | closure_2026_12_09/LAW2_first_principles_search | first principles; LCDM like for like on RAW10 rows | NO MEMBER BEATS FORM B; LCDM -0.46 to -0.56 FAILS LOW: SHARED FAIL |
| CLU1 | closure_2026_12_09/CLU1_clue_ledger | clue ledger | NO SHARED DRIVER |
| AGE1 | closure_2026_12_09/AGE1_finite_response_medium | finite response time | NO / NO |
| KMS1 | closure_2026_12_09/KMS1_motion_screen_two_dr4_outcomes | motion screen | ties form B; G10c not lifted |
| HZR1 | closure_2026_12_09/HZR1_highz_rotator_search | high-z rotators (a0(z)) | STILL DATA-GATED; not a HUD lane |
| HIP1 | closure_2026_12_09/HIP1_hi_test_preregistration_DRAFT | public HI-test pre-registration (DOI 10.5281/zenodo.25026671) | build only |
| OCS1 | closure_2026_12_10/OCS1_outside_charge_class | pair B carried | G10c x WEP printed beside |
| deepseek_push waves 2-8 | deepseek_push/AGENTS_2026_12_09*/ | Wave 3: beam +0.002 to +0.045, estimator axis cannot rescue | carried |

## B. Data assumptions behind the HUD speeds: tested? by which lane? largest allowed lift on the data on disk

"Lift" = movement of the 91-HUD median toward the -0.10 line (canonical; alt runs about 0.04 lower throughout).

| # | assumption | tested? (lane) | largest allowed lift on record | status |
|---|---|---|---|---|
| 1 | inclination (per galaxy) | RAW10 (DR10 q, +0.14 in), HIW1, INC2, HCR1 (+0.144), ORI1 (orientation-free -0.20 most favourable, ~-0.41 data-calibrated), TLT1 (NOT EVALUABLE), RAW_CUBE (AGC 114905 i 25 +- 4) | up to +0.31 (ORI1 all-aligned); the line needs sin i ~ 0.41 for every HUD (HIW1) | TESTED, unsettled |
| 1b | the per-galaxy q estimator under a face-on-enriched SELECTED sample (ellipticity noise bias at q -> 1, intrinsic disc ovalness of face-on discs); RAW10's K was calibrated on isotropic planted tilts with no ovalness | NO | unknown sign and size; by hand up to ~+0.1 | UNTESTED |
| 2 | distance | RAW10 B6 (H0 74: +0.025), TRG1, HCR1 | +0.03 | TESTED |
| 3 | asymmetric drift / pressure support / turbulence | HIW1 (+0.06, in central), HCR1 (sigma 4-10: +0.016), Wave 3, RAW10 via K | +0.02 beyond central | TESTED |
| 4 | beam smearing | single-dish widths: none; resolved: Wave 3 (+0.002 to +0.045), RHC1 (resolved reads deeper), RAW_CUBE | +0.05 on resolved rows | TESTED |
| 5 | non-circular motions, warps, lopsidedness | NO (RAW10 B12 and ledger A4: not testable without resolved data; TLT1: 2-3 beams too coarse) | broadening deepens; only an outer warp toward face-on lifts (= item 1) | UNTESTED, NOT EVALUABLE on disk |
| 6 | HI disc thickness | RAW10 B4 (optical q0 0.2-0.5: +0.024), HIW1; HI-morphology tilts: a thick layer raises i (deepens); line-of-sight mixing in ring fits lowers apparent V (lifts) - inside Mancera Pina's 3-D fit only | by hand <= +0.05 for AGC 114905 | PARTLY TESTED |
| 7 | gas mass: helium 1.33, molecular / ionised gas | HIW1 (1.36: 0), HCR1; extra phases ADD mass and deepen | <= 0 (1.33 is the primordial minimum) | TESTED by sign |
| 7b | HI flux scale | HIW1 (x0.9: +0.03), RAW10 B2 (ours / Leisman 1.001), RAW_CUBE flux 0.97 x ALFALFA | +0.03 | TESTED |
| 7c | flux Eddington bias near the ALFALFA limit (peak S/N median 5.5 in RAW10) | NO | by hand <= +0.015 | UNTESTED |
| 8 | stellar M/L | RAW10 (x0.5: +0.019), HIW1, HCR1 | +0.03 | TESTED |
| 9 | R_out choice | RAW10 B7 (drops out in the deep regime), SMR1 (convention-driven), ORI1 (disc mass deepens) | convention, not data | TESTED |
| 10 | sample selection on ORIENTATION (W50 flux-limit, surface brightness) | HIW1 (W50^-3/4), INC2, ORI1, HCR1 (betas 0-1.12) | inside item 1 | TESTED |
| 10b | sample selection on the INTRINSIC speed residual (width-dependent detection keeps slow rotators at fixed flux; the sample sits near the limit) | NO | by hand <= +0.04 | UNTESTED |
| 11 | W50 measurement and the width -> V conversion K | RAW10 B1, B5 (K x1.10: +0.08), HIW1 (R_t: +0.06-0.09), HCR1 | +0.09 | TESTED |

## C. Choice for stage 1

The untested items evaluable on the data on disk are 1b, 7c and 10b. All three are properties of how the 91 HUDs were
selected and measured, so they are tested together as one forward model of the selected sample (SEL) on RAW10's own
rows (`FROZEN_CRITERIA.md`). Item 5 (and 6 for AGC 114905) needs data not on disk: resolved HI at well over 3 beams
per disc radius, e.g. the VLA B-configuration project 20A-095 visibilities of AGC 114905 (~1.04 TB, raw) or
higher-resolution MeerKAT / VLA cubes of the Gault+2021 HUDs. That part is named and stopped (no web fetch in this
lane).
