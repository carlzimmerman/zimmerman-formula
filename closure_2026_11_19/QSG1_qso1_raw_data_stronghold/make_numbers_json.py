"""Write qsg1_numbers.json: the key QSG1 inputs for other lanes. All web numbers PROVISIONAL (page-read 2026-11-19).
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
"""
import json, os

P = "PROVISIONAL"
d = {
 "header": "kappa = 1/2 FITTED; not theory closed. Adopts nothing.",
 "lane": "QSG1", "date": "2026-11-19",
 "status_note": "Every web number PROVISIONAL (page-read once unless noted). FROM MEMORY marks numbers not page-read here.",
 "qso1": {
  "name": "Abell2744-QSO1",
  "z": {"value": 7.0451, "err": 0.0005, "source": "arXiv 2308.05735v2 abstract", "flag": P},
  "magnification": [
   {"mu": 6.2, "shear_factor": 3.52, "source": "Juodzbalis+26 Nature 653, 1017 (arXiv 2508.21748), Methods 'Conventions'", "flag": P},
   {"mu": 5.8, "image": "A", "source": "arXiv 2501.13082v2 Sec 5.1", "flag": P},
   {"mu_range": [5.8, 6.15], "source": "arXiv 2505.22567v6 Sec 2", "flag": P}],
  "masses_logMsun": [
   {"method": "dynamical, MOKA3D 3D kinematic model (PSF, i fitted)", "tag": "DYN", "logM": 7.7, "err": 0.3, "inclination_deg": [52, 2],
    "source": "Juodzbalis+26 Nature (2508.21748), main text + Methods 'MOKA3D', Ext Data Table 1", "flag": P},
   {"method": "dynamical, 1-D rotation curve point mass, bins at 100 and 150 pc, inclination unconstrained (lower limit)", "tag": "DYN_LOWER",
    "logM": 6.75, "err": 0.15, "source": "Juodzbalis+26 Nature main text; Methods gives +-0.05 fit error", "flag": P},
   {"method": "spectroastrometric enclosed mass, r_spec 12.5 +- 4.7 pc (lower limit, i unconstrained)", "tag": "DYN_LOWER",
    "logM_range": [6.70, 7.2], "inclination_corrected_range": [6.9, 7.2], "source": "Juodzbalis+26 Nature main text; Methods MOKA3D paragraph", "flag": P},
   {"method": "virial, broad Hbeta FWHM 2800 +- 250 km/s", "tag": "VIR_HB", "M": 4e7, "err_plus": 2e7, "err_minus": 1e7,
    "source": "Furtak+24 Nature (arXiv 2308.05735v2) abstract", "flag": P},
   {"method": "virial, broad Halpha, Reines & Volonteri 2015, A_V 2.1", "tag": "VIR_HA", "logM": 7.59, "err": 0.3,
    "source": "Ji+25 BlackTHUNDER (arXiv 2501.13082v2) Sec 5.1", "flag": P},
   {"method": "virial, broad Hbeta, Greene & Ho 2005, A_V 0.66", "tag": "VIR_HB", "logM": 7.2, "err": 0.3,
    "source": "arXiv 2501.13082v2 Sec 5.1", "flag": P},
   {"method": "virial, broad Halpha with Balmer absorption modelled (published v2)", "tag": "VIR_HA", "logM": 7.2, "err": None,
    "err_note": "abstract gives none; 2505.22567v6 Sec 6 quotes this work as 7.1 +- 0.3",
    "superseded": "v1 gave 6.3-6.7", "source": "D'Eugenio+ (arXiv 2503.11752v2, MNRAS) abstract", "flag": P},
   {"method": "electron-scattering broadening model fitted to QSO1 lines", "tag": "ES", "logM": None,
    "note": "no number printed; 'underestimates the BH mass by nearly 2 dex' vs dynamics", "source": "Juodzbalis+26 Nature main text, Fig 3; Suppl Fig 8", "flag": P},
   {"method": "RECORD refit of the public cube (L327/L329), Kepler", "tag": "RECORD",
    "logMsin2i": {"PSF_free": 5.88, "PSF_ge_0.16": 6.47, "PSF_0.185": 6.84},
    "note": "PSF measured 0.190 arcsec; narrow line unresolved; no resolved velocity gradient (7.3 +- 12.7 km/s across 0.2 arcsec); at i 52 deg the Kepler mass runs to the 1e6 bound; published dynamical mass not robustly recoverable from public data",
    "source": "real_research/bhstar_audit_2026/BHSTAR_AUDIT_AND_DOOR_SWING_2026-09-22.md sec 5-7", "flag": "RECORD"}],
  "host": {
   "Mstar_upper": {"value": 2e7, "basis": "dynamical, exponential disc n=1; radius not stated in main text (Suppl 1.7)", "source": "Juodzbalis+26 Nature; 2505.22567v6 Sec 6", "flag": P},
   "MBH_over_Mstar_lower": {"value": 2, "source": "Juodzbalis+26 Nature abstract", "flag": P},
   "Mdyn_upper_Ji": {"values_Msun": {"n1_rotation": 4.4e8, "dispersion": 1.2e8, "n1_3sigmaFWHM": 2.0e8, "dispersion_3sigmaFWHM": 5.5e7}, "Re_pc_upper": 30,
                     "narrow_Hbeta_FWHM_kms_upper_3sigma": 75, "source": "arXiv 2501.13082v2 Sec 5.2", "flag": P},
   "MBH_over_Mdyn": {"range": [0.15, 1.2], "source": "arXiv 2503.11752v2 abstract", "flag": P},
   "narrow_sigma_kms": {"value": 22, "err_plus": 6, "err_minus": 5, "source": "arXiv 2503.11752v2 abstract (G395H)", "flag": P},
   "extended_mass": "NFW, Plummer, NSC fits collapse to a point; 'any extended mass component is sub-dominant at the <200 pc scales probed'; 'does not imply that QSO1 resides outside of a dark-matter halo' (Juodzbalis+26 Methods, NFW paragraph)",
   "stellar_Balmer_break_alternative_Mstar": {"value": 4e9, "source": "Ma+25 as quoted in 2501.13082v2 Sec 5.2 fn 6 (second-hand)", "flag": P}},
  "metallicity": [
   {"region": "R < 150 pc", "logZ_over_Zsun": -2.32, "err_plus": 0.09, "err_minus": 0.12, "diagnostic": "[OIII]5007/Hbeta_narrow, Sanders+24", "source": "arXiv 2505.22567v6 Sec 4, Table 2", "flag": P},
   {"region": "annulus 150-300 pc", "logZ_over_Zsun_upper": -2.41, "source": "arXiv 2505.22567v6 Table 2", "flag": P}],
  "L_bol_erg_s": [
   {"value": 1.1e45, "err": 0.3e45, "source": "arXiv 2308.05735v2 abstract", "flag": P},
   {"value": 2.6e44, "basis": "Hbeta, Stern & Laor 2012", "source": "arXiv 2501.13082v2 Sec 5.1", "flag": P},
   {"value": 1.2e45, "basis": "5100 A continuum", "source": "arXiv 2501.13082v2 Sec 5.1", "flag": P}],
  "eddington_ratio": [
   {"value": 0.3, "source": "2308.05735v2 abstract", "flag": P},
   {"range": [0.05, 0.24], "source": "2501.13082v2 Sec 5.1, 6.1", "flag": P},
   {"value": 0.09, "source": "2503.11752v2 abstract", "flag": P},
   {"value": 0.02, "alt": "0.01 or lower", "L_Edd": 7.6e45, "source": "Juodzbalis+26 Nature main text after Fig 3", "flag": P}]},
 "other_holes_z_ge_7": [
  {"name": "GN-z11", "z": 10.6, "logM": 6.2, "err": 0.3, "method": "virial (local relations), ~5x Eddington", "source": "arXiv 2305.12492v2 abstract", "flag": P},
  {"name": "UHZ1", "z": 10.073, "z_err": 0.002, "M_range": [1e7, 1e8], "method": "X-ray/bolometric, Eddington ASSUMED", "Mstar": 1.4e8,
   "source": "z, Mstar: arXiv 2308.02750v3; mass: arXiv 2305.15458v2 abstract", "flag": P},
  {"name": "GHZ9", "z": "~10 (spectroscopic 10.145 FROM MEMORY)", "M": 8.0e7, "err_plus": 3.7e7, "err_minus": 3.2e7, "Lbol": 1.0e46,
   "method": "bolometric, Eddington ASSUMED", "source": "arXiv 2403.14745v1 abstract", "flag": P},
  {"name": "CAPERS-LRD-z9", "z": 9.288, "logM": 7.58, "err": 0.15, "conservative_range": [6.65, 8.50], "method": "virial broad Hbeta (FWHM 3500)", "Mstar_upper": 1e9,
   "source": "arXiv 2505.04609v4 abstract", "flag": P},
  {"name": "CEERS_1019", "z": 8.679, "logM": 6.95, "err": 0.37, "method": "virial broad Hbeta (FWHM ~1200), 1.2 +- 0.5 Eddington", "logMstar": 9.5,
   "source": "arXiv 2303.08918v2 abstract (ApJL 953 L29)", "flag": P},
  {"name": "UNCOVER-20466", "z": 8.50, "logM": 8.17, "err": 0.42, "method": "virial broad Hbeta (FWHM 3439 +- 413), ~0.4 Eddington", "Lbol": 6.6e45,
   "source": "arXiv 2308.11610v4 abstract", "flag": P},
  {"name": "z=7.3 LRD in overdensity", "z": 7.3, "M": 5e8, "Lbol": 10**46.6, "method": "as given in abstract (method not stated there)",
   "halo_min_logM": [12.0, 0.8, -1.0], "r0_hinv_cMpc": [8, 2], "source": "Schindler+25 Nat Astron (arXiv 2411.11534v2) abstract", "flag": P}],
 "lrd_number_density_cMpc3": [
  {"z": [6.5, 8.5], "n_integrated": 7.5e-5, "limit": "M_UV < -16.5 (sum of 1-mag bins -17..-22)", "n_complete": 2.1e-5, "limit_complete": "M_UV < -18.5",
   "selection": "photometric LRDs; 71-81% broad-line in RUBIES subset (F444W<26.5)", "source": "Kocevski+ (arXiv 2404.03576v3) Table 4; integration this lane", "flag": P},
  {"z": [4.5, 6.5], "n_integrated": 8.5e-5, "limit": "M_UV < -16.5", "source": "arXiv 2404.03576v3 Table 4; integration this lane", "flag": P},
  {"z": [6.5, 8.5], "n_integrated": 5.1e-5, "limit": "M_UV < -16.5", "n_complete": 1.3e-5, "limit_complete": "M_UV < -18.5 (complete to ~-19 at z 7)",
   "source": "Kokorev+24 (arXiv 2401.09981v4) Table 2; integration this lane", "flag": P},
  {"z": [6.5, 8.5], "n_integrated": 5.2e-5, "limit": "L_bol 10^44.5-10^47.5 erg/s", "source": "arXiv 2401.09981v4 Table 2 (Lbol LF); integration this lane", "flag": P},
  {"z": [4.5, 6.5], "n_integrated": 8.3e-5, "limit": "M_UV < -16.5", "source": "arXiv 2401.09981v4 Table 2; integration this lane", "flag": P},
  {"z": [4.2, 5.5], "n": 1e-5, "limit": "M_UV -21 to -18, spectroscopic broad Halpha", "source": "Matthee+24 (arXiv 2306.05448v3) abstract", "flag": P},
  {"z": [5, 9], "n_per_mag": 1e-5, "limit": "M_UV -16 to -20, spectroscopic", "source": "Greene+24 (arXiv 2309.05714v1) abstract", "flag": P},
  {"z": [8.5, 9.5], "n": None, "note": "NOT FOUND: no published density; single objects only (search 2026-11-19)"}],
 "bh_mass_function_z4.5_6.5": {"note": "lambda_Edd = 1 assumed (lower limit)", "n_logM_ge_6.75": 2.0e-5, "n_logM_ge_7.25": 7.4e-6,
   "source": "arXiv 2401.09981v4 Table 2; integration this lane", "flag": P},
 "lrd_halo_mass_clustering": [
  {"z": 7.5, "logMh_upper": 10.1, "z_low": 3.5, "logMh_low_z": 11.3, "N": 98, "source": "Zhang+26 Nat Astron (arXiv 2606.02773v3) abstract", "flag": P},
  {"z": 7.3, "logMh_min": 12.0, "note": "one object", "source": "arXiv 2411.11534v2", "flag": P},
  {"z": [3, 10], "result": "LRD neighbourhoods less dense than galaxies'; halo mass upper limits only", "source": "arXiv 2506.04004v4 abstract", "flag": P}],
 "lcdm_models": [
  {"name": "ASTRID", "seed": "4.4e4-4.4e5 Msun in halos >= 7.4e9 with M* >= 3e6", "accretion": "Bondi boost 100, eps 0.1, up to 2 Eddington",
   "n_LRD_z5_8": 3.68e-7, "source": "LaChance+ (arXiv 2512.13957v2) Sec 2.2, Table 1", "flag": P},
  {"name": "BRAHMA (lenient)", "seed": "1.5e5 Msun in halos down to ~1e8 with dense metal-poor gas", "accretion": "Eddington-limited Bondi, eps 0.2",
   "n_LRD_z5_8": 2.04e-4, "needs": "overmassive BHs (M_BH/M* ~0.1) enshrouded in dense gas", "source": "arXiv 2512.13957v2 Sec 2.1, Table 1", "flag": P},
  {"name": "CAT (episodic super-Eddington)", "seed": "light Pop III remnants; heavy 1e5 with LW J > 300 J21", "duty": "1-4%", "bursts_Myr": [0.5, 3],
   "lrd_density": "Eddington-limited model >=1 dex short at L_bol 1e45-1e47; SE model ~1 dex short at L_bol >~ 1e46.5", "source": "Trinca+26 MNRAS (arXiv 2412.14248v2) Sec 2.3, Sec 5, Fig 6", "flag": P}],
 "pbh_accounts": [
  {"name": "De Luca+ PRL (Johns Hopkins)", "arxiv": "2512.19666v2 (PRL DOI 10.1103/6y1w-87pd)", "direct_formation": "excluded 1e4-1e11 Msun by CMB mu-distortion (Gaussian threshold statistics)",
   "mergers": "need ~1e4 seeds of 1e3 per halo; f_PBH ~1e-4 (optimistic CMB bound) to reach LRD density",
   "accretion": "seed ~1e3 Msun from z ~1000, Bondi lambda free 1e-3 to 1; f_frag <~ 1e-2 (M* <~ 1e-2 M_PBH); target Z ~ 10^-2.08 Zsun",
   "verdict": "accretion route marked viable; direct and merger routes not", "flag": P},
  {"name": "Zhang, Liu, Bromm, Kuhnel", "arxiv": "2512.14066v2 (ApJL)", "initial_PBH_Msun": 5e7, "placed_at_z": 3400, "final_M_z7": 6e7, "f_Edd_mean": 0.0081,
   "f_PBH": "box <~ 8e-4; LRD population <~ 3.2e-7", "uses": "Planck18 collisionless dark matter field (LCDM-equivalent)", "flag": P}],
 "seed_arithmetic": "see qsg1_arith.json (t_Edd 450.5 Myr SI; t(7.0451) 752.2 Myr Planck18)"
}
here = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(here, "qsg1_numbers.json"), "w") as f:
    json.dump(d, f, indent=1)
print("wrote qsg1_numbers.json")
