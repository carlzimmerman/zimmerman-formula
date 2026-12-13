# QW5_QCD_DE_JOIN — SOURCES

Every file read for this lane, with the commit pin of the file's last change on branch main
(`git log -1 --format=%h -- <path>`, read at run time). The lane wrote only inside
`qwen_4_push/AGENTS_2026_12_12/QW5_QCD_DE_JOIN/`. Nothing here was edited.

## The external paper (read-only, untracked)

| path | pin | what was taken |
|---|---|---|
| `_external_data/qcd_de_2026/lee_et_al_2606.20036.md` | **untracked** (not a git object; `git ls-files` reports it is not staged) | Lee, van de Bruck, Di Valentino, Van Waerbeke & Zhitnitsky, "Evolving Dark Energy Is Vacuum Energy After All" (arXiv:2606.20036, ApJ 1012 172). Eqs. (2), (4), (6)-(12), (14)-(23) quoted verbatim in `FROZEN_CRITERIA.md` §1; the parameters z_q = 0.68 (-0.14/+0.31), Delta z_q = 0.82 (-0.18/+0.13), H_0 = 67.74 +- 0.52, Omega_m = 0.306 (-0.015/+0.019) late-time and 0.373 (-0.016/+0.040) CMB, Lambda_QCD ~ 100 MeV (Sec. II.1 and Eq. 10) vs 170 MeV (Introduction), c_H ~ m_q/Lambda_QCD ~ 0.01-0.02, Hbar ~ (0.56-1.12)e-33 eV = 26-53 km/s/Mpc, rho_DE^(1/4) ~ (1.5-2.2)e-3 eV, "phantom crossing at z ~ 0.67", "purely a background effect", "not an extension of LambdaCDM ... LambdaCDM is not a nested model". **The text ends mid-sentence in Sec. IV.1** (see DEPARTURES D2). |

## Lane and wave instructions

| path | pin | what was taken |
|---|---|---|
| `qwen_4_push/AGENTS_2026_12_11/BRIEF.md` | 393f0a9049 | house style, footings, words, commit discipline, the termination line |
| `qwen_4_push/AGENTS_2026_12_12/WAVE5_STATUS.md` | 089220b86d | wave-5 state, the 44 completed lanes, the open list, the wave-12-12 termination line |

## The framework's a0(z) prediction (the table tested)

| path | pin | what was taken |
|---|---|---|
| `opus_48_extended_research/papers/DESITTER_GAUGE_MOND_SCALE.md` | 282457e11f | §5.2: "a0(z) proportional to sqrt(rho_DE(z))", the table 1.01 / 0.87 / 0.74 at z = 1 / 2 / 3 on a DESI evolving-DE background, the rival rising branch 1.79 / 3.03 / 4.56 (a0 ~ cH), LambdaCDM 1.00; "the declining direction is contested, not confirmed" |

## The record's tracking template, footings and design ceilings

| path | pin | what was taken |
|---|---|---|
| `closure_2026_12_08/A0ZB5_a0_tracks_dark_energy/A0ZB5_CRITERIA.md` | bacc04a2c0 | the CPL template `rho_DE(z)/rho_DE(0) = (1+z)^{3(1+w0+wa)} exp(-3 wa z/(1+z))` with w0 = -0.752, wa = -0.86 ("the record's DESI DR2 DES5 combination"); `T = log10 sqrt(rho_DE/rho_DE(0))` "about +0.025 dex near z 0.5, 0 near z 1, -0.07 at z 2, -0.13 at z 3"; the statement that the z-shape does not depend on which footing's a0 sets the level; the registered design ceilings 0.022 / 0.049 / 0.074 dex at z_max = 1.5 / 2.5 / 3.5 with N = 1,075 / 205 / 90 at 0.20 dex per-object scatter, and the two-bin design 42 objects per bin for 0.031 dex per bin; the systematic ceiling ~0.05 dex |
| `closure_2026_12_08/A0ZB5_a0_tracks_dark_energy/RESULT.md` | (same lane) | the UNPOWERED outcome and the registration arithmetic used as the threshold rationale |

## The record's own DESI DR2 rows (quoted, not rerun)

| path | pin | what was taken |
|---|---|---|
| `deepseek_push/G238_desi_dr2_slope_floor/README.md` | 3095ee5c2a | gamma(20-80 kpc) = -2.097 +- 0.147 (DESI DR2 III Table 4, 13 radii, 10,036 RRL+BHB stars); per-bin -2.16/-2.02/-2.28; framework kernel -2.100; paper's NFW -2.002; P-A -2.000 |
| `deepseek_push/G157_slope_floor.py` | bc48563978 | P-A's registration: "gamma = -2.00 +- 0.02 constant across 20-100 kpc, no concentration parameter", and the kill line "any measured total slope steeper than -2.05 at r >= 3 r_M", r_M = 10.21 kpc -> 3 r_M = 30.63 kpc; the curve-space mapping gamma = 2 alpha - 2 |
| `closure_2026_11_11/DW1_desi_dr2_mw_mass/README.md` | 12889209cb | M(<80 kpc) = 6.36 (+0.53/-0.48)e11 Msun, M200c = 1.19 (+0.14/-0.12)e12 Msun, one-amplitude fit 2.9 %/2.7 % rms, plateau 0.83e12 / 0.72e12 (frozen) |
| `deepseek_push/G239_proper_efe/README.md` | 12889209cb | the corrected plateau 5.26e11 (canonical) / 5.27e11 (alt) Msun at A = 1, i.e. 2.26x below the paper's M200c |

## The framework's standing statements used

| path | pin | what was taken |
|---|---|---|
| `astra_63_push/THEORY.md` | fbb4b0d5be | the law g_obs^2 - g_bar^2 = a0 g_bar, a0 = kappa c sqrt(G rho_DE), Z = 2 sqrt(8 pi/3), and the static/moving chain this lane does not touch |
| `closure_2026_12_08/A0ZB5_a0_tracks_dark_energy/A0ZB5_CRITERIA.md` (again) | bacc04a2c0 | the AZT1 statement quoted in its §0: "AZT1 (closure_2026_12_03) PROVED that in form B's adopted action a0 and Lambda are constant coefficients. Under form B as adopted, rho_DE is constant, T = 0, and 'tracks' equals 'flat'." That is the reason this lane joins QCD-DE to the record's DESI-evolving READING and not to form B's action (REPORT F10). The ARA3 lane itself was NOT read; the statement is taken from this committed quotation of it. |

## What this lane did NOT read or use

No DESI chain, no CMB likelihood, no supernova catalogue, no CLASS run, no network. The paper's
Bayesian-evidence numbers are not quoted because they are not in the available text (D2). The
record's nine gate rows, `closure_2026_*/**` results outside the two files above, and every other
lane's folder were not opened for numbers and were not modified.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
