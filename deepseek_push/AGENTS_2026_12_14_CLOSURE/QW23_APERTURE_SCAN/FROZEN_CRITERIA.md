# QW23_APERTURE_SCAN — FROZEN CRITERIA

Lane `deepseek_push/AGENTS_2026_12_14_CLOSURE/QW23_APERTURE_SCAN`, deepseek_push wave 2026-12-14.
Committed ALONE, before any script, cache file or number exists in this folder. Information only:
adopts nothing, changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.

## Question

QW21_FINDER_CONFOUNDER's finder-independent Part A (fixed 500 kpc aperture, +-1000 km/s velocity
window, F4 quiescent-fraction coefficient +0.0655 dex per SD, jackknife SE 0.0023, z +28.42,
9,854 groups kept after the regime cut) named one untested item: "aperture: a fixed 500 kpc
samples compact and extended groups differently". **Does the quiescent-fraction coefficient
survive a change of the fixed sky-plane aperture radius?**

## Method

Exactly QW21 Part A, with the aperture radius R_ap varied: for each group centre, every
spectroscopic galaxy within R_ap in the sky plane (arc to chord, as QW21) and +-1000 km/s of the
group redshift counts as a tracer; re-centred and clipped as in QW21; N_ap >= 5, truncated-Gaussian
mock bias (50 mocks, same rule), gapper sigma 50-1500 km/s; regime cut
G Map / rr^2 < 0.5 a0; F4 coefficient from OLS on [log10 Map, (log10 Map)^2, N_ap, log10 N_ap,
F4z], jackknife SE by pixel. Data and definitions are QW18's (sha256 verified there) via QW19's
definition block; the code path is QW21's, copied, with R_ap as a parameter.

Apertures: **250, 350, 500, 700, 1000 kpc** (500 is the control). Both footings.

## Gates

- **G-A (aperture robustness).** For each R_ap the coefficient s_R, its jackknife SE and z. Word
  `APERTURE-ROBUST` if at every R_ap in {350, 700, 1000} the coefficient is positive and z >= 5;
  `APERTURE-SENSITIVE` if at any R_ap in that set the coefficient is <= 0 or z < 2; else
  `APERTURE-MIXED`. Per footing; the two footings are expected to coincide.
- **G-B (reading, printed only).** s_R / s_500 and the median group sigma vs R_ap (context for
  dilution by field interlopers); no word.
- **K0 (control).** R_ap = 500 reproduces QW21 Part A: s +0.0655, SE 0.0023, z +28.42, kept
  9,854 (tolerance 1e-3 on s and SE, 0.05 on z). If K0 fails the run is VOID.
- **K1 (null).** At R_ap = 1000, 200 permutations of F4 among the kept groups: z >= 5 in 0/200
  and z >= 3 in <= 10/200 -> PASS.

## Word scale

Information only; a pointer on the QW19-22 second-argument lead. No gate word moves.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled;
adopts nothing; changes no gate word.
