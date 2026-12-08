# TAS1 RESULT: a gravitating shell at turnaround (Carl's "bubble"): NOT EVALUABLE / NOT EVALUABLE (frozen); read post hoc, SHELL FITS CLUSTERS ONLY on both footings

2026-12-08. Criteria `TAS1_CRITERIA.md` were committed alone before any shell number (local 0a9ec4f60d, origin
75d5af8f81). Departures D1-D3 are in `DEPARTURES.md` (origin c8c5f4e9fb), each written before the number it touches.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Cold dark energy is a gravitating field component, never a particle.
**Adopts nothing; changes no gate word.** G13a and G11a stay FAILS.

Carl's idea (2026-12-08), in his words:

> "you know how the earth has a polar ends and like it keeps us safe from stuff in space? what if universes have this
> and it makes larger when its a cluster like a bubble we sit in that gives the shear"

Tested as the coordinating session read it: a thin gravitating shell at r_s = f_s r_ta, with mass M_s = eta M_ta.

## The words

| footing | frozen word | why | post hoc reading (D2, information only) |
|---|---|---|---|
| canonical | **NOT EVALUABLE** | the frozen MUTATE was not caught | **SHELL FITS CLUSTERS ONLY** |
| alt | **NOT EVALUABLE** | the same | **SHELL FITS CLUSTERS ONLY** |

**Why NOT EVALUABLE.** The frozen MUTATE shell (f_s 0.10, eta 0.5) was meant to sit inside X-COP's measured radii. It
did not: X-COP moved by 0.0000. The criteria assumed X-COP's clusters had a smaller r_ta than the grader gives them. The
run shows where X-COP's radii actually are:
- the fitted shell at f_s 0.075 moves X-COP's mean by -0.002 to -0.003;
- at f_s 0.10, X-COP does not move;
- so X-COP's radii lie at about 0.07-0.09 r_ta.

**The post hoc check.** The same mutation at f_s 0.05 is caught hard: X-COP's mean moves by -0.167, its rms by +0.227,
and X-COP fails. With that mutation the words would read CLUSTERS ONLY. Only Carl's dated decision can replace the
frozen NOT EVALUABLE.

## Fitted f_s and eta (fitted on G13a only, D1's pre-registered analytic route)

| f* | footing | fitted (f_s, eta) | G-OUT-M3 Z, h 0.672 / 0.686 (eta 0) | chi^2 over 15 keys (eta 0) | X-COP mean / rms |
|---|---|---|---|---|---|
| 0.034 | canonical | **(0.075, 0.1)** | **+1.77 / +1.60** (+4.41 / +4.07) | 18.3 (95.9) | +0.011 / 0.074, PASS |
| 0.034 | alt | (0.075, 0.1) | +1.77 / +1.60 (+4.41 / +4.07) | 18.3 (95.9) | +0.011 / 0.074, PASS |
| 0.0615 | canonical | (0.075, 0.1) | +1.41 / +1.26 (+4.13 / +3.81) | 14.6 (84.0) | +0.003 / 0.073, PASS |
| 0.0615 | alt | (0.075, 0.1) | +1.41 / +1.26 | 14.6 (84.0) | +0.003 / 0.073, PASS |

- **The X30 route** (`tas1_clusters.out`; its projection missed K1-pipe by 1.07 points, D1) gives the same fitted point:
  Z +1.80 / +1.64 and +1.44 / +1.29.
- **Admissible range.** Grid points where G-OUT-M3 is <= 2 and no other key newly fails:
  - f* 0.034: f_s 0.05-0.175, eta 0.1-0.2;
  - f* 0.0615: f_s 0.05-0.125.
- **Nothing fits at f_s >= 0.25.** A shell outside the outer band (1.42-3 Mpc) lowers DeltaSigma there.
- **For scale on M3's median cluster** (r_ta 7.85 Mpc):
  - the fitted shell: r_s 0.59 Mpc, M_s 9.6e13 Msun (a tenth of M_ta = 9.6e14);
  - X-COP's measured radii: about 0.07-0.09 r_ta.

**Against the record's caustic radii** (requested by the coordinating session; information):

| radius | / r_ta | on M3's median (Mpc) |
|---|---|---|
| fitted shell | **0.075** (admissible 0.05-0.175) | 0.59 (0.39-1.37) |
| R_3 = 0.535 R_fold (rule 6's edge) | 0.26 | 2.1 |
| R_fold (SLR2b, z 0.3, self-similar) | 0.49 | 3.8 |

- **The shell that fits is not at the fold caustic.** It sits well inside R_3, inside the cluster.
- **At f_s 0.5, next to R_fold, it makes G13a worse.** M3's Z goes to +4.49 / +4.15 at eta 0.2. A shell at R_fold lies
  outside the 1.42-3 Mpc band, so it lowers DeltaSigma there.
- **What the fit buys.** About 10 % of M_ta, added as an enclosed point mass seen from beyond 0.6 Mpc. That is extra mass
  in the cluster, not a boundary at turnaround.

## The G11a prediction (no refit; FBR1 A2's harness, rule 6 at P9, CENTRAL corner, variant c)

| footing | 0.08-0.13 | 0.15-0.25 | 0.28-0.45 | **0.5-1.1 Mpc** | **1.3-2.7 Mpc** | chi^2 / 48 | leg |
|---|---|---|---|---|---|---|---|
| canonical, eta 0 | +0.036 | +0.028 | +0.052 | +0.142 (+6.2) | -0.316 (-8.6) | 319.0 | |
| canonical, shell | **-0.120 (-5.0)** | **-0.126 (-6.0)** | -0.043 (-1.8) | **+0.081 (+3.8)** | **-0.365 (-10.6)** | 441.3 | **FAILS** |
| alt, eta 0 | -0.003 | +0.009 | +0.043 | +0.139 (+6.0) | -0.317 (-8.6) | 316.9 | |
| alt, shell | **-0.144 (-6.2)** | **-0.140 (-6.7)** | -0.050 (-2.1) | **+0.078 (+3.6)** | **-0.367 (-10.6)** | 463.6 | **FAILS** |

logA: positive means the model is short of the data.

- **0.5-1.1 Mpc.** The shortfall shrinks from 0.14 to 0.08 dex, but stays outside 2 sigma (3.6-3.8 sigma).
- **1.3-2.7 Mpc.** The over-prediction gets worse: -0.316 to -0.365 dex (canonical), -0.317 to -0.367 (alt). The shell
  moves this group further the wrong way, as the coordinating session asked to know.
- **The inner groups break.** They go from within 2 sigma to 5-7 sigma over.
- **Why.** On the lenses r_s = 0.075 r_ta is only 0.05-0.11 Mpc, and M_ta = 60.5 M_b, so M_s = 6 M_b. The lens gets about
  6 baryon masses as a point mass from 0.1 Mpc outward.
- **Corners and variants.** Every variant (m, p) and the FAVOURABLE corner also FAIL.
- **The baryon-normalised reading** (eta_b = 0.636 on M_b, equal to eta on M3) barely moves G11a: 0.5-1.1 Mpc reads
  +0.135 (+5.9 sigma), chi^2 319.5. No normalisation lets one shell serve both samples.

## Shape test (separate, no word): DOES NOT REPRODUCE

At the fitted point, the shell's own DeltaSigma on M3 (thin closed form, centred, the mean over 109 clusters) is set
against RTG13's SI excess (data minus model, kg m^-2):

| h | at 1.711 Mpc: shell / excess | at 2.488 Mpc: shell / excess | ratio 2.488 / 1.711: shell vs observed | residuals |
|---|---|---|---|---|
| 0.672 | 2.68e-2 / 3.71e-2 | 1.27e-2 / 4.80e-2 | **0.47** vs 1.29 +- 0.49 | +0.9 / **+3.8 sigma** |
| 0.686 | 2.55e-2 / 3.13e-2 | 1.20e-2 / 4.44e-2 | 0.47 vs 1.42 +- 0.62 | +0.5 / **+3.5 sigma** |

- **A shell's DeltaSigma falls outward.** Any shell inside 1.711 Mpc gives the ratio (1.711 / 2.488)^2 = 0.47. The
  observed excess rises outward: the ratio of data to model goes from 1.55 to 2.21.
- **What the shell does to G-OUT-M3.** The fit meets the line by filling the inner bin of the outer band. It leaves the
  outer bin 3.5-3.8 sigma short.

## Physics bill (the fitted point; nothing is built)

| system | r_s | M_s (Msun) | Sigma_s | shell density | tension a static shell needs (N/m) | M_s c^2 / dark energy inside r_s |
|---|---|---|---|---|---|---|
| M3 median cluster | 0.59 Mpc | 9.6e13 | 22 Msun/pc^2 | 1,480 rho_crit | 1.7e11 (0.09 of rho_DE c^2 x thickness) | 1,300 |
| lens bins 1-4 | 0.05-0.11 Mpc | 1.0e11-8.8e11 | 3-6 Msun/pc^2 | 2,300-2,400 rho_crit | 2.8e8-2.4e9 (0.002-0.007) | 2,000-2,100 |

- **The dark energy inside r_s cannot be its store.** The shell's rest energy is 1,300-2,100 times that dark energy.
  Collecting it would mean draining the dark energy from a region about 11-13 times wider.
- **The clock field as the holder.** The khronon meeting the Hubble flow is the candidate. A static shell needs a
  tangential stress that is a small fraction (0.002-0.09) of rho_DE c^2 times its thickness. So pressure support is not
  what rules it out. Placement is: at 0.075 r_ta the shell sits deep inside the bound system, not where infall meets the
  Hubble flow. That breaks the reading's own premise.
- **X-ray and SZ.** On M3 the shell is a tenth of M_ta at 0.6 Mpc, inside R500 (about 1.0 Mpc). If it were baryonic it
  would be comparable to the cluster's whole hot gas, and eROSITA, X-COP and Planck SZ would see it. It must be dark, and
  it lies inside the radii where X-COP's hydrostatic masses are graded. At f_s 0.075 it already moves X-COP a little;
  at 0.05 it breaks X-COP.
- **CMB.** A dark shell shows only through lensing: CMB lensing and galaxy-matter correlations at 0.1-1 Mpc. For
  galaxies that is the G11a inner groups, which it breaks.
- **Cosmic budget.** Omega_shell = eta Omega_m F = 0.009-0.031 for F (the fraction of matter inside some system's
  turnaround radius) in [0.3, 1]. That is 3-10 % of Omega_m (0.3137, the grader's constant) added beyond the fair share.
  It would have to come from somewhere: from dark energy (0.685) it is 1-5 %, and the expansion history would show it.

## LCDM beside (LFX1, unchanged)

| row | form B (eta 0) | form B + shell (post hoc) | LCDM unfitted (LFX1) |
|---|---|---|---|
| G13a G-OUT-M3, f* 0.034 | +4.41 / +4.07, FAILS | +1.77 / +1.60, meets the line | -1.09 / -1.30, PASSES (FRAGILE: (1-b) 0.8 gives -5.08) |
| G11a CENTRAL | chi^2 319.0 / 316.9, FAILS | chi^2 441.3 / 463.6, FAILS | chi^2 8954, -0.46 to -0.63 dex over in every group, FAILS |

The shell turns G13a from FORM B ONLY into a reading that meets the line. It does this with two fitted numbers, which
LCDM does not need. It also makes G11a worse.

## Controls

| check | result |
|---|---|
| K0 clusters (eta 0) | ZN4 +4.408134 / +4.073681 / +4.130087 / +3.809013, every key's pred: difference 0. Alt vs RTG13 BASE: 0. Copied pred block: 0. Analytic route's rebuilt dvecN vs the grader's: 0. PASS |
| K0 G11a (eta 0) | CENTRAL chi^2 319.0077 / 316.8996 against FBR1 A2: relative 0. PASS |
| K1 math | thick-shell closed form vs line-of-sight quadrature 2.8e-16; thin vs thick at w 1e-4: 1.8e-6; small-x limit -> 1; DeltaSigma < 0 inside the shell everywhere sampled. PASS |
| K1-pipe clusters | X30's projection 3.07 % > 2 %: FAIL, so the pre-registered analytic route is used (D1). The X30 route's fit is the same point |
| K1-pipe lenses | 0.18 % worst. PASS |
| K2 | planted (0.15, 0.2) recovered at chi^2 0 on every f* and footing (next best 2.6-3.1); lens planted shell through the harness 0.22 %. PASS |
| MUTATE (frozen, f_s 0.10, eta 0.5) | X-COP unchanged: **NOT CAUGHT**, so NOT EVALUABLE (D2) |
| post hoc mutation (f_s 0.05, eta 0.5) | X-COP -0.167 / +0.227, FAILS: would be caught (information) |
| admissibility (c) | Run X vs Run S on the X30 route: 1.3e-7 / 5.0e-7. PASS (D3) |
| Lean | `TAS1.lean` exit 0 (frozen words 0 / 0, post hoc 2 / 2, legs); `TAS1_MUTATE.lean` flips the post hoc canonical word: exit 1 |

## In plain words

- **The clusters.** A dark shell holding a tenth of the cluster's mass, at 7.5 % of the turnaround radius, removes most of
  G13a's miss. It meets the line on both footings and both f*, keeps X-COP passing, and improves the other cluster keys
  (chi^2 96 to 18).
- **But it is not the bubble at turnaround.** It is extra mass deep inside the cluster, well inside rule 6's R_3 and far
  from the fold caustic.
- **It does not reproduce the outward-rising excess.** The outer bin stays 3.5-3.8 sigma short.
- **Carried to the galaxies with no refit, it fails G11a.** It closes part of the 0.5-1.1 Mpc shortfall, but breaks the
  inner groups and makes the 1.3-2.7 Mpc over-prediction worse.
- **A shell near turnaround (f_s 0.5-1.25) makes G13a worse or leaves it unchanged.** The shell theorem works against
  it: a shell lowers the shear inside its own radius.
- **The frozen word is NOT EVALUABLE.** My mutation was placed outside X-COP's radii.

## Files

| file | what |
|---|---|
| `TAS1_CRITERIA.md`, `DEPARTURES.md` | frozen criteria; D1-D3 |
| `tas1_shell.py` -> `tas1_k1.out` / `.json` | closed forms and K1 |
| `tas1_clusters.py` -> `tas1_clusters.out` / `.json` (X30 route), `tas1_clusters_fallback.out` / `.json` (analytic route, the words) | the fit, K0, K2, MUTATE; logs `run_clusters*.txt`; job cache `cache/` |
| `tas1_lens.py` -> `tas1_lens.out` / `.json` | G11a prediction, K0, K1-pipe, K2; log `run_lens.txt` |
| `tas1_report.py` -> `tas1_report.out` / `.json` | shape test, bill, budget |
| `TAS1.lean`, `TAS1_MUTATE.lean`, `*_lean.out` | certificate and mutant |

kappa = 1/2 and 5.41 FITTED. Adopts nothing; changes no gate word.
