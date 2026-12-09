# Wave 4 verdict (2026-12-09): the A4 history door closes on the register's data

One lane, HISTKEY. The parent re-ran `histkey.py` (exit 0; mutant exit 1 after a harness fix:
`--mutate` now bites on K3, median -0.6466, and writes `numbers_MUTATE.json`). This note adopts
nothing and changes no gate word. Kappa = 1/2 and 5.41 remain FITTED.

## 1. Only one history proxy exists for both samples

- **2M++ local density** (Carrick+2015; the committed match table reproduced to 5e-5) is the only
  cross-sample history/environment variable on record. AUC of "is a 105" against SPARC's faint
  quartile: **0.323 oriented / 0.677 folded**; median contrast **-0.225 dex** (HUD 1+delta = 1.30
  vs faint 2.18); Mann-Whitney p = 0.027, KS p = 0.107. With both unmeasured faint rows at the
  extreme, the missing-row bound is **AUC <= 0.715**.
- **Ceiling of the whole <= 2-parameter monotone family on it: 0.048 dex canonical / 0.052 alt =
  7.4 %/7.6 %** of the 0.647/0.686 target, with SPARC faint inside CI and W3 rms (0.0344 dex). The
  W2-only route reaches 0.266/0.255 dex (41 %/37 %) but only as a **0.011-dex step** with injected
  rms 0.285/0.273 (8x W3). Neither reaches 0.5 dex.
- **The rest are missing or one-sided, named:** sSFR, t_dep, HI asymmetry/concentration, companion
  indicators and accretion gas fraction have no column anywhere; colour exists for the 105 only
  (g-r; RC3 B-V covers 7/17 faint but is a different band, and no AGC-RC3 bridge exists); HI extent
  exists for SPARC only. No cross-sample AUC, contrast or key ceiling is computable without new
  measurement.
- **Distance confound, stated plainly:** HUD median 80 Mpc (29-120) vs faint 7.5 Mpc (1-53);
  distance alone gives AUC 0.989; distance-matched (D >= 28, n = 30) the environment AUC drops to
  **0.602**. The only measured proxy is at best a distant-vs-near comparison.
- **Bar calibration:** the binormal best-case bound gives a minimum AUC of **0.8304** for 0.5 dex
  under W2+W3; at AUC 0.80 the best possible key supplies only **0.026 dex**. A single fully
  suppressed faint row already injects 0.061 dex rms (1.8x W3). The 0.8 AUC bar is necessary but
  not sufficient.

## 2. The check set

K1 (S=1 identity), K2 (S=0 gives the committed Newton +0.1902), K3 (planted S_need gives 0.0000;
the mutant gives -0.6466 and exits 1) and K4 (the f_gas ceiling reproduces G10C_KEY's -0.189/-0.216)
all pass. The parent's fix is harness-only: the child's `--mutate` printed the K3 break but exited 0;
it now exits 1.

## 3. State

**The A4 door closes on the register's data.** G10c now has four independent checks:

1. the inclination channel cannot move the median (G10C_BIAS);
2. no <= 2-parameter instantaneous key reconciles the 105 with SPARC faint (G10C_KEY);
3. the velocity estimator cannot supply the factor 2.106 in V (G10C_DISP, max +0.101 dex);
4. the only cross-sample history proxy (2M++ density) has AUC 0.677, a 0.048-dex ceiling, and a
   distance confound that reduces it to 0.602 when matched.

**On the record's data the universal law is dead: the 105 and SPARC's faint quartile sit at the
same g_bar, Sigma_b, j_b, f_gas and cannot be separated by inclination, a <= 2-parameter
instantaneous key, the velocity estimator, or the one measured history proxy.** The next step is
not another key. It is either

- an **independent re-measurement** of the 105 (sSFR, t_dep, HI asymmetry/concentration, companions,
  accretion gas fraction, common-band colour, resolved distances) to give the history key a real
  cross-sample axis; or
- a **new ontology** in which the law is not a function of the present-day local fields at all.

The wave-5 symbolic-regression lanes (SR_LAW, SR_KAPPA, SR_SCREEN) are still running. SR_LAW is the
broader <= 4-parameter search over all recorded features; its result will either find a compact
combination the key lanes missed or confirm the no-go over the grammar. No gate word changes;
nothing adopted.
