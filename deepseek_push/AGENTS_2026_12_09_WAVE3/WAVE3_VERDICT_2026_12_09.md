# Wave 3 verdict (2026-12-09): the velocity estimator cannot rescue G10c; the universal law is dead on the record

One lane, G10C_DISP. The parent re-ran `g10c_disp.py` (exit 0, **13/13 checks PASS**, 16 s) and
`g10c_disp_derive.py` (exit 0, **9/9 PASS**). The crashed background process in the child's tail
(`ValueError: Number of samples, -26881`) is an extraneous sensitivity invocation, not the reported
run; the main run passes. This note adopts nothing and changes no gate word. Kappa = 1/2 and 5.41
remain FITTED.

## 1. The number

- **Maximum justified velocity-estimator correction: +0.1009 dex (canonical) / +0.1027 dex (alt)**
  = **15.6 % / 15.0 %** of the 0.647/0.686 target, **18.4 % / 17.5 %** of the 0.547/0.586 needed to
  reach the -0.10 line. Projected 105 medians: **-0.546 / -0.583**. No-go on both footings.
- Even granting the brief's factor-2 asymmetric-drift form (`sigma^2 ∝ Sigma`), `S_max` rises only
  to **+0.1530 / +0.1547 dex** (23.6 % / 22.5 %) — still no-go.

## 2. Why each channel fails

- **Pressure support / asymmetric drift.** The gas formula is
  `V_c^2 = V_rot^2 - sigma^2 [dlnSigma/dlnR + dlnsigma^2/dlnR]`; the brief's `-2 sigma^2 dlnSigma/dlnR`
  is the `sigma^2 ∝ Sigma` case only (constant-sigma gas coefficient is 1). A declining profile gives
  `V_c > V_rot` (upward correction, the right sign). The route to 0.647 dex needs **`sigma_need/V =
  0.86` median** (16-84: 0.37-1.50; **> V for 34 %**), against measured `sigma = 4-7.7 km/s`
  (`sigma/V <= 0.23`). This is the brief's `sigma > V` clause.
- **The record already embeds the pressure-support term.** ADC off moves the 105 median
  -0.6466 -> -0.7073 (a net **+0.0606** dex); at fixed i = 60 deg the full forward model reproduces
  the raw `W50/(2 sin i)` (-0.6982), so turbulence and ADC cancel at the median. The turbulent floor
  is the control, not an addable correction.
- **Beam smearing.** ALFALFA 3.3' x 3.8'; the discs are unresolved (`R_HI/sigma_beam` median 0.27).
  Correction +0.0018 to +0.0038 dex nominal; +0.045 median even in the extreme 2'/R_HI x 3
  sensitivity.
- **Channel resolution.** Zero: Leisman's W50 is already channel-corrected; an uncorrected channel
  would need a downward correction — the wrong sign.
- **SPARC's faint quartile (the binding check).** -0.0685 -> -0.0610 canonical, -0.1057 -> -0.0983
  alt (sigma_gas = 8), still inside the record CI; differential correction +0.0934 dex; the gap
  narrows 0.5782 -> 0.4847 (4.8x the line).
- **Resolved-curve control.** Width-based `V` / resolved `V` = **1.19** (n = 8): the W50 estimator
  **overstates** rotation, the opposite of the direction needed.

## 3. The state

G10c now has **three independent no-gos**:

1. the inclination channel cannot move the median (G10C_BIAS: predicted -0.012 to +0.009 dex);
2. no <= 2-parameter instantaneous key reconciles the 105 with SPARC faint (G10C_KEY: same MOND
   depth, same keys, AUC 0.52-0.74);
3. the velocity estimator cannot supply the factor 2.106 in V (G10C_DISP: maximum +0.101 dex,
   15.6 % of the target; `sigma > V` for 34 %; widths overstate, not understate).

**The 105 and SPARC's faint quartile sit at the same g_bar, the same Sigma_b, the same j_b, the
same f_gas, and differ by 0.65 dex; the velocity estimator is biased the wrong way.** On the
record's data, the universal law is not a function of g_bar and the tested keys. The falsification
is final for a local instantaneous RAR.

The only structural door left is the one NOGO2 identified: **A4, that the key is a local
instantaneous function of the fields**. A non-local or formation/history key is the remaining
candidate that could separate two samples at the same present-day g_bar. The next lane (HISTKEY)
tests the record's history proxies (sSFR, ages, gas depletion time, HI morphology, environment) for
that separation; if none has the contrast, the class dies and the next deliverable is a new
ontology or an independent re-measurement of the 105, not another law fit.

**Table:** form B 10/5/2; ceiling 11/4/2 (12/3/2 only under P4R1); no 17/0/0. The Lean certificate
is `CLOSURE_W2.lean` (59 theorems, zero sorry, axioms clean, mutant exit 1).
