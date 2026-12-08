# TWS1 frozen criteria: the tidal screen's step against DR4's seven separation bins

Written 2026-12-08 at about 03:37 UTC (clock read first: 03:35) and committed alone, before any script or number of
this lane. Opened at the request of the session that ran TWR1 (its condition 4), under Carl's words "keep all lanes
cranking" (2026-12-08) and his decision 2026-12-05 to prioritise the wide-binary question. Decision 12-08b fixes only
the core: the law nu = 1/2 + sqrt(1/4 + 1/y) and a0 = kappa c sqrt(G rho_DE) on two footings (canonical 9.3603e-11,
alt 1.1312e-10 m/s^2, never pooled). kappa = 1/2 and 5.41 FITTED. Form B, rule 6 and P9 stay adopted.
**Changes no gate word. Adopts nothing.**

## 1. Question

TWR1 (origin ba60603452) found that CQ1's tidal-threshold screen has an open window and that, in a narrow slice of
it, the pooled DR4 estimator reads inside Arm A's band. TWR1 said the pooled estimator cannot tell a step from a
smooth boost, and that the step was not compared with DR4's binned profile.

**Does the step this screen predicts (Newtonian inside each pair's screening radius, the bare law outside) fit DR4's
seven registered separation bins, and how does it compare with the bare law, with Newton and with ARA6's smooth
template on the same bins?**

## 2. Inputs (read only, SHA-256 pinned at run time; a mismatch stops the run)

- ARA6's harness, `closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py` (7227fcd889223b20...): its seven bins
  (2-3, 3-5, 5-7, 7-10, 10-15, 15-20, 20-30 kAU projected), DR4's registered r_b and errors read by its own pattern
  from `closure_2026_12_02/DR4HIS1_every_prediction_tested/wb_score_dr4.out` (e1cb17e7ffddf958...), its population
  (the registered pipeline's, 1,500,000 pairs, seed 20261216, with masses and r_3D), its `sepbins` and its `chi2`
  (no offset, diagonal), taken from its source text, not rewritten. `ara6_results.json` (b6add8d3437f8be4...) for its
  smooth template at L-hat.
- TWR1's per-pair boost, `closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py` (3004660c6302fca2...): CW1's PQ
  solver with CQ1's one line, gamma_PQ,avg(x) at x = r_3D / r_M, and the rule a pair is screened (gamma = 1) iff
  r_3D < r_s, r_s = (2 G M_tot / (T* - T_host))^(1/3), T_host 9.08e-30. `twr1.json` (2b2a0709dd346c4b...) for the
  graded points.
- No new bin, error, list or threshold is introduced on the data side. No DR4 pair is read; only the registered
  binned values already printed on the record.

Known to the author before this file: DR4's seven r_b and errors (printed in ARA6: +0.0310, +0.0291, +0.0810,
+0.0627, +0.0726, +0.0494, +0.1035 with 0.0164, 0.0155, 0.0254, 0.0280, 0.0401, 0.0643, 0.0839), Newton's chi2 27.67,
ARA6's smooth fits 5.38 / 6.46, TWR1's result. Not known: any binned template of the step.

## 3. What is graded

- **Templates** (per footing, through ARA6's `sepbins`, boot 4, its seed): STEP = field-zeroing (CQ1's construction,
  the primary) at the frozen point; BARE = the same boost with no screen (T* = 0); NEWTON = 0; SMOOTH = ARA6's stored
  v3s template at its L-hat.
- **Frozen points.** Canonical: T* = 3.651741272548382e-26 (TWR1's in-band bisection point). Alt: T* =
  2.981698996229883e-26 (its window floor, the only in-band point). The footings stay separate.
- **F1, the fit.** chi2_STEP on the seven bins, no free number; p = the chi-square survival probability with 7
  degrees of freedom. **STEP FITS THE BINS** (p >= 0.05) / **STEP DOES NOT FIT THE BINS** (p < 0.05; p printed).
- **F2, beside it.** Delta = chi2_STEP - chi2_X for X = BARE, NEWTON, SMOOTH: **X PREFERRED** (Delta >= +4) /
  **STEP PREFERRED** (Delta <= -4) / **NOT SEPARATED**. SMOOTH has one fitted length and that is printed.
- **Power (stage 1, from templates and errors only; DR4's r_b is not compared with STEP in stage 1).** For each
  alternative A in {NEWTON, BARE, SMOOTH}: 20,000 Gaussian mock bin vectors around A's template with DR4's errors;
  power_A = the fraction on which F1 reads DOES NOT FIT. The same around STEP gives the true-model pass rate.
  **POWERED against A** if power_A >= 0.80. If F1 reads STEP FITS, every alternative without power is printed
  beside it as "no power against A".
- **The lane's first line:** F1 per footing with p, then F2, then the power line.

Information rows, no word: V2 (the phantom density zeroed instead of F) and V1 (the heavier star's mass alone) at
the frozen points; STEP across TWR1's window grid (chi2 against T*, the least chi2 and where it sits, and the pooled
gamma TWR1 printed there); the templates bin by bin; the share of pairs outside their r_s in each bin; chi2 split
into the four bins below 10 kAU and the three above.

## 4. Controls (stage 1; all must pass, else NOT READY and no word)

- **K0:** pins match; DR4's r_b and errors read by ARA6's pattern equal ARA6's printed values; `chi2` of the zero
  template is 27.67; `chi2` of ARA6's stored smooth template equals its stored chi2_min (5.38 / 6.46) to 1e-9.
- **K1:** the population equals ARA6's (its K1p identity, on both footings' estimators).
- **K2:** this lane's gamma_PQ,avg reproduces a number TWR1 or CW1 printed that depends on it (named in the
  output), and with r_s = 0 the per-pair boost equals the unscreened one exactly.
- **K3:** with every pair screened (r_s infinite) the template is 0 in every bin to 1e-12; with r_s = 0 it equals
  BARE to 1e-12.
- **K4, template noise:** STEP from a second population seed differs from the first by at most 0.2 of DR4's error
  in every bin.
- **Twins:** a planted STEP (the second seed's template as data, with and without noise) reads STEP FITS; a planted
  BARE reads DOES NOT FIT if the lane is POWERED against BARE.
- **MUTATE:** the screen's inequality reversed (a pair screened iff r_3D > r_s). K3 must fail. Separate outputs.
- **KR:** one thread, niced, peak memory under 2 GB.

## 5. Order

Criteria (this file) alone. Then the script and stage 1 (controls, templates, power; chi2 of STEP against DR4 not
computed). Then stage 2 once. Then a Lean certificate with a planted-false twin, RESULT.md, push.

## 6. By-hand expectation (may be wrong)

The four bins below 10 kAU carry 22.3 of Newton's 27.67. At the frozen points a pair is screened inside about 13 to
17 kAU, so the step should predict close to nothing in those four bins (a few thousandths from projection) and a
large boost in the last two or three. Expected: chi2_STEP about 20 to 27, p about 0.001 to 0.006, **STEP DOES NOT
FIT THE BINS** on both footings; SMOOTH preferred by 15 to 20; BARE probably overshoots the inner bins and may also
not fit. If so, the pooled estimator's in-band reading comes from the estimator's shape, as TWR1 warned, and DR4's
excess sits at separations the screen leaves Newtonian.

## 7. Limits stated before the result

- Not blind: the data bins and TWR1's result were known. The template was not.
- The bins' errors are taken as ARA6 took them (diagonal, no offset). ARA6's own caveat stands: the errors are the
  registered ones and say nothing about undetected companions, which raise r_b at every separation.
- A fit or a misfit on seven bins is a statement about this screen's hard-edged static construction with TWR1's
  per-pair rule. A smooth edge from an action (TWA1) would have its own template.
- G2's gate is defined on the pooled estimator (Arm A's band); this lane grades the binned reading beside G15. It
  cannot change either word.
