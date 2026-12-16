# QW30_CARRIER_SCAN — FROZEN CRITERIA

Committed alone, before any script, harness or number exists in this folder. Never edited after
the commit; changes go in DEPARTURES.md.

## Why

QW24–QW29: the satellite quiescent fraction s_q predicts form B's residual (+0.0543 dex per SD,
SE 0.0037, z +14.63, QW27 Model E) and the one-parameter form replicates out-of-half (QW29,
FORM-REPLICATES). Question: is s_q the carrier itself, or a stand-in for another property of the
group that can be computed from the catalogue columns already on disk?

This is compute-only: the same 9,855 kept groups, the same QW21 pipeline, no new data.

## Candidate library (one per group, from the same survivors k and weights wt)

Baseline: **s_q** (satellite quiescent fraction, as QW24).

Candidates (each z-standardised with the Model E rows' mean and SD):
 1. c_q — central (brightest non-satellite) quiescence
 2. f4 — quiescent fraction, all survivors
 3. s_qw — mass-weighted satellite quiescent fraction: sum_sat(w m q) / sum_sat(w m)
 4. f_sat — satellite survivor fraction: N_sat / N
 5. m_sat_frac — satellite stellar-mass fraction: sum_sat(w m) / M_ap
 6. max_sat_m — log10 of the largest satellite's stellar mass (NaN if no satellite)
 7. mean_sat_m — log10( sum_sat(w m) / sum_sat(w) ) (NaN if no satellite)
 8. n_sat_q — unweighted count of quiescent satellites
 9. gr_sat — weight-mean G_R of the satellites (NaN if none / any non-finite)
 10. f12 — |v_c| / sigma_g (the central's velocity over the dispersion; NaN if no central index)
 11. sq2 — z(s_q)^2
 12–18. interactions z(s_q) x z(X) for X in {F10, F11, zc, lgr, cd, gap, gr}

Excluded by the record's own rule: M_HALO, P_SAT, VMAX.

## Models

Base design (QW27 Model E minus s_q): [1, CTL = lM, lM^2, N, log10 N; z(lgr), z(lgr)^2, z(zc),
z(cd), z(gap), z(gr), z(f10), z(f11)]. Rows: the QW27 Model E rows (mE, n = 9854); a candidate
with NaNs is screened on its own finite rows within mE.

- **Screen(g)** (full sample, OLS): r ~ base + z(s_q) + z(g); report b(s_q), OLS t(s_q),
  b(g), OLS t(g), n. Rank candidates by |t(s_q)| ascending (most absorbing first).
- **Confirm** the top 3 by |t(s_q)| with HEALPix-pixel jackknife z (both footings): z(s_q),
  z(g).
- **Alone(g)** (full sample, OLS): r ~ base + z(g) (no s_q); report OLS t(g). Rank by |t(g)|
  descending; confirm the top 3 with jackknife.
- Baseline reprint: r ~ base + z(s_q) must give QW27's +0.0543 / 0.0037 / +14.63 / n 9854.

## Words (per footing; canonical grades)

- **ABSORBER-FOUND**: some candidate g has jackknife |z(s_q)| < 2 in its Screen(g) and its
  jackknife z(g) >= 5. The candidate is named.
- **PARTIAL-ABSORBER**: none below 2, but some candidate has 2 <= |z(s_q)| < 5 with jackknife
  z(g) >= 5. The strongest is named.
- **NO-ABSORBER**: otherwise.
- **VOID**: a control fails.

## Controls (canonical footing)

- **K0.** QW27 Model E reprint: +0.0543 / 0.0037 / z +14.63 / n 9854. Else VOID.
- **T1 planted-absorber twin (canonical, must bite).** y_twin = r - s z(s_q) + s z(f_sat) with
  s = 0.0543. Run Screen(f_sat) on y_twin: it must give jackknife |z(s_q)| < 2 and jackknife
  z(f_sat) >= 5. Else VOID (the scan lacks power).

## Printed only

- the full screen table (candidate, n, t(s_q), t(g)); the alone table (candidate, t(g));
  jackknife confirmations for the top 3 in each table; the baseline reprint; both footings.

## Reading

Information only. Adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
