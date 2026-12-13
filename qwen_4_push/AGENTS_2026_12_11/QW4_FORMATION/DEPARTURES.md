# QW4_FORMATION — DEPARTURES

Deviations, assumption adoptions, corrections-on-top and honest negatives of this
lane, D1..D14. Criteria: FROZEN_CRITERIA.md (commit a5cf645c36, alone first).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.

- **D1 (assumption adopted, flagged).** The physical-matching boundary closures BC1
  (regular center: C(x_in)=0 at the inner material edge; the functional density tends
  to 0 there, shown in REPORT.md) and BC2 (outer material edge rides the outermost
  shell with no carrier flux: Neumann C_x(x_out)=0) are ASSUMPTIONS of this lane, as
  the frozen criteria required them to be labeled. THEORY.md names physical matching
  OPEN; no sensitivity run over alternative outer closures was made. Named open step.

- **D2 (coordination, exact timeline).** The pre-criteria listing of the wave folder
  showed only BRIEF.md and QW4_MOVING_ACTION. Siblings appeared MID-RUN: QW4_G0B_FLUX
  (empty _scratch, 23:19) and QW4_CARRIER_BUILD FROZEN CRITERIA (fc09dd2e05, 23:22:13
  -0500). At this lane's result commit (f162bb221e) NEITHER sibling had committed a
  RESULT, so none was consumed; their ownership (flux identity; static snapshot
  admissibility) was neither redone nor graded here, and no sibling edit was
  overwritten. V4 is limited to a structural turnaround-scale comparison, outputs
  only.

- **D3 (scope).** No Lean certification ships in this lane (numerics lane per the
  dispatch). Existence is demonstrated numerically (exact rational witness C3,
  multi-start BVP C4, second variation C5) plus a hand derivation sketch tagged
  DERIVED-BY-HAND in REPORT.md; the analytic/direct-method certification is named as
  the OPEN step. Uniqueness of the stationary split is CITED from THEORY.md (strictly
  positive second variation) and numerically confirmed here, not re-proved.

- **D4 (instrument detail vs frozen text).** The solver grid clusters toward both
  edges bi-geometrically (geo_grid) instead of the sinh(k=2.5) map named in frozen
  section 5; N_x=481 and the clustering INTENT (resolve the ~1/eta boundary layers)
  are kept. Reason: robustness as the inner material edge approaches small radii
  during collapse, where a fixed-k sinh map degenerates. Trust validated by C6b
  (outer-shell trajectory divergence 3.876e-04 < 1e-3 x span0).

- **D5 (instrument corrections applied BEFORE any result commit).** Three fixes found
  in development debugging, none touching frozen thresholds or the physics path:
  (i) the interior first-derivative finite-difference weights were initially a wrong
  formula (verified against the uniform-grid limit and the C1 manufactured solution
  after the fix; convergence ratios 4.01/4.01); (ii) the homotopy continuation could
  return at an intermediate gamma as if converged (fixed: only the final gamma may
  return success); (iii) energy bookkeeping originally mixed time levels (eshell and
  the work rate booked at pre-kick velocities against post-position-update fields);
  all energy pieces are now booked at one consistent post-kick state level, F is
  evaluated in the LABEL frame with trapezoid cell weights, and C/Cx are mapped to
  shells by cubic splines (p kept linear because |p| has a kink at p=0).

- **D6 (C6 diagnostic domain).** The frozen C6 wording ("fixed Eulerian grid") did not
  specify the grid's extent relative to the moving material fronts. Measured: on a
  wide fixed grid the residual is dominated (~0.35 normalized, flat under refinement)
  by a FRONT-SWEEP artifact - a fixed Eulerian point crossed by the advancing shell
  front inside the snapshot window yields an O(1) finite-difference residual that is
  not a transport error (worst-point localization printed in the .out sits outside
  the material span). The GATE now runs on the bulk region = common material span of
  the three snapshots shrunk 2% at each end (still a fixed Eulerian grid); the
  wide-grid numbers are kept as labeled diagnostics. Disclosed because the freeze did
  not name this restriction.

- **D7 (K-E1 FAIL at frozen settings, not tuned away).** Measured drift 3.318e-04
  relative vs the frozen 1e-4 gate on R1 (constant mu). Mechanism localized by a
  piecewise audit (committed in the script): the SHELL leg matches int W'(p)V dlambda
  to the artifact scale, while the F leg carries a label-frame quadrature/interp
  artifact; refinement ladder diagnostic (n_lambda,n_x)=(480,961) gives 1.915e-04 -
  converging, but the frozen verdict stands at the frozen settings (240/481). The
  identity is derived analytically in REPORT.md; the numeric claim is scoped to the
  measured discretization error. NOT repaired by changing thresholds or stepping rules
  afterwards.

- **D8 (K-E2nec FAIL, necessity not demonstrated).** Dropping the mu work term changed
  the drift by only ~0.9x (< the frozen 10x necessity gate). Mechanism (measured): in
  the screened benchmark regime the integrand dF/deta * etadot is an O(1e-4)-rate
  quantity comparable to the identity's own artifact floor. The frozen amplitude 0.3
  was NOT raised afterwards; necessity remains OPEN pending finer discretization or a
  re-frozen larger amplitude in a future wave.

- **D9 (K-E3 twin DID NOT BREAK - stated per the frozen rule).** Double-counting the
  phantom in F shifted E_total by less than 3x the gate. Mechanism (measured): the
  benchmark regime is screened (max|p| ~ 6e-5 along R1, consistent with the record's
  own bound p <= 1.14/112^2 near turnaround), so the phantom sector enters W(p) ~
  p^2/2 ~ 1e-9 densities and the counting convention is NUMERICALLY INERT here. The
  frozen rule anticipated this ("a twin that passes means the criteria were wrong -
  say so"): the consequence is that the K-E identity checks discriminate flow/work
  bookkeeping errors, NOT the once-vs-twice counting convention. The convention itself
  stays fixed formally per THEORY.md (phantom counted once); REPORT.md says which
  claims the conservation evidence can and cannot support.

- **D10 (run1 discarded for the plant sections).** In run1 the experiment flags
  (plant_cross_step, plant_neg_step, cross_monitor, pos_gate_relaxed) were carried in
  config dicts that make_engine did not forward, so no plant was ever applied: the
  V2/T1/V3/T2 results of run1 are INVALID (they measured unplanted schedules) and
  run1 was discarded for those sections after the forwarding bug was fixed. The other
  sections of run1 agreed with run2 (deterministic engine). Run1 is kept in _scratch
  only (not committed) as the record of the catch. All committed plant numbers come
  from runs after the fix.

- **D11 (benign stderr warnings observed).** During the C5 random-perturbation draws,
  BLAS matmul emitted RuntimeWarnings (divide-by-zero / overflow / invalid messages)
  on stderr while every returned quadratic-form value was finite and sane (worst draw
  +34.1 canonical / +25.2 alt; 200/200 positive on both footings). Committed .out
  files are generated with stderr suppressed per the house style; the warnings are
  recorded here so the suppression is not mistaken for absence of noise.

- **D12 (plant marker fallback used).** The E2 family creeps quasi-statically at the
  benchmark stiffness (polarization cancels a large fraction of the inner shells'
  weight; X_min stays far above the 0.9a marker), so the frozen marker "first step with
  min X <= 0.9a" was never reached; the frozen fallback planted two steps before the
  pilot's natural termination. Marker semantics and values are printed in the .out.

- **D13 (no post-hoc tuning of frozen choices).** lam_max=100 was declared an O(1)
  choice before running (frozen section 5), with the single frozen variant lam_max=50
  (R7); the Hubble factor 0.9, the scan radii {0.5, 2.0} Mpc and the mu-variation
  amplitude/frequency were frozen and are reported as-run. No threshold, IC, weighting
  or stepper rule was changed after seeing any result.

- **D14 (stopping time is resolution-dependent; continuum limit open).** The primary
  stop tau* shifts with refinement: R1 config gives tau*=134.42 at (240,481) and
  154.72 at (480,961). The CONDITION (loss of single-stream ordering by near-tangential
  contact of the innermost label pair, depth ~1e-11..1e-12) is stable across the tested
  resolutions; the continuum limit of tau* is NOT established here and is named an open
  step. Frozen-settings numbers are the reportable ones; refined numbers are diagnostics.

qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing; changes no gate word.
