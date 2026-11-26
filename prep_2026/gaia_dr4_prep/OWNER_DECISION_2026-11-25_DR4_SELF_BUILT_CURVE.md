# OWNER DECISION, 2026-11-25 (pre-data): the record's own Gaia DR4 rotation curve counts as one more analysis

**Status: filed** on the owner's "Commit it alone" (2026-11-25), committed alone before any DR4 byte exists, and never
edited after commit; any change goes in a new dated file. It adds to decision
2026-11-24b (`OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md`) and edits no frozen file: not that decision, not
CFG553's sealed files, not PREREGISTRATION_DR4.md or its amendments, not MWB1. Asked when DR4 rotation curves would
exist, the lead answered that published outer curves may not appear before the seal's window closes (2027-12-31) and
that a curve built by the record counts only if a rule says so before the data. The owner: "yeah so we can build them
when the data lands", then "Yes, draft it". kappa = 1/2 FITTED; footings never pooled; not theory closed. Nothing here
says the data favour the framework.

## 1. What is added

One more qualifying analysis under section 4 of decision 2026-11-24b: **SB1, the record's self-built circular-velocity
curve**, for row **P2 only** (V_c(R) at R = 5 to 27 kpc as a vector; V_c(R0); V(20 kpc); the slopes over 15-22 and
15-27.5 kpc). Rows P5 (30-60 kpc) and the vertical rows P1, P3, P4 get no self-built analysis: no method for them is
frozen here, and none may be added after 2026-12-02.

## 2. How SB1 enters the score (nothing else changes)

- SB1 is scored like any published analysis, by CFG553's section 4 and 5 rules, both footings, never pooled.
- It enters the common-label rule of decision 2026-11-24b section 4 as one analysis among the others. Where its label
  differs from any published qualifying analysis, the row reads NOT DIAGNOSTIC (analysis dependent). SB1 can never
  overrule a published analysis.
- If SB1 is the only qualifying analysis for P2 when the window closes, the row's label is SB1's, printed with the
  words "self-built only; not independent of the theory's author".
- Every SB1 output is reported, whatever it says. The record already expects P2's outer slope to read against form B
  (decision 2026-11-24b section 5: Ou+24 with Jiao+23 gives Z -3.63 / -3.90 against RM-v). SB1 is built to the same
  method as Ou+24 and is expected to inherit that.

## 3. The method, frozen now

SB1 reproduces the method of Ou, Eilers, Necib & Frebel 2024 (Ou+24, the curve CFG553's NFW is fitted to), as follows:
- **Tracers:** APOGEE DR17 red-giant-branch stars with spectrophotometric distances, the sample and cuts of Ou+24
  (and of Eilers+19, which Ou+24 extends), cross-matched to Gaia DR4 astrometry and, where used, Gaia DR4 radial
  velocities.
- **Estimator:** the axisymmetric, steady-state Jeans equation in cylindrical coordinates as Ou+24 and Eilers+19 write
  it, with the tracer density, the velocity-dispersion gradient and the cross term treated as those papers do.
- **Bins and solar parameters:** Ou+24's radial bins, and Ou+24's solar position and motion.
- **Errors:** statistical errors by bootstrap; systematics by Ou+24's own list, propagated as CFG553 section 4 reads them.
- Where Ou+24's text leaves a choice open, the choice is the one that reproduces Ou+24 on DR3 (section 4); every such
  choice is written in SB1's criteria before any DR4 row is read, and none is changed afterwards.

## 4. The validation gate, before any DR4 row is read

- SB1's code runs on **Gaia DR3** with the same tracers and must reproduce Ou+24's published curve (Table 1, 37 points):
  chi^2 of (SB1 - Ou+24) using Ou+24's statistical errors, chi^2/N <= 1.5, no single bin beyond 3 sigma, and the
  15-27.5 kpc slope within 1 sigma of Ou+24's.
- **FAIL: SB1 does not count**, and no DR4 run of it is scored. The gate is not retuned after a failure.
- **Timing, stated against interest:** six days remain before DR4. If the DR3 gate cannot be run before 2026-12-02, it is
  run after, under one condition: no script and no person reads any DR4 row of the SB1 sample before the gate's result
  is written and hashed. Doing it after the release is weaker than doing it before, and the result file says which
  happened.

## 5. Not decided here

- Who builds SB1, and when: a lane with frozen criteria committed alone first (lane id to be checked for collisions).
- Downloads (APOGEE DR17 allStar and distance catalogues, Gaia DR3 and DR4 rows): each needs its own approval, with file
  names and sizes.
- Any deposit: the public time stamp for this file needs its own go.

## 6. Sources

`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md` (sections 2-5);
`campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/` (FROZEN_CRITERIA.md sections 4-5,
cfg553_predictions.json); `campaign_fresh_gravity/CFG532_mw_gaia_rotation_curves/` (Ou+24 Table 1 on disk);
`closure_2026_11_24/MWB1_milky_way_dr4_scorer/`.
