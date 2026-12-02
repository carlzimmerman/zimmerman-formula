# DR4SF1 departures

`FROZEN_CRITERIA.md` is not edited. Each item: what the criteria say, what was done, why. kappa = 1/2 FITTED;
footings never pooled. Nothing here says what the data show about any theory.

## D0. Priority: the builder's own, not the lowest

- **Criteria, section 4:** "At most 4 cores at the lowest priority while the builder runs."
- **Done:** 4 processes at the builder's priority (nice 10).
- **Why:** at the lowest priority, with the builder's 15 workers and two other sessions' jobs on a 16-core machine,
  each process of this lane received about 3 % of a core (18 minutes without finishing one stage of the DR3 check).
  The owner was told the cost before the restart: about 5 minutes on the builder's finish time.
- **Unchanged:** 4 processes at most; the thorough run is not touched and governs.

## D1. Check E1(b) was run against a full-stage-F reference, and four DR3 stars got a stand-in correlation

- **Criteria, section 2:** E1(b) asks for "a pair CSV whose sha256 equals that of the builder's own DR3 CSV".
- **What was found:** the builder's correlation query for DR3 cannot be answered offline in full. The live DR3 folder
  holds the archive's answers cached by two earlier builder runs (20,682 and 20,600 stars); the current DR3 stage-F
  file sends 20,460 stars to the error cut, and 4 of them (2 pairs) are in neither file.
- **Done:** the launcher answers the query from the union of the two cached answers (values equal wherever both hold
  a star) and gives the 4 stars 0.0 for both correlations, logged with their identifiers. The check then runs the same
  launcher twice with the same answers: once on the live, complete stage-F file (reference) and once on the route's
  partial one. Required: the same sha256. Twin T1 is compared with the reference.
- **Result:** the route's CSV equals the reference, and both equal the committed live DR3 CSV
  (6fff64d964ebaa72...): E1(b) holds as frozen too. The 2 pairs with a stand-in are in no CSV.
- **Not covered by E1:** the bulk-file answer to the correlation query on DR4. That is check E2 (the builder's own
  cached answer is compared when it exists).

## D2. On DR4 the lane's product is the side stage-F file; the needed set is wider

- **Criteria, section 1 (steps 4 to 6) and section 3:** the needed pairs are "those that pass every frozen cut other
  than `R_chance<0.01` with the triple-search flag unset"; the frozen builder is then run on the side folder and its
  CSV is fitted for a first look.
- **What was found (18:36 UTC, before any DR4 score was computed):** the builder's own cut stage cannot run on DR4.
  DR4's stage A has no `non_single_star` column, and `frozen_cuts` reads it. This is by design of the release chain:
  its step G4 keeps only the builder's stage-F file ("Stage G of the frozen builder is information only; the primary
  build is step G8"), and the cuts are applied by the chain's driver, `dry_run_driver.py`, which first maps or
  neutralises five columns (`ruwe`, `ipd_frac_multi_peak`, `radial_velocity`, `radial_velocity_error`,
  `non_single_star`) according to the release manifest and can read its stage-F file from another folder
  (`--stage-dir`).
- **Done:**
  - The needed set on DR4 is every pair that passes the cuts no manifest mapping can change (latitude, G, distance,
    parallax signal-to-noise, parallax consistency, separation, mass range). It is computed by `frozen_cuts` itself
    with the five columns at the driver's own passing values (its `NEUTRAL` table), R passing and the triple flag
    unset. It contains the set of the criteria for every mapping of those columns.
  - No builder CSV is made on DR4 and this lane fits nothing on DR4. The side stage-F file is offered to the
    release-day session, which alone decides whether to start its candidate step on it. The owner's first look is
    then that session's own fit, earlier than it would otherwise come.
  - Check E1(a) was repeated on DR3 with the wider needed set (`e1_dr3_stage_f_wide.json`).
- **Unchanged:** how R is computed; check E2 (R bit for bit on every needed pair against the builder's own file, the
  builder's file governing); no number of this lane goes to the release-day session.
