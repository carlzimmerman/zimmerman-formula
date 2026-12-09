# GUM1 RESULT: the frozen wide-binary estimator on Gaia's simulated sky

Written 2026-12-09 02:03 UTC. Criteria: GUM1_CRITERIA.md (2df42f3297, committed alone). Opened on Carl's words "Yes, GO on query".

## The word (both footings)

**NOT EVALUABLE (GATE E1, E2, E4).** The lane ends at its probe. No estimator was run on simulated data and the
bulk pull was not made.

## Why

In Gaia's simulated star catalogue the two stars of a wide binary are given one shared motion on the sky. Their
orbit shows in the radial velocities only, and their positions do not sit on the tabulated orbit. The simulated
observed catalogue is those true values plus noise. So the simulated sky holds no Newtonian relative proper motion
for a proper-motion estimator to read, in the current release's tables or the previous release's.

| check | found | a Newtonian pair would give |
|---|---|---|
| sky relative velocity / circular speed, pairs at 2-30 kAU (probe, common motion projected out; 24 pairs) | median 0.00003, at most 0.95 m/s left over | about 0.5 to 0.8 |
| same, pairs below 2 kAU (probe; 237 pairs) | median 0.00000 | about 0.5 to 0.8 |
| raw sky relative velocity / circular speed, 2-30 kAU (independent check, gum1_check.py; 13 pairs) | median 0.0077, max 0.144 (perspective of the shared motion) | about 0.5 to 0.8 |
| same, below 2 kAU (independent check; 129 pairs) | median 0.0000, max 0.0033 | about 0.5 to 0.8 |
| radial-velocity difference / circular speed (independent check) | median 0.34 to 0.47 | of order 0.4 |
| 3-D separation inside [a(1 - e), a(1 + e)] (probe; 2-30 kAU) | 3 of 24 pairs | nearly all |
| previous release's simulated catalogue (probe; 27 pairs at 2-30 kAU) | left-over at most 0.6 m/s | |

"Probe" rows are from the builder subagent's scripts, which are not committed; their queries are in the criteria's
section 3. The "independent check" rows were recomputed by a separate short script on one probe sample of 2,000
rows (gum1_check.py, output gum1_check.out) and agree: no orbital motion on the sky, orbit in the radial velocity.

## What the probe did find (information)

- The current release's simulated star catalogue has 3,946,617,210 rows and the simulated observed catalogue
  1,483,578,556. Components of a system are linked by the extended identifier.
- Wide pairs are present by tabulated semi-major axis inside the record's volume (285.72 pc, |b| > 10 deg):
  104,752 at 1-3.2 kAU, 69,730 at 3.2-10 kAU, 41,230 at 10-32 kAU.
- Systems of three to five members are 251,736 of 1,144,785 system rows in that volume.
- The simulated observed catalogue's errors are like the previous release's, not the current one's, and it lacks
  the quality columns the record's selection uses.

## Limits

- The gate was read on samples of at most 2,000 rows, as the criteria allow, not on the bulk pull.
- This says nothing about gravity or about the record's reading of 1.17: the test could not be made.
- Painting Newtonian orbits onto the simulated pairs would be the record's own mocks again (EBM1-EBM4), so it is
  excluded here.

## Not computed

- Whether the simulated catalogue's multiplicity statistics (the share of triples, the separation distribution)
  differ from the companion model in the record's own mocks.
- Whether the archive limits the size of anonymous results; two probe queries failed (one time-out, one syntax
  rejection) and are not results.

## Data

Anonymous queries of the archive's public simulation tables, metadata and samples only; no account, no terms
accepted on Carl's behalf; nothing from the archive is committed.

Information only; adopts nothing; changes no gate word; G2 stays as it is. kappa = 1/2, 5.41 FITTED.
