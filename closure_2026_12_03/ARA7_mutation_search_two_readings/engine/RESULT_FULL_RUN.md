# ARA7 full run: all 3,712 draws (2026-12-04, on the owner's "Yes, run it")

The owner typed "Yes, run it" in this session's chat. It answered "Run ARA7's 3,712 unevaluated
action draws tonight?". This file covers the full grammar. The 14 kernel-only draws, run first, stay in `RESULT.md`.

> The registered Gaia DR4 wide-binary label is UNDECIDED on both footings. G15 reads NOT DECIDED for every draw. Readings
> (a') and (b) are POST HOC lines beside the gates, never gates. Nothing here confirms or supports any theory.
> kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Form B stays the form the record closes
> on. Adopts nothing.

## Answer

**SURVIVOR PENDING AUDIT: none.** No draw of the frozen grammar passes H0, G1, G3, G6 and G2.

| first failing gate | draws |
|---|---|
| H0, clock inertia | 2,142 |
| G6, outer globular clusters | 714 |
| G2, wide binaries in Arm A's band | 550 |
| G3, planets | 184 |
| G1, Solar-System quadrupole | 122 |
| **total** | **3,712** |

## How it was run

- **Engine:** `ara7_engine.py run`, unchanged from origin. Before this night the driver had been written but never run.
- **Smoke test first:** `ara7_driver_smoke.py` ran the engine's own `run()` on a stratified sample of 56 draws, writing
  into `smoke/`, so the committed table was untouched. It completed, in 8 s of draw time after calibration.
- **The full run:** calibration first (FROZEN_CRITERIA section 4: 8 / 8 cases and 7 / 7 tool checks, as in the
  kernel-only run), then every draw. One process at nice 17, about 7 minutes in all.
- **Outputs:**
  - `ara7_draws.csv` (all 3,712 rows) replaces the 14-row table, which is kept as `ara7_draws_kernel_only_14.csv`;
  - `ara7_draws_summary.json`;
  - `ara7_engine.out`;
  - the log `run_full.txt`, with local paths removed.
- **Driver check:** the 12 draws the full grammar shares with the kernel-only run reproduce its first failing gate
  12 / 12 (mu_2 to mu_5 and beta 2.5 at G1; mu_10 at G6; AQUAL and QUMOND). mu_exp is not in the frozen grammar.

## The map, read plainly

- **H0 (2,142).** Every clock-carried draw whose kernel is not form B's simple mu dies at clock inertia.
- **Form B's own draw** passes H0, G1, G3 and G6, and dies at G2 (simple mu, the v3s stiffness at L* 22.9 pc, cold dark
  energy, clock off or on). G2 is Arm A's wide-binary band, which a screened form cannot reach. This is the record's
  standing reading, and the wording of G2 / G15 is the owner's open decision (`OWNER_DECISIONS_OPEN_2026-12-03.md`, item 3).
- **G2 (550).** Every draw that reaches G2 fails it:
  - 232 clock-carried draws are quoted Newtonian (family N);
  - 312 computed draws give gamma_v - 1 between -0.001 and +0.119, all below Arm A's band of 1.16-1.23;
  - 6 are ISO nu_RAR draws, quoted as family A's.
- **G6 (714)** and **G3 / G1 (306)** kill the sharp-kernel and the short-length screens, as the kernel-only run found.

## POST HOC readings (information only, never gates)

**(a') A real boost of DR4's size:** gamma_v 1.10-1.15 together with a pooled binned excess of +0.01 to +0.04. 74 draws
are REPORTED, and every one is of one kind:
- **Equations:** a two-field (QUMOND-type) law whose phantom source is smoothed over a length tied to the source,
  L = 1-4 r_M (M / Msun)^p, or eps = 1-2 r_M.
- **Kernels:** nu_RAR (16), simple (16), mu_2 (22), beta 2.5 (14), mu_3 (6).
- **Gates:** every one passes G1 and G3. 20 pass G6's stand-in; for 54, G6 is NOT EVALUATED, because the phantom at the
  clusters falls between the stand-in limits and the record has no G6 machinery for a filtered law.
- **Where they die:** every one dies at G2, with gamma_v about 1.07-1.10, below Arm A's band.

**(b) Newtonian with contamination** (gamma_v - 1 <= 0.01): 496 draws REPORTED.

**What (a') is not.**
- It is not a survivor.
- It is not a favoured reading. The DR4 excess carries an ARTEFACT FINGERPRINT in the star properties (ASX1; the
  brightest third sits near Newton). A draw that matches the excess matches whatever carries it.
- These draws have no action yet. A source-tied smoothing length is a rule, not a Lagrangian, and the structural rows
  (G0, G4, G5, G7) are not graded for them here.

**Taken with the record:** the one class of concrete equations that is Cassini-safe and planet-safe and gives a
partial wide-binary boost is a two-field law smoothed over about 1-4 source radii. Whether any action produces that
smoothing is a derivation question. It is the same kind of open problem as rule 6.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
