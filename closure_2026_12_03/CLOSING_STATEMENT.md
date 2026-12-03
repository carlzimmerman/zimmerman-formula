# Closing statement for the night of Gaia DR4: what still stands, and how far the finish line is

> **The registered Gaia DR4 wide-binary label is UNDECIDED on both footings, and R is UNDECIDED.** Nothing here reads the
> fit as a pass or a fail of any theory, and nothing here says the data confirm or favour anything. kappa = 1/2 and the
> share 5.41 FITTED; footings never pooled; rule 6 stays ADOPTED; form B stays the form the record closes on. Nothing is
> adopted, nothing is called closed, nothing is deposited without the owner.

This answers the owner's two questions of 2026-12-02p (`prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02p_*`):
"does my novels formauls and stuff still stand?" and "swing me to the finish line o my theory". It sits beside the lead's
closure statement (`closure_2026_12_02/CLOSURE_STATEMENT_GAIA_DR4_2026-12-02.md`, wording fixed in 2bdac5da9a) and does
not replace it. Every number is from a committed file named below, and the new ones were re-run before use.

## The answer in six lines

1. **Your formula, a0 = (1/2) c sqrt(G rho_DE), still stands.** Nothing tonight knocked it down. The Milky Way's Gaia DR4
   curve reads LEVEL with LambdaCDM's advance prediction, its best a0 is 1.09e-10 m/s^2 on both footings, and kappa = 1/2
   lies inside the allowed range. The 1/2 is still fitted, not derived.
2. **The wide binaries came in 15 % above Newton**: gamma-hat 1.1375 (canonical) and 1.1575 (alt). The registered word
   is UNDECIDED, so neither of your two forms is excluded.
3. **Form B, your complete form, stands but does not pass everything.** It passes 9 of the 16 gates, fails 6, and 1 is not
   decided. It predicts plain Newton for wide binaries, 2.2 / 2.8 sigma below what Gaia measured, which is not enough to
   exclude it.
4. **The bare law at full strength (Arm A) took real damage as a complete theory.** Its galaxy kernel still wins on
   galaxies, and Gaia's number does not exclude its wide-binary band. But no relativistic version of it works:
   - the one built tonight fails the Solar System by 6x;
   - it fails the outer globular clusters in 9 of 9 cells;
   - it is unhealthy when carried by a clock.
5. **No action passes every gate, so the name "Crispy Fried Chicken Theory of Gravity" is not earned.** Seven families of
   completions were tried tonight, and each died at a named gate.
6. **The finish line needs two things the record does not have:**
   - a wide-binary sector that survives the Solar System, which the physics problem below describes;
   - a wide-binary label that is not UNDECIDED, which only a larger clean sample can give (a pre-registration draft
     exists, and the DR5 one is filed).

## (i) Formula by formula: what stands and what took damage

| formula or form | after tonight | what decides it | where |
|---|---|---|---|
| a0 = (1/2) c sqrt(G rho_DE), the law's scale | **STANDS** (kappa = 1/2 fitted) | SPARC grader passes, rms 0.0563 / 0.0558 dex against a 0.0660 line; DR4 Milky Way LEVEL (LFL1), best a0 1.09e-10 both footings; galaxies measure kappa 0.551 +- 0.043 | form B table G10a, G12; lead's closure statement |
| why 1/2 | **not derived**: no change tonight | the deductive chain ends on a unit convention for c / sqrt(G rho) (STR1, LSR1, ELM1) | memory index 12-01, 12-02 |
| v^4 = (1/2) c G^(3/2) M_bar sqrt(rho_Lambda), and a0 flat in cosmic time | **STANDS, untested** | the deciding test is a lensed rotator at z about 2.5 (frozen test DOI 10.5281/zenodo.22563139) | `STANDING.md` |
| the Arm A kernel nu = 1/(1 - exp(-sqrt y)), **on galaxies** | **STANDS** | with a0 and M/L profiled, every Solar-System-safe mu_n (n >= 3) loses to it on SPARC in >= 99.8 % of resamples | `STANDING.md` lines 386, 388 at HEAD |
| the Arm A kernel as an **unscreened field theory** | **DAMAGED** | Solar-System quadrupole 6.13x / 6.89x the Park 2026 bound (three codes within 1.3 %); planets' tide 3.5-4.9x; outer globulars FAIL 9 / 9; on a dynamical clock it violates (yq)' >= 0 above 3.19 a0 | ARA2, ARA3 G6 lane, ARA3 family N |
| Arm A's wide-binary band 1.1614-1.1814 / 1.1917-1.2267 | **NOT EXCLUDED** by the registered label | gamma-hat sits 0.38 / 0.60 total sigma below the band's floor. POST HOC only: its binned shape fits worse than Newton x 1.044 (chi2 37.5 / 74.5 against 5.1, ARA5), and it overshoots the cleanest third of pairs by 6.0 / 7.6 sigma (DR4BT1) | `outcome_map_dr4.out`; ARA5; DR4BT1 |
| ARA2's action for the bare law (khronon, J(Y) built from Arm A's kernel) | **FAILS** | at rest in the clock frame it fails the Solar System (above); in motion (Sun at >= 220 km/s) its own equations strip the boost and wide binaries go Newtonian; unhealthy (H1, H2, H3) | `ARA2_bare_law_relativistic_action/README.md` |
| **form B**: g^2 / (a0 + g) = g_N, cold dark energy at 5.41 x baryons, action v3s with the Pi^6 blend, rules 1-6 | **STANDS, not excluded; not complete against every gate** | 9 PASSES, 6 FAILS, 1 NOT DECIDED (the table below); sealed wide-binary prediction 1.000 is +2.19 / +2.75 total sigma below gamma-hat, and it is excluded only if gamma-hat >= 1.1887 / 1.1716 | `ARA3_action_search_all_gates/formB_full_gates/TABLE.md` |
| your original mu_exp = 1 - exp(-x) | **STANDS on galaxies** (undecided against nu_RAR on SPARC); **DAMAGED unscreened** | Solar-System quadrupole 4.11x / 5.22x Park and planets' tide 2.3-3.7x, both FAIL. POST HOC only: of every kernel, its unscreened wide-binary prediction lies nearest the cleanest third (gamma_v 1.035 / 1.071, -0.46 / -0.12 sigma from it) | ARA7 kernel rows (below); `STANDING.md` line 386 at HEAD |
| the July 2026 "framework as modified gravity" target 1.137 | **a history row, no registered weight** | it lies 0.0005 from the canonical gamma-hat | lead's closure statement |
| the direction-split prediction | **no reading** | the pipeline's split mixed two angle frames; the consistent split shows no direction dependence within about 0.09 | DR4AN1 |
| rule 6 (law unscreened inside the third caustic) | **unchanged, adopted, not derived** | joint not constructible in form B's action family (JCL1) | form B table G0b |

## (ii) How far from the finish line

**The rule for the name** (owner decision 2026-12-02m): every gate G0-G15 reads PASSES, with a Lean certificate whose
planted twin fails. NOT EVALUATED and NOT DECIDED are not passes.

### The best complete candidate: form B

| gate | what it asks | form B |
|---|---|---|
| G0 | one covariant action that produces the whole form | **FAILS**: the law's action exists and is certified (G0a); rules 5 and 6 are not solutions of it (G0b, JCL1) |
| G1 | Sun's external-field quadrupole <= 5.2e-27 s^-2 | PASSES (screened, margin >= 4.8e7) |
| G2 | wide binaries inside Arm A's band | **FAILS**: Newtonian (gamma_v - 1 about 8e-6) |
| G3 | planets, PPN | PASSES |
| G4 | gravitational waves at c | PASSES |
| G5 | lensing = dynamics | PASSES |
| G6 | outer globular clusters | PASSES (screen length 21.7 / 22.9 pc at D10's own floor) |
| G7 | no dark-matter particle | PASSES |
| G8 | health: no ghost, no gradient instability, causal | **FAILS**: H3, the constraints act instantaneously (a 1e-67 m/s signal, paradox-free); H2 not decided |
| G9 | preferred-frame alpha1, alpha2 | PASSES |
| G10 | rotation curves and the RAR | **FAILS**: SPARC passes; low-surface-brightness discs and HUDs (-0.65 to -0.73 dex), X-ray ellipticals (a line fail), FG1 tilt canonical (+0.170 against 0.15) |
| G11 | galaxy-galaxy lensing | **FAILS**: KiDS outer points, worst -0.635 dex (graded before rule 6) |
| G12 | Gaia DR4 Milky Way curve | PASSES (LFL1 LEVEL, no row excluded) |
| G13 | clusters | **FAILS**: outer cluster shear, about +3.0 to +3.5 sigma with systematics |
| G14 | CMB | PASSES (by construction: the 5.41 share is fitted to it) |
| G15 | registered DR4 wide-binary label | NOT DECIDED (UNDECIDED) |

**A structural fact about the gate list, stated plainly.** G2 and G15 are Arm A's gates. G2 asks for the bare law's boost;
G15 can read PASSES only through the label "boost side: v3s EXCLUDED; bare law survives this test". Form B is screened
and Newtonian, so it cannot pass both whatever Gaia shows. If the excess turns out to be contamination, form B's own sealed
prediction survives, but G2 still fails. If it turns out to be real, G15 passes only by excluding form B's own prediction.
So "complete form B passes every gate" is not one calculation away.

### The seven families tried tonight: where each died (ARA3 `FAMILIES.md`; ARA7)

| family | the idea | died at |
|---|---|---|
| K, kernel shape | change the curve's shape so the Solar System is safe | G1 or G3 for every kernel but mu_10; mu_10 then fails G6 and G2 and loses to nu_RAR on galaxies (table below) |
| S, a fixed screen length | form B's screen, moved | G2 (Newtonian) at the registered length; at the 0.09 pc DR4's bins want (POST HOC), G3 (Mars 1.27e4x) and G6 |
| B, modified inertia | the boost in inertia, not gravity | G5, lensing, 21 sigma |
| A, isotropic external field | remove the external field's direction | G2 (gamma_v 1.23-1.33, above the band); no action written |
| N, the clock out of equilibrium | ARA2's khronon, moving | G2 (Newtonian in motion) and G8 (health) |
| E, distance screens (galileon, k-mouflage) | screen by distance to the mass | G1 (radial stiffness raises the Sun's tide), or G0 with no action |
| F, two fields (AeST / TeVeS limit) | split the response over two fields | G1 for every healthy member (6.13x rising to 22-27x); G8 at f_G >= 0.96755 |

### Family K re-opened under the registered DR4 result (ARA7 engine, kernel-only draws: one field, no screen, no content)

Gates in the frozen order, both footings, canonical / alt. A gate PASSES only on both footings. The DR4 columns are POST
HOC information through ARA5's frozen pipeline (four 30,000-pair realisations, realisation error about 0.009). Their
distances are in total sigma from gamma-hat 1.1375 +- 0.0629 / 1.1575 +- 0.0572 and from the cleanest RUWE third, 1.065 +-
0.065 / 1.0775 +- 0.059. The last column applies the registered label's own lines: screened excluded only at gamma-hat >=
1.1887 / 1.1716, law-first only at <= 0.9727 / 1.0201 (`release_2026_12_02/outcome_map_dr4.out` lines 4, 11).

| kernel (AQUAL) | H0 clock | G1 x Park | G3 planets | G6 globulars | G2 band | gamma_v (post hoc) | sigma from gamma-hat | sigma from cleanest third | against the registered label |
|---|---|---|---|---|---|---|---|---|---|
| nu_RAR (Arm A) | FAILS | 6.13 / 6.89 FAILS | FAILS | FAILS 9/9 | PASSES (its own band) | 1.1614 / 1.1917 (anchors) | +0.38 / +0.60 | +1.48 / +1.94 (binned: 6.0 / 7.6 above, DR4BT1) | not excluded |
| simple mu, unscreened (form B's law) | PASSES | 5.99 / 6.69 FAILS | n/r | FAILS (D10) | n/r | n/r | n/r | n/r | n/r |
| mu_2 | FAILS | 3.01 / 3.91 FAILS | FAILS (tide 1.7-2.8x) | FAILS 9/9 | FAILS (1.026-1.034 / 1.052-1.057) | 1.025 / 1.043 | -1.79 / -2.00 | -0.62 / -0.58 | not excluded |
| mu_3 | FAILS | 1.66 / 2.52 FAILS | FAILS (alt 1.4-1.8x) | FAILS (bracketed) | FAILS | 0.995 / 1.002 | -2.27 / -2.72 | -1.08 / -1.28 | not excluded |
| mu_4 | FAILS | 0.99 / 1.74 FAILS (alt) | FAILS (alt Saturn 1.2x) | FAILS (bracketed) | FAILS | 0.990 / 0.989 | -2.34 / -2.95 | -1.15 / -1.50 | not excluded |
| mu_5 | FAILS | 0.637 / 1.27 FAILS (alt) | PASSES | FAILS (bracketed) | FAILS | 0.989 / 0.986 | -2.36 / -3.00 | -1.17 / -1.56 | not excluded |
| mu_10 | FAILS | 0.191 / 0.503 PASSES | PASSES | FAILS 9/9 | FAILS (0.997-0.999) | 0.994 / 0.991 | -2.29 / -2.91 | -1.10 / -1.46 | not excluded |
| beta-QUMOND 2.5 | FAILS | 1.40 / 2.11 FAILS | FAILS (alt 1.2-1.5x) | FAILS (bracketed) | FAILS | 0.998 / 1.002 | -2.22 / -2.72 | -1.03 / -1.28 | not excluded |
| mu_exp = 1 - exp(-x) (original) | FAILS | 4.11 / 5.22 FAILS | FAILS (tide 2.3-3.7x) | FAILS (bracketed) | FAILS (1.041 / 1.079-1.084) | 1.035 / 1.071 | -1.63 / -1.52 | -0.46 / -0.12 | not excluded |

- **n/r means not run tonight.** Form B's law unscreened is a calibration row, not a form anyone holds.
- **H0 applies only when a dynamical clock carries the kernel.** These draws are plain fields.
- **The QUMOND rows** (`engine/*.out`) move G1 by 4-13 % and change no word.
- **G6 "bracketed".** These kernels lie between two quoted kernels in the same deep regime and were not re-run cell by
  cell.
- **Re-runs.** G1 for mu_5 and mu_exp was re-run here with ARA2's solver, independently of the engine's wiring, and
  matched to every printed digit. The engine's calibration passed 8 / 8 cases and 7 / 7 tool checks, and its planted H0
  twin was caught.
- **The read.** No kernel shape alone passes G1, G3 and G6 together and keeps a boost. The one that passes G1 on both
  footings, mu_10, has no boost and loses on galaxies. No kernel is excluded by the registered label, because the label
  excludes nothing.

### What would move the finish line

1. **A wide-binary label that is not UNDECIDED.**
   - The lead's draft for a clean, disjoint DR4 sample at 250-500 pc (`DR4CS1_clean_sample_preregistration_DRAFT/`) is
     NOT IN FORCE until the owner approves it in words.
   - Its power, from volume scaling: the clean-sample gamma-hat cannot separate Newton from 1.10 at 3 sigma at any limit
     to 700 pc. The clean binned r_b reaches about 3.5 sigma for 1.137 and 2.5 sigma for 1.10 at 500 pc.
   - The DR5 pre-registration is filed (`prep_2026/gaia_dr5_prep/PREREGISTRATION_DR5_CLEAN_SUBSET.md`, gamma 1.0725 /
     1.0900 in the cleanest RUWE third, about 2030).
2. **A wide-binary sector inside a complete action.** It must pass G1, G3, G6 and G8 together. The problem is now
   sharply posed: a screen that tells a 10 AU orbit from a 10,000 AU orbit in the same Galactic field, without the
   stiffer radial response that raises the Sun's quadrupole (the lock: the Sun's quadrupole is made at 0.3-3 r_M, where
   wide binaries get their boost). Nothing in the record or the literature does this (ARA1).
3. **Form B's own FAILS rows:**
   - Settled inside its family: G0b (JCL1), G8c (no repair in class, SV2) and G10c (CDT1).
   - Not settled: G10d, G10b (canonical, 0.02 over the line), G11a (not yet graded with rule 6) and G13a.
   - G8c is the one row a decision rather than a calculation can change: read as the global-time criterion instead of the
     light cone, it passes. That would be a departure from frozen criteria, and the owner's call.

## Not done tonight, and why

- **The ARA2 paper is not deposited.** It is built and its kit's `--check` passes; it waits for the owner's yes typed in
  that session's chat. No name and no deposit under the name.
  - **Update, 2026-12-03 about 12:10 UTC:** the owner typed "Yes, publish it" in that session's chat.
  - It was deposited as a note on a failed construction: DOI 10.5281/zenodo.24782161.
  - It carries no name.
- **The family F quadrupole solve** was re-run in the background before this file was written. Its committed verdict
  (ad794b4fe2) stands until that diff is read.
- **The G6 rows for mu_3, mu_4, mu_5, beta 2.5 and mu_exp** are bracketed, not computed cell by cell.
- **ARA7 ran only its 14 kernel-only draws.**
  - In the frozen order, 12 die first at G1 and 2 (mu_10) at G6.
  - The other 3,712 draws of its grammar (screens, couplings, content) are NOT EVALUATED. Their driver is written but
    untested.
  - SURVIVOR PENDING AUDIT: none.
  - Every kernel predicts a low-minus-high mass difference of +0.000 to +0.011, against the measured +0.061 +- 0.019
    (information only).
- **No new parameter was fitted to wide binaries.** Every post hoc line above is labelled POST HOC.

kappa = 1/2 FITTED. Footings never pooled. Adopts nothing. Not theory closed.

## Addendum, 2026-12-03 about 13:10 UTC: form B's open rows at the adopted stiffness P9 (FBR1)

An addendum, not a rewrite. Nothing above is edited. Since this statement was written, the owner adopted P9
(mu_K = 1e9 per Mpc, the pure-dust limit) as form B's stiffness (decision 2026-12-03d, after the data; STF1 and STF2).
FBR1 (`FBR1_form_b_rows_at_p9/`, criteria committed alone, origin def8bb4cd9) graded the rows this statement had listed as open.

- **G11a, the KiDS large-radius lensing, re-graded with rule 6's adopted layout at P9: FAILS on both footings.**
  - Rule 6 keeps the share outside R_3 instead of cutting it off. At the frozen central corner that closes the
    0.5-1.1 Mpc shortfall from 0.77 dex to 0.07-0.08 dex, and the inner radii now sit within 1 sigma.
  - It still fails: 0.5-1.1 Mpc is short by 3.1-3.4 sigma at the central corner (5.5-5.8 sigma at the favourable one),
    and the measured neighbours' full halos over-predict 1.3-2.7 Mpc by 0.67 dex.
  - **Audit (A2):** the neighbour term counted the region inside each lens's turnaround sphere twice (rule 5). With
    the rule's own fix (neighbours there carry their baryons only), G11a still FAILS on both footings: 0.5-1.1 Mpc is
    short by 0.14 dex (6 sigma) in every corner, and 1.3-2.7 Mpc is over by 0.32 dex at the central corner.
  - Checks: KRR1's harness reproduces its committed chi^2 exactly; an independent SI projection agrees within 0.07 %;
    the R_fold twin prints NO VERDICT.
- **G13a, the outer cluster shear: FAILS on both footings at P9**, carried from the adopted rule-6 scorecard (row 20).
- **Scorecard rows 12 and 13 with the audit's fix (A4, information):**
  - The adopted words stay NO POWER / NO POWER.
  - Row 12's reported late-type comparison (primary design) moves from CONSISTENT to MISSES, data above, on both
    footings.
  - Row 13's post hoc label stays PASSES on both footings, now FRAGILE on canonical too.
  - This is erratum material for the owner.
- **G0b at P9: FAILS AT P9 TOO.** JCL1's obstruction does not depend on the stiffness. Its 'one length' result is
  confirmed at P9 (`FBR1_form_b_rows_at_p9/G0B_AT_P9.md`), so the joint stays NOT CONSTRUCTIBLE.
- **H2 at the superseded mu_K = 0:** the finer ladder meets every spectrum line (2.3 % against 5 %). At P9 the Jeans
  obstruction below stands.
  Clusters keep the reference layout, which is P9's dust.
- **At P0** (superseded, information only), both rows fail as well.
- **G8:**
  - H2 is still NOT DECIDED, with a new obstruction (FBR1 D2). At the adopted P9 the action's own Solar-System
    spectrum is Jeans-unstable at every wavelength above about 1,300 AU (e-fold about 55 Myr). This is the record's
    verified dispersion relation with mu_K = 1e9 per Mpc. It is not a gradient instability: the UV stays positive.
    Only rule 6 keeps the cold component out, which is G0's FAIL seen from the health side.
  - H3 FAILS on the frozen light-cone criterion and PASSES on the one-global-time criterion. Which criterion grades
    the row is the owner's decision: `FBR1_form_b_rows_at_p9/G8C_DECISION_MEMO.md`.
- **G10b and G10d:** unchanged. They need measured mass-to-light ratios and a measured IMF.
- **The wide-binary sector:** an information-only memo with a PROPOSED wording of G2 and G15, for the owner:
  `FBR1_form_b_rows_at_p9/WB_SECTOR_MEMO.md`. Under the proposed G2 wording, form B's G2 would read PASSES on both
  footings, recorded as reworded after the data. The registered label stays UNDECIDED.

**Form B at P9, after FBR1:**

| | P9 (adopted) | P0 (superseded) |
|---|---|---|
| PASSES | G1, G3, G4, G5, G6, G7, G9, G12, G14 (9) | the same gate words. The cosmology rows behind them (BBN, forest, CMB lensing, BAO, f sigma8) FAIL at P0 (STF2) |
| FAILS | G0, G2, G8 (on H3 as frozen), G10, G11 (G11a now graded with rule 6), G13 (6) | the same 6 |
| NOT DECIDED | G15 (the label is UNDECIDED) | G15 |

Form B still does not pass every gate, and the name is not earned. The owner has three decisions open:
1. H3's criterion.
2. The G2 / G15 wording.
3. The DR4CS1 fetch-and-unseal route to a decided label, which is running under its own GO.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. Not theory closed.

## Addendum 2, 2026-12-03 afternoon: the closure batch at P9

An addendum, not a rewrite. The owner relayed: "keep swinging lanes bro we need to find a crafty way to closure" and "we
got a lot of tokens to burn so we need to push". Each lane's criteria were committed alone first. The four agent lanes
were re-run by the session, and their outputs were identical.

| lane | what it asked | word (canonical / alt) |
|---|---|---|
| FBR1 A5 | G8b (H2) at P9, read by the frozen wording | STEP 1 MET / MET. The Jeans branch is not covered by H2's wording and goes to the owner. G8b stays NOT DECIDED |
| FBR1 A4 | scorecard rows 12 and 13 with each region counted once | the adopted words do not move. Row 12's reported late-type comparison: CONSISTENT -> MISSES. Row 13 post hoc: PASSES, now FRAGILE on both |
| ISO1 | G11a with the model conditioned on B21's isolation | FAILS / FAILS. 0.18 dex short at 0.5-1.1 Mpc and 0.27 dex short at 1.3-2.7 Mpc |
| RTG10 | red team of the G10 rows | G10b NOT DECIDED (red team, fragile) / PASSES. G10c FAILS / FAILS. G10d NOT DECIDED / NOT DECIDED (IMF). G10 stays FAILS |
| RTG13 | red team of the outer cluster shear | FAILS / FAILS in every reading |
| JSS1 | one-ingredient extensions of the action for the joint (G0) | 0 of 10 clear the screen (9 fail at the source, 1 at "one length") |

- **Form B at P9: 9 PASSES, 6 FAILS (G0, G2, G8, G10, G11, G13), G15 NOT DECIDED.** No gate word moved, and the name
  is not earned.
- **What is left to the owner** is on one page: `OWNER_DECISIONS_OPEN_2026-12-03.md`. It covers the H3 criterion,
  the Jeans branch, the G2 / G15 wording, the row-12/13 erratum, and whether the red-team words enter the table.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. Not theory closed.
