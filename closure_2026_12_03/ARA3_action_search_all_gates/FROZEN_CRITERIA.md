# ARA3 — FROZEN CRITERIA: a calibrated search for an action that keeps Arm A's wide-binary boost and passes every gate

> **The Gaia DR4 wide-binary fit carried NO registered label when this was written.** Nothing here reads it as a pass or
> a fail. kappa = 1/2 FITTED; footings never pooled; rule 6 stays ADOPTED; form B stays the form the record closes on;
> this lane adopts nothing.

Owner decisions 2026-12-02l (6d275b778c) and 2026-12-02m (7e7ce5a544). Inputs: ARA1 (704b42a377), ARA2 (354225bc75,
9f867039c8). Committed ALONE before any family is computed. A later change is a dated line in `DEPARTURES.md`; adding
a family is allowed before its first gate is computed, by a dated line in `FAMILIES.md` with its brief.

## 1. The question

ARA2's action gives Arm A's kernel exactly and fails the Solar-System quadrupole S3 (6.13x / 6.89x Park). Its static
limit fixes both numbers: the quadrupole is made by the anisotropic phantom density at 0.3-3 r_M around the Sun, the
same region and field strength where wide binaries get their boost, in the same Galactic field. The search asks whether
any action breaks that lock: wide-binary boost kept, Solar System passed. It also asks whether such an action passes
every other gate.

## 2. Families (grammar; each draw is a concrete action or field equation reducible to its limits, never a label)

| id | family | what can vary | the record's expectation, to be checked, not assumed |
|---|---|---|---|
| K | kernel shape only (one field, AQUAL/QUMOND) | nu family members (nu_RAR, mu_n, beta-QUMOND, simple, standard, exponential), a0 per footing | sharp kernels pass S3 and lose the boost; soft ones keep the boost and fail S3 |
| S | fixed screening length (v3s-type stiffness, Lstar; filtered QUMOND xi) | the length | passes S3; wide binaries Newtonian |
| E | second field screened by distance around each mass (cubic Galileon / Vainshtein, r_V ~ M^(1/3); k-mouflage keyed on the field gradient; kinetic coefficient keyed on the Newtonian field, r_s ~ M^(1/2)) | screening scale, exponent, coupling | Saturn's tidal coefficient suppressed inside r_s; outer globular clusters may decide |
| A | isotropic external-field response (the external field enters the internal problem as a scalar) | composition rule of internal and external field | Q2 = 0 by symmetry; the wide-binary boost and the existence of a local covariant action decide |
| B | modified inertia (anomaly set by the test body's own motion) | the record's MI kernels | lensing (21 sigma in the record) and the absence of a local covariant action decide |
| F | AeST / TeVeS-type two-field limit (Phi = Phi_N + phi, phi with its own AQUAL function) carrying nu_RAR | the scalar's kinetic function | whether a single-valued, elliptic kinetic function exists for nu_RAR; then Q2 and the boost |
| N | khronon with a non-stationary response (systems at rest vs orbiting vs moving through the clock frame; Flanagan 2023, Blanchet & Skordis 2024) | static kernel, khronon couplings | whether an orbiting binary's boost differs from the static law while the Sun's static field does not |

## 3. All gates (the definition the name requires), in the fixed order they are applied

A family dies at the first FAILS. A row reading NOT EVALUATED is not a pass. "All gates passed" means every row below
reads PASSES on both footings.

| order | gate | PASSES iff |
|---|---|---|
| G0 | one covariant, local action written down | the action is written and its static weak-field limit is derived, not assumed |
| G1 | S3 Solar-System quadrupole | \|Q2\| <= 5.2e-27 s^-2 (Park 2026, two sigma) on both footings at g_ext = 1.778e-10 m/s^2, computed for the family's own field equations (the new solver of ARA2 extended as needed), with an independent second calculation |
| G2 | b' wide binaries | gamma_v through the frozen estimator (or a stated mapping validated against Amendment 10's band for Arm A itself) inside Arm A's registered band (1.1614-1.1814 canonical, 1.1917-1.2267 alt). The registered r_b shape is compared POST HOC and printed, never gated |
| G3 | (a) GR at high acceleration: PPN gamma, beta (S1) and planetary anomalous acceleration (S2) | as ARA2 rows S1, S2 |
| G4 | (c) tensor speed | c_T = c within the GW170817 window, derived |
| G5 | (d) lensing structure (L1) | light and matter see one potential, derived |
| G6 | outer globular clusters | the record's row (`doors_push_2026_10_22/D10_native_Lstar/`) recomputed for the family's law, with the record's EFE treatment; the literature status is quoted beside |
| G7 | (e) no dark-matter particle | no particle species |
| G8 | health H1, H2, H3 | as ARA2 rows H1-H3 |
| G9 | preferred-frame PPN alpha1, alpha2 (S4) | computed for the family's action, within published bounds |
| G10 | rotation curves and the RAR (R) | the record's own grader for the family's static law, both footings |
| G11 | galaxy-galaxy lensing data (L2) | the record's KiDS grader for the family's law |
| G12 | the Gaia DR4 Milky Way curve (M) | the registered scorers' rules (MWB1 rows, LFL1) applied to the family's curve, POST HOC and labelled so; PASSES iff no row reads EXCLUDED and LFL1 does not prefer the rival |
| G13 | clusters (C) | X-COP and Bullet-class rows of the record, for the family's law and content |
| G14 | CMB era (B) | the record's CMB rows for the family's content |
| G15 | the registered Gaia DR4 wide-binary label (W) | when it exists: the law-first reading's registered words on each footing are those of survival for Arm A ("bare law survives this test"); until it exists, NOT EVALUATED |

## 4. Calibration (before any family's verdict is accepted)

The gate code, applied by the same scripts, must give these results, on both footings:
- ARA2's action (Arm A's kernel) dies at G1.
- Form B / v3s passes G1 and fails G2, reading Newtonian.
- The sharp kernel mu_10 passes G1 and fails G2.
- TeVeS dies at G4.
- Modified inertia dies at G5 or at the record's lensing row.

A gate that does not reproduce these is fixed and re-calibrated before use, and the fix is logged.

## 5. Deduplication

Before a family is computed, the lane names the record's dead classes it overlaps: ARA1 table A, CT2's list of screens
(`complete_theory_2026_11_04/CT2_local_gravity/CT2_REPORT.md` step 1) and the JCL1 doors. A draw equal to a dead class
in its static limit and its content is not re-searched; its record verdict is quoted. A syntactic difference is not a
new class. Shapes are checked per bin, never one amplitude alone (the NED2 lesson).

## 6. Survivors, audit, name, publishing

- A family passing G0-G2 is SURVIVOR PENDING AUDIT. It is never called a find until a separate audit recomputes each of
  its gates by another route and a planted twin bites.
- The name of decision 2026-12-02m is used only if one action passes G0-G15 and its Lean certificate compiles while its
  twin fails. Then the easy-to-read paper is built, audited and deposited as a new Zenodo record under the rules of
  2026-12-02l and 2026-12-02m.
- If every family dies at a named gate, the lane writes the no-go: which gate killed which family, with the
  calculations. It stops without publishing under the name, and leaves a no-go note's deposit to the owner.

## 7. Working rules

- Opus subagents run in parallel, one per family or per independent gate, each writing only into its own subfolder of
  this lane. They commit nothing. Every number a subagent reports is re-run or re-derived by this lane before it enters
  a gate table; a report is a claim.
- CPU: until 21:30 UTC heavy jobs use at most 4 cores at nice 10 (the release-day session is running large fits); after
  that at most 8 cores at nice 10.
- Gaia DR4 numbers are quoted from their files with hashes. Each comparison is marked REGISTERED BEFORE THE DATA or POST
  HOC. The pipeline's printed parallel / perpendicular split mixes two angle frames (lead lane DR4AN1, origin
  bc781073b3) and is not used as a gate or as a direction effect.
- Never read, cite or build on `qwen_claude_field_theory/papers_2026/LCDM_FRIED_CHICKEN/` or `REDTEAM_LCDM_PRIEST/`.
  No home paths, personal names or e-mail addresses in files. Commit with explicit paths. Stay out of
  `closure_2026_12_02/` and the release folder (reading committed files there is allowed).
- A caveat carried from ARA2: its static limit was derived for systems at rest in the clock's frame. The Sun and the
  wide binaries move through the cosmic frame, and binaries are non-stationary. Family N tests what that changes.
