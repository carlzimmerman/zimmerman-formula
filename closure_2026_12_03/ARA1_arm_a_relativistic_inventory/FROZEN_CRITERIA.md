# ARA1 — FROZEN CRITERIA: an inventory of relativistic completions whose wide-binary limit is Arm A's kernel

> **The Gaia DR4 wide-binary fit carried NO registered label when this file was written.** The registered primary fit
> of 2026-12-02 (statistical error only; DOI 10.5281/zenodo.24760341) has no sigma_sys(b), no seed label, no NSS-off rung,
> no R result and no label on either footing. Nothing in this lane scores any theory against that fit, and nothing in
> it may be read as saying the data favour the framework. kappa = 1/2 FITTED; the share 5.41 FITTED; footings never
> pooled; rule 6 stays ADOPTED; this lane adopts nothing and builds no action.

Written and committed ALONE, before any inventory row is gathered. Nothing below may be changed after the first
inventory row exists; a needed change is a dated departure in `DEPARTURES.md` in this folder, with the reason.

## 0. What this lane is

An INVENTORY, not a theory. It answers one question from the record and the literature: what would a relativistic
theory have to be whose slow-motion, weak-field limit in wide binaries is the registered Arm A kernel, what already
exists, and what each existing candidate has already failed. It writes no action, proposes no new term, runs no new
physics calculation, and re-derives no verdict: every cell is copied from a source and cites it.

Outputs (all in this folder): `FROZEN_CRITERIA.md` (this file), `INVENTORY.md` (table A from the record, table B from
the literature, every cell sourced), `MISSING.md`, the twin outputs, `RESULT.md`, and the machine-readable evidence
files the cross-check reads. The first line block of every output file states that the wide-binary fit carried no
registered label when it was written.

## 1. Arm A's kernel — the reference the wide-binary column tests against

Taken verbatim from the record; this lane does not restate it in its own words beyond this list.

- **Definition.** Amendment 10 of `prep_2026/gaia_dr4_prep/PREREGISTRATION_DR4.md` (filed 2026-08-13; line 900 at the
  pinned commit) and Amendment 11(a) (line 1092): "the full nonlinear AQUAL-EFE solve of the frozen kernel taken as
  modified gravity with no coherence length". One-field AQUAL (the QUMOND fork agrees to 0.005 in the recovered gamma).
- **Kernel function.** nu(y) = 1 / (1 - exp(-sqrt(y))), as coded in `prep_2026/gaia_dr4_prep/aqual_efe_full_solve_2026.py`
  (`def nu`, PART A).
- **a0 per footing.** canonical 9.36e-11 m/s^2, alt 1.13e-10 m/s^2 (`wide_binary_pipeline.py`, A0_CAN / A0_ALT).
- **External field.** g_ext,obs = 1.778e-10 m/s^2 (1.9 a0 canonical), alt convention 2.078e-10 m/s^2 (prereg section 1.1).
- **Registered band.** gamma_v 1.1614-1.1814 canonical, 1.1917-1.2267 alt; no-verdict edge 1.23 (Amendment 10(b), (d)).
- **Known liability, already in the record.** "Arm A's kernel as strict AQUAL-EFE fails the Cassini quadrupole gate by
  4-5x" (Amendment 11(c)); Arm A is untouched by Amendments 12 to 22.

A theory "reduces to Arm A's kernel" in wide binaries when, for a binary of stellar mass at 2-30 kAU embedded in the
Galactic field above, its slow-motion weak-field force law is one-field AQUAL or QUMOND with the nu above (or one the
record or the source shows to give gamma_v inside Arm A's band on each footing), with no coherence length, screening
radius, frequency gate, ownership rule or other mechanism acting at those separations.

## 2. The constraints every candidate is checked against (the columns)

Fixed list. Each candidate (row) gets one cell per column. No column may be added after the first row exists.

| col | constraint | what the cell records |
|---|---|---|
| WB | Wide binaries as Arm A's kernel | Whether the candidate's wide-binary limit is Arm A's kernel (section 1), and the candidate's own wide-binary prediction (gamma_v or force ratio) where the source computes one. This column is about the THEORY'S LIMIT, never about the DR4 data. |
| A0 | The owner's a0 law | Whether a0 = kappa c sqrt(G rho) (rho the dark-energy or critical density per footing; kappa fitted) is built into the candidate, accepted as an input constant, or excluded by it. |
| NP | No dark-matter particle | Whether the candidate, as used to pass its constraints, adds a dark-matter particle or particle species (the record's standing rule; `particle_path_a/` is the one quarantined exception and is listed, not counted). |
| SS | Solar System | PPN parameters (gamma, beta, alpha1, alpha2, alpha3), the Cassini / ephemeris bound on the MOND external-field quadrupole (Q2), and planetary-ephemeris anomalous accelerations. |
| MW | The Milky Way rotation curve as measured on Gaia DR4 (2026-12-02) | Only the record's registered DR4 Milky Way scorers (MWB1, LFL1) on the SB1 self-built curve: `dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/RESULT_MILKY_WAY_2026-12-02.md`. A candidate those scorers did not score is NOT EVALUATED. No new Milky Way scoring is done here. |
| RC | Galaxy rotation curves and the radial acceleration relation | SPARC-class rotation curves, the RAR, the baryonic Tully-Fisher relation. |
| LG | Lensing | Light deflection and galaxy-galaxy or cluster lensing from the same potential as the dynamics (no extra mass), including the weak-lensing RAR. |
| GW | Gravitational-wave speed | GW170817 / GRB 170817A, \|c_T/c - 1\| below about 1e-15, and the Shapiro-delay test of the same event. |
| CL | Clusters | The residual mass discrepancy of galaxy clusters, merging clusters (Bullet-class), as scored in the record (for table A) or published (for table B). |
| CM | CMB-era | The CMB acoustic peaks (third peak), the matter power spectrum and linear growth, as scored in the record (table A) or published (table B). |
| HL | Theoretical health | No ghost, no gradient instability, a well-posed and causal propagation, no caustic singularity of the fields, on the backgrounds the source checks. |

## 3. The words allowed per cell

Every cell starts with exactly one word (or phrase) from the list for its column, then the source. Nothing else may
start a cell.

- **WB:** `REDUCES` (the limit is Arm A's kernel, unscreened) / `REDUCES ONLY BY CHOICE` (the candidate has a free
  function or free constant and Arm A's kernel is one allowed choice, not forced) / `DOES NOT REDUCE` (screened,
  Newtonian, a different kernel, or a different structure at 2-30 kAU; the candidate's own number is given) /
  `NOT EVALUATED` (no source computes or states the limit).
- **A0:** `BUILT IN` (a0 = kappa c sqrt(G rho) follows from the candidate's equations, with kappa fitted or derived) /
  `INPUT ONLY` (a0 is a free constant the candidate accepts at that value) / `EXCLUDED` (the candidate fixes a0
  otherwise or forbids that value) / `NOT EVALUATED`.
- **NP:** `NO PARTICLE` / `PARTICLE` (named) / `NOT EVALUATED`.
- **SS, MW, RC, LG, GW, CL, CM, HL:** `PASSES` / `FAILS` / `NOT DECIDED` / `NOT EVALUATED`.
  - `PASSES`: a source computes the constraint for this candidate and states it is met.
  - `FAILS`: a source computes the constraint for this candidate and states it is violated, and no later source
    within the same candidate (same action, same parameters) restores it. A later rescue by a CHANGED candidate is
    recorded as a separate row or as a note, never as a pass of this row.
  - `NOT DECIDED`: a registered scorer or a source ran and returned a label that is neither (LEVEL, NOT DIAGNOSTIC,
    UNDECIDED, NO VERDICT, contested in print); the verbatim label is quoted.
  - `NOT EVALUATED`: no source in reach computes the constraint for this candidate.
  This word set extends the three words named in the task (PASSES, FAILS, NOT EVALUATED) by one, `NOT DECIDED`,
  because the record's own scorers print labels that are neither, and writing NOT EVALUATED for them would be false.

**Sourcing rule.** Every cell carries its source: for table A a repository path with a line number at the pinned
commit (section 5); for table B a primary reference (authors, year, journal or arXiv id) and the section, equation,
table or figure where the statement is made, plus its read grade (section 4). A cell without a source is not allowed;
where nothing is found the word is `NOT EVALUATED` and the cell says where the lane looked.

**Against-interest rule.** A FAILS is recorded with the same care as a PASSES. No cell is softened because the
candidate is the record's own, and no cell is hardened because the candidate is a rival.

## 4. Table B (literature): what may be cited and how it is graded

- Candidates, at least: AQUAL and RAQUAL (Bekenstein and Milgrom 1984); TeVeS (Bekenstein 2004, with Sanders' earlier
  stratified and biscalar forms named as notes); the Skordis and Zlosnik theory (AeST, 2021); Khronon / preferred-
  foliation MOND (Blanchet and Marsat 2011, and the Sanders 2011 form) with the generalised Einstein-aether MOND forms
  (Zlosnik, Ferreira and Starkman 2007); bimetric MOND (BIMOND, Milgrom 2009). Further published relativistic MOND
  theories found on the way (for example the nonlocal metric theory of Deffayet, Esposito-Farese and Woodard) may be
  added as rows; a theory that adds a dark-matter particle is listed with NP = PARTICLE and is not a candidate for the
  missing statement.
- Theory-independent constraints on Arm A's kernel in the quasi-static limit (the Solar-System quadrupole for the
  RAR-type nu; published wide-binary EFE calculations) are collected as a separate block of table B, because every
  candidate whose quasi-static limit is AQUAL or QUMOND with that nu inherits them.
- **Read grades.** `F` = the statement was located in the paper's full text (section or equation named); `A` = abstract
  only; `S` = secondary (a review or a later paper reporting it). Every table-B cell is PROVISIONAL under the record's
  rule that web look-ups are provisional until read in full by a person (a fetch tool's reading is not a full read).
  A cell resting on grade A or S says so. Nothing is cited from memory.
- Downloads: no file is downloaded for this lane without the owner's yes; arXiv abstract and HTML pages are read
  through the fetch tool. Every subagent runs on Opus.

## 5. What counts as "already in the record" (table A)

- A file tracked by git in this repository at the **pinned commit**, which is the commit this file is committed on top
  of (its parent, named in `INVENTORY.md`), or a Zenodo deposit whose DOI is cited in such a file. Working-tree edits
  not committed at the pinned commit, memory notes outside the repository, handoff files not tracked by git, and
  session transcripts do NOT count; they may be used only to find a tracked file.
- Every table-A cell cites `path:line` at the pinned commit, read with `git show <pinned>:<path>`, so later edits by
  other sessions cannot move it.
- **Precedence.** Where two tracked files disagree, the newer dated verdict governs (STANDING's rule), and both are
  cited in the cell. Retracted or DO-NOT-CITE lines are not used as sources for a PASSES.
- **Coverage of table A.** At least: v3; v3s / form B (with rule 6 and the Pi^6 blend); form A or the bare law as
  modified gravity (the Arm A reading, branch BL); route E and its retired cold sector; the Khronon variants; THE
  COMPLETION and the generalised completion (AeST embedding); the 2026-09-05 action that defines Arm B; and every member
  named in the no-go and joint-closure notes (NOGO1, JCL1 and its doors TDK1, MSE1, KRR1, FLH1, AEK1, OUT1, TCM1, CKC1),
  SLP1 and NEON01. Further actions found by the sweep (section 6) are added as rows; members of one family may share a
  row when every cell is the same, and the row says which members it covers.
- Lanes that are not actions (the kappa-branch notes, the DR4 registry, scorers) are not rows; they may be sources.

## 6. Sweep procedure for table A (fixed before the sweep)

1. Start from the record's own indexes: `STANDING.md` (Revision 13 block and section 4), `neon_push/02_RULED_OUT.md`,
   `neon_push/02a_RULED_OUT_JOINT_LANES_11_19_TO_11_23.md`, `closure_2026_11_28/JCL1_joint_closure_statement/`,
   `closure_2026_11_07/FINAL_THEORY_2026_11_07.md`, the DR4 registry map and the DR4 wide-binary inventory.
2. Then search tracked files for: `action`, `Lagrangian`, `field equation`, `THE_ACTION`, `THE_COMPLETION`, `PAPER68`,
   `PAPER72`, `v3s`, `form B`, `form A`, `route E`, `Khronon`, `khronon`, `AeST`, `TeVeS`, `bimetric`, `BIMOND`,
   `NOGO1`, `JCL1`, `rule 6`, `SLP1`, `NEON01`, `Cassini`, `GW170817`, `c_T`.
3. For every action found: its wide-binary prediction and every pass or fail line on the columns of section 2, with
   `path:line`.
4. Subagents may run the sweep (on Opus); every cell they return is re-read by this lane at the cited line before it
   enters `INVENTORY.md`. A cell that cannot be confirmed at its line is `NOT EVALUATED` with the reason.

## 7. MISSING.md and RESULT.md

- `MISSING.md` states which column or structural requirement (WB with REDUCES, A0 with BUILT IN or INPUT ONLY, NP with
  NO PARTICLE, and SS, LG, GW, CL, CM, HL) no row of table A or B meets together, and quotes from the record what the
  screen in form B (and the coherence length of Arm B) was introduced to satisfy.
- `RESULT.md`'s first paragraph says plainly one of three things: a relativistic completion consistent with Arm A's
  kernel already exists in the record; exists in the literature; or exists in neither. "Consistent" means: a row whose
  WB cell is REDUCES or REDUCES ONLY BY CHOICE and none of whose SS, LG, GW, CL, CM or HL cells is FAILS. A row with
  NOT EVALUATED cells is reported as "not shown inconsistent", never as consistent.
- Neither file may say the DR4 data favour any theory, nor read the unlabelled fit as a pass or fail of any row.

## 8. Twins (planted errors)

- One wrong cell is planted in a scratch copy of table A and one in a scratch copy of table B (the scratch copies live
  in this lane's `twins/` folder, never in `INVENTORY.md`).
- The cross-check script `ara1_check.py` must catch each: for table A by re-reading every cited `path:line` at the
  pinned commit and the evidence token recorded for the cell, and by matching each cell's leading word with the
  evidence file; for table B by matching each cell's leading word and reference with the look-up record.
- Done only if the clean tables pass the check and each twin fails it with the planted cell named. Outputs are
  committed as `twins/*.out`.

## 9. Standing rules carried

No home paths, personal names or e-mail addresses in any file of this lane. Commit with explicit paths only. Never
rewrite history. Never touch `project_apeiron`. Never run `dr4_release_day.sh` and never write into
`dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/`. No dark-matter particle is proposed.
