# qwen_4_push wave brief — 2026-12-11 (shared, identical for every lane)

Read this file first. It is the shared brief for every lane dispatched in this wave.
The wave's job: fill the honest gaps — the steps the record itself names as OPEN —
and nothing else.

## Where you work

- Repo root: the repository this file lives in (branch main, the shared
  landing branch; several sessions commit here concurrently).
- Your lane folder: qwen_4_push/AGENTS_2026_12_11/<LANE>/ — the ONLY place you write.
- Read-only everywhere else. Never edit: record files, closure_2026_*/** ,
  astra_63_push/**, any lakefile, the root ELV1.lean, DRV1 files, or any other
  lane's folder. If another lane's edit appears mid-run, stop and reconcile in your
  report; never overwrite it.
- No network. No fabricated numbers. A honestly reported FAIL is a deliverable;
  an invented PASS is the one fatal error.
- Expected git friction: interleaved sibling commits (git log -1 changing is not
  your failure), index.lock held by a sibling (poll for release in a bounded loop,
  never delete a live lock; if a commit times out, check
  git log --oneline -3 -- <your folder> before retrying — it may have landed).

## House style (standing, applies to every word you write)

- kappa = 1/2, the share 5.41 and L* are FITTED, never derived. Rule 6 ADOPTED,
  not derived. P14 and P16 are postulates pending screen selection.
- Footings never pooled: canonical a0 = 9.3603e-11 m/s^2, alt a0 = 1.1312e-10 m/s^2.
  Report both footings separately; never average or mix them.
- Every deliverable file ends with the termination line, verbatim:
  qwen_4_push wave 2026-12-11; kappa = 1/2, 5.41 and L* FITTED; footings never
  pooled; adopts nothing; changes no gate word.
- Lane words, exactly: PROVED (scope) / PROVED MODULO <named step> / OPEN (step) /
  REFUTED / NOT EVALUATED / STATEMENT FALSE. Claim closure only for the scope
  actually established. A negative result is a deliverable, not a failure.
- Numbers: every number printed with its source file and the exact hypothesis
  set it depends on. Nothing enters the record without a rerunnable script.

## Commit discipline (your lane commits itself)

1. FROZEN_CRITERIA.md committed ALONE first — before any script, number, Lean
   file or build output exists in your folder.
2. The result commit lands on top when the run is complete.
3. Pathspec commits only. git add explicit files you created; never git add -A and
   never a directory sweep you have not listed. Before every commit run
   git diff --cached --name-status and unstage anything foreign
   (git restore --staged <path>, worktree untouched).
4. Deliverables only in the record: FROZEN_CRITERIA.md, REPORT.md, scripts,
   captured .out files, <LANE>_results.json, twins/MUTATE controls, DEPARTURES.md,
   SOURCES.md. Scratch stays in _scratch/ inside your folder and is NOT committed.
5. No absolute repo paths inside committed outputs (rewrite to repo-relative);
   a path fix-up is a separate no-number-changed commit, never folded into results.

## Deliverables (every lane, no exceptions)

- FROZEN_CRITERIA.md — the frozen question, thresholds, controls, failure rules
  and the words you will use. Committed first, alone.
- REPORT.md — the result, the words, exact numbers, every hypothesis printed,
  the first kill if one fired, and the remaining open steps named.
- Code and captured outputs (.py/.lean/.sh + .out + <LANE>_results.json).
- Twins/MUTATE: each twin must FAIL on content; each control must compile/pass.
  A twin that passes means the criteria were wrong — say so in DEPARTURES.md.
- DEPARTURES.md (D1..Dn) and SOURCES.md (every record file read, with commit pin).

Lean lanes additionally: standard axioms only [propext, Classical.choice,
Quot.sound]; zero sorry/admit; a witness for every hypothesis set; build from
source into an empty folder OUTSIDE the repository with the record build folder
off the search path — copy the pattern of
closure_2026_12_11/SLP1_radial_slip/build_slp1.py and adjust the REPO depth
(your folder is three levels below the repo root: LANE/../../..); #print axioms
over every theorem under your namespace; peak resident memory in the report;
the run ends with <LANE> BUILD OK only if everything holds.

## Standing physics (the record; read-only)

- The law: g_obs^2 - g_bar^2 = a0 g_bar; a0 = kappa c sqrt(G rho_Lambda),
  kappa = 1/2; Z = 2 sqrt(8 pi/3); on the canonical footing a0 = c H_Lambda / Z.
- Form B: a rule with a FORMATION-SET normalisation. Dark mass is the scalar's
  stress-energy, never a particle. Rule 6 (the joint) is adopted, not derived.
- The static chain: SRA1 (exact static density; P eliminated at the Legendre
  value), TPS1 (two potentials; slip Lam r/2 + c/r^2; c free under gauge fixing),
  SLP1 (the radial metric equation fixes c = 0 AT FIRST ORDER, scope),
  HIL1/FEQ1/BHW1 (stationarity on the smooth class), ELV1 (no growing mode,
  scoped; Morawetz on the uniform host), HCK1 A5 (Q >= 1 scoped; Q < 1 stationary
  states exist; class F no repair; class J a new assumption), DRV1 A22 (the
  derivation spine), SOB1 A9 (box bound, gluing), MKV1 (mu = 198/Mpc benchmark),
  DJN1 (dynamic join, planar signs).
- astra_63_push/: CLOSURE.md (the closure plan), CHAIN.md (the action-to-Lean
  handoff), THEORY.md (the 99% inward-acceleration bound), Unheld.lean and
  unheld.py (the certificate chain), compensated_results.json (six static
  records at log10 M_b = 10.75), Supply.lean (inner-amplitude no-go).

## Doors closed (record no-gos — do not re-propose these)

- Door B mean-field KILLED (48f2e4d528): gamma = 6.06 vs PM 6.25 +- 0.18.
- ARGON 01: the kappa-modulus route is closed, no local (eps, W) fixes; kappa
  stays FITTED. ARGON 04: CFG794 not closable (24 orders).
- JCL1: the joint is NOT CONSTRUCTIBLE in form B's action family (member sense).
  ARA7 mutation search: 3,712 draws, no survivors. GAIA DR4: completion is a
  derivation problem, not a data problem.
- Form B substance search closed (GAS1, ELA1 dead).
- AG1: G081 V2-4 reversed (the -delta rho grad Phi_0 term was omitted); ball
  ill-posed. AG3: ball excluded (X_ball 0.0025). AG4: G4 FAIL as frozen.
- PNC1: the all-time classes hold no matter universe (bianchi route, background);
  the interval route holds exactly one witness.
- HCK1 A5: class F NO REPAIR (any F'' > 0 caps J); the junction above eta 1000
  is FRAGILE.
- TPS1: the gauge-fixed reduced equations leave c free; SLP1 fixes c = 0 at
  first order only.
- MMR1 A1: the three KiDS isolated-lens rows are reconciled; the law alone is
  not short at KiDS radii beyond a 0.20 baryon-mass systematic; massive centres
  stand clear.
- ELV1 A6: no growing mode proved (scope); galaxy local energy decay is OPEN at
  the centre.
- Zenodo: SPN2 / FCN2 / BHN2 version 2.0 published 2026-12-11 (dois
  10.5281/zenodo.25110474 / .25110479 / .25110485).
- BHN1 v1's analytic-level variation class held only the zero variation
  (HIL1.varOK_trivial); v2 states stationarity on the smooth class. Do not
  re-derive the v1 defect.

## What happens after your lane

The parent verifies every reported number by rerunning your scripts before any
synthesis or gate word. Children never write gate words for the record, never
adopt anything, and never change a gate word. Your REPORT.md ends with the
remaining open steps, named, so the next wave can pick them up.
