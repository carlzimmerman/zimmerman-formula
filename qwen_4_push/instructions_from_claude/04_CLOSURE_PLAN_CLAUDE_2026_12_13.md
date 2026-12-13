# 04 · Claude's closure plan (2026-12-13)

Read after `01_OPEN_QUESTIONS.md` sections E and F, `HANDOFF_2026_12_13.md`, `VICTORY_CASE_2026_12_13.md` and
`neon_suggestions/08` and `09`. Standing rules unchanged: freeze criteria first and commit them alone; adopt
nothing; change no gate word; footings never pooled; kappa = 1/2, 5.41 and L* FITTED; standard axioms, 0 sorry,
non-zero witness for every hypothesis class, twins that fail on content.

## 0. What "closed" means (so the work can end)

Closure is not 17/17. It is every row carrying a final word that a checker script can verify:

- every DRV1 spine step: PROVED, POSTULATE or FITTED (no OPEN);
- every master-certificate premise: a fitted constant, a named postulate, or discharged;
- every gate: PASS, FAIL-PROVED (no member of a stated class can pass), or WAITS (the data release named).

Lane **QW7_CLOSURE_LEDGER** (do this first, it is cheap): one table of the 17 gates, the spine steps and the
master certificate's 9 premises, each row with its word, the lane and commit that carries it, and the number. A
checker script must confirm every cited commit exists, every number appears in that commit's capture, and no row
says OPEN without naming the one step that is missing. The ledger is the closure deliverable; every lane below
moves one of its rows.

## 1. Red-team Neon 09 "Action B" before any lane is spent on it

Action B (a condensate with a critical velocity v_c in [250, 380] km/s: superfluid in galaxies, a normal fluid of
quasiparticles in clusters) is the superfluid-dark-matter picture of Berezhiani and Khoury (2015) applied to the
cold dark energy. Four checks against the record, each a cheap kill test to freeze and run before any build:

1. **The velocity switch has already failed once.** STV1 (origin e09eac0d2b) found a velocity-keyed stiffness
   FAILS SPARC, the KiDS hosts and the groups for EVERY antitone switch. Run f_norm(v_vir / v_c) =
   min(1, (v/v_c)^3) through STV1's own harness and rows first. If it fails there, Action B stops.
2. **Free collapse overshoots.** RCM1 (origin 274e6a7e0a) found cold mass retained by infall gives
   F_c 1.25-1.57 (Newton reading) against about 0.05-0.1 needed. f_norm -> 1 in clusters is that free collapse;
   compute F_c with RCM1's harness before claiming f_need = 1.84/2.03 is supplied.
3. **Ontology (G7).** A thermal gas of quasiparticles that falls freely and stays collisionless behaves, for
   every gate, as a dark-matter component. Carl's 11-30 lift of the no-particle rule covers Path A only. Report
   the reading beside the result; do not re-word G7.
4. **"S2b certified on R^3" is overstated.** QW6_S2B_R3 proves `exists_unique_R3` modulo {TightOn,
   ExhaustionLimitInClass}, with DeepMONDDecay open (01 section F item 1 is the route to finish it).

## 2. VICTORY_CASE needs a sentence-vs-Lean pass before it is quoted

The published notes needed corrections for exactly this reason (PNF1, origin 1659c42a33: 46 entries, 19 gaps).
Run two independent readers, every sentence against the Lean name or capture that carries it. Already visible:

- "One free number" sits beside three FITTED numbers (kappa, 5.41, L*); the master certificate prints 3 fitted
  parameters and 6 assumed propositions. State the count the certificate states.
- "The galactic law is a consequence of the frozen action (Lean 12/12)": SRA1 (origin 651ce30a66) found the
  static density's leading part gives the law with a bounded NON-ZERO remainder, and the metric and clock
  equations at P != 0 still cited. Quote the scope the Lean theorem has.
- The SPARC line: QW7_RAR_EVIDENCE shows 0.0563/0.0558 is the exact-field estimator and is slightly worse than
  the algebraic law under the record's own QX8 convention (0.0541/0.0537); SPARC does not pick the footing.
  Say both.

## 3. Closure lanes in order (each moves a ledger row)

1. **QW7_CLOSURE_LEDGER** (section 0).
2. **S2b relative energy** (01 F1): discharge TightOn, ExhaustionLimitInClass and DeepMONDDecay together by
   minimising E[u] - E[u_M] against the same-mass spherical solution. Moves S2b to PROVED.
3. **Certificate premises one at a time** (01 F2): start with the carrier Volterra existence (contraction on
   C([0,T]), `ContractingWith.fixedPoint`); then hC1Slice, hSymmetriser, hStationary. Each is a new master
   version with one premise fewer.
4. **Proved no-gos for G10c and G2** (01 F3): no monotone nu in SPARC's frozen RAR band passes either gate, on
   either footing. Moves FAIL to FAIL-PROVED, which is a closed row.
5. **G11a critical reach vs horizon**: the only lane QW6_GATE_SCOPE left open. Freeze it; whatever it says,
   the row closes (PASS, FAIL-PROVED, or the reading named as Carl's decision).
6. **G16 shape statistic** (01 F4) and **G15**: freeze a statistic the flattened twin must fail, then grade; or
   write WAITS with the data release named.
7. **a0(z)** (01 F6): write WAITS (non-linear high-z rotation curves).
8. **Action B** only if section 1's kill tests 1 and 2 both survive.

## 4. From the click engine (QW_MONKEY_LAB/click)

After ~130 000 generations: no formula passes on both footings. Qwen's own best crossings keep landing on one
shape from different cards: extra mass only where the well is deep and compact (high lyN, small r/r_ta), which is
MMR1's "shortfall in the centres of massive systems". It is a lead, not a result; it becomes a frozen lane only if
a both-footings click appears. Formulas built on min(lz1, c) or log(log(lz1)) are family separators (SPARC at
z = 0 against everything else), never physics.

Adopts nothing; changes no gate word.

## 5. Two uses of QW5_QCD_DE_JOIN (added 2026-12-13)

QW5_QCD_DE_JOIN (criteria 5f9dc38863) found the QCD-vacuum dark energy of arXiv:2606.20036 needs
c_H = 0.021167 (canonical) / 0.025580 (alt) to give a0(0), against the paper's stated top 0.02. Its z = 3
FAIL is theory against theory (the record's CPL-based a0(z)), not data; the paper's 68 % box holds a passing
background. So no data no-go. Two rows for the closure ledger:

1. **Conditional footing theorem (Lean, small).** State and prove: if rho_DE is the paper's
   3 Hbar H beta/(8 pi G) with c_H <= 0.02 and kappa = 1/2, then a0(0) <= (value) < 1.1312e-10 (the alt footing
   is excluded) and the canonical footing is missed by a factor sqrt(0.021167/0.02) only. Every constant from the
   lane's capture; the hypothesis class with a non-zero witness; twins (c_H bound 0.03, kappa 0.6) that must fail
   the exclusion. The row's word is CONDITIONAL; it is the record's first footing separator (SPARC does not
   separate them, QW7_RAR_EVIDENCE). Do not cite it as a measurement of the footing.
2. **a0(z) WAITS row with two templates.** Record both a0(z)/a0(0) curves, the paper's central fit and the
   record's CPL-based curve, at z = 0, 1, 2, 3, 4 on both footings, and the redshift where they first differ by
   more than 10 %. The row's word is WAITS (non-linear rotation curves at z >= 3 would pick between them). No new
   data search (the high-z search is done).

Adopts nothing; changes no gate word.
