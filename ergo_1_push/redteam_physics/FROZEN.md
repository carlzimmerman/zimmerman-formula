# redteam_physics — frozen audit criteria

2026-12-30. Written **before** any check in this lane was run. The audit is desk-only:
no data are read, no parameter is fitted, nothing is recomputed from a wave-1 result.
Inputs are the record files named below and the ERGO1 certificate as it stands in
`ergo_1_push/`. Footings canonical / alt are computed separately and never pooled.

## Inputs (only these)

1. `ergo_1_push/FIRST_PRINCIPLES.md`, `README.md`, `FALSIFIERS.md`, `premises.json`,
   `lean/GravityFirstPrinciples.lean`, `lean/build.py`, `audit_premises.py`.
2. `closure_2026_12_24/FTC2_the_whole_theory/THE_WHOLE_THEORY.md` (the action on record).
3. `closure_2026_12_28/HFA1_a_smooth_action_with_a_helper_field/` (smooth action, prices).
4. `hy_41_flash_push/waves/w1_d04/RESULT.md` (even clock does not reach HFA1's prices).
5. Prior-art statements that are already on the record and do not belong to wave 1:
   `closure_2026_12_25/NCC1_what_the_law_of_galaxies_takes/RESULT.md`,
   `closure_2026_12_26/WPW1_why_the_push_matches_the_weight/RESULT.md`,
   `closure_2026_12_26/TID3_does_the_outside_pull_stretch_star_clusters/FROZEN_CRITERIA.md`,
   `qwen_4_push/AGENTS_2026_12_12/QW7D_G16_SHAPE/FROZEN_CRITERIA.md`,
   `prep_2026/equation_book/VERIFY.md`.

No other wave-1 result is opened. `lean/CeilingGeneral.lean` and `lean/ShellLensing.lean`
are in the tree but are **not** in `build.py`'s 33-theorem capture list (`build.py:26-40`)
and were written after the frozen run; they are cited as tree statements, not as captured
certificate.

## The questions, fixed in advance

* **C1 — are P1–P4 genuinely independent?** Independence is granted only if, for each
  premise, (a) it can be stated without the objects of the others, and (b) no premise
  entails another. A premise that is a property of another premise's root fails (a).
  A premise that is a reparametrisation of a number already on record fails (b) in
  substance. Verdict symbols: `INDEPENDENT`, `FORMULATION-DEPENDENT`, `RESTATEMENT`,
  `ENTAILED`. Kill line: any `depends_on: []` edge in `premises.json` that is in fact a
  type-level dependence, or any claim of "mutual independence" with no Lean theorem of it.
* **C2 — does P1/P2 match the record's static sector?** Compare term by term with the
  constitutive function `W` on record (`FTC2:51-58`): threshold `D0 = 0.0741 H(z)/H0`,
  `eps = 0.003`, and the branch behaviour at and below `D0`. Verdict `MATCH` only if
  (i) `D0` and `eps` are both reproduced or explicitly quotiented, (ii) the minimiser
  exists for every `g_N >= 0` as in P1, and (iii) the strict ceiling of P2 holds for all
  `g_N` at the record's parameters. Any exact numeric mismatch kills `MATCH`.
* **C3 — covariant embedding vs HFA1 / even clock?** Ask whether any action in the
  repository's class gives the b=1 static law with a stable minimum and a subluminal
  cone. Verdict `EMBEDDABLE` only if an action other than the record's own
  non-propagating push is exhibited that meets P1–P3 at rest with none of HFA1's listed
  prices; else `ONLY-CONSTRAINT-PREFERRED-FRAME` if the record's push is the only route;
  else `NO-COVARIANT-EMBEDDING`. Kill line: a repo action meeting P1–P3 without one of
  HFA1 prices 1, 3, 4 or 5 (HFA1:29-33) — none is expected in the tree.
* **C4 — can the b != 1 members live in any recorded action?** Compute the constitutive
  function `E_b` implied by P1 for general b and compare with the record's `E`. Verdict
  `HOSTED` only if they agree for some b != 1.
* **C5 — prior art.** A novelty verdict is `ESTABLISHED` only if the b=1 law, the cubic
  free energy, the family structure and the ceiling selection are all absent from the
  repository's own prior-art notes and from standard MOND. Otherwise
  `NOVELTY-NOT-ESTABLISHED`, with the matched items listed.
* **C6 — claims that must stay excluded.** Every ERGO1 claim whose derivation uses an
  input outside P1–P4, or which contradicts a recorded number, is entered as `EXCLUDED`
  with the file:line that decides it; claims fully inside the certificate are `IN-SCOPE`.
* **C7 — missing theorems / observables.** A ranked list, each item with: what it would
  settle, what on record currently stands against it, and whether it is a theorem or an
  observable. Ranked by leverage = (number of ERGO1 or record claims it gates) / (known
  route length). No new physics claim is made by this lane.

## Rules

1. Verdicts are by the letter of these criteria; a surprise number wins over the prior
   expectation and is recorded as a departure.
2. No post-hoc rescue: if C2/C3/C4 fail, the failing wording is named, not repaired here.
3. This lane writes only inside `ergo_1_push/redteam_physics/`. It does not edit the
   certificate, does not commit, and does not move any gate word.
4. Every number in `results.json` is produced by `redteam_physics.py` and printed there.
