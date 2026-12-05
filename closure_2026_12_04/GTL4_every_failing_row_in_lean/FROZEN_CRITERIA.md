# GTL4 FROZEN CRITERIA: every FAILS and NOT DECIDED row of form B's gate table, in Lean

Committed ALONE, before any script, fact file, Lean file or number of this lane.

> kappa = 1/2 and 5.41 FITTED. Footings never pooled (canonical a0 = 9.36e-11, alt 1.13e-10 m/s^2). Rule 6 and P9
> stay ADOPTED. Cold dark energy is a gravitating field component, never a particle. This lane changes no gate word,
> relabels nothing and adopts nothing. A lemma may be proved in Lean; the theory is never said to be derived or closed.

## 0. The owner's instruction (2026-12-05 UTC), verbatim

"i need all my passes certified in lean please.. and failures too"

This lane takes the failures and the NOT DECIDED rows. GTL3 (`closure_2026_12_04/GTL3_every_passing_row_in_lean/`)
takes the PASSES rows and the revised G8 rows; H2N4 takes the operator inequality behind G8b. Neither is duplicated
here. A failure is certified as hard as a pass.

## 1. The pin

Every source is read at origin/main **21f11e37cc** (`git show 21f11e37cc:<path>`), with the file's sha256 at that
commit recorded beside each fact. Existing Lean files are compiled from the working tree only if their bytes equal
the pinned commit's.

## 2. The rows (each on canonical and on alt separately; 15 rows x 2 footings = 30 ledger lines)

| row | word in the frozen table | where the lane looks for the frozen line |
|---|---|---|
| G0b | FAILS | ARA3 G0 line; JCL1 (NOT CONSTRUCTIBLE); FBR1 AMENDMENT A3 and `G0B_AT_P9.md` (FAILS AT P9 TOO); JCL1.lean, NOGO1.lean |
| G8c, criterion A | FAILS (printed beside the adopted criterion-B word, owner decision 2026-12-04) | AC18's frozen criterion A and its A3 line; ARA2 H3; SV2 (NO REPAIR IN CLASS) with SV2_causality.lean, SV2_repair.lean |
| G10c | FAILS | QX4 / SV4 frozen RESCUED line; HIW1 / CDT1 frozen lines for the HUDs; Malin 1 "no mechanism" |
| G11b | NOT DECIDED | the known answers behind NO POWER (KO2 KA-3b, RGK1 / ONE1 KA-N); TABLE.md's word map |
| G13b | NOT DECIDED | RB1's frozen ceiling and floor; scorecard rows 14-16 |
| G13c | NOT DECIDED | RB1 gate 4 (the Bullet) line and its stripping tag; scorecard row 19 |
| G13d | NOT DECIDED | GO2's frozen NOT EVALUABLE lines; scorecard rows 17, 18 |
| R25 | FAILS | WLJ1 / WLJ2 gate rule (P4 p lines, KL1 g lines) |
| R21 | FAILS on alt only | FRZ1's matter-level line on XJ1's Ec3 number (canonical PASSES is GTL3's) |
| R36 | FAILS | RB2's LOW and reach lines on the per-object uncertainties |
| RKZ | FAILS | the frozen line of the K_z row upstream (P4 / V3SF) |
| G2, G10b (canonical), G10d, G11a, G13a, G15, gate words of G0, G10, G11, G13 | already certified by GTL1 | listed with theorem, file, twin, margin; not redone |

(GTL1's list as named by the lead also includes G10a and G11c; both read PASSES and are GTL3's. After the owner's
decision of 2026-12-04 the gate word of G8 is GTL3's.)

R21 canonical reads PASSES and is not graded here.

## 3. The words (one per row per footing)

- **CERTIFIED**: a Lean theorem that the quoted numbers miss (or cannot decide against) the quoted frozen line, with a
  twin that fails to compile.
- **CERTIFIED UNDER STATED HYPOTHESES**: as CERTIFIED, with every hypothesis that is not arithmetic listed, and for
  each whether the record tests it.
- **CITED**: existing Lean recompiled unchanged (bytes equal to the pin), its twin fails, and the ledger states exactly
  what the theorem says and does not say about the row.
- **BLOCKED: NEEDS A FROZEN LINE**: the record froze no line the word can be checked against. The smallest line that
  would make the row certifiable is written, labelled PROPOSED, and its conditional theorem compiled in a separate
  `GTL4_PROPOSED.lean`, never counted as a certificate. The owner adopts or declines by his own dated decision.
- **BLOCKED: NOT A MATHEMATICAL STATEMENT**: the kind of statement and the evidence the record holds are named.
- **MISMATCH** (reported at the top of RESULT.md, whichever way it cuts; nothing is changed): a row whose quoted numbers
  do not give its quoted word under its quoted line.

A row may carry more than one piece (for example CITED logic plus a CERTIFIED arithmetic step); its ledger word is the
weakest of its pieces in the order CERTIFIED > CERTIFIED UNDER STATED HYPOTHESES > CITED > BLOCKED.

## 4. What counts as a certificate

1. Every number in a theorem is an exact rational (in Q) or an exact real expression, tagged in the Lean source with
   its fact id; the fact file holds `path:line`, a verbatim excerpt of at most 20 words, and the sha256 at the pin.
2. The frozen line is quoted the same way, from a criteria file, a frozen known-answer list or the code a criteria
   file names. A line found only in a result file is used only if the result file states it as the frozen line, and
   the ledger says so.
3. Each certificate has a twin in `GTL4_MUTATE.lean`: the same statement with one planted change (a literal moved
   across the line, or the inequality reversed) that must fail to compile, with the compiler error inside the twin.
4. The main file compiles with exit 0, no `sorry`, no new `axiom`; `#print axioms` for each main theorem shows at most
   propext, Classical.choice, Quot.sound.
5. Compile outputs start with the sha256 of the file compiled.
6. An audit (`gtl4_audit.py`) re-reads every fact at the pin, checks every tagged literal against its fact and every
   twin's planted change, and is itself run on a planted-error copy that must fail.

## 5. Mechanics and limits

- Compile from `fable_independent_2026/lean_2026` with `lake env lean ../../closure_2026_12_04/GTL4_every_failing_row_in_lean/<file>.lean`,
  one process at a time, nice; never edit, update or clean the Lean project. Check `vm.swapusage` before each compile
  (wait while used is above 3,000 M).
- Light compute only; no network, no data fetch. Commits with explicit paths, inside this folder only.
- A certificate checks the step from the quoted numbers to the word. It does not check the numbers, the physics, the
  data or the code that produced them.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
