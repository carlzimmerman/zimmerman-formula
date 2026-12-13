# QW6_GATE_SCOPE · DEPARTURES (D1..D12)

Lane `qwen_4_push/AGENTS_2026_12_12/QW6_GATE_SCOPE`. Information only; adopts nothing; changes no
gate word. No threshold, tolerance or word of `FROZEN_CRITERIA.md` was changed after the freeze.

**D1 · Criteria first.** `FROZEN_CRITERIA.md` committed ALONE at `70650192a5`, before any script,
number or capture existed in this folder. The result commit is the second and last commit.

**D2 · The record holds no spatial catalogue, so the G11a catalog is synthesised.** Checked:
QW5_DONOR D11 and `astra_63_push/CLOSURE.md` step 4 both say so; no file in the repository holds
W1 host positions. The catalog is therefore a deterministic function of committed quantities
(number density from the committed Tinker08 accounting, the record's `Delta_ta = 11.81` geometry,
mass-function-weighted bin masses). Only the *arrangement* is free, and both extremes are graded:
the simple-cubic lattice (the record's own homogeneous model, most favourable) and 64 fixed-seed
Poisson catalogs (unclustered, a lower bound on real clustering at 1-3 Mpc). The frozen rule
requires **every** catalog to saturate; the homogeneous control passes 4/4 and the clustered ones
fail 56/64 and 64/64, so the word is NO-GO. A reader who rejects the Poisson catalogs as
"realistic" should read the word as "PASS on the record's own arrangement only, with the exact
pair ceiling `0.6624/0.2718` and the private-volume margin of the lattice as the whole margin".

**D3 · Astra's subject files are UNTRACKED in git.** `astra_63_push/join/{replay.py,seeded.py,
four.cpp,results.json,seeded.json,join.csv,RESULT.md}`, `astra_63_push/gravity/{Overlap.lean,
Leverage.lean}` and `qwen_4_push/instructions_from_astra/05_GATE_CORRECTIONS.md` exist in the
worktree but are not in the repository history (`git log -1 -- <path>` returns nothing). They are
pinned in SOURCES.md by SHA-256 of the worktree file read. The lane did not add, move or commit
them; they are another lane's deliverable.

**D4 · Two turnaround radii, and the debit geometry is a sensitivity, not a graded choice.** The
record's debit formula is written in `Delta_ta = 11.81` geometry, which gives `R_ta = 1.266 Mpc`
at `log10 M_b = 10.75` at **both** epochs (comoving). The RGK1 device's own `x_ta` is
`112.125 r_M = 1.026 Mpc` at z = 0.3 and `138.361 r_M = 1.266 Mpc` at z = 0 (`r_M = 9.151 kpc`
canonical / `8.323 kpc` alt): they agree at z = 0 and differ by 1.23x at z = 0.3. In the device
geometry at z = 0.3 the same debit is `(1.266/1.026)^3 x 0.6688 = 1.24 > 1` of the shell's own
field, so **no** overlap would be tolerable — a stronger NO-GO. The lane grades the `Delta_ta`
geometry (the one the formula and `Overlap.lean` are written in) and reports this beside the
word; the choice is the record owner's (REPORT §4 item 2). Astra's own sentence — "a changed
debit geometry needs a fresh score even if its total is unchanged" — is exactly this case.

**D5 · `K8` was added after the freeze.** The frozen control list had `K1-K7`. `K8` (grid
refinement `h = a/6, a/9, a/12`) was added during the run to make the discretisation check
explicit; no threshold moved, no verdict moved (the lattice flow is identical at `a/6` and `a/9`,
and the deficient deficit grows `952.36 -> 1071.77 -> 1121.88 Mpc^3`, i.e. does not shrink away).
Recorded here rather than edited into the frozen file.

**D6 · A real defect found by a twin, disclosed.** The first implementation of `flow_solve` read
the **net** row sum of the scipy flow matrix to get each cell's outflow. Because the reverse edges
carry negative flow, that row sum is identically `0`, so the "zero overdrawn cell" clause was
vacuous: it would have reported `0` overdrawn cells for every catalog, including the ones that
overdraw. The `T3_drop_cap` twin failed as required (it did **not** overdraw), which exposed the
bug. The check now reads the flow on the `cell -> sink` edge only. Re-ran everything: the lattice
still shows `0` overdrawn cells (now genuinely tested), the drop-cap twin now overdraws 8,357
cells and fails as required, and no number in REPORT.md changed except the twins' diagnostics.
This is the one place where a twin was worth more than a control.

**D7 · A sign error in `C3`, corrected before the capture.** The first script pass computed the
rescale factor as `10^(L - upper) = 1.53` (the reciprocal); the frozen text says "the factor that
brings each upper endpoint exactly to the line", i.e. `q = 10^(upper - L) = 0.6533`. Corrected;
the frozen criteria were not changed and the correct value is what REPORT.md quotes. The wrong
value would have read "153%/167%", which is the reciprocal — a reader can check the direction from
`Delta -> Delta - log10 q`.

**D8 · FRD1's graded count, corrected before the capture.** `prediction_table.csv` has one row per
footing, so a raw row count gives 16 graded rows; the criteria say "eight graded objects". The
script now deduplicates by galaxy. 12 predicted, 8 graded.

**D9 · Footing independence of the allocation.** In this geometry the two footings differ only
through `X` (`59.486123673272104` vs `59.50285020948403`, 2.8e-5 relative), which does not move
any integer capacity, so the canonical and alt flows print identical integers. This is a property
of the `Delta_ta` geometry, not a pooling: the two were computed separately and their (identical)
numbers are printed per footing. The record's own device `x_ta` is also footing-independent in
physical Mpc to 4e-4.

**D10 · The aggregate is not the word.** G11a's aggregate control passes exactly and the word is
still NO-GO. The lane keeps them distinct, as Astra does: the aggregate is "a necessary check",
the local allocation is "the actual risk". No claim is made that the aggregate supply fails.

**D11 · Determinism check (a second full run).** Both test scripts were run a second time after
the JSON writers gained the termination field. Every printed number is byte-identical; the only
byte difference in `QW6GS_G10C.out` is the wall-clock line of `seeded.py` (`88.4 s` vs `100.6 s`),
and `QW6GS_G11A.out` is byte-identical. The captures committed here are the second run's.

**D12 · No gate word written, nothing adopted.** Both words are scope statements about
reproduction and about a synthesised catalog. Neither edits HCR1's, FRD1's, G11A's nor any other
lane's word; `QW5_G11A_WITNESS`'s INCOMPATIBILITY is untouched. kappa = 1/2, 5.41 and L* stay
FITTED; rule 6 stays ADOPTED, not derived.

qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
