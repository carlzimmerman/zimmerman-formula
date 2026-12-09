# The route to closure, stated honestly

Carl's own definition of closure (decision 2026-12-08c) is the one this document uses:

> "A row is closed when it carries a final word with its certificate: PASSES, FAILS, or cannot
> be decided with the data in hand (with the data that would decide it named). Writing cannot
> turn a failing measurement into a pass."

So closure is **every row carrying a final word**, not every row reading PASSES. The two are
different, and on this record the difference is the whole answer.

## 1. The closure that is available today

**Form B as adopted (`FRZ1`, origin 93242c00e9): 10 PASSES / 5 FAILS / 2 NOT DECIDED on each
footing. Every one of the 17 rows carries a final word.** The five fails name their single
thing; the two not-decided name their deciding data. This table *is* closed in Carl's sense.
The Lean certificate is `closure_2026_12_08/FRZ1_record_freeze/FRZ1.lean` (exit 0).

**Form B-G read with SFR1's relativistic lift (`RGT2`): 9 PASSES / 5 FAILS / 2 NOT DECIDED /
1 NOT EVALUABLE (G8).** It is the only completion on record with a word on every row, and its
G8 word is "not evaluable", not a pass (the lift is unstable: SFR1's unfiltered negative clock
charge grows as exp(k²ell²/2)).

**Form B-T as adopted 12-08d (`RGT1`): 4 PASSES / 7 FAILS / 2 NOT DECIDED / 4 NOT GRADED.**
This is the currently named completion, and it is the one table on record that is **not
closed**: G4, G5, G8 and G9 have no word at all (no relativistic action exists for the tidal
screen), and G1/G2 fail on the carrier's own S' term, not on the template.

**The decision the record is waiting for is therefore not "which completion passes all gates" —
none does — but "which table is the theory's final table": form B's 10/5/2, or a re-graded
form B-G after its G8 lift is fixed.** Both are complete; B-T is not.

## 2. Why no completion on record passes all seventeen

The five fails are not five independent facts. The like-for-like ledger (`LFX1`) splits them:

| class | rows | what it means |
|---|---|---|
| **SHARED FAIL with LCDM** | G2, G10c, G11a | LCDM also predicts Newton at 20 kAU; also fails the HUD offset (−0.60 to −0.68 dex); also fails the KiDS outer lensing (over-predicts by 0.46–0.63 dex, chi2 8954). Only G2 is theory-actionable: G11a is closed against the cold sector by OSK1 (one outer multiplier: FIT INADEQUATE, m-hat 1.454, chi2 131/48, overshoots 0.15–0.45 Mpc and is still short at 1.3–2.7 Mpc, mass budget +18–31 %), CRL1 (fails at the upper bound) and TAS1 (shell fits clusters only). |
| **FORM B ONLY, fragile** | G13a (by decision; G10b, G10d graded) | A frozen LCDM variant fails the same line in every case (a 20 % hydrostatic bias; DC14 cores / Duffy c(M); Behroozi's SHMR). G13a's own like-for-like at the measured bias reads CANNOT BE DECIDED (`HSB1`). |
| **THEORY ONLY** | G0b | Rules 5 and 6 are put in by hand; the clock's own flow delivers 1–7 % (2–12 % seeded) of rule 6's charge. There is no rival analogue. |

So **three of the five fails (G10c, G11a, G13a) are data/analysis rows**, and **two (G0b, G2) are
theory-actionable**. The record's own path document (`neon_push/CLOSURE_PATH_2026_12_08.md`)
dates the data rows (FRIDA ~2027; Euclid DR1 / isolated lenses 2027–28; Euclid × eROSITA ~2028)
and the two undecided rows (a registered wide-binary sample with smaller sigma_b, early 2027;
orbital-only pulsars, 2027–30), and leaves the theory items G0b and G2.

### The theory ceiling today

**Corrected 2026-12-09 (`SYNTH2` §5, `HALI2`, `NOGO2`, `TVS1`): the ceiling is 11 PASSES / 4
FAILS / 2 NOT DECIDED on the committed words, not 12/3/2.** Fixing G0b adds one pass, but fixing
G2 costs G6: the Pal 4 notch needs a 0.02→0.98 transition inside 0.43 dex, and the sharpest smooth
sigmoid saturates that span exactly (`w = 0.1272 dex`, span 0.4300 dex, zero margin), while any
screen that lets 20 kAU binaries through leaves Pal 4 on the law's side. The certified squeeze
(`no_single_length_passes_both`, `no_monotone_tide_screen_passes_both`), `TVS1`'s polynomial kill
and `NOGO2`'s three-transition lemma all say the same thing. So the corrected maximum on the
current words is **11/4/2**; **12/3/2** is reachable only under `P4R1`'s justified Pal 4 corner
(G6 law-consistent), which is a reading, not a result. The two theory rows:

- **G2.** The data side is solved as a template (n ≈ 0.7, T* ≈ 4.22e-26 s^-2, half-point ≈ 15
  kAU for a 1.5 Msun pair) and meets every G2 line on both footings (`TSS1`, `TWR1`, `SGS1`). The
  theory side is not: every carrier on record fails one leg — C5 ghost (`GMA1`), QUMOND matter
  instability (`GQS1`), value key capped at ≈17 AU (`HSK1`), SFA1's filter no window on alt
  (`SFA1`), no joint symbol (`JPK1`), SFR1's lift unstable (`SFR1`), and the tidal carrier's own
  S' term at 1.428 / 1.602 × Park with the template's sign (`RGT1`).
- **G11a is not a theory target.** The outer-share lever was tried: `OSK1`'s one multiplier
  fits inadequately (the data need mass rising further out than the reference shape, and the
  mass budget breaks), `CRL1` fails at its upper bound, and `TAS1`'s shell fits clusters only.
  G11a stays a data/analysis row.
- **G0b.** Rule 6's joint is "CLOSED in the member sense: NOT CONSTRUCTIBLE in form B's action
  family" (the no-go note cited by `FORM6`); the clock's own flow delivers 1–7 % of the charge.
  This is the one theory item the path document could not date.

The structural obstructions that make the two hard are on record and can be stated as a
three-way squeeze:

1. **A tide-keyed screen has a compulsory key-variation term.** The double divergence
   −∂ᵢ∂ⱼ[S_T W ∂T/∂Hᵢⱼ] is what the energy requires; on the recorded numbers it is 0.772 /
   0.857 × Park at the Sun (same sign as the template) and an outward push of −0.02 to −9.5 g_N
   in wide binaries. No term in the recorded completion cancels it.
2. **A single screen length cannot pass G2 and G6, and neither can any monotone tidal key.**
   The binary at 20 kAU needs the screen short (≲ 20 kAU); Pal 4 at r_h = 23 pc = 4,744 kAU needs
   it long (≳ 4,744 kAU). No L satisfies both (`RGT2`: "G2 and G6 cannot both pass with a single
   length"; `no_single_length_passes_both`). The stronger form: Pal 4's interior tide
   (T ≤ 7.9e-29 s^-2) is below the binary's (~4e-26 s^-2), so any screen nonincreasing in the
   tide that leaves the binary boosted leaves Pal 4 at least as unscreened and cannot read it
   Newtonian (`no_monotone_tide_screen_passes_both`, certified). G6 is therefore a structural
   fail for every monotone tidal screen, not a tuning miss.
3. **A local healthy screen can be at most two of (i) keyed on the tide, (ii) free of matter
   instabilities, (iii) reaching kAU** — the GQS1/KT40 shape theorem plus the HSK1 reach lemma.
   Changing the key moves which cold medium goes unstable; it does not remove the instability.
   The nonlocal escape on record is also closed: NLW1's Deffayet-Woodard cell passes the static
   and lensing rows but loses the law today (mu_eff = 0 on a shell; a0 drifts; Cassini fails).

**The one door the record names and has not graded** is a smooth two-variable screen (`JGS1`:
"Open door named, not graded"; `ALT1`: screens switching on two variables, or on non-local
quantities, are not excluded). The band-level rectangle probe
(`tools/probe_twovar_screen.py`) is infeasible for a total-degree 1-6 polynomial in
(log size, log T) and for a 1-D size polynomial up to degree 9, but the rectangle relaxation
overstates the domain; the per-object test is specified in `NEXT_TVS1_CRITERIA.md` (committed
alone, before any TVS1 script or number). If it is feasible and healthy it can move G2 and G6
together; if it is infeasible, that door closes too and the table is the closure.

**TVS1 Stage A is in: NO SMOOTH TWO-VARIABLE SCREEN IN THIS BASIS** (`TVS1_RESULT.md`). The
(log size, log T) basis is infeasible at total degree 1-6; 1-D size is infeasible to degree 9
and 1-D T to degree 12. The rectangles contain every per-object point, so the kill holds for
the per-object version. The obstruction is Pal 4's notch: 0.43 dex separates it from the dwarfs
in log T, and a smooth screen needs a feature narrower than 0.2 dex — the criteria's theatre
line. The (log size, log g_ext) basis is NOT GRADED (dwarfs and SPARC have no external field on
record). The last door the record named is closed in the basis its data support.

That is why "no member passes" (`JGS1`: 1,509,789 members per footing, best tally 10/5/2 (R) and
11/4/2 (N), reached only by form B itself) and why the AFS1 symbolic search found no hit.

## 3. The only two ways forward

**Route A — close the table (available now).** Carl picks the final table: form B's 10/5/2
(every row worded, ten passes) or a re-graded form B-G once its G8 lift is fixed. The Lean
certificate in this folder certifies the tallies, the like-for-like ledger, the S' obstruction,
the squeeze, and the core algebra, with exit 0, zero `sorry`, allowed axioms, and a MUTATE twin
that exits 1. This is a complete theory with a named empirical failure set — not a victory lap,
but closure in his own definition.

**Route B — earn the two theory rows (one sector, a number each).**
The two theory rows sit in the same sector: the clock's cold charge and its screen.
The route is a single program with two pre-registered targets, each falsifiable on stored
numbers and none requiring new data:

1. **G1/G2 carrier target (TVS1).** The named form is the smooth two-variable screen of
   `NEXT_TVS1_CRITERIA.md`; the carrier target is a key-variation term at the Sun cancelled or absent
   down to ≤ 0.343 / 0.255 × Park (the template is 0.657 / 0.745; the S' part is 0.772 / 0.857),
   while the template's binary boost survives. The recorded escape is the static two-Poisson
   carrier with a *sign-definite* charge — SEF2's static-exact floor (the bare cross term
   2u P chi, 660/2,300 cells) plus a high-wavenumber floor — and its falsifier is already named:
   quiet near-thermal sheets at 1e4 cm^-3 should fragment about ten times faster than they fall.
2. **G0b target.** Rule 6's charge from the action's own clock flow: the delivered 1–7 % must
   become 100 %. The joint is closed in the member sense of form B's family; a new member is
   required, and the no-go note names which invariants are exhausted.

G6 is not a form B target (it passes). Under form B-T and form B-G it fails on Pal 4's
NEWTON-PREFERRED reading, and its one escape on record is P4R1's justified corner (Pal 4 FORM B
CONSISTENT, Delta −0.92 / −0.62; explicitly FRAGILE). That is a reading decision, not a new
carrier; it is the first thing to settle if the tidal screen stays adopted.

**Route C — wait for the three data rows and the two undecided rows.** They already have dates in
the coordinator's path document (local): G10c needs resolved 2D HI for about 12 HUDs (FRIDA paper
II, ~2027); G11a needs Euclid DR1 shear / isolated-lens profiles (2027–28); G13a needs Euclid ×
eROSITA weak-lensing masses to ±2 % (~2028); G15 needs a registered wide-binary sample with sigma_b
small enough to separate the label (early 2027); G16 needs orbital-only pulsars (~100 by 2027–30)
or a decision on the round-field reading.

## 4. What this folder delivers

- `REVIEW_SINCE_DR4.md` — the window's lanes, words, and what they settled (1,862 commits,
  352 lane directories, 347 RESULT files, computed by `tools/dr4_window_inventory.py`).
- `CLOSURE_ROUTE.md` — this document.
- `lean/CLOSURE2026.lean` — the certificate: the five word tallies (form B 10/5/2; B-T 4/7/2/4;
  B-G 6/5/2/4; B-G+SFR1 9/5/2/1), the closure predicate (form B closed; B-T and B-G not), the
  theorem that no recorded completion passes all seventeen, the like-for-like fragility theorem
  (every FORM B ONLY row has a failing LCDM variant; LCDM ONLY = 0), the S' arithmetic (template
  + S' > Park on both footings; cold-cancel targets 343/1000 and 255/1000), the outward pushes,
  the G2/G6 squeezes (length and monotone tide), and the core algebra (law quadratic and nu form, a0 = cH/Z squared, BTFR
  zero point, ESD squared).
  `lean/CLOSURE2026_lean.out` is the clean log (exit 0, no sorryAx);
  `lean/CLOSURE2026_MUTATE_lean.out` is the twin (exit 1, the false claims are the only errors).
- `tools/closure2026_lane.py` — the lane that recomputes the tallies from `FRZ1.lean`, parses
  the regrade words from `RGT1`/`RGT2`/`LFX1`, checks the arithmetic and the Lean log, prints
  16 PASS/FAIL checks, and writes `closure2026.json`. `--mutate` exits 1.

**The bottom line.** There is no completion on record that passes all seventeen gates, and no
completion of the recorded family can pass the three data rows that LCDM also fails. The
closure that exists is the decided table — form B's 10/5/2 — and the theory's remaining work is
the cold sector's carrier and charge (G2, G0b), or the three named measurements, whichever
arrives first. That is not a verdict of defeat: it is a theory with ten passes, five fails whose
single things are named, two undecided rows with their deciding data, and one Lean-certified
closure state.
