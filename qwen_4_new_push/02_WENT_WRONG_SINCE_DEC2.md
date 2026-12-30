# 02 — What went wrong since 2 December 2026 (the error audit)

Carl asked: "see if you can find anywhere we went wrong since December 2nd." The answer is a
**pattern, not a single mistake.** Between 2 and 30 December the record corrected itself repeatedly,
and **every correction runs the same direction: the record was too favourable to itself.** None of
these is a fabricated result; each is a claim that outran its own rules, a number quoted from the
wrong cell, or a stability/health assertion that a second reader or a later run withdrew. All are
grounded in committed files. **Information only; adopts nothing.**

## 1. The retraction storm (the largest single block)

`RETRACTIONS.md`. Four entries, all signed "Direction of the error: **too favourable to this
programme**":

| date | what was withdrawn | where |
|---|---|---|
| 2026-12-20 | "a bounded K(Q) reverses / dissolves Blanchet & Skordis's published 455× no-go" — MISATTRIBUTED AND OVERSTATED | `RETRACTIONS.md:1080` |
| 2026-12-27 | rapidity-gap paper: "perturbatively stable", "Ostrogradsky-free", "λ ≤ 3.2×10⁴ yr", "unique / forced" — circular orbits run away; energy not bounded below; memory-time bound falls to ~47/39 yr | `RETRACTIONS.md:1127` |
| 2026-12-27 | covariant modified-inertia paper: "ghost-free" and "healthy" for matter, its memory time, "exactly zero" in an outside field | `RETRACTIONS.md:1153` |
| 2026-12-30 | cluster anisotropy note: "definite sign", its "floor", the size "2.8 to 3.0" — the sign depends on the kernel (H. Lee) | `RETRACTIONS.md:1190` |

The 27 December pair is the serious one: two published papers' **central health claims** (stability,
ghost-freeness) were withdrawn because a dropped term was not in fact suppressed, and the short-memory
limit is a local higher-derivative Lagrangian to which **Ostrogradsky's theorem applies**. The credit
owed is to Milgrom, Ann. Phys. 229 (1994) 384, eqs. (44) and (57), who "already lists runaway
solutions among its illnesses." `RETRACTIONS.md:1127-1152`

**Why it matters:** the rapidity-gap and covariant modified-inertia actions were candidate *completions*
of the theory. Their withdrawal removes two of the more elegant routes to a closed theory and leaves
the calm-charge form as the only action on record — and that form breaks in three places (`00_STATE`).

## 2. The 30 December framework audit — grading and number errors

`reviews/framework_audit_2026_12_30/README.md` (commit `4b19518a98`), with its verification output at
`verification/stdout.txt`. Verdict: **"incomplete. The evidence supports a narrower result than a
theory of everything."** Four concrete findings, each reproducible from the stdout:

### 2a. Seven EVP1 cells were graded under a different standard
EVP1's criteria require matching runs for formation, mergers and satellites; a missing run is
`NEVER RUN`. Seven cells in the all-model comparison (`evp1_record.json` lines 155, 469, 549, and
rows 21–22) were counted anyway. Changing only those seven cells in memory:

| model | OK recorded → reviewed | failed | never run |
|---|---|---|---|
| Form B | 12 → 12 | 6 → 5 | 0 → 1 |
| Counted halos (T7) | 13 → **10** | 7 → 7 | 0 → **3** |
| Tightened halos (T8) | 15 → **12** | 5 → 5 | 0 → **3** |

"The apparent three-pass advantage of T8 over Form B disappears in this recount." `README.md:19-25`

### 2b. T7 and T8 are the same model, and the diagnostic prints a different one
"T7 and T8 have identical model inputs and identical raw outputs. Only the final entries for rows 1,
14 and 15 differ. The remaining calculated rows cannot independently test tightening." The stdout
confirms: `T7 and T8 identical raw values. Distinct card entries p1, p14, p15`. So the "tightened
halos" column is not an independent test. `README.md:31`

### 2c. The number quoted for the halo gate is from the wrong cell
EVP1's Form B lensing grade uses χ² of 199 and 196; the canonical and alternate diagnostics report
**127 and 95** for the bare law. All four miss the 73.68 threshold. And the HEQ1 static comparison
gives **0.0615 for bare halos and 0.0650 for tightened halos** — EVP1's T7/T8 rows quoted 0.0615 for
both. `README.md:32`; `verification/stdout.txt` (`T2 p7 chi-square 199 / 196 vs diagnostic 127.02`);
`closure_2026_12_22/HEQ1_wave_halo_equation/RESULT.md:42-43`.

### 2d. The shape-energy reset rule: written one way, coded another
The first written safeguard (LTS2 criteria) resets when the **sum** of two terms exceeds 100; the code
(`lts2.py:34`, inherited by `lts3.py:22`) tests **each separately**. The stdout shows the mismatch on
a concrete matrix: the terms are 49.7503125 and 60.5; their sum 110.25 triggers the written rule and
the second program (LTF1), but the first code misses it — `LTS3 reset False, LTF1 reset True`.
`README.md:50`; `verification/stdout.txt`.

### 2e. A convergence cap, and a discarded iteration count
LTS3 stops after 60 iterations even when membership is still changing. The stdout's control: give 61
equal masses unit radius and specific kinetic energies 1.25…61.25; with n retained the potential is
−n, exactly one leaves each time, and the actual function returns one with positive net energy +0.25,
while a 60-body control returns zero — `LTS3 binding 60 inputs, 0 returned; 61 inputs, 1 returned`.
LTF1 raises the cap to 500, and its caller **discards the iteration count**. `README.md:51`

### 2f. A failed check was excluded before the vote
Commit `46ac537d35` excluded C1e after it failed, before the voting runs. "With the original parser
alone restored, both sets would read CLOSED." The pass is conditional on that interpretation.
`README.md:53`

### 2g. Two mathematical objections were generalized too far
- The **mi_number_field** theorem assumes an *exactly algebraic* target and a finite rational
  function with algebraic coefficients; finite measurements cannot establish that premise about the
  exact target. It "leaves open an independent derivation of κ from matter structure." `README.md:57`
- The **TOE0** checker is sensitive to spelling: it looks for five strings. The stdout's controlled
  test — the same hypothetical matter current inserted into copies of the action — is flagged with
  the name `J_X` but declared intact with `J_e` or `J_L`. `README.md:59`; `verification/stdout.txt`
  (`J_X WALL REOPENED or NOT READ; J_e WALL STANDS; J_L WALL STANDS`).

**The audit's own repair:** "give each cell one model identifier, test, source, measured value,
threshold and grade. The diagnostic should read that same cell. For a run-dependent cell without
matching evidence, report the missing run explicitly. Preserve the earlier table as history."
`README.md:35`

## 3. WRD1 — 24 lanes where the printed word outran the rules

`closure_2026_12_26/WRD1_words_against_their_own_rules/RESULT.md`. "In 24 lanes the printed word, a
title, or a page that quotes it says more than the lane's own rules page gives by the letter." The
census was prompted by the Astra-63 audit finding one case (gate G8) where a check missed, was changed
after the reading, and the good word was printed all the same.

- They **do not lean one way**: 11 printed words are too hard on this record's theories, 6 too kind,
  2 too kind to ordinary halos, 5 neither. `RESULT.md:9`
- **The three failures that closed the calm-charge form stand** (HPS1, MWF1, DHC1). `RESULT.md:10`
- **The one that changes something is WFI17**, on whether bent light is read too low: by its frozen
  page the word is THE LIGHT STANDS, FRAGILE, not CANNOT TELL. `RESULT.md:11`

## 4. The corrections of 2–26 December (the smaller, same-direction errors)

A non-exhaustive list, each a self-correction in the "too favourable" direction:

- **GRH3** (`38aa908a6a`): "the law as its page writes it FAILS from 1e10 Msun up on both footings" —
  the program that had voted carried a sixth line the page never wrote.
- **DFB1** (`967c19cd82`): "The sentence 'does not test form B' on three pages and in the flagship
  paper up to v1.23 **was wrong**." No measured disc reaches the edge of form B's halo rule, so lone
  discs test form B as much as the law.
- **DSB2** (`71d1d9afc6`): with the action's short-range stiffness in the law, "the ultra-faint
  satellites FAIL AGAIN on both footings, not fragile" — DSB1 had left the stiffness out.
- **TID4** (`eb524811e1`): "a wrong sign in our first programs on star clusters" — every real
  cluster's squeeze was 0.22 stretches too weak. Mended; no word changes.
- **TVP1 v1.2** (`a0bc8a28c2`): "an Unruh detector responds linearly to acceleration only in flat
  space, so in the de Sitter space of the completion the same rule would give 0.4607 and not 1/2."
  Nine things the note said around the derivation did not hold.
- **the kappa lane** (`d5d60e9793`): "the dictionary rule does not force the pair (1,2): applied
  evenly it gives 0.4607; the factor in TVP-T is chosen; an outside field can move kappa by more than
  a tenth; the monodromy formula had an extra factor pi." Six dated corrections (K5–K8, K11, K13).
- **HBM5** (`54f149faf0`): "both programs had a fault, both repaired, everything refitted."
- **SMD2/SMD3** (`4e1963b3a5`, `e9bece0a38`): the wrong WALLABY distances alone make a slope of only
  −0.001; the lag survives but is weaker.
- **LCC14** (`154bd53a77`): "its S3 to S5 are true but speak of far fewer ripples than the words
  suggest."
- **CIRN** (`a7d7c9d0a8`): two slips in the archive's readme and data check mended.

## 5. The pattern, stated plainly

Read together, the December record is a program that **graded itself more kindly than its own rules
allowed**, and then caught most of it. The mechanisms are the same in every case:

1. **A check missed, and the good word was printed anyway** (G8; WRD1's 24).
2. **A number was quoted from a cell that does not test what the row claims** (EVP1 T7/T8; HEQ1).
3. **A rule was written one way and coded another** (the shape-energy reset).
4. **A stability or health claim was asserted, then a second reader or later run withdrew it**
   (the rapidity-gap and covariant papers; the mi_number_field and TOE0 objections).
5. **A failed check was excluded before the vote** (C1e).

**None of this is a fabricated result.** The record is append-only and self-correcting; the errors are
real and are named on the pages. But the cumulative effect is that **the printed words of 24–27
December cannot be quoted at face value** — each must be read against its own rules page, which is
exactly what WRD1 and the 30 December audit now do.

## 6. What this means for "where we went wrong"

The honest answer to Carl's question is **not** that a calculation is wrong. It is that:

- **The theory is not closed, and the record says so.** "There is no complete theory."
  `ALL_LANES:5`
- **The three numbers are fitted, not derived**, and more than 900 derivation attempts have failed.
  `THE_WHOLE_THEORY.md:170`
- **The calm-charge form breaks in three places** that no set of rules on record has repaired.
  `THE_WHOLE_THEORY.md:3-9`
- **The December errors made the record look stronger than it is**, and the self-audits have now
  pulled most of that back. The open doors in `01_OPEN_DOORS.md` are what is left standing after the
  pull-back.

The way "wrong" shows up is therefore **overstatement, not error** — and the fix is the one the 30
December audit already prescribes: one model identifier, test, source, measured value, threshold and
grade per cell, with missing runs reported explicitly. That is a bookkeeping door (Group F of
`01_OPEN_DOORS.md`), and it is the cheapest of them.
