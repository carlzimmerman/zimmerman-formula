# KIL1 departures from FROZEN_CRITERIA.md (committed alone first; append-only)

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.

- D1 (Lean, the hosted fraction). The criteria list "the 81 % and 78 % fractions within rounding". The note prints the
  hosted fraction as 77.6 % (one decimal, from 1 - 40,667 / 181,477), not KSY1 RESULT's "78 %", so the theorem checks
  77.6 within 0.05. The vetoed fraction is checked at both printings (81 and 81.4).
- D2 (an added source value). The framework section gives the two footings' a0 values (9.3603e-11 / 1.1312e-10 m s^-2),
  read from `closure_2026_11_19/LTP1_late_type_lensing_prediction/PREDICTION.md`. The criteria named that file for the
  host-free definition only. Also read and not listed by name in section 3: KSI2's FROZEN_CRITERIA.md (the 20,000-lens
  half floor and the 3-sigma null line), KSI1's and KSY1's DEPARTURES.md (the K2 figures 2.15 % and 0.80 %, the 25,210
  cells, the W10 profile's 4-sigma floor at 0.5-1.1 Mpc), ISO1's parent count and accuracy statement (80 %). Each is read
  by `KIL1_sources.py` and hashed like every other source.
- D3 (publish gate, stricter than FBL1's). FBL1's refusal logic accepts any committed file that names the note and
  Zenodo; this kit's own FROZEN_CRITERIA.md names KIL1 and Zenodo, so it would have passed. `KIL1_publish.py` also
  requires the file name to be a dated owner decision (`OWNER_DECISION_YYYY-MM-DD...md`). The refusal test has three
  cases beyond FBL1's six-case pattern (8 in all; the "does not name" case uses FBL1's own committed decision file).
- D4 (Lean, more theorems than listed). Besides the statements the criteria list, the certificate checks that M passes
  and W10 fails at 0.5-1.1 Mpc, that the HF gate fails (p < 0.01 with 0.5-1.1 and 1.3-2.7 Mpc passing, additive form),
  that HF's canonical 0.08-0.13 Mpc group fails and the alt one does not, and that every KSI2 half fails at
  0.5-1.1 Mpc. Each is a statement the note makes. 40 theorems in all.
- D5 (audit A6 detail). "Every decimal in the PDF text is a printed value or appears in a source file" is implemented
  as: in the set of printed needles, or a substring of one, or present anywhere in the 20 hashed source files. Typed
  definitional labels (radius groups such as 0.5-1.1 Mpc, 0.3 Mpc, 5.41) pass through the last clause.
- D6 (no independent review by this lane). As the request directs, this lane arranged no review; the coordinating
  session will have the kit reviewed. The builder's own read found and fixed, before the kit commit: wide tables, a
  ligature that hid a commit hash from the PDF text (commits now set in typewriter type), and footing-dependent numbers
  first printed for the canonical footing only (both footings now printed everywhere).

## D7 (revision after the independent review; written and committed before the revised note is built)

The independent review (`REVIEW_INDEPENDENT.md`, commit 6eb48b4c8b; 30 findings: 8 MUST FIX, 14 SHOULD FIX, 8
OPTIONAL) and the coordinating session's own read of the PDF found faults of substance and framing, not of arithmetic.
The kit is revised. Still DRAFT, NOT PUBLISHED. The statements of FROZEN_CRITERIA.md (8af4e257a2) that change, and why:

- Section 1 "Its one finding ... shrinks to zero within its errors around host-free lenses" and section 2 item 3 "G1M at
  each rung W10 / f20 / f30 / HF": host-free (HF) is not the last step of a nested ladder (review 1: bin 4 holds 24,554
  HF lenses against 20,021 f30 lenses). The ladder is W10 -> f20 -> f30 only; HF is a separate selection (no more
  massive galaxy in projection within R_h and +-230 Mpc), described as such, with its per-bin counts beside W10's.
  The ladder's word (KSY1 T4) is still quoted exactly; KSY1 graded it on HF, and the note says so.
- Section 2 item 5 "Two readings at equal strength": three readings (review 3), each with the lanes' readings for and
  against it set in parallel (review 8); KSI2's result is placed under "fits either".
- Section 2 item 2 "the fraction of DESI-matched centrals that fail B21's rule": the KSI1 veto is described by its
  geometry (a cylinder of 3 Mpc physical radius and +-1000 km/s), not as "B21's rule" (review 4). Its size against the
  rebuilt selection's cylinder and B21's stated sphere is quoted as the review's own estimate, with its assumptions, read
  from the committed review file by `KIL1_sources.py`; it is not a lane number and is not certified in Lean.
- Section 2 item 3 "the per-bin data-only ratios" and the statement that the change is in the data: the HF drop is
  split into the model's own rise and the data's fall (review 6), from what the files hold. The +0.05 dex figure exists
  only in KSY1 RESULT.md (no file value, no error, one footing); ISO1's table gives, per footing, the move of the 0.5-1.1
  Mpc reading when only the neighbour counts change from the host-free set's to W10's (+0.142 -> +0.185 canonical,
  +0.139 -> +0.181 alt). Both are quoted, labelled for what they are. The unweighted mean ratio (0.593) and its
  random-subtracted twin are dropped (review 12).
- Section 2 item 3, KSY1's tests: frozen words first everywhere, including KSY1's frozen T2 word RANDOM SIGNAL MATTERS
  before its D6 reading (review 7, 29).
- Section 3 sources, added: `REVIEW_INDEPENDENT.md` (the volume estimate, quoted as the review's), ISO1 RESULT.md's
  CENTRAL before / after rows and its W10 definition sentences (mass estimator offset, window calibration), the KSI1
  correction commit (adbf3541ed / f05d4c3348, review 14), KSI1's inner-group readings (review 13), KSI2's alt sigmas
  (review 18).
- One count for this note, not a lane number (coordinating session, item 5): the overlap of the HF mask
  (`closure_2026_11_19/LTP1_late_type_lensing_prediction/evidence/hostfree.npz`, dmin >= 230, as `ksy1.py` builds it)
  with CFG96's f20 / f30 flags (`real_research/data/lensing_rar/cfg96_isoflags.npz`), both indexed over the 181,477 W10
  lenses. Script `KIL1_count_overlap.py` in this folder, output `KIL1_count_overlap.json`; seconds; read-only.
- Section 2, framing (coordinating session): the summary leads with B21's own statement that the isolation is trusted to
  about 0.3 Mpc (as the record transcribes it); the note's contribution is how the signal beyond that depends on the
  lens selection. Title subtitle changed; internal labels thinned and a glossary added (review 23).
- Section 4, audit: added A11 placement (every placeholder's key checked against a placement table, and the generated
  TeX re-filled independently), A12 a second extraction route for json values (the audit's own key map), A13 stray
  integers and a strict list of typed decimals (review 19), with planted-error twins for each.
- Section 4, publish: the gate requires a committed, dated owner decision file that carries an affirmative line
  authorising publication of KIL1 on Zenodo, dated not before the kit, committed by itself (review 20); the refusal test
  adds a "do not publish" fixture and guards the helper import through an audit hook (review 21).
- Section 4, archive: files that quote the owner's chat words are left out of the archive and cited by path and commit
  (review 22; coordinating session item 7). This is a default the owner can reverse.
- Page limit: 4 to 5 pages may become 6 if the added material needs it.

Every finding's disposition is in `REVIEW_RESPONSE.md`. The review file is not edited.
