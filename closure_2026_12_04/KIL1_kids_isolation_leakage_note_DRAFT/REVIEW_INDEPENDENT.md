# KIL1 independent review (DRAFT kit, NOT PUBLISHED)

Reviewer: an independent Opus subagent that did not write the kit. Read-only; no network; no file of the kit edited; no
publish, build or audit run (the reasoning about the audit and publish scripts is from their code). Python used only for
small read-outs of the lanes' json. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED.
Adopts nothing.

## Overall judgement

Fidelity is very good: every number I traced (about 120, listed at the end) equals the lanes' json / out / md files, and
every derived value I recomputed agrees with what the note prints. The record's rules are kept in form (FITTED, footings,
no forbidden verbs, POST HOC and not-blind labels, nothing adopted). The note is **not ready** for an outside lensing
reader, for reasons of substance rather than arithmetic: (1) the "isolation ladder" is not nested (host-free is not a
subset of f30) and host-free is a different, projection-dominated selection whose "host" is mostly a chance
projection; (2) KSI1's veto is a much larger volume than B21's rule, so "81 % break B21's rule" overstates; (3) the
isolation that everything rests on (W10) is never defined in the note; (4) a frozen word (KSY1 T2) is missing; (5) the
"two accounts at equal strength" are not at equal strength, a third reading (selection on projected environment) is
absent, and readings that cut against the data-side account are left out of Section 4; (6) about 0.05 of the 0.179 dex
host-free drop is the model's own rise, while the note says "the change is in the data".

Counts: **8 MUST FIX, 14 SHOULD FIX, 8 OPTIONAL.**

## Findings

### MUST FIX

**1. The host-free rung is not part of a nested ladder.**
- Where: PDF p1 summary (ii) "Tightening the photometric isolation step by step, from W10 through two stricter redshift
  windows to host-free lenses"; `KIL1_note_body.tex` l.56 "For each nested subset S ... The rungs: f20 and f30 ... HF";
  `KIL1.zenodo.json` description "(ii) Tightening photometric isolation to host-free lenses"; Lean
  `ladder_monotone_*` is presented as the ladder's monotone fall.
- Evidence: `KSY1_kids_outer_systematics/ksy1_perbin.out`: bin 4 holds **HF 24,554** lenses but **f30 20,021** (ISO1
  RESULT section 7 gives f30 per bin 8,856 / 12,205 / 16,179 / 20,021). HF therefore contains at least 4,533 lenses that
  are not in f30. HF's rule (no galaxy at least 0.3 dex *more* massive within R_h and |Delta chi| < 230 Mpc; ISO1 RESULT
  section 2) is a different rule from W10 / f20 / f30 (no neighbour of at least 0.1 of the lens's mass within 3 Mpc and
  |Delta chi| < 10 / 20 / 30 Mpc), not a tighter window of it. Each Delta is taken against W10, so the arithmetic is
  sound; the "step by step" story is not.
- Fix: call W10 -> f20 -> f30 the ladder and HF a separate selection; state HF's overlap with f30 (one number, needs a
  small count from the lane's masks); drop "step by step" / "nested" for HF in the note, the metadata and the Lean
  theorem names.

**2. "Host-free" and "77.6 % have a photometric host" are not what a lensing reader will take them to mean.**
- Where: PDF p2-3 "77.6 % of the rebuilt isolated sample has a photometric host in this sense"; Section 4 item 1
  "keeps leaked satellites and lenses with a host".
- Evidence: the HF veto spans |Delta chi| < 230 Mpc (a 460 Mpc deep cylinder, far wider than any physical association)
  out to R_h = min(3 Mpc, sqrt(G M_b / 1e-15 m s^-2)), i.e. about 1.2 Mpc at M_b = 1e10 Msun and capped at 3 Mpc above
  about 7e10 Msun. Most vetoing "hosts" are chance projections. The lanes' own numbers show this: HF keeps 2,791 of
  50,822 lenses in bin 1 (5.5 %) but 24,554 of 45,140 in bin 4 (54 %) (`ksy1_perbin.out`), the signature of a veto on
  *more massive* projected galaxies, which the heaviest lenses rarely have. HF is 60 % bin 4 against 25 % for W10, so
  the G1M amplitude is fitted with very different bin weights. ISO1 section 4: HF lenses carry an excess neighbour
  baryon mass of -2.14e11 Msun per lens (W 230, real minus background) against +2.78e10 for W10, i.e. HF selects
  projected underdense environments.
- Fix: define HF in words a reader can use (as above), give its per-bin counts against W10's, say that "host" includes
  chance projections over +-230 Mpc, and replace "has a photometric host" by "has a more massive galaxy in projection
  within R_h and +-230 Mpc". Do not set 77.6 % beside KSI1's 81 % as if they measured the same thing.

**3. A third reading of the host-free drop is missing: selection on projected environment.**
- Where: Section 4 "Two accounts, at equal strength"; PDF p1 "Two accounts remain".
- Evidence: conditioning lenses on the absence of massive galaxies within about 1-3 Mpc in projection removes, by
  construction, mass that would contribute tangential shear at R of order the veto radius (an offset mass at projected
  distance d adds to Delta Sigma at R > d), and selects underdense lines of sight (ISO1's -2.14e11 Msun per lens). A drop
  of the 0.5-1.1 Mpc ESD for HF is then expected in any gravity model and says nothing by itself about satellites leaking
  into W10. The model is rebuilt with HF's own neighbour counts, which may absorb part of this, but the note does not say
  whether or how (and see finding 6: the model goes *up* for HF).
- Fix: add this reading beside the two accounts, or show from the lanes that the HF model already contains it; at least
  say that the HF test cannot separate "leaked satellites" from "the outer ESD depends on projected environment".

**4. KSI1's veto is much stricter than "B21's rule with spectroscopic redshifts", so the 81 % overstates.**
- Where: PDF p1 "19,292 (81 %) have a spectroscopic neighbour that breaks B21's rule"; Section 1 "Sets ... B21's rule
  with spectroscopic redshifts. So 19,292 of 23,709 ... fail B21's rule"; Section 4 item 1 "81 % of matched centrals fail
  the rule spectroscopically"; metadata "break the isolation rule".
- Evidence (my recomputation, flat Omega_m 0.3, h 0.7, z = 0.15, typical of the r < 19.5 matched lenses): KSI1's veto is
  a cylinder of 3 Mpc *physical* radius (3.45 Mpc comoving) and |Delta v| <= 1000 km/s, i.e. |Delta chi| <= 1150 / H(z)
  = 15.3 Mpc comoving: volume about 1,140 Mpc^3 comoving. W10 vetoes within 3 Mpc comoving and |Delta chi| < 10 Mpc:
  565 Mpc^3, so KSI1's cylinder is about **2.0 x** W10's. B21's stated rule (ISO1 RESULT section 1) is a 3 Mpc
  *sphere*: 113 Mpc^3 against the cylinder's about 750 Mpc^3 physical, about **6.6 x**. Also: the masses are DESI's
  LOGMSTAR for both galaxies, while W10 used LePhare masses + 0.15 dex; the threshold is ">= 0.1" (KSI1) against
  "> 0.1" (B21). KSI1's own caveats (r < 19.5, KiDS-N, low z, fibre completeness) do not mention the volume.
- Fix: describe the veto by its geometry and say it is a cylinder about twice W10's and several times B21's sphere; say
  "fail a spectroscopic cylinder veto modelled on B21's rule", not "break B21's rule"; keep the 81 % as a lead with this
  caveat in the summary, Section 4 and the metadata.

**5. W10, the isolation everything rests on, is never defined.**
- Where: PDF p1 "The record rebuilds that selection on KiDS ('W10' ...)"; Section 2 "f20 and f30 tighten W10's
  line-of-sight window from 10 to 20 and 30 Mpc".
- Evidence: ISO1 RESULT section 2: W10 = no pool galaxy with log M* > log M*_lens - 1 within 3 Mpc transverse and
  |Delta chi| < 10 Mpc (photometric z), lens cuts r < 20, 0.1 < z < 0.5, log M* < 11, LePhare masses + 0.15 dex; "B21's
  photo-z sphere is not recoverable, so the June stage ... calibrated the window to B21's isolated fraction". A +-10 Mpc
  window is far narrower than the line-of-sight scatter of KiDS-bright photometric redshifts (of order 100 Mpc at these z;
  reviewer's estimate, not in the lanes), so photometric isolation lets true companions through by construction, which a
  lensing reader needs to know to weigh every result here. Also, the sentence "tighten W10's line-of-sight window from 10
  to 20 and 30 Mpc" reads backwards: the window *widens*, which tightens the isolation.
- Fix: one sentence defining W10 (rule, window, calibration to B21's fraction, mass estimator, cuts) and "f20 and f30
  widen the window to 20 and 30 Mpc, a stricter isolation".

**6. "The change is in the data ... The model moves the other way" misattributes about 0.05 of the 0.179 dex drop.**
- Where: Section 2 heading "The change is in the data, and it is a change of shape", and "The model moves the other way:
  for host-free lenses it is higher at 0.5-1.1 Mpc (+0.05 dex, from more counted neighbours)"; Lead 2 "removing
  satellites lowers the signal further".
- Evidence: Delta = log A(HF) - log A(W10) with log A = log10(data / model) and each set on its own model (KSY1 criteria
  T4; `ksy1.py` l.122). A model that is 0.05 dex *higher* lowers log A by 0.05, so the model's rise is part of the drop
  in the same direction: of Delta = -0.179, about -0.05 (28 %) is the model and about -0.13 the data. "The other way"
  will be read as "against the drop". The mechanism "from more counted neighbours" conflicts with ISO1 section 4 (HF:
  -2.14e11 Msun excess neighbour baryons per lens against +2.78e10 for W10; "The deficit in the host-free counts had been
  raising the model beyond 1.3 Mpc"). The +0.05 has no source value in a json file (README "Not in the lanes"), no
  error, and is given for one footing only. Delta_C ("lowers the signal") likewise mixes C's and M's different models.
- Fix: say "of the -0.179 dex, about 0.05 dex is the model's own rise for HF; the data's fall is about 0.13 dex"; drop
  or source the mechanism; give the model shift per footing or say it is footing-independent; say "lowers log A" for
  Delta_C and Delta_HF.

**7. A frozen word is missing: KSY1's T2 read RANDOM SIGNAL MATTERS.**
- Where: Section 2 test table, row "T2 uniform randoms (D6) ... RANDOM SIGNAL NEGLIGIBLE"; PDF p1 "uniform randoms ...
  show no measurement fault".
- Evidence: `ksy1.json` words T2 = "RANDOM SIGNAL MATTERS" on both footings; `ksy1.out` "f_rand +0.853 -> RANDOM SIGNAL
  MATTERS". KSY1 DEPARTURES D6 (randoms on real source galaxies) was "found by me", i.e. by the lane after its run, not by
  the review, and it changed the word. The note's rule (KIL1 FROZEN_CRITERIA section 2; the task's check list) is frozen
  words first everywhere.
- Fix: in the T2 row and the summary, "frozen T2: RANDOM SIGNAL MATTERS (randoms placed on real galaxies, which measured
  those galaxies' own lensing); under D6, found by the lane after the run, with uniform randoms: RANDOM SIGNAL
  NEGLIGIBLE".

**8. The two accounts are not at equal strength, and evidence against the data-side account is left out.**
- Where: Section 4 items 1-2; PDF p1 last sentences; title.
- Evidence: (a) item 1 carries five lines of evidence with numbers (81 %, 2.54 x, the ladder, KSI2, CFG519's 0.223);
  item 2 has one example and no number. (b) KSI2's "spread evenly ... fits a contamination of the sample" is credited to
  the data side only, though a model that under-predicts hosted lenses would also be spread evenly. (c) Readings that do
  not fit the data side are not set beside it: the matched set M is 81 % spectroscopically non-isolated centrals plus
  14.1 % satellites (3,879 / 27,588) yet shows **no** gap (-0.026 / -0.029 dex); the spectroscopically isolated set I
  reads *higher* than C (+0.045 against -0.138; Delta_I = +0.070 +- 0.177, noisy). (d) The heading "The change is in the
  data" (finding 6) and the title frame the data side.
- Fix: give each account its supporting and its contrary readings in parallel (for the model side: the HF model's
  +0.05 dex rise, and that CRL1 / TAE1 tested only two model changes; for the data side: Lead 1 and the sign of
  Delta_I), move KSI2's evenness to "fits either account", and add the third reading of finding 3.

### SHOULD FIX

**9. The three lanes are not independent lines of evidence.** Section 4 item 1 says "KSI1's leads ... and KSY1's ladder
point this way; KSI2 adds ...". All three use KSY1's one staging (`ksy1_perlens_R.npz`, its 50 patches), B21's data
vector and covariance, ISO1's `build()` and the W10 normalisation; KSI1's Section 1 never says its shear sums are KSY1's.
The re-measured profile code has no known answer in KSI1 or KSI2 (KSI1 D4, KSI2 D5). Fix: one sentence saying so.

**10. The errors leave out the model.** Delta's sigma comes from the patch jackknife of the data ratio "models held fixed"
(Section 2); the HF model built from `sls1_nb.npz` has no frozen reproduction twin (KSY1 D4), and the covariance
C_B21 (x) s s^T does not carry the ratio's own noise (KSY1 D2, "design point"). The model's own +0.05 dex move is about
2 sigma_Delta. Fix: state that HF's G1M pass and the 6.8 sigma are conditional on an error-free model.

**11. "THE GAP IS THE SAME IN BOTH HALVES" is a 2-sigma consistency with sigma 0.045-0.056 dex.** It cannot exclude
half-to-half differences up to about 0.10 dex, half the 0.185 dex gap. Section 3 and Section 4 "spread evenly" read it as
equality. Fix: give the smallest difference each split could see (about 2 sigma_Delta: 0.10 / 0.09 / 0.11 dex) and drop
"evenly".

**12. The mean ratio 0.593 is not a usable number.** Section 2 "The mean HF / W10 ratio over the 0.5-1.1 Mpc points is
0.593". `ksy1.py` l.124: `r_G1M_mean = r[GIDX["G1M"]].mean()`, an unweighted mean over the 16 points, including bin 1,
which the same paragraph calls too sparse to read (0.021 +- 0.50). An inverse-variance mean of the four per-bin ratios
(0.021 +- 0.500, 1.098 +- 0.264, 0.482 +- 0.153, 0.852 +- 0.048) is about 0.82 (reviewer's arithmetic). It has no
error (README). Fix: drop it, or replace it by a weighted value with an error from the lane.

**13. Wrong reason for leaving out KSI1's inner groups.** Section 1: "The other radius groups and chi^2 are not readings
of the sky in this data form for C and I (KSI1 D9)". KSI1 D9 breaks only G3M and chi^2; the inner groups G100-G300 are
well defined (W10's profile is strongly positive there) and in `ksi1.out` they all pass for C and I. Fix: "G3M and
chi^2 are not readings of the sky (KSI1 D9); the inner groups pass for every set (ksi1.out)" or give another reason.

**14. KSI1's result commit in the table is not the version the note reads, and KSI1 was revised after KSY1's result.**
Section 6 table: KSI1 result c3bccb9fee / 13eab4cc8d. The RESULT.md and DEPARTURES.md at HEAD (blobs 4cac5800 /
0881ec16, equal to origin/main) come from adbf3541ed (origin) / f05d4c3348 (local), "KSI1 corrections after KSY1's
result (8499183abb)", which rewrote D1, added D9 and withdrew the I-G3M reading; c3bccb9fee's blobs differ (c9b9e3d9 /
10e447c9). The note cites "KSI1 D9". Fix: list the correction commit, and add to "Not blind" that KSI1's departures D1 /
D9 were written after KSY1's result (its criteria were frozen before, as stated).

**15. CFG519's 0.223 is second-hand.** Section 4 item 1 uses it as evidence, "as KSI1's criteria quote it"; the reader
cannot learn how it was measured. Fix: cite its method and file, or drop it from the evidence list.

**16. The DESI match may select low-density environments.** Section 3 says the carrier "may be ... the spectroscopic
match itself". Name the mechanism: DR1 fibre assignment is less complete in dense regions, and M requires a spectroscopic
lens redshift, so M may be biased to lenses in low-density environments, which could carry Lead 1 alone. Also give the
matched fraction against the eligible lenses: 32,492 / 181,477 = 17.9 % of W10, M 15.2 %; the eligible pool (KiDS-N,
r < 19.5) is not stated.

**17. References a lensing reader needs are missing:** KiDS DR4.1 and its SOM-gold source sample, the KiDS-bright lens
sample, DESI DR1 and the BGS group catalogue (which group finder; its satellite purity bears on Lead 3 and on C). Only
B21 is cited.

**18. Both footings not everywhere.** The +0.05 dex model shift is given once (finding 6); KSI2's table prints the alt
Delta without its sigma ("-0.056 +- 0.048 / -0.056"); `ksi2.out` gives alt sigma 0.0480 / 0.0453 / 0.0558. Fix: print
both.

**19. Audit A6 cannot see a mis-placed number.** `KIL1_audit.py` l.118-121 checks that `fmt(expr)` equals the needle
built from the *same* expression, and that the needle occurs *anywhere* in the PDF text. A placeholder with the wrong key
(for example `v('ksy1.alt.HF.D')` in the canonical slot) or two swapped placeholders (`ksy1.bin3.HF.in` and
`ksy1.bin4.HF.in`) pass all ten checks. Integers are never checked (regex `\d+\.\d+`), and the stray-decimal clause
accepts any decimal found in any of the 20 sources. A2 re-runs the same `KIL1_sources.py`, so a regex that reads the
wrong number agrees with itself. My independent trace found no such error in this build. Fix: a placement table (key ->
row / column label) checked against the tex, and a second extraction route for the json values.

**20. The publish gate checks substrings, not a decision.** `KIL1_publish.py` l.41-43: any committed file whose basename
matches `OWNER_DECISION_20\d\d-\d\d-\d\d...md` and whose bytes contain "KIL1" and "Zenodo" passes, including one that says
"Do not publish KIL1 on Zenodo", one older than the kit, one not committed alone, or one naming "KIL10". Today none of
the 89 tracked OWNER_DECISION files names KIL1, so it refuses. Fix: require an affirmative line (for example a fixed
phrase naming KIL1, publish and Zenodo), a date not before the kit commit, and that the decision commit touches that file
only.

**21. The refusal test cannot see the helper import.** `KIL1_publish_refusal_test.py` l.21 guards `builtins.open`, but
`importlib`'s loader reads the helper with `io.open_code`, and `module_from_spec` does not register "dr4rec1pub" in
`sys.modules`, so the l.43 check is always true. A regression that imported the helper before refusing would read
"helper opens 0". (A token read would be caught: `token()` uses `open`.) Fix: guard `io.open_code` and
`importlib.util.spec_from_file_location`, or check the helper path through an audit hook (`sys.addaudithook`, event
"open").

**22. The archive would publish the owner's chat words.** `KIL1_archive_2026.zip` holds KSI1 FROZEN_CRITERIA.md l.6-7
and RESULT.md l.14 ("i need you to push my theory forward please"), KSI2 FROZEN_CRITERIA.md l.4, KSY1 FROZEN_CRITERIA.md
l.3 and RESULT.md l.17 ("Yes, test it"), TAE1 RESULT.md l.8. They are in the public repository already; a Zenodo deposit
is a further distribution. Fix: the owner's call; at least list it in the README.

### OPTIONAL

**23.** Clarity for an outside reader: G11a, form B, rule 6, P9 ("the adopted dust stiffness"), CENTRAL corner, R6cX,
"third caustic", "turnaround budget", "counted once", "footing", "lane", "frozen word", the departure ids (D1-D9, "KSI1
D9"), K2, T0-T4, "bite", "local twin", "the record", and rho in a0 = kappa c sqrt(G rho) are undefined; the repository is
not identified by URL or DOI. A five-line glossary would do.

**24.** p1: "no neighbour with *more than* a tenth" then, for KSI1, "*at least* a tenth". Say which rule each uses.

**25.** "as the record transcribes it" qualifies B21's 0.3 Mpc on p1 but not in Section 4 item 1 or Section 6.

**26.** Section 1 table header "each set on its own model", but the null-twin row is graded on M's model (KSI1 criteria
section 4.4). Say so in the row.

**27.** Section 6 says the Lean certificate "checks the arithmetic stated here"; uncovered statements include "the
largest is 1.2 sigma", "2.5 sigma to 7.1 sigma", the 0.593 mean, the per-bin ratios and T3's 1.19. Say "40 of the
arithmetic statements" and list what is not covered in the README.

**28.** README "inconsistent between files" misses: KSI2 RESULT.md prints BRIGHT Delta "-0.048" while `ksi2.json` gives
-0.04748 (-0.047, as the note prints). Commit 4f1eda82b5's message says "292 printed needles"; `KIL1_audit.out` says 309.

**29.** In the summary items (i) and (ii) the departure-conditioned numbers come before that item's frozen word (the
banner states them first, so this is order within the item only).

**30.** A back-of-envelope size check would help a reader weigh the data-side account, and it cuts in its favour: from
KSI1's own numbers (satellites 14.1 % of M, 2.538 x M's G1M ESD), centrals carry (1 - 0.1406 x 2.538) / 0.8594 = 0.748 of
M's signal, so satellites lift M by 0.126 dex (KSI1's Delta_C reads -0.113 +- 0.054, consistent); at CFG519's 22.3 % the
same arithmetic gives 0.186 dex, the size of the gap. It assumes the bright, low-z matched lenses' satellite contrast
holds for W10 and is not in the lanes, so it would need a lane before it could enter the note; giving it to one side
only would worsen finding 8.

## Checked and found correct

- Every number in the PDF against the lanes: KSI1 sets (32,492; 27,588; 23,709; 3,879; 4,417; 19,292), its table
  (M -0.026 / -0.029, C -0.138 / -0.141, I +0.045 / +0.041, null +0.167 / +0.165 and their brackets), Delta_C -0.11251
  -> -0.113 / -0.11236 -> -0.112, +- 0.054, Delta_I +0.070 +- 0.177 / 0.178, null +0.193 / +0.194 +- 0.132, bite
  2.538 +- 0.575, K2 2.148 % and 0.7986 %, 25,210 cells; KSY1 ladder (log A, brackets, Delta and sigma for f20 / f30 /
  HF on both footings), null -0.004 +- 0.031, T0 1.104 / 1.117 / Q 1.012 +- 0.069, T1 (12.1, 8.4, 14.6, 18.4 / 12;
  +0.060 +- 0.043), T2 -0.0055 +- 0.1667 with gaps 1.1928 / 1.1816, T3 1.189 and +0.193 / +0.189, per-bin ratios, rsub
  0.555 +- 0.202, HF additive grades (+0.010 / +0.017; +0.007 / +0.015; G100 +0.102 (2.56) / +0.060 (1.58); chi^2 96.7 /
  93.1; p 3.9e-5 / 1.0e-4), f30 additive (60.1, p 0.11; canonical 0.059); KSI2 halves, counts, Deltas, null +0.039 +-
  0.040, every one of the six words; ISO1 FAILS / FAILS, CRL1 and TAE1 words; a0 values in LTP1 PREDICTION.md l.13.
- Recomputed: 19,292 / 23,709 = 81.37 %; 1 - 40,667 / 181,477 = 77.59 %; (2.5378 - 1) / 0.5751 = 2.67; 2 x 0.1773 =
  0.355 and 2 x 0.1777 = 0.355 (prints 0.35 / 0.36, correct roundings); W10 - M = 0.2104 / 0.2102; Delta / sigma
  = -1.54, -2.29, -6.84 (canonical) and -1.54, -2.28, -6.83 (alt); 2 x 0.1667 / 1.1928 = 0.279, / 1.1816 = 0.282; KSI2
  |Delta| / sigma 1.16, 1.05, 0.97 (max 1.2); half significances 2.47-7.09; set identities M = C + S_sat, C = vetoed + I,
  halves sum to 181,477. The note's 6.8 sigma (against KSY1 RESULT's 6.9) is the correct one.
- Frozen words: KSI1 NO VERDICT / would-be NO POWER, KSY1 frozen code NO VERDICT, T4 and lane words, KSI2 words, G11a
  FAILS / FAILS, stated before the departure-conditioned readings (except T2, finding 7). POST HOC and not-blind
  statements present; no registered word or gate count changed; kappa = 1/2 and 5.41 FITTED; footings never pooled;
  cold dark energy never called a particle or cold dark matter; no forbidden verb in the note's own prose (lane words
  aside); nothing adopted.
- Commit hashes in the table exist and are on origin/main where marked main; KSI1's criteria (825ec29243, 21:30) precede
  KSY1's result (8499183abb, 21:51).
- Lean: each of the 40 theorems matches a sentence of the note; literals equal the facts; `compile.txt` exit 0;
  `compile_MUTATE.txt` errors in all 40 theorems (from the outputs, not re-run).
- Hygiene: no home-directory path, e-mail address or username in the kit folder (grep); the author block and
  affiliation are as intended.
- Publish script: every refusal path exits before importing the helper or reading a token; it cannot run without a
  committed file named as a dated owner decision that contains "KIL1" and "Zenodo" (see finding 20 for how weak that is).

## Not checked

- The lanes' code beyond the lines cited (staging, recount, model harness), and whether the harness's response to a
  neighbour deficit has the right sign (finding 6).
- The PDF and Lean builds (not re-run); the archive's contents beyond its file list.
- B21's verbatim rule and the "trusted to 0.3 Mpc" transcription, DESI DR1 and group-catalogue properties, KiDS photo-z
  scatter (no network); my volume and scatter figures are estimates stated as such.
- HF's exact overlap with f30 and C_vetoed (needs the masks; not in the lanes' outputs).

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
