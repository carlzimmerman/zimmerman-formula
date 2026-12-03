# DR4FIRST1 FROZEN CRITERIA: a deposit kit for the Gaia DR4 measurements not yet in any deposited record

Committed alone, before the inventory script, the note generator or the note exist. A deposit KIT only: nothing is
published, no outside address is contacted, no token is read. Publication needs a separate owner decision file,
committed by itself, that names DR4FIRST1 and Zenodo. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays
ADOPTED. Adopts nothing. Computes no new number: every number and word in the note is copied from a lane's committed
result file.

## 1. Which lanes are in scope (DR4 measurement lanes)

Every folder of `closure_2026_12_02/` and `closure_2026_12_03/` that holds a `RESULT.md`, plus the release-day rows REL-WB,
REL-R and REL-MW of `closure_2026_12_03/DR4LED2_lane_ledger/LEDGER_2026-12-03_v2.md`. A lane is a **DR4 measurement lane**
if its result is a quantity computed from Gaia DR4 rows (pairs, quasars, giants, Cepheids, RR Lyrae, multiple-star tables,
sample variants). These classes are **out of scope**, each listed in INVENTORY.md with its reason:
- theory, action or premise lanes (no DR4 rows): ARA1, ARA3 (both folders), ARA4, ARA6, AZT1, FBR1, ISO1, JSS1, KAV1,
  KFP1, KME1, KVR1, LNG1, LNG2, LSR1, RPS1, RTG10, RTG13, STF1, STF2, L189Z1 (high-redshift data, not DR4), OORT1 (comets);
- a fit of the framework's own parameter: KAP1;
- re-scoring of predictions on other lanes' numbers: DR4HIS1, DR4HIS2;
- a combination of other lanes' numbers: DR4MJ1;
- forward models, forecasts, target lists, ledgers and process records: DR4TR1, DR4TS1, DR5F1, DR4TGT1, DR4LED2, DR4PAR1,
  DR4SF1;
- folders with no committed `RESULT.md` (CODEX_*; DR4EA1 and MWD1 have no result).
Any in-scope folder found by the inventory script and not named in this file is listed as such and goes into the note
only if it is a DR4 measurement lane by the definition above; the inventory says which and why.

## 2. What counts as already deposited

The published records are those with a receipt file holding a DOI: DR4RES1 v2.0 (`DR4RES1_record_v2_0.json`), DR4XA1
(`DR4XA1_record.json`), CLS1, DR5PRE1, ARA2, L189Z1 and the premise-A note (`DEPOSIT_RECORD.md`). For each in-scope lane:
- **DEPOSITED (note and archive)**: its `RESULT.md` is a member of a published record's archive manifest with sha256 equal
  to the committed file at HEAD, AND that record's note source (.tex) names the lane id or prints the lane's headline
  number. The headline token used for a lane whose id is not printed: DR4CS1 `1.0525` (shell gamma-hat, canonical).
  Release-day rows REL-WB / REL-R / REL-MW: their result files are members of the DR4RES1 v2.0 archive and their numbers
  are printed in its note (token `1.1375`, `1.1033`, `7.72`).
- **ARCHIVE ONLY**: the result file is in a published archive at equal sha256 but the note text names neither the id nor
  the headline token. The measurement is not stated in any deposited text, so it is **covered by this note**, and its
  section says that the result file is already inside that archive.
- **CHANGED SINCE DEPOSIT**: in a published archive but with a different sha256 than at HEAD: covered by this note (the
  later version is undeposited).
- **NOT DEPOSITED**: in no published archive and not named in any deposited note: covered by this note.
The proof cited for each lane in INVENTORY.md is the manifest file and key (or its absence) and the tex file and token.

## 3. The note

Title: "Gaia DR4: first measurements, registered and post hoc". Author line exactly as the deposited notes (Carl P.
Zimmerman, Briar Creek Tech). Page one: what the note is (a record of measurements the project made from Gaia DR4 and had
not deposited), the banner (AI-assisted; not peer reviewed; nothing here is adopted; kappa = 1/2 and 5.41 FITTED;
footings never pooled; no word here says data confirm, support, rule out or close anything), and the list of sections.

- **Part I, criteria frozen before the lane's DR4 data were read**: the lanes whose ledger class is REGISTERED.
- **Part II, post hoc or information only**: every other covered lane (ledger class POST HOC or AUDIT / TRANSPORT; lanes
  not in the ledger are placed by their own RESULT.md: POST HOC if it says so, otherwise Part II with its own status line).
Each section, in this order: the lane id and a plain title; the lane's own status line (verbatim); what was measured (plain
words, no number); the sample (verbatim quote); the method in two or three sentences (plain words; any number in them must
be in the result file); the result numbers with their errors (verbatim quotes); the lane's EXACT word (verbatim quote; a
NO WORD lane reports NO WORD with its reason, verbatim); the lane's own caveats and failed twins (verbatim quotes); the
result file path and its sha256; the commits (the origin/main commit that added the criteria file, the origin/main commits
that added and last changed the result file, each with its commit date). A file not on origin/main is marked LOCAL ONLY.

The only statement about priority: the date each result was committed (from git), and one fixed sentence that a
provisional web scan dated 2026-12-03 (`closure_2026_12_03/DR4LIT2_post_release_scan/SCAN.md`) reported finding no other
Gaia DR4 result on wide binaries, low-acceleration gravity tests or the Milky Way rotation curve, that its numbers came
through a summariser and are provisional, and that it did not search the other topics of this note. The word "first"
appears in the title only (and inside verbatim quotes).

## 4. Wording rules (checked by the audit on the free text, i.e. everything outside verbatim quotes)

Forbidden: confirm*, support*, rule(s/d) out, "close(s/d) the / it / this / that", favour*, prove*, evidence for, discover*,
detect* (as a claim), signal of, first (outside the title), "we were", priority. Every number in free text must appear in
the section's result file. Every all-capital token of two or more letters in free text must appear in the section's
result file or be one of: DR4, DR3, DR5, LCDM, RUWE, NSS, SB2, RV, PM, AU, kAU, ESA, TAP, DOI, PDF, LEAN, NO, WORD, SI.

## 5. The audit (`DR4FIRST1_audit.py`, own code; imports nothing of the kit)

Checks, all must pass: (a) every verbatim quote is found in the cited result file as it stands at the cited origin/main
commit (`git show <commit>:<path>`), after collapsing white space and removing markdown emphasis (`**`, backticks) from
both sides; (b) the same at HEAD; (c) every free-text number and capital token as in section 4; (d) no forbidden wording;
(e) Part I holds exactly the REGISTERED lanes and Part II the rest, each section's part equal to its ledger class or own
status line; (f) every cited commit exists, is on origin/main, touches the cited path, and its date is the one printed;
(g) the sha256 printed for each result file equals the file at HEAD; (h) the covered set equals the inventory's
not-deposited set exactly; (i) Lean literals equal the note's printed numbers, the certificate compiles with exit 0 and
no `sorry`, every theorem of the mutant fails; (j) the PDF text holds every section's word; (k) the archive equals its
manifest and every member equals its committed copy; (l) no home path, e-mail address or token string anywhere; (m) the
Zenodo metadata: new standalone record, creators / licence as DR4XA1's, related identifiers DR4RES1 v2.0, CLS1, DR5PRE1,
DR4XA1, the banner. Planted-error twins, each must make the audit fail: an altered number inside a quote; an altered word;
a moved label (a Part II section moved into Part I); a forbidden word in free text; a Lean literal off its number; a wrong
commit hash.

## 6. Lean (`DR4FIRST1.lean`, toolchain and project `fable_independent_2026/lean_2026`, `lake env lean`, Mathlib, norm_num)

For each covered lane, the arithmetic of each headline comparison the note prints, on the PRINTED numbers: a printed
sigma distance or ratio is certified consistent with its printed inputs under half a unit of the last printed digit of
every input and of the result (interval bounds); a printed threshold comparison of the lane's rule (for example d <= 2,
d >= 3, |z| < 2) is certified as an inequality on the printed number. Nothing about the physics, the code paths or the
twins. No `sorry`, no added axiom; no shared Lean project file is changed. The mutant negates every theorem and must fail
on every theorem (one error per theorem).

## 7. Publish (`DR4FIRST1_publish.py`), never run in publish mode by this lane

Refuses without `--owner-permission-recorded <path>`; for `--publish` the file must be committed at HEAD and name
DR4FIRST1 and Zenodo; build FINAL, audit PASS, files committed, no receipt yet. `--check` runs every other gate with the
network not used and the token not read, and reports the decision file's state. Token mechanism as DR4XA1's (helpers
imported from DR4REC1 only inside the publish path). A refusal test runs with sockets disabled.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
