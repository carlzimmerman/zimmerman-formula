# KIL1 FROZEN CRITERIA: a deposit kit (DRAFT, NOT PUBLISHED) for a note on isolation leakage in the KiDS isolated-lens sample

Committed alone, before any sources script, facts file, note text, audit or Lean file. Lane KIL1, 2026-12-04, asked for
by the coordinating session after a literature scan of 2026-12-04 (DR4LIT4) found no outside paper in the last two
weeks that tests an isolation selection with spectroscopic redshifts. The coordinating session's request is not the
owner's permission to publish anything. **DRAFT, NOT PUBLISHED: nothing is deposited, Zenodo is never contacted, no
token is read.** Publishing needs a separate owner decision, dated and committed by itself, that names KIL1 and Zenodo.

kappa = 1/2 and 5.41 FITTED. Footings (canonical / alt) never pooled. Rule 6 and P9 stay ADOPTED. Cold dark energy is a
gravitating field component, never a particle. Adopts nothing.

**Not blind.** Before writing this file I read the three source lanes' RESULT.md, DEPARTURES.md, FROZEN_CRITERIA.md,
json and out files, and ISO1 / CRL1 / TAE1's RESULT.md. Every number below is known to me. The note computes no new
measurement; it re-states the lanes' numbers and a few differences, ratios, sigma distances and fractions of them.

## 1. Scope

A standalone note of 4 to 5 pages for a weak-lensing reader who may not care about the record's framework. Its one
finding: B21's photometric "isolated lens" selection, as the record implements it, lets through lenses that are not
isolated, and the record's 0.5-1.1 Mpc excess of data over model shrinks to zero within its errors around host-free
lenses. Source lanes, all under `closure_2026_12_03/`, committed and identical at HEAD and on origin/main:

- `KSI1_kids_spectroscopic_isolation/` (DESI DR1 spectroscopic test of the isolation). Frozen word NO VERDICT; the
  word under the gates had they passed: NO POWER. Its readings are POST HOC information and are labelled as leads.
- `KSY1_kids_outer_systematics/` (measurement systematics; the photometric isolation ladder). The frozen code reads NO
  VERDICT (check K2); the words are read under its recorded departures D1-D9.
- `KSI2_where_the_gap_lives/` (the gap split by sky, brightness and redshift). POST HOC by its own statement.

Context only (definitions and the gate's frozen word; no new reading): `ISO1_g11a_isolation_selection/RESULT.md` (B21's
rule, the record's implementation W10, the 181,477 / 259,383 counts, G11a FAILS / FAILS), `CRL1_correlated_component_g11a/RESULT.md`,
`TAE1_turnaround_edge_g11a/RESULT.md`, and `closure_2026_11_19/LTP1_late_type_lensing_prediction/PREDICTION.md` (the
host-free definition). The published FBL1 receipt (`closure_2026_12_03/FBL1_form_b_lensing_note/FBL1_record.json`)
supplies a related DOI only.

Out of scope: every other gate row; the wide binaries; kappa; any rival model; any new measurement. If a number I want
is not in the three lanes' files it is left out and listed in the README under "not in the lanes".

## 2. What the note says, and what it does not

It says, in this order:
1. A first paragraph a lensing reader can use alone: B21's isolated sample (Brouwer et al. 2021, A&A 650, A113,
   arXiv 2106.11677, as ISO1 cites it), the record's implementation of it (W10), what was tested, and the findings in
   plain words with numbers.
2. Section 1, KSI1: the frozen word NO VERDICT and the would-be word NO POWER stated first; then, labelled as leads,
   the fraction of DESI-matched centrals that fail B21's rule at spectroscopic redshift (with KSI1's three caveats),
   the matched lenses' G1M reading against W10's, the satellites' signal ratio (the bite) and Delta_C.
3. Section 2, KSY1: G1M at each rung W10 / f20 / f30 / HF on both footings, each rung's Delta from W10 with its sigma,
   the HF drop and its significance, the null twin, the clean-measurement checks (T1 cross shear, T2 uniform randoms
   under D6, T3 jackknife errors, T0 reproduction), the per-bin data-only ratios (post hoc), and plainly that the
   frozen code reads NO VERDICT and the words are read under recorded departures (D1 K2 on the stacked bin, D2 the
   additive form, D6 uniform randoms).
4. Section 3, KSI2: each split's halves, their Delta and the word THE GAP IS THE SAME IN BOTH HALVES, the null split.
5. Section 4, what this does and does not show. Two readings at equal strength: (a) the isolated sample carries leaked
   satellites and hosted lenses (a data-side account); (b) the record's model under-predicts the signal of hosted
   lenses (a model-side account). The lanes do not separate them. G11a as a whole still FAILS on host-free lenses
   (G100 canonical and chi^2 on both footings, additive form), and no registered word and no gate count changes.
6. Section 5, framework context: what the model is (form B's G11a harness, ISO1's build, CENTRAL corner, R6cX), the a0
   law, kappa = 1/2 and 5.41 FITTED, the two footings never pooled; every footing-dependent number for both footings.
7. Limits and a not-blind statement; a table of lanes with criteria and result commits (origin and local twins, read
   by git); how to reproduce.

It does not say: that anything "confirms", "supports", "rules out", "closes" or "proves" anything (in the note's own
prose; a lane word is quoted in its exact frozen form even when it contains one of these, for example KSY1's lane word
A MEASUREMENT SYSTEMATIC CLOSES THE 0.5-1.1 Mpc GAP); that the data favour any model; "cold dark matter" or "CDM-like";
that a number is a prediction made before the data; that a registered word or a gate count changes; that this note
adopts, retires or recommends anything. The title and abstract make no claim beyond the lanes' words. Author block and
licence lines are FBL1's exactly; no other personal detail, no home path, no e-mail address.

## 3. The numbers carried, and where each comes from

Every value is read by `KIL1_sources.py` from the file named (json by key, out / md by regex), with the sha256 of each
source file written into `KIL1_facts.json`. Footing-dependent values are read for canonical and alt.

**KSI1** (`ksi1.json` unless stated):
- set sizes: W10, matched_any, M, C, S_sat, I, C_vetoed;
- G1M log A and (A - 1) / sigma of M, C, I and the null twin; W10's from `KSY1 ksy1.json` T4 W10;
- Delta_C, Delta_I at G1M with sigma; null-twin delta and sigma;
- bite ratio, sigma, z, n_sat; K2 values (per-cell 0.0215 from `ksi1.json`, stacked from `KSY1 ksy1_stage_recheck.json`);
- words: `words`, `words_if_checks_passed`;
- frozen thresholds from `FROZEN_CRITERIA.md`: the power floor (5,000), the 0.185 dex gap, the bite's 3 sigma, the
  1000 km/s and 3 Mpc of the veto;
- the RESULT.md sentence giving the 81 % and the three caveats (text).

**KSY1** (`ksy1.json` unless stated):
- T4 per rung and footing: G1M log A, (A - 1) / sigma, pass; Delta_G1M and sigma_Delta_G1M (ratio form, the frozen
  form); r_G1M_mean; HF additive (D2) grade: every group's log A and (A - 1) / sigma, chi^2, p; f30 additive chi^2, p;
- rung sizes from `ksy1.out` ("ISO1 build [..]: lenses ...");
- null twin Delta and sigma; T0 Q pooled and sigma, ratio means; T1 chi^2, p, amp, sigma (record and B21, G1M and G3M);
  T3 median ratio and the regrade's G1M; words (`words`);
- T2 under D6 from `ksy1_t2_d6.json`: amp_G1M, sigma, gap_G1M, f_rand, word, D6a; HF random-subtracted mean r;
- per-bin data-only ratios from `ksy1_perbin.out` (HF and f30, G1M and inner I, each with sigma);
- the frozen code's word (NO VERDICT) and the D1 stacked K2 from RESULT.md / DEPARTURES.md / `ksy1_stage_recheck.json`;
- the model's movement for HF at G1M (+0.05 dex) from RESULT.md.

**KSI2** (`ksi2.json`): each split's half labels, n1, n2, each half's G1M log A and (A - 1) / sigma per footing, Delta
and sigma per footing, word per footing, null split delta and sigma per footing.

**Context:** ISO1 RESULT.md: the B21 one-line rule (verbatim), 181,477 and 259,383, W10's window (10 Mpc), the f20 /
f30 windows, G11a's word FAILS / FAILS. LTP1 PREDICTION.md: the host-free definition (0.3 dex, R_h, 230 Mpc). KSI1 /
KSY1 FROZEN_CRITERIA.md: CFG519's leaked-satellite fraction 0.223 and B21's trusted 0.3 Mpc as the record transcribes
it. FBL1_record.json: FBL1's DOI. Commits: `git log` (criteria and result, origin/main and HEAD), as FBL1 does.

**Derived (computed by the build from the facts, each certified in Lean, each listed in the facts file under
`derived`):** C_vetoed / C; 1 - n_HF / n_W10; W10 minus M at G1M; Delta / sigma for Delta_C, Delta_I, each rung, each
split and each null; (bite - 1) / sigma; 2 sigma_Delta_I against the 0.185 dex gap; T2's 2-sigma bound over the gap;
set-size identities (M = C + S_sat; C = C_vetoed + I; n1 + n2 = W10 for each split). Sigma distances are computed from
the unrounded json values and printed to one decimal; where a lane's RESULT.md printed a different rounding (KSY1's
6.9 for the HF drop, from rounded inputs), the note gives the computed value and says the RESULT rounds first.

## 4. Checks

**Build** (`KIL1_build.py`): facts written; the note filled from the facts (no unfilled placeholder); TeX to PDF with
tectonic, cached resources only, network denied; the Lean certificate and its mutant (every theorem negated); an
archive of every file read plus each source lane's FROZEN_CRITERIA / RESULT / DEPARTURES, only files tracked at HEAD,
with a sha256 manifest. Ends "BUILD: FINAL" only if the PDF compiles, the certificate compiles and the mutant fails on
every theorem. The Lean files are compiled the way FBL1's `compile.txt` records (`lake env lean` from the repository's
Lean project, network denied); no shared Lean project file is edited.

**Audit** (`KIL1_audit.py`, output `KIL1_audit.out`):
- A1 build ends BUILD: FINAL;
- A2 every fact re-read in a fresh process from the sources equals `KIL1_facts.json`;
- A3 each source file's sha256 on disk equals the facts file's and its committed copy at HEAD;
- A4 every lane word string in the facts appears verbatim in that lane's RESULT.md, DEPARTURES.md or json;
- A5 every derived value recomputes from the facts;
- A6 every number the build printed appears in the PDF text as built; every decimal in the PDF text is a printed fact
  or derived value, or appears in a source file;
- A7 every Lean literal equals its fact; the certificate compiles (no error, no sorry); the mutant fails on every theorem;
- A8 page one carries the banner (DRAFT line is in the README, not the PDF), both KSI1 words, KSY1's frozen NO VERDICT
  and T4 word, the not-blind statement, "kappa = 1/2 and 5.41 FITTED" and "never pooled";
- A9 no forbidden string (section 2) in the note's own prose, PDF text or metadata (lane words removed first);
- A10 archive equals manifest; metadata is a new standalone record with creators and licence equal to FBL1's.

**Planted-error twins** (`--twin`, output `KIL1_audit_MUTATE.out`), each must fail at least one check: one number
changed (a fact); one word changed (a lane word); one sign flipped (a printed value in the PDF text); one source hash
changed; plus a forbidden word inserted in the prose and a Lean literal moved.

**Lean** (`KIL1.lean`, `KIL1_MUTATE.lean`, outputs `compile.txt`, `compile_MUTATE.txt`): theorems on the arithmetic the
note states: the set-size identities; the 81 % and 78 % fractions within rounding; I below the 5,000 floor; 2 sigma
Delta_I at or above 0.185; the bite's z below 3; Delta_C's sigma distance within rounding of its printed value; the
ladder's ordering W10 > f20 > f30 > HF at G1M on both footings; HF's G1M within 2 sigma and its Delta beyond -2 sigma;
the HF drop's sigma distance within rounding; the null twins within 3 sigma; K2 per cell above 2 % and stacked below;
T2's 2-sigma bound over the gap within rounding; each KSI2 split's |Delta| at most 2 sigma and its sizes adding to W10;
W10 minus M within rounding. It certifies the stated arithmetic only, nothing about the physics or the lanes' code.

**Publish** (`KIL1_publish.py`): refuses unless a dated owner decision file exists, is committed at HEAD and names KIL1
and Zenodo; FBL1's refusal logic otherwise. `KIL1_publish_refusal_test.py` exercises only the refusal paths, with
sockets disabled and token / credential / helper opens turned into errors; its output is committed. No real publish is
run.

**Commits:** this file alone; then the kit; then the audit output. Each message says DRAFT, NOT PUBLISHED. Every
departure from this file goes in `DEPARTURES.md` (append-only). No review is arranged by this lane; the coordinating
session arranges an independent review after the report.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
