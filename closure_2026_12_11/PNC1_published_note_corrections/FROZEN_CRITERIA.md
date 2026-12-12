# PNC1 — FROZEN CRITERIA: corrected new-version kits for the published notes SPN1 and FCN1

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L*
FITTED; footings never pooled. **Nothing is published by this lane.** Publishing a new version needs Carl's go in
the lead chat, and the lead runs it.

Committed alone, before any PNC1 Lean file, script, kit file or result.

## Why

PNF1 (criteria 5b0aca9633, result fdc57dabc0, lane folder `closure_2026_12_11/PNF1_published_note_fidelity/`)
read every Lean-backed sentence of the three published notes against the Lean at each note's pin and found
sentences that say more than the Lean proves. This lane prepares corrected new-version kits for two of them:

| note | DOI (version 1) | v1 kit folder | v1 pin |
|---|---|---|---|
| SPN1 spine note | 10.5281/zenodo.25063948 | `closure_2026_12_10/SPN1_derivation_spine_note_DRAFT/` | 5c381e3395 |
| FCN1 full-chain note | 10.5281/zenodo.25078451 | `closure_2026_12_10/FCN1_full_chain_note_DRAFT/` | af8bf7031e |

BHN1 (10.5281/zenodo.25096659) is out of scope: another lane (BHS1) handles it. This lane touches no BHN1 file.

## Input entries (PNF1, lead's grades), each to be corrected

SPN1 (first reading `PNF1_SPN1.md`, second `PNF1_SPN1_PASS2.md`):

| id | PNF1 entry | v1 place | gap |
|---|---|---|---|
| S-ALL | 45, 77, 56, 58 (controls 56, 58) | rows S9, S13a, S13c; lines 183-185 | classes asking a(t) > 0 and the equations at every real t; no universe with matter and rho_L >= 0 is a member; not said |
| S-S15 | 62 | row S15 | rule 5 (a postulate) plus arithmetic, printed PROVED without saying so |
| S-S13b | 57 | row S13b | algebra on expressions taken from computer algebra (QX17B), not derived from the clock action |
| S-S13d | 59 (and 26) | row S13d; lines 84-85 | the cold component's w, sound speed and velocity parameter set to 0 by definition |
| S-S14a | 60 | row S14a | "QUMOND well posed" is the scalar inequality (y nu)' > 1 |
| S-NULL | 86 | lines 203-205 | the no-go covers one isotropic linear null g_N = -c x |
| S-UNIQ | 79 | lines 188-190 | `stationary_unique` also asks C^2 and grad phi != 0 on the whole closed box |
| S-SLAB | 94 | lines 238-241 | slab and cylinder start from the QUMOND-form (curl-free) relation |
| S-TIE | 15 | lines 55-62 | the tie a0 = kappa c sqrt(G rho_DE) shown under "everything downstream is a theorem"; it is postulates P5-P7 |
| S-KAPPA | 21, 44 | line 73; row S8e | "nothing fixes kappa" is a reading, not a theorem |
| S-DEF | 26 | lines 84-85 | premises also enter as definitions |
| S-ND | 54, 61 | rows S12c, S14b | NOT DECIDED in PNF1: parameter ranges of the Lean statements |
| S-ABS | headline | abstract | "26 steps are PROVED" counts S9, S13a, S13c without their restriction; "every open gap is named" is false |

FCN1 (first reading `PNF1_FCN1.md`, second `PNF1_FCN1_PASS2.md`):

| id | PNF1 entry | v1 place | gap |
|---|---|---|---|
| F-JC | 3, 17, 36, 65, 89 (and 14, 64) | abstract, box, sections | the Jeans block's Lean is on A4/A6's carrier Lagrangian (auxiliary chi, quadratic law part); its identification with the displayed 1+1 Lagrangian is an unnamed cited step |
| F-JS | 14, 64, 65 | box; Jeans section | every Jeans conjunct assumes rho_b = -N0 (uniform-source subtraction) |
| F-SK | 13, 60, (3, 89) | box; screen section | the kernel's origin is computer algebra (SKY1); Lean proves the algebra of a given kernel |
| F-IND | 57, 58 | independence sentences | proved for `Core` with a point-mass sphere and a matter-free all-time background, not for the full premise list |
| F-OL | 41 | background section | Lean has rho_L(0)/rho_crit(H0); the identification with the measured Omega_Lambda is a hypothesis |
| F-PG | 71 | black-hole section | the covariant equations are evaluated between the horizons, 0 < f < 1, off the axis |
| F-EFE | 6, 44 (lead: FAITHFUL; sentence to add) | box; background status | add: `FEQ1.premise_link` (the premise is the action's metric equation plus baryon dust minus the stiff remainder) |
| F-ND | 2 | abstract | NOT DECIDED: "the Jeans relation" in the abstract; graded alike with 14 |

## Rule for every printed sentence of a v2 note

Every sentence of a v2 note that asserts a mathematical statement as proved, checked or derived in Lean does one of:

- **(a)** cite a Lean declaration, by full name, that is built from source at the v2 Lean pin with only Lean's three
  axioms (`propext`, `Classical.choice`, `Quot.sound`) or fewer, whose hypothesis classes are named in the sentence or
  its section, each class shown non-empty by a named witness (or disclosed as empty / degenerate where it is); or
- **(b)** be reworded to state exactly what is proved, with the assumptions named.

(a) is chosen wherever a record lane at origin now proves more than v1's pin did. Candidates, to be read in source
before use: FPC1 A13 (`FPC1A13.EinsteinFRWOn` with `rhoL_const`, `dust`, `expansion`, `a0_const` on an open time set,
witness `consistentOn_matter` with matter and rho_L > 0; `no_global_matter`), NVA1 (`NVA1.A2.empty_bg_matter_lambda`,
`NVA1.C1.w_lambda_const_of_einstein`), FEQ1 (`premise_link`), SRA1 and TPS1 (the static reduction's status). No
declaration is cited at a strength its statement does not carry; a newer result that only narrows a cited step is
stated as narrowing it, not as closing it.

**ContDiff levels.** Every hypothesis class read for this lane is checked for `ContDiff ℝ ⊤` (analytic in the pinned
Mathlib) versus `ContDiff ℝ ∞` (smooth) or a finite level; any analytic-level class cited is named as analytic.

## Lean of this lane (statements frozen here)

Module `PNC1_NonVacuity.lean` (namespace `PNC1`), compiled from source:

- **N1 `PNC1.bianchi_route_no_dust`.** For every `a a' a'' ρL ρL' ρm ρm' : ℝ → ℝ` and `k ≠ 0` meeting every
  hypothesis of `ELV1.FRW.lambda_const_of_einstein` with dust rest (`pm = fun _ => 0`), together with `0 < ρm 0`
  and `0 ≤ ρL 0`: `False`. (The Bianchi-route class of S9 holds no flat FRW universe with dust and non-negative
  rho_Lambda; any sign of k.)
- **N1w `PNC1.bianchi_route_nonempty`.** The same class (without the two sign conditions) has a member: the record's
  witness `NVA1.C1.w_lambda_const_of_einstein` applies (cited), or an explicit member built here.
- **N2 `PNC1.background_no_matter`.** For `B : DRV1.Background G H0 X`, `0 < G`, `0 < 1 + X`, `0 < B.n 0`,
  `0 ≤ B.ρL`: `False` (through `NVA1.A2.empty_bg_matter_lambda`; S13a's and S13c's structure-level class).
- **N3 `PNC1.interval_matter_member`.** There is `tb < 0` and `E : FPC1A13.EinsteinFRWOn (Set.Ioi tb) 1 1 (541/100)`
  with `E.n 0 = 1`, `E.ρL 0 = 1`, `0 < E.n t` on the interval, and for every t in it the conclusions of
  `E.rhoL_const`, `E.dust`, `E.expansion` and `E.a0_const` (the interval route of S9, S13a, S13c holds a matter
  universe with rho_L > 0).
- **N4 `PNC1.comoving_member`.** `DRV1.conserved_comoving` (S13a's class without a Friedmann equation) applies to
  a = exp, n = exp(-3 t) (non-empty; no big bang in it).

Twins (each must FAIL to compile, on the content, each with a control that compiles): T1 N1 without `0 < ρm 0`;
T2 N2 without `0 < B.n 0` (de Sitter is then a member); T3 N3 with `E.n 0 = 2`.
If N1 or N2 is false as frozen it is reported STATEMENT FALSE; no statement is weakened without a departure.

Word for the Lean block: **CLASSES EXCLUDE MATTER UNIVERSES; INTERVAL ROUTE HOLDS ONE** / **STATEMENT FALSE** /
**NOT PROVED**.

## Kits

For each note a new folder next to v1's, `closure_2026_12_10/SPN1_derivation_spine_note_v2/` and
`closure_2026_12_10/FCN1_full_chain_note_v2/`, made by copying the v1 kit folder; the v1 folders are not edited.

- **Two pins.** The record pin stays v1's (5c381e3395 for SPN1, af8bf7031e for FCN1): every number and word v1 read
  from the record is read again at that pin, so v2 corrects sentences and does not re-grade the record. (The record
  has moved since; v2 says so in one sentence and does not report later tallies as its own.) The **Lean pin** is
  origin/main when the kit is built: every Lean declaration the v2 note cites is compiled from source at the Lean
  pin into an empty folder (the record's own build folder off the path), with `#print axioms` for each.
- **Erratum paragraph** before section 1: what v1 said, what is corrected, which abstract claims change.
- **Cited list** `<NOTE>v2_Cited.lean`: every Lean declaration the v2 note names or rests on (the names PNF1 mapped
  the note's entries to, plus the new ones), by full name; an unknown name stops the build.
- **PDF and archive**, each built twice and identical, md5 printed; tectonic with SOURCE_DATE_EPOCH 2026-12-11.
- **Zenodo metadata** for a new version: `related_identifiers` with `isNewVersionOf` the v1 DOI, version "2.0", the
  description carrying the erratum; **publish script in dry-run only** (prints the planned calls, sends nothing; any
  real publish stays gated on a committed decision file and is the lead's to run).

## Audit (per kit), and its twin

The v1 audit checks A1-A11 (A1-A14 for FCN1) re-run on v2 with the record pin, adapted only where v2 adds text,
plus:

- **B1 corrections.** A table `<NOTE>v2_CORRECTIONS.tsv` with one row per input entry above: the v1 phrase that made
  the gap (must be absent from the v2 PDF text, unless the row says it is kept with a qualifier), the v2 phrase (must
  be present), and the Lean names it cites (each must be in the rebuild's axiom report with at most the three
  axioms). Every input entry has a row.
- **B2 names.** Every Lean name printed in the v2 note is in the rebuild's axiom report.
- **B3 erratum.** The erratum paragraph is on page 1 and names every corrected id.
- **B4 hygiene.** No home paths, usernames or e-mail addresses; no chat quotations; "Carl's decision (2026-12-11)"
  for the decision; textbook and literature authors cited only as sources of equations.
- **B5 metadata.** `isNewVersionOf` the v1 DOI; title equals the note's; description phrases equal facts.
- **B6 sentence-against-Lean reading.** One independent reader (a fresh agent with no draft of the corrections'
  reasoning) reads every sentence of the v2 note that the erratum lists, and the abstract, against the Lean at the
  Lean pin, opening every declaration and listing each hypothesis; any STRONGER IN PROSE is fixed before the final
  build and recorded as a departure.

Twin (`--twin`): the v2 source with one v1 sentence restored (the S9 / all-time sentence for SPN1, the Jeans status
sentence for FCN1) must make B1 FAIL. AUDIT PASS needs every check PASS and the twin caught.

## Words (per note)

- **CORRECTED KIT BUILT** (audit PASS, twin caught, rebuild clean), with: the list of what changed, and for each
  abstract-level claim **UNCHANGED / NARROWED / REMOVED**.
- **KIT NOT BUILT** (named failure).

## Limits

- Sentences against Lean statements only; numbers, data and gate words of the notes are not re-read beyond v1's
  audit.
- The record words are v1's pin; the v2 notes do not report the record's later tallies as their own.
- A single independent reader may still miss an unstated hypothesis.
- No file of DRV1, ELV1, ELV2, PNX1, FPC1, NVA1, FEQ1, SRA1, TPS1, BHS1 or BHN1 is edited; the lakefile is not
  edited (lane modules are compiled by the lane's own script).
- Peak resident memory kept to 4-6 GB (one Lean process at a time).
