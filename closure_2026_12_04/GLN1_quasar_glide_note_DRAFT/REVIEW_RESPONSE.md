# GLN1 response to the independent review and the second reference check (DRAFT, NOT PUBLISHED)

Review: `REVIEW_INDEPENDENT.md` (origin b7e1302c13; not edited). Reference check: `closure_2026_12_04/GLN1C_reference_check/REFCHECK.md`
(origin f96a77570a; PROVISIONAL). Departure D1 (committed alone first) records what changed in the frozen criteria. New pin
b7e1302c13; every source unchanged since 38e43279fa (checked by `GLN1_sources.py`). Zenodo not contacted; no token read.

**Tally: 27 findings. MUST FIX 4 of 4 applied; SHOULD FIX 13 of 13 applied; OPTIONAL 10: 9 applied, 1 declined (O25,
reason below). Reference check: the one DIFFERS applied; the sign and five diacritics restored; labels from its verdicts;
the six NOT READ fields listed in the README.**

| # | class | what was done |
|---|---|---|
| 1 | MUST | New section 1 "Disclosure of interest" (coordinating session's corrected brief): QAC1's frozen labels verbatim from `qac1_dr4.out` (form B EXCLUDED, LCDM predicted halo CONSISTENT, like for like PREDICTED HALO PREFERRED, A1 LEVEL; both calibrations), QAC1's red-team reading, DR4MJ1's reason, its "Disclosed plainly" sentence, its words (LEVEL / LEVEL), odds (2.9 / 5.6 to 0.039 / 1.5) and statement; "the authors' framework is affected by which reading holds; this note decides between none". Status paragraph points to it. Audit A17; twin T-q. |
| 1 (D2) | MUST, 2026-12-04 | Metadata description corrected under D2: "The note compares no theory of gravity" replaced by a disclosure pointing to section 1, with QAC1's frozen labels and its red-team reading. Audit A18; twin T-u. |
| 2 | MUST | Table 1 gains the earlier record error (DR4MWV1 / MWB1 detail, 229.15 +- 9.80 km/s, read from BLIND_RERUN.md): 2.081 +- 0.178, +28.2 %, M 3.2, F 2.7 sigma, equal to QAC1 RED_TEAM.md's 3.2 / 2.7 (Lean). Section 3 says why the errors differ (bootstrap mixing two regimes against six bracket half-ranges). README corrected ("from memory" was wrong). |
| 3 | MUST | Section 4 and Table 1 say no treatment contains a large-scale astrometric systematic; a table row gives the only sizes (DR4 - DR3 +0.286, 50 % of row 1; EDR3 to DR4 0.78 uas/yr = 0.359e-10, 79 % of the printed-expectation row); S kept only in the table, labelled as omitting MWD1's systematic. Summary, abstract and metadata lead with the per cent range and the M / F sigma range over both errors (20.6-28.2 %, 2.7-6.9 sigma), with DR4 minus DR3 in the same sentence. |
| 3 (D2) | MUST, 2026-12-04 | Metadata description corrected under D2: the sigma range is over M and F and the two circular-speed errors (no S), with the 50 per cent shift and the no-systematic clause in the next sentence. Audit A18. |
| 4 | MUST | QAC2 quoted as NO WORD; 4 of 17 powered, named (one ecliptic band, the brightest magnitude third, two error thirds), no latitude band or hemisphere powered; colour / redshift splits not available; "show no part that carries the excess" and "no powered split differs" removed. |
| 4 (D2) | MUST, 2026-12-04 | The first revision removed the sentence from the note only; the metadata description still carried it. Corrected under D2: the description now gives QAC2's NO WORD with 4 of 17 powered, none a latitude band or hemisphere, largest |z| 1.84. Audit A18; twin T-t. |
| 5 | SHOULD | Section 3 "The two frames": Theta0 + V_sun 248.54 against v_y 247.30 (1.24 km/s) and peculiar speed 17.49 against 12.24 (5.25 km/s) make the 6.49 km/s gap (Lean); reading (c) corrected. |
| 6 | SHOULD | Section 7 rewritten as each source's own verdict: EDR3's agreement statement with 7.33 +- 0.51 against 6.98; ICRF3's lower maser values; MacMillan et al.'s "close to"; Titov & Krásná's three expectations and QAC4's note that they did not flag an excess; Kouvelis et al. moved to reading (a). |
| 7 | SHOULD | The printed expected X range (6.89-7.17) added: record +17.4 to +22.2 %, Collaboration +18.0 to +22.8 % (summary and section 4; Lean). |
| 8 | SHOULD | Both further clauses of the Collaboration's EDR3 statement printed (they believe DR4 systematics smaller; conclusions attribute the difference mainly to EDR3); reading (a) no longer implies they suspect DR4. |
| 9 | SHOULD | Put to a person in the README ("Sect. 4 of" against QAC4's Sects. 3.1-3.5 and REFCHECK.md's Sect. 3.1). |
| 10 | SHOULD | References grouped in the text as inputs of the printed expectation [16, 19, 22], context and companion paper; [15] says QAC3 read it in parts and QAC4's label refers to one sentence. |
| 11 | SHOULD | Akhmetov et al. printed as an amplitude, beside the components: +16.6 %, 6.0 sigma (QAC4) and +23.1 % against the record's; the summary's range is said to cover the X components. |
| 12 | SHOULD | "chosen in the kit's criteria after all the numbers had been seen". |
| 13 | SHOULD | "Each of the three toy reflex populations lowers g_R", with QAC2's toy caveat quoted. |
| 14 | SHOULD | A12 now covers every value: json values by the audit's own key map (all json keys), markdown / text values against a hand-written table of verbatim source contexts with the value marked (106 entries), and fails on any value covered by neither. Twins T-n (HNU's half-range read for v_y) and T-o ((alpha, delta) as (l, b)) bite. |
| 15 | SHOULD | The "another question" cases use the committed KIL1 decision inside closure_2026_12_04/ and reach the line check; a case outside the folder added; the refusal test and README state the guards' in-process scope. |
| 16 | SHOULD | Julian-year item dropped; reading (c) carries the frame difference with its size. |
| 17 | SHOULD | "moves by 0.10 at l_max = 1 and by at most 0.024 for l_max 2 to 8" (Lean). |
| O18 | OPTIONAL | Applied: g_phi and a_z beside the printed Y and Z ranges and the Collaboration's, with "QAC3's axis names; signs as read" (PROVISIONAL). |
| O19 | OPTIONAL | Applied: Bovy's R0 8.275, Reid et al.'s 8.15, and "no R0 stated" for the four recent values. |
| O20 | OPTIONAL | Applied: shares named (50 % of the full-sample difference; 47 % and 59 % for the same-source DR4 value against the two expectations); DR3 alone +9.4 %, 1.3 sigma above the printed value. The reviewer's 63 % is not reproduced: 0.286 / (2.701 - 2.212) = 59 %. |
| O21 | OPTIONAL | Applied: 2,838 five-parameter sources in QAC1; the Collaboration's six-parameter sample stated. |
| O22 | OPTIONAL | Applied: quoted fragments rewritten; "in the pages QAC4 read". |
| O23 | OPTIONAL | Applied: theorem renamed `contamination_shifts_negative`. |
| O24 | OPTIONAL | Applied: MWD1's word NO VERDICT (DISTANCE SCALE) and its 0.39 km/s distance bracket at R0. |
| O25 | OPTIONAL | **Declined.** A `git fetch` inside the audit would contact the remote whenever the publish gate or the refusal test runs the audit. Instead the audit prints (to its standard output, not to the committed GLN1_audit.out, which the publish gate requires to be committed as on disk) the origin/main commit it compared with, and the README asks the owner to fetch before the pre-publication audit. |
| O26 | OPTIONAL | Applied: the lanes table cites the commit whose blob was read (QAC1 RESULT.md d0c6e2e6b4, with the red team). |
| O27 | OPTIONAL | Applied: "the record" defined in the status paragraph. |
| RC | ref check | Akhmetov et al.: "may reflect the non-axisymmetric structure of the Galactic gravitational potential", the LMC named (twin T-r); Sgr A* -6.411 mas/yr (twin T-s); Krásná, Schönrich, Põder, Píška, Korzyński; each label "second check: read on two pages / read on two pages, both arXiv / read on two pages except the [NOT READ field] (read on one page); first look-up: [QAC4's]" (A14 against both files; twin T-p); REFCHECK.md pinned (f96a77570a, on origin/main). MacMillan et al.'s source wording ("maser proper motions and parallaxes" against Crossref's "astrometric measurements") dropped from the note; numbers kept. |

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
