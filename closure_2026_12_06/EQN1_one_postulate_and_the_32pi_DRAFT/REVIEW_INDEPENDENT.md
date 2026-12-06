MUST FIX 3, SHOULD FIX 8, NOTE 6

# EQN1 independent review (draft "One Postulate for the Galaxy Acceleration Scale")

Reviewer did not write the kit. Sources were read in the working tree and, where the working tree differs, with
`git show 5aec09fa8e:<path>` (the kit's pin). Numbers were recomputed with the reviewer's own script, not the kit's code.
The six items already found by the coordinating session, (a) to (f), are not repeated. The reviewer agrees with all six.
For (a), finding 1 below is a separate and larger problem in the same sentence.

## Findings

**1. MUST FIX. Section 7's list of failing gates is incomplete: it leaves out G2, the wide-binary gate, which FAILS.**
Text: "The framework still fails its own gates on outer cluster shear (FAILS), on galaxy-galaxy lensing beyond 0.5 Mpc
(...), on low-surface-brightness discs (FAILS), and on the joint ... \wordWB". The Zenodo description repeats the same
four items.
Why: the later record counts 5 FAILS: G0, G2, G10, G11, G13 (`closure_2026_12_05/RTS1_relativistic_theory_specification/FORM_B_RELATIVISTIC_THEORY.md`
lines 219 and 338-345; `closure_2026_12_04/GTL1_gate_table_in_lean/LEDGER.md` lines 36-37: "G2 ... FAILS ... gamma_v - 1 = 8.1e-6",
on both footings). The note does not name G2. It then says the DR4 wide-binary label is UNDECIDED. A reader will
conclude that the wide-binary question is open for the framework. In fact one wide-binary gate fails and the other is
undecided. Two further points:
- RTS1 says plainly "No registered prediction has come true" (line 347). The note does not say this.
- G8 passes only by a decision to grade causality by one global time; graded by the light cone it FAILS (RTS1 lines 213, 338-339).
For a section titled "what is and is not established", leaving these out reads as a better standing than the record's.
Smallest fix: replace the sentence (and the description's version) with the record's own count. For example: "By the
record's count (RTS1, by decision) the framework passes 10 of its 16 gates and fails 5: the action (rules 5 and 6 are put
in by hand), the wide-binary band G2, galaxy rows G10 (including low-surface-brightness discs), galaxy-galaxy lensing
beyond 0.5 Mpc, and the outer cluster shear. G15 (the Gaia DR4 wide-binary label) is NOT DECIDED. Causality passes only
when graded by one global time; graded by the light cone it fails. No registered prediction has come true." This also
removes the stale lensing number of item (a).

**2. MUST FIX. Section 6: "so nature has one free constant fewer" is stronger than the algebra allows.**
Text: "If the postulate holds, the cosmological constant and the galaxy acceleration scale are one constant seen twice,
Lambda = 32 pi a0^2/c^4, so nature has one free constant fewer." The Zenodo description has the same sentence.
Why:
- The one half was chosen by fitting a0. A relation whose coefficient was fitted to the quantity it "removes" does not
  reduce the number of free constants until the coefficient has an independent reason. The record says it has none
  (section 7).
- The tie to Lambda holds only on the canonical footing. On the alt footing a0 is tied to today's H0, not to Lambda
  (the note's own line after the table).
As written, the sentence is the strongest claim in the note, and it is the one most likely to be quoted.
Smallest fix: "If the postulate holds, on the canonical footing a0 is not independent of Lambda: Lambda = 32 pi a0^2/c^4.
Because the one half was found by fitting, this counts as one constant fewer only once the postulate has a reason, and
it has none yet."

**3. MUST FIX. Section 4: the error counts "0.87" and "1.99" disagree with the cited record's own figures, and the record's verdict word is not quoted.**
Text: "0.5 lies 0.87 errors above" (canonical) and "0.5 lies 1.99 errors above" (alt). The description says "does not
contain 0.5".
Why: `campaign_fresh_gravity/CFG493_kappa_combined/README.md` lines 11-12 (at the pin) say "Canonical: ½ sits at 0.80σ"
and "Alt: ½ sits at 1.63σ". The record's error is 0.099 dex, taken in log space (line 8: "log −10.107 ± 0.099 dex"). The
kit's figures are linear, (0.5 − κ)/σ_lin, using a symmetrised ±0.095 / ±0.078. The reviewer reproduces both:
- linear: 0.874 and 1.987;
- log: log10(0.5/0.417)/0.099 = 0.80 and log10(0.5/0.345)/0.099 = 1.63.
The record's frozen verdict on line 1 is "CONSISTENT ... BUT NOT DISCRIMINATING on both footings". The note's "does not
contain 0.5" is true for the ±0.078 linear range. Next to the record's 1.63σ and its CONSISTENT word, though, it misstates
the record. This is the opposite of rounding a miss into a hit, but it is still a public number that conflicts with its
cited source.
Smallest fix: quote the record's numbers: "0.5 lies 0.80 sigma (canonical) and 1.63 sigma (alt) away, on the record's
0.099 dex error; the record's verdict is CONSISTENT BUT NOT DISCRIMINATING on both footings; the alt ±0.078 range at one
sigma does not contain 0.5". Add CFG493 lines 11-12 to the facts.

**4. SHOULD FIX. The title's "Why the Constant Is 32 pi" can be read as a derivation.**
Text: the title, PDF and Zenodo.
Why: the note shows only that, given the postulate, 32 pi = 2^2 x 8 pi. A title saying "why" invites "derived". The
subtitle line on page 1 corrects this, but titles get quoted alone.
Smallest fix: "...: a0 = (1/2) c sqrt(G rho_Lambda), and How the Postulate Turns 8 pi into 32 pi" (or "Where the 32 pi
Comes From, Given the Postulate").

**5. SHOULD FIX. Section 6 answers "what this means for GR" without saying the record's law below a0 is not GR.**
Text: "The chain uses Einstein's equations and changes none of them ... Where accelerations are far above a0, nothing
changes."
Why: the chain itself changes nothing. But the note defines a0 (section 1) as the scale below which galaxy dynamics depart
from Newton's. GR alone, without unseen mass, does not produce that departure. The record produces it with a law (form B)
whose action is incomplete (G0 FAILS: rules 5 and 6 are not solutions of the action) and whose constraints act
instantaneously (light-cone reading FAILS). An astronomer could read section 6 as "GR plus this postulate explains galaxy
dynamics".
Smallest fix: add one sentence: "Below a0 the record uses a modified law that is not part of general relativity; its
action is incomplete (two rules are put in by hand), and its constraints act at one global time rather than inside the
light cone."

**6. SHOULD FIX. The horizon at 2L lies far beyond the cosmological horizon, and the note does not say so.**
Text: section 2 (ii)-(iii): "has a horizon at distance c^2/a behind it ... the acceleration whose horizon lies at twice
the vacuum length".
Why:
- Statement (ii) is correct in flat spacetime. In the observer's instantaneous rest frame, the Rindler horizon lies at
  proper distance c^2/a.
- But 2L = 2 sqrt(8 pi/Lambda) = 5.79 times the de Sitter radius sqrt(3/Lambda). HOLD1 S2 prints the same number:
  "r >= c^2/a0 = 5.79 c/H".
- At that distance spacetime is not Minkowski, so the flat-space Rindler picture is a formal way to restate the factor.
  It is not a physical horizon of our universe.
- An astronomer will spot this, and it weakens the claim that the horizon wording is "the exact statement of special
  relativity" applied here.
Smallest fix: after (iii), add: "2L is 5.79 de Sitter radii, beyond the cosmological horizon, so the flat-space horizon
here is a way of stating the length, not a horizon of our universe."

**7. SHOULD FIX. The no-drift prediction drops its condition in the description, and leaves the alt footing undefined.**
Text: the description says "a constant rho_Lambda means a0 does not drift with redshift; a measured drift would count
against the postulate." Section 5 says "(The alt footing uses today's rho_crit as a number.)"
Why:
- The PDF states the condition ("if rho_Lambda is constant"). The description's second clause does not.
- The record's position is that a0(z) follows sqrt(rho_DE(z)). Under evolving dark energy, a drift that follows
  sqrt(rho_DE(z)) is what the postulate predicts, not evidence against it. Only a drift that does not follow it counts
  against.
- On the alt footing, a0 built from rho_crit(z) would drift as H(z). Calling today's value "a number" makes alt
  untestable by drift without saying so.
Smallest fix:
- In the description: "a drift of a0 with redshift that does not follow sqrt(rho_Lambda(z)) would count against the
  postulate; for a true cosmological constant, no drift."
- In section 5: "the alt footing as used fixes a0 at today's rho_crit; whether it should follow H(z) is not decided."

**8. SHOULD FIX. The KDR4 Milky Way values leave out the record's own caveats.**
Text: "The Gaia DR4 Milky Way rotation curve (KDR4): best kappa = 0.580 ...".
Why: `closure_2026_12_02/KAP1_kappa_from_dr4_mw_curve/RESULT.md` lines 3-5 say: "A measurement made after the data, not a
prediction", "Self-built curve only; not independent of the theory's author", "Nothing here says the data favour the
framework". Those lines stand next to every value the note takes. "The Gaia DR4 Milky Way rotation curve" sounds like a
published Gaia product.
Smallest fix: "a rotation curve the author built from Gaia DR4 (not independent of the author; measured after the data)".
Add the stellar-mass envelope as in item (e).

**9. SHOULD FIX. Section 4 quotes the SPARC sub-row that passes, while the gate it belongs to fails.**
Text: "With the single fixed a0, the SPARC rotation-curve scatter is 0.0563 dex canonical and 0.0558 dex alt, against
the record's line of 0.0660 dex." The description repeats this.
Why: this is G10a (PASSES). G10 as a whole FAILS on both footings (GTL1 LEDGER lines 58-59 and 62-67):
- G10b (canonical) fails;
- G10c, the low-surface-brightness discs, fails;
- G10d, the X-ray ellipticals (+0.210 / +0.189 dex against 0.15), fails.
Placed alone in "Numbers", the passing sub-row reads as a headline success.
Smallest fix: append "(gate G10a; the galaxy gate G10 as a whole fails on other rows, section 7)". In section 7,
"low-surface-brightness discs" should become "galaxy rows (low-surface-brightness discs; X-ray ellipticals)".

**10. SHOULD FIX. Jargon for an outside astronomer.**
Text: these terms are never defined:
- "footing";
- "the record";
- "the framework" / "the framework's action";
- "gate";
- "menus", "factor 1" (section 2);
- "the joint where its clock field folds into the standing halo";
- the lane names KFP1, STR1, KVR1, KDL1, OCT1, HOLD1, CFG493, KDR4, K322;
- the closing banner "kappa = 1/2 and 5.41 FITTED ... Rule 6 and P9 stay ADOPTED".
"5.41", "Rule 6" and "P9" appear nowhere else in the note.
Why: page 1 is otherwise clear, but sections 2, 4 and 7 cannot be read without the repository.
Smallest fix: add a four-line glossary under the page-1 disclaimer:
- "the record" = the author's public research repository (link);
- "footing" = which density goes under the square root;
- "gate" = a pass/fail test frozen in advance;
- "the framework" = the author's modified-gravity theory ("form B").
Also:
- In section 7, say once that the six names are internal search labels with their verdicts.
- In section 2, drop "menus ... factor 1" or write it as "earlier searches in the record already tried a horizon at L
  (which gives kappa = 1)".
- Explain the banner in one clause, or move it to the archive README.

**11. SHOULD FIX. The relatives table and the novelty sentence rest on search summaries, and the caveat is buried.**
Text: "We have not found this coefficient or this postulate elsewhere; searches of 2026-12-06 and the record's own
surveys; coefficients as quoted in search summaries ...". The rows: Milgrom arXiv:2001.09729; Verlinde (2016)
arXiv:1611.02269; logotrope paper (2026) arXiv:2603.21302; Blanchet and Marsat (2011) arXiv:1107.5264.
Why:
- The reviewer had no web access and could not check any arXiv row.
- On the reviewer's reading of the kit, all four rows rest only on a search summary. Blanchet-Marsat also has the
  record's ledger row K322. Its quoted words match the pin, `KAPPA_ATTEMPTS_LEDGER.md` line 395 at 5aec09fa8e, but the
  ledger is the record's reading, not the paper's.
- The logotrope row (a 2026 arXiv id, "a0 ~ cH0/4") is the least checkable.
- The caveat sits in a run-on sentence (item (b)) that a reader will skip.
- The novelty claim matters, because Milgrom's a0 = cH0/2pi is numerically close: kappa = sqrt(8 pi/3)/(2 pi) = 0.461 on
  the alt footing and 0.557 on canonical. CFG493 line 11 puts that form at 1.27σ, as consistent as one half.
Smallest fix:
- Open each arXiv paper and check its row before deposit, or put "(from a search summary; not checked against the paper)"
  in each such row.
- Scope the novelty sentence: "In the sources we searched (summaries, not full reading), we did not find ...".
- Add one line to the table: "Milgrom's cH0/2pi corresponds to kappa = 0.461 (alt) / 0.557 (canonical), which present
  data do not separate from one half."

**12. NOTE. The kit's commits sit on a local branch that does not contain the pin.**
`git merge-base --is-ancestor 5aec09fa8e HEAD` is false. The local main and origin/main have been parallel histories since
2207a1df48 (2026-11-12), with duplicate commits (local 6891d85103 against origin 5aec09fa8e for HOLD1; their trees differ
in 79 files). In the working tree:
- the kappa ledger has 848 rows (origin: 859);
- K322 is at line 394 (the note says 395, correct at the pin);
- the June DOI is at README line 963 (the note says 962, correct at the pin).
The kit README states the divergence and why origin was used. So the note's line numbers are right for public readers.
But pushing this kit is not a fast-forward, and anyone checking the lines in the local tree will be one line off. Settle
the branch state before any push. (Not a text fix.)

**13. NOTE. CFG493's law-definition systematic is bigger than the footing gap.**
CFG493 line 18: switching the kernel moves kappa_Lambda from 0.417 to 0.489, a shift of 0.06-0.09 dex. That is larger
than the 0.082 dex footing gap and the distance to one half. One clause in section 4 would make the "cannot tell the
footings apart" sentence fuller: "the choice of interpolating function alone moves kappa by 0.06-0.09 dex".

**14. NOTE. The boxed Lambda form holds on the canonical footing only.**
The box shows a0 = c^2 sqrt(Lambda/32 pi) with no footing beside it. The footing appears only after the table ("the
relation to Lambda itself is the canonical footing's"). A short tag in the box or directly under it would stop a reader
from taking the alt a0 = 1.1312e-10 as c^2 sqrt(Lambda/32 pi).

**15. NOTE. "c^2/a0 = 5.79 c/H on both footings": H is not defined per footing.**
Section 8 cites HOLD1's statement. The identity holds with H^2 = 8 pi G rho/3 for each footing: H_Lambda on canonical,
H0 on alt. With H = H0 on canonical, c H0/a0 = 7.00, not 5.79. Say "with H^2 = 8 pi G rho/3 on each footing".

**16. NOTE. The record a0 values come from a line that begins "pooled:".**
TCN1 `RESULT.md` line 5 reads "pooled: canonical a0 = 9.3603e-11, alt a0 = 1.1312e-10". A reader who follows the source
sees "pooled" next to a note that says footings are never pooled. (The word there seems to mean something else.)
Consider citing VNT1's check K4 or another line for the same two values.

**17. NOTE. Lean: two hypotheses are unused.**
In `a0_sq` and `chain`, the hypotheses hG and hρ are not used. The linter is switched off. This is harmless, and the
statements are as the note says.

## Verified and found correct

- **Recomputed independently in SI: 22 numbers.** All agree with the kit to the printed digits.
  - From c, G, Mpc, H0 = 67.4 and Omega_Lambda = 0.6847: rho (5.8424e-27 / 8.5329e-27); L (4.8009e26 / 3.9726e26 m);
    L in Gly (50.75 / 41.99, printed 50.7 / 42.0).
  - a0 by c^2/(2L) and by c^2 sqrt(Lambda/32 pi) (9.36032e-11 / 1.13120e-10, matching TCN1's record values).
  - 8 pi G rho/c^2 (1.09043e-52 / 1.59257e-52); 3 H0^2/c^2 = 1.59257e-52.
  - Footing ratio 1.2085 (printed 1.209), 0.0822 dex; half gap 0.0411 dex = 9.9 % ("about 10 %").
  - c H_Lambda/a0 = 5.7888 = 2 sqrt(8 pi/3); c H0/a0 = 7.00 (canonical) and 5.79 (alt).
  - v/c = sqrt(5)/3 = 0.74536.
  - 0.5 above CFG493: 0.874 / 1.987 linear (but see finding 3).
  - Floor 0.0385 dex = 9.27 % (printed 9.3).
  - "Combined errors more than twice the half gap": 0.099 dex against 0.082. True.
- **Physics.**
  - The Rindler statement (ii) is correct as flat-space special relativity: horizon at proper distance c^2/a behind the
    observer.
  - The 0.7454 c figure is correct: gamma = 1 + aL/c^2 = 3/2 at a = c^2/(2L), so v = sqrt(5)/3 c.
  - Every line of the chain is correct, units included: rho_Lambda = Lambda c^2/(8 pi G) in kg m^-3 with Lambda in m^-2;
    L^2 = 8 pi/Lambda; a0^2 = c^4 Lambda/(32 pi). 32 pi = 2^2 x 8 pi.
  - H_Lambda = c sqrt(Lambda/3) has units s^-1. Correct.
- **Sources at the pin.** Every read value and quoted phrase matches its cited path:line:
  - c, G, H0 and Omega_L (VNT1 7-10);
  - TCN1 5;
  - KFP1 3, 44, 45;
  - CFG493 8, 9, 15;
  - KAP1 11, 12, 21;
  - GTL1 3, 60, 61;
  - STR1 3, KVR1 3, KDL1 1, OCT1 1, HOLD1 1, 16, 17;
  - ISO1 45, KME1 108;
  - ARA3 TABLE 39, 56, 59, 64;
  - K322 (395 at the pin);
  - PAS DOI and title;
  - KHS1 DOI, title and creator;
  - June DOI and title (README 962 at the pin).
- **The two Zenodo DOIs.** 10.5281/zenodo.24752747 (PAS, `DEPOSIT_RECORD.md` line 5) and 10.5281/zenodo.24827962 (KHS1,
  `KHS1_record.json` line 4) match their files. The June record 10.5281/zenodo.20670670 matches README line 962 at the pin.
- **Lean.** `EQN1.lean` compiles (exit 0, about 28 s) with no `sorry`, `admit` or `axiom`.
  - `a0_sq`: given c, G, rho, L > 0, a0 = c^2/(2L) and G rho L^2 = c^2, it proves a0^2 = c^2 G rho/4.
  - `chain`: it adds Lambda = 8 pi G rho/c^2 and proves both a0^2 = c^2 G rho/4 and Lambda = 32 pi a0^2/c^4.
  - `thirty_two_pi`: it proves 32 pi = 2^2 x 8 pi.
  - All three match the note's text. The mutant output shows 4 errors, with goals such as 32 = 16 and pi*32 = pi*16.
- **Honesty checks that pass.**
  - The description's first sentence says postulate, not derivation, and FITTED.
  - The footings are never averaged or pooled in the text.
  - The alt 0.345 ± 0.078 is not rounded into a hit.
  - "Neither wording is derived" and "Lean checks the algebra, not the physics" are present.
  - The section 5 statement that present measurements cannot separate the footings is correct.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
