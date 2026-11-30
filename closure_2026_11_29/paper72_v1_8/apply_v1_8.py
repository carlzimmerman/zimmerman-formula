#!/usr/bin/env python3
"""Apply the version 1.8 edits to PAPER72's TeX source and to its audit script, in place.

Version 1.8 folds in what happened on 2026-11-29, after version 1.7 was deposited (DOI 10.5281/zenodo.24249046): the
owner's adoption of rule 6 as the law unscaled inside the third caustic (a rule, not a derivation and not a pass) and
his confirmation of it; the form stated with its six rules; the census of the scorecard's 45 rows under the adopted
rule (RSC1); the re-grades of the eight rows that had not been graded with its layout (RGD1, RGE1, RGK1); and the
placement of the scorecard's words for the adopted form on the owner's decision (SWA1). No lane's label changes.

Every edit is anchored on an exact string of the version 1.7 source; if an anchor is missing or not unique nothing is
written. The script refuses to run on a source that is already version 1.8. It computes no number of the theory: every
number in the inserted text is quoted from a committed file, and the audit entries added here check each one. The only
values it reads are the counts of theorems in the four Lean certificates, which the audit recounts.

Run from anywhere inside the repository:  python3 apply_v1_8.py
kappa = 1/2 FITTED; not theory closed. Adopts nothing.
"""
import os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
PAP = os.path.join(ROOT, "qwen_claude_field_theory", "papers_2026")
TEXP = os.path.join(PAP, "PAPER72_law_with_cold_dark_energy_counted_once_2026.tex")
AUDP = os.path.join(PAP, "PAPER72_audit.py")
tex = open(TEXP, encoding="utf-8").read()
aud = open(AUDP, encoding="utf-8").read()
if "Working note (PAPER72), version 1.8" in tex:
    sys.exit("source is already version 1.8; nothing done")


def once(text, anchor, new, what):
    n = text.count(anchor)
    if n != 1:
        sys.exit(f"ANCHOR ({what}) found {n} times; nothing written")
    return text.replace(anchor, new)


def after(text, anchor, add, what):
    return once(text, anchor, anchor + add, what)


def before(text, anchor, add, what):
    return once(text, anchor, add + anchor, what)


def theorems(lane, name):
    p = os.path.join(ROOT, "closure_2026_11_29", lane, name + ".lean")
    if not os.path.exists(p):
        sys.exit(f"Lean certificate missing: {os.path.relpath(p, ROOT)}; nothing written")
    return len(re.findall(r"^\s*(?:theorem|lemma)\s", open(p, encoding="utf-8").read(), flags=re.M))


NT = {k: theorems(d, k) for k, d in (("RSC1", "RSC1_rule_six_row_census"), ("RGD1", "RGD1_dwarf_rows_adopted_rule"),
                                     ("RGE1", "RGE1_euclid_lens_rows_adopted_rule"), ("RGK1", "RGK1_kids_stack_rows_adopted_rule"))}

# ------------------------------------------------------------------ TeX
tex = once(tex, "% PAPER72 v1.7 (2026-11-15; v1.6 2026-11-15, deposited 2026-11-15 UTC;",
           "% PAPER72 v1.8 (2026-11-29; v1.7 2026-11-15, deposited 2026-11-15 UTC; v1.6 2026-11-15, deposited 2026-11-15 UTC;", "comment line")
tex = once(tex, "Working note (PAPER72), version 1.7, 2026-11-15 (v1.6: DOI 10.5281/zenodo.24246863;",
           "Working note (PAPER72), version 1.8, 2026-11-29 (v1.7: DOI 10.5281/zenodo.24249046; v1.6: DOI 10.5281/zenodo.24246863;", "version line")

# the "what changed" paragraph for 1.7 takes the place of the one for 1.6, which moves below the abstract
lines = tex.split("\n")
i16 = [i for i, l in enumerate(lines) if l.startswith(r"\paragraph{What changed since version 1.6.}")]
i15 = [i for i, l in enumerate(lines) if l.startswith(r"\paragraph{What changed since version 1.5.}")]
if len(i16) != 1 or len(i15) != 1 or i16[0] > i15[0]:
    sys.exit("ANCHOR (what-changed paragraphs) not as expected; nothing written")
old16 = lines[i16[0]]
CHANGED = r"""\paragraph{What changed since version 1.7.} Version 1.7 (DOI 10.5281/zenodo.24249046) is unchanged in every sentence that is still true; version 1.8 adds Section~14 and dated additions marked ``Version 1.8'' in Sections~9 and 13 and in the estimates. Everything it adds is of 2026-11-29. The owner adopted a sixth rule: in a system slower than the crossing speed the cold component is the law's own halo, unscaled, inside the third caustic of the clock's infall, with the exact junction of Section~11. It is adopted as a rule of the form, a postulate. It is not a solution of the action and not a pass, and the record's joint closure statement of 2026-11-28 stands: the joint is not constructible in form B's action family. A census classed the scorecard's 45 rows under the adopted rule, and three lanes re-graded the eight rows that had never been graded with its layout: no row's reading changes. On the owner's decision the scorecard's words were then placed for the adopted form, and five of 45 changed: the weak-lensing amplitude now reads FAILS, the forest at matter level PASSES on canonical and FAILS on alt, the matter-power row PASSES on canonical and NO POWER on alt, and the two KiDS stack rows NO POWER. The crossing-speed joint with the rescaled junction of Section~9 is no longer the form's rule 6. No lane's label changes. Rule 6 is ADOPTED AS A RULE and NOT DERIVED."""
lines[i16[0]] = CHANGED
lines[i15[0]:i15[0]] = [old16, ""]
tex = "\n".join(lines)

ABSTRACT = r"""Version 1.8 states the form with all six rules (Section~14). On 2026-11-29 the owner adopted rule 6 as a rule, not a derivation and not a pass: below the crossing speed the cold component is the law's own halo, unscaled, inside the third caustic of the clock's infall, and beyond it the rest of the system's share keeps the reference layout's shape. The form now has two fitted constants and one chosen integer. Under the adopted rule today's rotation curves, the Solar System and the Milky Way's rows to 82\,kpc lie inside the third caustic, where the form is the law; the forest holds at flux level in a blind build, fragile to the gas smoothing scale; and the eight rows that had not been graded with the layout were re-graded with no reading changed. Placed for the adopted form, the scorecard reads FAILS on three rows on the canonical footing and four on the alternative: the outer cluster shear, the four low dwarf rows, the weak-lensing amplitude, where the reference fitted to the CMB fails one of the two failing gates by itself, and on alt the forest at matter level. Rule 6 is not derived: the clock's own flow does not supply the layout, and the layout that conserves charge fails the forest.
"""
tex = once(tex, "A check made before the data finds the sealed prediction unchanged under the stiffness adopted after it was sealed.\nWe list what is open,",
           "A check made before the data finds the sealed prediction unchanged under the stiffness adopted after it was sealed.\n" + ABSTRACT + "We list what is open,", "abstract")

tex = after(tex, "It is a completed statement, not a confirmed theory, and it is NOT ADOPTED: adopting it is the owner's decision.",
            " Version 1.8: on 2026-11-29 the owner adopted a different rule 6, the law unscaled inside the third caustic with the exact junction (Section~14.1). The crossing-speed joint of this section, with its rescaled junction and its constant $f$, stays on the record as graded and is not the form's rule 6.", "9.1 candidate")
tex = after(tex, "and no longer FAILS, each on the owner's decision of 2026-11-14.",
            " Version 1.8: the table below stays as it was at version 1.7 and is for the crossing-speed joint of this section. On 2026-11-29 the scorecard's words were placed for the adopted form; its counts for that form are in Section~14.5.", "9.2 counts")
tex = after(tex, "and it adopts no rule: rule 6 stays a candidate.",
            " Version 1.8: rule 6 was adopted on 2026-11-29 (Section~14.1); the closure statement carries dated notes of that day and its adopted text is unchanged.", "13.1 closure statement")
tex = after(tex, "and the release can count against the form and cannot confirm it. The candidate is NOT ADOPTED. The theory is not closed.",
            " Version 1.8: rule 6 has since been adopted as a rule (Section~14); the theory is still not closed.", "13.7 where this leaves the form")

SEC14 = r"""\section{Version 1.8: rule 6 adopted as a rule, the rows re-graded under it, and the scorecard placed for the adopted form}
Everything in this section is of 2026-11-29, after version 1.7 was deposited (DOI 10.5281/zenodo.24249046). It adds one owner decision that changes the form, a census, three re-grade lanes and a placement of the scorecard's words. No lane's label changes.

\subsection{The owner's decision: rule 6}
On 2026-11-29 the owner adopted a sixth rule for form B. To the question whether to adopt it he answered ``Yes, adopt it'', and his decision reads: ``Rule 6 of form B is adopted, with the integer k = 3.'' The rule is the candidate that Sections~11.3 and~12.1 graded, read at the third caustic:
\begin{quote}
In a system slower than $v^*(z)$ the cold component is the law's own halo, unscaled, inside the third caustic of the clock's infall, $R_3$. Outside $R_3$ the rest of the system's share keeps the reference layout's shape. A system faster than $v^*(z)$ keeps the reference layout at every radius.
\end{quote}
The junction is the exact one of Section~11: inside $R_3$ the mass is the law's; beyond it the mass is the baryons, plus the law's cold halo at $R_3$, plus a factor $t$ times the reference's cold mass between $R_3$ and $r$, with $t$ fixed by the system's turnaround mass. $R_3$ is the largest radius reached by shells of the clock that have passed the centre at least three times.
\begin{itemize}
\item \textbf{What kind of decision it is.} The decision file says: ``It is not adopted as a solution of the action, and not as a pass.'' It is a rule of the form, a postulate. Rules 1 to 5 are unchanged. The crossing-speed joint with the rescaled junction of Section~9, and its constant $f$, stay on the record as graded; $f$ is not a number of the adopted form.
\item \textbf{What the owner was told for it.} The layout holds the forest row at flux level in a blind build, FRAGILE to half the gas smoothing scale (Section~12.1); no SPARC rotation curve reaches beyond $R_3$; the lensing gate of row 11 passes; and the rule has no fitted constant, only an integer chosen by looking.
\item \textbf{What counts against it.} It is a postulate: the clock's own flow delivers 1 to 12 per cent of the charge the layout needs (Section~11.4). The lead had not told the owner four further things before he answered, and told him in its next message. With the exact junction the weak-lensing amplitude row reads a fail on both footings. The matter-power row holds on canonical and has no verdict on alt. The forest at matter level, the older gate, reads 2.87 PASS and 6.37 FAIL. And the layout that conserves charge at the junction fails the forest, while the adopted layout moves charge across the caustic through $t$. Asked whether the adoption stood, the owner answered: ``Stands, push it''.
\item \textbf{Why it is not derived.} The record's joint closure statement of 2026-11-28 stands: ``The joint is CLOSED in the member sense: it is NOT CONSTRUCTIBLE in form B's action family.'' The no-go note that carries it is deposited (DOI 10.5281/zenodo.24651726). The decision adopts a rule and claims no derivation.
\end{itemize}

\subsection{The form with its six rules}
Rules 1 to 5 are those of Section~7.1, and rule 6 is the one above. The form's numbers are these.
{\small
\begin{longtable}{@{}p{2.2cm}p{6.2cm}p{6.6cm}@{}}\toprule
Number & Value (canonical / alt) & Status\\\midrule\endhead
$\kappa$ & 1/2 & FITTED\\
the share & 5.41 & FITTED, to the CMB\\
$k$ & 3 & an integer, chosen by looking, post hoc, from a family of two\\
$v^*(0)$ & 668.5 / 807.9\,km\,s$^{-1}$, falling as $H_0/H(z)$ & an algebraic intersection of two speed relations, not a derived switch\\
$R_3$ & 0.535 of the fold radius today; 0.47 to 0.51 at $z$ 2.2 to 4.4 & a lane's construction from radial shells, not derived from the action\\
$f$ & none & not a number of the adopted form\\\bottomrule
\end{longtable}}
Two constants are fitted and one integer is chosen; nothing else is read from data. From the action come the law where the clock stands, cold dust where it falls, and the conserved charge. The hot branch (rule 5) and the joint (rule 6) are rules, not solutions. The whole form is stated in one file of the supplement, an assembly whose audit reads 94 of 94.

\subsection{A census of the 45 rows under the adopted rule}
RSC1 froze its criteria and classed every scorecard row by what the adopted rule does to it. It grades nothing: it asks whether each row's existing reading is a reading of the adopted form. Counts are canonical / alt.
\begin{itemize}
\item \textbf{Untouched}, 12 / 12 rows: constants, linear cosmology, and systems faster than $v^*$, which keep the reference.
\item \textbf{Inside $R_3$}, 12 / 12 rows: every tested radius lies inside the third caustic, so the form is the law there. No SPARC galaxy reaches beyond $R_3$ (the largest ratio is 0.809 / 0.810), and the Milky Way's $R_3$ is 99.5 / 99.4\,kpc, beyond the rows that reach 82\,kpc.
\item \textbf{Within 0.02 dex of the law}, 1 / 5 rows.
\item \textbf{Already graded with the layout}, 7 / 7 rows, by the lanes of Sections~11 and~12.
\item \textbf{Not graded for the rule}, 8 / 4 rows: the two KiDS stack rows, the three dwarf rows and, on canonical, the three Euclid lens rows.
\item \textbf{No-power rows not re-read}, 5 / 5.
\end{itemize}
The census's known answers pass, and its wrong twin, with the fold radius in place of $R_3$, prints no class. The 0.02 dex line is the lead's choice, frozen before the run.

\subsection{The eight rows re-graded}
Three lanes re-graded those eight rows on both footings, each through the source lane's own code with the adopted layout in place of the law's halo, and each with its criteria committed alone before any script. \textbf{No row's reading changes, and the fails stay fails.} Six rows carry the reading as frozen (12, 35, 36, 37, 39 and 41); two carry it only post hoc (13 and 40).
\begin{itemize}
\item \textbf{The dwarfs (rows 35, 36, 37; RGD1): LABELS UNCHANGED on every row and footing.} The largest move in any graded statistic is 0.0075 dex, against an uncertainty of 0.098 in the same statistic. The ultra-faints and M31's bright dwarfs still sit above the form, and DF2, DF4, NGC\,147 and IC\,1613 still sit below it with tides unable to reach them. One very diffuse dwarf outside the three rows, Antlia II, is larger than its own third caustic and rises by 0.139 / 0.140 dex; its label does not change. With both changes switched off the lane reproduces the first dwarf lane's 5,375 numbers exactly.
\item \textbf{The Euclid lenses (rows 39, 40, 41; RGE1).} Every gate keeps its word, and each moves toward the form by a few thousandths: the layout puts a median of 0.0025 / 0.0018 dex more mass inside the Einstein radius of a slow lens, and the 108 / 22 lenses faster than $v^*$ take the reference and gain a median of 0.159 / 0.169 dex. Row 39 reads unchanged and FRAGILE. Its one gate that reads CEILING BROKEN now sits on its line: with the adopted layout the lowest lower bound of the fraction above the margin is 0.2738 / 0.2500 against a line of 0.25, a tie on alt, and under that lane's own bracket on the effective radius it is 0.2419 / 0.2226, NO VERDICT on both footings. Under the law only alt was fragile there. Row 40: the wide lenses still break the ceiling (the fraction above the margin goes from 0.4435 to 0.4274 on canonical and stays 0.3790 on alt) and still lack about a quarter of their lensing lower bound (0.2943 to 0.2718 / 0.2577 to 0.2472). As frozen the row reads OPEN, through an error in the lane's own criteria: one bound read the wrong column. Rebuilt post hoc, that bound moves by 0.002 and the row reads unchanged. Row 41 is unchanged by a bound; the gas lanes were not re-run.
\item \textbf{The KiDS stacks (rows 12, 13; RGK1).} Row 12: with the adopted layout on every lens and neighbour the predicted outer-to-inner ratio is 0.140 for late types and 0.139 for early types, where form B's truncated halo gave 0.038 / 0.007 and 0.034 / $-0.001$. The late types' data, $0.277\pm0.183$, are consistent with it in the primary design and sit 3.52 widths above it in the untied design, so that reading is FRAGILE. The early types' data, $0.487\pm0.071$, sit 4.92 widths above the layout and 7.26 below the law's own field: a miss of the layout, on an instrument whose own label is NO VERDICT because one of its known answers failed. Row 13: the frozen run's neighbour kernel failed its known answer (62 of 300 configurations outside the frozen line), so as frozen the row has no verdict on canonical and was not completed on alt. Post hoc, at a finer kernel and a looser tolerance, the gate passes on both footings as the committed row did; on alt one bracket fails (early types $+2.14$).
\item \textbf{Checks.} The lead repeated every chain, the second KiDS chain from scratch: each reproduces the committed numbers, with only timing lines differing. Each wrong twin fails its known answers and prints no label. A projection written independently by the lead agrees with the lens lane's added mass to 1 part in 10,000 on six lenses.
\item \textbf{Three corrections to the census.} In the lens lanes' own convention the change on a slow lens reaches 0.0253 / 0.0318 dex, so alt does have lenses above the census's 0.02 line; the census did not separate the lenses faster than $v^*$; and the first dwarf lane's code holds NGC\,1052's mass, which the census had scanned.
\end{itemize}

\subsection{The scorecard placed for the adopted form}
The scorecard of Section~9.2 placed its words for the crossing-speed joint. The lead drafted the word each row would carry for the adopted form under five stated rules, applied in both directions: a row untouched by rule 6, or inside $R_3$, keeps its word; a row graded with the third-caustic layout follows that lane's frozen reading; a reading that exists only post hoc sets no word; and an instrument that failed its own known answer gives NO POWER whichever way its comparison points. The owner approved the draft: ``Yes, place them''. Five of the 45 words changed.
{\small
\begin{longtable}{@{}p{4.8cm}p{5.2cm}p{5.0cm}@{}}\toprule
Row & Word for the crossing-speed joint & Word for the adopted form (canonical / alt)\\\midrule\endhead
25, weak-lensing amplitude & NO POWER & FAILS\\
21, forest at matter level & PASSES TRIVIALLY & PASSES / FAILS\\
24, matter-power redistribution & PASSES TRIVIALLY & PASSES / NO POWER\\
12, KiDS by type & NOT GRADED FOR THIS FORM & NO POWER\\
13, KiDS host-free lenses & NOT GRADED FOR THIS FORM & NO POWER\\\bottomrule
\end{longtable}}
{\small
\begin{longtable}{@{}p{8.5cm}p{2.2cm}p{2.2cm}@{}}\toprule
Word for the adopted form & canonical & alt\\\midrule\endhead
EQUALS THE LAW (the form is the law's own layout there) & 14 & 14\\
NO POWER & 9 & 10\\
DEPENDS ON AN UNTESTED ASSUMPTION & 6 & 6\\
PASSES & 5 & 3\\
NOT GRADED FOR THIS FORM & 4 & 4\\
FAILS & 3 & 4\\
PASSES TRIVIALLY (the form equals the reference there) & 3 & 3\\
FAILS ON COVERAGE ONLY & 1 & 1\\
Total & 45 & 45\\\bottomrule
\end{longtable}}
\begin{itemize}
\item \textbf{Row 25, like for like.} The lane that graded it with the exact junction reads ROW FAILS WITH THE EXACT JUNCTION on both footings. The reference, a cold component fitted to the CMB with none of the layout in it, fails one of the two failing gates by itself: its gap to DES is 2.159 / 2.105 widths against a line of 2. On the other gate the reference's shear fit has $p$ of 0.00315 / 0.00316 against the 3$\sigma$ line of 0.0027, and the layout moves it to 0.00215 / 0.00129, across the line; that crossing is fragile under the shear lane's brackets. Raw KiDS sits 5.409 / 5.408 of its own widths from the reference's amplitude, and the layout adds 0.352 / 0.453. Most of this fail is the one any cold component fitted to the CMB carries.
\item \textbf{Row 21} is the older gate, without gas physics: 2.87 on canonical and 6.37 on alt against a line of 4. The record has graded the forest at flux level since version 1.3, and that row holds.
\item \textbf{Row 24} holds on canonical. On alt it reads 4.854, between the hold line of 4 and the fail line of 9. The pass is not a hit: the law at every radius holds the same gates.
\item \textbf{Row 12 is the main judgment call.} The stricter word is FAILS, since the early types' miss holds in both designs and on both footings. The owner was offered it and chose the draft's NO POWER. The miss is carried in the scorecard's note and is not a pass.
\item \textbf{Firmer without a word changing.} Rows 1, 2, 3, 4, 29, 31, 32, 33 and 38 are exactly the law's: the correction of Section~11.1 was about the earlier junction, which rescaled the inner halo, and the adopted rule leaves it unscaled inside $R_3$. The pass of the forest at flux level now rests on a blind build, fragile to the gas smoothing scale.
\end{itemize}
The scorecard's audit reads 195 of 195, and a check that the live scorecard carries the approved word on every row reads 56 of 56. The closure statement and the form statement carry dated notes; the closure statement's adopted text is unchanged.

\subsection{Every item folded into version 1.8}
{\footnotesize
\begin{longtable}{@{}p{2.2cm}p{5.0cm}p{4.9cm}p{3.6cm}@{}}\toprule
Item & What it is & Label or state & Notes\\\midrule\endhead
Decision & rule 6 adopted, $k=3$ & ``Yes, adopt it''; then ``Stands, push it'' & a rule; not a derivation, not a pass\\
FORM6 & the form with its six rules in one file & an assembly; audit 94 of 94 & computes nothing\\
RSC1 & census of the 45 rows under the adopted rule & classes only; 8 / 4 rows not graded for it & not a re-grade\\
RGD1 & dwarf rows 35 to 37 with the adopted layout & LABELS UNCHANGED (both) & no bracket flips a word\\
RGE1 & Euclid lens rows 39 to 41 & 39 UNCHANGED, FRAGILE; 40 OPEN as frozen; 41 UNCHANGED by a bound & post hoc: 40 unchanged\\
RGK1 & KiDS stack rows 12 and 13 & 12 UNCHANGED; 13 NO VERDICT as frozen & post hoc: 13 passes; one amendment\\
SWA1 & the draft of the scorecard's words and its rules & approved: ``Yes, place them'' & five of 45 words changed\\
CJ1, updated & the scorecard placed for the adopted form & audit 195 of 195 & older notes left as written\\\bottomrule
\end{longtable}}

\subsection{Where this leaves the form}
Form B is now stated in full: six rules, two fitted constants and one chosen integer. Rule 6 is adopted as a rule and is not derived: the joint is not constructible in the form's action family, the clock's own flow does not supply the layout, and the layout that conserves charge fails the forest. Under the adopted rule today's rotation curves, the Solar System and the Milky Way's rows to 82\,kpc are the law's own, and the forest holds at flux level in a blind build, fragile to the gas smoothing scale. The form fails the outer cluster shear, the four low dwarf rows and the weak-lensing amplitude, and on the alternative footing the older forest gate at matter level. It fails on coverage only for the massive discs at $z\approx2$. The early-type KiDS stacks sit 4.92 widths above its layout on an instrument with no verdict, and the wide Euclid lenses still break its ceiling. No lane's label changed. Gaia DR4 on 2026-12-02 can count against the form and cannot confirm it. The theory is not closed.

"""
tex = before(tex, "\\section{Our own estimates}", SEC14, "Section 14")

EST = r""" Version 1.8: (xxx) The lead told the owner that at least two registered predictions met the predictions scorecard's written definition of having come true. An audit of all 19 entries of that class found one, a sensitivity forecast in which the law plays no part, and one that cannot be decided; the scorecard's headline stands. (xxxi) The lead's census read no lens above its 0.02 dex line on alt; in the lens lanes' own convention the change reaches 0.0318 dex. (xxxii) The lens lane expected the lenses faster than $v^*$ to move by 0.02 to 0.05 dex; they gain 0.16 dex in mass, wrong in size and in sign. (xxxiii) The KiDS lane expected the layout's outer-to-inner ratio at 0.2 to 0.6; it is 0.14 in the primary design."""
tex = after(tex, r"The lane graded the guess right: the minimum is $6.4\times10^4$ and $4.9\times10^4$.", EST, "estimates")

METHOD = r"""Version 1.8's items: the three owner decisions of 2026-11-29, the census RSC1, the form statement, the re-grade lanes RGD1, RGE1 and RGK1, the draft SWA1 and the script that wrote this version's edits are under \texttt{closure\_2026\_11\_29/}; the scorecard and the closure statement are where they were. None of these is registered as a new prediction and none relabels an earlier lane. RSC1, RGD1, RGE1 and RGK1 each carry a Lean file for the algebra they use (RSC1, @RSC1@ theorems; RGD1, @RGD1@ theorems; RGE1, @RGE1@ theorems; RGK1, @RGK1@ theorems): the law on a point mass, the junction beyond the third caustic, the projection sum the scripts compute, the scalings and the gates' inequalities. They certify the discrete sum and not the integral it approximates, and the deep-limit host mass as an identity, not as a limit of the law. The four files compile against the repository's Mathlib build with no error, and their four twins of false variants fail to compile in every theorem. They certify algebra, not physics, and no number or label. The form statement and the draft of the words are assemblies with no algebra and carry no Lean file. The scorecard as it stood before the placement is kept beside this version's script, so that the counts of Section~9.2 are checked against the file they describe. The script that wrote this version's edits is kept there too.

"""
for k, n in NT.items():
    METHOD = METHOD.replace(f"@{k}@", str(n))
tex = before(tex, "\\end{document}", METHOD, "Method")

# ------------------------------------------------------------------ audit
aud = once(aud, '("version 1.7, 2026-11-15 (v1.6: DOI 10.5281/zenodo.24246863", P72z,',
           '("v1.6: DOI 10.5281/zenodo.24246863", P72z,', "audit version line")
aud = once(aud, '("version line", "Working note (PAPER72), version 1.7" in TEX)', '("version line", "Working note (PAPER72), version 1.8" in TEX)', "audit rule")
# the counts of Section 9.2 are the scorecard's before the placement of 2026-11-29: read them from the kept copy
OLD = [('("EQUALS THE LAW (rule 6 gives the law\'s own layout there) & 14 & 14", CJS, "Canonical: EQUALS THE LAW 14;")', '"Canonical: EQUALS THE LAW 14; NOT GRADED FOR THIS FORM 6;"'),
       ('("EQUALS THE LAW (rule 6 gives the law\'s own layout there) & 14 & 14", CJS, "Alt: EQUALS THE LAW 14;")', '"Alt: EQUALS THE LAW 14; NOT GRADED FOR THIS FORM 6;"'),
       ('("NOT GRADED FOR THIS FORM & 6 & 6", CJS, "NOT GRADED FOR THIS FORM 6;")', None), ('("NO POWER & 8 & 8", CJS, "NO POWER 8;")', None),
       ('("FAILS & 2 & 2", CJS, "FAILS 2;")', None),
       ('("PASSES TRIVIALLY (the form equals the reference there) & 5 & 5", CJS, "PASSES TRIVIALLY 5;")', None),
       ('("DEPENDS ON AN UNTESTED ASSUMPTION & 6 & 6", CJS, "DEPENDS ON AN UNTESTED ASSUMPTION 6;")', None),
       ('("PASSES & 3 & 3", CJS, "PASSES 3;")', None),
       ('("FAILS ON COVERAGE ONLY & 1 & 1", CJS, "FAILS ON COVERAGE ONLY 1. Total 45.")', None),
       ('("The counts are the same on both footings", CJS, "No row differs between the footings after the DSC1R update")', None)]
# three further entries quote the scorecard's row 25 and its count lines as they stood before the placement
OLD += [('("At version 1.3 rows 24 and 25 were NOT GRADED FOR THIS FORM; row 24 is now placed PASSES TRIVIALLY and row 25 NO POWER.", CJS, "| no (the gates cannot see the split) | NO POWER | yes (LWB1R, for the adopted form only) |")', None),
        ('("FAILS 2, NO POWER 8 and DEPENDS ON AN UNTESTED ASSUMPTION 6 on both footings", CJS, "Canonical: EQUALS THE LAW 14; NOT GRADED FOR THIS FORM 6; NO POWER 8; FAILS 2; PASSES TRIVIALLY 5; DEPENDS ON AN UNTESTED ASSUMPTION 6; PASSES 3; FAILS ON COVERAGE ONLY 1. Total 45.")', None),
        ('("FAILS 2, NO POWER 8 and DEPENDS ON AN UNTESTED ASSUMPTION 6 on both footings", CJS, "Alt: EQUALS THE LAW 14; NOT GRADED FOR THIS FORM 6; NO POWER 8; FAILS 2; PASSES TRIVIALLY 5; DEPENDS ON AN UNTESTED ASSUMPTION 6; PASSES 3; FAILS ON COVERAGE ONLY 1. Total 45.")', None)]
for old, lit in OLD:
    new = old.replace(", CJS, ", ", CJS17, ")
    if lit is not None:
        new = new[:new.rindex(', "')] + ", " + lit + ")"
    aud = once(aud, old, new, "audit 9.2 count entry")
aud = after(aud, 'CJS15 = "closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/paper72_v1_6/CJ1_SCORECARD_at_PAPER72_v1_5.md"\n',
            '# The scorecard as it stood before its words were placed for the adopted form on 2026-11-29 (origin commit 3a9eff9cb7): the counts\n'
            '# of Section 9.2 are that file\'s, for the crossing-speed joint. Its only changes since version 1.7 are two dated paragraphs.\n'
            'CJS17 = "closure_2026_11_29/paper72_v1_8/CJ1_SCORECARD_before_placement_2026-11-29.md"\n', "audit CJS17")

BLOCK = open(os.path.join(HERE, "audit_block_v1_8.py.txt"), encoding="utf-8").read()
aud = before(aud, "J = [\n", BLOCK, "audit block")
ARITH = '''A += [
 ("(RSC1, %(RSC1)d theorems;", _v7_theorems("closure_2026_11_29/RSC1_rule_six_row_census/RSC1.lean"), "%(RSC1)d"),
 ("RGD1, %(RGD1)d theorems;", _v7_theorems("closure_2026_11_29/RGD1_dwarf_rows_adopted_rule/RGD1.lean"), "%(RGD1)d"),
 ("RGE1, %(RGE1)d theorems;", _v7_theorems("closure_2026_11_29/RGE1_euclid_lens_rows_adopted_rule/RGE1.lean"), "%(RGE1)d"),
 ("RGK1, %(RGK1)d theorems)", _v7_theorems("closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/RGK1.lean"), "%(RGK1)d"),
]
''' % NT
aud = before(aud, "NOTES = [\n", ARITH, "audit arithmetic")

open(TEXP, "w", encoding="utf-8").write(tex)
open(AUDP, "w", encoding="utf-8").write(aud)
print("applied: TeX and audit are now version 1.8; Lean theorem counts", NT)
print("kappa = 1/2 FITTED; not theory closed. Adopts nothing.")
