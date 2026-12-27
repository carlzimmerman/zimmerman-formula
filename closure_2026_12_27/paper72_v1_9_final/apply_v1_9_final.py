#!/usr/bin/env python3
"""Bring the undeposited draft of PAPER72's version 1.9 (2026-12-08) up to 2026-12-27, in place: the TeX source, the audit script,
the supplement builder and the Zenodo metadata.

What it does to the text:
  1. Section 15, which was never deposited, is replaced as a whole by section15_v1_9.tex (beside this file).
  2. Text that WAS deposited with version 1.8 stays word for word. Where one of its sentences is no longer true, a dated sentence
     beginning "Version 1.9:" is added after it (in table cells, before the last column).
  3. The header, the paragraph "What changed since version 1.8", the abstract's paragraph on version 1.9, the last sentence of
     Section 14.7 and the Method paragraph on version 1.9 belong to the undeposited draft and are written anew.
In the audit script the draft's block of entries for version 1.9 is replaced by audit_block_v1_9_final.py.txt.

Every edit hangs on a line's beginning or on an exact string that must occur once; on a miss nothing is written. It refuses to run
twice. It computes no number of the theory. The number of theorems in this version's Lean file is counted here and again by the audit.

Run from anywhere inside the repository:  python3 apply_v1_9_final.py
Carl's decision to publish: CARLS_DECISION_2026-12-27_PAPER72_V1_9_ZENODO.md. kappa = 1/2, 5.41 and L* FITTED; footings never
pooled; adopts nothing.
"""
import json, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
PAP = os.path.join(ROOT, "qwen_claude_field_theory", "papers_2026")
TEXP = os.path.join(PAP, "PAPER72_law_with_cold_dark_energy_counted_once_2026.tex")
AUDP = os.path.join(PAP, "PAPER72_audit.py")
SUPP = os.path.join(PAP, "PAPER72_build_supplement.py")
ZEN = os.path.join(PAP, "PAPER72_law_with_cold_dark_energy_counted_once_2026.zenodo.json")
def rd(p): return open(p, encoding="utf-8").read()
tex, aud, sup, zen = rd(TEXP), rd(AUDP), rd(SUPP), json.load(open(ZEN, encoding="utf-8"))
SEC = rd(os.path.join(HERE, "section15_v1_9.tex"))
BLOCK = rd(os.path.join(HERE, "audit_block_v1_9_final.py.txt"))
NT = len(re.findall(r"^\s*(?:theorem|lemma)\s", rd(os.path.join(HERE, "PAPER72_v1_9_final.lean")), flags=re.M))
if "version 1.9, 2026-12-27" in tex:
    sys.exit("source is already version 1.9 of 2026-12-27; nothing done")


def once(text, anchor, new, what):
    n = text.count(anchor)
    if n != 1:
        sys.exit(f"ANCHOR ({what}) found {n} times; nothing written")
    return text.replace(anchor, new)


def line(prefix, what):
    """the one line of the TeX source that begins with prefix"""
    hit = [i for i, l in enumerate(tex.split("\n")) if l.startswith(prefix)]
    if len(hit) != 1:
        sys.exit(f"LINE ({what}) found {len(hit)} times; nothing written")
    return hit[0]


def end(prefix, add):
    """add a sentence at the end of that line"""
    global tex
    i = line(prefix, prefix[:60]); L = tex.split("\n"); L[i] = L[i].rstrip() + " " + add; tex = "\n".join(L)


def cell(prefix, add):
    """add a clause at the end of a table row's last cell but one"""
    global tex
    i = line(prefix, prefix[:60]); L = tex.split("\n"); a, b = L[i].rsplit(" & ", 1); L[i] = a + "; version 1.9: " + add + " & " + b
    tex = "\n".join(L)


# ------------------------------------------------------------------ header, change note, abstract
tex = once(tex, "% PAPER72 v1.9 (2026-12-08; NOT DEPOSITED; v1.8 2026-11-29,", "% PAPER72 v1.9 (2026-12-27; a draft dated 2026-12-08 was never deposited; v1.8 2026-11-29,", "comment line")
tex = once(tex, "Working note (PAPER72), version 1.9, 2026-12-08 (v1.8:", "Working note (PAPER72), version 1.9, 2026-12-27 (v1.8:", "version line")
i = line("\\paragraph{What changed since version 1.8.}", "change note"); L = tex.split("\n")
L[i] = (r"\paragraph{What changed since version 1.8.} Version 1.8 (DOI 10.5281/zenodo.24667539) is unchanged in every sentence that is still true; version 1.9 adds Section~15, "
 r"and wherever an earlier sentence no longer holds it adds a dated one beginning ``Version 1.9''. Everything it adds is of 2026-12-02 to 2026-12-27. The record now grades form~B on seventeen "
 r"gates: 9 PASSES, 5 FAILS and 3 NOT DECIDED, on both footings. \textbf{Against the form:} the dust stiffness it had until 2026-12-03 does not give a cold component, so the cosmology rows of earlier "
 r"versions did not hold for the form as it then stood; the stiffness was raised that day, after the data, and since then the law in galaxies comes from two written rules and not from the action; published "
 r"Gaia DR4 measurements of the Milky Way fail it, on each footing by one paper, both fails fragile; the faintest satellites fail again, in one program that is not blind; Coma's diffuse galaxies and the "
 r"Milky Way's classical dwarfs no longer count as a pass; the lensing of isolated galaxies fails by corrected numbers, at every radius beyond 0.5\,Mpc; and lone gas-rich discs, which appear to turn "
 r"slower than the law says, do test the form. \textbf{In its favour:} with the new stiffness the cosmology rows are rows of the form itself, and they hold, except the weak-lensing amplitude and, on alt, the older forest gate; and as a gate the outer cluster shear, a fail in every earlier "
 r"version, is not decided, though its row on the scorecard keeps FAILS and the gate cannot pass until the gas around clusters is measured. "
 r"\textbf{No complete theory is on record} since 2026-12-24. No lane's label changes.")
tex = "\n".join(L)
i = line("Version 1.9 states where the record stands after the week of 2026-12-02 (Section~15).", "abstract"); L = tex.split("\n")
ABS = (r"Version 1.9 states where the record stands on 2026-12-27 (Section~15). Form B is graded on seventeen gates: it passes 9, fails 5 and is not decided on 3, on both footings. It fails the action gate, "
 r"because rules 5 and 6 are put in by hand; the wide-binary gate, which asks for the law's extra pull in wide pairs of stars, where form B predicts none; the gas-rich ultra-diffuse galaxies, whose pull reads "
 r"0.42 / 0.46 dex below it by the gate's own recipe and 0.17 to 0.69 by others; the lensing of isolated galaxies, where it is 0.18 to 0.27 dex too low between 0.5 and 2.7 Mpc; and the Milky Way in Gaia DR4, by one published paper on each footing, both fails "
 r"fragile. The outer cluster shear, the Gaia DR4 wide-binary label and the pulsars' vertical field are not decided. Ordinary halos fail four of those five gates as well and, as counted, pass one gate more; neither is a clear winner. Off the card, the faintest satellites are "
 r"pulled 1.18 dex harder than it says once the short-range stiffness of its own action is counted, in one program that is not blind; lone gas-rich discs appear to turn slower than it says, in a test that is not "
 r"fresh; and groups are 1.5 to 2.1 times as heavy in their inner parts as it says. The dust stiffness was changed on 2026-12-03, after the data. With the old value the component is not cold, so the cosmology rows "
 r"of versions 1.0 to 1.8 did not hold for the form as it then stood; with the new one they stand as computed, passes and fails alike, but the law in galaxies comes from two written rules and no longer from the action. The length of the "
 r"action's short-range stiffness is a third fitted constant. No completion tried so far passes. On 2026-12-24 another form took form B's place on record and was closed as a complete theory the same day; since "
 r"then no complete theory is on record.")
L[i] = ABS; tex = "\n".join(L)

# ------------------------------------------------------------------ Sections 1 to 3
end("On 2026-11-09 the owner chose B as the form the record closes on",
    "Version 1.9: since 2026-12-24 no complete theory is on record, and form~B keeps its card as the record of what it does (Section~15.1).")
end("What the action does not give is stated in Section~5, items 1 to 4.",
    "Version 1.9: this section holds for a soft dust term. With the dust stiffness chosen on 2026-12-03 no static solution of the action gives the law in galaxies, and rules 4 and 6 put it there (Section~15.5).")

# ------------------------------------------------------------------ Section 4, the table
cell("Forest (version 1.2) & FAILS", r"with the adopted rule 6 the row holds at flux level, also in a blind build, FRAGILE to the gas smoothing scale (Section~12.1); at matter level it passes on canonical, 2.87, and fails on alt, 6.37, against 4 (Section~14.5)")
cell("Rotation curves & pass, rms", r"SPARC's discs still pass, and the gate on rotation curves FAILS through its gas-rich ultra-diffuse galaxies (G10c, Section~15.2)")
cell("Solar System & pass, carried", r"it passes for a Sun at rest; at the present dust stiffness motion is not tested (Section~15.9)")
cell("CMB peaks, CMB lensing, growth rate & hold", r"computed for cold dust, which the form's stiffness until 2026-12-03 does not give and the one chosen that day does (Section~15.5)")
cell("Bullet & consistent only", r"that is a count of mass; in a computed collision a clock of the form's own kind misses the measured scene with halos of 0.5\,Mpc and more, for starts as far off centre as published, FRAGILE (Section~15.10)")
cell("Stability of the static state & linearly", r"all of this for a soft dust term (Section~15.5)")
cell("One dust term for the CMB, clusters and galaxies (version 1.1) & NO VALUE", r"since 2026-12-03 the form uses one stiffness for cosmology and leaves galaxies to rule 6 (Section~15.5)")
cell("Weak-lensing amplitude on current releases", r"for the adopted form the amplitude row reads FAILS (row 25, Section~14.5)")
cell("Clusters, amount & not falsified", r"every cluster row is read one-sided since 2026-12-21, so none can count as a pass (Section~15.3)")
cell("Groups & not falsified (one-sided)", r"at $R_{2500}$, where no row looks, groups are about twice as heavy as the form says (Section~15.4)")
cell("Coma UDGs & consistent", r"NO POWER, not a pass (row 37, Section~15.4)")
cell("Milky Way classical dwarfs & consistent", r"NO POWER, not a pass (row 37, Section~15.4)")
cell("Ultra-faints, M31 bright dwarfs & FAIL high", r"both read NO POWER from version 1.6 on; with the short-range stiffness of the form's own action the ultra-faints FAIL HIGH again with the full error budget, and M31's bright dwarfs keep NO POWER (row 35, Section~15.4)")
cell("KiDS host-free lenses & passes at the widest veto", r"the row reads NO POWER for the adopted form (row 13), and isolated lenses out to 2.7\,Mpc FAIL (gate G11a, Section~15.2)")
cell("Outer cluster shear & FAIL, about 3", r"NOT DECIDED as gate G13a, while the scorecard's row 20 keeps FAILS (Section~15.3)")
cell("The joint (version 1.2) & not found", r"since version 1.8 the form has an adopted rule 6, a rule and not derived (Section~14.1)")
cell("Milky Way, DESI DR2 and the literature (version 1.2)", r"published Gaia DR4 measurements go against the form on both footings, each fail resting on one paper (gate G12, Section~15.3)")

# ------------------------------------------------------------------ Section 5
end(r"\item \textbf{The collapse.} For a static clock", r"Version 1.9: that the action's equations give the law holds for a soft dust term only. With the dust stiffness chosen on 2026-12-03 no static solution of the action gives the law in galaxies (Section~15.5).")
end(r"\item \textbf{Stability beyond a point mass.}", r"Version 1.9: all of this is for a soft dust term. At the dust stiffness chosen on 2026-12-03 the action alone clumps slowly on long wavelengths, and only rule 6 keeps the cold dark energy out of the Solar System; the health gate passes with that limit printed (Section~15.5).")
end(r"\item \textbf{One dust term.} With the quadratic", r"Version 1.9: since 2026-12-03 the form uses one stiffness, $\mu_K=10^9$ per Mpc, which serves the cosmology rows, and leaves galaxies to rule 6 (Section~15.5). With the value below 0.1 that it had before, those rows do not hold for the form itself. For one dust term that serves both by the action's own static equation, NO VALUE still stands.")
end(r"\item \textbf{Groups} are untested from below", r"Version 1.9: groups slower than $v^*$ come under rule 6 as it is worded. Row 17 then reads 0.573 / 0.613 at $R_{500}$ and has no power, and at $R_{2500}$, where no row looks, the groups are 2.10 / 1.97 times as heavy as the form says (Section~15.4).")
end(r"\item \textbf{The richest clusters} sit at", r"Version 1.9: since 2026-12-21 every cluster row is read with this limit alone. Clusters can then count against the form and never for it; today they do neither (Section~15.3).")
end(r"\item \textbf{Ultra-faints and M31's bright dwarfs} sit above the form.", r"Version 1.9: DSB1 had left out the short-range stiffness of the form's own action. With it in and the same budget the ultra-faints FAIL HIGH on both footings; M31's bright dwarfs keep NO POWER (Section~15.4).")
end(r"\item \textbf{KiDS.} On all lenses", r"Version 1.9: $f$ is not a number of the adopted form (Section~14.1). Isolated lenses FAIL it out to 2.7\,Mpc, where it is too low at every radius beyond 0.5\,Mpc (gate G11a, Section~15.3).")
end(r"\item \textbf{The outer cluster shear} stands near", r"Version 1.9: as gate G13a it is NOT DECIDED since 2026-12-21, close to its line with the survey's own calibration; the scorecard's row 20 has not been read again and keeps FAILS (Section~15.3).")
end(r"\item \textbf{Cosmology.} The weak-lensing amplitude is not solved", r"Version 1.9: for the adopted rule 6 the forest holds at flux level, FRAGILE, also in a blind build (Section~12.1), and the weak-lensing amplitude reads FAILS (row 25, Section~14.5)."
    "\n" r"\item \textbf{Motion, a push and the outside pull} (version 1.9). Open: whether the form keeps its law for bodies in motion; how its halos answer a push; and whether its written rules, which have no outside pull, or the action's static equation, which has one, is right (Section~15.9).")

# ------------------------------------------------------------------ Section 6
end(r"\item The stability of the static state for a disc", r"Version 1.9: this concerns the action with a soft dust term (Section~15.5).")
end(r"\item The baryons between $R_{500}$ and the turnaround radius", r"Version 1.9: such a census is also what would let a cluster row count both ways again (Section~15.3).")
end(r"\item The dwarf classes regraded with a full systematics budget", r"Version 1.9: with the short-range stiffness of the form's own action, which DSB1 had left out, the ultra-faints do decide, against the form (Section~15.4). The other classes still have no power.")
end(r"\item Version 1.4, for $f$ and the weak-lensing amplitude", r"Version 1.9: this item and the one before it are about the crossing-speed candidate, which is not the rule that was adopted (Section~14.1).")
end(r"\item Version 1.6, for the caustic junction", r"Version 1.9: with version 1.8 the dwarfs were re-graded and row 25 was placed FAILS (Sections~14.4 and 14.5); the groups were re-read on 2026-12-21 (Section~15.4).")
end(r"\item Gaia DR4 (2026-12-02), scored as pre-registered.", r"Version 1.9: Gaia DR4 is out. The registered label reads UNDECIDED on both footings and waits for DR5, and published DR4 measurements of the Milky Way go against the form (Sections~13.2 and 15.2).")

# ------------------------------------------------------------------ Section 7.1, the rules
end(r"\item \textbf{Standing clock.}", r"Version 1.9: with the dust stiffness chosen on 2026-12-03 this is a rule in galaxies and no longer a solution of the clock's equations (Section~15.5).")
end(r"\item \textbf{Counted once.}", r"Version 1.9: since 2026-12-21 clusters are computed as this rule is written, with the baryons that fell in and not those still held (Section~15.3).")
end(r"\item \textbf{The joint.} How a falling clock becomes", r"Version 1.9: another rule was adopted as rule 6 on 2026-11-29 (Section~14.1).")

# ------------------------------------------------------------------ Sections 8 to 12
end("On 2026-11-12, after EFC1, the owner decided", r"Version 1.9: this is about the law with an outside pull. Form~B's written rules have none, and taking it out of every row costs no gate (Section~15.9).")
end(r"\item \textbf{The three PASSES, none confirmed by a blind re-grade.}", r"Version 1.9: the third no longer counts as a pass; the diffuse galaxies and the classical dwarfs read NO POWER since 2026-12-27, and only the diffuse galaxies had needed the systematics budget to lie inside the interval (row 37, Section~15.4).")
end(r"\item \textbf{The fails.} The Milky Way's halo stars", r"Version 1.9: for the adopted form the ultra-faints are among the fails again, and the weak-lensing amplitude has joined them (rows 35 and 25, Sections~15.4 and 14.5).")
end("A SURVIVES is a hit and a KILLED reading counts only", r"Version 1.9: for wide binaries form~B is the law with its short-range screen, which is Newtonian there (gate G2, Section~15.2).")
end("Version 1.3 changes no label of an earlier lane.", r"Version 1.9: this candidate was not the rule adopted on 2026-11-29 (Section~14.1).")
end(r"\textbf{What it does to rule 6.}", r"Version 1.9: the rule adopted on 2026-11-29 has no $f$ (Section~14.1).")
end("Version 1.4 changes no label of an earlier lane and adds no hit.", r"Version 1.9: the rule adopted on 2026-11-29 is another one, without $f$ (Section~14.1).")
end(r"\item \textbf{The standing state exists.}", r"Version 1.9: for a soft dust term; with the dust stiffness chosen on 2026-12-03 no static solution of the action gives the law in galaxies (Section~15.5).")
end("Version 1.5 changes no label of an earlier lane.", r"Version 1.9: the layout inside the third caustic was adopted as rule 6 with version 1.8 (Section~14.1).")
end(r"\item \textbf{The scorecard's words are unchanged.}", r"Version 1.9: it was made with version 1.8, and row 25 reads FAILS (Section~14.5).")
end(r"\item \textbf{Row 35, the Milky Way's ultra-faints and M31's bright dwarfs: from FAILS to NO POWER.}", r"Version 1.9: DSB1 had left out the short-range stiffness of the form's own action. With it in, the ultra-faints FAIL HIGH under the same budget, and since 2026-12-27 the row reads FAILS for them; M31's bright dwarfs keep NO POWER (Section~15.4).")
end(r"\item \textbf{What still fails.} Row 20", r"Version 1.9: as gate G13a the outer cluster shear is NOT DECIDED; row 20 has not been read again and keeps FAILS (Section~15.3).")
end("Version 1.6 changes no label of an earlier lane.", r"Version 1.9: the layout inside the third caustic was adopted as rule 6 with version 1.8, and the ultra-faints, one of the two former fails, fail again (Sections~14.1 and 15.4).")

# ------------------------------------------------------------------ Section 13
end("``Bounded'' has the meaning the statement gives it", r"Version 1.9: the statement's adopted text is unchanged; its dated notes run to 2026-12-27.")
tex = once(tex, "A dated decision before the data is owed.\n\\end{itemize}\n",
 "A dated decision before the data is owed.\n\\end{itemize}\n"
 r"Version 1.9: Gaia DR4 was released on 2026-12-02. The registered label reads UNDECIDED on both footings (gate G15) and waits for DR5. The rule that was owed was decided on 2026-11-24, before the data: there is no fallback. "
 r"The same day, also before the data, one of the decisions above was reversed and rows of the Milky Way were registered for form~B. One of them, the density of dark matter near the Sun, now counts against it on canonical (gate G12, Section~15.3)."
 "\n", "after Section 13.2's list")
tex = once(tex, r" & one fallback rule still owed\\\bottomrule", r" & one fallback rule still owed (version 1.9: decided on 2026-11-24)\\\bottomrule", "DP8 row")
end("Version 1.7 changes no label, no scorecard word and no count.", r"Version 1.9: Gaia DR4 is out (Section~13.2), and the rows that fail today are those of Sections~15.2 and~15.4.")

# ------------------------------------------------------------------ Section 14
end("Two constants are fitted and one integer is chosen; nothing else is read from data.",
    r"Version 1.9: this count was too short. The length $L_\star$ of the action's short-range stiffness is fitted too, to star clusters, and the dust stiffness was chosen after the data. With that dust stiffness the law where the clock stands no longer comes from the action in galaxies (Section~15.5).")
end(r"\item \textbf{The KiDS stacks (rows 12, 13; RGK1).}", r"Version 1.9: with each region counted once and the dust stiffness of 2026-12-03 the late types miss the layout in the primary design too, on both footings, the early types lie much farther above it, and row 13's post hoc pass is fragile on canonical as well. Both rows keep NO POWER (Section~15.4).")
end(r"\item \textbf{The dwarfs (rows 35, 36, 37; RGD1): LABELS UNCHANGED", r"Version 1.9: with the short-range stiffness of the form's own action in, row 35 reads FAILS for the ultra-faints; and row 37 reads NO POWER, since its test could not have seen a miss by a factor of two (Section~15.4).")
tex = once(tex, "\\begin{itemize}\n\\item \\textbf{Row 25, like for like.}",
 r"Version 1.9: two words have changed since, row 35 to FAILS and row 37 to NO POWER, so the counts are now PASSES 4 / 2, NO POWER 9 / 10 and FAILS 4 / 5 (Section~15.4)." "\n\\begin{itemize}\n\\item \\textbf{Row 25, like for like.}", "after the counts of Section 14.5")
end(r"\item \textbf{Firmer without a word changing.}", r"Version 1.9: rows 2 and 38, the Solar System and the wide binaries, are the law with the form's short-range screen, which is Newtonian there (gates G1 and G2, Section~15.2).")
end(r"\item \textbf{Inside $R_3$}, 12 / 12 rows", r"Version 1.9: for a disc that holds up to a few per cent, which hang on the shape given to the halo; in the Milky Way a round one runs 4 to 6 per cent faster than the law in the plane at 5 to 12\,kpc (Section~15.3).")
tex = once(tex, "Version 1.9: the Gaia DR4 wide-binary label read UNDECIDED on both footings, and the dust stiffness was moved to P9 on 2026-12-03, a choice made after the data (Section~15).",
 r"Version 1.9: Gaia DR4 is out and counts against the form, on each footing by one paper; the wide-binary label reads UNDECIDED on both; the ultra-faint satellites fail again; a third constant, $L_\star$, is fitted; and the dust stiffness was moved to P9 on 2026-12-03, a choice made after the data, "
 r"with which the law in galaxies is put in by rule (Section~15).", "end of Section 14.7")

# ------------------------------------------------------------------ Section 15
a = tex.find("\\section{Version 1.9: the seventeen gates"); b = tex.find("\\section{Our own estimates}")
if a < 0 or b < 0 or a > b or tex.count("\\section{Version 1.9:") != 1:
    sys.exit("SECTION 15 not found once; nothing written")
tex = tex[:a] + SEC.rstrip("\n") + "\n\n" + tex[b:]

# ------------------------------------------------------------------ estimates and method
end("Recorded before the numbers that tested them. (i) The KO2 brief",
    r"Version 1.9: These five are mistakes and not estimates. (xxxiv) For a week in December the lead's row for the lensing of isolated galaxies set one sample's neighbour counts against another sample's stack, and reported the form too low at one distance and too high farther out, where it is too low at both (Section~15.3). "
    r"(xxxv) From version 1.6 on this note read the ultra-faints as NO POWER. The blind lane behind that had left out the short-range stiffness of the form's own action, and with it in they fail (Section~15.4). "
    r"(xxxvi) For six weeks row 37 kept a PASSES that its blind program did not support, while the same program had taken a FAILS off row 35 on 2026-11-14 (Section~15.4). "
    r"(xxxvii) Pages of the record said that the lag of gas-rich discs does not test form~B. None of the 506 discs read reaches beyond $R_3$, so it does (Section~15.9). "
    r"(xxxviii) Versions 1.0 to 1.8 printed cosmology rows computed for cold dust as rows of the form, while the stiffness the form then had does not give cold dust (Section~15.5).")
i = line("Version 1.9's items are under", "method paragraph"); L = tex.split("\n")
L[i] = (r"Version 1.9's items are under \texttt{closure\_2026\_12\_02/} to \texttt{closure\_2026\_12\_27/}, with the frozen gate table under \texttt{closure\_2026\_12\_03/}; the score of a published density of dark matter near the Sun (DR4LIT7) is under \texttt{deepseek\_push/}, "
 r"the page of 2026-12-12 that says what the action gate lacks is under \texttt{qwen\_4\_push/}, and the two decisions of 2026-11-24 on Gaia DR4 are under \texttt{prep\_2026/gaia\_dr4\_prep/}. That page and those two decisions, the lane KLG1, the closing note of 2026-12-02 on Gaia DR4, the decisions of 2026-12-05 on bodies at rest and of 2026-12-09 on G16 and on the rows still open, and the deposits of Section~15.11 are in the public repository and not in the supplement. For many of the lanes since December the supplement holds the result page only. The text of Section~15, the script that wrote this version's edits, its audit entries and its Lean file are under "
 r"\texttt{closure\_2026\_12\_27/paper72\_v1\_9\_final/}; those of the draft of 2026-12-08, which was never deposited, are kept under \texttt{closure\_2026\_12\_08/paper72\_v1\_9/}. None of these is registered as a new prediction and none relabels an earlier lane. Of the lanes used here, "
 r"DSB2 and SMD3's joined reading are not blind, and the decisions on G12, G13a, rule 5 and rows 35 and 37 were taken with the numbers known. This version's Lean file (" + str(NT) + r" theorems) certifies the step from the numbers Section~15 quotes to the words and the counts: the seventeen words give 9 / 5 / 3 "
 r"and name the five FAILS; the draft's words give 10 / 5 / 2 and differ in G12 and G13a alone; at most 11 gates can be reached; ordinary halos share four of the five fails; the scorecard's counts add up to 45 at both dates, and the changes of rows 35 and 37 lead from one to the other; and the quoted numbers sit on the side of their line that the word says. "
 r"It compiles in the repository's Lean project with no error, and in its twin of false variants every theorem fails to compile. It certifies arithmetic, not physics, and no number.")
tex = "\n".join(L)

# ------------------------------------------------------------------ audit script
a = aud.find("# ---------------- version 1.9: the seventeen gates, the decisions and lanes of 2026-12-02 to 2026-12-08, the standing state")
b = aud.find("\nJ = [\n")
if a < 0 or b < 0 or a > b:
    sys.exit("AUDIT block of version 1.9 not found; nothing written")
aud = aud[:a] + BLOCK.rstrip("\n") + aud[b:]
aud = once(aud, '("This version\'s Lean file (14 theorems)", _v7_theorems("closure_2026_12_08/paper72_v1_9/PAPER72_v1_9.lean"), "14")',
           f'("This version\'s Lean file ({NT} theorems)", _v7_theorems("closure_2026_12_27/paper72_v1_9_final/PAPER72_v1_9_final.lean"), "{NT}")', "audit: Lean count")

# ------------------------------------------------------------------ supplement builder
sup = once(sup, "SBC1 (with its note's deposit record SBN1) and RGR1; the closure ledgers CLX1 and CLX2; and the script that wrote this version's\nedits with its Lean certificate.\n",
 "SBC1 (with its note's deposit record SBN1) and RGR1; the closure ledgers CLX1 and CLX2; the scripts that wrote this version's\nedits (the undeposited draft of 2026-12-08 and the final text of 2026-12-27) with their Lean certificates; and what set or informed a\n"
 "word between 2026-12-09 and 2026-12-27: the dated decisions on G11a, G12, G13a, rule 5, rule 6, the theory on record and rows 35\nand 37, with the lanes Section 15.8 lists, many of them by their result page only. What is in the public repository and not here is\nnamed in the paper's Method section.\n", "supplement docstring")
NEW = [
 "closure_2026_12_03/OWNER_DECISIONS_OPEN_2026-12-03.md",
 "closure_2026_12_03/KSY1_kids_outer_systematics/ADDENDUM_2026-12-04_REVIEW.md",
 "closure_2026_12_04/MVS1_moving_sources_at_p9/RESULT.md",
 "closure_2026_12_07/KO3_kids_row12_instrument_repair/RESULT.md",
 "closure_2026_12_08/DPS1_donlon2025_new_pulsars_g16/RESULT.md",
 "closure_2026_12_08/PRX1_open_row_preregistration/PREREG_OPEN_ROWS.md",
 "closure_2026_12_08/PRX1_open_row_preregistration/PRX1_ADDENDUM_A3_G11A_SPECTROSCOPIC_CELL.md",
 "closure_2026_12_09/G11R1_g11a_grader_reconciliation",
 "closure_2026_12_10/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md",
 "closure_2026_12_10/CARLS_DECISION_2026-12-10_FRZ1_G11A_ERRATUM.md",
 "prep_2026/gaia_dr4_prep/CARLS_DECISION_2026-12-21_ROUND_READING.md",
 "prep_2026/gaia_dr4_prep/CARLS_DECISION_2026-12-21b_RMV_WORDING_ERRATUM.md",
 "closure_2026_12_21/RHOC2_all_rows_swing/G0b/RESULT.md",
 "closure_2026_12_16/CARLS_DECISION_2026-12-16_G11A_REREGISTRATION.md",
 "closure_2026_12_18/ZUD1_zhou_udg_independent_sample/RESULT.md",
 "closure_2026_12_21/RHOC1_critical_density_regrade/RESULT.md",
 "closure_2026_12_21/RHOC2_all_rows_swing/RESULT.md",
 "closure_2026_12_21/RHOC2_all_rows_swing/G10c/RESULT.md",
 "closure_2026_12_21/RHOC2_all_rows_swing/G16/RESULT.md",
 "closure_2026_12_21/FLP1_flip_shape_galaxies_clusters/RESULT.md",
 "closure_2026_12_21/MGR1_milky_way_gate_rescore",
 "closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/RESULT.md",
 "closure_2026_12_21/GDC1_cluster_gas_decider/RESULT.md",
 "closure_2026_12_21/LSC1_one_lensing_scale/RESULT.md",
 "closure_2026_12_21/JCF1_joint_cluster_fit/RESULT.md",
 "closure_2026_12_21/JCF1_joint_cluster_fit/jcf1_after.out",
 "closure_2026_12_21/JCF1_joint_cluster_fit/CARLS_DECISION_2026-12-21_G13A_NOT_DECIDED.md",
 "closure_2026_12_21/CLD_ten_cluster_doors/RESULT.md",
 "closure_2026_12_21/CLD_ten_cluster_doors/CARLS_DECISION_2026-12-21_RULE5_AS_WRITTEN_FOR_CLUSTERS.md",
 "closure_2026_12_21/CARLS_DECISION_2026-12-21_RULE_6_WORDING.md",
 "closure_2026_12_21/R6W1_rule6_wording_row17",
 "closure_2026_12_21/MBF_moving_body_form_b/RESULT_HOSTED.md",
 "closure_2026_12_21/MBF_moving_body_form_b/SYNTHESIS_2026-12-22.md",
 "closure_2026_12_21/SYN_joins_and_outside_equations/SYN17_no_outside_pull",
 "closure_2026_12_21/NWT_new_ways_to_a_theory/SYNTHESIS.md",
 "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT12_lens_samples/RESULT.md",
 "closure_2026_12_21/NWT_new_ways_to_a_theory/NWT32R_blind_review/REVIEW.md",
 "closure_2026_12_22/FRB1_friction_in_form_b/RESULT.md",
 "closure_2026_12_22/ENV2_are_the_gate_lenses_alone/RESULT.md",
 "closure_2026_12_22/ETM1_red_star_masses/RESULT.md",
 "closure_2026_12_22/HEQ1_wave_halo_equation/RESULT.md",
 "closure_2026_12_22/CXC2_bullet_scene/RESULT.md",
 "closure_2026_12_22/CLR1_closing_rule/RESULT.md",
 "closure_2026_12_22/CLR1_closing_rule/ADDENDUM_2.md",
 "closure_2026_12_22/CLR1_closing_rule/ADDENDUM_6.md",
 "closure_2026_12_23/FTC1_final_theory_card/RESULT.md",
 "closure_2026_12_22/CLR1_closing_rule/ADDENDUM_10.md",
 "closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-24_NEW_FORM_ON_RECORD.md",
 "closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-24_LAW_OF_A_LONE_GALAXY_ONLY.md",
 "closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-25_ANOTHER_ACTION_ON_RECORD.md",
 "closure_2026_12_24/FTC2_the_whole_theory/CARLS_DECISION_2026-12-26_EVEN_CLOCK_ON_RECORD.md",
 "closure_2026_12_25/THE_ANSWER_2026-12-25.md",
 "closure_2026_12_24/OPD1_outside_pull_on_discs/RESULT.md",
 "closure_2026_12_25/HBM5_why_the_two_programs_differ/RESULT.md",
 "closure_2026_12_26/SMD3_the_pilot_discs_left/RESULT.md",
 "closure_2026_12_26/SMD3_the_pilot_discs_left/smd3_run.out",
 "closure_2026_12_26/WBM25_do_the_two_readings_agree/RESULT.md",
 "closure_2026_12_26/WBM27_heavy_or_light_seen_apart/RESULT.md",
 "closure_2026_12_27/WBM28_hidden_stars_along_the_line_of_sight/RESULT.md",
 "closure_2026_12_27/DSB2_satellites_with_the_short_range_stiffness",
 "closure_2026_12_27/DFB1_do_lone_discs_test_form_b",
 "closure_2026_12_27/paper72_v1_9_final",
 "deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score",
]
for p in NEW:
    if not os.path.exists(os.path.join(ROOT, p)): sys.exit(f"SUPPLEMENT path missing: {p}; nothing written")
    if f'"{p}"' in sup: sys.exit(f"SUPPLEMENT path listed already: {p}; nothing written")
sup = once(sup, ' "closure_2026_12_08/paper72_v1_9",\n', ' "closure_2026_12_08/paper72_v1_9",\n' + "".join(f' "{p}",\n' for p in NEW), "supplement paths")

# ------------------------------------------------------------------ Zenodo metadata
def plain(s):
    """the abstract's paragraph as plain text for Zenodo's page"""
    for x, y in (("~", " "), ("\\,", " "), ("``", '"'), ("''", '"')): s = s.replace(x, y)
    if "\\" in s or "$" in s: sys.exit("ABSTRACT holds TeX that Zenodo's page cannot show; nothing written")
    return s
d = zen["metadata"]["description"]
d = once(d, "Working note, version 1.9 (2026-12-08; v1.8:", "Working note, version 1.9 (2026-12-27; v1.8:", "description: version")
m = re.findall(r"<p>Version 1\.9 states where the record stands after the week of 2026-12-02 .*?</p>", d)
if len(m) != 1: sys.exit("DESCRIPTION paragraph on version 1.9 not found once; nothing written")
d = d.replace(m[0], "<p>" + plain(ABS) + "</p>")
d = once(d, "version 1.9 adds the owner's decisions of 2026-12-03 to 2026-12-08 that set or moved a gate word, the frozen gate table and its red teams, the relativistic statement, the lanes of that week folded into Section 15 and this version's Lean file;",
 "version 1.9 adds the dated decisions of 2026-12-03 to 2026-12-27 that set or moved a word, the frozen gate table and its red teams, the relativistic statement, the lanes Section 15 lists (many of them by their result page only), and this version's Lean file with its false twin, and the Method section names the few items that are in the public repository and not in the zip;", "description: supplement")
zen["metadata"]["description"] = d

for p, t in ((TEXP, tex), (AUDP, aud), (SUPP, sup)):
    open(p, "w", encoding="utf-8").write(t)
json.dump(zen, open(ZEN, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
print(f"applied: TeX, audit, supplement builder and metadata now stand at version 1.9 of 2026-12-27 ({NT} theorems in its Lean file)")
