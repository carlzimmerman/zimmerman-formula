#!/usr/bin/env python3
"""Apply the version 1.9 edits to PAPER72's TeX source, its audit script, its supplement builder and its Zenodo metadata, in place.

Version 1.9 folds in 2026-12-02 to 2026-12-08, after version 1.8 was deposited (DOI 10.5281/zenodo.24667539): the gate table
on which the record is now graded (ARA3's sixteen gates and the seventeenth row G16), the owner's decisions that set or moved a
gate word in that week (P9, 2026-12-03d; the G8 package, 2026-12-04; G16, 2026-12-07l and 2026-12-07n; G10b canonical and G10d,
2026-12-08a), the lanes of that week that change or inform a gate, the candidate completions graded and closed, and the week's
deposits. It states the standing state: BOUNDED SURVIVAL, the record open, the push continuing, the five FAILS with their numbers.
No lane's label changes.

Every edit is anchored on an exact string of the version 1.8 source; if an anchor is missing or not unique nothing is written. The
script refuses to run on a source that is already version 1.9. It computes no number of the theory: every number in the inserted
text is quoted from a committed file, and the audit entries added here (audit_block_v1_9.py.txt) check each one. The only value it
reads is the count of theorems in this version's Lean certificate, which the audit recounts.

Run from anywhere inside the repository:  python3 apply_v1_9.py
NOT DEPOSITED. A deposit needs the owner's own "publish". kappa = 1/2 and 5.41 FITTED; not theory closed. Adopts nothing.
"""
import json, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, "..", ".."))
PAP = os.path.join(ROOT, "qwen_claude_field_theory", "papers_2026")
TEXP = os.path.join(PAP, "PAPER72_law_with_cold_dark_energy_counted_once_2026.tex")
AUDP = os.path.join(PAP, "PAPER72_audit.py")
SUPP = os.path.join(PAP, "PAPER72_build_supplement.py")
ZEN = os.path.join(PAP, "PAPER72_law_with_cold_dark_energy_counted_once_2026.zenodo.json")
tex = open(TEXP, encoding="utf-8").read()
aud = open(AUDP, encoding="utf-8").read()
sup = open(SUPP, encoding="utf-8").read()
zen = json.load(open(ZEN, encoding="utf-8"))
if "Working note (PAPER72), version 1.9" in tex:
    sys.exit("source is already version 1.9; nothing done")


def once(text, anchor, new, what):
    n = text.count(anchor)
    if n != 1:
        sys.exit(f"ANCHOR ({what}) found {n} times; nothing written")
    return text.replace(anchor, new)


def after(text, anchor, add, what):
    return once(text, anchor, anchor + add, what)


def before(text, anchor, add, what):
    return once(text, anchor, add + anchor, what)


LEAN = os.path.join(HERE, "PAPER72_v1_9.lean")
if not os.path.exists(LEAN):
    sys.exit("Lean certificate missing: PAPER72_v1_9.lean; nothing written")
NT = len(re.findall(r"^\s*(?:theorem|lemma)\s", open(LEAN, encoding="utf-8").read(), flags=re.M))

# ------------------------------------------------------------------ TeX: version lines
tex = once(tex, "% PAPER72 v1.8 (2026-11-29; v1.7 2026-11-15, deposited 2026-11-15 UTC;",
           "% PAPER72 v1.9 (2026-12-08; NOT DEPOSITED; v1.8 2026-11-29, deposited 2026-11-30 UTC; v1.7 2026-11-15, deposited 2026-11-15 UTC;", "comment line")
tex = once(tex, "Working note (PAPER72), version 1.8, 2026-11-29 (v1.7: DOI 10.5281/zenodo.24249046;",
           "Working note (PAPER72), version 1.9, 2026-12-08 (v1.8: DOI 10.5281/zenodo.24667539; v1.7: DOI 10.5281/zenodo.24249046;", "version line")

# the "what changed" paragraph for 1.8 takes the place of the one for 1.7, which moves below the abstract
lines = tex.split("\n")
i17 = [i for i, l in enumerate(lines) if l.startswith(r"\paragraph{What changed since version 1.7.}")]
i16 = [i for i, l in enumerate(lines) if l.startswith(r"\paragraph{What changed since version 1.6.}")]
if len(i17) != 1 or len(i16) != 1 or i17[0] > i16[0]:
    sys.exit("ANCHOR (what-changed paragraphs) not as expected; nothing written")
old17 = lines[i17[0]]
CHANGED = r"""\paragraph{What changed since version 1.8.} Version 1.8 (DOI 10.5281/zenodo.24667539) is unchanged in every sentence that is still true; version 1.9 adds Section~15 and dated additions marked ``Version 1.9'' in Sections~13 and 14. Everything it adds is of 2026-12-02 to 2026-12-08. The record now grades form B on seventeen gates, sixteen frozen on 2026-12-03 and one added on 2026-12-07. By the owner's decisions the tally is 10 PASSES, 5 FAILS and 2 NOT DECIDED on both footings. The owner moved the dust stiffness to P9, graded the health gate by one global time with the light-cone fail printed beside it, read the pulsar row as NOT DECIDED for form B, and moved two red-teamed sub-rows of the rotation-curve gate to NOT DECIDED (RED TEAM) while the gate as a whole still fails. Every candidate completion graded that week fails at a named item. The record is not closed: BOUNDED SURVIVAL is the standing state and the push continues. No lane's label changes."""
lines[i17[0]] = CHANGED
lines[i16[0]:i16[0]] = [old17, ""]
tex = "\n".join(lines)

ABSTRACT = r"""Version 1.9 states where the record stands after the week of 2026-12-02 (Section~15). Form B is graded on seventeen gates, and by the owner's decisions it passes 10, fails 5 and is not decided on 2, on both footings. It fails the action gate, because rules 5 and 6 are put in by hand; the wide binaries, because it predicts Newtonian binaries; rotation curves, through the low-surface-brightness discs and the HI-rich ultra-diffuse galaxies, which sit 0.65 to 0.73 dex below it; KiDS lensing at 0.5 to 1.1 Mpc, short by 0.14 dex with rule 6's layout; and the outer cluster shear, 4.41 sigma with statistics only. The Gaia DR4 wide-binary label and the pulsars' vertical field are not decided. Every candidate covariant completion graded that week fails at a named item. The owner did not close the record: BOUNDED SURVIVAL is the standing state, and the push continues.
"""
tex = once(tex, "and the layout that conserves charge fails the forest.\nWe list what is open,",
           "and the layout that conserves charge fails the forest.\n" + ABSTRACT + "We list what is open,", "abstract")

tex = after(tex, "No lane's label changed. Gaia DR4 on 2026-12-02 can count against the form and cannot confirm it. The theory is not closed.",
            " Version 1.9: the Gaia DR4 wide-binary label read UNDECIDED on both footings, and the dust stiffness was moved to P9 on 2026-12-03, a choice made after the data (Section~15).", "14.7 where this leaves the form")

SEC15 = r"""\section{Version 1.9: the seventeen gates, the decisions and lanes of 2026-12-02 to 2026-12-08, and where the record stands}
Everything in this section is of 2026-12-02 to 2026-12-08, after version 1.8 was deposited (DOI 10.5281/zenodo.24667539). It adds the gate table on which the record is now graded, the owner's decisions that set or moved a gate word in that week, and the lanes of that week that change or inform a gate. It is a record of where things stand, not a new grade, and it changes no lane's label. The footings are never pooled; $\kappa=\tfrac12$ and the share 5.41 are fitted.

\subsection{The standing state: BOUNDED SURVIVAL, the record open}
On 2026-12-08 the owner was asked whether to close the record now as BOUNDED SURVIVAL, and answered ``No, keep pushing''. The decision reads: ``It stays open and the push continues toward COMPLETE SURVIVAL.'' BOUNDED SURVIVAL, the closure statement of Section~13 with its dated notes, ``remains the standing state, not a closing word.'' COMPLETE SURVIVAL would need one covariant action, rules 5 and 6 derived, every gate graded and no standing fail unexplained; on the evidence now on disk it is not reachable. A record-wide freeze, a dated snapshot of every word and hash, opens once the lanes still running have landed; it is not a stop.

\subsection{The seventeen gates}
On 2026-12-03 a lane froze one table of sixteen gates, G0 to G15, and graded form B on each, on both footings. On 2026-12-07 the owner added a seventeenth row, G16. The words below are the owner's, by the decisions of Section~15.3; the deciding numbers are the table's unless another source is named.
{\footnotesize
\begin{longtable}{@{}p{0.9cm}p{3.6cm}p{2.9cm}p{7.6cm}@{}}\toprule
Gate & What it asks & Word (both footings) & Deciding number\\\midrule\endhead
G0 & the action & FAILS & rules 5 and 6 are put in by hand; the clock's own flow delivers 1--7\,\% (2--12\,\% when seeded) of the charge the law's halo needs\\
G1 & Cassini & PASSES & max $Q_2$ $1.9\times10^{-34}$\,s$^{-2}$, 3.6e-8 of Park's line at $L_\star=24$\,pc\\
G2 & wide binaries & FAILS & form B predicts $\gamma_v-1=8.1\times10^{-6}$ at 20\,kAU: Newtonian\\
G3 & PPN and the planets & PASSES & $\gamma-1$ remainder at most 9.8e-14 / 1.3e-13 to 10\,AU\\
G4 & speed of gravitational waves & PASSES & $c_T=c$ in the principal part\\
G5 & lensing slip & PASSES & $\Psi_1=\Phi_1$ exactly at $O(GM)$\\
G6 & outer globular clusters & PASSES & by construction: $L_\star\ge21.7$ / 22.9\,pc is the floor of the lane that set it\\
G7 & no particle & PASSES & cold dark energy is a gravitating field component\\
G8 & health & PASSES, with limits & by the owner's package; the light-cone criterion FAILS, printed beside\\
G9 & preferred-frame PPN & PASSES & $\alpha_1=\alpha_2=0$ at PPN order\\
G10 & rotation curves & FAILS, through G10c & G10c: AGC\,114905 $-0.73$\,dex and 105 HI-rich ultra-diffuse galaxies $-0.65$\,dex below form B\\
G11 & KiDS lensing & FAILS & G11a, graded with rule 6's layout at P9 (central corner, each region counted once): 0.5--1.1\,Mpc short by +0.142 / +0.139\,dex (+6.2 / +6.0\,$\sigma$); 1.3--2.7\,Mpc over by about 0.32\,dex\\
G12 & the Gaia DR4 Milky Way curve & PASSES & $\chi^2$ form B 7.72 against the best predicted halo 7.24 (canonical), 7.01 against 7.24 (alt)\\
G13 & clusters & FAILS & G13a: ZN4 +4.41 with statistics only, about +3.0 to +3.5 with systematics\\
G14 & the CMB & PASSES & by construction: the share 5.41 is fitted to the CMB\\
G15 & the Gaia DR4 wide-binary label & NOT DECIDED & $+2.19$\,$\sigma$ from Newton (canonical), $+2.75$\,$\sigma$ (alt); the label UNDECIDED on both\\
G16 & the pulsars' vertical field & NOT DECIDED & form B does not fix the vertical field; the exact-field reading alone FAILS, printed beside\\\bottomrule
\end{longtable}}
\textbf{The tally by decision: 10 PASSES / 5 FAILS / 2 NOT DECIDED over seventeen rows}, on both footings. FAILS: G0, G2, G10, G11, G13. NOT DECIDED: G15, G16. The frozen table itself still prints its own words, 9 PASSES, 6 FAILS and 1 NOT DECIDED over sixteen gates; it is left as committed. Its G11a number, short by 0.68--0.77\,dex at 0.5--1\,Mpc, is the truncated halo read before rule 6; the row above carries the grade made with rule 6's layout at P9.

\subsection{The owner's decisions of the week}
\begin{itemize}
\item \textbf{The dust stiffness moves to P9} (2026-12-03): mu\_K = 1e9 per Mpc. At P9 the dust term's range is about 200\,AU, so the stiffness does not keep the cold dark energy out of galaxies; in the decision's words, ``Rule 6 alone keeps the cold dark energy out of them.'' A head-to-head lane found that P9 passes 7 of the 8 data rows it graded. The stiffness was chosen after the data.
\item \textbf{The health gate G8} (2026-12-04): ``PASSES, with limits'', graded by one global time with no closed signal loops. Printed beside it: ``Criterion A, the light cone, reads FAILS for form B and for every theory of its family''. The criterion was chosen after the row had been graded.
\item \textbf{The pulsar row G16} (2026-12-07). It was added as FAILS on both footings, then read as NOT DECIDED for form B: form B does not fix the cold component's shape around a disc, and a vertical row is scored kill-only on a bracket of three readings, of which the pulsar lane graded one. Printed beside it: the exact-field reading alone FAILS, at about 2 to 4 sigma; the round reading was read on the pulsars only after the result; NOT DECIDED is not PASSES. The row was made a gate after it had been graded, and its word has been changed once.
\item \textbf{The rotation-curve sub-rows} (2026-12-08). To the question whether to move G10b canonical and G10d from FAILS to NOT DECIDED (RED TEAM) the owner answered ``Yes, move both''. Printed beside G10b canonical, permanently: the graded +0.170 against the 0.15 line (bootstrap sd 0.127); alt PASSES at +0.090. Printed beside G10d: the graded +0.210 / +0.189\,dex with a Kroupa IMF against the 0.15 line. A red-team lane found that both sit inside the uncertainty their own source data state: SPARC's stated inclination or distance errors, shifted coherently, cross the line at +0.25 / +0.75 of their sigma, and the record's own Kroupa-to-Salpeter range crosses it for the ellipticals. G10c does not: AGC\,114905 needs its inclination 7.5 to 9.4 sigma below the measured value. So G10 as a whole still FAILS, through G10c, and the tally is unchanged.
\end{itemize}

\subsection{The form's relativistic statement}
On 2026-12-05 a lane wrote form B's relativistic statement in one file, with every quoted line checked by an audit. Its regime map says where the form is the law: in isolated galaxies inside the third caustic, by rules 4 and 6 at P9. The action's own static weak limit carries the dust term, whose range at P9 is about 200\,AU, ``so no static solution of the action yields the law in galaxies''. It states, as this note does: ``No registered prediction has come true.''

\subsection{The lanes of the week that change or inform a gate}
None of these lanes changes a gate word by itself; a word changes only by the owner's dated decision.
{\footnotesize
\begin{longtable}{@{}p{1.5cm}p{1.1cm}p{5.4cm}p{7.0cm}@{}}\toprule
Lane & Gate & Word & Note\\\midrule\endhead
RTG10 & G10 & G10b canonical and G10d NOT DECIDED (RED TEAM); G10c FAILS & the red team the owner's decision of 2026-12-08 adopts\\
EIM1 & G10d & NOT EVALUABLE (frozen) & as information, with measured IMFs and hot gas: +0.055 / +0.037 (G + gas), +0.111 / +0.091 (C + gas)\\
EIM2, EIM3 & G10d & 8\,R$_e$ MEASURED (6 of 7); REPRODUCED & the ellipticals' outward growth is in the data and another team's X-ray masses give the same\\
FBR1 & G11 & G11a FAILS / FAILS with rule 6 at P9 & central corner at 0.5--1.1\,Mpc: +0.077 / +0.074\,dex (+3.3 / +3.2\,$\sigma$) before the lane's double-count fix, +0.142 / +0.139 after; 1.3--2.7\,Mpc over by 0.671 / 0.673\,dex before and about 0.32 after, a group that depends on the neighbour term (with the two-halo term instead it reads +0.140); the inner three groups within about 2\,$\sigma$\\
ISO1 & G11 & FAILS / FAILS & the model's inputs conditioned on the survey's isolation selection\\
OSK1 & G11 & FIT INADEQUATE & one multiplier on the cold dark energy outside $R_3$: $\hat m$ 1.454 / 1.435, $\chi^2$ 131.2 / 135.2 over 48\\
CRL1 & G11 & FAILS EVEN AT THE UPPER BOUND & form B's own correlated matter does not close the gap beyond 0.5\,Mpc\\
RTG13 & G13 & canonical: FAILS. alt: FAILS. & the outer cluster shear survives its red team\\
PSR1 & G16 & HALO PREFERRED (exact field) & every row carries the flag NEITHER DESCRIBES THE DATA\\
RKZ4 & G16 & NO VERDICT for form B (canonical); DEPENDS ON THE ERROR ADOPTED (alt) & the vertical force's radial profile, 43 rows\\
RKZ5 & G16, G12 & ROUND SEPARATED & the round readings fit only with a disc scale length of about 1.9 to 2.2\,kpc, against the star counts' 2.64 +- 0.13 kpc\\
MWH1 & G12 & BRACKETS THE FLIP & the published halo-free census does not settle the footing\\
MWK2 & G12 & every corner word HOLDS & on the record's law in place of another interpolating function; H2 moves from $-8.97$ to $-8.01$\\
PAL1 & G6, G2 & Pal\,4 FORM B CONSISTENT, FRAGILE; Pal\,14 NOT EVALUABLE (TIDES) & Pal\,4: $\Delta\chi^2$ (form B $-$ Newton) +1.78 / +1.82 against the 3.84 line\\
P4R1 & G2 & NOT ROBUST & Pal\,4's rejection of the unscreened law ($L_\star=0$): central +15.09 / +17.08 NEWTON PREFERRED; the frozen justified corner $-0.92$ / $-0.62$ FORM B CONSISTENT\\
TTA1 & G2 & NO POWER; NO SWITCH & the tidal-tail asymmetry does not switch on across $L_\star$\\
INV1 & G13 & (c) NEITHER on both footings & the hot systems' residual has no common phase-space ceiling and is not proportional to the gas\\
RGE2 & row 40 & BOUND: CANNOT CHANGE THE READING & the Euclid wide lenses' row reads unchanged under the adopted rule, FRAGILE\\\bottomrule
\end{longtable}}
P4R1 matters for G2: no screen key on the record passes the wide binaries, Pal\,4 and Mars together, and the open door is empirical. Pal\,4 rejects the unscreened law in every justified cell taken one factor at a time and does not reject it when the justified choices are combined; the load-bearing input is the cluster's mass-to-light ratio.

\subsection{The candidate completions graded and closed}
The action gate G0 fails because rules 5 and 6 come from no action, and the joint is not constructible in form B's action family (Section~14.1). That week the record graded every candidate completion named to it, each with criteria frozen before any number.
{\footnotesize
\begin{longtable}{@{}p{1.6cm}p{6.0cm}p{7.4cm}@{}}\toprule
Lane & What was graded & Word\\\midrule\endhead
CAN1 & a candidate covariant action $S[g,\Phi]$, two families & FAILS AT 4 (family A first fails at 2, family B at 4; family B also FAILS LOCALLY at 7)\\
CAN2 & the $\Pi$-ratio screen, a replacement for form B's blend & FAILS AT 4 (items 1, 2, 3 and 7 pass)\\
FQ1 & the $f(Q)$ route & FAILS AT 2 (Cassini), on both footings; items 3 and 5b also fail\\
NLW1 & a Ricci-tensor nonlocal action & FAILS AT (ii); (iii) also FAILS (Cassini)\\
FPP2 & the open cells O3 to O6 & O3, O4a, O4b, O5a and O6b CLOSED; O5b went on to FQ1; O6a CLOSED as frozen, its grader not converged\\
O6C1 & O6a's all-space self-force, carried to convergence & NOT CONVERGED as frozen; at Newtonian order O6a is QUMOND\\
SBC1 & a smooth rational screen in place of the $\Pi^6$ blend & FAILS AT 1 on both scale choices; deposited as a note (DOI 10.5281/zenodo.24958265)\\
RGR1 & a regulated clock fold & C2 FAILS as frozen\\\bottomrule
\end{longtable}}
So G0 stands: no completion on the record derives rules 5 and 6.

\subsection{The deposits of the week}
Each was made on the owner's own go and is a record of its own: the Gaia DR4 first measurements (DOI 10.5281/zenodo.24808043); the hidden-triple veto variant (DOI 10.5281/zenodo.24807968); the KiDS isolation note (DOI 10.5281/zenodo.24848133); the explainer on the wide-binary question (DOI 10.5281/zenodo.24863666); the Gaia DR4 wide-binary results note, whose registered label is UNDECIDED on both footings (DOI 10.5281/zenodo.24878866); the postulate note (DOI 10.5281/zenodo.24900125); and the smooth-screen note (DOI 10.5281/zenodo.24958265).

\subsection{What is not folded in}
Lanes of the week that change or inform no gate are not folded in: the comet and Oort-cloud lanes, the Gaia DR4 epoch fetches, the two-phase medium's lanes (Path A) and the second form's lanes (form C, closed in the member sense). Lanes of 2026-11-30 and 2026-12-01 are not folded in. Two lanes were still running when this version was written, the KiDS early-type re-grade and the third stage of the HI-flaring lane; neither has a word here.

\subsection{Where this leaves the form}
The standing state is BOUNDED SURVIVAL and the record is open. Form B passes 10 of the seventeen rows on both footings. It fails five: G0, because rules 5 and 6 are rules and not solutions of the action; G2, because it predicts Newtonian wide binaries ($\gamma_v-1=8.1\times10^{-6}$ at 20\,kAU); G10, through the low-surface-brightness discs and the HI-rich ultra-diffuse galaxies ($-0.73$ and $-0.65$\,dex); G11, KiDS lensing at 0.5 to 1.1\,Mpc (short by +0.142 / +0.139\,dex with rule 6's layout at P9); and G13, the outer cluster shear (+4.41 with statistics only). G15 and G16 are not decided, and NOT DECIDED is not PASSES. Two constants are fitted, one integer is chosen by looking, and the stiffness P9 was chosen after the data. No registered prediction has come true. The theory is not closed.

"""
tex = before(tex, "\\section{Our own estimates}", SEC15, "Section 15")

METHOD = r"""Version 1.9's items are under \texttt{closure\_2026\_12\_02/} to \texttt{closure\_2026\_12\_08/}, with the frozen gate table under \texttt{closure\_2026\_12\_03/}; the script that wrote this version's edits is under \texttt{closure\_2026\_12\_08/paper72\_v1\_9/}. None of these is registered as a new prediction and none relabels an earlier lane. This version's Lean file (@NT@ theorems) certifies the step from the numbers Section~15 quotes to the words and the counts: the seventeen words give 10 / 5 / 2 and name the five FAILS, G10's parent fails through G10c, and each quoted number sits on the side of its line that its word says. It compiles against the repository's Mathlib build with no error, and its twin of a false count fails to compile. It certifies arithmetic, not physics, and no number.

"""
METHOD = METHOD.replace("@NT@", str(NT))
tex = before(tex, "\\end{document}", METHOD, "Method")

# ------------------------------------------------------------------ audit
aud = once(aud, '("version 1.8, 2026-11-29 (v1.7: DOI 10.5281/zenodo.24249046", P72z,',
           '("v1.7: DOI 10.5281/zenodo.24249046", P72z,', "audit version entry")
aud = once(aud, '("version line", "Working note (PAPER72), version 1.8" in TEX)', '("version line", "Working note (PAPER72), version 1.9" in TEX)', "audit rule")
BLOCK = open(os.path.join(HERE, "audit_block_v1_9.py.txt"), encoding="utf-8").read()
aud = before(aud, "J = [\n", BLOCK, "audit block")
ARITH = '''A += [
 ("This version's Lean file (%d theorems)", _v7_theorems("closure_2026_12_08/paper72_v1_9/PAPER72_v1_9.lean"), "%d"),
]
''' % (NT, NT)
aud = before(aud, "NOTES = [\n", ARITH, "audit arithmetic")

# ------------------------------------------------------------------ supplement builder
sup = once(sup, "The shared checkout has diverged from origin",
           "Version 1.9 adds the items of its Section 15: the owner's decisions of 2026-12-03d (P9), 2026-12-04 (G8), 2026-12-07l and\n"
           "2026-12-07n (G16) and 2026-12-08a; the frozen gate table ARA3, the G11a grades at P9 (FBR1, ISO1, OSK1, CRL1) and the red teams RTG10 and RTG13; the relativistic statement RTS1;\n"
           "the lanes EIM1-3, PSR1, RKZ4, RKZ5, MWH1, MWK2, PAL1, P4R1, TTA1, INV1 and RGE2; the completions CAN1, CAN2, FQ1, NLW1, FPP2, O6C1,\n"
           "SBC1 (with its note's deposit record SBN1) and RGR1; the closure ledgers CLX1 and CLX2; and the script that wrote this version's\n"
           "edits with its Lean certificate.\n"
           "The shared checkout has diverged from origin", "supplement docstring")
V9P = '''
 # version 1.9
 "closure_2026_12_03/OWNER_DECISION_2026-12-03d_ADOPT_P9_STIFFNESS.md",
 "closure_2026_12_04/OWNER_DECISION_2026-12-04_G8_PACKAGE.md",
 "closure_2026_12_07/OWNER_DECISION_2026-12-07l_PULSAR_VERTICAL_FIELD_ROW.md",
 "closure_2026_12_07/OWNER_DECISION_2026-12-07n_G16_NOT_DECIDED_FOR_FORM_B.md",
 "closure_2026_12_08/OWNER_DECISION_2026-12-08a_KEEP_PUSHING_G10B_G10D_FREEZE_KIT.md",
 "closure_2026_12_03/ARA3_action_search_all_gates/formB_full_gates",
 "closure_2026_12_03/STF2_stiffness_head_to_head/RESULT.md",
 "closure_2026_12_03/RTG10_red_team_g10_rows",
 "closure_2026_12_03/RTG13_red_team_cluster_shear/RESULT.md",
 "closure_2026_12_03/FBR1_form_b_rows_at_p9",
 "closure_2026_12_03/ISO1_g11a_isolation_selection/RESULT.md",
 "closure_2026_12_03/OSK1_outskirts_one_parameter/RESULT.md",
 "closure_2026_12_03/CRL1_correlated_component_g11a/RESULT.md",
 "closure_2026_12_05/RTS1_relativistic_theory_specification",
 "closure_2026_12_07/EIM1_elliptical_imf_and_hot_gas_regrade",
 "closure_2026_12_07/EIM2_elliptical_outer_radii_data_reach",
 "closure_2026_12_07/EIM3_elliptical_other_xray_masses",
 "closure_2026_12_07/PSR1_pulsar_line_of_sight_accelerations",
 "closure_2026_12_08/RKZ4_vertical_force_radial_profile",
 "closure_2026_12_08/RKZ5_disc_scale_length_from_kz_rows",
 "closure_2026_12_07/MWH1_halo_free_mw_census/RESULT.md",
 "closure_2026_12_07/MWK2_census_corners_on_the_law",
 "closure_2026_12_07/PAL1_outer_halo_globulars",
 "closure_2026_12_08/P4R1_pal4_robustness",
 "closure_2026_12_07/TTA1_tidal_tail_asymmetry",
 "closure_2026_12_07/INV1_residual_source_tomography",
 "closure_2026_12_07/RGE2_g7_bound_on_the_band",
 "closure_2026_12_07/CAN1_candidate_covariant_action/RESULT.md",
 "closure_2026_12_07/CAN2_pi_ratio_screen/RESULT.md",
 "closure_2026_12_07/FQ1_fq_route",
 "closure_2026_12_07/NLW1_nonlocal_woodard",
 "closure_2026_12_07/FPP2_open_cells_O3_O6",
 "closure_2026_12_07/O6C1_o6a_selfforce_convergence",
 "closure_2026_12_07/SBC1_smooth_convex_screen",
 "closure_2026_12_07/SBN1_smooth_screen_note_DRAFT/SBN1_record.json",
 "closure_2026_12_07/RGR1_regulated_clock_fold/RESULT.md",
 "closure_2026_12_07/CLX1_closure_ledger",
 "closure_2026_12_08/CLX2_closure_decision_batch",
 "closure_2026_12_08/paper72_v1_9",
]
'''
sup = once(sup, ' "closure_2026_11_28/deposit_nogo1_v1_2/DEPOSIT_RECORD.md",\n]\n',
           ' "closure_2026_11_28/deposit_nogo1_v1_2/DEPOSIT_RECORD.md",' + V9P, "supplement PATHS")

# ------------------------------------------------------------------ Zenodo metadata (what a deposit would send; nothing is sent)
md = zen["metadata"]
if md.get("version") != "1.8":
    sys.exit("Zenodo metadata is not at version 1.8; nothing written")
md["version"] = "1.9"
d = md["description"]
HEAD = "<p><b>Working note, version 1.8 (2026-11-29; v1.7: DOI 10.5281/zenodo.24249046;"
if d.count(HEAD) != 1:
    sys.exit("ANCHOR (Zenodo description head) not found once; nothing written")
d = d.replace(HEAD, "<p><b>Working note, version 1.9 (2026-12-08; v1.8: DOI 10.5281/zenodo.24667539; v1.7: DOI 10.5281/zenodo.24249046;")
TAIL = "<p>We list what is open, the measurement that would decide each item, and our own wrong estimates.</p>"
if d.count(TAIL) != 1:
    sys.exit("ANCHOR (Zenodo description tail) not found once; nothing written")
d = d.replace(TAIL, "<p>" + ABSTRACT.strip().replace("Section~15", "Section 15") + "</p>" + TAIL)
SUPT = "version 1.8 adds the owner's three decisions of 2026-11-29,"
if d.count(SUPT) != 1:
    sys.exit("ANCHOR (Zenodo supplement sentence) not found once; nothing written")
d = d.replace(SUPT, "version 1.9 adds the owner's decisions of 2026-12-03 to 2026-12-08 that set or moved a gate word, the frozen gate table and its red teams, the relativistic statement, the lanes of that week folded into Section 15 and this version's Lean file; " + SUPT)
md["description"] = d

open(TEXP, "w", encoding="utf-8").write(tex)
open(AUDP, "w", encoding="utf-8").write(aud)
open(SUPP, "w", encoding="utf-8").write(sup)
json.dump(zen, open(ZEN, "w", encoding="utf-8"), indent=1, ensure_ascii=False)
open(ZEN, "a", encoding="utf-8").write("\n")
print(f"applied: TeX, audit, supplement builder and Zenodo metadata are now version 1.9; Lean theorems {NT}")
print("NOT DEPOSITED. A deposit needs the owner's own 'publish'. kappa = 1/2 and 5.41 FITTED; not theory closed. Adopts nothing.")
