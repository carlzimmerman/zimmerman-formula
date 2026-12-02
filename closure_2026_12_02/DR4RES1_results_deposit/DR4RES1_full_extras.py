#!/usr/bin/env python3
"""DR4RES1 full results (version 2.0 of the results record): the material the kit did not know about before release
day, added on 2026-12-02 after the registered chain completed. Imported by DR4RES1_generate.py; never run alone.

  plain_summary(F, D, rel)      page one for a non-specialist (what was tested, the two numbers with both errors, the
                                registered label, what UNDECIDED means in the outcome map's own sentence, what is owed)
  erratum(F, D, rel)            the anisotropy frame defect (NOTE_2026-12-02_ANISOTROPY_FRAME_DEFECT.md, DR4AN1)
  registered_extra(F, D, rel)   seed label, DR4BR1's branch name, the stability sentence, C7 transport, notes by name
  post_hoc(F, D, rel)           POST HOC, INFORMATION ONLY: DR4HIS1, ARA5, AST1, DR4AN1, DR4NZ1 (if its RESULT exists)
  printed_lean(F)               Lean theorems on the PRINTED wide-binary numbers (outcome_map_dr4.out), twins by negation
  make_full_figures(...)        figures 1-4 of version 1.1 (DR4RES1_early_figures.py, unchanged) and figures 5-7

Every number, label and quote is a fact read from a named file (the Facts class of the generator); the audit re-reads
each and recomputes every plotted value of figures 5-7 with its own code (check C15). kappa = 1/2 FITTED; footings
never pooled; nothing here says the data favour the framework; the post hoc items carry no registered weight.
"""
import hashlib, importlib.util, json, os, re


class _NoMissing(Exception):
    pass


Missing = _NoMissing

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
FOOTS = ("canonical", "alt")
FOOT_TAG = {"canonical": "canonical", "alt": "alt footing"}
HIS = "closure_2026_12_02/DR4HIS1_every_prediction_tested/"
AN1 = "closure_2026_12_02/DR4AN1_split_direction_null/RESULT.md"
ARA5 = "closure_2026_12_03/ARA5_dr4_shape_test/"
AST1 = "closure_2026_12_03/AST1_astra_ideas_against_dr4/"
NZ1 = "closure_2026_12_03/DR4NZ1_noise_inflation/RESULT.md"
HC1 = "closure_2026_12_03/DR4HC1_hidden_companion_diagnostics/"
LEDF = "closure_2026_12_02/DR4LED1_result_ledger/LEDGER_dr4_2026_12_02_final.md"
W3S = "closure_2026_12_02/DR4BLK1_bulk_transport/w3_spotcheck_EARLY.json"
V11 = "closure_2026_12_02/DR4RES1_results_deposit/early_note_v1_1/DR4RES1_record_v1_1.json"
V10 = "closure_2026_12_02/DR4RES1_results_deposit/early_note/DR4RES1_record_v1.json"
ARA5_TEMPLATES = ("M1_ArmA", "M2_iso", "M3a_best", "M5_MG_1.137")


def tt(s):
    from_gen = s.replace("\\", r"\textbackslash{}")
    for a, b in (("_", r"\_"), ("&", r"\&"), ("%", r"\%"), ("#", r"\#"), ("$", r"\$")):
        from_gen = from_gen.replace(a, b)
    return r"\texttt{" + from_gen + "}"


# ------------------------------------------------------------------------------------------------ page one
def plain_summary(F, D, rel):
    S, L, w = D.S, D.L, D.w
    RWB = rel + "/RESULT_WIDE_BINARIES_2026-12-02.md"
    OMPY = "dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py"
    F.re("ps.und.om", OMPY, r'^    "UNDECIDED": "(.+?)",$', role="text")
    F.re("ps.und.plain", RWB, r"^(UNDECIDED means the registered .*?framework\.)", role="text", norm=True, dotall=True)
    F.re("tr.c7word", W3S, r"^(C7 archive spot-check of the bulk cones \(units\)): (TRANSPORT IDENTICAL)$", group=2, role="text")
    F.re("ps.npairs", rel + "/RESULT_WIDE_BINARIES_2026-12-02.md", r"\(G8; ([\d,]+) pairs;", role="number")
    w(r"\section*{Page one, in plain words}\label{sec:plain}")
    w(r"\textbf{What was tested.} Wide binaries are pairs of stars that orbit each other far apart, where the pull between them is weak. "
      r"For the " + S("ps.npairs") + r" pairs of the registered Gaia DR4 catalogue, a pipeline frozen before the data measured how fast the stars "
      r"move relative to each other compared with Newton's prediction. The result is one number per footing, $\hat\gamma$ (Newton's gravity gives "
      + S("rule.wb.newton") + r"). The two footings are two registered ways of setting the scale of the law; they are reported separately and "
      r"never combined.\par")
    for f in FOOTS:
        w(r"\textbf{" + f + r" footing:} $\hat\gamma=" + S(f"wb.{f}.gamma") + r"$, statistical error $" + S(f"wb.{f}.sigma_fit") +
          r"$, systematic error $\sigma_{\rm sys}(b)=" + S(f"wb.{f}.sys.b") + r"$, total error $" + S(f"wb.{f}.sigma_b") +
          r"$. Registered label: " + L(f"wb.{f}.label") + r".\par")
    w(r"\textbf{What the label means.} The outcome map's own sentence for it: ``" + S("ps.und.om") + r"''. In plain words, from the "
      r"release-day result file: ``" + S("ps.und.plain") + r"'' The registered result for the ratio statistic of the stiffness construction "
      r"is " + L("wb.R.label") + r" as well, and the Milky Way scorers print the labels listed in the next section.\par")
    w(r"\textbf{What is still owed.} The full archive comparison of the neighbour cones: the spot-check reads " + S("tr.c7word") +
      r" on the units compared so far, and the comparison of the two complete neighbour files follows when ESA's archive fetch completes. " +
      (r"The noise-inflation lane DR4NZ1 (post hoc) had finished when this version was built (Section~\ref{sec:posthoc})."
       if F.has(NZ1) else r"The noise-inflation lane DR4NZ1 (post hoc, information only) was not finished when this version was built.") +
      r" The Milky Way rows that need a published third-party analysis wait for one (Section~\ref{sec:unknown}).\par")
    w(r"\textbf{Erratum to version " + S("v11.version") + r"} (Section~\ref{sec:erratum}): its second figure showed lines of the frozen pipeline that "
      r"do not split the pairs by the direction they were meant to; those lines carry no reading. The main fit is unaffected.\par")


def version_facts(F):
    F.js("v11.doi", V11, ["doi"], role="text")
    F.js("v10.doi", V10, ["doi"], role="text")
    F.js("v11.concept", V11, ["concept_doi"], role="text")
    F.re("v11.version", V11, r'"record": "DR4RES1 results record, version (\S+) ', role="text")


# ------------------------------------------------------------------------------------------------ erratum
def erratum(F, D, rel):
    S, w = D.S, D.w
    NOTE = rel + "/NOTE_2026-12-02_ANISOTROPY_FRAME_DEFECT.md"
    F.re("err.off", NOTE, r"The two norths differ by (\S+ / \S+ / \S+) degrees", role="number")
    F.re("err.changed", NOTE, r"with both\s+angles in one frame (\S+ of \S+) pairs \((\S+) %\) change half", group=1, role="number", norm=True, dotall=True)
    F.re("err.pct", NOTE, r"with both\s+angles in one frame (\S+ of \S+) pairs \((\S+) %\) change half", group=2, role="number", norm=True, dotall=True)
    for f, k in (("canonical", 1), ("alt", 2)):
        F.re(f"err.fc.{f}", NOTE, r"With one frame the DR4 split is (\S+ \+- \S+) \(canonical\) and\s+(\S+ \+- \S+) \(alt\)", group=k, role="number", norm=True, dotall=True)
    F.re("err.word", NOTE, r"the lane's null test reads (SPLIT NOT SPECIFIC TO THE FIELD DIRECTION)", role="text")
    for f in FOOTS:
        F.re(f"err.aniso.{f}", rel + "/pipeline_dr4_fitlines.out", r"^  (\[aniso\] catalog \[a0 " + re.escape(FOOT_TAG[f]) + r"\]: .*)$", role="text")
    w(r"\section{ERRATUM: the anisotropy lines carry no reading}\label{sec:erratum}")
    w(r"\fbox{\parbox{0.97\linewidth}{\raggedright The frozen pipeline's \texttt{proj-PARALLEL}, \texttt{proj-PERPENDICULAR} and \texttt{[aniso]} lines compare "
      r"a position angle measured from \emph{celestial} north (the catalogue's \texttt{pa\_deg}) with a bearing to the Galactic centre measured "
      r"from \emph{Galactic} north. They therefore do not split the pairs by the projected angle to the Galactic centre. The two norths differ "
      r"by " + S("err.off") + r" degrees at the sixteenth, fiftieth and eighty-fourth percentiles of the pairs; with both angles in one frame " +
      S("err.changed") + r" pairs (" + S("err.pct") + r" per cent) change half. The second figure of version " + S("v11.version") + r" (DOI " + S("v11.doi") +
      r") showed those lines as printed. \textbf{They carry no reading.} Any earlier statement that the split's sign matched the pre-declared "
      r"one is withdrawn. The main fit does not use orientation and is unaffected: $\hat\gamma$, $\sigma_{\rm fit}$, $\sigma_{\rm sys}(b)$, the "
      r"registered rows and every label above stand as printed. Sources: \texttt{NOTE\_2026-12-02\_ANISOTROPY\_FRAME\_DEFECT.md} in the release "
      r"folder and \texttt{closure\_2026\_12\_02/DR4AN1\_split\_direction\_null/RESULT.md}.}}\par")
    w(r"The lines as printed (kept for the record, no reading): " + "; ".join(S(f"err.aniso.{f}") for f in FOOTS) + r". With both angles in one "
      r"frame (post hoc, information only, statistical errors only): canonical " + S("err.fc.canonical") + r", alt " + S("err.fc.alt") +
      r"; the lane's null test word: " + S("err.word") + r". Figure~\ref{fig:fig2} below repeats version " + S("v11.version") +
      r"'s second figure with this erratum in its caption.\par")


# ------------------------------------------------------------------------------------------------ registered extras
def registered_extra(F, D, rel, glob):
    S, L, w = D.S, D.L, D.w
    RWB = rel + "/RESULT_WIDE_BINARIES_2026-12-02.md"
    RES = rel + "/RESULT_2026-12-02.md"
    WBS = HIS + "wb_score_dr4.out"
    for f in FOOTS:
        pat = r"^    \[" + f + r"\] frozen label \(read\) \S+, gamma-hat \S+: branch (\S+) (\(.*?\)); (chi2 .*?) -- (a branch name is never a verdict and never a success)$"
        F.re(f"br.{f}", WBS, pat, group=1, role="label")
        F.re(f"br.{f}.why", WBS, pat, group=2, role="text")
        F.re(f"br.{f}.chi2", WBS, pat, group=3, role="text")
        F.re(f"br.{f}.never", WBS, pat, group=4, role="text")
    F.re("reg.stab", RES, r"^(Stated in the same sentence as the wide-binary labels: .*?no verdict weight\)\.)", role="text", norm=True, dotall=True)
    F.re("reg.stab.rung", RWB, r"(R_chance < 0\.001 rung \S+ pass \(it moves gamma-hat UP by \S+ to \S+ in every build\))", role="text")
    F.re("tr.c7line", W3S, r"^(C7 archive spot-check of the bulk cones \(units\)): (TRANSPORT IDENTICAL)$", group=1, role="text")
    F.re("tr.c7word", W3S, r"^(C7 archive spot-check of the bulk cones \(units\)): (TRANSPORT IDENTICAL)$", group=2, role="text")
    F.re("tr.c7rows", W3S, r"compared (\S+) archive rows with (\S+) bulk rows", group=1, role="number")
    F.re("tr.c7bulk", W3S, r"compared (\S+) archive rows with (\S+) bulk rows", group=2, role="number")
    F.re("tr.c7pairs", W3S, r"; (\S+) of (\S+) pairs fully covered;", group=1, role="number")
    F.re("tr.c7of", W3S, r"; (\S+) of (\S+) pairs fully covered;", group=2, role="number")
    F.re("tr.c7diff", W3S, r"only in the archive (\S+), only in the bulk (\S+),", group=1, role="number")
    F.re("tr.c7diff2", W3S, r"only in the archive (\S+), only in the bulk (\S+),", group=2, role="number")
    w(r"\subsection*{Registered results added in this version}")
    w(r"\textbf{Branch name (DR4BR1's naming rule, registered before the data).} The rule was run on the registered files by the history "
      r"lane DR4HIS1, which is itself post hoc; the name is read from its output (\texttt{wb\_score\_dr4.out}). " +
      "; ".join(f + r": branch " + L(f"br.{f}") + " " + S(f"br.{f}.why") + "; " + S(f"br.{f}.chi2") for f in FOOTS) + r". In DR4BR1's own words: ``" +
      S("br.canonical.never") + r"''.\par")
    w(r"\textbf{Stability requirements, stated with the labels as the release-day result file states them.} ``" + S("reg.stab") + r"'' From the "
      r"wide-binary result file: ``" + S("reg.stab.rung") + r"''.\par")
    w(r"\textbf{Neighbour-cone transport.} " + S("tr.c7line") + r": " + S("tr.c7word") + r" (" + S("tr.c7rows") + r" archive rows against " +
      S("tr.c7bulk") + r" bulk rows; only in the archive " + S("tr.c7diff") + r", only in the bulk " + S("tr.c7diff2") + r"; " + S("tr.c7pairs") +
      r" of " + S("tr.c7of") + r" candidate pairs fully covered). The full comparison of the two neighbour files follows when the archive fetch "
      r"completes.\par")
    G14 = rel + "/G14_cfg816_r_dr4.out"
    F.re("r.g14.primary", G14, r"^  (primary +R .*\[\S+\])$", role="text")
    F.re("r.g14.label", G14, r"^  PRIMARY LABEL: (\S+)", role="label")
    F.re("r.g14.nss", G14, r"^  (NSS-screened +R .*\[\S+\])$", role="text")
    F.re("led.final.states", LEDF, r"^(Row states: .*)$", role="text")
    w(r"\textbf{R statistic, the once-only run (G14).} From \texttt{G14\_cfg816\_r\_dr4.out} in the release folder: ``" + S("r.g14.primary") +
      r"''; NSS-screened branch: ``" + S("r.g14.nss") + r"''; CFG816's primary label " + L("r.g14.label") + r" (also in "
      r"\texttt{cfg816\_r\_dr4\_results.json}); the outcome map was re-run with it and prints the line quoted in Section~\ref{sec:wb}.\par")
    w(r"{\raggedright\textbf{The release-day ledger.} The registered rows are relayed by \texttt{closure\_2026\_12\_02/DR4LED1\_result\_ledger/LEDGER\_dr4\_2026\_12\_02\_final.md} "
      r"(" + S("led.final.states") + r"); the table of Section~\ref{sec:ledger} is this kit's own run of the same filler with the captures listed in the manifest.\par}")
    F.globlist("notes.rel", rel + "/NOTE_2026-12-02_*.md")
    w(r"{\raggedright\textbf{Notes of the release folder, by name:} " + "; ".join(tt(os.path.basename(x)) for x in F.d["notes.rel"]["value"].split("\n") if x) +
      r". \textbf{Owner decisions of 2026-12-02, by name:} " +
      "; ".join(tt(os.path.basename(p)) for p in sorted(glob.glob(os.path.join(ROOT, "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02*.md")))) +
      r". The departure files (Section~\ref{sec:dep}) include \texttt{closure\_2026\_12\_02/DR4SF1\_needed\_pairs\_route/DEPARTURES.md}.\par}")


# ------------------------------------------------------------------------------------------------ post hoc
def post_hoc(F, D, rel):
    S, w = D.S, D.w
    wbj = HIS + "wb_rows_dr4.json"
    for k in ("A", "B", "C", "D"):
        F.js(f"ph.his.wb.{k}", wbj, ["counts", k])
    F.re("ph.his.mw.cls", HIS + "mw_HISTORY.md", r"^(Classes: A = scored here as history .*?\(\d+\)\.)", role="text", norm=True, dotall=True)
    F.re("ph.his.h", HIS + "wb_score_dr4.out", r"^(WIDE-BINARY PART: H1 to H3 PASS)$", role="text")
    F.re("ph.his.p4", HIS + "wb_score_dr4.out", r"^    \[canonical\] (Arm B .*?)$", role="text")
    F.re("ph.his.p3", HIS + "wb_score_dr4.out", r"^    \[canonical\] (not falsified: .*?)$", role="text")
    ara = ARA5 + "ara5.json"
    for f in FOOTS:
        for m in ("M0_Newton", "M1_ArmA", "M5_MG_1.137"):
            F.js(f"ph.ara5.{f}.{m}.chi2", ara, ["tables", f, m, "chi2_0"], fmt=".1f")
        F.js(f"ph.ara5.{f}.M3a_best.chi2", ara, ["tables", f, "M3a_best", "chi2"], fmt=".1f")
        F.js(f"ph.ara5.{f}.M3a_best.rs", ara, ["tables", f, "M3a_best", "rs_best"], fmt="g")
        F.js(f"ph.ara5.{f}.M0_Newton.c", ara, ["tables", f, "M0_Newton", "c"], fmt=".3f")
        F.js(f"ph.ara5.{f}.M0_Newton.chi2c", ara, ["tables", f, "M0_Newton", "chi2_c"], fmt=".1f")
    F.js("ph.ara5.nbins", ara, ["K3", "rows"], fmt=None, role="text")
    nb = str(len(json.loads(F.d["ph.ara5.nbins"]["value"])))
    del F.d["ph.ara5.nbins"]
    F.re("ph.ara5.nb", ARA5 + "RESULT.md", r"chi2 over (\d+) bins", role="number")
    a1 = AST1 + "RESULT.md"
    F.re("ph.ast1.ms", a1, r"\(low minus high\) is (\S+ \+- \S+) at fixed s and (\S+ \+- \S+) at fixed s/r_M", group=1, role="number")
    F.re("ph.ast1.mx", a1, r"\(low minus high\) is (\S+ \+- \S+) at fixed s and (\S+ \+- \S+) at fixed s/r_M", group=2, role="number")
    F.re("ph.ast1.mstar", a1, r"the low-mass half \(M_tot < (\S+) Msun\)", role="number")
    F.re("ph.ast1.dchi", a1, r"pay Delta chi2 = (\S+ / \S+) against their own best", role="number")
    F.re("ph.ast1.lwb", a1, r"L_WB = (\S+ pc canonical / \S+ pc alt)", role="text")
    F.re("ph.an1.word", AN1, r"^\| DR4 \| canonical \| (\S+ \+- \S+) \| .*?\*\*(SPLIT NOT SPECIFIC TO THE FIELD DIRECTION)\*\* \|$", group=2, role="text")
    F.re("ph.an1.can", AN1, r"^\| DR4 \| canonical \| (\S+ \+- \S+) \| ", role="number")
    F.re("ph.an1.alt", AN1, r"^\| DR4 \| alt footing \| (\S+ \+- \S+) \| ", role="number")
    w(r"\section{POST HOC, INFORMATION ONLY}\label{sec:posthoc}")
    w(r"Every item in this section is post hoc: it was defined or run after the registered chain, carries no registered weight, uses "
      r"statistical errors only, and changes no label. None of it is a statement about any theory. Tonight's theory-construction lanes are "
      r"not Gaia results and are not reported here.", r"\begin{itemize}")
    w(r"\item \textbf{Every past DR4 prediction, as history (lane DR4HIS1; post hoc).} Each wide-binary or Milky Way prediction the record ever "
      r"made for DR4 was classified and, where today's files allow, scored by its own sealed rule, with no weight for the adopted theory. "
      r"Wide binaries: class A " + S("ph.his.wb.A") + r", B " + S("ph.his.wb.B") + r", C " + S("ph.his.wb.C") + r", D " + S("ph.his.wb.D") +
      r" rows; checks: " + S("ph.his.h") + r". Example rows, as printed: ``" + S("ph.his.p3") + r"''; ``" + S("ph.his.p4") + r"''. Milky Way: ``" +
      S("ph.his.mw.cls") + r"'' History row P7 (the anisotropy split) is governed by the boxed erratum: its line was scored on the split as "
      r"printed, and the split as printed carries no reading.")
    RWB = rel + "/RESULT_WIDE_BINARIES_2026-12-02.md"
    try:
        F.re("ph.rung.head", RWB, r"^## (Post hoc note: what the R_chance < 0\.001 rung removes \(information only; a hypothesis\))$", role="text")
        F.re("ph.rung.body", RWB, r"^## Post hoc note: what the R_chance < 0\.001 rung removes[^\n]*\n\n(.*?)(?:\n\n|\Z)", role="text", norm=True, dotall=True)
        w(r"\item \textbf{The composition of the ladder rung that removes probable chance pairs (release-day session; post hoc).} From "
          r"\texttt{RESULT\_WIDE\_BINARIES\_2026-12-02.md}, the section headed ``" + S("ph.rung.head") + r"'', quoted in full and marked by that "
          r"session as its hypothesis: ``" + S("ph.rung.body") + r"'' Post hoc.")
    except Missing:
        pass
    w(r"\item \textbf{The shape across separation (lane ARA5; post hoc).} The " + S("ph.ara5.nb") + r" registered separation bins (Figure~\ref{fig:fig6}) "
      r"were compared with templates computed for several laws, with no offset. $\chi^2$ per footing (canonical / alt): Newton " +
      S("ph.ara5.canonical.M0_Newton.chi2") + r" / " + S("ph.ara5.alt.M0_Newton.chi2") + r", or " + S("ph.ara5.canonical.M0_Newton.chi2c") + r" / " +
      S("ph.ara5.alt.M0_Newton.chi2c") + r" with one constant factor (" + S("ph.ara5.canonical.M0_Newton.c") + r" / " + S("ph.ara5.alt.M0_Newton.c") +
      r"); the unscreened Arm A law " + S("ph.ara5.canonical.M1_ArmA.chi2") + r" / " + S("ph.ara5.alt.M1_ArmA.chi2") + r"; Arm A switched off "
      r"inside the best screening radius on the lane's grid (" + S("ph.ara5.canonical.M3a_best.rs") + r" / " + S("ph.ara5.alt.M3a_best.rs") +
      r" kAU, the top of the grid) " + S("ph.ara5.canonical.M3a_best.chi2") + r" / " + S("ph.ara5.alt.M3a_best.chi2") +
      r"; the pipeline's declared shape at the framework's value " + S("ph.ara5.canonical.M5_MG_1.137.chi2") + r" / " + S("ph.ara5.alt.M5_MG_1.137.chi2") +
      r". Post hoc; statistical errors only; contamination by unseen companions can only raise the ratio.")
    w(r"\item \textbf{The excess by mass, and one screen length (lane AST1; post hoc).} Splitting the pairs at a total mass of " + S("ph.ast1.mstar") +
      r" solar masses, the low-mass half shows the larger excess; the inverse-variance mean difference (low minus high) is " + S("ph.ast1.ms") +
      r" at fixed separation and " + S("ph.ast1.mx") + r" at fixed scaled separation. The statistic was not frozen; the lane names a mass- or "
      r"brightness-dependent systematic as one candidate cause. In the lane's proxy, a single screen length short enough to leave the binaries "
      r"half-screened (" + S("ph.ast1.lwb") + r") costs the outer globular clusters $\Delta\chi^2=" + S("ph.ast1.dchi") + r"$. Post hoc.")
    w(r"\item \textbf{The direction-split null (lane DR4AN1; post hoc).} The split as the frozen pipeline classes it (" + S("ph.an1.can") +
      r" canonical, " + S("ph.an1.alt") + r" alt) was compared with random directions and with shuffled angles; the lane's word: " + S("ph.an1.word") +
      r". The same lane found the frame defect of the erratum. Post hoc.")
    nz_ok = False
    if F.has(NZ1):
        try:
            for f, tag in (("canonical", "canonical"), ("alt", "alt")):
                pat = r"^\| " + tag + r" \| \*\*(.+?)\*\* \| (\S+ / \S+ = \S+) \| (\S+ / \S+ = \S+) \|$"
                F.re(f"ph.nz1.{f}.word", NZ1, pat, group=1, role="text")
                F.re(f"ph.nz1.{f}.g", NZ1, pat, group=2, role="number")
            F.re("ph.nz1.pct", NZ1, r"account for about (\S+) % of the excess", role="number")
            F.re("ph.nz1.mass", NZ1, r"predicts a low-minus-high difference of (\S+ \+- \S+), and the data give (\S+ \+- \S+)\.", group=1, role="number")
            F.re("ph.nz1.massd", NZ1, r"predicts a low-minus-high difference of (\S+ \+- \S+), and the data give (\S+ \+- \S+)\.", group=2, role="number")
            for h, tag in (("low", r"mass low \(< \S+ Msun\)"), ("high", r"mass high")):
                pat = r"^\| " + tag + r" \| (?P<n>\d+) \| (?P<m>\S+ \+- \S+) \| (?P<p>\S+) \| (?P<b>\S+) \| (?P<z>\S+) \| (?P<c>\S+ \(\S+\)) \|$"
                for g in ("n", "m", "p", "b", "z", "c"):
                    F.re(f"ph.nz1.mt.{h}.{g}", NZ1, pat, group=g, role="number")
            nz_ok = True
        except Missing:
            pass
    if nz_ok:
        w(r"\item \textbf{Measurement noise (lane DR4NZ1; post hoc).} Newtonian mock catalogues built on the catalogue's own pairs with each "
          r"pair's stated Gaia DR4 errors measure how much of the excess the noise alone produces. The lane's words: canonical " +
          S("ph.nz1.canonical.word") + r" (bias / excess in $\hat\gamma$: " + S("ph.nz1.canonical.g") + r"), alt " + S("ph.nz1.alt.word") +
          r" (" + S("ph.nz1.alt.g") + r"); the stated errors account for about " + S("ph.nz1.pct") + r" per cent of the excess. For the mass "
          r"split, Newton plus noise gives a low-minus-high difference of " + S("ph.nz1.mass") + r" against " + S("ph.nz1.massd") +
          r" measured. The lane's mass-half table (weighted mean $r_b$ over the seven bins):")
        w(r"\begin{center}\small\begin{tabular}{llllll}\toprule half & pairs & measured & Newton + noise & noise bias & pull; $\chi^2$ ($p$) \\ \midrule")
        for h in ("low", "high"):
            w(h + " & " + S(f"ph.nz1.mt.{h}.n") + " & " + S(f"ph.nz1.mt.{h}.m") + " & " + S(f"ph.nz1.mt.{h}.p") + " & " + S(f"ph.nz1.mt.{h}.b") +
              " & " + S(f"ph.nz1.mt.{h}.z") + "; " + S(f"ph.nz1.mt.{h}.c") + r" \\")
        w(r"\bottomrule\end{tabular}\end{center}",
          r"Post hoc; full text in \texttt{closure\_2026\_12\_03/DR4NZ1\_noise\_inflation/RESULT.md}.")
    elif F.has(NZ1):
        w(r"\item \textbf{Measurement noise (lane DR4NZ1; post hoc).} Its result file exists but does not have the expected word table; "
          r"see \texttt{closure\_2026\_12\_03/DR4NZ1\_noise\_inflation/RESULT.md}. Post hoc.")
    if F.has(HC1 + "hc1_results.json"):
        hc1_item(F, D)
    else:
        w(r"\item \textbf{Noise inflation (lane DR4NZ1; post hoc).} Not finished when this version was built; a rebuild picks up its result file "
          r"when it exists.")
    w(r"\end{itemize}")


def hc1_item(F, D):
    S, w = D.S, D.w
    J = HC1 + "hc1_results.json"
    F.js("ph.hc1.word", J, ["word"], role="text")
    for i in (0, 1):
        F.js(f"ph.hc1.edge{i}", J, ["meta", "ruwe_terciles", i], fmt=".4f")
    for k in ("h2_t1", "h2_t2", "h2_t3", "h1_A", "h1_B", "h4_A", "all", "h7_low_s7", "h7_high_s7"):
        F.js(f"ph.hc1.{k}.n", J, ["table", k, "n"])
        for q in ("meas", "err", "pred"):
            F.js(f"ph.hc1.{k}.{q}", J, ["table", k, q], fmt="+.3f" if q != "err" else ".3f")
    for t in ("H1", "H2", "H4", "H7_matched_s7"):
        F.js(f"ph.hc1.{t}.DD", J, ["tests", t, "DD"], fmt="+.3f")
        F.js(f"ph.hc1.{t}.s", J, ["tests", t, "sigma"], fmt=".3f")
        F.js(f"ph.hc1.{t}.z", J, ["tests", t, "z"], fmt="+.2f")
    F.re("ph.hc1.cannot", HC1 + "RESULT.md", r"^## What these tests cannot do\n\n(.*?)\n\n## ", role="text", norm=True, dotall=True)

    def row(k):
        return S(f"ph.hc1.{k}.meas") + r" $\pm$ " + S(f"ph.hc1.{k}.err") + r" (Newton plus noise " + S(f"ph.hc1.{k}.pred") + r"; " + S(f"ph.hc1.{k}.n") + " pairs)"

    def dd(t):
        return S(f"ph.hc1.{t}.DD") + r" $\pm$ " + S(f"ph.hc1.{t}.s") + r" (" + S(f"ph.hc1.{t}.z") + r"$\,\sigma$)"
    w(r"\item \textbf{Indicators that respond to unseen close companions (lane DR4HC1; post hoc).} The lane measured whether the excess "
      r"(weighted mean $r_b$ over the seven bins, against Newtonian mocks with Gaia noise) differs between sub-samples marked by indicators "
      r"that unseen close companions would raise. The lane's word under its frozen rule: " + S("ph.hc1.word") + r". RUWE also responds to "
      r"colour and magnitude calibration residuals, which these splits do not separate. Measured, post hoc:")
    w(r"\begin{itemize}",
      r"\item By terciles of the pair's larger RUWE (edges " + S("ph.hc1.edge0") + r" and " + S("ph.hc1.edge1") + r"): bottom " + row("h2_t1") +
      r"; middle " + row("h2_t2") + r"; top " + row("h2_t3") + r". Top minus bottom, measured minus predicted: " + dd("H2") + r" (Figure~\ref{fig:fig8}); post hoc.",
      r"\item Over-luminous pairs (above the main-sequence ridge) against the rest: " + row("h1_A") + r" against " + row("h1_B") + r"; difference " + dd("H1") + "; post hoc.",
      r"\item Positive control, the pairs removed by the multiple-star cut: " + row("h4_A") + r"; against the registered catalogue " + row("all") +
      r", difference " + dd("H4") + "; post hoc.",
      r"\item Mass split matched in separation and other cells (the lane's first seed): low " + row("h7_low_s7") + r", high " + row("h7_high_s7") +
      r"; difference " + dd("H7_matched_s7") + "; post hoc.",
      r"\end{itemize}")
    w(r"The lane's own paragraph on what these tests cannot do, in full: ``" + S("ph.hc1.cannot") + r"'' Post hoc; full text in "
      r"\texttt{closure\_2026\_12\_03/DR4HC1\_hidden\_companion\_diagnostics/RESULT.md}.")


# ------------------------------------------------------------------------------------------------ Lean on printed numbers
def printed_facts(F, rel):
    OMO = rel + "/outcome_map_dr4.out"
    for f in FOOTS:
        gp = (r"^\[" + f + r"\] gamma-hat (?P<g>\S+)  sigma_fit (?P<sf>\S+)  sigma_sys \(b\) (?P<sb>\S+)  \(a\) \S+  \(e\) \S+  \(g2\) \S+  -> sigma_b (?P<st>\S+)$")
        for k in ("g", "sf", "sb", "st"):
            F.re(f"pr.{f}.{k}", OMO, gp, group=k, role="number")
        dp = (r"^\[" + f + r"\] D2 rows \(Arm A anchor (?P<A>\S+)\): law-first excluded if gamma-hat <= (?P<lf>\S+); screened excluded if >= (?P<sc>\S+); "
              r"sub-Newton if <= (?P<sn>\S+); distances \(g-1\)/sigma (?P<dN>\S+), \(anchor-g\)/sigma (?P<dA>\S+); gate (?P<gate>\S+)$")
        for k in ("A", "lf", "sc", "sn", "dN", "dA"):
            F.re(f"pr.{f}.{k}", OMO, dp, group=k, role="number")
    rp = r"^\[R\] CFG825 primary: R (?P<R>\S+)  sigma_R (?P<s>\S+) \(from N_R = (?P<N>\S+) pairs entering R, N1\)  -> (?P<lab>\S+); a kill needs R >= (?P<k>\S+);"
    for k in ("R", "s", "k"):
        F.re(f"pr.R.{k}", OMO, rp, group=k, role="number")
    F.re("pr.R.lab", OMO, rp, group="lab", role="label")


def printed_lean(F, ln):
    """theorems on the printed numbers: total sigma, both distances, the three edges, the label rows, R's label."""
    out = []
    h = "(0.00005 : ℝ)"                       # half a unit of the fourth decimal (the printed precision of sigma, edges)
    k, N = ln(F, "wb.k"), ln(F, "rule.wb.newton")
    for f in FOOTS:
        g, sf, sb, st = (ln(F, f"pr.{f}.{x}") for x in ("g", "sf", "sb", "st"))
        A, lf, sc, sn, dN, dA = (ln(F, f"pr.{f}.{x}") for x in ("A", "lf", "sc", "sn", "dN", "dA"))
        tot = f"({sf} ^ 2 + {sb} ^ 2)"
        out.append((f"printed_total_sigma_{f}", f"({st} - {h}) ^ 2 ≤ {tot} ∧ {tot} ≤ ({st} + {h}) ^ 2", "by norm_num"))
        sig = f"√{tot}"
        out.append((f"printed_distance_newton_{f}", f"|({g} - {N}) - {dN} * {st}| ≤ (0.005 : ℝ) * ({st} + {h}) + |{dN}| * {h}", "by norm_num [abs_le]"))
        out.append((f"printed_distance_anchor_{f}", f"|({A} - {g}) - {dA} * {st}| ≤ (0.005 : ℝ) * ({st} + {h}) + |{dA}| * {h} + {h}", "by norm_num [abs_le]"))
        out.append((f"printed_edge_screened_{f}", f"|{sc} - ({N} + {k} * {st})| ≤ {h} + {k} * {h}", "by norm_num [abs_le]"))
        out.append((f"printed_edge_law_first_{f}", f"|{lf} - ({A} - {k} * {st})| ≤ {h} + {k} * {h} + {h}", "by norm_num [abs_le]"))
        out.append((f"printed_edge_sub_newton_{f}", f"|{sn} - ({N} - {k} * {st})| ≤ {h} + {k} * {h}", "by norm_num [abs_le]"))
        lab = F.d[f"wb.{f}.label"]["value"]
        if lab == "UNDECIDED":
            out.append((f"printed_label_rows_{f}", f"{lf} < {g} ∧ {g} < {sc} ∧ {sn} < {g}", "by norm_num"))
    R, s, kl = ln(F, "pr.R.R"), ln(F, "pr.R.s"), ln(F, "pr.R.k")
    out.append(("printed_R_kill_line", f"|{kl} - (1 + {ln(F, 'rule.wb.rkk')} * {s})| ≤ {h} * {ln(F, 'rule.wb.rkk')} + {h}", "by norm_num [abs_le]"))
    if F.d["pr.R.lab"]["value"] == "UNDECIDED":
        out.append(("printed_R_below_kill_line", f"{R} < {kl}", "by norm_num"))
    return out


# ------------------------------------------------------------------------------------------------ figures
def sha_file(rel):
    h = hashlib.sha256()
    with open(os.path.join(ROOT, rel), "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def early_figure_facts(F, rel, G):
    """the facts DR4RES1_early_figures.make_figures reads (the same recipes as DR4RES1_early_note.py --figures)."""
    spec = importlib.util.spec_from_file_location("dr4res1early", os.path.join(HERE, "DR4RES1_early_note.py"))
    EN = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(EN)
    fit = rel + "/pipeline_dr4_fitlines.out"
    for f in FOOTS:
        for gi, nm in ((1, "g"), (2, "s")):
            F.re(f"fit.{f}.{nm}", fit, EN.fit_pat(f), group=gi, role="number")
        within = [[EN.fit_pat(f), EN.E7_END]]
        for fid, pat, grp, role in (("newton", r"distance to Newton (\d+\.\d+) = ", 1, "number"),
                                    ("amdt10", r"IN FORCE \((Amdt \d+), MG arm, BAND\)", 1, "text"),
                                    ("a_can", r"BAND\): canonical (\d+\.\d+) = ", 1, "number"),
                                    ("a_cantop", r"BAND\): canonical \S+ = \S+ / top (\d+\.\d+) = ", 1, "number"),
                                    ("a_alt", r"; alt (\d+\.\d+) = \S+ / top ", 1, "number"),
                                    ("a_alttop", r"; alt \S+ = \S+ / top (\d+\.\d+) = ", 1, "number"),
                                    ("thr_b", r"killed from above at >= (\d+\.\d+) \((Amdt [^;]*);", 1, "number"),
                                    ("thr_b_amdt", r"killed from above at >= (\d+\.\d+) \((Amdt [^;]*);", 2, "text"),
                                    ("thr_a", r"falsified below (\d+\.\d+) \((Amdt [^;]*);", 1, "number"),
                                    ("thr_a_amdt", r"falsified below (\d+\.\d+) \((Amdt [^;]*);", 2, "text")):
            F.re(f"fig.{f}.{fid}", fit, pat, group=grp, within=within, role=role)
        for k, tag in (("par", "PARALLEL"), ("perp", "PERPENDICULAR")):
            pp = r"^  catalog \[a0 " + re.escape(FOOT_TAG[f]) + r"\] proj-" + tag + r" gamma_inf = (\S+) \+- (\S+)  \("
            F.re(f"proj.{f}.{k}.g", fit, pp, group=1, role="number")
            F.re(f"proj.{f}.{k}.s", fit, pp, group=2, role="number")
    return dict(fit=fit, build=rel + "/G8_primary_build.json", csv=rel + "/wide_binaries_dr4.csv")


def make_full_figures(out_dir, F, rel, G):
    src = early_figure_facts(F, rel, G)
    spec = importlib.util.spec_from_file_location("dr4res1fig", os.path.join(HERE, "DR4RES1_early_figures.py"))
    FG = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(FG)
    import shutil
    shutil.rmtree(out_dir, ignore_errors=True)
    res = FG.make_figures(out_dir, src, F)
    plt = FG._style()
    OMJ, SEPJ, SSJ, ARAJ = rel + "/outcome_map_dr4.json", rel + "/sepbins_dr4.json", rel + "/sigma_sys_dr4.json", ARA5 + "ara5.json"
    om = json.load(open(os.path.join(ROOT, OMJ)))

    # fig 5: the registered label per footing
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 4.4), sharey=True)
    plotted = {}
    allv = []
    for ax, f in zip(axes, FOOTS):
        r = om["footings"][f]
        g, sf, sb = r["gamma"], r["sigma_fit"], r["sigma_b"]
        lines = [("Newton", float(F.d["rule.wb.newton"]["value"])), ("Arm A anchor", r["anchor"]),
                 ("screened-excluded edge", r["edge_screened_excluded_if_ge"]), ("law-first-excluded edge", r["edge_law_first_excluded_if_le"])]
        for i, (nm, v) in enumerate(lines):
            ax.axhline(v, color=FG.OI[[0, 1, 5, 2][i]], lw=0.9, ls=FG.STYLES[i], label=f"{nm} {v:.4f}", zorder=1)
        ax.errorbar([-0.12], [g], yerr=[sf], fmt="o", color=FG.OI[4], ms=5, capsize=4, elinewidth=1.3, zorder=3, label="statistical error")
        ax.errorbar([0.12], [g], yerr=[sb], fmt="s", color=FG.OI[6], ms=4, capsize=4, elinewidth=1.3, zorder=3, label="total error")
        ax.set_xlim(-1, 1)
        ax.set_xticks([])
        ax.set_title(f"{f} footing: {g:.4f}")
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.03), ncol=1, frameon=False, fontsize=6.5)
        plotted[f] = dict(gamma=g, sigma_fit=sf, sigma_b=sb, lines=[dict(name=n, value=v) for n, v in lines])
        allv += [g - sb, g + sb] + [v for _, v in lines]
    axes[0].set_ylabel("gamma-hat (outcome map)")
    pad = 0.05 * (max(allv) - min(allv))
    axes[0].set_ylim(min(allv) - pad, max(allv) + pad)
    fig.subplots_adjust(left=0.1, right=0.98, top=0.92, bottom=0.36, wspace=0.12)
    res.append(FG._save(fig, plt, out_dir, "fig5_registered_label", plotted, [OMJ, "dr4_push_2026_11_05/DP3_release_day/dr4_outcome_map.py"], None))

    # fig 6: the seven registered r_b bins; second panel (post hoc) the ARA5 template curves
    sep = json.load(open(os.path.join(ROOT, SEPJ)))
    ara = json.load(open(os.path.join(ROOT, ARAJ)))
    rows = [dict(lo=r["lo"], hi=r["hi"], r_b=r["ratio"], err=r["sig_med"], n=r["n"]) for r in sep["rows"]]
    mid = [(r["lo"] * r["hi"]) ** 0.5 for r in rows]
    fig, axes = plt.subplots(1, 3, figsize=(7.0, 3.0), sharey=True)
    for ax, title in zip(axes, ("registered bins (nothing fitted)", "POST HOC: ARA5 templates, canonical", "POST HOC: ARA5 templates, alt")):
        ax.errorbar(mid, [r["r_b"] for r in rows], yerr=[r["err"] for r in rows], xerr=[[m - r["lo"] for m, r in zip(mid, rows)], [r["hi"] - m for m, r in zip(mid, rows)]],
                    fmt="o", color=FG.OI[0], ms=3.5, capsize=2, elinewidth=1.0, zorder=3)
        ax.axhline(0.0, color="#888888", lw=0.6)
        ax.set_xscale("log")
        ax.set_title(title)
        ax.set_xlabel("projected separation (kAU)")
    tmpl = {}
    for ax, f in zip(axes[1:], FOOTS):
        tmpl[f] = {}
        for i, m0 in enumerate(ARA5_TEMPLATES):
            m = "M3a_rs" + format(ara["tables"][f]["M3a_best"]["rs_best"], "g") if m0 == "M3a_best" else m0
            rb = ara["tables"][f][m]["rb"]
            ax.plot(mid, rb, color=FG.OI[i + 1], ls=FG.STYLES[i + 1], lw=1.1, label=m)
            tmpl[f][m0] = rb
        ax.legend(loc="upper left", frameon=False, fontsize=6)
    axes[0].set_ylabel("r_b (O16, report-only)")
    fig.subplots_adjust(left=0.09, right=0.99, top=0.88, bottom=0.17, wspace=0.08)
    res.append(FG._save(fig, plt, out_dir, "fig6_separation_bins", dict(bins=rows, bin_mid=mid, post_hoc_templates=tmpl),
                        [SEPJ, ARAJ], None))

    # fig 7: the ladder shifts per footing
    ss = json.load(open(os.path.join(ROOT, SSJ)))
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.8), sharex=True)
    plotted = {}
    for ax, f in zip(axes, FOOTS):
        sh = ss[f]["shifts"]
        names = sorted(sh)
        y = list(range(len(names)))[::-1]
        ax.barh(y, [sh[n] for n in names], color=FG.OI[2], edgecolor=FG.OI[4], lw=0.6, height=0.6)
        ax.axvline(0.0, color="#555555", lw=0.6)
        ax.set_yticks(y)
        ax.set_yticklabels([n.replace("ladder: ", "") for n in names] if f == "canonical" else [""] * len(names))
        ax.set_title(f"{f} footing")
        ax.set_xlabel("shift of gamma-hat against the O12 base fit")
        plotted[f] = dict(shifts={n: sh[n] for n in names}, base_gamma=ss[f]["base_gamma"])
    fig.subplots_adjust(left=0.27, right=0.98, top=0.88, bottom=0.2, wspace=0.08)
    res.append(FG._save(fig, plt, out_dir, "fig7_ladder_shifts", plotted, [SSJ], None))

    # fig 8 (post hoc, DR4HC1): weighted mean r_b by tercile of the pair's larger RUWE, with Newton plus Gaia noise
    HJ = HC1 + "hc1_results.json"
    if os.path.isfile(os.path.join(ROOT, HJ)):
        hc = json.load(open(os.path.join(ROOT, HJ)))
        e = hc["meta"]["ruwe_terciles"]
        rows8 = []
        for i, k in enumerate(("h2_t1", "h2_t2", "h2_t3")):
            r = hc["table"][k]
            rows8.append(dict(tercile=i + 1, n=r["n"], measured=r["meas"], err=r["err"], newton_noise=r["pred"]))
        fig, ax = plt.subplots(figsize=(5.0, 3.0))
        x = [r["tercile"] for r in rows8]
        ax.errorbar(x, [r["measured"] for r in rows8], yerr=[r["err"] for r in rows8], fmt="o", color=FG.OI[0], ms=4, capsize=3, label="measured")
        ax.plot(x, [r["newton_noise"] for r in rows8], "s--", color=FG.OI[5], ms=4, lw=1.0, label="Newton plus Gaia noise (mocks)")
        ax.axhline(0.0, color="#888888", lw=0.6)
        ax.set_xticks(x)
        ax.set_xticklabels([f"RUWE_max < {e[0]:.4f}", f"{e[0]:.4f} to {e[1]:.4f}", f"> {e[1]:.4f}"])
        ax.set_ylabel("weighted mean r_b (seven bins)")
        ax.set_title("POST HOC (DR4HC1): r_b by tercile of the larger RUWE")
        ax.legend(frameon=False, fontsize=6.5)
        fig.subplots_adjust(left=0.15, right=0.98, top=0.88, bottom=0.14)
        res.append(FG._save(fig, plt, out_dir, "fig8_ruwe_terciles", dict(edges=e, terciles=rows8), [HJ], None))
    return res, src
