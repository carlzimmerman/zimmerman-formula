#!/usr/bin/env python3
"""Writes the corrected versions of the eight published wide-pair notes: source, PDF and Zenodo description, each in its own folder. Edits no deposited file, never contacts Zenodo.
  python3 -B wcn1_make.py [NAME ...]
A corrected note is the published source with a box on page one, marks in red after the wrong sentences, a new date line, and the few quoted messages left out. Everything else is word for word;
wcn1_audit.py checks that. Every number in a box or mark is read from an output file in the repository: [[key:digits]], keys in value().
Information only: adopts nothing, moves no gate word. kappa = 1/2, 5.41 and L* FITTED. Footings never pooled."""
import sys; sys.dont_write_bytecode = True
import concurrent.futures, glob, hashlib, json, os, re, shutil, subprocess, tempfile
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); J = lambda *p: json.load(open(os.path.join(ROOT, *p)))
DAY = "28 December 2026"
RES = "10.5281/zenodo.24760340"                                   # all versions of the registered results note


def sources():
    s = {"v": json.load(open(os.path.join(HERE, "reruns", "wcn1_devine.json"))), "n": json.load(open(os.path.join(HERE, "reruns", "wcn1_numbers.json"))), "t": json.load(open(os.path.join(HERE, "reruns", "wcn1_tr1.json"))), "o": J("dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/outcome_map_dr4.json")["footings"], "p": J("closure_2026_12_22/PZA1_star_by_star_parallax/pza1.json")}
    fits = J([os.path.relpath(x, ROOT) for x in glob.glob(os.path.join(ROOT, "closure_2026_12_03/DR4OF1*/of1_fit.json"))][0])["fits"]
    a = open(glob.glob(os.path.join(ROOT, "closure_2026_12_23/WBJ1*/ADDENDUM_A.md"))[0], encoding="utf-8").read(); s["w"] = dict(zip(("cut", "nocut"), map(float, re.search(r"at share 0\.179 by ([\d.]+) canonical instead of ([\d.]+)", a).groups())))
    s["of"] = [x for x in fits if x["terms"] == "d" and x["which"] not in ("U", "S")][0]; return s


def value(S, key):
    """n.tia1.PHI.canonical.cut.mean and the like; a few made by hand here."""
    f = {"can": "canonical", "alt": "alt"}
    if key.startswith("reg."): return S["o"][f[key[4:]]]["gamma"]
    if key.startswith("regs."): return S["o"][f[key[5:]]]["sigma_fit"]
    if key.startswith("cor."): return S["p"]["runs"]["star by star"]["fit"][f[key[4:]]][0]
    if key.startswith("cors."): return S["p"]["runs"]["star by star"]["fit"][f[key[5:]]][1]
    if key[:3] in ("mot", "all"): h, k = key.split("."); return S["n"]["draw"]["cli"]["registered_" + {"mot": "motions", "all": "both"}[h[:3]]][1][f[k]][int(h.endswith("s"))]      # the registered list itself, motions mended, or motions and parallaxes
    if key.startswith("lift."): _, p, k = key.split("."); return S["n"]["tia1"][p][f[k]]["cut"]["mean"] - S["n"]["tia1"]["P0"][f[k]]["cut"]["mean"]
    if key.startswith("liftmin."): return min(value(S, f"lift.{p}.{key[8:]}") for p in ("PLO", "PDR4", "PC", "PHI", "T2"))
    if key.startswith("lucky."): d = S["n"]["draw"][f[key[6:]]]; return (S["o"][f[key[6:]]]["gamma"] - d["mean"]) / d["sd"]
    if key.startswith("td1gap"): return abs(S["n"]["td1"]["1"]["DUV_nweighted"] - .0319)
    if key.startswith("shift."): return value(S, "reg." + key[6:]) - value(S, "cor." + key[6:])
    if key.startswith("reachmax"): return max(S["n"]["tia1"][p][k]["reach"] for p in ("PLO", "PDR4", "PC", "PHI", "T2") for k in f.values())
    x = S
    for k in key.split("."): x = x[int(k)] if isinstance(x, list) else x[f.get(k, k)]
    return x


def fill(text, S, log=None, shift=0.):
    def one(m):
        k, d = m[1], m[2]; v = value(S, k)
        if d == "s": out = str(v)
        else: v = float(v) + shift; out = f"{v:,.0f}" if d == "0" else f"{v:+.{d[1:]}f}" if d[0] == "+" else f"{v:.{d}f}"
        if log is not None: log.append((k, d, out))
        return out
    return re.sub(r"\[\[([^\]:]+):([^\]]+)\]\]", one, text)


PRE = "\\usepackage{xcolor}\n\\newcommand{\\corr}[1]{{\\color[rgb]{0.62,0.08,0.08}[Version VERS: #1]}}\n"
BOXED = lambda body: "\\noindent\\fbox{\\parbox{0.97\\linewidth}{\\setlength{\\parskip}{3pt}" + body.strip() + "}}\\par\\medskip\n"
C = lambda t: r"\corr{" + t + "}"

# said once, the same way, in every note that quotes the registered values
COMMON = (r"\textbf{The registered values stand, but three things about them were not said here.} They use Gaia's parallaxes as published; with Gaia's own correction the same pairs give "
          r"$[[cor.can:4]]\pm[[cors.can:4]]$ (canonical) and $[[cor.alt:4]]\pm[[cors.alt:4]]$ (alt). The two stars' motions were subtracted as if both stars were seen in the same direction. In wide pairs that adds a speed that is not there. "
          r"With north and east taken at each star, and the pair's shared motion through space taken out, the same pairs give $[[mot.can:4]]\pm[[mots.can:4]]$ and $[[mot.alt:4]]\pm[[mots.alt:4]]$. And the last cut on the pairs uses random numbers, drawn once. With [[n.draw.seeds:0]] other draws $\hat\gamma$ averages "
          r"[[n.draw.can.mean:3]] / [[n.draw.alt.mean:3]], and [[n.draw.can.reach:0]] / [[n.draw.alt.reach:0]] of them reach the registered value. With all three together the average is [[n.draw.can.both.mean:3]] / [[n.draw.alt.both.mean:3]]. "
          r"The labels stay UNDECIDED. These checks were made after the data. No other number of this text was made again with the three repairs. More in the results note (all versions: doi:" + RES + ").")
COMMON_H = re.sub(r"\\textbf\{([^}]*)\}", r"<b>\1</b>", COMMON).replace(r"\pm", " +- ").replace(r"$\hat\gamma$", "gamma-hat").replace("$", "").replace("doi:", "")
REST = r"Apart from this box, the marks in red and the date line, the text is word for word that of version OLD."
RESQ = r"Apart from this box, the marks in red, the date line and a quoted message that is left out, the text is word for word that of version OLD."
FILES = " The archive of the earlier version stays with that version (OLDDOI). New here: the note (PDF) and a small archive with the programs and outputs of the reruns.</p>"

ROW = lambda name, p, word: f"{name} & [[n.tia1.{p}.can.published.mean:3]] / [[n.tia1.{p}.alt.published.mean:3]] & [[n.tia1.{p}.can.cut.mean:3]] / [[n.tia1.{p}.alt.cut.mean:3]] & {word} \\\\\n"
SPEC = {
    "WBN1": dict(
        tex="closure_2026_12_05/WBN1_dr4_wide_binary_day_three_note_DRAFT/WBN1_dr4_wide_binaries_three_days_after_release_2026.tex", also=["WBN1_facts_macros.tex", "charts"], meta="WBN1_zenodo_metadata.json", receipt="WBN1_record.json", old=24878866, was="1.0", now="1.1",
        date=("{\\small 5 December 2026}\n\\end{center}", "{\\small 5 December 2026; version 1.1, " + DAY + "}\n\\end{center}"), at="\\begin{abstract}", rest=RESQ,
        drop=[(r"\(``[^']{4,20}'', ", "(")],
        box=r"""\textbf{Version 1.1, """ + DAY + r""": sections 2 and 8 are corrected.} The catalogue leaves out pairs that move too fast to be bound. The made-up skies of sections 2 and 8 did not have
that cut. They kept fast pairs with a hidden star that the real catalogue never holds, and so hidden stars seemed to raise $\hat\gamma$. We made the skies again with the cut and changed nothing else.\par
\begin{center}\small\begin{tabular}{lccl}\toprule
population (section 2) & $\hat\gamma$ as published & $\hat\gamma$ with the cut & lane's word \\ \midrule
""" + ROW("no hidden stars", "P0", "") + ROW("P-LO", "PLO", "FALL SHORT, as before") + ROW("P-DR4", "PDR4", "FALL SHORT, as before") + ROW("P-C", "PC", "FALL SHORT, as before") + ROW("P-HI", "PHI", "FALL SHORT (was NO WORD)") + ROW("T2", "T2", "NO WORD, as before") + r"""\bottomrule\end{tabular}\end{center}
\textbf{With the cut no sky of any population reaches the registered value.} Populations P-LO, P-DR4 and P-C hardly move $\hat\gamma$ at all. The statement that P-HI and T2 reach it was wrong. (In a later lane, WBJ1, a population of published triples raises it by [[w.cut:3]] with the cut, canonical.) The planted 1.10 is still read back ([[n.tia1.TBc.can.cut.mean:3]] canonical, [[n.tia1.TBa.alt.cut.mean:3]] alt).
This does not favour a boost: the populations and the detector model stay provisional and do not fit DR4's other observables (section 3).\par
\textbf{The forecast of section 8} changes the same way. DR4-rate companions are forecast to read [[n.rvv1.PDR4.can.cut.mean:3]] / [[n.rvv1.PDR4.alt.cut.mean:3]] on quiet pairs, not [[n.rvv1.PDR4.can.published.mean:3]] / [[n.rvv1.PDR4.alt.published.mean:3]]. The separation $S$ from the registered-size
boost is [[n.rvv1.S_canonical_PDR4.1:2]] / [[n.rvv1.S_alt_PDR4.1:2]], not [[n.rvv1.S_canonical_PDR4.0:2]] / [[n.rvv1.S_alt_PDR4.0:2]]. The frozen scorer draws its comparison skies the same way as the published forecast, so the cut has to go in before its prediction is used. A later lane, DR4RVV2, was scored on such skies; its word is NO WORD. Section 3's companion model lacks the cut too and was not run again. Charts 1 and 4 show the published skies.\par
""" + COMMON + "\\par\nREST",
        marks=[
            ("these populations were later found not to fit DR4's pair-velocity-free observables (section 3), while the known answers carry no companions and do not depend on them.", r"the companion numbers of this item came from skies without the catalogue's cut on fast pairs. With it the matching populations read [[n.tia1.PDR4.can.cut.mean:3]] to [[n.tia1.PLO.can.cut.mean:3]] (canonical), and no population reaches the registered value; see the box."),
            ("at the archive's ceiling) and has no power against the high companion corner (\\Qffcjjaac{} / \\Qngckolna{}).", r"with the cut $S$ is [[n.rvv1.S_canonical_PDR4.1:2]] / [[n.rvv1.S_alt_PDR4.1:2]], and [[n.rvv1.S_canonical_PHI.1:2]] / [[n.rvv1.S_alt_PHI.1:2]] against the high corner."),
            ("that is\n\\Qjbbllejl{} to \\Qcpejndnc{} registered total $\\sigma$;", r"with the cut [[n.tia1.PLO.can.short_sigma:1]] to [[n.tia1.PDR4.alt.short_sigma:1]];"),
            ("populations remove \\Qgicamceh{} to \\Qagipmkad{}\\,\\%.", r"with the cut P-HI and T2 do not reach the registered value. P-HI's veto share is [[n.tia1.PHI.veto_ratio.1:2]] times DR4's, just inside the factor 2, so the lane's rule now gives it FALL SHORT; T2's is [[n.tia1.T2.veto_ratio.1:2]] times, still NO WORD."),
            ("because companions raise the anchor\nbins too.", r"with the cut no skies reach the registered $\hat\gamma$. The scale factor still rises with companions: [[n.tia1.PLO.can.kappa:3]] (P-LO), [[n.tia1.PDR4.can.kappa:3]] (P-DR4), [[n.tia1.PC.can.kappa:3]] (P-C), [[n.tia1.PHI.can.kappa:3]] (P-HI), [[n.tia1.T2.can.kappa:3]] (T2). In the seven separation bins P-LO, P-DR4 and P-C all match the data's profile ($\chi^2$ [[n.tia1.PLO.chi2_bins:1]], [[n.tia1.PDR4.chi2_bins:1]], [[n.tia1.PC.chi2_bins:1]]). The data's excess still sits in the light half and the top RUWE third, and the populations' does not."),
            ("total $\\sigma$ is not a large\ndistance.", r"with the cut [[n.tia1.PLO.can.short_sigma:1]] to [[n.tia1.PDR4.alt.short_sigma:1]]."),
            ("The shortfall of \\Qjbbllejl{}--\\Qcpejndnc{}\\,$\\sigma$", r"with the cut [[n.tia1.PLO.can.short_sigma:1]] to [[n.tia1.PDR4.alt.short_sigma:1]]"),
            ("and $S$ is about 2--3, not 5.", r"with the cut $S$ is [[n.rvv1.S_canonical_PDR4.1:1]] / [[n.rvv1.S_alt_PDR4.1:1]]; the numbers of quiet pairs needed, given above, were not made again."),
            ("Hollow markers: populations whose veto counts fail (NO WORD).", r"the skies of this chart lack the cut on fast pairs; the box has the corrected values."),
            ("companion skies do not sit. ", r"with the cut they fall short by [[n.tia1.PHI.can.short_sigma:1]] to [[n.tia1.PDR4.alt.short_sigma:1]]$\,\sigma$, P-HI included."),
            ("only \\Qffcjjaac{} / \\Qngckolna{}: no power there (chart 4 shows the two overlapping).", r"with the cut on fast pairs the forecast is [[n.rvv1.PDR4.can.cut.mean:3]] / [[n.rvv1.PDR4.alt.cut.mean:3]] for DR4-rate companions and [[n.rvv1.PHI.can.cut.mean:3]] / [[n.rvv1.PHI.alt.cut.mean:3]] for the high corner; $S$ is [[n.rvv1.S_canonical_PDR4.1:2]] / [[n.rvv1.S_alt_PDR4.1:2]], [[n.rvv1.S_canonical_PC.1:2]] / [[n.rvv1.S_alt_PC.1:2]] from the central population and [[n.rvv1.S_canonical_PHI.1:2]] / [[n.rvv1.S_alt_PHI.1:2]] from the high corner. So the canonical footing no longer sits at the NO POWER edge."),
            ("the separation S between them is in the legend.", r"these skies lack the cut on fast pairs; the corrected values are in the text."),
            ("that is what DR4-rate companions predict and a boost does not;", r"with the cut DR4-rate companions predict [[n.rvv1.PDR4.can.cut.mean:3]] / [[n.rvv1.PDR4.alt.cut.mean:3]], hardly above 1;"),
            ("$\\sigma$ gap that DR4-rate companions do not fill", r"with the cut on fast pairs the gap is [[n.tia1.PHI.can.short_sigma:1]] to [[n.tia1.PDR4.alt.short_sigma:1]]$\,\sigma$, and the high corner does not fill it either;"),
            ("and has no power against the high companion corner; (ii)", r"with the cut: [[n.rvv1.S_canonical_PDR4.1:1]] to [[n.rvv1.S_alt_PDR4.1:1]]$\,\sigma$, and [[n.rvv1.S_canonical_PHI.1:1]] to [[n.rvv1.S_alt_PHI.1:1]] against the high corner;"),
        ],
        desc="<p><b>Version 1.1 (" + DAY + ") corrects sections 2 and 8.</b> The catalogue leaves out pairs that move too fast to be bound; the made-up skies of these sections did not have that cut, and so hidden companions seemed to raise gamma-hat. With the cut and nothing else changed, "
             "no companion population tried reaches the registered value. The two that seemed to read [[n.tia1.PHI.can.cut.mean:3]] / [[n.tia1.PHI.alt.cut.mean:3]] and [[n.tia1.T2.can.cut.mean:3]] / [[n.tia1.T2.alt.cut.mean:3]], not [[n.tia1.PHI.can.published.mean:3]] / [[n.tia1.PHI.alt.published.mean:3]] and [[n.tia1.T2.can.published.mean:3]] / [[n.tia1.T2.alt.published.mean:3]]; "
             "DR4-rate companions read [[n.tia1.PDR4.can.cut.mean:3]] / [[n.tia1.PDR4.alt.cut.mean:3]]. The epoch-RV forecast separates the registered-size boost from DR4-rate companions by S = [[n.rvv1.S_canonical_PDR4.1:2]] / [[n.rvv1.S_alt_PDR4.1:2]], not [[n.rvv1.S_canonical_PDR4.0:2]] / [[n.rvv1.S_alt_PDR4.0:2]]. "
             "This does not favour a boost: the populations stay provisional. " + COMMON_H + FILES,
        dmarks=[("(1.6 to 2.4 total sigma); populations that reach it make the vetoes remove 43 to 58 % of pairs against DR4's 19 %.", "these companion numbers lack the cut on fast pairs; see the first paragraph."), ("has no power against the high companion corner (0.32 / 0.49), and 5 sigma is out of reach.", "with the cut: [[n.rvv1.S_canonical_PHI.1:2]] / [[n.rvv1.S_alt_PHI.1:2]] against the high corner.")]),
    "GEX1": dict(
        tex="closure_2026_12_05/GEX1_the_question_is_gamma_explainer/GEX1_the_question_is_gamma_2026.tex", also=["charts"], meta="GEX1_zenodo_metadata.json", receipt="GEX1_record.json", old=24863666, was="1.0", now="1.1",
        date=("{\\small 5 December 2026}\n\\end{center}", "{\\small 5 December 2026; version 1.1, " + DAY + "}\n\\end{center}"), at="\\section*{1\\quad What is $\\gamma$?}", rest=REST, drop=[], layout="\\begin{center}\\small\n\\begin{tabularx}{\\linewidth}{>{\\raggedright\\arraybackslash}p{2.6cm}",
        box=r"""\textbf{Version 1.1, """ + DAY + r""": what hidden companions do to $\gamma$ is corrected.} The catalogue leaves out pairs that move too fast to be bound. Two sets of made-up skies behind this explainer did not have that cut.
So they kept fast pairs with a hidden companion that the real catalogue never holds.\par
\textbf{With the cut, hidden companions do not simply raise $\gamma$.} The standard population of clue 6 moves it by $[[t.250_canonical.central.0:+3]]\pm[[t.250_canonical.central.1:3]]$ (canonical) and $[[t.250_alt.central.0:+3]]\pm[[t.250_alt.central.1:3]]$ (alt) within 250\,pc, slightly down. Five other populations move it by
$[[lift.PDR4.can:+3]]$ to $[[lift.T2.can:+3]]$ (canonical) and $[[liftmin.alt:+3]]$ to $[[lift.T2.alt:+3]]$ (alt; note WBN1, version 1.1). They still add speed and mass; but the cut takes out the fastest pairs, and the fit reads the rest mostly as a change of the overall scale. A population of published triples still raises it, by [[w.cut:3]] where 18\,\% of the pairs hold one (canonical, lane WBJ1). So companions explain less of the registered $\gamma$ than this explainer said. That does not make the excess gravity: the populations are provisional, and
other effects are listed in section 7.\par
""" + COMMON + "\\par\nREST",
        marks=[
            ("So the repeat neither matches nor contradicts\nthe 250\\,pc reading.", r"with Gaia's own parallax correction the values within 250\,pc are [[cor.can:4]] and [[cor.alt:4]], and the last cut's random numbers matter too; see the box."),
            ("which adds speed. Both raise $\\gamma$.", r"both make single pairs look faster. But the registered catalogue drops the fastest pairs, and its fit has a free overall scale. With both, companions move the registered $\gamma$ little, up or down; see the box."),
            ("its size says nothing about real stars.", r"the toy has no cut on fast pairs. With the catalogue's cut the same toy reads $[[n.toy.companions.cut.0:3]]\pm[[n.toy.companions.cut.1:3]]$ for the companions; the other two cases do not change."),
            ("In $\\gamma$ it puts the 250--500\\,pc pairs above the nearer ones; the data show the reverse.", r"not so with the cut on fast pairs. It then lowers $\gamma$ in both samples by about the same, 0.02."),
            ("DR4TR1, whose own word is NO WORD: three of its checks failed).", r"with the cut the value lies [[t.250_canonical.above_fit:1]] to [[t.250_alt.above_fit:1]] fit errors above what it predicts, or [[t.250_canonical.above_total:1]] to [[t.250_alt.above_total:1]] total errors. The lane's word stays NO WORD."),
            ("& expected; companions can only raise $\\gamma$", r"not so: with the cut on fast pairs the populations tried move $\gamma$ by $[[t.250_canonical.central.0:+2]]$ to $[[lift.T2.can:+2]]$, too little"),
            ("and it leaves the 250\\,pc $\\gamma$ 2.1 to 2.3 sigma too high", r"with the cut [[t.250_canonical.above_fit:1]] to [[t.250_alt.above_fit:1]] fit errors, [[t.250_canonical.above_total:1]] to [[t.250_alt.above_total:1]] total errors"),
            ("a provisional companion model (no word: its check failed) makes 44 $\\pm$ 8\\,\\% of the $r_b$ difference (34 to 63\\,\\% across its range)", r"the check failed only because it lacked the cut. With it the check passes, and the lane's word is PREDICTS PART OF IT"),
        ],
        desc="<p><b>Version 1.1 (" + DAY + ") corrects what the explainer says hidden companions do to gamma.</b> Two sets of made-up skies behind it lacked the catalogue's cut on pairs that move too fast to be bound. With the cut, a standard companion population moves gamma by [[t.250_canonical.central.0:+3]] +- [[t.250_canonical.central.1:3]] (canonical) and "
             "[[t.250_alt.central.0:+3]] +- [[t.250_alt.central.1:3]] (alt) within 250 pc instead of raising it, so the statement that companions can only raise gamma was wrong. This does not make the excess gravity: the populations are provisional and other effects remain. " + COMMON_H + FILES, dmarks=[]),
    "WBD1": dict(
        tex="closure_2026_12_04/WBD1_wide_binary_distance_note_DRAFT/WBD1_wide_binary_distance_2026.tex", also=[], meta="WBD1.zenodo.json", receipt="WBD1_record.json", old=24848142, was="1.0", now="1.1",
        date=("\\date{4 December 2026 \\quad (note WBD1, revised after an independent review)}", "\\date{4 December 2026; version 1.1, " + DAY + " \\quad (note WBD1, revised after an independent review)}"), at="\\noindent\\textbf{AI-assisted research programme; not peer reviewed. Information only. POST HOC, not blind:", rest=REST, drop=[],
        box=r"""\textbf{Version 1.1, """ + DAY + r""": the companion model of section 3 gets its word.} DR4TD1 asks how much of the near-far difference hidden companions make. Its word was NO WORD because a second program disagreed with the first: $[[n.td1.published:+4]]$ against $+0.0319$, 0.0189 apart where 0.0180 was allowed.
The second program lacked the catalogue's cut on pairs that move too fast to be bound; the first had it. With the cut the second gives $[[n.td1.1.DUV_nweighted:+4]]\pm[[n.td1.1.DUV_sem:4]]$. The two now lie [[td1gap:4]] apart, the check passes, and the lane's frozen rule gives \textbf{THE COMPANION MODEL PREDICTS PART OF IT}, $44\pm8$\,\%, the reading this note
gave as information only. The first program's numbers do not change. The companion population stays provisional.\par
The numbers of this note use the pairs' motions as the registered pipeline subtracts them, as if both stars were seen in the same direction. That adds a small speed in wide pairs, more within 250\,pc than beyond, so it does not cancel in the near-far difference. It was found later; that difference was not made again. The results note says how large the effect is within 250\,pc (all versions: doi:""" + RES + r""").\par
REST""",
        marks=[
            ("DR4TD1, companion model against the near-far difference: NO WORD (a gating twin or the second path failed);", r"now THE COMPANION MODEL PREDICTS PART OF IT, see the box;"),
            ("makes 44\\,$\\pm$\\,8\\,\\% of $D_{UV}$ (word NO WORD)", r"the word is now PREDICTS PART OF IT"),
            ("0.0189 apart against 0.0180.", r"the second path lacked the catalogue's cut on fast pairs. With it the second path gives $[[n.td1.1.DUV_nweighted:+4]]$, [[td1gap:4]] apart, and the word is THE COMPANION MODEL PREDICTS PART OF IT."),
            ("the two code paths' model $D_{UV}$ differ by 0.02;", r"with the cut on fast pairs in both they differ by [[td1gap:3]];"),
        ],
        desc="<p><b>Version 1.1 (" + DAY + ") gives the companion model of section 3 its word.</b> Its word was NO WORD because a second program disagreed with the first ([[n.td1.published:+4]] against +0.0319). The second lacked the catalogue's cut on pairs that move too fast to be bound. With the cut it gives [[n.td1.1.DUV_nweighted:+4]], the check passes, and the lane's frozen rule gives "
             "THE COMPANION MODEL PREDICTS PART OF IT (44 +- 8 %), which this note gave as information only. The first program's numbers do not change; the companion population stays provisional." + FILES,
        dmarks=[("DR4TD1 companion model NO WORD (a gating twin or the second path failed).", "now PREDICTS PART OF IT, see the first paragraph.")]),
    "DR4XA1": dict(
        tex="closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1_dr4_excess_anatomy_2026.tex", also=[], meta="DR4XA1.zenodo.json", receipt="DR4XA1_record.json", old=24798824, was="1.0", now="1.1",
        date=("\\date{3 December 2026 \\quad (note DR4XA1)}", "\\date{3 December 2026; version 1.1, " + DAY + " \\quad (note DR4XA1)}"), at="\\noindent\\textbf{AI-assisted research programme; not peer reviewed. POST HOC, information only:", rest=REST, drop=[],
        box=r"""\textbf{Version 1.1, """ + DAY + r""": one pair of numbers is corrected.} The paragraph ``Anatomy of the offset (DR4OF1)'' describes the single term for hidden companions with the values of another fit, one that has a parallax term as well. The single term is
\textbf{[[of.th.sd:3]]\,km\,s$^{-1}$ per axis and [[of.th.mu:2]] added mass}, not 0.07 and 0.18. What it leaves, $+0.029\pm0.007$, is unchanged, and so is every word.\par
""" + COMMON + "\\par\nREST",
        marks=[
            ("(about $0.07$ km\\,s$^{-1}$ per axis and $0.18$ added mass on the high-RUWE half);", r"as a single term it is [[of.th.sd:3]]\,km\,s$^{-1}$ and [[of.th.mu:2]]; 0.07 and 0.18 belong to the fit with a parallax term;"),
            ("km\\,s$^{-1}$ per axis that DR4OF1's companion term needs.", r"0.070 with a parallax term, [[of.th.sd:3]] without one."),
            ("clearing its line by 0.02 sigma).", r"the same lane's fits of $\hat\gamma$ do not follow it."),
        ],
        desc="<p><b>Version 1.1 (" + DAY + ") corrects one pair of numbers.</b> The single term for hidden companions that removes about two thirds of the offset is [[of.th.sd:3]] km/s per axis with [[of.th.mu:2]] added mass, not 0.07 and 0.18, which belong to a fit with a parallax term as well. What it leaves is unchanged, and so is every word. " + COMMON_H + FILES, dmarks=[]),
    "DR4FIRST1": dict(
        tex="closure_2026_12_21/WIN2_corrected_records/DR4FIRST1_v1_1/DR4FIRST1_gaia_dr4_first_measurements_2026.tex", also=[], meta="zenodo.json", receipt="zenodo_record.json", old=25525269, was="1.1", now="1.2",
        date=("\\date{3 December 2026; version 1.1, 21 December 2026 \\quad (note DR4FIRST1)}", "\\date{3 December 2026; version 1.1, 21 December 2026; version 1.2, " + DAY + " \\quad (note DR4FIRST1)}"), at="\\noindent\\fbox{\\parbox{0.97\\textwidth}{\\textbf{Version 1.1, 21 December 2026: one number corrected.}", rest=REST, drop=[],
        box=r"""\textbf{Version 1.2, """ + DAY + r""": one row should not be used.} In section DR4SC1 the row ``companions, central (C)'' comes from made-up skies without the catalogue's cut on pairs that move too fast to be bound.
Do not use its four numbers; that row was not made again. The section's word does not rest on it and stands. The words of the other 17 sections do not change. In section DR4EST1 the tests with planted hidden stars lacked the cut too; its word was already NO WORD.\par
""" + COMMON + "\\par\nREST",
        marks=[("\\textbar{} -0.15 +- 0.24 \\textbar{} -0.18 +- 0.26 \\textbar{} -0.35 +- 0.59 \\textbar{} -0.23 +- 0.44 \\textbar{}}", r"do not use this row: its skies lack the catalogue's cut on fast pairs.")],
        desc="<p><b>Version 1.2 (" + DAY + ") withdraws one row.</b> In section DR4SC1 the row for hidden companions came from made-up skies without the catalogue's cut on pairs that move too fast to be bound; its four numbers should not be used. The section's word does not rest on it and stands. " + COMMON_H + FILES, dmarks=[]),
    "DLN1": dict(
        tex="closure_2026_12_08/DLN1_devine_like_for_like_note_DRAFT/DLN1_devine_like_for_like_note_2026.tex", also=["DLN1_facts_macros.tex"], meta="DLN1_zenodo_metadata.json", receipt="DLN1_record.json", old=24982789, was="1.0", now="1.1",
        date=("\\date{December 2026}", "\\date{December 2026; version 1.1, " + DAY + "}"), at="\\begin{abstract}", rest=REST, drop=[],
        box=r"""\textbf{Version 1.1, """ + DAY + r""": something this note did not say.} """ + COMMON + r"""\par
Devine's speeds already have the motions repaired; on [[v.shared:0]] shared pairs they equal ours after the repair, not before it. So like for like his [[v.his.can:4]] / [[v.his.alt:4]] stands beside our $[[mot.can:4]]$ / $[[mot.alt:4]]$. Both lists use parallaxes as published. Against these values the frozen rule gives the same word.\par
REST""",
        marks=[("hidden triples were removed. This agrees with our earlier table-veto check, now made on his own list.", r"both lists use Gaia's parallaxes as published; with Gaia's correction our own value falls by [[shift.can:4]] / [[shift.alt:4]]. His speeds already have the motions repaired, ours do not; see the box.")],
        desc="<p><b>Version 1.1 (" + DAY + ") adds something version 1.0 did not say.</b> " + COMMON_H + "  Devine's speeds already have the motions repaired, so like for like his [[v.his.can:4]] / [[v.his.alt:4]] stands beside our [[mot.can:4]] / [[mot.alt:4]]. Against these values the frozen rule gives the same word." + FILES, dmarks=[]),
    "CLS1": dict(
        tex="closure_2026_12_02/CLS1_closure_statement_deposit/CLS1_closure_statement_gaia_dr4_2026-12-02.tex", also=[], meta="CLS1.zenodo.json", receipt="CLS1_record.json", old=24764103, was="1.0", now="1.1",
        date=("2026-12-02\\\\\nkappa = 1/2 FITTED; footings never pooled", "2026-12-02; version 1.1, 2026-12-24\\\\\nkappa = 1/2 FITTED; footings never pooled"), at="\\noindent{\\small\\itshape Text of the committed file follows.}", rest=RESQ,
        drop=[(r"Written on the [^`]*``[^']*'' \([^)]*\)\. Every\nnumber", "Every\nnumber")],
        box=r"""\textbf{Version 1.1, """ + DAY + r""": something this statement did not say.} """ + COMMON + r"""\par
Point 1 below counts distances in errors of the fit alone. With the full error the registered values lie [[o.can.z_from_newton:2]] and [[o.alt.z_from_newton:2]] above Newton, as the section on the registered verdicts says.\par
This is a dated statement of 2 December 2026. What it says about the state of the theory was not brought up to date.\par
REST""",
        marks=[("lies 0.0005 from the canonical value.", r"with Gaia's parallax correction the values are [[cor.can:4]] and [[cor.alt:4]], and averaged over other random draws of the last cut they are lower again; see the box. So the agreement with 1.137 means little. The distances in sigma\_fit in this item belong to the registered values only.")],
        desc="<p><b>Version 1.1 (" + DAY + ") adds something version 1.0 did not say.</b> " + COMMON_H + " The statement is dated 2 December 2026; what it says about the state of the theory was not brought up to date. The earlier version stays at OLDDOI. New here: the statement (PDF) and a small archive with the programs and outputs of the reruns.</p>", dmarks=[]),
    "DR4RES1": dict(
        tex="closure_2026_12_22/DR4RES1_v2_1_parallax/DR4RES1_gaia_dr4_results_2026.tex", also=["/closure_2026_12_02/DR4RES1_results_deposit/figures"], meta="zenodo.json", receipt="zenodo_record.json", old=25536872, was="2.1", now="2.2",
        date=("Version 2.1, 22 December 2026 (version 2.0: 2 December 2026).", "Version 2.2, " + DAY + " (version 2.1: 22 December 2026; version 2.0: 2 December 2026)."), at="\\noindent\\fbox{\\parbox{0.97\\textwidth}{\\textbf{Version 2.1, 22 December 2026: something this note did not say.}", rest="Apart from this box, three marks in red and the date line, the text is word for word that of version OLD. The archive of version 2.1 stays with that version.", drop=[],
        box=r"""\textbf{Version 2.2, """ + DAY + r""": a high draw, and an error in the motions.} The last cut keeps a pair if the error of its scaled speed is small enough. That error comes from 212 random trials with one fixed seed, set before the data. With another seed about 80 of the 7,416 pairs leave and about as many enter.
We ran the same cut with [[n.draw.seeds:0]] other seeds. The fit is the same, averaged over three of its own random steps; the registered value rests on one step, and the registered list reads [[n.draw.regfit.can.three:4]] / [[n.draw.regfit.alt.three:4]] this way.
\begin{center}\begin{tabular}{lcc}\toprule
$\hat\gamma$ & canonical & alt \\ \midrule
registered draw (stands) & [[reg.can:4]] & [[reg.alt:4]] \\
\textbf{average of [[n.draw.seeds:0]] other draws} (scatter) & \textbf{[[n.draw.can.mean:3]]} ([[n.draw.can.sd:3]]) & \textbf{[[n.draw.alt.mean:3]]} ([[n.draw.alt.sd:3]]) \\
average with Gaia's parallax correction & [[n.draw.can.corrected.mean:3]] & [[n.draw.alt.corrected.mean:3]] \\
average with the motions mended (below) & [[n.draw.can.motions.mean:3]] & [[n.draw.alt.motions.mean:3]] \\
\textbf{average with both} & \textbf{[[n.draw.can.both.mean:3]]} & \textbf{[[n.draw.alt.both.mean:3]]} \\ \midrule
draws that reach the registered value (no repair) & [[n.draw.can.reach:0]] of [[n.draw.seeds:0]] & [[n.draw.alt.reach:0]] of [[n.draw.seeds:0]] \\ \bottomrule
\end{tabular}\end{center}
Section~\ref{sec:wb} gives the scatter of a registered sweep over 50 seeds (0.0096 / 0.0090). It does not say that the registered draw lies [[lucky.can:1]] (canonical) and [[lucky.alt:1]] (alt) of the scatters above the average. The total error below does not hold this scatter, which is small beside it.\par
\textbf{The motions.} The pipeline subtracts the two stars' motions as if both stars were seen in the same direction. In wide pairs that adds a speed that is not there. With north and east taken at each star, and the pair's shared motion through space (its measured radial speed included) taken out, the 7,416 registered pairs give $[[mot.can:4]]\pm[[mots.can:4]]$ (canonical) and $[[mot.alt:4]]\pm[[mots.alt:4]]$ (alt); with Gaia's parallax correction as well, $[[all.can:4]]\pm[[alls.can:4]]$ and $[[all.alt:4]]\pm[[alls.alt:4]]$.\par
\textbf{The registered values and labels do not change;} their rules were fixed before the data. These checks were made after the data. Nothing else in this note was made again with these repairs.\par
A page in the archive of version 2.1 (PZA1) says that hidden companions raise the value to 1.03. That is too high: its skies lacked the catalogue's cut on pairs that move too fast. With the cut the same population raises the value by [[w.cut:3]] instead of [[w.nocut:3]] (canonical, lane WBJ1).\par
\textbf{The Milky Way pages are those of release day.} They call our own curve the only DR4 curve so far. That is no longer so. As of 26 December 2026 the registered rules have been applied to four published measurements, all of them preprints. None prefers form B. Two read LEVEL on both footings. The other two prefer the halo predicted in advance: the Cepheids on the canonical footing, the halo stars at 50 kpc on the alt footing. One row that can only count against form B does so: the density of dark matter near the Sun excludes it on the canonical footing, and gives no verdict on the alt footing. Each of these three labels rests on one paper. The numbers, and how firm each label is, stand in section 7 of version 1.3 of the registration (10.5281/zenodo.25667533).\par
REST""",
        marks=[("1.1375 \\textgreater{}= 1.084, A12(d))}''.", r"not so: that line, 1.084, was set for 30,000 pairs. With the real total error the value lies [[o.can.z_from_newton:2]] (canonical) and [[o.alt.z_from_newton:2]] (alt) errors above Arm B's 1.000, short of 3."),
               ("it is the only DR4 curve so far}", r"no longer so: four published measurements have been scored since, and none prefers form B; see the box on page 1."),
               ("fitted to Ou+24's DR3 curve.}''", r"``No parameter fitted to any rotation curve'' is too strong: $\kappa = 1/2$, which sets form B's acceleration scale, was fitted to the rotation of other galaxies. What holds: neither model was fitted to the curves scored here, apart from what the test itself leaves free.")], desc="<p><b>Version 2.2 (" + DAY + ") says that the registered draw was a high one, and names an error in the motions.</b> The last cut on the pairs uses random trials with one seed, fixed before the data. With [[n.draw.seeds:0]] other seeds gamma-hat averages [[n.draw.can.mean:3]] (canonical) and [[n.draw.alt.mean:3]] (alt), with a scatter of [[n.draw.can.sd:3]] and [[n.draw.alt.sd:3]]; [[n.draw.can.reach:0]] and [[n.draw.alt.reach:0]] of them reach the registered 1.1375 and 1.1575. "
             "The pipeline also subtracts the two stars' motions as if both stars were seen in the same direction; with that mended the registered pairs give [[mot.can:4]] +- [[mots.can:4]] and [[mot.alt:4]] +- [[mots.alt:4]]. With other seeds, mended motions and Gaia's parallax correction together the average is [[n.draw.can.both.mean:3]] / [[n.draw.alt.both.mean:3]]. The registered values and labels stand; their rules were fixed before the data. These checks were made after the data. "
             "The Milky Way pages are those of release day. Four published DR4 measurements have been scored since by the registered rules: none prefers form B, two read LEVEL on both footings, and two prefer the halo predicted in advance, one on the canonical and one on the alt footing. The density of dark matter near the Sun excludes form B on the canonical footing and gives no verdict on the alt footing. Each of these three labels rests on one paper; see 10.5281/zenodo.25667533." + FILES, dmarks=[]),
}


def swap(t, a, b):
    if t.count(a) != 1: raise SystemExit(f"STOP: {t.count(a)} copies of {a[:90]!r}")
    return t.replace(a, b)


def build_text(name, S, log=None, shift=0.):
    """the corrected source, its description, and the pieces that were added."""
    c = SPEC[name]; t = open(os.path.join(ROOT, c["tex"]), encoding="utf-8").read(); f = lambda x: fill(x, S, log, shift).replace("OLDDOI", f"10.5281/zenodo.{c['old']}").replace("REST", c["rest"]).replace("OLD", c["was"])
    for a, b in c["drop"]:                                              # a quoted message, found by its place in the text
        if len(re.findall(a, t)) != 1: raise SystemExit("STOP: the passage to leave out is not there once")
        t = re.sub(a, lambda m: b, t)
    if c.get("layout"): t = swap(t, c["layout"], "\\clearpage\n" + c["layout"])     # the longer table needs a page of its own
    t = swap(t, *c["date"]); added = []
    for a, m in c["marks"]:
        if m: x = " " + C(f(m)); t = swap(t, a, a + x); added.append(x)
    box = BOXED(f(c["box"])); pre = PRE.replace("VERS", c["now"])
    if "\\usepackage{xcolor}\n" in t: pre = pre.replace("\\usepackage{xcolor}\n", "")
    t = swap(t, c["at"], box + c["at"]); t = swap(t, "\\begin{document}\n", pre + "\\begin{document}\n")
    k = os.path.join(ROOT, os.path.dirname(c["tex"])); d = json.load(open(os.path.join(k, c["meta"]))); m = d["metadata"]; h = m["description"]; dm = []
    for a, x in c["dmarks"]: x = f" [Version {c['now']}: {f(x)}]"; h = swap(h, a, a + x); dm.append(x)
    p = f(c["desc"]); m["description"] = p + h; m["version"] = c["now"]; prev = f"10.5281/zenodo.{c['old']}"
    if name != "DR4RES1" and not any(r["identifier"] == RES for r in m.get("related_identifiers", [])): m.setdefault("related_identifiers", []).append({"identifier": RES, "relation": "references", "resource_type": "publication-workingpaper"})
    return t, {"metadata": m, "built_from": {"record": f"NEW VERSION of deposition {c['old']} ({name} version {c['was']}, {prev})", "replaced": "the note (PDF)", "added": ["WCN1_reruns_2026.zip", "the dated decision file"]}}, dict(box=box, pre=pre, marks=added, desc=p, dmarks=dm)


def make(name):
    c = SPEC[name]; S, log = sources(), []; t, meta, _ = build_text(name, S, log); D = os.path.join(HERE, name); os.makedirs(D, exist_ok=True); base = os.path.basename(c["tex"]); k = os.path.dirname(os.path.join(ROOT, c["tex"]))
    open(os.path.join(D, base), "w", encoding="utf-8").write(t); json.dump(meta, open(os.path.join(D, "zenodo.json"), "w"), indent=1); json.dump(log, open(os.path.join(D, "numbers_used.json"), "w"), indent=0)
    with tempfile.TemporaryDirectory() as d:
        shutil.copy(os.path.join(D, base), d)
        for a in c["also"]:
            p = os.path.join(ROOT, a[1:]) if a[0] == "/" else os.path.join(k, a); q = os.path.join(d, os.path.basename(a)); (shutil.copytree if os.path.isdir(p) else shutil.copy)(p, q)
            if a.endswith(".tex"): shutil.copy(p, D)
        r = subprocess.run(["tectonic", os.path.join(d, base)], capture_output=True, text=True, env=dict(os.environ, SOURCE_DATE_EPOCH="1798070400"))
        if r.returncode: return f"{name}: STOP, tectonic\n" + r.stderr[-1200:]
        pdf = base[:-4] + ".pdf"; shutil.copy(os.path.join(d, pdf), D)
    b = open(os.path.join(D, pdf), "rb").read(); return f"{name} {c['was']} -> {c['now']}: {len(log)} numbers read, {len([m for m in c['marks'] if m[1]])} marks, PDF md5 {hashlib.md5(b).hexdigest()}"


if __name__ == "__main__":
    with concurrent.futures.ThreadPoolExecutor(4) as ex: print("\n".join(ex.map(make, sys.argv[1:] or list(SPEC))))
