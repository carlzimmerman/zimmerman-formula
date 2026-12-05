#!/usr/bin/env python3
"""gex1_build.py -- build the explainer "The Question Is gamma" (PDF), its Zenodo metadata and its archive.

DRAFT, NOT PUBLISHED. Nothing is uploaded; Zenodo is never contacted; no token is read.

    nice -n 17 python3 -B gex1_build.py

Reads data/facts.json (written by gex1_sources.py), data/toy_*.csv (written by gamma_toy.py) and charts/*.pdf (drawn by
gex1_charts.py). Every number printed in the text passes through S() (a form listed for a fact in facts.json) or T() (a
toy number from data/toy_*.csv, printed only in toy paragraphs). Writes:
    GEX1_the_question_is_gamma_2026.tex / .pdf   the explainer (TeX built with tectonic from its local cache, network denied)
    GEX1_zenodo_metadata.json                    the deposit metadata (creators and licence as WBD1 sets them)
    GEX1_archive_2026.zip                        README, the Python files, data/*.csv and data/facts.json (fixed timestamps,
                                                 sorted names)
    GEX1_archive_manifest.json                   sha256 of the PDF, the archive and each archived file
    GEX1_build.out                               the log; ends "BUILD: FINAL" only if every step passed
If tectonic is not available offline the build stops; it installs nothing.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import csv, hashlib, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = "GEX1_the_question_is_gamma_2026.tex"; PDF = TEX.replace(".tex", ".pdf")
ZIP = "GEX1_archive_2026.zip"; META = "GEX1_zenodo_metadata.json"; MANI = "GEX1_archive_manifest.json"
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]
ARCHIVE_FILES = ["README.md", "gamma_toy.py", "gamma_from_pairs.py", "gex1_charts.py", "gex1_sources.py", "gex1_build.py",
                 "gex1_audit.py", "GEX1_publish.py", "GEX1_publish_refusal_test.py"]
LOG = []


def P(s=""):
    print(s, flush=True); LOG.append(s)


def finish(last, code):
    P(last); open(os.path.join(HERE, "GEX1_build.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)


FJ = json.load(open(os.path.join(HERE, "data", "facts.json")))
FACT, SHOW = FJ["facts"], FJ["show"]
USED = []


def S(key, form):
    """Print a fact in one of the forms facts.json lists for it."""
    if form not in SHOW.get(key, []):
        finish(f"BUILD: FAILED (form {form!r} is not listed for fact {key})", 1)
    USED.append(key); return form


def W(key):
    """Print a fact's exact source text (a word, a title)."""
    USED.append(key); return FACT[key]["text"]


def _csv(name):
    return [r for r in csv.DictReader(l for l in open(os.path.join(HERE, "data", name)) if not l.startswith("#"))]


TOYS = {r["case"]: r for r in _csv("toy_summary.csv")}
TOYP = {r["parameter"]: r["value"] for r in _csv("toy_params.csv")}


def T(case, col, nd=3):
    """Print a toy number (only inside paragraphs that say TOY)."""
    v = float(TOYS[case][col]) if case in TOYS else float(TOYP[col])
    return f"{v:.{nd}f}" if nd is not None else f"{v:,.0f}"


def pm(key, nd=None):
    """'+0.073 $\\pm$ 0.014' from a fact whose text is '+0.073 +- 0.014'."""
    t = FACT[key]["text"]
    m = re.match(r"([-+]?[\d.]+) \+- ([\d.]+)", t)
    return f"${S(key, m.group(1))} \\pm {S(key, m.group(2))}$"


# ---------------------------------------------------------------- numbers used more than once
g = {f: S(f"dr4.{f}.gamma", FACT[f"dr4.{f}.gamma"]["text"].split()[-1]) for f in ("canonical", "alt")}
sf = {f: S(f"dr4.{f}.sigma_fit", FACT[f"dr4.{f}.sigma_fit"]["text"].split()[-1]) for f in ("canonical", "alt")}
sb = {f: S(f"dr4.{f}.sigma_b", FACT[f"dr4.{f}.sigma_b"]["text"].split()[-1]) for f in ("canonical", "alt")}
zN = {f: S(f"dr4.{f}.z_newton", FACT[f"dr4.{f}.z_newton"]["text"].split()[-1]) for f in ("canonical", "alt")}
zB = {f: S(f"dr4.{f}.z_band", FACT[f"dr4.{f}.z_band"]["text"].split()[-1]).lstrip("+") for f in ("canonical", "alt")}
band = {"canonical": (S("band.canonical", "1.1614"), S("band.canonical", "1.1814")),
        "alt": (S("band.alt", "1.1917"), S("band.alt", "1.2267"))}
label = {f: W(f"dr4.{f}.label").split(": ")[1] for f in ("canonical", "alt")}
assert label["canonical"] == label["alt"] == "UNDECIDED"
U = label["canonical"]
ACK = FACT["wbd1.ack"]["text"]
AUTHOR = FACT["wbd1.author"]["text"]
LIC = W("wbd1.licence")
DOI = {k: W(f"doi.{k}") for k in ("wbd1", "first1", "xa1")}
DOI["results"] = W("dr4.results_doi")
old = FACT["pg2.old"]["numbers"][0::2]; new = FACT["pg2.new"]["numbers"][0::2]
lowpct = FJ["derived"]["pg2.low_pct_range"]["value"]


def fig(name, caption, width="0.84\\linewidth"):
    return (f"\\begin{{figure}}[htbp]\\centering\\includegraphics[width={width}]{{charts/{name}.pdf}}\\\\[2pt]\n"
            f"\\parbox{{0.92\\linewidth}}{{\\small\\textit{{{caption}}}}}\\end{{figure}}\n")


BODY = rf"""
\section*{{1\quad What is $\gamma$?}}
Many stars come in pairs. In some pairs the two stars are very far apart: thousands of times the distance from the Earth
to the Sun. That distance is called an \emph{{astronomical unit}}, or AU. Such pairs are called \emph{{wide binaries}}.

The two stars orbit each other, very slowly. Gaia, a space telescope of the European Space Agency, measures where each
star is and how it moves across the sky.

Newton's law of gravity says how fast the two stars should move around each other. You need only their two masses and
the distance between them. That is \emph{{Newton's prediction}}.

$\gamma$ (the Greek letter gamma) compares what is seen with that prediction:
\[ \gamma \;=\; \frac{{\text{{speed seen}}}}{{\text{{speed Newton predicts}}}}. \]
If Newton is right, $\gamma = 1$. If gravity pulls harder when it is very weak, as some theories say, $\gamma$ is larger
than 1.

One pair cannot tell us $\gamma$. We see only the motion across the sky, not the motion towards us or away from us. We
also catch each orbit at one random moment. So $\gamma$ is measured from thousands of pairs at once. They are compared
with \emph{{mock pairs}}: pairs made in a computer that obey Newton exactly. A whole computer-made catalogue of mock
pairs is called a \emph{{mock sky}}.

\section*{{2\quad Why $\gamma$ is the question}}
This project has a law for galaxies: $a_0 = \kappa\, c\, \sqrt{{G \rho}}$. Here $a_0$ is an acceleration. Below it,
gravity in galaxies seems to pull harder than Newton says. The number $\kappa = 1/2$ is FITTED to data. It is not worked
out from first principles.

The project uses two values of $a_0$, called \emph{{footings}}. The canonical footing is
${S("a0.canonical", "9.36")}\times10^{{-11}}$\,m/s$^2$. The alt footing is ${S("a0.alt", "1.13")}\times10^{{-10}}$\,m/s$^2$.
Results on the two footings are always shown side by side. They are never combined.

Wide binaries feel accelerations near $a_0$. So the law, used with nothing to switch it off (\emph{{unscreened}}),
predicts a boost. Before the data came out, the project registered where that boost should land. On the canonical
footing it is $\gamma$ = {band['canonical'][0]} to {band['canonical'][1]}. On the alt footing it is {band['alt'][0]} to
{band['alt'][1]}. We call this the \emph{{registered band}}.

The project's adopted theory works differently. It is \emph{{screened}}: the extra pull is switched off inside a
screening length of {S("v3s.L.floor", "21.7")}\,pc (canonical) or {S("v3s.L.floor", "22.8")}\,pc (alt). A parsec (pc) is a
distance far larger than any binary orbit. Its sealed prediction for Gaia DR4, at {S("seal.20kau", "20,000")}\,AU, is
$\gamma - 1 = {S("v3s.20kau.canonical", "0.00001985")}$ (canonical) and ${S("v3s.20kau.alt", "0.00001789")}$ (alt). An
earlier calculation, with a screening length of {S("c6.20kau", "24")}\,pc, gave ${S("c6.20kau", "0.0000081")}$. That is
$\gamma = {S("v3s.20kau.canonical", "1.00002")}$ at most: Newton, for any measurement Gaia can make. Standard gravity also
predicts $\gamma = 1$.

So $\gamma$ separates two answers. A value inside the band means ``boost''. A value of 1 means ``no boost''.

{fig("C1_headline", "Chart 1. Read along each row: the dot is what Gaia DR4 read, the shaded box is the boost the unscreened law registered, and the dashed line is Newton. The two rows are never combined.")}

\section*{{3\quad What Gaia DR4 read}}
Gaia's fourth data release (DR4) came out on 2 December 2026. The project then ran its registered pipeline: the method
it had fixed before seeing the data. It used {S("dr4.npairs", "7,416")} pairs within {S("dr4.sample", "250")}\,pc of
the Sun, at separations from {S("window.bins", "2,000")} to {S("window.bins", "30,000")}\,AU.

Every measurement has an error bar. Its size is called \emph{{sigma}} ($\sigma$). A reading two sigma away from a value
is interesting, but it can still happen by chance or by a small flaw in the method. The registered rule asked for
{S("dr4.three_sigma", "three")} sigma before it would say more.

\begin{{center}}
\begin{{tabular}}{{lcc}}
\toprule
 & canonical footing & alt footing \\
\midrule
$\gamma$ read & {g['canonical']} & {g['alt']} \\
error of the fit & {sf['canonical']} & {sf['alt']} \\
total error, $\sigma$ (fit and known systematics) & {sb['canonical']} & {sb['alt']} \\
above Newton by & ${zN['canonical']}\,\sigma$ & ${zN['alt']}\,\sigma$ \\
below the bottom of the registered band by & ${zB['canonical']}\,\sigma$ & ${zB['alt']}\,\sigma$ \\
registered label & \textbf{{{U}}} & \textbf{{{U}}} \\
\bottomrule
\end{{tabular}}
\end{{center}}

\textbf{{What {U} means.}} The reading is above Newton by two to three sigma. It is not far below the registered band.
And the pipeline registered before the data cannot tell a real boost from contamination. So the label is neither a pass
nor a fail for any theory. (The registered results are archived under doi:{DOI['results']}.)

\section*{{4\quad Why a boost and contamination look alike}}
Many stars have a \emph{{hidden companion}}: another star, or a brown dwarf, orbiting near one of the two. It is too
faint, or too near its star, to be seen on its own. Gaia still sees just two stars. The hidden companion does two
things. It adds mass that the measurement does not count, so Newton's prediction comes out too low. And it makes its
star wobble, which adds speed. Both make the pair look faster than Newton allows. Both raise $\gamma$.

A TOY shows this (the file \texttt{{gamma\_toy.py}}; it is not the project's pipeline, and none of its numbers is a
result). The toy makes {T("x", "pairs_per_case", None)} mock pairs in each of three cases. In the first, gravity is
Newton's: the toy reads $\gamma = {T("newton", "gamma_read")} \pm {T("newton", "bootstrap_error")}$. In the second, every
orbit is made faster by a planted boost of {T("x", "gamma_boost", 2)}: the toy reads ${T("boost", "gamma_read")} \pm
{T("boost", "bootstrap_error")}$. In the third, gravity is Newton's again, but half of the pairs hide a companion: the
toy reads ${T("companions", "gamma_read")} \pm {T("companions", "bootstrap_error")}$. That is above 1, although gravity in
this toy is exactly Newton's. The toy's companion settings were chosen to make the effect easy to see. Its size says
nothing about real stars.

{fig("C3_toy_lookalikes", "Chart 2 (TOY). A boost moves the whole curve to the right; hidden companions move part of it and add a long tail. One number, gamma, can come out similar for both.")}

\section*{{5\quad Clues from the follow-up work}}
After the release the project ran more analyses. They are \emph{{post hoc}}: designed after the DR4 result was seen. Their
findings are information only. They change no registered label. Their errors are statistical only. Most of them use
$r_b$: in a group of pairs, the typical speed ratio of the real pairs divided by that of Newtonian mock pairs, minus 1.
$r_b = 0$ means Newton.

\textbf{{Clue 1: separation.}} In seven bins from {S("window.bins", "2,000")} to {S("window.bins", "30,000")}\,AU the
excess stays roughly the same. One constant, ${S("ara5.const_minus_1", "+0.044")}$, fits all seven bins well (Chart 3).
The registered form of the unscreened law predicts an excess that rises to {S("ara5.armA.rise", "0.15")} to
{S("ara5.armA.rise", "0.26")} beyond {S("ara5.armA.rise", "7,000")}\,AU; the measured bins stay at
{S("ara5.measured.flat", "0.05")} to {S("ara5.measured.flat", "0.10")} (lanes ARA5 and DR4NZ1).

\textbf{{Clue 2: below {S("sx1.range", "2,000")}\,AU.}} The excess is already there in pairs at {S("sx1.range", "300")}
to {S("sx1.range", "2,000")}\,AU: {pm("sx1.close")}. There the pull between the stars is strong, and every model
predicts Newton, the unscreened law included (lane DR4SX1).

{fig("C5_separation_bins", "Chart 3 (post hoc). The black dots sit above the Newton line in every bin, by about the same amount; the dashed line is one constant for all bins.")}

\textbf{{Clue 3: star mass.}} The excess sits mostly in the lower-mass half of the pairs: {pm("hc1.mass.low")}, against
{pm("hc1.mass.high")} for the higher-mass half. Gaia's stated measurement errors account for about
{S("nz1.noise_share", "5")}\,\% of the excess (lanes DR4NZ1 and DR4HC1).

\textbf{{Clue 4: fit quality.}} RUWE is a number Gaia gives each star. It grows when a single-star model fits the star's
motion badly, for example when the star wobbles. In the third of pairs with the highest RUWE the excess is
{pm("hc1.ruwe.top")}. In the cleanest third it is {pm("hc1.ruwe.bottom")}. The lane's own word is
\textbf{{{W("hc1.word")}}}: some companion tests point that way, others do not reach two sigma, and no simple companion
recipe matches every pattern at once (lane DR4HC1).

{fig("C2_contamination_clues", "Chart 4 (post hoc). The excess is large in the lower-mass half and in the least clean third, and near zero in the higher-mass half and in the cleanest third.")}

\textbf{{Clue 5: distance from us.}} At matched acceleration and star type, pairs at {S("wbd1.nearfar", "250")} to
{S("wbd1.nearfar", "500")}\,pc carry more excess than pairs within {S("wbd1.nearfar", "250")}\,pc:
{pm("fa2.duv")}. On one common mix of stars the excess rises by {pm("td2.slope")} per
{S("td2.range", "100")}\,pc, between {S("td2.range", "100")} and {S("td2.range", "500")}\,pc (published note WBD1).

\section*{{6\quad Precision is not the problem}}
Two more post hoc lanes asked how precisely $\gamma$ could be measured at all.

The first (DR4PG1) used a larger set of {S("pg1.npairs", "49,612")} pairs. With perfect knowledge of everything else,
no method could measure $\gamma$ on them better than $\pm{S("pg1.bound", "0.0083")}$ (canonical) or
$\pm{S("pg1.bound", "0.0084")}$ (alt). That is far smaller than the registered fit error of {sf['canonical']}. But on
mock skies of Newtonian pairs with a realistic population of hidden companions, that lane's method read a boost of about
${S("pg1.comp_bias_gamma", "+0.041")}$ in $\gamma$ (canonical). ``That bias is five times the statistical error,'' the
lane writes. Its model also failed to describe the real data, so every reading of that lane is
\textbf{{{W("pg1.word").strip("*")}}}, and none of its values is a measurement.

The second (DR4PG2) built a model of hidden companions pair by pair. On mock skies of Newtonian pairs with companions, the
earlier method read a false boost of ${S("pg2.old", "+3.12")}$ to ${S("pg2.old", "+3.58")}$ sigma. The new model read
${S("pg2.new", "-0.19")}$ to ${S("pg2.new", "-0.30")}$ sigma: no false boost. But on mock skies with a planted boost and
no companions, it read the boost {S("pg2.low_pct_range", str(lowpct[0]))} to {S("pg2.low_pct_range", str(lowpct[1]))}\,\%
too low. Its rule, fixed in advance, then allowed no run on the real data: \textbf{{{W("pg2.word").strip("*")}}}. The two
boost shapes it tested are called ``slight boost'' and ``bare law''.

So counting more pairs is not what limits the answer. Knowing the hidden companions is.

{fig("C4_precision_vs_bias", width="0.74\\linewidth", caption="Chart 5 (post hoc, mock skies except the registered fit error). A: the counting limit is small next to the companion bias. B: the per-pair companion model removes the false signal. C: it still reads a planted boost too low.")}

\section*{{7\quad Two readings, side by side}}
Here are the two readings, at equal strength. Neither is preferred.

\textbf{{(a) A real boost.}} Gravity between the two stars is stronger than Newton's.\par
\textbf{{(b) Hidden companions and other contamination.}} Gravity is Newton's, and unseen third stars, measurement flaws or
chance alignments make some pairs look faster.

\begin{{center}}\small
\begin{{tabularx}}{{\linewidth}}{{>{{\raggedright\arraybackslash}}p{{3.0cm}}>{{\raggedright\arraybackslash}}X>{{\raggedright\arraybackslash}}X}}
\toprule
clue & what (a) says & what (b) says \\
\midrule
$\gamma$ above 1 by two to three sigma & expected; a little below the band, within its error & expected; companions can only raise $\gamma$ \\
flat in separation (Clue 1) & the registered unscreened form rises with separation; a flat boost needs another form & a constant offset fits; whether companions give one depends on their population, which is poorly known \\
excess below {S("sx1.range", "2,000")}\,AU (Clue 2) & not expected: every model predicts Newton there & expected: companions do not depend on the pull between the stars \\
larger in lower-mass pairs (Clue 3) & partly expected: lighter pairs feel a weaker pull; at matched acceleration a difference remains & expected if lighter, fainter stars hide companions more easily; but a radial-velocity test points the other way: {W("hc1.rv").replace("HIGH", "high")} \\
larger at high RUWE (Clue 4) & not expected: gravity does not know Gaia's fit quality & expected: a wobbling star has a high RUWE; but no simple companion recipe matches every pattern \\
larger farther away (Clue 5) & not expected: gravity does not depend on our distance & expected: companions are harder to see far away; but a provisional companion model makes only {S("wbd1.comp_share", "44")} $\pm$ {S("wbd1.comp_share", "8")}\,\% of the difference \\
\bottomrule
\end{{tabularx}}
\end{{center}}

Counting clues is not a measurement. The clues are post hoc, some are weak, and the companion population is not known
well enough to say how much of the excess it makes. Each reading has clues that do not fit it.

\section*{{8\quad What would decide it}}
\begin{{itemize}}[leftmargin=1.4em,itemsep=2pt]
\item \textbf{{A companion model that passes every mock-sky test}}, and is then fitted to the real pairs. A lane on this is
running. Nothing from it is reported here.
\item \textbf{{Gaia's epoch astrometry}}: the separate position measurements behind each star's motion. They can reveal a
hidden companion star by star, so that contaminated pairs can be set aside. A run is in progress. Nothing from it is
reported here.
\item \textbf{{A later Gaia release}}, with a longer time span and better measurements.
\end{{itemize}}
The answer is not in yet.

What each outcome would mean for the project: a $\gamma$ inside the band is the boost the unscreened law registered, and
it is not what the screened action predicts; a $\gamma$ of 1 is what the screened action, and standard gravity, predict.

\section*{{Run it yourself}}
Every chart and number here can be re-made with the Python files that come with this explainer (Python 3, numpy and
matplotlib; see the README). \texttt{{gamma\_toy.py}} runs the TOY above. \texttt{{gamma\_from\_pairs.py}} measures
$\gamma$, simply, from any table of pairs; it is not the registered pipeline and will not reproduce the registered
numbers. \texttt{{gex1\_charts.py}} draws the charts from the small tables in \texttt{{data/}}.
\texttt{{gex1\_sources.py}} reads every data number from the project's public repository at a pinned commit
(\texttt{{{FJ['origin_main']}}}) and records the file and line it came from.

\section*{{Sources}}
{{\small\raggedright
Registered DR4 reading: the outcome map of the release-day run (\texttt{{dr4\_push\_2026\_11\_05/DP3\_release\_day/}}).
Registered band: lane ARA3 (\texttt{{closure\_2026\_12\_03/}}). Screened prediction:
lanes CQ2 (\texttt{{cq\_lanes\_2026\_11\_04/}}) and C6 (\texttt{{covariant\_push\_2026\_10\_22/}}).
Post hoc lanes: ARA5, DR4NZ1, DR4HC1, DR4SX1 (\texttt{{closure\_2026\_12\_03/}}); DR4FA2, DR4TD2, DR4PG1, DR4PG2
(\texttt{{closure\_2026\_12\_04/}}). Published notes: ``{W("title.first1")}'' (doi:{DOI['first1']});
``{W("title.xa1")} \dots'' (doi:{DOI['xa1']}); ``{W("title.wbd1")} \dots'' (doi:{DOI['wbd1']}). Every number's file and
line is in \texttt{{data/facts.json}}.\par}}

{{\footnotesize\sloppy
\section*{{Acknowledgements}}
{ACK}
\par}}

{{\footnotesize Licence: {LIC} (Creative Commons Attribution 4.0). The two footings, canonical and alt, are never
pooled. $\kappa = 1/2$ is FITTED.\par}}
"""

HEAD = rf"""\documentclass[11pt]{{article}}
\usepackage[margin=0.95in]{{geometry}}
\usepackage[T1]{{fontenc}}
\usepackage[utf8]{{inputenc}}
\usepackage{{lmodern}}
\usepackage{{amsmath,amssymb}}
\usepackage{{microtype,booktabs,array,graphicx,tabularx,enumitem}}
\usepackage[hidelinks]{{hyperref}}
\linespread{{1.07}}
\setlength{{\parindent}}{{0pt}}\setlength{{\parskip}}{{4pt}}
\hyphenpenalty=5000 \emergencystretch=2em
\renewcommand{{\topfraction}}{{0.85}}\renewcommand{{\textfraction}}{{0.1}}\renewcommand{{\floatpagefraction}}{{0.75}}
\begin{{document}}
\begin{{center}}
{{\LARGE\bfseries The Question Is $\boldsymbol{{\gamma}}$}}\\[6pt]
{{\large What Gaia DR4 wide binaries can and cannot yet say}}\\[8pt]
{AUTHOR}\\[4pt]
{{\small 5 December 2026}}
\end{{center}}
\vspace{{-4pt}}
{{\footnotesize\noindent Explainer. No new measurement. Every data number is quoted from the project's committed files; the
simulation is a toy. Date 2026-12-05. AI-assisted research programme; not peer reviewed. The registered Gaia DR4
wide-binary label is {U} on both footings.\par}}
"""
TEXT = HEAD + BODY + "\\end{document}\n"
open(os.path.join(HERE, TEX), "w").write(TEXT)
P(f"TeX written: {TEX}; facts used {len(set(USED))} of {len(FACT)}")

# ---------------------------------------------------------------- PDF
r = subprocess.run(["nice", "-n", "17"] + SANDBOX + ["tectonic", "--only-cached", TEX], cwd=HERE, capture_output=True, text=True)
log = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
open(os.path.join(HERE, "work", "tectonic.log") if os.path.isdir(os.path.join(HERE, "work")) else os.devnull, "w").write(log)
if r.returncode != 0 or not os.path.isfile(os.path.join(HERE, PDF)):
    P(log[-2000:]); finish("BUILD: FAILED (tectonic, offline cache)", 1)
info = subprocess.run(["pdfinfo", PDF], cwd=HERE, capture_output=True, text=True).stdout
npages = int(re.search(r"Pages:\s+(\d+)", info).group(1))
P(f"PDF: {PDF} ({npages} pages), tectonic offline (sandbox denies network), exit 0")
if not 5 <= npages <= 7: finish(f"BUILD: FAILED (PDF has {npages} pages; 5 to 7 wanted)", 1)

# ---------------------------------------------------------------- Zenodo metadata (creators and licence as WBD1 sets them)
wb = FJ["wbd1_meta"]                          # read from WBD1's committed metadata by gex1_sources.py
if len(wb["relation"]) != 1 or len(wb["resource_type"]) != 1: finish("BUILD: FAILED (WBD1 uses more than one relation type)", 1)
DESC = ("<p><b>Explainer for a general reader. AI-assisted research programme; not peer reviewed. No new measurement: every "
        "data number is quoted from the project's committed files, and the simulation is a toy. The registered Gaia DR4 "
        f"wide-binary label is {U} on both footings (canonical and alt, never pooled). kappa = 1/2 is FITTED.</b></p>"
        "<p>gamma is the speed of a wide binary star pair divided by the speed Newton's gravity predicts; Newton gives "
        "gamma = 1. The project's galaxy law, used unscreened, registered a band before the data "
        f"({band['canonical'][0]}-{band['canonical'][1]} canonical, {band['alt'][0]}-{band['alt'][1]} alt); its adopted "
        "screened action predicts Newton. On Gaia DR4 the registered pipeline read gamma-hat "
        f"{g['canonical']} (sigma {sb['canonical']}, {zN['canonical']} sigma above Newton) on the canonical footing and "
        f"{g['alt']} (sigma {sb['alt']}, {zN['alt']} sigma) on the alt footing: label {U}. The explainer says what that "
        "means, why a real boost and hidden companions look alike, and what the post hoc analyses found (information "
        "only): the excess is roughly constant over 2,000-30,000 AU, already present below 2,000 AU, and larger in "
        "lower-mass pairs, in pairs with poorer Gaia fit quality and in more distant pairs; counting statistics are not "
        "the limit, knowledge of hidden companions is. Two readings, a real boost and Newtonian pairs with hidden "
        "companions and other contamination, are set out at equal strength, each with the clues that do not fit it; "
        "neither is preferred. The answer is not in yet.</p>"
        "<p>Files: the PDF (with five charts) and an archive with the README, the Python files (a toy simulation, a "
        "simplified gamma estimator that is not the registered pipeline, the chart, source, build and audit scripts) and "
        "the small data tables with the file and line of every number.</p>"
        "<p>kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.</p>")
META_D = {"metadata": {"upload_type": wb["upload_type"], "publication_type": wb["publication_type"], "language": "eng",
                       "title": "The Question Is \u03b3: what Gaia DR4 wide binaries can and cannot yet say", "version": "1.0",
                       "creators": wb["creators"], "description": DESC,
                       "keywords": ["wide binaries", "Gaia DR4", "gravity", "explainer", "hidden companions", "simulation"],
                       "license": wb["license"],
                       "related_identifiers": [{"identifier": DOI[k], "relation": wb["relation"][0],
                                                "resource_type": wb["resource_type"][0]} for k in ("first1", "xa1", "wbd1")]},
          "built_from": {"creators_license": wb["source"], "pin": FJ["origin_main"],
                         "record": "NEW standalone record (not a new version of any other record)", "status": "DRAFT, NOT PUBLISHED"}}
json.dump(META_D, open(os.path.join(HERE, META), "w"), indent=1, ensure_ascii=False)
P(f"metadata: {META} (creators and licence {wb['license']} copied from WBD1; relation '{wb['relation'][0]}')")

# ---------------------------------------------------------------- archive (deterministic)
names = sorted(ARCHIVE_FILES + ["data/" + f for f in os.listdir(os.path.join(HERE, "data")) if f.endswith(".csv") or f == "facts.json"])
man = {}
with zipfile.ZipFile(os.path.join(HERE, ZIP), "w") as z:
    for n in names:
        b = open(os.path.join(HERE, n), "rb").read()
        zi = zipfile.ZipInfo(f"GEX1/{n}", date_time=(2026, 12, 5, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        zi.external_attr = 0o644 << 16
        z.writestr(zi, b); man[n] = hashlib.sha256(b).hexdigest()
sha = lambda f: hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest()
json.dump({"deposit": {PDF: sha(PDF), ZIP: sha(ZIP)}, "archived": man}, open(os.path.join(HERE, MANI), "w"), indent=1, sort_keys=True)
P(f"archive: {ZIP}, {len(names)} files, fixed timestamps, sorted names")
for f in (PDF, ZIP):
    P(f"md5 {f} {hashlib.md5(open(os.path.join(HERE, f), 'rb').read()).hexdigest()}")
finish("BUILD: FINAL", 0)
