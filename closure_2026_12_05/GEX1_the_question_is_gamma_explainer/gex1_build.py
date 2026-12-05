#!/usr/bin/env python3
"""gex1_build.py -- build the explainer "The Question Is gamma" (PDF), its Zenodo metadata and its archive.

Builds the explainer PDF, the metadata and the archive; it uploads nothing.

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
ARCHIVE_FILES = ["README_FOR_READERS.md", "gamma_toy.py", "gamma_from_pairs.py", "gex1_charts.py", "gex1_sources.py", "gex1_build.py",
                 "gex1_audit.py"]           # the deposit tooling (GEX1_publish*.py) and the kit README stay out of the archive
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
tclow = FJ["derived"]["pg2.tc_low_pct_range"]["value"]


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
the distance between them. $\gamma$ (the Greek letter gamma) compares what is seen with that prediction:
\[ \gamma \;=\; \frac{{\text{{speed seen}}}}{{\text{{speed Newton predicts}}}}. \]
If Newton is right, $\gamma = 1$. If gravity pulls harder when it is very weak, as some theories say, $\gamma$ is larger
than 1.

One pair cannot tell us $\gamma$. We see only the motion across the sky, and we catch each orbit at one random moment.
So $\gamma$ is measured from thousands of pairs at once. They are compared with \emph{{mock pairs}}: pairs made in a
computer that obey Newton exactly. A computer-made catalogue of them is a \emph{{mock sky}}.

The project's \emph{{pipeline}} (its fixed measuring method) reads $\gamma$ more carefully. It assumes a fixed shape for how
a boost would switch on as the pull between the stars gets weaker. It reports the boost that shape reaches for the weakest
pulls. A plain average over all pairs therefore comes out smaller than $\gamma - 1$: the same shape at $\gamma =
{S("ara5.declared", "1.137")}$ gives an average excess of only {S("ara5.declared", "0.02")} to {S("ara5.declared", "0.13")}
in the separation bins of section 5.

\section*{{2\quad Why $\gamma$ is the question}}
This project has a law for galaxies: $a_0 = \kappa\, c\, \sqrt{{G \rho}}$. Here $a_0$ is an acceleration: below it, gravity
in galaxies seems to pull harder than Newton says. $c$ is the speed of light, $G$ is Newton's constant and $\rho$ is the
density of dark energy. The number $\kappa = 1/2$ is FITTED to data, not worked out from first principles. The project
uses two calibrations of $a_0$, called \emph{{footings}}: canonical, ${S("a0.canonical", "9.36")}\times10^{{-11}}$\,m/s$^2$,
and alt, ${S("a0.alt", "1.13")}\times10^{{-10}}$\,m/s$^2$. They are always shown side by side, never combined.

Wide binaries feel accelerations near $a_0$. So the law, with nothing to switch it off (\emph{{unscreened}}), predicts a
boost. Before the data came out, the project \emph{{registered}} (fixed in writing) where that boost should land: $\gamma$
= {band['canonical'][0]} to {band['canonical'][1]} (canonical) and {band['alt'][0]} to {band['alt'][1]} (alt). This is the
\emph{{registered band}}.

The project's adopted theory is different. It is \emph{{screened}}: the extra pull is switched off inside a screening
length, at least {S("v3s.L.floor", "21.7")}\,pc (canonical) or {S("v3s.L.floor", "22.8")}\,pc (alt). A parsec (pc) is far
larger than any binary orbit. Its \emph{{sealed}} prediction (written and locked before the data) uses that shortest
length. At {S("seal.20kau", "20,000")}\,AU the pull is stronger than Newton's by ${S("v3s.20kau.canonical", "0.00001985")}$
(canonical) or ${S("v3s.20kau.alt", "0.00001789")}$ (alt). In speed that is about half as much:
$\gamma - 1 \approx {S("seal.speed20.canonical", "0.0000099")}$ or ${S("seal.speed20.alt", "0.0000089")}$. A longer
screening length gives less; an earlier calculation with {S("c6.20kau", "24")}\,pc gave ${S("c6.20kau", "0.0000081")}$.
For a moving pair the sealed reading is Newton exactly. Out to {S("v3s.30kau.canonical", "30,000")}\,AU, $\gamma - 1$ stays
below ${S("seal.bound30.canonical", "0.000023")}$: Newton, for any measurement Gaia can make. Standard gravity also
predicts $\gamma = 1$.

So a value inside the band is what the boost would give, and a value of 1 is what no boost gives. Section 4 shows why
the real answer is harder.

{fig("chart1_headline", "Chart 1. Read along each row: the dot is what Gaia DR4 read (bars: one total sigma), the shaded box is the boost the unscreened law registered, and the dashed line is Newton. The two rows are never combined.")}

\section*{{3\quad What Gaia DR4 read}}
Gaia's fourth data release (DR4) came out on 2 December 2026. The project ran its registered pipeline on
{S("dr4.npairs", "7,416")} pairs within {S("dr4.sample", "250")}\,pc of the Sun, at separations from
{S("window.bins", "2,000")} to {S("window.bins", "30,000")}\,AU.

Every measurement has an error bar, called \emph{{sigma}} ($\sigma$). The total error here adds the fit's error to the
known \emph{{systematics}}: errors that come from the method, not from chance. The registered rule needed a three-sigma gap
before it would say a theory was excluded.

\begin{{center}}
\begin{{tabular}}{{lcc}}
\toprule
 & canonical footing & alt footing \\
\midrule
$\gamma$ read & {g['canonical']} & {g['alt']} \\
error of the fit & {sf['canonical']} & {sf['alt']} \\
total error, $\sigma$ & {sb['canonical']} & {sb['alt']} \\
above Newton by & ${zN['canonical']}\,\sigma$ & ${zN['alt']}\,\sigma$ \\
below the bottom of the registered band by & ${zB['canonical']}\,\sigma$ & ${zB['alt']}\,\sigma$ \\
registered label & \textbf{{{U}}} & \textbf{{{U}}} \\
\bottomrule
\end{{tabular}}
\end{{center}}

\textbf{{What {U} means.}} The rule would have excluded the screened theory, and standard gravity with it, at $\gamma$ of
{S("dr4.canonical.excl", "1.1887")} or more (canonical) or {S("dr4.alt.excl", "1.1716")} or more (alt). It would have
excluded the boost three sigma below the band. Neither happened. On the alt footing the reading came within
{S("dr4.alt.to_screened_line", "0.25")} sigma of the first line. One of the registered robustness checks did cross it there. Separately, the pipeline cannot tell a real boost from contamination (section 4). The registered
results are archived under doi:{DOI['results']}.

\textbf{{A registered repeat.}} The project also registered a repeat on {S("cs1.n", "13,111")} different pairs, at 250 to
500\,pc. They read $\gamma$ = {S("cs1.canonical", "1.0525")} (canonical) and {S("cs1.alt", "1.0450")} (alt): again
\textbf{{{U}}} on both footings. That is {S("cs1.zN.alt", "1.6")} to {S("cs1.zN.canonical", "2.0")} sigma above Newton, and {S("cs1.z", "1.7")} to
{S("cs1.z", "2.3")} sigma below what the 250\,pc value would give there. So the repeat neither matches nor contradicts
the 250\,pc reading.

\section*{{4\quad Why a boost and contamination look alike}}
Many stars have a \emph{{hidden companion}}: another star, or a brown dwarf (a ``failed star'' too light to shine like
the Sun), orbiting near one of the two. It is too faint, or too near its star, to be seen on its own. It does two things.
It adds mass that the measurement does not count, so Newton's prediction comes out too low. And it makes its star wobble,
which adds speed. Both raise $\gamma$.

A TOY shows this (\texttt{{gamma\_toy.py}}; it is not the project's pipeline, and none of its numbers is a result). It
makes {T("x", "pairs_per_case", None)} mock pairs in each of three cases. With Newton's gravity the toy reads
$\gamma = {T("newton", "gamma_read")} \pm {T("newton", "bootstrap_error")}$. With every orbit made faster by a planted
boost of {T("x", "gamma_boost", 2)}, it reads ${T("boost", "gamma_read")} \pm {T("boost", "bootstrap_error")}$. With
Newton's gravity again, but a quarter of the pairs hiding a companion {T("x", "companion_orbit_au_lo", None)} to
{T("x", "companion_orbit_au_hi", None)}\,AU from its star, it reads ${T("companions", "gamma_read")} \pm
{T("companions", "bootstrap_error")}$. That is above 1, although gravity in this toy is exactly Newton's. The toy's
companion settings were chosen to make the effect easy to see; its size says nothing about real stars.

{fig("chart2_toy", "Chart 2 (TOY). A boost moves the whole curve to the right; hidden companions move part of it and add a long tail. One number, gamma, can come out similar for both.")}

\section*{{5\quad Clues from the follow-up work}}
After the release the project ran more analyses. Each is called a \emph{{lane}} and has a short code name, such as ARA5.
They are \emph{{post hoc}}: designed after the DR4 result was seen. Their findings are information only, and they change no
registered label. Their errors are statistical only. A lane whose own checks fail gives NO WORD: its numbers are not read
as a result. Most use $r_b$: the typical speed ratio of a group of real pairs,
divided by that of Newtonian mock pairs, minus 1. The mock pairs include Gaia's measurement errors (``Newton + Gaia
noise''). So $r_b = 0$ means Newton.

\textbf{{Clue 1: separation.}} In seven bins from {S("window.bins", "2,000")} to {S("window.bins", "30,000")}\,AU the
excess stays roughly the same: one constant, ${S("ara5.const_minus_1", "+0.044")}$, fits all seven bins (Chart 3). The
registered form of the unscreened law predicts a rise. Beyond {S("ara5.armA.rise", "7,000")}\,AU it predicts
${S("ara5.m1.canonical", "+0.151")}$ to ${S("ara5.m1.canonical", "+0.157")}$ (canonical) and
${S("ara5.m1.alt", "+0.186")}$ to ${S("ara5.m1.alt", "+0.195")}$ (alt). There the measured bins sit at
{S("ara5.measured.flat", "0.05")} to {S("ara5.measured.flat", "0.10")}; the first two bins read
${S("nz1.bin.0", "+0.0310")}$ and ${S("nz1.bin.1", "+0.0291")}$ (lanes ARA5, DR4NZ1).

\textbf{{Clue 2: below {S("sx1.range", "2,000")}\,AU.}} The excess is already there at {S("sx1.range", "300")} to
{S("sx1.range", "2,000")}\,AU: {pm("sx1.close")}. There the pull between the stars is strong, and every model predicts
Newton, the unscreened law included (lane DR4SX1).

{fig("chart3_separation", "Chart 3 (post hoc). The black dots sit above the Newton line by about the same amount in every bin; the registered unscreened law (coloured lines, one per footing) rises well above them beyond 7,000 AU.")}

\textbf{{Clue 3: star mass.}} The excess sits mostly in the lower-mass half: {pm("hc1.mass.low")}, against
{pm("hc1.mass.high")} for the higher-mass half. Comparing pairs at the same pull still leaves a difference,
{pm("hc1.h7")}. Gaia's stated errors make about {S("nz1.noise_share", "5")}\,\% of the excess (lanes DR4NZ1, DR4HC1).

\textbf{{Clue 4: fit quality.}} RUWE is a number Gaia gives each star. It grows when a single-star model fits the star's
motion badly, for example when the star wobbles. In the third of pairs with the highest RUWE the excess is
{pm("hc1.ruwe.top")}. In the cleanest third it is {pm("hc1.ruwe.bottom")}. The lane's word is
\textbf{{{W("hc1.word")}}}. Some companion tests point that way and others do not reach two sigma. No simple companion
recipe matches every pattern at once (lane DR4HC1).

{fig("chart4_splits", "Chart 4 (post hoc). The excess is large in the lower-mass half and in the least clean third, and near zero in the higher-mass half and in the cleanest third.")}

\textbf{{Clue 5: distance from us.}} Compared at the same pull and the same kind of star, pairs at
{S("wbd1.nearfar", "250")} to {S("wbd1.nearfar", "500")}\,pc carry more excess than pairs within
{S("wbd1.nearfar", "250")}\,pc: {pm("fa2.duv")}. On one fixed mix of stars it rises by {pm("td2.slope")} per
{S("td2.range", "100")}\,pc, from {S("td2.range", "100")} to {S("td2.range", "500")}\,pc (published note WBD1). Inside
{S("wbd1.nearfar", "250")}\,pc alone, the nearer and farther halves do not differ ({pm("hc1.h5")}). In $\gamma$, the
registered repeat at 250 to 500\,pc read lower, not higher (section 3).

\textbf{{Clue 6: star properties.}} The excess grows with signs of poorer Gaia measurements (faintness, colour, RUWE,
excess noise), at {S("asx1", "4.7")} to {S("asx1", "11.2")} sigma. The brightest third of pairs sits near Newton,
${S("asx1.bright", "+0.01")} \pm {S("asx1.bright", "0.009")}$ (lane ASX1). A standard population of hidden companions,
with Newton's gravity, gives about the right overall size (${S("tr1.size", "+0.091")}$ against
${S("tr1.size", "+0.086")} \pm {S("tr1.size", "0.006")}$) and a nearly flat shape. But it gives too little rise with separation
({S("tr1.close2", "2.3")} sigma) and too little excess in the farther high-RUWE pairs ({S("tr1.ruwe", "5.7")} sigma).
In $\gamma$ it puts the 250--500\,pc pairs above the nearer ones; the data show the reverse. After that population is taken
out, the 250\,pc $\gamma$ is still {S("tr1.resid", "2.1")} to {S("tr1.resid", "2.3")} sigma above what it predicts (lane
DR4TR1, whose own word is NO WORD: three of its checks failed).

\section*{{6\quad Precision is not the problem}}
Two more post hoc lanes asked how precisely $\gamma$ could be measured at all.

The first (DR4PG1) used {S("pg1.npairs", "49,612")} pairs. If each pair's Newtonian behaviour were known exactly from its
own mock skies, no method could measure $\gamma$ better than $\pm{S("pg1.bound", "0.0083")}$ (canonical) or
$\pm{S("pg1.bound", "0.0084")}$ (alt). The registered fit, on {S("dr4.npairs", "7,416")} pairs, has an error of
{sf['canonical']}. But on mock skies of Newtonian pairs with hidden companions, this lane's method read a boost of
A\,=\,${S("pg1.comp_A", "+0.57")}$ on its own scale. By the lane's rule, $\gamma = 1 + {S("pg1.tp6_scale", "0.0725")}\,A$,
that is about ${S("pg1.comp_bias_gamma", "+0.041")}$ in $\gamma$ (our conversion, canonical). ``That bias is five times the
statistical error,'' the lane writes. Its model also failed to describe the real data, so every reading of that lane is
\textbf{{{W("pg1.word").strip("*")}}}, and none of its values is a measurement.

The second (DR4PG2) built a model of hidden companions pair by pair. On mock skies of Newtonian pairs with companions, the
earlier method read a false boost of ${S("pg2.old", "+3.12")}$ to ${S("pg2.old", "+3.58")}$ sigma; the new model read
${S("pg2.new", "-0.19")}$ to ${S("pg2.new", "-0.30")}$ sigma. So the companion part works on mock skies. The boost part does
not yet: with a planted boost and no companions it read the boost {S("pg2.low_pct_range", str(lowpct[0]))} to
{S("pg2.low_pct_range", str(lowpct[1]))}\,\% too low, and with both a boost and companions
{S("pg2.tc_low_pct_range", str(tclow[0]))} to {S("pg2.tc_low_pct_range", str(tclow[1]))}\,\% too low. Its fit to the real
pairs is untested. Its rule, fixed in advance, allowed no run on the real data: \textbf{{{W("pg2.word").strip("*")}}}. The
boost shapes it tried are the pipeline's shape at a smaller size, $\gamma$ = {S("tp6.def", "1.0725")} (canonical) or
{S("tp6.def", "1.0900")} (alt), called the ``slight boost'', and the unscreened law, called the ``bare law''.

So counting more pairs is not what limits the answer. Modelling is: both the hidden companions and the shape of the boost
itself.

{fig("chart5_precision", width="0.9\\linewidth", caption="Chart 5 (post hoc; mock skies, except the registered fit error). A: the counting limit is small next to the companion bias. B: the per-pair companion model removes the false signal. C: it still reads a planted boost too low.")}

\section*{{7\quad Two readings, side by side}}
Here are the two readings, at equal strength. Neither is preferred.\par
\textbf{{(a) A real boost.}} Gravity between the two stars is stronger than Newton's.\par
\textbf{{(b) Hidden companions and other contamination.}} Gravity is Newton's. Unseen companions, measurement flaws, chance
alignments (two unrelated stars that only look near each other on the sky), or a different mix of orbit shapes from the one the mock
pairs assume make some pairs look faster. (Flat instead of thermal orbit shapes moves $r_b$ by about
{S("sx1.ecc", "0.12")}, lane DR4SX1.)

\begin{{center}}\small
\begin{{tabularx}}{{\linewidth}}{{>{{\raggedright\arraybackslash}}p{{2.6cm}}>{{\raggedright\arraybackslash}}X>{{\raggedright\arraybackslash}}X}}
\toprule
clue & what (a) says & what (b) says \\
\midrule
$\gamma$ above 1 by two to three sigma & expected; a little below the band, within its error & expected; companions can only raise $\gamma$ \\
flat in separation (1) & not expected for the registered form, which rises; a flat boost needs another form & expected: a standard companion population is nearly flat; but it gives too little rise; and it leaves the 250\,pc $\gamma$ {S("tr1.resid", "2.1")} to {S("tr1.resid", "2.3")} sigma too high \\
excess below {S("sx1.range", "2,000")}\,AU (2) & not expected: every model predicts Newton there & expected; but the standard population puts too much there (${S("tr1.close2", "+0.069")}$ against ${S("tr1.close2", "+0.046")}$) \\
lower-mass pairs (3) & partly expected: lighter pairs feel a weaker pull; a difference remains at the same pull & expected if fainter stars hide companions more easily; but a radial-velocity test (speed towards or away from us) points the other way, though it sees only very fast wobbles in the lower-mass half \\
fit quality and star properties (4, 6) & not expected: gravity does not know a star's measurement quality & expected: a wobbling star has a high RUWE; but the standard population puts too little in the far high-RUWE pairs ({S("tr1.ruwe", "5.7")} sigma), and in $\gamma$ the fainter half does not read higher \\
distance from us (5) & not expected: gravity does not depend on our distance; and in $\gamma$ the farther repeat read lower & expected for $r_b$, since companions are harder to see far away; not expected in $\gamma$, where the farther repeat read lower; a provisional companion model (no word: its check failed) makes {S("wbd1.comp_share", "44")} $\pm$ {S("wbd1.comp_share", "8")}\,\% of the $r_b$ difference ({S("td1.range", "34")} to {S("td1.range", "63")}\,\% across its range) \\
\bottomrule
\end{{tabularx}}
\end{{center}}

Counting clues is not a measurement. The clues are post hoc, some are weak, and the companion population is not known
well enough to say how much of the excess it makes. Each reading has clues that do not fit it.

\section*{{8\quad What would decide it}}
\begin{{itemize}}[leftmargin=1.4em,itemsep=2pt]
\item \textbf{{A model of companions and of the boost that passes every mock-sky test}}, and is then fitted to the real
pairs. A lane on this is running. Nothing from it is reported here.
\item \textbf{{Gaia's epoch astrometry}}: the separate position measurements behind each star's motion. They can reveal a
hidden companion star by star, so that contaminated pairs can be set aside. A run is in progress. Nothing from it is
reported here.
\item \textbf{{A later Gaia release}}, with a longer time span and better measurements.
\end{{itemize}}
The answer is not in yet.

What would each outcome mean for the project? Suppose $\gamma$ settles inside the band, in pairs known to be clean. That is
the boost the unscreened law registered, and not what the screened theory predicts. Suppose $\gamma$ settles at 1. That is
what the screened theory, and standard gravity, predict.

\section*{{Run it yourself}}
Every chart can be redrawn, and the toy re-run, with the Python files that come with this explainer (Python 3, numpy and
matplotlib; see the README). \texttt{{gamma\_toy.py}} runs the TOY above. \texttt{{gamma\_from\_pairs.py}} measures $\gamma$,
simply, from any table of pairs; it is not the registered pipeline and will not reproduce the registered numbers.
\texttt{{gex1\_charts.py}} draws the charts from the small tables in \texttt{{data/}}. \texttt{{gex1\_sources.py}} (it needs
a copy of the project's repository) shows the file and line each quoted number came from, at a pinned commit
(\texttt{{{FJ['origin_main']}}}).

\section*{{Sources}}
{{\small\raggedright
Registered DR4 reading: the release-day outcome map (\texttt{{dr4\_push\_2026\_11\_05/}}) and lane DR4CS1 (the repeat).
Registered band: \texttt{{prep\_2026/gaia\_dr4\_prep/}}. Screened prediction: lanes CQ2
(\texttt{{cq\_lanes\_2026\_11\_04/}}) and C6 (\texttt{{covariant\_push\_2026\_10\_22/}}). Post hoc lanes: ARA5, DR4NZ1, DR4HC1,
DR4SX1, ASX1, DR4TR1 (\texttt{{closure\_2026\_12\_03/}}); DR4FA2, DR4TD1, DR4TD2, DR4PG1, DR4PG2
(\texttt{{closure\_2026\_12\_04/}}). Published notes: ``{W("title.first1")}'' (doi:{DOI['first1']}); ``{W("title.xa1")}
\dots'' (doi:{DOI['xa1']}); ``{W("title.wbd1")} \dots'' (doi:{DOI['wbd1']}). Every number's file and line is in
\texttt{{data/facts.json}}.\par}}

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
r = subprocess.run(["nice", "-n", "17"] + SANDBOX + ["tectonic", "--only-cached", TEX], cwd=HERE, capture_output=True, text=True,
                   env=dict(os.environ, SOURCE_DATE_EPOCH="1796428800"))   # 2026-12-05 00:00 UTC: a reproducible PDF
log = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
open(os.path.join(HERE, "work", "tectonic.log") if os.path.isdir(os.path.join(HERE, "work")) else os.devnull, "w").write(log)
if r.returncode != 0 or not os.path.isfile(os.path.join(HERE, PDF)):
    P(log[-2000:]); finish("BUILD: FAILED (tectonic, offline cache)", 1)
info = subprocess.run(["pdfinfo", PDF], cwd=HERE, capture_output=True, text=True).stdout
npages = int(re.search(r"Pages:\s+(\d+)", info).group(1))
P(f"PDF: {PDF} ({npages} pages), tectonic offline (sandbox denies network), exit 0")
if not 5 <= npages <= 8: finish(f"BUILD: FAILED (PDF has {npages} pages; 5 to 8 wanted)", 1)

# ---------------------------------------------------------------- Zenodo metadata (creators and licence as WBD1 sets them)
wb = FJ["wbd1_meta"]                          # read from WBD1's committed metadata by gex1_sources.py
if len(wb["relation"]) != 1 or len(wb["resource_type"]) != 1: finish("BUILD: FAILED (WBD1 uses more than one relation type)", 1)
DESC = ("<p><b>Explainer for a general reader. AI-assisted research programme; not peer reviewed. No new measurement: every "
        "data number is quoted from the project's committed files, and the simulation is a toy. The registered Gaia DR4 "
        f"wide-binary label is {U} on both footings (canonical and alt, never pooled). kappa = 1/2 is FITTED.</b></p>"
        "<p>gamma compares the speed of a wide binary star pair with the speed Newton's gravity predicts; Newton gives "
        "gamma = 1. The registered pipeline reports gamma as the boost a fixed shape reaches at the weakest pulls. The "
        "project's galaxy law, used unscreened, registered a band before the data "
        f"({band['canonical'][0]}-{band['canonical'][1]} canonical, {band['alt'][0]}-{band['alt'][1]} alt); its adopted "
        "screened theory predicts Newton. On Gaia DR4 the registered pipeline read gamma-hat "
        f"{g['canonical']} (sigma {sb['canonical']}, {zN['canonical']} sigma above Newton) on the canonical footing and "
        f"{g['alt']} (sigma {sb['alt']}, {zN['alt']} sigma) on the alt footing: label {U}. A registered repeat on "
        f"{S('cs1.n', '13,111')} pairs at 250-500 pc read {S('cs1.canonical', '1.0525')} / {S('cs1.alt', '1.0450')}, also {U}. "
        "The explainer says what that means, why a real boost and hidden companions look alike, and what the post hoc "
        "analyses found (information only): the excess is roughly constant over 2,000-30,000 AU, already present below "
        "2,000 AU, and larger in lower-mass pairs, in pairs with poorer Gaia fit quality and, at matched acceleration, in "
        "pairs farther from us (in gamma the registered repeat at 250-500 pc read lower, also UNDECIDED). Counting "
        "statistics are not the limit; modelling the hidden companions and the boost's shape is: a per-pair companion "
        "model works on mock skies, the boost step still reads low, and its fit to real pairs is untested. Two readings, "
        "a real boost and Newtonian pairs with hidden companions and other contamination, are set out at equal strength, "
        "each with the clues that do not fit it; neither is preferred. The answer is not in yet.</p>"
        "<p>Files: the PDF (with five charts) and an archive with a reader's README, the Python files (a toy simulation, "
        "a simplified gamma estimator that is not the registered pipeline, and the chart, source, build and audit scripts, "
        "the last three needing the project's repository or its TeX set-up) and the small data tables with the file and "
        "line of every number.</p>"
        "<p>Project bookkeeping line: kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. "
        "Adopts nothing.</p>")
META_D = {"metadata": {"upload_type": wb["upload_type"], "publication_type": wb["publication_type"], "language": "eng",
                       "title": "The Question Is \u03b3: what Gaia DR4 wide binaries can and cannot yet say", "version": "1.0",
                       "creators": wb["creators"], "description": DESC,
                       "keywords": ["wide binaries", "Gaia DR4", "gravity", "explainer", "hidden companions", "simulation"],
                       "license": wb["license"],
                       "related_identifiers": [{"identifier": DOI[k], "relation": wb["relation"][0],
                                                "resource_type": wb["resource_type"][0]} for k in ("first1", "xa1", "wbd1")]},
          "built_from": {"creators_license": wb["source"], "pin": FJ["origin_main"],
                         "record": "NEW standalone record (not a new version of any other record)", "status": "built by gex1_build.py; deposit status is kept in the kit README, outside the archive"}}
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
