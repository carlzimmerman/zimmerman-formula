#!/usr/bin/env python3
"""wbn1_build.py -- build the WBN1 results note (PDF), its Zenodo metadata and its archive.

Builds the note's PDF, the metadata and the archive; it uploads nothing.

    nice -n 17 python3 -B wbn1_build.py

Reads data/facts.json (written by wbn1_sources.py) and charts/*.pdf (drawn by wbn1_charts.py). Every number in the note's
text is a TeX macro generated here from facts.json: N(key, form) accepts only a form that facts.json lists for that fact,
and writes the macro into WBN1_facts_macros.tex with the fact's source path:line beside it. No number is typed into the
text. Writes:
    WBN1_facts_macros.tex                    the generated macros (one per quoted number)
    WBN1_dr4_wide_binaries_three_days_after_release_2026.tex / .pdf   the note (tectonic, its local cache, network denied)
    WBN1_zenodo_metadata.json                the deposit metadata (creators, upload type and licence as GEX1 sets them)
    WBN1_archive_2026.zip                    the reader's README, the scripts, data/, charts/ and the pre-registration's
                                             files verbatim (fixed timestamps, sorted names)
    WBN1_archive_manifest.json               sha256 of the PDF, the archive and each archived file; git blob and commit of
                                             each verbatim pre-registration file
    WBN1_build.out                           the log; ends "BUILD: FINAL" only if every step passed
If tectonic is not available offline the build stops; it installs nothing.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import hashlib, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = "WBN1_dr4_wide_binaries_three_days_after_release_2026.tex"; PDF = TEX.replace(".tex", ".pdf")
MAC = "WBN1_facts_macros.tex"
ZIP = "WBN1_archive_2026.zip"; META = "WBN1_zenodo_metadata.json"; MANI = "WBN1_archive_manifest.json"
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]
ARCHIVE_FILES = ["README_FOR_READERS.md", "wbn1_sources.py", "wbn1_charts.py", "wbn1_build.py", "wbn1_audit.py", MAC]
TITLE = ("Gaia DR4 wide binaries, three days after release: an injection audit, a companion fit without pair velocities, "
         "companion fingerprints, what a missing RUWE means, and a pre-registered epoch-RV veto")
LOG = []


def P(s=""):
    print(s, flush=True); LOG.append(s)


def finish(last, code):
    P(last); open(os.path.join(HERE, "WBN1_build.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)


FJ = json.load(open(os.path.join(HERE, "data", "facts.json")))
FACT, SHOW, GIT = FJ["facts"], FJ["show"], FJ["git"]
MACROS = {}


def mname(key, form):
    h = hashlib.sha1(f"{key}|{form}".encode()).hexdigest()[:8]
    return "\\Q" + "".join("abcdefghijklmnop"[int(c, 16)] for c in h)


def N(key, form):
    """A quoted number: one of the forms facts.json lists for the fact, printed through a generated macro."""
    if form not in SHOW.get(key, []):
        finish(f"BUILD: FAILED (form {form!r} is not listed for fact {key})", 1)
    m = mname(key, form)
    MACROS[m] = (key, form)
    return m + "{}"


def D(key, form):
    """The same check for the plain-text metadata description (no macros there)."""
    if form not in SHOW.get(key, []):
        finish(f"BUILD: FAILED (description form {form!r} is not listed for fact {key})", 1)
    return form


def pm(key, a, b):
    return f"{N(key, a)}\\,$\\pm$\\,{N(key, b)}"


def fig(name, caption, width="0.97\\linewidth"):
    return (f"\\begin{{figure}}[htbp]\\centering\\includegraphics[width={width}]{{charts/{name}.pdf}}\\\\[2pt]\n"
            f"\\parbox{{0.95\\linewidth}}{{\\small\\textit{{{caption}}}}}\\end{{figure}}\n")


def ref(f): return f"\\S\\,{f}"


U = "UNDECIDED"
assert FACT["dr4.canonical.label"]["text"].endswith(U) and FACT["dr4.alt.label"]["text"].endswith(U)
g = {"canonical": N("dr4.canonical.gamma", "1.1375"), "alt": N("dr4.alt.gamma", "1.1575")}
sf = {"canonical": N("dr4.canonical.sigma_fit", "0.0475"), "alt": N("dr4.alt.sigma_fit", "0.0487")}
sb = {"canonical": N("dr4.canonical.sigma_b", "0.0629"), "alt": N("dr4.alt.sigma_b", "0.0572")}
zN = {"canonical": N("dr4.canonical.z_newton", "+2.19"), "alt": N("dr4.alt.z_newton", "+2.75")}
NP = N("dr4.npairs", "7,416")
AUTHOR = FACT["gex1.author"]["text"]
ACK = FACT["gex1.ack"]["text"]
LIC = FJ["gex1_meta"]["license"]
DOI = {k: FACT[f"doi.{k}"]["text"] for k in ("gex1", "first1", "xa1", "wbd1")}
DOI["results"] = FACT["dr4.results_doi"]["text"]
G = lambda k, part: N(k, GIT[k]["commit"] if part == "h" else GIT[k]["time"][11:19])


def tia_row(name, key, share, mass, mc, sdc, ma, sda, word):
    return (f"{name} & {N(key, share)}\\,\\% & {N(key, mass)} & {N(key, mc)} ({N(key, sdc)}) & {N(key, ma)} ({N(key, sda)}) & {word} \\\\")


BODY = rf"""
\begin{{abstract}}
\noindent The registered Gaia DR4 wide-binary reading is $\hat\gamma = {g['canonical']}$ (total $\sigma$ {sb['canonical']}) on the
canonical footing and {g['alt']} ({sb['alt']}) on the alt footing, on {NP} pairs. Its label is \textbf{{{U} on both footings}},
and nothing in this note changes it. The note reports six post hoc analyses and one pre-registration, all run on 5 December
2026. (1) A blind injection audit through the registered pipeline: Newtonian skies read {N("tia.p0v", "0.9930")} /
{N("tia.p0v", "0.9923")}, a planted {N("tia.tb", "1.10")} is read back, and companion populations whose veto rates match DR4's read
{N("tia.plo", "1.020")} to {N("tia.pc", "1.039")}, short of the registered value by {N("tia.short", "0.10")} to
{N("tia.short", "0.14")} ({N("tia.short", "1.6")} to {N("tia.short", "2.4")} total $\sigma$); populations that do reach it make the
registered vetoes remove {N("tia.veto", "43")} to {N("tia.veto", "58")}\,\% of pairs where DR4's removed {N("tia.veto", "19")}\,\%;
the orbit-to-RUWE response and threshold listing rule behind these populations were later found not to fit DR4's pair-velocity-free observables (section 3), while the known answers carry no companions and do not depend on them. (2) A more flexible fit of the companion
population to {N("tia2.nshares", "22")} shares that involve no pair velocity failed its held-out check ({N("tia2.ppc3", "9")} of
{N("tia2.nchecked", "26")} shares and flow numbers beyond {N("tia2.nine", "3")}\,$\sigma$), so by its frozen rule no $\hat\gamma$ was formed. (3) Split tests that carry a companion fingerprint read at about the size a companion model predicts in three of four tests with
power; a boost cancels in such differences. (4) The escape-speed edge sits beyond the central companion model under every
eccentricity law tried (under the central measured law the edge's known answer failed, so its word there is NO WORD), while its near-minus-far difference, noticed after the data were seen, reads as companions predict; no
single reading reproduces every statistic. (5) In the project's DR4 extracts a RUWE is missing for {N("rw.missing", "10")} to
{N("rw.missing", "16")}\,\% of stars, as DR4's data model prescribes for astrometry from modules other than AGIS (non-single-star,
crowded-field and environment solutions): {N("rw.nss", "68")}\,\% of listed astrometric non-single-star candidate components lack
one, against {N("rw.nss", "6.9")}\,\%, and such stars carry ipd\_frac\_multi\_peak $=0$ by DR4's definition, so an ipd cut cannot
act on them. (6) Two per-pair companion models failed their own mock calibration, so no per-pair $\gamma$ exists. (7) An
epoch radial-velocity stability veto was frozen, with its scorer, before any epoch radial velocity was fetched or read (the
owner's approval to fetch preceded the criteria by five minutes); its forecast separates the registered-size boost from DR4-rate
companions by $S = {N("rv.res.sep", "1.90")}$ / {N("rv.res.sep", "2.82")} (about {N("rv.res.ceiling", "2.0")} / {N("rv.res.ceiling", "3.0")}
at the archive's ceiling) and has no power against the high companion corner ({N("rv.res.sep", "0.32")} / {N("rv.res.sep", "0.49")}). Two readings, a
gravity boost at low acceleration and unrecognised companions with measurement effects, are given at equal strength
throughout.
\end{{abstract}}

\section*{{1\quad Where things stood [REGISTERED]}}
\textbf{{What was done.}} On the release day of Gaia DR4 (2 December 2026) the project ran its registered wide-binary pipeline,
fixed in writing before the data, on {NP} pairs within {N("dr4.sample", "250")}\,pc. The pipeline reports $\hat\gamma$, the
asymptotic velocity boost of a declared shape: $\hat\gamma = 1$ is Newton. The registered boost templates come from the
project's own acceleration law, on two footings (canonical and alt: two calibrations of its acceleration scale, always
reported side by side and never pooled), whose constants $\kappa = 1/2$ and {N("standing.line", "5.41")} are FITTED. The record's verdict page gives the project's currently
adopted form (``form B'') and standard gravity both predicting {N("vp.formb", "1.000")} for these pairs, so a reading of 1 is what
both give; the registered boost templates are those of the unscreened law.

\textbf{{The numbers.}}
\begin{{center}}\small
\begin{{tabular}}{{lcc}}
\toprule
 & canonical & alt \\
\midrule
$\hat\gamma$ & {g['canonical']} & {g['alt']} \\
fit error & {sf['canonical']} & {sf['alt']} \\
total error $\sigma$ (fit and systematics) & {sb['canonical']} & {sb['alt']} \\
above Newton, in total $\sigma$ & {zN['canonical']} & {zN['alt']} \\
registered label & \textbf{{{U}}} & \textbf{{{U}}} \\
\bottomrule
\end{{tabular}}
\end{{center}}
The registered rule needed a {N("dr4.three_sigma", "3")}-$\sigma$ gap before it would exclude anything; none was reached. A
registered repeat on {N("cs1.n", "13,111")} different pairs at {N("cs1.range", "250")} to {N("cs1.range", "500")}\,pc read
{N("cs1.canonical", "1.0525")} (canonical) and {N("cs1.alt", "1.0450")} (alt), again {U} on both footings: {N("cs1.zNa", "+1.63")} to
{N("cs1.zN", "+2.00")}\,$\sigma$ above that shell's own Newton reference and {N("cs1.z", "1.7")} to {N("cs1.z", "2.3")}\,$\sigma$ below
what the {N("dr4.sample", "250")}\,pc value would give there. Neither ``replicated'' nor ``not replicated'' was reached. The
registered results are archived under doi:{DOI['results']}.

\textbf{{Its limits, and the two readings.}} A $\hat\gamma$ above 1 is what a gravity boost at low acceleration gives. It is
also what unrecognised companions give: a hidden companion adds mass the Newtonian prediction does not count and makes its star
wobble. The pipeline cannot tell these apart by $\hat\gamma$ alone. Everything below is about that question. Sections
2 to 7 are post hoc (designed after the DR4 reading was seen) and information only; section 8 is a pre-registration
whose test has not been run.

\section*{{2\quad A blind injection audit through the registered pipeline [POST HOC (information only)]}}
\textbf{{What was done.}} Lane DR4TIA1 replaced every relative velocity of the {NP} registered pairs by a Newtonian orbit, added
Gaia-like noise from each star's own covariance, injected hidden companions from stated populations, ran the registered cuts
and vetoes, and read each sky through a byte copy of the registered pipeline (checked to print the registered numbers on the
registered input). The injected outputs were written before they were compared; one smoke-test sky of P-C (veto share {N("tia.smoke", "0.308")})
was seen before the blind run. The registration itself made this test
information only: it changes no systematic error, band or verdict.

\textbf{{Known answers.}} {N("tia.p0", "32")} Newtonian skies without companions read {pm("tia.p0v", "0.9930", "0.0072")}
(sd over skies {N("tia.p0v", "0.0407")}) canonical and {pm("tia.p0v", "0.9923", "0.0072")} (sd {N("tia.p0v", "0.0405")}) alt; no
Newtonian sky reached the registered reading (largest {N("tia.p0max", "1.060")} / {N("tia.p0max", "1.050")}). A planted boost of
{N("tia.tb", "1.10")} with no companions read back {pm("tia.tb", "1.109", "0.010")} and {pm("tia.tb", "1.111", "0.005")}.

\begin{{center}}\small
\begin{{tabular}}{{lccccl}}
\toprule
population & pairs with a & hidden mass & $\hat\gamma$ canonical & $\hat\gamma$ alt & lane's word \\
 & companion & per pair (M$_\odot$) & mean (sd) & mean (sd) & \\
\midrule
{tia_row("P-LO (low corner)", "tia.plo", "12", "0.049", "1.020", "0.044", "1.022", "0.041", "FALL SHORT")}
{tia_row("P-DR4 (DR4 rate)", "tia.pdr4", "15", "0.056", "1.027", "0.046", "1.027", "0.041", "FALL SHORT")}
{tia_row("P-C (central)", "tia.pc", "20", "0.074", "1.037", "0.033", "1.039", "0.038", "FALL SHORT")}
{tia_row("P-HI (high corner)", "tia.phi", "40", "0.134", "1.113", "0.053", "1.115", "0.051", "NO WORD")}
{tia_row("T2 (twice central)", "tia.t2", "51", "0.221", "1.195", "0.053", "1.200", "0.046", "NO WORD")}
\bottomrule
\end{{tabular}}
\end{{center}}

\textbf{{The numbers.}} The three populations whose veto counts match DR4's within a factor 2 read {N("tia.plo", "1.020")} to
{N("tia.pc", "1.039")} and fall short of the registered value by {N("tia.short", "0.10")} to {N("tia.short", "0.14")}, that is
{N("tia.short", "1.6")} to {N("tia.short", "2.4")} registered total $\sigma$; {N("tia.short", "0")} to {N("tia.short", "3")}\,\% of
their skies reach it. The P-DR4 companion fraction was scaled to DR4's own RUWE rate on candidate pairs whose two stars both
have a RUWE ({N("tia.built", "1,103")} of {N("tia.built", "11,060")}, sf {N("tia.pdr4", "0.79")}). The two populations that reach
the registered value (P-HI, T2) make the registered vetoes remove {N("tia.veto", "43")}\,\% and {N("tia.veto", "58")}\,\% of the
pairs reaching the veto stage, where DR4's vetoes removed {N("tia.veto", "19")}\,\% of the real candidates; the passing
populations remove {N("tia.pass", "24")} to {N("tia.pass", "31")}\,\%. Their word is therefore NO WORD (veto counts fail). T2 is
also the population the frozen rule would have called P-DR4: the frozen target was mostly missing-RUWE removals, and read literally
it gives sf {N("tia.frozenrule", "2.01")}, which is T2, which reaches the registered value; the lane's departure D2 re-targeted P-DR4
on pairs whose two stars have a RUWE (sf {N("tia.pdr4", "0.79")}). The veto check behind both NO WORDs is, in the lane's words,
``{FACT["tia.coarse"]["text"]}'', and the model's ipd, triple and parallax-consistency rows are ``{FACT["tia.notlike"]["text"]}''
with DR4's counts.

\textbf{{The patterns.}} In the seven separation bins P-DR4 and P-LO match the data's profile ($\chi^2$
{N("tia.chi2", "9.7")} and {N("tia.chi2", "6.3")} against a limit of {N("tia.chi2", "14.37")}); P-C just misses
({N("tia.chi2", "16.3")}). The shortfall in $\hat\gamma$ comes from the contrast between the weakest-pull bins and the anchor
bins that the fit reads, not from the overall level. Every companion population puts more excess in the heavier mass half; the
data put it in the lighter half ({N("tia.mass", "+0.077")} against {N("tia.mass", "+0.012")}; $z$ {N("tia.massz", "-5.9")} to
{N("tia.massz", "-19")} for the heavy half). The data's excess sits in the top RUWE third ({N("tia.ruwe", "+0.108")}, against
{N("tia.ruwe", "+0.015")} and {N("tia.ruwe", "+0.024")} in the lower two); the populations spread theirs evenly (lower-third
$z$ {N("tia.ruwez", "-1.8")} to {N("tia.ruwez", "-11")}). The fit's scale factor $\kappa$ (its normalisation) reads
{N("tia.kdata", "0.993")} / {N("tia.kdata", "0.987")} on the data, and {N("tia.kpop0", "1.050")} (P-DR4), {N("tia.kpop", "1.063")}
(P-C), {N("tia.kpop", "1.032")} (P-LO), {N("tia.kpop", "1.122")} (P-HI) and {N("tia.kpop", "1.169")} (T2) on companion skies:
the skies that reach the registered $\hat\gamma$ do it with a $\kappa$ {N("tia.kwin", "0.12")}--{N("tia.kwin", "0.18")} above the
data's, outside the registration's {N("tia.kwin", "0.95")}--{N("tia.kwin", "1.05")} window, because companions raise the anchor
bins too.

{fig("chart1_injection", "Chart 1 (post hoc). Each row is one injected population (mean over skies; bars: sd over skies), canonical footing in dark blue circles, alt in orange squares. The solid and dashed vertical lines are the registered DR4 readings. Hollow markers: populations whose veto counts fail (NO WORD).")}

\textbf{{Its limits, as the lane states them.}} ``{FACT["tia.prov"]["text"]} {FACT["tia.prov2"]["text"]}'' Only the
companion fraction was taken from DR4; the period, eccentricity and mass-ratio shapes were not ({FACT["tia.notbuilt2"]["text"]}),
because no orbital column was on disk. A population with more companions where the vetoes cannot see them (long periods, faint
companions, low-mass primaries) was not tried, and {N("tia.limit", "1.6")}--{N("tia.limit", "2.4")} total $\sigma$ is not a large
distance. The registered sample has no pairs below 2\,kAU, so that range was not evaluated. ``{FACT["tia.cannot"]["text"]}''
The populations were run through the record's detector model. Lane DR4TIA2 (section 3) built a more flexible version of it.
It keeps the same orbit-to-RUWE response and the same rule that a star is listed as a binary only when its RUWE excess
crosses a threshold. It adds DR4RW1's measured single-star core, missing RUWE as DR4's data model prescribes, and free
RUWE gain, listing threshold and ipd efficiency. Even so, no population reproduced DR4's pair-velocity-free observables:
DR4 lists binaries that keep single-star astrometry, and it lists far more bright binaries than the model can make
({N("tia2.p.astroG0", "0.176")} against {N("tia2.p.astroG0", "0.061")}). The shortfall of {N("tia.short", "1.6")}--{N("tia.short", "2.4")}\,$\sigma$
and the veto-count words rest on that shared response and listing rule (and on a cruder core with no missing RUWE). The
known answers have no companions and do not depend on them: Newtonian skies read near 1, and a planted boost is read back.

\textbf{{Two readings.}} \emph{{A boost:}} companion populations that match DR4's veto counts fall short by {N("tia.short", "1.6")}
to {N("tia.short", "2.4")}\,$\sigma$, and the data's excess sits where these companions put less (light half) with a $\kappa$ where
companion skies do not sit. \emph{{Companions and measurement effects:}} the shortfall is modest, the populations and detector
model are provisional, and a population whose extra companions are invisible to RUWE, NSS and ipd at DR4's depth, which this
model cannot make, was not tried; the data's top-RUWE concentration is itself a sign of something a single-star model misses.

\section*{{3\quad A companion fit without pair velocities: the detector model does not fit [POST HOC (information only)]}}
\textbf{{What was done.}} Lane DR4TIA2 was frozen to ``{FACT["tia2.design"]["text"]}'': fit a companion population, with
section 2's orbit-to-RUWE response and listing rule, DR4RW1's core and blend, the data model's missing RUWE and three free
detector nuisances (gain, listing threshold, ipd efficiency; D1), to {N("tia2.nshares", "22")} shares that involve no pair velocity (missing RUWE, RUWE tails and ipd by
magnitude, DR4's astrometric listing, the DR3-to-DR4 motion change, the photometric ridge), check the fit on a held-out half,
and only then predict $\hat\gamma$ once. An audit checks that no fitting or checking code forms or reads any pair motion
(\texttt{{tia2v\_audit.py}} passes), and both planted twins (a planted token and a planted import) make it fail. The candidates
were rebuilt from per-star columns: the registered flow is reproduced exactly ({N("tia2.rebuild", "13,141")}), the mass range
leaves {N("tia2.rebuild", "13,131")}, split into a fit half of {N("tia2.fithalf", "6,650")} and a held-out half of
{N("tia2.held", "6,481")} pairs.

\textbf{{The fit.}} {N("tia2.bank", "16,000")} mocks give $\chi^2_{{\min}} = {N("tia2.chi2", "138")}$ for {N("tia2.dof", "15")}
degrees of freedom ({N("tia2.nshares", "22")} shares, {N("tia2.npar", "7")} parameters), an effective sample size of {N("tia2.ess", "7.3")}, and one detector nuisance at its prior wall. The fit
pulls toward many companions (a fraction scale of about {N("tia2.sf", "1.8")} against the record's central 1), but these are a
misfitting model's preferences, not a measured population, and the note prints no table of them.

\textbf{{The held-out check:}} {N("tia2.ppc3", "9")} of {N("tia2.nchecked", "26")} shares and flow numbers lie beyond {N("tia2.nine", "3")}\,$\sigma$.
The lane's files print {N("tia2.err.shares", "25")} shares, {N("tia2.err.dof", "18")} degrees of freedom and {N("tia2.err.n", "29")} checked
quantities; an erratum beside the lane ({G("git.tia2err", "h")}) gives the counts used here, which this note recomputes from the
lane's own check output and share list.
\begin{{center}}\small
\begin{{tabular}}{{lccc}}
\toprule
held-out share & real & predicted & $z$ \\
\midrule
astrometric listing left after the ipd cut (pairs) & {N("tia2.p.astro", "0.041")} & {N("tia2.p.astro", "0.000")} & {N("tia2.p.astro", "+8.2")} \\
astrometric listing, $G<{N("tia2.p.astroG0", "12.5")}$ & {N("tia2.p.astroG0", "0.176")} & {N("tia2.p.astroG0", "0.061")} & {N("tia2.p.astroG0", "+6.1")} \\
RUWE replaced by the data model, $G<{N("tia2.p.missG0", "12.5")}$ & {N("tia2.p.missG0", "0.132")} & {N("tia2.p.missG0", "0.049")} & {N("tia2.p.missG0", "+5.7")} \\
lifted $\geq {N("tia2.p.R75", "0.75")}$\,mag above the ridge & {N("tia2.p.R75", "0.100")} & {N("tia2.p.R75", "0.053")} & {N("tia2.p.R75", "+4.4")} \\
RUWE $\geq {N("tia2.p.t25", "2.5")}$, two magnitude bins & {N("tia2.p.t25", "0.029")} / {N("tia2.p.t25", "0.044")} & {N("tia2.p.t25", "0.011")} / {N("tia2.p.t25", "0.019")} & {N("tia2.p.t25", "+4.1")} / {N("tia2.p.t25", "+3.8")} \\
DR3-to-DR4 motion change, two thresholds & {N("tia2.p.S", "0.092")} / {N("tia2.p.S", "0.061")} & {N("tia2.p.S", "0.132")} / {N("tia2.p.S", "0.086")} & {N("tia2.p.S", "-4.0")} / {N("tia2.p.S", "-3.7")} \\
RUWE $\geq {N("tia2.p.t115", "1.15")}$, bright bin & {N("tia2.p.t115", "0.069")} & {N("tia2.p.t115", "0.101")} & {N("tia2.p.t115", "-3.5")} \\
\bottomrule
\end{{tabular}}
\end{{center}}
In the lane's words: ``{FACT["tia2.threshold"]["text"]}'', so every listed mock star fails the RUWE cut first, whereas ``Real DR4
lists astrometric binaries [\dots] that KEEP single-star astrometry at RUWE $<$ {N("tia2.keep", "1.4")}''; and ``{FACT["tia2.bright"]["text"]}'' The
motion-change shares are over-predicted, echoing DR4TS1's {FACT["tia2.ts1"]["text"].replace("615", N("tia2.ts1", "615")).replace("240", N("tia2.ts1", "240"))}.
The lane's word on both footings is \textbf{{NO WORD (THE DETECTOR MODEL DOES NOT FIT)}}. By its frozen rule the third stage did
not run: no sky was drawn and no $\hat\gamma$ was formed.

\textbf{{What each observable sees.}} RUWE and the astrometric listing see periods of $\log P = {N("tia2.see1", "1.5")}$--{N("tia2.see1", "4.5")}\,d
(about 1 month to {N("tia2.see1", "90")}\,yr); the motion change {N("tia2.see2", "2.0")}--{N("tia2.see2", "5.0")} (about
{N("tia2.see2", "0.3")}--{N("tia2.see2", "270")}\,yr); the ridge any unresolved period, for mass ratios $q \geq {N("tia2.see3", "0.7")}$
only; resolved companions ($\log P \geq {N("tia2.see4", "6.0")}$, with $G_2 < {N("tia2.see4", "20")}$) are removed by the selection; and $\log P$
{N("tia2.see5", "4.5")}--{N("tia2.see5", "6.0")} only by an ipd rule that DR4RW1 could not calibrate and the fit mostly switched off.
Of {N("tia2.wu", "13")} cells in which every counted observable sees fewer than {N("tia2.wudef", "20")}\,\% of companions, the ones that matter for the velocities are at
$\log P$ {N("tia2.wu2", "4.5")}--{N("tia2.wu2", "6.0")} (about {N("tia2.wu2", "90")}--{N("tia2.wu2", "2,700")}\,yr;
{N("tia2.wu2", "0.15")}--{N("tia2.wu2", "1")}\,arcsec at these distances): slow, unresolved, not-bright companions, which kick a
wide orbit and are invisible to RUWE, the motion change, the listing and the ridge.

\textbf{{Its limits.}} The known answers pass only at effective sample sizes of {N("tia2.ka1", "1.6")} and {N("tia2.ka2", "2.7")};
the twin with the companion fraction doubled bites ({N("tia2.df3", "20")} of {N("tia2.nchecked", "26")} beyond {N("tia2.df", "3")}\,$\sigma$,
worst $z$ {N("tia2.df", "-12.7")}). The detector inherits DR4RW1's stated failures and H4's orbit-to-RUWE response.

\textbf{{Two readings.}} \emph{{Companions could still account for the registered reading:}} nothing here limits companions (the
model fails, so no population is excluded); the fit pulled toward many companions; DR4 lists more bright binaries than the model
can make; and the velocity-relevant range lies in cells where every counted observable sees fewer than a fifth of companions. Against it, in the lane's words: ``{FACT["tia2.pref"]["text"]}''
\emph{{A residual could remain:}} the motion change, the observable closest to a velocity kick, is the one the companion-rich fit
over-predicts ({N("tia2.Sover", "0.132")} against {N("tia2.Sover", "0.092")}). Against it: ``{FACT["tia2.sbound"]["text"]}''

\section*{{4\quad Companion fingerprints [POST HOC (information only)]}}
\textbf{{What was done.}} Lane DR4TS1 named eight split tests on {N("ts1.n", "23,308")} pairs at
{N("ts1.n", "0.3")}--{N("ts1.n", "30")}\,kAU within {N("dr4.sample", "250")}\,pc, each comparing the excess $r_b$ (speed ratio over
Newtonian mock pairs with Gaia noise, minus 1) between two groups, and forecast each on mock skies before reading the data. Four
tests had power. \textbf{{Read this first:}} every statistic is a difference between groups. A boost of gravity acts on all
pairs alike, so it cancels: on every split the planted boost read within about {N("ts1.cancel", "0.01")}--{N("ts1.cancel", "0.06")}
of plain Newton. Two of the tests repeat, on the same velocities, statistics earlier lanes had read: T1 matches
DR4HC1 H1 ({pm("ts1.hc1", "+0.054", "0.022")} on the registered catalogue) and T5 extends DR4PMA1 ({N("ts1.pma1", "+3.02")}\,$\sigma$
on the registered catalogue). A companion-like split therefore says companions are present at about the modelled size; it does not say no
boost lies underneath.

\textbf{{The numbers}} (data; companion model C; boost alone):
\begin{{itemize}}[leftmargin=1.3em,itemsep=1pt]
\item T1, over-luminous pairs minus pairs on the main-sequence ridge: {pm("ts1.T1", "+0.0547", "0.0243")}; C
{N("ts1.T1", "+0.048")}; boost {N("ts1.T1", "-0.012")} to {N("ts1.T1", "-0.002")} ($z$ against C {N("ts1.T1z", "+0.28")}, against the
boost {N("ts1.T1z", "+2.29")} to {N("ts1.T1z", "+2.68")}).
\item T2, a strict multiplicity veto at {N("ts1.n", "0.3")}--2\,kAU, flagged minus clean: {pm("ts1.T2", "+0.0173", "0.0174")};
C {N("ts1.T2", "+0.063")} ($z$ {N("ts1.T2z", "-2.60")}); boost {N("ts1.T2", "-0.005")} to {N("ts1.T2", "+0.004")}. Here the data
show no difference.
\item T4, tail minus core of the speed distribution: {pm("ts1.T4", "+0.0870", "0.0101")}; C {N("ts1.T4", "+0.084")}; boost
{N("ts1.T4", "-0.004")} to {N("ts1.T4", "+0.002")} ($z$ against the boost {N("ts1.T4z", "+8.32")} to {N("ts1.T4z", "+8.84")}).
\item T5, pairs whose proper motion changed between DR3 and DR4 ({N("ts1.T5n", "240")}) minus the rest
({N("ts1.T5n", "8,169")}): {pm("ts1.T5", "+0.4308", "0.0855")}; C {N("ts1.T5", "+0.396")}; boost {N("ts1.T5", "-0.033")} to
{N("ts1.T5", "+0.002")} ($z$ against the boost {N("ts1.T5z", "+4.97")} to {N("ts1.T5z", "+5.33")}).
\end{{itemize}}

{fig("chart2_fingerprints", "Chart 2 (post hoc). For the four tests with power (T1 ridge, T2 strict veto, T4 tail minus core, T5 motion change, as listed above): the data (black, 1 sigma), the central companion population with its LO-to-HI range (orange), and the range of the four boost-alone templates (grey bar). A boost cancels in these differences.")}

\textbf{{What cuts against the companion model as built.}} T2: the close flagged pairs carry too little; their flag is mostly
ipd\_frac\_multi\_peak ({N("ts1.ipdflag", "2,355")} of {N("ts1.ipdflag", "2,586")}), which the pair's own partner can trigger at a
few arcsec and which the model does not model. Counts: the companion skies hold about {N("ts1.counts", "615")} wide pairs with a
significant motion change, the data {N("ts1.counts", "240")}, noise alone about {N("ts1.counts", "180")}: the model's companions
with periods of {N("ts1.factor7", "3")}--{N("ts1.factor7", "100")} years are too many, or the cuts remove more of them, by a factor
of about {N("ts1.factor7b", "7")} in the excess count. The close-pool ridge split ({pm("ts1.closeridge", "+0.136", "0.018")}) sits
{N("ts1.closeridge", "5.3")}\,$\sigma$ above the model's {N("ts1.closeridge", "+0.039")}, where blended photometry can move stars off
the ridge with no companion. A tail-heavy excess (T4) is what any added heavy-tailed velocity gives, including error tails and
chance alignments. And the levels do not separate the readings: the wide pool's core excess ({N("ts1.levels", "+0.049")}) sits at
the boost-alone core ({N("ts1.levels2", "+0.050")}) and below the companions-alone core ({N("ts1.levels2", "+0.072")}).

\textbf{{Two readings.}} \emph{{A boost:}} the differences cannot see it, the strict veto shows no difference, and the overall
level sits where a boost puts it. \emph{{Companions and measurement effects:}} three of the four tests with power show the
fingerprint at about the modelled size, {N("ts1.T1z", "2.29")} to {N("ts1.T4z", "8.84")}\,$\sigma$ from a boost alone. These
statistics cannot exclude a boost under a companion population. With four independent tests, chance gives about
{N("ts1.chance", "0.2")} crossings of a 2-$\sigma$ line per reading.

\section*{{5\quad The escape-speed edge [POST HOC (information only)]}}
\textbf{{What was done.}} Bound Newtonian pairs end near a scaled speed of $\sqrt2$; calibrated on Newtonian mock skies with Gaia
noise, the measured edge $E$ reads {N("ts2.edge", "1.414")} by construction. Lane DR4TS2 measured $E$ under thermal
eccentricities; lane DR4TS3 repeated it with eccentricity laws $f(e) \propto e^\alpha$ measured from the same pairs' angles
(wide pool $\alpha = {N("ts3.alpha", "1.371")} \pm {N("ts3.alpha", "0.073")}$; post hoc and partly circular), and added the
difference between the near (under {N("dr4.sample", "250")}\,pc) and far ({N("cs1.range", "250")}--{N("cs1.range", "500")}\,pc)
samples' edges, $D_E$.

\textbf{{The numbers.}} Under thermal orbits the data's edge sits at {pm("ts2.edge2", "1.566", "0.010")},
{N("ts2.edge2", "10.7")}\,\% beyond $\sqrt2$; the central companion model moves it to {N("ts2.models", "1.520")}, the slight boost
(the pipeline's shape at a smaller size) to {N("ts2.models", "1.451")}, and the registered unscreened template to
{N("ts2.bl", "1.526")} (canonical) and {N("ts2.bl", "1.555")} (alt). DR4TS2's frozen word for $E$ is NO WORD, because one check
failed. Under the measured laws the edge reads {N("ts3.Ecentral", "1.5751")} to {N("ts3.Ehigh", "1.5812")} (thermal
{N("ts3.Ethermal", "1.5663")}); under the central measured law the Newtonian known answer failed (Newton skies read
{pm("ts3.KA1fail", "1.4095", "0.0013")} against $\sqrt2$), so every word for $E$ under that law is NO WORD. Under every law the
edge lies {N("ts3.EC", "4.7")} to
{N("ts3.EC", "5.3")}\,$\sigma$ beyond the central companion model ({N("ts3.EC", "1.520")}--{N("ts3.EC", "1.531")}),
{N("ts3.TP6", "11")} to {N("ts3.TP6", "13")}\,$\sigma$ beyond the slight boost, and {N("ts3.BLa", "1.2")}\,$\sigma$ (thermal) to
{N("ts3.BLa", "2.3")}--{N("ts3.BLa", "2.6")}\,$\sigma$ (measured laws) from the alt unscreened template. The edge's shape $K$, which
under thermal orbits read {N("ts3.Kthermal", "+0.0125")} (no reading predicted that sign), reads {N("ts3.K", "-0.003")} to
{N("ts3.K", "-0.012")} under the measured laws, inside the range every reading predicts: that mismatch came from the
eccentricity assumption. The near-minus-far edge $D_E$: the near edge is lower by {N("ts3.DE", "0.057")} to
{N("ts3.DE", "0.062")} ($\pm${N("ts3.DE", "0.020")}); the central companion model predicts {N("ts3.DEC", "-0.041")} to
{N("ts3.DEC", "-0.050")} (more companions are screened out nearby), every boost reading {N("ts3.DEB", "-0.007")} to
{N("ts3.DEB", "+0.016")}; the data sit {N("ts3.DEz", "0.5")} to {N("ts3.DEz", "1.0")}\,$\sigma$ from C and {N("ts3.DEz", "2.8")}
to {N("ts3.DEz", "3.7")}\,$\sigma$ from every boost reading.

\textbf{{Its limits.}} $D_E$ was noticed after the data were seen: it was read off DR4TS2's files, where the data values were
already known, and is a difference of two edges. No single reading reproduces every statistic: no cell of the grid (one law with
one population, or one boost with no companions) has the median shift, $E$, $K$ and $D_E$ all within 2\,$\sigma$. The central
companion model falls short of the median shift by {N("ts3.Cshort", "3.3")}--{N("ts3.Cshort", "4.7")}\,$\sigma$ under the measured
laws; the high corner overshoots by {N("ts3.HI", "9")}--{N("ts3.HI", "14")}\,$\sigma$. A boost plus companions was not built. Of
{N("ts3.words", "48")} graded words, about {N("ts3.words", "2")} to {N("ts3.words", "3")} could cross a 2-$\sigma$ line by chance.

\textbf{{Two readings.}} \emph{{A boost:}} the far sample's edge and the overall edge lie well beyond the central companion
model under every law, and the alt unscreened template comes within {N("ts3.BLa", "1.2")}--{N("ts3.BLa", "2.6")}\,$\sigma$.
\emph{{Companions and measurement effects:}} $D_E$ has the size and sign the central companion model predicts under every law,
which no boost reading gives, and the slight boost misses $E$ by {N("ts3.TP6", "11")}--{N("ts3.TP6", "13")}\,$\sigma$. The data
would need a companion population between C and the high corner, which the record does not hold.

\section*{{6\quad What a missing RUWE means [POST HOC (information only)]}}
\textbf{{What was done.}} Lane DR4RW1 recalibrated a single-star RUWE model on DR4 data: the core from isolated field stars, a
blend response from chance alignments by angular separation, and the missing-RUWE rate. It is velocity-free by construction (an
audit checks that no pair motion is formed or read), so it is blind to the velocity excess; it is post hoc only in that earlier
failures motivated it. It worked on the project's two volume extracts of DR4: an inner extract (parallax above
{N("rwi.inner", "3.5")}\,mas, parallax\_over\_error above {N("rwi.inner", "5")}, parallax error below {N("rwi.inner", "2")}\,mas,
$|b|$ above {N("rwi.inner", "10")}\,deg) and a wider shell (parallax above {N("rwi.shell", "1.75")}\,mas, the same other conditions).
This section is not a finding about DR4: it is a measurement on those extracts, plus a pointer to DR4's data model, which several
pipelines, the project's included, will meet.

\textbf{{What the data model says.}} As the record quoted it on release day (lane DR4WBA), the main source table's ruwe is
``{FACT["dm.ruwe"]["text"].lstrip('"').replace("_", "\\_")} {FACT["dm.ruwe2"]["text"].replace("_", "\\_")} [\dots]'', while
all\_source\_astrometry keeps an AGIS ruwe for the same source; and ipd\_frac\_multi\_peak {FACT["dm.ipd"]["text"].replace('"', "``", 1).replace('"', "''", 1)}.
A missing RUWE therefore marks astrometry that did not come from the single-star solution. An erratum beside the lane
({G("git.erratum", "h")}) corrects the lane's first reading of the cause.

\textbf{{The numbers.}} In the project's extracts a RUWE is missing for {N("rw.missing", "10.3")}\,\% of the shell's stars and
{N("rw.missing", "15.9")}\,\% of the inner extract's, more often for bright stars ({N("rw.bright", "16.5")}\,\% at
$G<${N("rw.bright2", "10")} against {N("rw.bright2", "7.8")}\,\% at $G$ {N("rw.bright2", "16")}--{N("rw.bright2", "17")}). The lane
measured the association the data model prescribes on its candidate pair components in the inner extract: {N("rw.nss", "68")}\,\% of
those on DR4's astrometric non-single-star lists lack a RUWE, against {N("rw.nss", "6.9")}\,\% of matched unlisted stars, and at least
{N("rw.nss41", "41")}\,\% of missing-RUWE components are listed. In the extracts the missing rate is {N("rw.nbr34", "34.1")}\,\% for
stars whose nearest other extract star lies within 2\,arcsec and {N("rw.nbr76", "7.6")}\,\% for stars with no other extract star
within {N("rw.nbr76", "30")}\,arcsec (on {N("rwi.nbr", "6,218,933")} extract stars with $G<${N("rwi.nbr", "17")} and $|b|>${N("rwi.nbr2", "14.5")};
neighbours outside the extract are not counted). In the extracts ipd\_frac\_multi\_peak reads 0 for {N("rw.ipd0", "100")}\,\% of
missing-RUWE stars (against {N("rw.ipd0", "11.2")}\,\% above 0 for the others), as DR4's data model sets it for astrometry from any
module other than AGIS (the extract's integer column also has no null marker). Of DR4's {N("tia.real", "3,178")} RUWE-stage removals
among the {N("tia.cands", "13,141")} registered candidates, {N("tia.real", "2,071")} were missing values. The blend response in the
inner extract:

\begin{{center}}\small
\begin{{tabular}}{{lrcccc}}
\toprule
angle (arcsec) & stars & purity & RUWE missing & ipd $>0$ & RUWE $\geq$ {N("rw.thr", "1.4")} \\
\midrule
"""
BLEND = []
for i in range(9):
    k = f"rw.b.{i}"; cells = [c.strip() for c in FACT[k]["text"].strip("|").split("|")]
    lo, hi = cells[0].split("-")
    def cell(c):
        m = re.match(r"([+-]?[\d.]+)(?: \+- ([\d.]+))?", c)
        return N(k, m.group(1)) + (f"\\,$\\pm$\\,{N(k, m.group(2))}" if m.group(2) else "")
    BLEND.append(f"{N(k, lo)}--{N(k, hi)} & {N(k, cells[1])} & {N(k, cells[2])} & {cell(cells[3])} & {cell(cells[4])} & {cell(cells[7])} \\\\")
BODY += "\n".join(BLEND) + rf"""
\bottomrule
\end{{tabular}}\\[2pt]
{{\footnotesize Excess shares over each star's own isolated cell, chance alignments in the extract, fit half of the lane's
split. Below 1\,arcsec the extract's set is {N("rw.purity2", "98")}\,\% something other than chance alignments (purity {N("rw.b.0", "0.02")}): that row is
not a blend calibration.\par}}
\end{{center}}

{fig("chart3_blend", f"Chart 3 (post hoc; velocity-free). The blend response by angle to the nearest neighbour: excess share of missing RUWE (black, solid), of ipd\\_frac\\_multi\\_peak above 0 (dark blue, dashed) and of RUWE at or above {N('rw.thr', '1.4')} (orange, dotted). The shaded bin is not a blend calibration.", width="0.92\\linewidth")}

The single-star core sits at {N("rw.core", "0.993")}--{N("rw.core", "1.005")}; the earlier proxy's centre was
{N("rw.core", "0.008")}--{N("rw.core", "0.020")} higher at $G$ {N("rw.core", "12")}--{N("rw.core", "15.5")}, and its width
({N("rw.width", "0.024")}--{N("rw.width", "0.036")}) matches the proxy's to within {N("rw.width", "0.005")}: the core is not wider than
the proxy. Below {N("rw.small0", "2.5")}\,arcsec the observed share of RUWE $\geq$ {N("rw.thr", "1.15")} is {N("rw.small", "12")}--{N("rw.small", "29")}\,\% against
{N("rw.small", "4")}--{N("rw.small", "17")}\,\% in the field-like model: the small-angle behaviour of physical pairs is still
under-predicted.

\textbf{{Its limits: NOT REPRODUCED.}} The lane's own word for its core and blend is \textbf{{{FACT["rw.word"]["text"]}}}. The
field core's lower-bin shares miss tolerance in {N("rw.v0", "5")} of {N("rw.v0", "38")} checks (by up to {N("rw.v0", "0.10")}),
and a re-estimate on the validation half agrees in only {N("rw.v0b", "55")}\,\% of {N("rw.v0b", "128")} cells; the lane traces this,
and its failed known answer, to the estimator's own scatter ({N("rw.ka1b", "0.003")}), larger than the frozen known-answer tolerance
of {N("rw.ka1", "0.002")}. Close pairs'
components sit higher than the model, and for candidate pairs the missing share below 1\,arcsec is over-predicted
(observed {N("rw.blendfail", "0.18")} against modelled {N("rw.blendfail", "0.78")}) while the ipd shares at {N("rw.ipdfail", "1.5")}--{N("rw.ipdfail", "3")}\,arcsec
are under-predicted {N("rw.ipdfail", "2")}--{N("rw.ipdfail", "3")}x. What this means: the measured numbers above (missing rates,
the non-single-star association, the blend table) are measurements on the project's extracts; the model built from them does not yet reproduce
DR4's own distributions, and should not be used as a drop-in calibration without its stated failures.

\textbf{{Practical advice for anyone applying RUWE and ipd cuts to DR4 pairs.}} A missing RUWE in the main source table marks
non-AGIS astrometry (a multiplicity or crowding solution, or a two-parameter one); it is not a random dropout, and it should be
counted apart, not treated as a pass or a fail without thought. The AGIS RUWE of such a star is kept in all\_source\_astrometry. A
cut on ipd\_frac\_multi\_peak cannot act on such a star, because the column is zero for it by rule. Record the angular separation of every pair: below about 4\,arcsec the partner's own light raises ipd,
RUWE and the missing rate, and a RUWE or ipd veto there removes blends as well as companions. Report veto counts by stage, with
missing values counted apart, so that forward models can be checked against them.

\textbf{{Two readings.}} \emph{{Companions:}} the central and low companion populations, added on this core plus blend, reproduce
the high-RUWE tail at $\geq$ 4\,arcsec, and missing RUWE is partly a companion veto that earlier models lacked. \emph{{A boost:}} the
same tail is matched by the field-like model with no added population, and wide-pair components show a smaller RUWE $\geq$ {N("rw.thr", "1.4")}
share than isolated field stars (the lane notes that part of this is the record's own selection: cut C4, parallax consistency,
removes companions that disturb the parallax, and it did not separate that part). Neither statement is a velocity result.

\section*{{7\quad Two per-pair companion models that did not calibrate [POST HOC (information only)]}}
\textbf{{DR4FM1}} tried to repair the forward model only where every gravity model predicts Newton ({N("fm1.window", "0.3")}--{N("fm1.window", "2")}\,kAU),
check it on held-out pairs and then predict the wide pairs. On the real training pairs, with nine nuisance components free, the
{N("fm1.chi2", "41")} statistics gave $\chi^2$ {N("fm1.chi2", "816")} on {N("fm1.chi2", "32")} degrees of freedom; the worst misfit was the RUWE
distribution itself ({N("fm1.ruwe", "36")}\,\% of close pairs at RUWE $\geq$ {N("rw.thr", "1.15")} against {N("fm1.ruwe", "2")}\,\% in the model,
the gap that led to DR4RW1). The chain also failed its own mock calibration: a distance-dependent noise read as a negative boost
(A = {N("fm1.c4b", "-3")} to {N("fm1.c4b", "-4")} in units of its error), and planted boosts read low ({N("fm1.c5", "0.78")} and
{N("fm1.c5", "0.47")} for the slight boost against a truth of 1). By its frozen rule the held-out and wide-pair velocities entered
no number. Word: NO WORD on both footings.

\textbf{{DR4PG3}} replaced a first-order template, which had read planted boosts {N("pg3.pg2low", "6")}--{N("pg3.pg2low", "20")}\,\%
low, by per-pair planted densities. The planted boost then read high: {N("pg3.tp6", "1.060")} and {N("pg3.tp6", "1.052")} (slight
boost) and {N("pg3.bl", "1.027")} and {N("pg3.bl", "1.019")} (unscreened template) for a truth of 1, outside the lane's marks; with
both a boost and companions it read {N("pg3.k7", "0.915")} / {N("pg3.k7", "0.947")} and {N("pg3.k7", "0.907")} /
{N("pg3.k7", "0.914")}. The companion part still held on mock skies. Mock-sky lines failed for every template, so its data script
was never run. Word: NO WORD on both footings.

\textbf{{What this means.}} No per-pair $\gamma$ exists from either lane: neither model passed its own calibration, and no
data velocity entered either result. Both nulls are reported because they show where per-pair modelling of DR4 pairs breaks:
the RUWE distribution (now partly measured, section 6), distance-dependent noise, and the template's response. \emph{{Two
readings:}} nothing here bears on the wide pairs for either reading; a misfit in the Newtonian window is a model or measurement
problem under both.

\section*{{8\quad A pre-registered test: the epoch radial-velocity veto [PRE-REGISTERED (no epoch-RV value read)]}}
\textbf{{What is frozen.}} Lane DR4RVV1 fixed, before any epoch radial velocity (RV) was read, a per-star stability rule on
Gaia DR4's per-transit RVs: a star is evaluable with at least {N("rv.crit.evaluable", "5")} valid transits over at least
{N("rv.crit.evaluable", "2.0")}\,yr, and fails on a constancy test ($p<{N("rv.crit.L1", "0.01")}$, with a label-blind error
calibration per magnitude bin), a linear trend above {N("rv.crit.L2", "4")}\,$\sigma$, a range above the
{N("rv.crit.L3", "99.5")}th percentile for its number of transits, or a double-lined flag. Pairs are RV-QUIET (both stars pass),
RV-ACTIVE (either fails) or untested (never counted as quiet). The registered pipeline's copy then reads $\hat\gamma$ on the
realised QUIET pairs, both footings, and compares it with mock predictions for the same quiet pairs: H$_N$, Newton with
DR4-rate companions (P-DR4 of section 2) seen through the veto, and H$_B$, the registered-size boost. The controls (a
false-alarm rate on clean stars of at most {N("rv.crit.C2", "0.25")}; known multiple stars caught more often than the rest, not
evaluable below {N("rv.crit.C3", "30")} such stars; a Newtonian control on the fit's scale factor and anchor bins), the twins and
the words (EXCESS PERSISTS ON RV-QUIET PAIRS, EXCESS FALLS TO THE COMPANION PREDICTION, BETWEEN, NO POWER, NO WORD) are frozen. What
is prospective is which pairs the epoch RVs call quiet; the pair velocities themselves are catalogue values many analyses have
read.

\textbf{{Departures, in order.}} D1 ({G("git.D1", "h")}, {G("git.D1", "t")}): the ACTIVE set is too small for the fit, so twins
compare QUIET with the untested set. D2 ({G("git.D2", "h")}, {G("git.D2", "t")}): one spurious transit cannot make a star ACTIVE
(the most deviant transit is dropped when there are six or more), and a rule for source-level validity flags. D3
({G("git.D3", "h")}, {G("git.D3", "t")}): double-lined means any record in the double-lined product. D4 ({G("git.D4", "h")},
{G("git.D4", "t")}): the Newtonian control as first frozen required the fit's scale factor in [{N("rv.crit.C4", "0.95")},
{N("rv.crit.C4", "1.05")}] and the anchor bins near Newtonian skies; on mock skies that failed whenever companions remained
(only {N("rv.dep.D4seen", "0.62")} of P-DR4 skies inside the window), so one outcome could never be read. \textbf{{D4 loosened this
control after mock numbers were seen and before any epoch-RV value existed}}: it now passes if both quantities lie within
2\,sd of at least one frozen prediction for the same pairs, with the registered window printed beside it. D5
({G("git.D5", "h")}, {G("git.D5", "t")}): the product's verified validity coding mapped onto the converter's columns, with no
threshold changed. All times are the commits' recorded dates on 2026-12-05 (UTC$-$5); replayed commits keep their originals'
dates.

\textbf{{The forecast}} (mock skies through the registered pipeline's copy, {N("rv.res.skies", "24")} skies per hypothesis and
scanning case). The veto catches most short-period companions and few long-period ones: the share of evaluable companion-holding
stars caught, central case, is {N("rv.res.caught", "0.87")} for $\log_{{10}}$ of the period in days {N("rv.res.Pbins", "0")}--{N("rv.res.Pbins", "2")},
{N("rv.res.caught", "0.42")} for {N("rv.res.Pbins", "2")}--{N("rv.res.Pbins", "3")}, {N("rv.res.caught", "0.11")} for
{N("rv.res.Pbins", "3")}--{N("rv.res.Pbins", "4")}, and {N("rv.res.caught", "0.02")} or less beyond. Long-period companions
(beyond about ${N("rv.res.hidden", "10")}^{{{N("rv.res.hidden", "3.5")}}}$ days), face-on and low-mass-ratio ones, and every star fainter than
$G_{{\rm RVS}}$ {N("rv.res.grvs", "14")} stay hidden, and those are the companions that move $\hat\gamma$. So on about
{N("rv.res.PDR4", "3,158")} quiet pairs DR4-rate companions are forecast to read {N("rv.res.PDR4", "1.039")} /
{N("rv.res.PDR4", "1.042")}, not 1, against {N("rv.res.B", "1.145")} / {N("rv.res.B", "1.170")} for the registered-size boost; the
separation from DR4-rate companions is $S = {N("rv.res.sep", "1.90")}$ / {N("rv.res.sep", "2.82")} (canonical / alt), from the
central population {N("rv.res.sep", "1.69")} / {N("rv.res.sep", "2.05")}, and from the high companion corner, which reaches the
registered value, only {N("rv.res.sep", "0.32")} / {N("rv.res.sep", "0.49")}: no power there (chart 4 shows the two overlapping). The canonical footing sits at the
NO POWER edge ({N("rv.res.nopower", "3,512")} quiet pairs needed; {N("rv.res.nopower2", "1,589")} for alt). 5\,$\sigma$ would need
about {N("rv.res.5sig", "22,000")} / {N("rv.res.5sig", "10,000")} quiet pairs; the sample has {NP} pairs, of which at most
{N("rv.dep.ceiling", "3,772")} have both stars at $G_{{\rm RVS}}\leq${N("rv.dep.ceiling", "14")}, where DR4 computes epoch RVs, so 5\,$\sigma$ is out of reach. The quiet pairs are also brighter and heavier than
the sample (median total mass {N("rv.res.heavy", "1.53")} against {N("rv.res.heavy", "1.25")} M$_\odot$), while the excess sits in
the light half.

{fig("chart4_rv_forecast", "Chart 4 (pre-registered forecast; mock skies only, no epoch-RV value). Forecast gamma-hat on the RV-quiet pairs for each hypothesis, central scanning case (mean over skies; bars: sd over skies). Filled markers: the two frozen predictions H$_N$ (DR4-rate companions) and H$_B$ (registered-size boost); the separation S between them is in the legend.")}

\textbf{{Unverified inputs.}} The mock scanning model is PROVISIONAL: {N("rv.res.cases", "12")} / {N("rv.res.cases", "23")} /
{N("rv.res.cases", "40")} transits per star, the central {N("rv.res.cases", "23")} being an UNVERIFIED figure relayed from outside
the project, with a per-transit error scaled by {N("rv.res.err", "1.5")} / {N("rv.res.err", "1")} / {N("rv.res.err", "0.67")}.
The eligibility proxy (at most {N("rv.res.elig", "3,361")} pairs) differs from the archive's ceiling. The companion population
is the provisional P-DR4 of section 2.

\textbf{{When it was fixed, and in what order.}} The owner approved the epoch-RV fetch first: a GO in {G("git.go", "h")} at
{G("git.go", "t")}, with results post hoc unless a frozen ``{FACT["go.posthoc"]["text"]}''; a correction in {G("git.corr", "h")} at
{G("git.corr", "t")} recorded that the coordinating session was freezing the veto's criteria and forecast before any fetched epoch
RV was read. \textbf{{The approval to fetch therefore preceded the criteria by five minutes.}} The frozen criteria followed,
committed alone in {G("git.crit", "h")} at {G("git.crit", "t")}; then departures D1 to D4, the forecast, the scorer
({G("git.scorer", "h")} at {G("git.scorer", "t")}) and the lane's result ({G("git.result", "h")}). The owner's decision on when to
run the fetch (``RV first'', {G("git.fetch", "h")} at {G("git.fetch", "t")}) came after the scorer and orders that the raw RV files
land unread until the lane's own order (converter, calibration, counts, then one scoring run) allows; D5 and the scorer's
comment-only header ({G("git.header", "h")}) were placed after it on the public branch. The first code to fetch epoch RVs was
committed in {G("git.fetchcode", "h")} at {G("git.fetchcode", "t")}. What the pre-registration rests on is that no epoch radial
velocity had been fetched or read when the criteria, the departures and the scorer were committed: each departure and the result
file say so, and the fetch code came later. Printed times are the commits' recorded dates; replayed commits keep the dates of
their originals, so D1's and D5's printed times are earlier than their places in the history. The lane's own files cite the
criteria and the scorer as {N("git.crit", "ac219a7d95")} and {N("git.scorer", "06e56132ce")}, local commits with the same file
contents before they were replayed onto the public branch; the scorer's guard names {N("git.crit", "ac219a7d95")}, so an outside
reader running the scorer must point the guard at the public hash {G("git.crit", "h")}, and the blob hashes in the archive's
manifest show the files are the same. All the public commits named here are in the history of the pinned commit
{N("pin", "d3d6d257aa")}.

\textbf{{Two readings, for when the data arrive.}} If quiet pairs read near the registered value with the fit's scale factor
like the boost prediction, the excess is not made by the companions this veto can see; but the veto is blind to the
long-period companions that matter, and $S$ is about 2--3, not 5. If quiet pairs read near {N("rv.res.PDR4", "1.039")} with the
scale factor raised, that is what DR4-rate companions predict and a boost does not; but the population is provisional, and the
heavy, bright quiet subsample is not where the full sample's excess sits.

\section*{{9\quad What would decide it, and what this note is not [REGISTERED label unchanged: {U}]}}
This note makes no new registered measurement. Every post hoc number in it is information only, and the registered Gaia DR4
wide-binary label stays \textbf{{{U} on both footings}}. Sections 2 to 7 say what stated companion models do to the
registered pipeline, where the data carry companion-like fingerprints and where they do not, what a missing RUWE means for
pair vetoes, and which per-pair models failed.

\textbf{{Two readings.}} Read as a boost, the injection audit leaves a {N("tia.short", "1.6")} to
{N("tia.short", "2.4")}\,$\sigma$ gap that DR4-rate companions do not fill and an edge that companions as modelled do not reach;
read as companions and measurement effects, three fingerprint tests and the near-minus-far edge look as companions predict,
and the population that would close the gap may simply hide from every veto. Neither reading reproduces every statistic (and both lean on companion models whose
orbit-to-RUWE response and threshold listing rule, section 3 shows, do not fit DR4).

What would decide it: (i) the pre-registered epoch-RV veto of section 8, run once, which separates the registered-size boost from DR4-rate
companions by about 2--3\,$\sigma$ and has no power against the high companion corner; (ii) DR4's own detection function for binaries, which section 3 shows the record's threshold model lacks: the
non-single-star tables' orbital and acceleration columns, and the single-star RUWE kept in all\_source\_astrometry for stars
whose solution was replaced, none of them on the project's disk; with Gaia's epoch astrometry these would give the companion
population's period and mass-ratio shapes from DR4 itself instead of from a provisional model; (iii) a companion model and a
boost template that both pass their own mock calibration and then fit the real pairs; and (iv) a later Gaia release.

\section*{{Data, code and sources}}
{{\small\raggedright
The archive holds the scripts that made this note (\texttt{{wbn1\_sources.py}} needs a copy of the project's repository and reads
every quoted number at the pinned commit {N("pin", "d3d6d257aa")}; \texttt{{wbn1\_charts.py}} redraws the charts from
\texttt{{data/*.csv}} alone; \texttt{{wbn1\_build.py}} and \texttt{{wbn1\_audit.py}} need the repository and a TeX set-up), the data
tables with the file and line of every number (\texttt{{data/facts.json}}), and the six pre-registration files
(criteria, departures, result, scorer, library, forecast output), byte for byte, with their git blob and commit hashes; the
statistic's lookup tables are not archived and are regenerated from the fixed seeds in the library (for example
{N("rv.lib.seeds", "20261205800")}). Lanes: DR4TIA1, DR4TIA2, DR4TS1, DR4TS2, DR4TS3, DR4RW1, DR4FM1, DR4PG3, DR4RVV1
(\texttt{{closure\_2026\_12\_05/}}); registered reading: the release-day outcome map and lane DR4CS1. Related records:
``{FACT["title.gex1"]["text"].replace("γ", "$\\gamma$")}'' (doi:{DOI['gex1']}); ``{FACT["title.first1"]["text"]}'' (doi:{DOI['first1']});
``{FACT["title.xa1"]["text"]} \dots'' (doi:{DOI['xa1']}); ``{FACT["title.wbd1"]["text"]} \dots'' (doi:{DOI['wbd1']}); the
registered results (doi:{DOI['results']}). DR4's data model: as quoted by lane DR4WBA (\texttt{{closure\_2026\_12\_02/}}); the
DR4RW1 erratum.\par}}

{{\footnotesize\sloppy
\section*{{Acknowledgements}}
{ACK}
\par}}

{{\footnotesize Licence: {LIC} (Creative Commons Attribution 4.0). AI-assisted research programme; not peer reviewed. The two
footings, canonical and alt, are never pooled. $\kappa = 1/2$ and {N("standing.line", "5.41")} are FITTED.\par}}
"""

HEAD = rf"""\documentclass[10pt]{{article}}
\usepackage[margin=0.85in]{{geometry}}
\usepackage[T1]{{fontenc}}
\usepackage[utf8]{{inputenc}}
\usepackage{{lmodern}}
\usepackage{{amsmath,amssymb}}
\usepackage{{microtype,booktabs,array,graphicx,tabularx,enumitem}}
\usepackage[hidelinks]{{hyperref}}
\input{{{MAC}}}
\linespread{{1.05}}
\setlength{{\parindent}}{{0pt}}\setlength{{\parskip}}{{4pt}}
\hyphenpenalty=3000 \emergencystretch=2em
\renewcommand{{\topfraction}}{{0.9}}\renewcommand{{\textfraction}}{{0.08}}\renewcommand{{\floatpagefraction}}{{0.8}}
\begin{{document}}
\begin{{center}}
{{\Large\bfseries Gaia DR4 wide binaries, three days after release}}\\[5pt]
{{\large An injection audit, a companion fit without pair velocities, companion fingerprints, what a missing RUWE means, and a
pre-registered epoch-RV veto}}\\[8pt]
{AUTHOR}\\[4pt]
{{\small 5 December 2026}}
\end{{center}}
\vspace{{-4pt}}
{{\footnotesize\noindent Results note. No new registered measurement: every number is quoted from the project's committed
files at one pinned commit, through generated macros. Post hoc results are information only. Date 2026-12-05. AI-assisted
research programme; not peer reviewed. The registered Gaia DR4 wide-binary label is {U} on both footings.\par}}
"""

TEXT = HEAD + BODY + "\\end{document}\n"
mac = ["% WBN1: generated by wbn1_build.py from data/facts.json; one macro per quoted number (fact key, form, source)."]
for m, (k, f) in sorted(MACROS.items()):
    src = (FACT[k]["source"] + " (" + FACT[k].get("how", "") + ")" if FACT[k].get("computed") else FACT[k]["source"]) if k in FACT else (f"git {GIT[k]['commit']}" if k in GIT else f"git pin {FJ['pin_short']}")
    mac.append(f"\\newcommand{{{m}}}{{{f}}} % {k} <- {src}")
open(os.path.join(HERE, MAC), "w").write("\n".join(mac) + "\n")
open(os.path.join(HERE, TEX), "w").write(TEXT)
P(f"TeX written: {TEX}; {len(MACROS)} number macros from {len({k for k, _ in MACROS.values()})} facts")

# ---------------------------------------------------------------- PDF
r = subprocess.run(["nice", "-n", "17"] + SANDBOX + ["tectonic", "--only-cached", TEX], cwd=HERE, capture_output=True, text=True,
                   env=dict(os.environ, SOURCE_DATE_EPOCH="1796428800"))   # 2026-12-05 00:00 UTC: a reproducible PDF
log = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
if os.path.isdir(os.path.join(HERE, "work")): open(os.path.join(HERE, "work", "tectonic.log"), "w").write(log)
if r.returncode != 0 or not os.path.isfile(os.path.join(HERE, PDF)):
    P(log[-2000:]); finish("BUILD: FAILED (tectonic, offline cache)", 1)
info = subprocess.run(["pdfinfo", PDF], cwd=HERE, capture_output=True, text=True).stdout
npages = int(re.search(r"Pages:\s+(\d+)", info).group(1))
P(f"PDF: {PDF} ({npages} pages), tectonic offline (sandbox denies network), exit 0")
if not 8 <= npages <= 11: finish(f"BUILD: FAILED (PDF has {npages} pages; 8 to 11 wanted)", 1)

# ---------------------------------------------------------------- Zenodo metadata (as GEX1 sets creators, upload type, licence)
gm = FJ["gex1_meta"]
if len(gm["relation"]) != 1 or len(gm["resource_type"]) != 1: finish("BUILD: FAILED (GEX1 uses more than one relation type)", 1)
DESC = ("<p><b>Results note. AI-assisted research programme; not peer reviewed. No new registered measurement: every number is "
        "quoted from the project's committed files at a pinned commit, and every post hoc number is information only. The "
        f"registered Gaia DR4 wide-binary label is {U} on both footings (canonical and alt, never pooled), and nothing in this "
        "note changes it. kappa = 1/2 and 5.41 are FITTED.</b></p>"
        f"<p>On Gaia DR4 the registered pipeline read gamma-hat {D('dr4.canonical.gamma', '1.1375')} (total sigma "
        f"{D('dr4.canonical.sigma_b', '0.0629')}) canonical and {D('dr4.alt.gamma', '1.1575')} ({D('dr4.alt.sigma_b', '0.0572')}) "
        f"alt on {D('dr4.npairs', '7,416')} pairs. This note reports six post hoc analyses and one pre-registration. "
        "(1) A blind injection audit through the registered pipeline: Newtonian skies read "
        f"{D('tia.p0v', '0.9930')} / {D('tia.p0v', '0.9923')}, a planted {D('tia.tb', '1.10')} is read back, and companion populations whose veto "
        f"rates match DR4's read {D('tia.plo', '1.020')} to {D('tia.pc', '1.039')}, short of the registered value by "
        f"{D('tia.short', '0.10')} to {D('tia.short', '0.14')} ({D('tia.short', '1.6')} to {D('tia.short', '2.4')} total sigma); "
        f"populations that reach it make the vetoes remove {D('tia.veto', '43')} to {D('tia.veto', '58')} % of pairs against "
        f"DR4's {D('tia.veto', '19')} %. The populations and detector model are provisional, and "
        "the orbit-to-RUWE response and threshold listing rule behind these populations were later found not to fit DR4's pair-velocity-free observables, while the known answers carry no companions and do not depend on them. "
        f"(2) A more flexible fit of the companion population to {D('tia2.nshares', '22')} shares that involve no pair velocity "
        f"failed its held-out check ({D('tia2.ppc3', '9')} of {D('tia2.nchecked', '26')} shares and flow numbers beyond 3 sigma; word NO WORD, THE DETECTOR MODEL DOES NOT "
        "FIT): DR4 lists binaries that keep single-star astrometry and far more bright binaries than the model makes, so by its "
        "frozen rule no gamma-hat was formed, and the slow, unresolved, faint companions that would move the velocities are "
        "in cells where every counted observable sees fewer than 20 % of companions. (3) Companion-fingerprint split tests read at about the size a companion model predicts in three of four tests with "
        "power (two of them repeat earlier lanes' statistics on the same velocities); a boost cancels in such differences. "
        "(4) The escape-speed edge lies beyond the central companion model under every eccentricity law tried (under the "
        "central measured law its known answer failed, so its word there is NO WORD), while its near-minus-far difference, "
        "noticed after the data were seen, reads as companions predict; no single reading reproduces every statistic. "
        f"(5) In the project's DR4 extracts a RUWE is missing for {D('rw.missing', '10')} to {D('rw.missing', '16')} % of stars, as "
        "DR4's data model prescribes for astrometry from modules other than AGIS (non-single-star, crowded-field and environment "
        f"solutions): {D('rw.nss', '68')} % of listed astrometric non-single-star candidate components lack one, against "
        f"{D('rw.nss', '6.9')} %; such stars carry ipd_frac_multi_peak = 0 by DR4's definition, so an ipd cut cannot act on them, "
        "and their AGIS RUWE is kept in all_source_astrometry. These are measurements on the extracts plus a pointer to the data "
        "model, not a new property of DR4; the lane's model of core and blend is NOT REPRODUCED. (6) Two per-pair companion "
        "models failed their own mock calibration: no per-pair gamma exists. (7) An epoch radial-velocity stability veto was "
        "frozen, with its scorer, before any epoch radial velocity was fetched or read (the owner's approval to fetch preceded "
        "the criteria by five minutes); its forecast separates the registered-size boost from DR4-rate companions by "
        f"S = {D('rv.res.sep', '1.90')} / {D('rv.res.sep', '2.82')} on about {D('rv.res.PDR4', '3,158')} quiet pairs, has no "
        f"power against the high companion corner ({D('rv.res.sep', '0.32')} / {D('rv.res.sep', '0.49')}), and 5 sigma is out "
        "of reach. Two readings, a gravity boost at low "
        "acceleration and unrecognised companions with measurement effects, are given at equal strength in every section.</p>"
        "<p>Files: the PDF (four charts) and an archive with a reader's README, the scripts that made the note (the source, "
        "build and audit scripts need the project's repository or its TeX set-up), the data tables with the file and line of "
        "every number, and the six pre-registration files verbatim with their git blob and commit hashes.</p>")
META_D = {"metadata": {"upload_type": gm["upload_type"], "publication_type": gm["publication_type"], "language": gm["language"],
                       "title": TITLE, "version": "1.0", "creators": gm["creators"], "description": DESC,
                       "keywords": ["wide binaries", "Gaia DR4", "RUWE", "hidden companions", "injection test",
                                    "pre-registration", "epoch radial velocities"],
                       "license": gm["license"],
                       "related_identifiers": [{"identifier": DOI[k], "relation": gm["relation"][0], "resource_type": gm["resource_type"][0]}
                                               for k in ("gex1", "first1", "xa1", "wbd1", "results")]},
          "built_from": {"creators_license": gm["source"], "pin": FJ["pin_short"],
                         "record": "NEW standalone record (not a new version of any other record)",
                         "status": "built by wbn1_build.py; deposit status is kept in the kit README, outside the archive"}}
json.dump(META_D, open(os.path.join(HERE, META), "w"), indent=1, ensure_ascii=False)
P(f"metadata: {META} (creators, upload type and licence {gm['license']} copied from GEX1; relation '{gm['relation'][0]}')")

# ---------------------------------------------------------------- archive (deterministic)
names = sorted(ARCHIVE_FILES + ["data/" + f for f in os.listdir(os.path.join(HERE, "data")) if f.endswith((".csv", ".json"))]
               + ["charts/" + f for f in os.listdir(os.path.join(HERE, "charts")) if f.endswith((".pdf", ".png"))]
               + ["prereg/" + f for f in os.listdir(os.path.join(HERE, "prereg"))])
man = {}
with zipfile.ZipFile(os.path.join(HERE, ZIP), "w") as z:
    for n in names:
        b = open(os.path.join(HERE, n), "rb").read()
        zi = zipfile.ZipInfo(f"WBN1/{n}", date_time=(2026, 12, 5, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        zi.external_attr = 0o644 << 16
        z.writestr(zi, b); man[n] = hashlib.sha256(b).hexdigest()
sha = lambda f: hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest()
pre = json.load(open(os.path.join(HERE, "data", "prereg_manifest.json")))
json.dump({"deposit": {PDF: sha(PDF), ZIP: sha(ZIP)}, "archived": man,
           "prereg_verbatim": {f"prereg/{k}": {"git_blob": v["git_blob"], "commit": v["last_commit_at_pin"], "path": v["path"]}
                               for k, v in pre["files"].items()}, "pin": FJ["pin"]},
          open(os.path.join(HERE, MANI), "w"), indent=1, sort_keys=True)
P(f"archive: {ZIP}, {len(names)} files, fixed timestamps, sorted names")
for f in (PDF, ZIP):
    P(f"md5 {f} {hashlib.md5(open(os.path.join(HERE, f), 'rb').read()).hexdigest()}")
finish("BUILD: FINAL", 0)
