#!/usr/bin/env python3
"""ARA2 paper generator: facts -> constraint table -> LaTeX -> PDF (tectonic, offline, sandboxed).

The Gaia DR4 wide-binary fit carried NO registered label when this was written. Every number in the paper is read
here from a committed output of this lane, from the frozen pipeline's fit lines, or from the registered constants
listed in REG below with their source; ara2_audit.py re-derives them independently and compares.
Usage: python3 ara2_paper.py      (writes ara2_facts.json, constraint_table.json, paper/ARA2_paper.tex, paper/ARA2_paper.pdf)
"""
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUTD = os.path.join(HERE, "paper")
os.makedirs(OUTD, exist_ok=True)
SANDBOX = ["nice", "-n", "15", "sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]
FITLINES = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out"

D = json.load(open(os.path.join(HERE, "ara2_derive.json")))
Q = json.load(open(os.path.join(HERE, "q2_aqual_new.json")))
V = json.load(open(os.path.join(HERE, "ara2_verify_si.json")))
fl = open(os.path.join(ROOT, FITLINES)).read().splitlines()


def grab(pattern):
    for line in fl:
        if re.search(pattern, line):
            return line.strip()
    raise SystemExit("fit line not found: " + pattern)


fit_can = grab(r"catalog \[a0 canonical\]")
fit_alt = grab(r"catalog \[a0 alt footing\]")
i_can = next(i for i, l in enumerate(fl) if "catalog [a0 canonical]" in l)
i_alt = next(i for i, l in enumerate(fl) if "catalog [a0 alt footing]" in l)
band_can = fl[i_can + 2].strip()
band_alt = fl[i_alt + 2].strip()


def tx(v, fmt):
    """Scientific number as LaTeX: 3.19\\times10^{-26}."""
    m, e = (fmt % v).split("e")
    return f"{m}\\times10^{{{int(e)}}}"


def num(pat, s, k=1):
    return re.search(pat, s).group(k)


F = {}
F["g_can"] = num(r"gamma_inf = ([0-9.]+)", fit_can); F["s_can"] = num(r"\+- ([0-9.]+)", fit_can)
F["g_alt"] = num(r"gamma_inf = ([0-9.]+)", fit_alt); F["s_alt"] = num(r"\+- ([0-9.]+)", fit_alt)
F["d_floor_can"] = num(r"canonical 1\.1614 = ([+-][0-9.]+)", band_can)
F["d_top_can"] = num(r"top 1\.1814 = ([+-][0-9.]+)", band_can)
F["d_floor_alt"] = num(r"alt 1\.1917 = ([+-][0-9.]+)", band_alt)
F["d_top_alt"] = num(r"top 1\.2267 = ([+-][0-9.]+)", band_alt)
F["d_newton_can"] = num(r"Newton 1\.000 = ([+-][0-9.]+)", fl[i_can + 1])
F["d_newton_alt"] = num(r"Newton 1\.000 = ([+-][0-9.]+)", fl[i_alt + 1])
fd = D["facts"]
F["a0_can"] = f"{fd['a0_canonical']:.4e}"; F["a0_alt"] = f"{fd['a0_alt']:.4e}"
F["a0_can_tex"] = tx(fd['a0_canonical'], "%.4e"); F["a0_alt_tex"] = tx(fd['a0_alt'], "%.4e")
F["C"] = f"{fd['C_Finf']:.3f}"
F["lam_ratio"] = f"{fd['Lambda_in_over_Lambda']:.3f}"
F["lam_step_sat"] = f"{fd['Lambda_step_accel_Saturn']:.1e}"
F["lam_step_sat_tex"] = tx(fd['Lambda_step_accel_Saturn'], "%.1e")
F["tail_earth_can"] = f"{fd['tail_log10_canonical_Earth (1 AU)']:.0f}"
F["tail_earth_alt"] = f"{fd['tail_log10_alt_Earth (1 AU)']:.0f}"
F["tail_mars_can"] = f"{fd['tail_log10_canonical_Mars']:.0f}"
F["tail_sat_can"] = f"{fd['tail_log10_canonical_Saturn']:.0f}"
F["tail_sat_alt"] = f"{fd['tail_log10_alt_Saturn']:.0f}"
F["cT"] = f"{fd['cT_mass_term_bound']:.1e}"
F["cT_tex"] = tx(fd['cT_mass_term_bound'], "%.1e")
rows = {(r["footing"], r["g_ext"]): r for r in Q["rows"]}
rec = {(r["footing"], r["g_ext"]): r for r in V["values"]["Q2_record_solver"]}
for f in ("canonical", "alt"):
    for ge, tag in ((1.778e-10, "p"), (2.078e-10, "a"), (2.32e-10, "t")):
        r = rows[(f, ge)]
        F[f"Q2_{f}_{tag}"] = f"{r['Q2_abs_s-2']:.2e}"
        F[f"Q2tex_{f}_{tag}"] = tx(r['Q2_abs_s-2'], "%.2e")
        F[f"park_{f}_{tag}"] = f"{r['over_park_2sigma']:.2f}"
        F[f"hees_{f}_{tag}"] = f"{r['over_hees_2sigma']:.2f}"
        F[f"qzz_{f}_{tag}"] = f"{abs(r['qzz']):.4f}"
        F[f"parkrec_{f}_{tag}"] = f"{rec[(f, ge)]['over_park']:.2f}"
        F[f"eta_{f}_{tag}"] = f"{r['eta']:.4f}"
qr = {(d["footing"], d["g_ext"]): d for d in V["values"]["qumond_rows"]}
F["aq_over_qm_min"] = f"{min(d['aqual_over_qumond'] for d in qr.values()):.2f}"
F["aq_over_qm_max"] = f"{max(d['aqual_over_qumond'] for d in qr.values()):.2f}"
F["qumond_f23"] = f"{abs(V['values']['qumond_eta2479']['ibp']):.4f}"
F["qzz_f24_new"] = f"{abs(Q['controls']['f24_eta2479_qzz']):.4f}"
# the quadrupole's radial tide at the planets, (2/3) Q2 r (pole), against the constant-radial bounds (Sun at rest)
AUm, GMs = 1.495978707e11, 6.67430e-11 * 1.98892e30
for f in ("canonical", "alt"):
    q2 = rows[(f, 1.778e-10)]["Q2_abs_s-2"]
    F[f"tide_mars_{f}"] = f"{(2/3)*q2*1.5237*AUm/1.4e-15:.1f}"
    F[f"tide_sat_{f}"] = f"{(2/3)*q2*9.5826*AUm/7.0e-15:.1f}"
# registered and post hoc numbers of 2 December 2026 quoted in the text, each with its source (POST = post hoc)
F.update({"lab_dn_can": "2.19", "lab_dn_alt": "2.75", "lab_da_can": "0.38", "lab_da_alt": "0.60",   # outcome_map_dr4.out lines 4, 11
          "R_val": "1.1033", "R_err": "0.1590",                                                   # lead session, R statistic (registered step)
          "clean_rb": "0.010", "clean_err": "0.015",                                              # POST: DR4HC1 cleanest RUWE third
          "lowm_rb": "0.077", "lowm_err": "0.014", "highm_rb": "0.014", "highm_err": "0.012",     # POST: DR4NZ1 mass halves
          "move_q2": "0.013", "move_wb": "1.4e-4", "clock_kms": "0.33--0.35", "xstar": "3.187"})  # ARA3 family N RESULT

# registered constants and sources (not computed here)
REG = {"band_can": "1.1614--1.1814", "band_alt": "1.1917--1.2267", "npairs": "7,416",
       "doi_note": "10.5281/zenodo.24760341", "park": "5.2\\times10^{-27}", "hees": "9.0\\times10^{-27}",
       "xcop": "1.65--2.0", "cmb_share": "5.41"}

# ------------------------------------------------------------------ the constraint table (ARA2 FROZEN_CRITERIA section 2)
T = [
    ("W", "Wide binaries (registered band, registered label of 2 December 2026)", "NOT EVALUATED",
     f"The registered label is UNDECIDED on both footings (distances with $\\sigma_{{\\rm sys}}$: +{F['lab_dn_can']} / +{F['lab_dn_alt']} from Newton, {F['lab_da_can']} / {F['lab_da_alt']} below Arm A's floor). "
     f"Arm A's band ({REG['band_can']} canonical, {REG['band_alt']} alt) is this action's prediction ONLY for binaries at rest in the clock frame; binaries moving through it are Newtonian (family N). "
     f"by limit (b). Fit: {F['g_can']} $\\pm$ {F['s_can']} ({F['d_floor_can']} / {F['d_top_can']} $\\sigma_{{\\rm fit}}$ to floor / top); "
     f"alt {F['g_alt']} $\\pm$ {F['s_alt']} ({F['d_floor_alt']} / {F['d_top_alt']}). Statistical error only.",
     "pipeline fit lines (release folder, commit f099fe2f8c)"),
    ("S1", "PPN $\\gamma$, $\\beta$ (Solar System)", "NOT EVALUATED",
     f"$\\Phi=\\Psi$ in the static limit gives $\\gamma=1$; $\\beta$ was not derived. The isolated Sun's monopole tail is $10^{{{F['tail_earth_can']}}}$ of $g_N$ at 1\\,AU, but the external-field tide is not small (rows S2, S3).",
     "ara2\\_derive.py S2, G1"),
    ("S2", "Planetary anomalous acceleration (Sun at rest in the clock frame)", "FAILS",
     f"The monopole tail is negligible ($10^{{{F['tail_mars_can']}}}$ at Mars), but the quadrupole's radial tide, $(2/3)Q_2r$, is {F['tide_mars_canonical']}$\\times$ / {F['tide_sat_canonical']}$\\times$ the Mars / Saturn bounds (canonical; alt {F['tide_mars_alt']}$\\times$ / {F['tide_sat_alt']}$\\times$).",
     "ara2\\_derive.py G1"),
    ("S3", "External-field quadrupole $Q_2$ (Cassini, ephemerides)", "FAILS",
     f"At the prereg's primary field $1.778\\times10^{{-10}}$: $|Q_2| = {F['Q2tex_canonical_p']}$ s$^{{-2}}$ = {F['park_canonical_p']}$\\times$ the Park 2026 2$\\sigma$ ceiling, {F['hees_canonical_p']}$\\times$ Hees 2014 (canonical); "
     f"${F['Q2tex_alt_p']}$ = {F['park_alt_p']}$\\times$ / {F['hees_alt_p']}$\\times$ (alt). Record's solver: {F['parkrec_canonical_p']}$\\times$ / {F['parkrec_alt_p']}$\\times$.",
     "q2\\_aqual\\_new.py; ara2\\_verify\\_si.py V6"),
    ("S4", "PPN $\\alpha_1$, $\\alpha_2$", "NOT EVALUATED",
     "Not computed for this $J$. Khronon theories with $\\beta=\\lambda=0$ have $(\\beta+\\lambda)$ in a denominator of $\\alpha_2$ (Bonetti \\& Barausse 2015).",
     "ARA1 look-up L2"),
    ("M", "Milky Way curve measured on Gaia DR4", "NOT EVALUATED",
     "The registered scorers (MWB1, LFL1) run form B's sealed curves and take no law as input; a new curve would need a code change, which the criteria forbid.",
     "lfl1\\_score.py header; criteria row M"),
    ("R", "Rotation curves, radial acceleration relation", "NOT EVALUATED",
     "No committed, labelled SPARC score for this kernel at the framework's $a_0$ on both footings. Nearest: with $a_0$ profiled it beats every Cassini-safe kernel; as modified gravity, SPARC discs prefer the algebraic relation to its disc field.",
     "STANDING.md lines 386, 388"),
    ("L1", "Lensing: light and matter see one potential", "PASSES", "$\\Phi=\\Psi$ derived from the action for static lenses.", "ara2\\_derive.py S2"),
    ("L2", "Galaxy--galaxy lensing data", "NOT EVALUATED", "Scored in the record only for other kernels.", "ARA1 table A"),
    ("G", "Gravitational-wave speed", "PASSES",
     f"$c_T=c$ in the principal part on the backgrounds computed (FRW, Minkowski, static weak field); exactly GR on FRW and Minkowski; the algebraic term shifts 100\\,Hz waves by $\\le {F['cT_tex']}$.",
     "ara2\\_derive.py T1--T3"),
    ("H1", "No ghost", "FAILS", f"Carried by a dynamical clock, this kernel violates the clock-inertia condition $(yq)'\\ge0$: a ghost or a tachyon (the record's 243/243 scan); the clock's longitudinal coefficient changes sign above {F['xstar']}\\,$a_0$, near every star.", "record review 2026-09-22 lines 270--276; ARA3 family N"),
    ("H2", "No gradient instability", "FAILS",
     f"The potential's static operator is elliptic ($d(x\\mu)/dx>0$), but the clock's own longitudinal coefficient changes sign above {F['xstar']}\\,$a_0$ with local growth inside; there is no linear Newtonian limit on Minkowski.",
     "ara2\\_derive.py K2, H1; ARA3 family N; red team"),
    ("H3", "Causality (instantaneous modes)", "FAILS",
     "The clock's constraint is elliptic, so it acts instantaneously in the clock's frame: strict light-cone causality fails. Its size is not computed.",
     "structure of the action; record v3: same property"),
    ("C", "Clusters", "FAILS", f"The kernel leaves {REG['xcop']}$\\times$ the baryons missing at $R_{{500}}$ on X-COP.", "STANDING.md line 355"),
    ("B", "CMB era", "FAILS",
     f"No cold component: the CMB needs one of {REG['cmb_share']} times the baryons; baryons alone are excluded.",
     "FINAL\\_THEORY line 53; STANDING.md line 343"),
]
json.dump(F, open(os.path.join(HERE, "ara2_facts.json"), "w"), indent=1)
json.dump([{"row": r, "constraint": c, "word": w, "number": n, "source": s} for r, c, w, n, s in T],
          open(os.path.join(HERE, "constraint_table.json"), "w"), indent=1)

# ------------------------------------------------------------------ the paper
tab = "\n".join(f"{r} & {c} & \\textbf{{{w}}} & {n} & {s} \\\\" for r, c, w, n, s in T)
TEX = r"""%% ARA2 paper. GENERATED by ara2_paper.py from the lane's outputs; do not edit by hand.
\documentclass[10pt]{article}
\usepackage[margin=0.85in]{geometry}
\usepackage{amsmath,amssymb}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\usepackage{microtype}
\usepackage{booktabs,array,longtable}
\usepackage{enumitem}
\usepackage{xcolor}
\usepackage[hidelinks]{hyperref}
\hypersetup{pdftitle={The Bare a0 Law Made Relativistic}}
\setlist{nosep,leftmargin=1.3em}
\setlength{\parskip}{4pt}\setlength{\parindent}{0pt}
\sloppy
\begin{document}
\begin{center}
{\LARGE\bfseries The Bare $a_0$ Law Made Relativistic:\\[2pt] One Action, Which Fails the Solar System at Rest,\\[2pt] Goes Newtonian in Motion and Is Unhealthy}\\[8pt]
{\small A note of an AI-assisted research record. Not peer reviewed. Written on 2 December 2026.}
\end{center}

\section*{In plain words (page one)}

\textbf{This construction fails.} For a Sun at rest in its clock field, its own law bends the Sun's field at a few
thousand times the Earth--Sun distance by @park_canonical_p@ times (canonical footing) and @park_alt_p@ times
(alternative footing) more than the planets' orbits allow. For the real Sun and real wide binaries, which move through
the clock field at more than 220\,km\,s$^{-1}$, its own equations strip the effect and both go Newtonian. Carried by
this clock, the kernel is also unhealthy (a ghost or tachyon near every star). Everything below is written with these
failures in view.

\textbf{What was measured.} On 2 December 2026 the European Space Agency released Gaia DR4. The record's
pre-registered pipeline compared how fast pairs of stars orbit each other at 2,000 to 30,000 times the Earth--Sun
distance with what Newton predicts. For @npairs@ pairs the velocity ratio came out @g_can@ $\pm$ @s_can@ on the canonical
footing and @g_alt@ $\pm$ @s_alt@ on the alternative footing (statistical errors; DOI @doi_note@); Newton predicts
1.000. \textbf{The registered label is UNDECIDED on both footings}: with the systematic error added the fit sits
+@lab_dn_can@ / +@lab_dn_alt@ standard errors from Newton and @lab_da_can@ / @lab_da_alt@ below the bare law's floor, so
the registered test excludes neither Newtonian wide binaries nor the bare law. The once-only R statistic reads
@R_val@ $\pm$ @R_err@, also undecided. Pairs with unseen companions can only push the ratio up. Post hoc checks
(no registered weight) find the excess concentrated in the noisier pairs: the cleanest third by astrometric quality
reads @clean_rb@ $\pm$ @clean_err@, and the high-mass half @highm_rb@ $\pm$ @highm_err@, both close to Newton,
against @lowm_rb@ $\pm$ @lowm_err@ for the low-mass half.

\textbf{What this paper is.} A construction written the night the first number came in. The record's adopted theory
remains form B, which predicts Newtonian wide binaries, unless its owner decides otherwise. This paper adopts
nothing, and it does not say that the data support the theory it describes.

\textbf{The theory in one paragraph.} Take Einstein's general relativity and add one thing: a preferred way of slicing
spacetime into moments of time (a ``clock field''). The only new term depends on how strongly the clock's observers are
accelerated. Where accelerations are large the term switches off exponentially fast; where they fall to about
$10^{-10}$\,m\,s$^{-2}$, it changes the pull of gravity exactly as the wide-binary law registered before the data
(``Arm A'') says, for systems at rest in the clock field. The scale $a_0 = \tfrac12 c\sqrt{G\rho_\Lambda}$ is set by the
dark-energy density; the factor $\tfrac12$ was fitted, not derived. Gravitational waves travel at the speed of light,
light is bent by the same potential that moves matter, and there is no dark-matter particle.

\textbf{What it gets right.} Gravitational waves at $c$; light and matter feel one potential; for a system at rest in
the clock field its slow, weak-field limit is exactly the registered wide-binary kernel (band @band_can@ canonical,
@band_alt@ alt).

\textbf{What it gets wrong.} The Solar System for a Sun at rest ($|Q_2| = @Q2tex_canonical_p@$ and
$@Q2tex_alt_p@$\,s$^{-2}$ against $@park@$, and the planets' orbits by @tide_mars_canonical@ to @tide_sat_alt@ times); the wide-binary
boost for moving binaries (Newtonian); health (the clock-inertia condition fails for this kernel); the cosmic microwave
background (no cold component); clusters (@xcop@ times the baryons missing); and light-cone causality (the clock acts
instantaneously).

\textbf{What nobody has checked.} The Milky Way rotation curve measured on Gaia DR4; a labelled rotation-curve score
for this kernel; galaxy--galaxy lensing data; $\alpha_1$, $\alpha_2$ and $\beta$; the frame of the clock field inside
galaxies; and the cosmology of a vacuum energy that is @lam_ratio@ of its cosmic value inside strongly accelerated
regions.

\newpage
\section{The measurement}
The frozen pipeline's own lines, verbatim:\\
\texttt{\small @fit_can_tt@}\\
\texttt{\small @fit_alt_tt@}\\
With the systematic error the registered label is UNDECIDED on both footings (\texttt{outcome\_map\_dr4.out}).
The pipeline's printed parallel/perpendicular split mixes two angle frames and is not used here.

\section{What already existed (the inventory)}
Before anything was built, an inventory (ARA1, commit 704b42a377) asked whether a relativistic theory with this
wide-binary limit already exists. Its answer: in neither the record nor the literature.
\begin{itemize}
\item \textbf{The record.} Its one completion with this limit (an AeST embedding of 2026) fails the same Solar-System
quadrupole and the preferred-frame bound, and was withdrawn.
\item \textbf{The literature.} AQUAL, BIMOND, AeST, Ho\v{r}ava-type khronon MOND and generalised Einstein-aether can
carry the kernel by choosing a free function. With this kernel, each inherits its published Cassini failure (Hees et
al.\ 2016; Desmond, Hees \& Famaey 2024; Park et al.\ 2026), and none has published its own quadrupole or a wide-binary
prediction.
\item \textbf{The screen.} The record's adopted action screens the Sun with a length of at least 21.7\,pc. That screen
was introduced for Cassini and the planets, and the same length makes wide binaries Newtonian.
\end{itemize}

\section{The action, and where it came from}
\textbf{Starting point.} The frozen rule picks the record's own khronon action (v3/v3s, adopted 2026-11-04), whose
literature parents are Blanchet \& Marsat (2011) and Blanchet \& Skordis (2024). Three changes, and only three:
\begin{enumerate}
\item The function $J$ is replaced, so that the static limit is Arm A's kernel rather than the simple law.
\item The stiffness term and its auxiliary field are removed. That is the screen that made wide binaries Newtonian.
\item The dust term is removed, so there is no cold component.
\end{enumerate}
\begin{align*}
S &= \frac{c^3}{16\pi G}\int d^4x\sqrt{-g}\,\big[R - 2J(Y)\big] + S_{\rm m}[g,\psi],\\
J(Y) &= \Lambda - 2a^2 F\!\left(\sqrt{Y}/a\right),\qquad F(u)=\int_0^u[1-\mu(s)]\,s\,ds,\qquad a^2=\frac{\Lambda}{32\pi},\\
u_\mu &= -cN\,\partial_\mu\tau,\quad A_\mu = u^\nu\nabla_\nu u_\mu,\quad Y=A_\mu A^\mu,\qquad
x(\mu)=\frac{[\ln(1-\mu)]^2}{\mu}.
\end{align*}
Here $\tau$ is the clock field (the khronon), $A_\mu$ the acceleration of its observers, and $\mu$ the AQUAL form of
Arm A's $\nu(y)=1/(1-e^{-\sqrt y})$. With $a=a_0/c^2$ one has $a_0=c^2\sqrt{\Lambda/32\pi}=\tfrac12c\sqrt{G\rho_\Lambda}$
($\kappa=\tfrac12$, fitted): $@a0_can_tex@$\,m\,s$^{-2}$ on the canonical footing. The alternative footing ($a_0=@a0_alt_tex@$\,m\,s$^{-2}$,
set by the critical density) cannot be written with $\Lambda$ alone and is taken as an input.

\section{The five limits, derived}
\begin{itemize}
\item \textbf{(a) General relativity at high acceleration.} $1+J'(Y)=\mu$ and $1-\mu=e^{-\sqrt{x\mu}}$, so the change is
exponentially small: $10^{@tail_earth_can@}$ at 1\,AU and $10^{@tail_sat_can@}$ at Saturn (canonical).
$J$ tends to $\Lambda(1-C/16\pi)$ with $C=@C@$, so the vacuum energy inside strongly accelerated regions is @lam_ratio@
of the cosmic value. Its pull at Saturn is $@lam_step_sat_tex@$\,m\,s$^{-2}$.
\item \textbf{(b) Arm A's kernel.} The second-order part of $\sqrt{-g}R$ for a static weak field gives the same field
equations as $2|\nabla\Psi|^2-4\nabla\Phi\cdot\nabla\Psi$; this was checked symbolically from the curvature. With the
$J$ term the $\Psi$ equation forces $\Phi=\Psi$, and the $\Phi$ equation is
$\nabla\cdot[(1+J')\nabla\Phi]=4\pi G\rho$, with $1+J'=\mu$. That is one-field AQUAL with Arm A's $\nu$ and no length.
\item \textbf{(c) Waves at $c$.} A tensor wave enters $Y$ only algebraically, so the principal part is that of general
relativity. On FRW and Minkowski backgrounds $A=0$, $J=\Lambda$, and the tensor sector is exactly GR. On a galactic
background the algebraic term shifts 100\,Hz waves by at most $@cT_tex@$.
\item \textbf{(d) Lensing.} $\Phi=\Psi$.
\item \textbf{(e) No particle.} There is no dust or particle term.
\end{itemize}

\section{The constraint table}
{\footnotesize
\begin{longtable}{@{}p{0.04\linewidth}p{0.18\linewidth}p{0.11\linewidth}p{0.41\linewidth}p{0.14\linewidth}@{}}
\toprule
row & constraint & word & number or reason & source\\ \midrule
@TABLE@
\bottomrule
\end{longtable}}
The Solar-System quadrupole at the other two external fields: @park_canonical_a@$\times$ and @park_canonical_t@$\times$ Park
(canonical); @park_alt_a@$\times$ and @park_alt_t@$\times$ (alt). AQUAL sits @aq_over_qm_min@--@aq_over_qm_max@ times above
QUMOND at the six points.

\section{What would falsify it, and what already does}
\begin{itemize}
\item \textbf{The Solar System already does.} As written the theory is excluded by row S3 at every external field and on
both footings.
\item \textbf{What an escape would need.} A theory that keeps Arm A's wide-binary law would have to suppress the Sun's
quadrupole by at least six times relative to this kernel while keeping the boost for stars in the same Galactic field.
The record's own analysis finds that screens keyed on the external field cannot do this. No such theory exists in the
record or the literature (ARA1).
\item \textbf{What DR4 can still do.} When the wide-binary label exists it can add a FAILS to row W. It cannot remove the
FAILS in row S3.
\end{itemize}

\section{How the numbers were checked}
\begin{itemize}
\item \textbf{Independent second calculation in SI.} Every number in the table has one: $a_0$ by two routes; the kernel
by two inversions; $J'$ by two quadratures.
\item \textbf{$Q_2$ by two codes.} The new solver and the record's own solver agree within 1\,\% on a refined grid. A
QUMOND integral, done two ways, reproduces the record's value @qumond_f23@ and sits below AQUAL.
\item \textbf{Twins (planted errors).}
\begin{itemize}
\item A wrong sign of the $J$ term fails the static-limit and GR-limit checks.
\item Two wrong high-acceleration limits fail the kernel and planetary checks.
\item A planted error inside the $Q_2$ operator fails the known-answer check.
\item One twin, planted on the far boundary, did not bite and is reported as such.
\end{itemize}
\item \textbf{Lean.} A Lean file certifies the arithmetic identities (the $a_0$ law, the kernel inversion, the chain
rule of the static limit, the ratios in row S3); its twin fails to compile.
\end{itemize}

\section{Provenance}
\begin{itemize}
\item Owner decision 2026-12-02l.
\item Criteria: ARA1 0503044938 and ARA2 c5c38532f1, each committed alone before any work.
\item Inventory: ARA1 704b42a377.
\item Files: \texttt{closure\_2026\_12\_03/ARA2\_bare\_law\_relativistic\_action/}.
\item The fit: DOI @doi_note@.
\end{itemize}
$\kappa=\tfrac12$ fitted; the two footings are never pooled. The paper adopts nothing.
\end{document}
"""
subs = dict(F)
subs.update(REG)
subs["tail_earth_can_abs"] = F["tail_earth_can"].lstrip("-")
subs["fit_can_tt"] = fit_can.replace("_", r"\_").replace("+-", r"+-")
subs["fit_alt_tt"] = fit_alt.replace("_", r"\_")
subs["park"] = REG["park"]
tex = TEX.replace("@TABLE@", tab)
for k, v in subs.items():
    tex = tex.replace("@" + k + "@", str(v))
left = re.findall(r"@[A-Za-z0-9_]+@", tex)
if left:
    raise SystemExit("unfilled placeholders: " + ", ".join(sorted(set(left))))
tpath = os.path.join(OUTD, "ARA2_paper.tex")
open(tpath, "w").write(tex)
r = subprocess.run(SANDBOX + ["tectonic", "--only-cached", "ARA2_paper.tex"], cwd=OUTD, capture_output=True, text=True)
open(os.path.join(OUTD, "ARA2_paper_build.txt"), "w").write(r.stdout + r.stderr)
print("tectonic exit", r.returncode)
sys.exit(r.returncode)
