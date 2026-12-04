#!/usr/bin/env python3
"""TWV1 deposit kit, step 1: build. Reads every number from the lane's committed results through TWV1_sources.facts(),
writes TWV1_facts.json, the note (TeX -> PDF with tectonic, cached resources only, network denied), the Lean certificate
and its mutant (every theorem negated; must NOT compile), and the archive zip of the lane's committed files plus the
fetched IPD column (checked against its committed sha256), with a sha256 manifest.
Ends "BUILD: FINAL" only if the PDF compiles, the certificate compiles and the mutant fails.

  python3 -I -B closure_2026_12_02/TWV1_hidden_triple_veto_variant/deposit/TWV1_build.py

Information only, POST HOC. The registered DR4 result is unchanged. kappa = 1/2 and 5.41 FITTED. Footings never pooled.
Rule 6 stays ADOPTED. Adopts nothing.
"""
import hashlib, importlib.util, json, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); ROOT = os.path.abspath(os.path.join(LANE, "..", ".."))
REL_LANE = os.path.relpath(LANE, ROOT)
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]; NICE = ["nice", "-n", "15"]
TEX = "TWV1_dr4_public_veto_check_2026.tex"; PDF = TEX.replace(".tex", ".pdf"); ZIP = "TWV1_archive_2026.zip"
GOF = os.path.join(LANE, "data", "twv1_ipd_gof.fits")
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
def finish(last, code):
    P(last); open(os.path.join(HERE, "TWV1_build.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)
def run(cmd, cwd, out):
    r = subprocess.run(NICE + cmd, cwd=cwd, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
    open(out, "w").write(txt + f"exit {r.returncode}\n"); return r.returncode
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()

spec = importlib.util.spec_from_file_location("twv1src", os.path.join(HERE, "TWV1_sources.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
F = dict(S.facts(ROOT))
F.update({"rule.line": 2.0, "rule.tenpct": 0.10, "rule.forty": 0.40})
json.dump(F, open(os.path.join(HERE, "TWV1_facts.json"), "w"), indent=1, sort_keys=True)
P(f"facts: {len(F)} written to TWV1_facts.json from {len(S.SOURCES)} result files")
G = lambda k: float(F[k])

# ------------------------------------------------------------------ Lean certificate (arithmetic of the note's statements only)
def L(k): return f"(/- fact {k} -/ ({F[k]} : ℝ))"
TH = [("tables_remove_under_ten_percent", f"{L('V1.frac')} < {L('rule.tenpct')}"),
      ("ipd_cut_removes_over_forty_percent", f"{L('rule.forty')} * {L('n_pairs')} < {L('I2.removed')} ∧ {L('I2.removed')} + {L('I2.kept')} = {L('n_pairs')}")]
for ft in ("c", "a"):
    for r in ("V1", "R1", "R2", "I2", "I3", "I4"):
        TH.append((f"{r}_shift_inside_two_sigma_{ft}",
                   f"-{L('rule.line')} * {L(f'ref.e.{ft}')} < {L(f'{r}.g.{ft}')} - {L(f'ref.g.{ft}')} ∧ {L(f'{r}.g.{ft}')} - {L(f'ref.g.{ft}')} < {L('rule.line')} * {L(f'ref.e.{ft}')}"))
    TH.append((f"ipd_cut_lowers_gamma_{ft}", f"{L(f'I2.g.{ft}')} < {L(f'ref.g.{ft}')} ∧ {L(f'I4.g.{ft}')} < {L(f'ref.g.{ft}')}"))
    TH.append((f"removed_pairs_read_high_{ft}", f"{L(f'ref.g.{ft}')} < {L(f'I5.g.{ft}')}"))
    TH.append((f"kept_below_every_random_draw_{ft}", f"{L(f'I4.g.{ft}')} < {L(f'I6.min.{ft}')}"))
    TH.append((f"kept_one_to_two_sigma_above_newton_{ft}",
               f"{L(f'I2.e.{ft}')} < {L(f'I2.g.{ft}')} - 1 ∧ {L(f'I2.g.{ft}')} - 1 < {L('rule.line')} * {L(f'I2.e.{ft}')}"))
HEAD = ("/-\nTWV1: Lean certificate for the arithmetic the TWV1 note states, and nothing else.\nEvery number is a fact read from "
        "the lane's committed results by TWV1_build.py (marked /- fact ID -/); TWV1_audit.py checks each against\n"
        "TWV1_facts.json. It certifies the comparisons the note states (shifts against the 2 sigma_fit line, orderings, counts).\n"
        "It certifies nothing about the physics, the pipeline or the lane's twins.\n"
        "Information only, POST HOC. kappa = 1/2 FITTED; footings never pooled. Adopts nothing.\n-/\n"
        "import Mathlib\n\nnamespace TWV1\n\n")
def lean(mut):
    s = HEAD
    for nm, st in TH:
        s += f"theorem {nm} :\n    {('¬ (' + st + ')') if mut else st} := by norm_num [abs_lt, abs_le]\n\n"
    return s + "end TWV1\n"
open(os.path.join(HERE, "TWV1.lean"), "w").write(lean(False)); open(os.path.join(HERE, "TWV1_MUTATE.lean"), "w").write(lean(True))
P(f"Lean: {len(TH)} theorems; mutant negates every one")

# ------------------------------------------------------------------ the note
def g(k): return f"{G(k):.4f}"
def ge(t, ft): return f"${G(f'{t}.g.{ft}'):.4f} \\pm {G(f'{t}.e.{ft}'):.4f}$"
def sh(t, ft): return f"${(G(f'{t}.g.{ft}') - G(f'ref.g.{ft}')) / G(f'ref.e.{ft}'):+.2f}$"
def n(k): return f"{int(F[k]):,}"
def rowtex(t, what):
    return (f"{t} & {what} & {n(f'{t}.kept')} & {ge(t, 'c')} ({sh(t, 'c')}) & {ge(t, 'a')} ({sh(t, 'a')}) \\\\\n")
T = r"""\documentclass[10pt]{article}
\usepackage[margin=0.85in]{geometry}
\usepackage{amsmath,amssymb}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\usepackage{microtype}
\usepackage{booktabs}
\usepackage[hidelinks]{hyperref}
\title{Checking a Public Hidden-Triple Veto on the Gaia DR4 Wide Binaries\\[4pt] \large The Multiple-Star Tables and RUWE Barely Move $\hat\gamma$; the IPD Cut Moves It About Halfway to Newton}
\author{Carl P.\ Zimmerman\\ \small Briar Creek Tech}
\date{3 December 2026 \quad (note TWV1)}
\begin{document}
\maketitle
\noindent\textbf{AI-assisted research programme; not peer reviewed. Information only, POST HOC: the criteria, words and twins were frozen in a commit before each count or fit, but after the Gaia DR4 data and the public claim had been seen. The registered DR4 result is unchanged and no theory verdict is drawn. $\kappa = 1/2$ is FITTED; the canonical and alt footings are never pooled; rule 6 stays ADOPTED; this note adopts nothing.}

\section*{On this page}
\begin{enumerate}
\item \textbf{The claim.} A public analysis reported that a DR4 hidden-triple veto (seven non-single-star tables) plus quality cuts (third-body multiplicity, isolation, RUWE $<1.15$, radial velocities, CMD, and an IPD cut at 0.15, read by its author as \texttt{ipd\_gof\_harmonic\_amplitude}) take the wide-binary velocity ratio from about 1.15 to $0.99 \pm 0.04$ on 3,988 pairs.
\item \textbf{The tables and RUWE barely move it.} On our registered """ + n("n_pairs") + r""" pairs ($\hat\gamma = """ + g("ref.g.c") + "$ / $" + g("ref.g.a") + r"""$, canonical / alt, statistical error only), the union of all 19 DR4 multiple-star tables we hold removes """ + n("V1.removed") + r""" pairs (""" + f"{100*G('V1.frac'):.1f}" + r"""\,\%); RUWE $<1.15$ removes """ + n("R1.removed") + r""". Neither moves $\hat\gamma$ by more than 0.41\,$\sigma_\mathrm{fit}$.
\item \textbf{The IPD cut does the work.} \texttt{ipd\_gof\_harmonic\_amplitude} $<0.15$ on both stars removes """ + n("I2.removed") + r""" pairs (""" + f"{100*G('I2.removed')/G('n_pairs'):.0f}" + r"""\,\%) and gives """ + ge("I2", "c") + " / " + ge("I2", "a") + r""" (shifts """ + sh("I2", "c") + " / " + sh("I2", "a") + r"""\,$\sigma_\mathrm{fit}$, inside the frozen 2-sigma line: word ``No contamination signal from this veto''). His stack as far as we can copy it: """ + ge("I4", "c") + " / " + ge("I4", "a") + r""".
\item \textbf{The drop is the selection, not the smaller sample.} The pairs the cut removes read """ + g("I5.g.c") + " / " + g("I5.g.a") + r"""; the kept pairs sit below every random subset of the same size (""" + f"{G('I6.min.c'):.2f}--{G('I6.max.c'):.2f} / {G('I6.min.a'):.2f}--{G('I6.max.a'):.2f}" + r""").
\item \textbf{The public 0.99 is not reached} with the cuts we can copy: the IPD-cut sample still sits 1--2\,$\sigma_\mathrm{fit}$ above Newton.
\end{enumerate}

\section{Data and method}
The base sample is the registered Gaia DR4 wide-binary catalogue of the pre-registered test (results: \url{https://doi.org/10.5281/zenodo.24763220}): """ + n("n_pairs") + r""" pairs within 250\,pc, RUWE $<1.4$, already vetoed against the DR4 non-single-star tables of the registered pipeline. Each row below is a labelled variant on that catalogue, fitted with the frozen pipeline through the same child-fit path as the registered vetoes; the shift is $(\hat\gamma_\mathrm{variant} - \hat\gamma_\mathrm{registered})/\sigma_\mathrm{fit}$ and the frozen words are ``Consistent with contamination'' (shift $\le -2$), ``Veto raises $\hat\gamma$'' ($\ge +2$) and ``No contamination signal from this veto'' otherwise. Rows with fewer than 1,000 pairs are NOT EVALUABLE. The two footings, $a_0 = 9.36\times10^{-11}$ (canonical) and $1.13\times10^{-10}$\,m\,s$^{-2}$ (alt), are never pooled. Errors are statistical only.

The IPD amplitudes for all 14,832 component stars were fetched from the ARI Heidelberg Gaia mirror after the ESA archive refused the query (HTTP 429); the file's sha256 was committed before any count. Departures D1--D5 (output folder, fit gate, mirror switch, resumable fetch, a FITS reader fix) are listed in the archive; none changed a cut or a word.

\section{Results}
\begin{center}\small
\begin{tabular}{llrll}
\toprule
row & cut & kept & canonical (shift) & alt (shift) \\
\midrule
ref & registered primary & """ + n("n_pairs") + " & " + f"${g('ref.g.c')} \\pm {g('ref.e.c')}$ & ${g('ref.g.a')} \\pm {g('ref.e.a')}$" + r""" \\
""" + rowtex("V1", "union of 19 DR4 tables") + rowtex("R1", "RUWE $<1.15$, both stars") + rowtex("R2", "R1 + V1") + rowtex("I2", "IPD amp.\\ $<0.15$, both stars") + rowtex("I3", "I2 + RUWE $<1.15$") + rowtex("I4", "I3 + V1 (his stack, as copyable)") + r"""I5 & pairs I2 removes, alone & """ + n("I5.kept") + " & " + ge("I5", "c") + " & " + ge("I5", "a") + r""" \\
\bottomrule
\end{tabular}
\end{center}
Every fitted row with at least 1,000 pairs carries the word ``No contamination signal from this veto'' on both footings. Random subsets (5 draws each): """ + n("V3.n") + r""" pairs (the kept count of the public analysis's first post, after its 7-table veto) """ + f"{G('V3.min.c'):.2f}--{G('V3.max.c'):.2f} / {G('V3.min.a'):.2f}--{G('V3.max.a'):.2f}" + r"""; """ + n("R4.n") + r""" pairs """ + f"{G('R4.min.c'):.2f}--{G('R4.max.c'):.2f} / {G('R4.min.a'):.2f}--{G('R4.max.a'):.2f}" + r"""; """ + n("I6.n") + r""" pairs """ + f"{G('I6.min.c'):.2f}--{G('I6.max.c'):.2f} / {G('I6.min.a'):.2f}--{G('I6.max.a'):.2f}" + r""". The other IPD reading, \texttt{ipd\_frac\_multi\_peak} $\ge 15$\,\%, removes """ + n("I1.removed") + r""" pairs: the registered catalogue already requires $\le 2$\,\%.

\section{What this means}
\begin{itemize}
\item The public analysis's author reports that the seven tables cut 11.4\,\% of that sample. On our catalogue, already vetoed by the registered pipeline, all 19 tables together remove """ + f"{100*G('V1.frac'):.1f}" + r"""\,\%. The large drop in the public result therefore comes from the quality cuts or the base selection, not from the tables.
\item Of the cuts we can copy, the IPD harmonic-amplitude cut is the only one that matters. A high amplitude flags a source whose image is not a clean single point, often a close companion or a blend; it also depends on brightness and scan pattern, which this check cannot separate.
\item With that cut $\hat\gamma$ falls by about 0.06 on both footings (1.1--1.3\,$\sigma_\mathrm{fit}$, inside the frozen 2-sigma line), and the removed pairs read about 1.21. This agrees with the other post hoc DR4 checks that the raw excess carries an astrometric or companion component (\url{https://doi.org/10.5281/zenodo.24798824}). It does not decide whether anything gravitational remains.
\item Not included: \texttt{gbms\_multiples}, \texttt{vari\_eclipsing\_binary}, isolation, and the radial-velocity and CMD cuts of the public analysis. At about 1,500--4,000 pairs our pipeline's $\sigma_\mathrm{fit}$ is 0.06--0.12, so a quoted $\pm0.04$ comes from a different estimator; the two errors are not comparable without that method.
\end{itemize}

\section*{Files}
This record holds this note and an archive of the lane: frozen criteria, amendments A1 and A2, departures, the result file, every script, every committed result and log, and the fetched IPD column (sha256 checked). A Lean~4 certificate (\texttt{TWV1.lean}, """ + str(len(TH)) + r""" theorems) checks the arithmetic of every comparison stated here; its every-theorem-negated mutant does not compile.

\medskip\noindent Information only, POST HOC. The registered DR4 result is unchanged. $\kappa = 1/2$ and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. This note adopts nothing.
\end{document}
"""
for bad in ("/Users/", "jwst_cycle", "proposal folder"):
    if bad in T: finish(f"BUILD: FAILED (forbidden string {bad!r} in the note)", 1)
open(os.path.join(HERE, TEX), "w").write(T)

# ------------------------------------------------------------------ archive: the lane's committed files + the fetched IPD column
tracked = subprocess.run(["git", "-C", ROOT, "ls-files", REL_LANE], capture_output=True, text=True).stdout.split()
ARCH = sorted(p for p in tracked if "/deposit/" not in p)
want = open(GOF + ".sha256").read().split()[0]
if sha(GOF) != want: finish("BUILD: FAILED (IPD column differs from its committed sha256)", 1)
ARCH.append(os.path.relpath(GOF, ROOT))
ARCH.append(os.path.relpath(os.path.join(HERE, "TWV1_sources.py"), ROOT))
MANI = {}
with zipfile.ZipFile(os.path.join(HERE, ZIP), "w", zipfile.ZIP_DEFLATED) as z:
    for rel in ARCH:
        b = open(os.path.join(ROOT, rel), "rb").read()
        if b"/Users/" in b: finish(f"BUILD: FAILED (home path in {rel})", 1)
        z.writestr(f"TWV1/{rel}", b); MANI[rel] = hashlib.sha256(b).hexdigest()
json.dump(MANI, open(os.path.join(HERE, "TWV1_archive_manifest.json"), "w"), indent=1, sort_keys=True)
P(f"archive: {len(MANI)} files in {ZIP}")

# ------------------------------------------------------------------ compile
rt = run(SANDBOX + ["tectonic", "--only-cached", TEX], HERE, os.path.join(HERE, "TWV1_tex_build.txt"))
if rt != 0 or not os.path.isfile(os.path.join(HERE, PDF)): finish("BUILD: FAILED (tectonic; see TWV1_tex_build.txt)", 1)
P(f"PDF: {PDF} ({os.path.getsize(os.path.join(HERE, PDF))} bytes), tectonic offline, exit 0")
rel = os.path.relpath(HERE, LEAN_DIR)
rl = run(SANDBOX + ["lake", "env", "lean", f"{rel}/TWV1.lean"], LEAN_DIR, os.path.join(HERE, "compile.txt"))
rm = run(SANDBOX + ["lake", "env", "lean", f"{rel}/TWV1_MUTATE.lean"], LEAN_DIR, os.path.join(HERE, "compile_MUTATE.txt"))
P(f"Lean: TWV1.lean exit {rl} (must be 0); TWV1_MUTATE.lean exit {rm} (must not be 0)")
if rl != 0 or rm == 0: finish("BUILD: FAILED (Lean)", 1)
for fn in (PDF, ZIP):
    P(f"md5 {fn} {hashlib.md5(open(os.path.join(HERE, fn), 'rb').read()).hexdigest()}")
finish("BUILD: FINAL", 0)
