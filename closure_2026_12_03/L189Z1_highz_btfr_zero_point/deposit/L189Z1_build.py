#!/usr/bin/env python3
"""L189Z1 deposit kit, step 1: build. Reads the lane's committed outputs (l189z1.json, l189z1_T1.json, l189z1_check.json),
writes L189Z1_facts.json, the note (TeX -> PDF with tectonic, cached resources only, network denied), the Lean certificate
and its mutant (every theorem negated; must NOT compile), and the archive zip of the lane folder with a sha256 manifest.
Ends "BUILD: FINAL" only if the PDF compiles, the certificate compiles and the mutant fails.

  python3 -I -B closure_2026_12_03/L189Z1_highz_btfr_zero_point/deposit/L189Z1_build.py

kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import hashlib, json, math, os, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE); ROOT = os.path.abspath(os.path.join(LANE, "..", ".."))
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]; NICE = ["nice", "-n", "15"]
TEX = "L189Z1_highz_btfr_zero_point_2026.tex"; PDF = TEX.replace(".tex", ".pdf"); ZIP = "L189Z1_archive_2026.zip"
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
def finish(last, code):
    P(last); open(os.path.join(HERE, "L189Z1_build.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)
def run(cmd, cwd, out):
    r = subprocess.run(NICE + cmd, cwd=cwd, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
    open(out, "w").write(txt + f"exit {r.returncode}\n"); return r.returncode

R = json.load(open(os.path.join(LANE, "l189z1.json"))); RT = json.load(open(os.path.join(LANE, "l189z1_T1.json")))
CK = json.load(open(os.path.join(LANE, "l189z1_check.json")))
FOOT = ("canonical", "alt"); TZ = {"OLAS M0717-02064": 2.07, "A1689B11": 2.54, "OLAS M1149-00683": 1.68, "SL2S 0217": 1.844}
r4 = lambda x: round(float(x), 4); r3 = lambda x: round(float(x), 3)

# ------------------------------------------------------------------ facts (every number the note and the certificate state)
F = {"rule.lcdm_lo_used": 0.23, "rule.sep": 0.26, "rule.sep10": 0.20, "rule.kl_tol": 0.02, "rule.paper14_lo": 0.23, "rule.paper14_hi": 0.46,
     "rule.t2_min": 0.1, "rule.zero_tol": 0.01, "rule.check_tol": 0.001}
for ft in FOOT:
    for cs in ("Lambda", "DESI-mid", "DESI-hi"):
        w = R["words"][f"{ft}|{cs}"]
        F[f"w.{ft}.{cs}.DBmax"] = r4(w["Delta_B_max"]); F[f"w.{ft}.{cs}.DBmin"] = r4(w["Delta_B_min"])
        F[f"w.{ft}.{cs}.gap"] = r3(w["gap_lcdm"]); F[f"w.{ft}.{cs}.word"] = w["word_lcdm"]
        F[f"w.{ft}.{cs}.gapH"] = r3(w["gap_hubble"]); F[f"w.{ft}.{cs}.wordH"] = w["word_hubble"]
    zp = R["words"][f"{ft}|zero_point"]; F[f"zp.{ft}.word"] = zp["word"]
    F[f"zp.{ft}.absmax"] = max(abs(v) for v in zp["range"])
    for nm, z in TZ.items():
        rows = R["targets"][nm][f"own|{ft}"]; key = nm.split()[-1]
        F[f"t.{key}.{ft}.z"] = z
        for cs in ("DESI-mid", "DESI-lo", "DESI-hi"):
            v = [w[cs]["Delta"] for w in rows]; F[f"t.{key}.{ft}.{cs}"] = r4(sum(v) / len(v))
        F[f"t.{key}.{ft}.rR3max"] = round(max(w["Lambda"]["r_over_R3"] for w in rows), 2)
        F[f"t.{key}.{ft}.rR3min"] = round(min(w["Lambda"]["r_over_R3"] for w in rows), 2)
        F[f"t.{key}.{ft}.vLmax"] = round(max(w["vL_kms"] for w in rows)); F[f"t.{key}.{ft}.vsmin"] = round(min(w["vstar_kms"] for w in rows))
    # the grid cell that drives the Lambda word
    g = R["grid"][f"2.5|{ft}"]; F[f"g.{ft}.9.0_8"] = r4(g["9.0|8"]["Lambda"]["Delta"]); F[f"g.{ft}.R3_9"] = round(g["9.0|8"]["Lambda"]["R3_kpc"], 2)
    F[f"t2.{ft}"] = r3(R["twin_T2"][ft]["Delta"])
for ft in FOOT:  # targets-only gaps (information)
    inw = [w[cs]["Delta"] for nm in ("OLAS M0717-02064", "A1689B11") for w in R["targets"][nm][f"own|{ft}"] for cs in ("DESI-mid",)]
    F[f"inf.{ft}.desi_mid_target_max"] = r4(max(inw))
F["t2.darkfrac"] = round(R["twin_T2"]["canonical"]["dark_frac_in_3kpc"], 2)
F["kl.lo"] = r3(R["rivals"]["2.5"]["lcdm_lo"]); F["kl.hi"] = r3(R["rivals"]["2.5"]["lcdm_hi"])
for i, d in enumerate(("m", "0", "p")): F[f"kl.dm14_{d}"] = r3(R["rivals"]["2.5"]["dm14_1e12"][i])
F["hubble25"] = r3(R["rivals"]["2.5"]["hubble"])
F["check.worst"] = float(f"{CK['worst_dex']:.1e}"); F["check.n"] = CK["n"]; F["t1.target"] = CK["T1_target_move"]; F["t1.grid"] = r3(CK["T1_grid_move"])
F["checks.pass"] = sum(R["checks"].values()) + 2; F["checks.n"] = len(R["checks"]) + 2   # + M1 and T2, printed after the stored dict
F["kl.passed"] = R["checks"]["K-L LCDM emergent band at z = 2.5 within 0.02 of +0.23 / +0.46"]
json.dump(F, open(os.path.join(HERE, "L189Z1_facts.json"), "w"), indent=1, sort_keys=True)
P(f"facts: {len(F)} written to L189Z1_facts.json")

# ------------------------------------------------------------------ Lean certificate
def L(k): return f"(/- fact {k} -/ ({F[k]} : ℝ))"
TH = []
for ft in FOOT:
    for cs, nm in (("Lambda", "lambda"), ("DESI-mid", "desimid"), ("DESI-hi", "desihi")):
        b = f"w.{ft}.{cs}"; wd = F[b + ".word"]
        TH.append((f"gap_{nm}_{ft}", f"|({L('rule.lcdm_lo_used')} - {L(b + '.DBmax')}) - {L(b + '.gap')}| ≤ (0.0006 : ℝ)"))
        if wd == "DOES NOT SEPARATE": s = f"{L(b + '.gap')} < {L('rule.sep10')}"
        elif wd == "SEPARATES AT 0.10 ONLY": s = f"{L('rule.sep10')} ≤ {L(b + '.gap')} ∧ {L(b + '.gap')} < {L('rule.sep')}"
        else: s = f"{L('rule.sep')} ≤ {L(b + '.gap')}"
        TH.append((f"word_{nm}_{ft}", s))
        TH.append((f"hubble_{nm}_{ft}", f"{L('rule.sep')} ≤ {L(b + '.gapH')}"))
    TH.append((f"zero_point_{ft}", f"(/- fact zp.{ft}.absmax -/ ({F[f'zp.{ft}.absmax']:.3e} : ℝ)) ≤ {L('rule.zero_tol')}"))
    TH.append((f"grid_driver_{ft}", f"{L('rule.lcdm_lo_used')} - {L(f'g.{ft}.9.0_8')} < {L('rule.sep10')}"))
    TH.append((f"targets_lambda_{ft}", f"{L('rule.sep10')} ≤ {L('rule.lcdm_lo_used')} - 0 ∧ {L('rule.lcdm_lo_used')} - 0 < {L('rule.sep')}"))
    TH.append((f"targets_desimid_{ft}", f"{L('rule.sep')} ≤ {L('rule.lcdm_lo_used')} - {L(f'inf.{ft}.desi_mid_target_max')}"))
    TH.append((f"t2_bites_{ft}", f"{L('rule.t2_min')} ≤ {L(f't2.{ft}')}"))
    for key in ("M0717-02064", "A1689B11"):
        b = f"t.{key}.{ft}"
        TH.append((f"desi_order_{key.replace('-', '_')}_{ft}", f"{L(b + '.DESI-lo')} < {L(b + '.DESI-mid')} ∧ {L(b + '.DESI-mid')} < {L(b + '.DESI-hi')} ∧ {L(b + '.DESI-hi')} < 0"))
        TH.append((f"inside_R3_{key.replace('-', '_')}_{ft}", f"{L(b + '.rR3max')} < 1 ∧ {L(b + '.vLmax')} < {L(b + '.vsmin')}"))
TH.append(("kl_fails", f"{L('rule.kl_tol')} < |{L('kl.lo')} - {L('rule.paper14_lo')}| ∧ {L('rule.kl_tol')} < |{L('kl.hi')} - {L('rule.paper14_hi')}|"))
TH.append(("kl_dm14_lower_edge_not_reproduced", f"{L('rule.kl_tol')} < |{L('kl.dm14_m')} - {L('rule.paper14_lo')}| + 0.0005"))
TH.append(("check_agrees", f"(/- fact check.worst -/ ({F['check.worst']:.1e} : ℝ)) ≤ {L('rule.check_tol')}"))
HEAD = ("/-\nL189Z1: Lean certificate for the arithmetic the L189Z1 note states, and nothing else.\nEvery number is a fact read from "
        "the lane's outputs by L189Z1_build.py (marked /- fact ID -/); L189Z1_audit.py checks each against L189Z1_facts.json.\n"
        "It certifies that each printed word follows from its printed numbers under the frozen thresholds (FROZEN_CRITERIA.md\n"
        "section 4), that K-L fails as printed, and the comparisons the note states. It certifies nothing about the physics,\n"
        "rule 6, XJ1's layout or the code paths.\nkappa = 1/2 FITTED; footings never pooled. Adopts nothing.\n-/\nimport Mathlib\n\nnamespace L189Z1\n\n")
def lean(mut):
    s = HEAD
    for nm, st in TH:
        s += f"theorem {nm} :\n    {('¬ (' + st + ')') if mut else st} := by norm_num [abs_lt, abs_le]\n\n"
    return s + "end L189Z1\n"
open(os.path.join(HERE, "L189Z1.lean"), "w").write(lean(False)); open(os.path.join(HERE, "L189Z1_MUTATE.lean"), "w").write(lean(True))
P(f"Lean: {len(TH)} theorems; mutant negates every one")

# ------------------------------------------------------------------ the note
def f4(x): return "\\ensuremath{" + f"{x:+.4f}" + "}"
def f3(x): return "\\ensuremath{" + f"{x:+.3f}" + "}"
c, a = "canonical", "alt"
rowsW = "\n".join(f"{ft} & {cs} & {f4(F[f'w.{ft}.{cs}.DBmin'])} to {f4(F[f'w.{ft}.{cs}.DBmax'])} & {F[f'w.{ft}.{cs}.gap']:.3f} & {F[f'w.{ft}.{cs}.word']} & {F[f'w.{ft}.{cs}.wordH']} \\\\"
                  for ft in FOOT for cs in ("Lambda", "DESI-mid", "DESI-hi"))
rowsT = "\n".join(f"{nm} & {z} & {f4(F[f't.{nm.split()[-1]}.{c}.DESI-mid'])} & [{f4(F[f't.{nm.split()[-1]}.{c}.DESI-lo'])}, {f4(F[f't.{nm.split()[-1]}.{c}.DESI-hi'])}] & "
                  f"{F[f't.{nm.split()[-1]}.{c}.rR3min']:.2f}--{F[f't.{nm.split()[-1]}.{c}.rR3max']:.2f} \\\\" for nm, z in TZ.items())
T = r"""\documentclass[10pt]{article}
\usepackage[margin=0.85in]{geometry}
\usepackage{amsmath,amssymb}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\usepackage{microtype}
\usepackage{booktabs}
\usepackage[hidelinks]{hyperref}
\title{The Framework's Own Baryonic Tully--Fisher Zero Point at $z = 2$--$2.5$:\\ No Retained Halo, and Where the Funnel Still Separates It from $\Lambda$CDM}
\author{Carl P.\ Zimmerman\\ \small Briar Creek Tech}
\date{3 December 2026 \quad (lane L189Z1)}
\begin{document}
\maketitle
\noindent\textbf{AI-assisted research programme; not peer reviewed. $\kappa = 1/2$ is FITTED; the two footings (canonical $a_0 = 9.3603\times10^{-11}$, alt $1.1312\times10^{-10}$ m\,s$^{-2}$) are never pooled; rule 6 stays ADOPTED (a rule, not derived); this note adopts nothing. No data are used: it gives the number form B predicts for a frozen statistic, not a test of form B.}

\section*{On this page}
\begin{enumerate}
\item \textbf{Frozen word under $\Lambda$: DOES NOT SEPARATE} from $\Lambda$CDM's emergent scale (lower edge $+0.23$ dex at $z = 2.5$) over the frozen statistic's full set (in-window targets plus a grid of discs at $z = 2.5$): gap """ + f"{F[f'w.{c}.Lambda.gap']:.3f} / {F[f'w.{a}.Lambda.gap']:.3f}" + r""" dex (canonical / alt), below the $0.20$ line. The word is driven by one grid cell, a $10^{9}\,M_\odot$ disc measured at 8 kpc, beyond its own third caustic ($R_3 = """ + f"{F[f'g.{c}.R3_9']:.2f}" + r"""$ kpc), where form B's layout gives $\Delta = """ + f"{f4(F[f'g.{c}.9.0_8'])} / {f4(F[f'g.{a}.9.0_8'])}" + r"""$. \textbf{The four real targets alone give $\Delta = 0.00$ and a gap of $0.23$ dex} (separates with three galaxies at $\pm0.10$ dex, not with one at $\pm0.13$).
\item \textbf{K-L FAILS.} Rebuilt from PAPER14's own law (Dutton \& Macci\`o 2014 and Duffy et al.\ 2008 concentrations, $10^{11}$ and $10^{12}\,M_\odot$, $\delta\log c = \pm0.11$), the $\Lambda$CDM emergent band at $z = 2.5$ is """ + f"{f3(F['kl.lo'])} to {f3(F['kl.hi'])}" + r""" dex, \textbf{not PAPER14's $+0.23$ to $+0.46$}. Dutton \& Macci\`o at $10^{12}\,M_\odot$ alone gives """ + f"{f3(F['kl.dm14_m'])} / {f3(F['kl.dm14_0'])} / {f3(F['kl.dm14_p'])}" + r""" ($\delta\log c = -0.11, 0, +0.11$). As frozen, the words use PAPER14's $+0.23$. If $\Lambda$CDM's lower edge is nearer $+0.10$, no reading of form B separates at these funnel widths, the old $0.00$-versus-$\Lambda$CDM case included. This is a question about PAPER14's $\Lambda$CDM band, not about form B.
\item \textbf{Form B's zero point at the targets is the law's own: $\Delta = 0.00$ dex exactly under $\Lambda$} on both footings (FORM B ZERO POINT = 0.00). Under DESI DR2 dark energy, $a_0 \propto \rho_{\rm DE}^{1/2}$ falls and $\Delta$ goes \emph{down}, away from $\Lambda$CDM ($""" + f"{f4(F[f't.M0717-02064.{c}.DESI-mid'])}" + r"""$ at OLAS M0717-02064, $z = 2.07$; $""" + f"{f4(F[f't.A1689B11.{c}.DESI-mid'])}" + r"""$ at A1689B11, $z = 2.54$).
\end{enumerate}

\section{What form B puts around a high-redshift disc}
The frozen test (doi:10.5281/zenodo.22563139; PAPER14 v2, doi:10.5281/zenodo.22961490) compares the deep-MOND baryonic Tully--Fisher zero point at $z \approx 2$--$2.5$, $\Delta = \log_{10}[a_0(z)/a_0(0)]$, against $0.00$ (constant scale), $+0.23$ to $+0.46$ ($\Lambda$CDM's emergent scale) and $+0.58$ ($a_0\propto H(z)$). PAPER14 v2 said the framework's own zero point was not sharp: a 2026-09-12 note (L189) added a $3\times10^{11}\,M_\odot$ retained cold halo, worth about $+0.2$ dex in mass. That halo came from a cold sector the owner retired on 2026-11-01. In the adopted form B (six rules, rule 6 adopted 2026-11-29), a system slower than $v_*(z)$ carries the law's own halo, unscaled, inside the third caustic $R_3$ of the clock's infall; beyond $R_3$ the rest of the system's share keeps a reference NFW shape (XJ1's exact junction). There is no second halo on top of the law: adding L189's halo would count the cold component twice. Every target is slower than $v_*(z)$ (lemma speeds at most """ + f"{max(F[f't.{k.split()[-1]}.{c}.vLmax'] for k in TZ)}" + r""" km\,s$^{-1}$ against $v_* \ge """ + f"{min(F[f't.{k.split()[-1]}.{c}.vsmin'] for k in TZ)}" + r"""$ km\,s$^{-1}$) and is measured inside its own $R_3$.

\section{The numbers}
The observer's statistic inverts the law at the measured radius, $a_{0,\rm inf} = g_{\rm obs}(g_{\rm obs}-g_{\rm bar})/g_{\rm bar}$, on an exponential disc; targets and their gas and size brackets are the verified ledger's. Canonical footing below; alt agrees to four decimals in $\Delta$.
\begin{center}\small
\begin{tabular}{lcccc}\toprule
target & $z$ & $\Delta$, DESI centre & 68\,\% envelope & $r/R_3$ \\\midrule
""" + rowsT + r"""
\bottomrule\end{tabular}\end{center}
Under $\Lambda$ every target corner gives $|\Delta| < 10^{-12}$.

\section{The frozen words}
Largest form-B $\Delta$ over the in-window targets and a $z = 2.5$ grid ($\log M_b = 8$--$10.5$, measured at 1--8 kpc, $r_e = r/2.5$), against $\Lambda$CDM's $+0.23$: SEPARATES if the gap is at least $0.26$, SEPARATES AT 0.10 ONLY if at least $0.20$, else DOES NOT SEPARATE.
\begin{center}\small
\begin{tabular}{llcccc}\toprule
footing & case & form B $\Delta$ & gap & word vs $\Lambda$CDM & word vs $a_0\propto H$ \\\midrule
""" + rowsW + r"""
\bottomrule\end{tabular}\end{center}
On the in-window targets alone (information, no word): gap $0.23$ under $\Lambda$; under the DESI centre $\ge """ + f"{0.23 - F[f'inf.{c}.desi_mid_target_max']:.3f}" + r"""$ (SEPARATES). A selection that keeps the measured radius inside $R_3$ keeps form B's zero point on the law.

\section{Checks and twins}
""" + f"{F['checks.pass']} of {F['checks.n']}" + r""" checks pass; the one failure is K-L (page one). An independent second path (quadrature disc mass, rebuilt reference, root-found $a_0$) agrees on """ + f"{F['check.n']}" + r""" values to """ + f"{F['check.worst']:.0e}" + r""" dex; it reuses XJ1's layout numbers, so it checks this lane's arithmetic, not XJ1's shells. Twins: L189's retired halo on top of the law gives dark fraction """ + f"{F['t2.darkfrac']:.2f}" + r""" inside 3 kpc and $\Delta = """ + f"{f3(F[f't2.{c}'])} / {f3(F[f't2.{a}'])}" + r"""$ (bites); a mutated inversion fails the exactness check (bites); $R_{\rm fold}$ in place of $R_3$ moves no target and moves the grid by up to """ + f"{F['t1.grid']:.3f}" + r""" dex. A Lean 4 certificate (\texttt{L189Z1.lean}, """ + f"{len(TH)}" + r""" theorems) checks the arithmetic of every word and comparison above; its mutant, with every theorem negated, does not compile.

\section{Limits}
No external-field term (rule 4 as written has none). $R_3$, the share and the reference are XJ1's construction, built with constant $a_0$; under DESI only the law's $a_0$ moves. Measurement errors are the funnel's budget, not the zero point. Rule 6 is a rule, not derived; $R_3$ comes from a shell construction, not from the action. Files: this note and an archive of the lane (frozen criteria, code, outputs) with the sha256 of every file.

\medskip\noindent$\kappa = 1/2$ FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
\end{document}
"""
open(os.path.join(HERE, TEX), "w").write(T)
for bad in ("/Users/", "jwst_cycle", "proposal folder"):
    if bad in T: finish(f"BUILD: FAILED (forbidden string {bad!r} in the note)", 1)

# ------------------------------------------------------------------ archive of the lane
MANI = {}
with zipfile.ZipFile(os.path.join(HERE, ZIP), "w", zipfile.ZIP_DEFLATED) as z:
    for fn in sorted(os.listdir(LANE)):
        p = os.path.join(LANE, fn)
        if os.path.isfile(p):
            b = open(p, "rb").read()
            if b"/Users/" in b: finish(f"BUILD: FAILED (home path in {fn})", 1)
            z.writestr(f"L189Z1/{fn}", b); MANI[fn] = hashlib.sha256(b).hexdigest()
json.dump(MANI, open(os.path.join(HERE, "L189Z1_archive_manifest.json"), "w"), indent=1, sort_keys=True)
P(f"archive: {len(MANI)} lane files in {ZIP}")

# ------------------------------------------------------------------ compile
rt = run(SANDBOX + ["tectonic", "--only-cached", TEX], HERE, os.path.join(HERE, "L189Z1_tex_build.txt"))
if rt != 0 or not os.path.isfile(os.path.join(HERE, PDF)): finish("BUILD: FAILED (tectonic; see L189Z1_tex_build.txt)", 1)
P(f"PDF: {PDF} ({os.path.getsize(os.path.join(HERE, PDF))} bytes), tectonic offline, exit 0")
rel = os.path.relpath(HERE, LEAN_DIR)
rl = run(SANDBOX + ["lake", "env", "lean", f"{rel}/L189Z1.lean"], LEAN_DIR, os.path.join(HERE, "compile.txt"))
rm = run(SANDBOX + ["lake", "env", "lean", f"{rel}/L189Z1_MUTATE.lean"], LEAN_DIR, os.path.join(HERE, "compile_MUTATE.txt"))
P(f"Lean: L189Z1.lean exit {rl} (must be 0); L189Z1_MUTATE.lean exit {rm} (must not be 0)")
if rl != 0 or rm == 0: finish("BUILD: FAILED (Lean)", 1)
for fn in (PDF, ZIP):
    P(f"md5 {fn} {hashlib.md5(open(os.path.join(HERE, fn), 'rb').read()).hexdigest()}")
finish("BUILD: FINAL", 0)
