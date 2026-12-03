#!/usr/bin/env python3
"""DR4FIRST1 deposit kit, step 1: build (FROZEN_CRITERIA.md sections 3, 6). Nothing is published.

  python3 -I -B closure_2026_12_03/DR4FIRST1_first_measurements_kit/DR4FIRST1_build.py

Runs the inventory; requires the spec's lanes to equal the inventory's covered set; checks every verbatim quote against the
lane's RESULT.md at HEAD and at the origin/main commit that last changed it; writes the note (.tex -> PDF with tectonic,
cached resources only, network denied), the Lean certificate on the printed numbers and its mutant (every theorem negated;
each must fail), the Zenodo metadata and the archive (each covered lane's RESULT / FROZEN_CRITERIA / DEPARTURES / addenda,
the scan, and the kit) with a sha256 manifest. Last line "BUILD: FINAL" only if everything holds.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.
"""
import hashlib, importlib.util, json, os, re, subprocess, sys, zipfile
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
REL = os.path.relpath(HERE, ROOT); LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]; NICE = ["nice", "-n", "17"]
TEX = "DR4FIRST1_gaia_dr4_first_measurements_2026.tex"; PDF = TEX.replace(".tex", ".pdf"); ZIP = "DR4FIRST1_archive_2026.zip"
LOG = []
def P(s=""): print(s, flush=True); LOG.append(s)
def finish(last, code):
    P(last); open(os.path.join(HERE, "DR4FIRST1_build.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(code)
def run(cmd, cwd, out):
    r = subprocess.run(NICE + cmd, cwd=cwd, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(os.path.expanduser("~"), "~")
    open(out, "w").write(txt + f"exit {r.returncode}\n"); return r.returncode, txt
def git(*a):
    r = subprocess.run(["git", "-C", ROOT] + list(a), capture_output=True); return r.stdout if r.returncode == 0 else None
def norm(t): return " ".join(t.replace("**", "").replace("`", "").split())

# ------------------------------------------------------------------ inventory and spec
r = subprocess.run(NICE + [sys.executable, "-I", "-B", os.path.join(HERE, "DR4FIRST1_inventory.py")], capture_output=True, text=True, cwd=ROOT)
if r.returncode != 0: finish("BUILD: FAILED (inventory)\n" + r.stderr[-2000:], 1)
INV = json.load(open(os.path.join(HERE, "DR4FIRST1_inventory.json")))
spec = importlib.util.spec_from_file_location("first1spec", os.path.join(HERE, "DR4FIRST1_spec.py"))
S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
LANES = S.LANES; BYID = {x["id"]: x for x in INV["lanes"]}
if sorted(L["id"] for L in LANES) != sorted(INV["covered"]):
    finish(f"BUILD: FAILED (spec lanes {sorted(L['id'] for L in LANES)} != inventory covered {sorted(INV['covered'])})", 1)
P(f"inventory: {len(INV['covered'])} covered lanes = spec lanes")

# ------------------------------------------------------------------ verbatim quotes at HEAD and at the cited origin commit
bad = []
for L in LANES:
    row = BYID[L["id"]]; L["row"] = row
    if L.get("part") is None: L["part"] = row["part"]
    head = norm(git("show", f"HEAD:{row['result']}").decode())
    rc0 = row["result_commits"]; L["local_only"] = not rc0["on_origin"]
    cited = (rc0["last"] if rc0["on_origin"] else rc0["local_last"]).split()[0]
    at = norm(git("show", f"{cited}:{row['result']}").decode())
    for k in ("status", "sample", "numbers", "word", "caveats"):
        for q in L[k]:
            if norm(q) not in head: bad.append(f"{L['id']} {k} not at HEAD: {q[:70]}")
            if norm(q) not in at: bad.append(f"{L['id']} {k} not at {cited}: {q[:70]}")
scan = norm(open(os.path.join(ROOT, S.PAGE_ONE_SCAN_FILE)).read())
bad += [f"scan quote missing: {q}" for q in S.PAGE_ONE_SCAN_QUOTES if norm(q) not in scan]
if bad: finish("BUILD: FAILED (quotes)\n  " + "\n  ".join(bad), 1)
P(f"quotes: {sum(len(L[k]) for L in LANES for k in ('status', 'sample', 'numbers', 'word', 'caveats'))} verbatim quotes found at HEAD and at the cited commits")

# ------------------------------------------------------------------ Lean on the printed numbers
def val(s): return Fr(s.replace("+", "").replace(",", ""))
def half(s, result=False):
    t = s.replace("+", "").replace("-", "").replace(",", "")
    if "." in t: return Fr(5, 10 ** (len(t.split(".")[1]) + 1))
    return Fr(1, 2) if result else Fr(0)
def lit(s):
    t = s.replace("+", "").replace(",", ""); return f"({t} : ℝ)" if not t.startswith("-") else f"(({t}) : ℝ)"
def hl(h): return None if h == 0 else f"({float(h):.10f}".rstrip("0").rstrip(".") + " : ℝ)"
def pm(x, h, sign):          # x - h or x + h as a Lean expression
    return lit(x) if h == 0 else f"({lit(x)} {sign} {hl(h)})"
def lean_and_check(L, t):
    kind, name = t[0], t[1]
    if kind in ("ratio", "ratio_lt"):
        a, b, s_ = t[2], t[3], t[4]; ha, hb, hs = half(a), half(b), half(s_)
        nlo = val(a) - ha - (val(b) + hb); nhi = val(a) + ha - (val(b) - hb); slo, shi = val(s_) - hs, val(s_) + hs
        assert slo > 0
        Nlo = f"({pm(a, ha, '-')} - {pm(b, hb, '+')})"; Nhi = f"({pm(a, ha, '+')} - {pm(b, hb, '-')})"
        Slo, Shi = pm(s_, hs, "-"), pm(s_, hs, "+")
        mn, Mn = (nlo / shi, f"{Nlo} / {Shi}") if nlo >= 0 else (nlo / slo, f"{Nlo} / {Slo}")
        mx, Mx = (nhi / slo, f"{Nhi} / {Slo}") if nhi >= 0 else (nhi / shi, f"{Nhi} / {Shi}")
        if kind == "ratio_lt":
            c = t[5]; ok = mx < val(c); st = f"{Mx} < {lit(c)}"
            doc = f"(a - b) / s < {c} for every a, b, s within half a unit of the printed {a}, {b}, {s_}"
        else:
            d = t[5]; hd = half(d, True); ok = mn <= val(d) + hd and val(d) - hd <= mx
            st = f"{Mn} ≤ {pm(d, hd, '+')} ∧ {pm(d, hd, '-')} ≤ {Mx}"
            doc = f"printed {d} is consistent with ({a} - {b}) / {s_} under half a unit of every printed last digit"
    elif kind == "quad":
        a, b, sa, sb, d = t[2:7]; ha, hb, hsa, hsb, hd = half(a), half(b), half(sa), half(sb), half(d, True)
        flip = val(a) - val(b) < 0
        if flip: a, b, d = b, a, (d[1:] if d.startswith("-") else "-" + d.lstrip("+"))
        mlo = val(a) - ha - (val(b) + hb); mhi = val(a) + ha - (val(b) - hb); dlo, dhi = val(d) - hd, val(d) + hd
        assert mlo >= 0 and dlo >= 0
        slo = (val(sa) - hsa) ** 2 + (val(sb) - hsb) ** 2; shi = (val(sa) + hsa) ** 2 + (val(sb) + hsb) ** 2
        ok = mlo * mlo <= dhi * dhi * shi and dlo * dlo * slo <= mhi * mhi
        Mlo = f"({pm(a, ha, '-')} - {pm(b, hb, '+')})"; Mhi = f"({pm(a, ha, '+')} - {pm(b, hb, '-')})"
        Dlo, Dhi = pm(d, hd, "-"), pm(d, hd, "+")
        Slo = f"({pm(sa, hsa, '-')} * {pm(sa, hsa, '-')} + {pm(sb, hsb, '-')} * {pm(sb, hsb, '-')})"
        Shi = f"({pm(sa, hsa, '+')} * {pm(sa, hsa, '+')} + {pm(sb, hsb, '+')} * {pm(sb, hsb, '+')})"
        st = f"{Mlo} * {Mlo} ≤ {Dhi} * {Dhi} * {Shi} ∧ {Dlo} * {Dlo} * {Slo} ≤ {Mhi} * {Mhi}"
        doc = f"printed {t[6]} is consistent with ({t[2]} - {t[3]}) / sqrt({sa}^2 + {sb}^2) under half a unit of every printed last digit (squared form)"
    elif kind == "lin":
        terms, v = t[2], t[3]; hv = half(v)
        lo = sum(val(c) * (val(x) - (half(x) if val(c) > 0 else -half(x))) for c, x in terms)
        hi = sum(val(c) * (val(x) + (half(x) if val(c) > 0 else -half(x))) for c, x in terms)
        ok = lo <= val(v) + hv and val(v) - hv <= hi
        def ex(lohi):
            out = []
            for c, x in terms:
                s1 = ("-" if lohi == "lo" else "+") if val(c) > 0 else ("+" if lohi == "lo" else "-")
                e = pm(x, half(x), s1); cc = val(c)
                out.append(e if cc == 1 else (f"(-1 : ℝ) * {e}" if cc == -1 else f"{lit(c)} * {e}"))
            return "(" + " + ".join(out) + ")"
        st = f"{ex('lo')} ≤ {pm(v, hv, '+')} ∧ {pm(v, hv, '-')} ≤ {ex('hi')}"
        doc = f"printed {v} is consistent with " + " + ".join(f"{c} * {x}" for c, x in terms) + " under half a unit of every printed last digit"
    elif kind in ("lt", "le"):
        x, y = t[2], t[3]; ok = val(x) < val(y) if kind == "lt" else val(x) <= val(y)
        st = f"{lit(x)} {'<' if kind == 'lt' else '≤'} {lit(y)}"; doc = f"{x} {'<' if kind == 'lt' else '<='} {y} as printed"
    elif kind == "abslt":
        x, y = t[2], t[3]; ok = abs(val(x)) < val(y); st = f"|{lit(x)}| < {lit(y)}"; doc = f"|{x}| < {y} as printed"
    elif kind == "pct":
        a, b, p = t[2], t[3], t[4]; ha, hb, hp = half(a), half(b), half(p, True)
        mn = (val(a) - ha) / (val(b) + hb) * 100; mx = (val(a) + ha) / (val(b) - hb) * 100
        ok = mn <= val(p) + hp and val(p) - hp <= mx
        st = f"{pm(a, ha, '-')} / {pm(b, hb, '+')} * (100 : ℝ) ≤ {pm(p, hp, '+')} ∧ {pm(p, hp, '-')} ≤ {pm(a, ha, '+')} / {pm(b, hb, '-')} * (100 : ℝ)"
        doc = f"printed {p} % is consistent with 100 * {a} / {b} under rounding"
    elif kind == "pct1m":
        r_, p = t[2], t[3]; hr, hp = half(r_), half(p, True)
        mn = (1 - val(r_) - hr) * 100; mx = (1 - val(r_) + hr) * 100; ok = mn <= val(p) + hp and val(p) - hp <= mx
        st = f"((1 : ℝ) - {pm(r_, hr, '+')}) * (100 : ℝ) ≤ {pm(p, hp, '+')} ∧ {pm(p, hp, '-')} ≤ ((1 : ℝ) - {pm(r_, hr, '-')}) * (100 : ℝ)"
        doc = f"printed {p} % is consistent with 100 * (1 - {r_}) under rounding"
    elif kind == "difflt":
        a, b, c = t[2], t[3], t[4]; ok = val(a) + half(a) - (val(b) - half(b)) < val(c)
        st = f"{pm(a, half(a), '+')} - {pm(b, half(b), '-')} < {lit(c)}"; doc = f"{a} - {b} < {c} for every value within rounding"
    elif kind == "raw_lt2":
        k, s_ = t[2], t[3]; ok = val(k) + half(k) - 1 < 2 * (val(s_) - half(s_))
        st = f"{pm(k, half(k), '+')} - (1 : ℝ) < (2 : ℝ) * {pm(s_, half(s_), '-')}"; doc = f"{k} - 1 < 2 * {s_} for every value within rounding"
    else:
        raise SystemExit(f"unknown kind {kind}")
    return f"{L['id']}_{name}", st, doc, ok

TH = []; badth = []
for L in LANES:
    for t in L["lean"]:
        nm, st, doc, ok = lean_and_check(L, t); TH.append((L["id"], nm, st, doc))
        if not ok: badth.append(nm)
if badth: finish(f"BUILD: FAILED (a stated comparison does not hold on the printed numbers: {badth})", 1)
HEAD = ("/-\nDR4FIRST1: Lean certificate for the arithmetic of the comparisons the DR4FIRST1 note prints, and nothing else.\n"
        "Every literal is a number printed in the note (copied verbatim from the lane's RESULT.md), a half unit of a printed\n"
        "last digit, or 0, 1, -1, 2, 100. Each theorem is preceded by the lane it belongs to (`-- lane ID`). It certifies that\n"
        "printed sigma distances, ratios and differences are consistent with their printed inputs under rounding, and the\n"
        "printed threshold comparisons. It certifies nothing about the physics, the lanes' code or their twins.\n"
        "kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.\n-/\nimport Mathlib\n\nnamespace DR4FIRST1\n\n")
def lean(mut):
    s = HEAD
    for lid, nm, st, doc in TH:
        s += f"-- lane {lid}: {doc}\ntheorem {nm} :\n    {('¬ (' + st + ')') if mut else st} := by\n  norm_num [abs_lt]\n\n"
    return s + "end DR4FIRST1\n"
open(os.path.join(HERE, "DR4FIRST1.lean"), "w").write(lean(False)); open(os.path.join(HERE, "DR4FIRST1_MUTATE.lean"), "w").write(lean(True))
P(f"Lean: {len(TH)} theorems over {len(LANES)} lanes; each comparison checked true in exact arithmetic first; mutant negates every one")

# ------------------------------------------------------------------ the note
ESC = [("\\", "\\textbackslash{}"), ("{", "\\{"), ("}", "\\}"), ("$", "\\$"), ("&", "\\&"), ("#", "\\#"), ("_", "\\_"), ("%", "\\%"),
       ("^", "\\textasciicircum{}"), ("~", "\\textasciitilde{}"), ("<", "\\textless{}"), (">", "\\textgreater{}"), ("|", "\\textbar{}")]
def esc(t):
    out = []
    for ch in t:
        for a, b in ESC:
            if ch == a: out.append(b); break
        else: out.append(ch)
    return "".join(out)
def q(t): return "\\q{" + esc(norm(t)) + "}"
def meta(t): return "\\meta{" + esc(t) + "}"
def cm(c): return c if c else "none"
T = []
T.append(r"""\documentclass[10pt]{article}
\usepackage[margin=0.85in]{geometry}
\usepackage{amsmath,amssymb}
\usepackage[T1]{fontenc}
\usepackage[utf8]{inputenc}
\usepackage{lmodern}
\usepackage{microtype}
\usepackage[hidelinks]{hyperref}
\hyphenpenalty=10000 \exhyphenpenalty=10000 \raggedright
\newcommand{\q}[1]{``#1''}
\newcommand{\meta}[1]{{\small #1}}
\title{Gaia DR4: first measurements, registered and post hoc}
\author{Carl P.\ Zimmerman\\ \small Briar Creek Tech}
\date{3 December 2026 \quad (note DR4FIRST1)}
\begin{document}
\maketitle
%%BEGIN PAGEONE""")
T.append(r"\noindent\textbf{AI-assisted research programme; not peer reviewed. This note records measurements the project made from Gaia DR4 (released by ESA on 2 December 2026) that no deposited record of the project states. It computes nothing new: each section copies the lane's own words and numbers verbatim (in quotation marks) from its committed result file, with the file's sha256 and the commits that hold it. Nothing here is adopted. $\kappa = 1/2$ and 5.41 are FITTED. The canonical and alt footings are never pooled. No sentence here says that data confirm, support, rule out or close anything; the words in capitals are the lanes' own frozen words.}")
T.append("")
T.append(r"\medskip\noindent\textbf{Two parts.} Part I holds the lanes whose criteria were committed before the lane read its DR4 data. Part II holds lanes run after the data had been seen (post hoc) or as information only; they carry no registered weight and change no registered word. A lane whose validation twins failed reports NO WORD, and its numbers are numbers only. Where a section says form B or the halo predicted in advance, it names the comparison the lane froze; the note itself takes no side.")
T.append("")
T.append(r"\medskip\noindent\textbf{Dates.} Each section gives the date its result file was added to the public repository (origin/main), from git. A provisional web scan dated 2026-12-03 (lane DR4LIT2, file " + esc(S.PAGE_ONE_SCAN_FILE) + r") opens " + q(S.PAGE_ONE_SCAN_QUOTES[0]) + r" and reports " + q(S.PAGE_ONE_SCAN_QUOTES[1]) + r" for Gaia DR4 results on wide binaries, low-acceleration gravity tests and the Milky Way rotation curve. It did not search the other topics of this note (the quasar glide, the vertical force, the multiple-star tables). Nothing more is claimed about who computed what when.")
T.append("")
T.append(r"\medskip\noindent\textbf{Already deposited, not repeated here.} The registered 250 pc wide-binary result, the registered R statistic and the registered Milky Way curve are in the results record (doi:10.5281/zenodo.24763220); the registered 250--500 pc shell replication (DR4CS1) and fourteen follow-up lanes are in the excess-anatomy note (doi:10.5281/zenodo.24798824). The inventory in the archive (INVENTORY.md) gives the proof for every lane.")
T.append("")
T.append(r"\medskip\noindent\textbf{Sections.}\\")
for part in ("I", "II"):
    T.append(r"\noindent Part " + part + ": " + "; ".join(f"{L['id']} ({esc(L['title'])}, " + meta(f"result added {cm(L['row']['result_commits']['add'])}") + ")" for L in LANES if L["part"] == part) + ".\\\\")
T.append("%%END PAGEONE")
for part, head in (("I", "Part I. Criteria frozen before the lane's DR4 data were read"), ("II", "Part II. Post hoc or information only")):
    T.append(f"\\section*{{{head}}}")
    for L in [x for x in LANES if x["part"] == part]:
        row = L["row"]; rc = row["result_commits"]; cc = row.get("criteria_commits", {})
        T.append(f"%%BEGIN LANE {L['id']} PART {part} FILE {row['result']}")
        T.append(f"\\subsection*{{{L['id']}: {esc(L['title'])}}}")
        T.append(r"\noindent\textbf{Status (the lane's words).} " + " ".join(q(x) for x in L["status"]) + "\\\\")
        T.append(r"\textbf{What was measured.} " + esc(L["measured"]) + "\\\\")
        T.append(r"\textbf{Sample.} " + " ".join(q(x) for x in L["sample"]) + "\\\\")
        T.append(r"\textbf{Method.} " + esc(L["method"]) + "\\\\")
        T.append(r"\textbf{Result.}")
        T.append(r"\begin{itemize}\setlength\itemsep{0pt}" + "".join("\n\\item " + q(x) for x in L["numbers"]) + "\n\\end{itemize}")
        T.append(r"\textbf{The lane's word.}")
        T.append(r"\begin{itemize}\setlength\itemsep{0pt}" + "".join("\n\\item " + q(x) for x in L["word"]) + "\n\\end{itemize}")
        T.append(r"\textbf{The lane's caveats and failed twins.}")
        T.append(r"\begin{itemize}\setlength\itemsep{0pt}" + "".join("\n\\item " + q(x) for x in L["caveats"]) + "\n\\end{itemize}")
        extra = ""
        if row["status"] == "ARCHIVE ONLY":
            extra = " Its result file is already a member of the archive of the excess-anatomy record (doi:10.5281/zenodo.24798824) at this sha256, but that note's text does not state it."
        T.append(r"\noindent\textbf{Record.} " + meta(f"Result file {row['result']}, sha256 {row['sha256']}. Criteria {row.get('criteria') or 'none'} added in {cm(cc.get('add'))}; result added in {cm(rc.get('add'))}, last changed in " + (f"{cm(rc.get('last'))} (origin/main commit, commit date)." if not L["local_only"] else f"{cm(rc.get('local_last'))} (LOCAL ONLY: a later change on this repository's main branch, not yet on origin/main, where the file was last changed in {cm(rc.get('last'))}).") + extra))
        T.append(f"%%END LANE {L['id']}")
T.append(r"\section*{Certificate and files}")
T.append(r"\noindent A Lean 4 certificate (DR4FIRST1.lean, " + str(len(TH)) + r" theorems) checks the arithmetic of the comparisons this note prints: that each printed sigma distance, ratio or difference is consistent with its printed inputs under half a unit of every last digit, and each printed threshold comparison. It checks nothing about the physics or the lanes' code. Its mutant, every theorem negated, fails on every theorem. Files: this note and an archive holding each lane's criteria, result and departures files, the scan, the inventory with its proof for every lane, and the kit, with the sha256 of every file. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
T.append(r"\end{document}")
TEXT = "\n".join(T) + "\n"
HOMEMARK = "/" + "Users" + "/"
if HOMEMARK in TEXT: finish("BUILD: FAILED (home path in the note)", 1)
open(os.path.join(HERE, TEX), "w").write(TEXT)
P(f"note: {TEX} ({len(LANES)} sections; Part I {sum(L['part'] == 'I' for L in LANES)}, Part II {sum(L['part'] == 'II' for L in LANES)})")

# ------------------------------------------------------------------ Zenodo metadata (new standalone record)
x1 = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1.zenodo.json")))["metadata"]
desc = ("<p><b>AI-assisted research programme; not peer reviewed. A record of measurements the project made from Gaia DR4 (ESA, 2 December 2026) "
        "that no deposited record of the project states. Each section copies the lane's own words and numbers verbatim from its committed result "
        "file, with the file's sha256 and the commits that hold it. Nothing here is adopted. kappa = 1/2 and 5.41 are FITTED; the canonical and alt "
        "footings are never pooled; no sentence here says that data confirm, support, rule out or close anything.</b></p>"
        "<p>Part I, criteria frozen before the lane read its DR4 data: " + "; ".join(f"{L['id']} ({L['title']})" for L in LANES if L["part"] == "I") + ".</p>"
        "<p>Part II, post hoc or information only (no registered weight; NO WORD where a lane's twins failed): "
        + "; ".join(f"{L['id']} ({L['title']})" for L in LANES if L["part"] == "II") + ".</p>"
        "<p>Not repeated here: the registered 250 pc wide-binary result, R statistic and Milky Way curve (10.5281/zenodo.24763220) and the registered "
        "250-500 pc shell replication with fourteen follow-up lanes (10.5281/zenodo.24798824). A Lean 4 certificate checks the arithmetic of every printed "
        "comparison. Files: the note (PDF) and an archive of each lane's criteria, result and departures, the inventory and the kit, with sha256 of every "
        "file. Rule 6 stays ADOPTED. Adopts nothing.</p>")
META = {"metadata": {"upload_type": "publication", "publication_type": "workingpaper", "language": "eng",
                     "title": "Gaia DR4: first measurements, registered and post hoc", "version": "1.0", "creators": x1["creators"],
                     "description": desc, "keywords": ["Gaia DR4", "wide binaries", "Milky Way", "quasar proper motions", "vertical force",
                                                       "RR Lyrae", "pre-registration", "post hoc", "negative results"],
                     "license": x1["license"],
                     "related_identifiers": [{"identifier": d, "relation": "references", "resource_type": "publication-workingpaper"}
                                             for d in ("10.5281/zenodo.24763220", "10.5281/zenodo.24764103", "10.5281/zenodo.24764094", "10.5281/zenodo.24798824")]},
        "built_from": {"record": "DR4FIRST1 version 1.0, a new standalone record (not a new version of any record)",
                       "creators_license": "closure_2026_12_03/DR4XA1_excess_anatomy_note/deposit/DR4XA1.zenodo.json"}}
json.dump(META, open(os.path.join(HERE, "DR4FIRST1.zenodo.json"), "w"), indent=1, ensure_ascii=False)
P("metadata: DR4FIRST1.zenodo.json (new standalone record)")

# ------------------------------------------------------------------ compile
rt, _ = run(SANDBOX + ["tectonic", "--only-cached", TEX], HERE, os.path.join(HERE, "DR4FIRST1_tex_build.txt"))
if rt != 0 or not os.path.isfile(os.path.join(HERE, PDF)): finish("BUILD: FAILED (tectonic; see DR4FIRST1_tex_build.txt)", 1)
P(f"PDF: {PDF} ({os.path.getsize(os.path.join(HERE, PDF))} bytes), tectonic offline, exit 0")
rel = os.path.relpath(HERE, LEAN_DIR)
rl, tl = run(SANDBOX + ["lake", "env", "lean", f"{rel}/DR4FIRST1.lean"], LEAN_DIR, os.path.join(HERE, "compile.txt"))
rm, tm = run(SANDBOX + ["lake", "env", "lean", "-DmaxErrors=1000", f"{rel}/DR4FIRST1_MUTATE.lean"], LEAN_DIR, os.path.join(HERE, "compile_MUTATE.txt"))
mut = open(os.path.join(HERE, "DR4FIRST1_MUTATE.lean")).read().splitlines()
starts = [i + 1 for i, l in enumerate(mut) if l.startswith("theorem ")]
errl = sorted({int(m.group(1)) for m in re.finditer(r"DR4FIRST1_MUTATE\.lean:(\d+):\d+: error", tm)})
hit = sum(1 for j, s in enumerate(starts) if any(s <= e < (starts[j + 1] if j + 1 < len(starts) else 10 ** 9) for e in errl))
P(f"Lean: DR4FIRST1.lean exit {rl} (must be 0, no error, no sorry); mutant exit {rm}, theorems with an error {hit} of {len(starts)} (must be all)")
if rl != 0 or "error" in tl or "sorry" in tl or rm == 0 or hit != len(starts): finish("BUILD: FAILED (Lean)", 1)

# ------------------------------------------------------------------ archive
ARCH = []
for L in LANES:
    folder = os.path.dirname(L["row"]["result"])
    for fn in sorted(os.listdir(os.path.join(ROOT, folder))):
        if fn in ("RESULT.md", "FROZEN_CRITERIA.md", "DEPARTURES.md", "RED_TEAM.md") or re.match(r"(ADDENDUM|AMENDMENT).*\.md$", fn):
            relx = f"{folder}/{fn}"
            if git("cat-file", "-e", f"HEAD:{relx}") is not None: ARCH.append(relx)
ARCH.append(S.PAGE_ONE_SCAN_FILE)
KIT = ["FROZEN_CRITERIA.md", "INVENTORY.md", "DR4FIRST1_inventory.json", "DR4FIRST1_inventory.py", "DR4FIRST1_spec.py", "DR4FIRST1_build.py",
       "DR4FIRST1_audit.py", "DR4FIRST1_publish.py", "DR4FIRST1_publish_refusal_test.py", "DR4FIRST1.lean", "DR4FIRST1_MUTATE.lean", TEX,
       "DR4FIRST1.zenodo.json", "compile.txt", "compile_MUTATE.txt", "README.md"]
ARCH += [f"{REL}/{k}" for k in KIT if os.path.isfile(os.path.join(HERE, k))]
MANI = {}
with zipfile.ZipFile(os.path.join(HERE, ZIP), "w", zipfile.ZIP_DEFLATED) as z:
    for relx in sorted(set(ARCH)):
        b = open(os.path.join(ROOT, relx), "rb").read()
        if HOMEMARK.encode() in b: finish(f"BUILD: FAILED (home path in {relx})", 1)
        zi = zipfile.ZipInfo(f"DR4FIRST1/{relx}", date_time=(2026, 12, 3, 0, 0, 0)); zi.compress_type = zipfile.ZIP_DEFLATED
        z.writestr(zi, b); MANI[relx] = hashlib.sha256(b).hexdigest()
json.dump(MANI, open(os.path.join(HERE, "DR4FIRST1_archive_manifest.json"), "w"), indent=1, sort_keys=True)
P(f"archive: {len(MANI)} files in {ZIP}")
for fn in (PDF, ZIP):
    P(f"md5 {fn} {hashlib.md5(open(os.path.join(HERE, fn), 'rb').read()).hexdigest()}")
finish("BUILD: FINAL", 0)
