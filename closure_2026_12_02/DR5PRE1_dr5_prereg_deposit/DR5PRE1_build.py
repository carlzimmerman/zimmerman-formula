#!/usr/bin/env python3
"""Deposit-kit BUILD (owner decision prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02q_DEPOSIT_CLOSURE_AND_DR5_PREREG.md,
"deposit the closure and DR5 prereg on zenodo"). The same file serves both kits; the kit is the file-name prefix
(CLS1 = the closure statement after Gaia DR4; DR5PRE1 = the DR5 pre-registration) and everything kit-specific is in
<KIT>_spec.py beside it.

  python3 -I -B closure_2026_12_02/<kit folder>/<KIT>_build.py

Steps (any failure refuses; nothing is published, Zenodo is never contacted, no token is read):
  1. the committed markdown must equal its copy at HEAD (the PDF carries the committed text only);
  2. every number the spec traces is re-read from its committed source and must equal what the markdown prints
     (rule per fact: exact, numeric equality, rounding to the printed digits, or a named derivation);
  3. the PDF: a short header (title, date 2026-12-02, author and affiliation copied from DR4RES1.zenodo.json, the line
     "kappa = 1/2 FITTED; footings never pooled", the source file and its sha256), then the markdown's own text,
     converted by pandoc into LaTeX and typeset by tectonic (--only-cached, network denied), the route of DR4RES1;
     hyphenation is switched off so that the PDF text can be compared word for word with the markdown;
  4. Lean: <KIT>.lean (the printed arithmetic, exact rationals) and <KIT>_MUTATE.lean (every theorem negated, same proof),
     compiled in the repository's lake project fable_independent_2026/lean_2026; valid exit 0, twin exit != 0;
  5. Zenodo metadata <KIT>.zenodo.json (creators and licence copied from DR4RES1.zenodo.json), facts, manifest.
Last line of <KIT>_build.out: "BUILD: BUILT" or "BUILD: REFUSED (...)" / "BUILD: FAILED (...)".
kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
"""
import socket


def _no_network(*a, **k):
    raise RuntimeError("deposit-kit build: network disabled")


socket.socket = _no_network
socket.create_connection = _no_network
socket.getaddrinfo = _no_network

import datetime, hashlib, importlib.util, json, os, re, shutil, subprocess, sys, unicodedata
from decimal import Decimal, ROUND_HALF_UP

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
KIT = os.path.basename(os.path.abspath(__file__)).split("_")[0]
_s = importlib.util.spec_from_file_location(f"{KIT.lower()}spec", os.path.join(HERE, f"{KIT}_spec.py"))
S = importlib.util.module_from_spec(_s)
_s.loader.exec_module(S)
LEAN_DIR = os.path.join(ROOT, "fable_independent_2026", "lean_2026")
SANDBOX = ["nice", "-n", "15", "sandbox-exec", "-p", "(version 1)(allow default)(deny network*)"]
TEMPLATE_META = "closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.zenodo.json"
DATE = "2026-12-02"
KAPPA_LINE = "kappa = 1/2 FITTED; footings never pooled"
MARKER = "Text of the committed file follows."
LOG = []


def P(s):
    s = s.replace(ROOT + "/", "").replace(os.path.expanduser("~"), "<home>")
    LOG.append(s)
    print(s, flush=True)


def finish(word, code):
    P("BUILD: " + word)
    open(os.path.join(HERE, f"{KIT}_build.out"), "w").write("\n".join(LOG) + "\n")
    return code


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def tool(name):
    for p in (shutil.which(name), f"/opt/homebrew/bin/{name}", f"/opt/homebrew/Caskroom/miniconda/base/bin/{name}"):
        if p and os.path.isfile(p):
            return p
    return None


def git_show(rel):
    return subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True).stdout


def tex_escape(s):
    rep = {"\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$", "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}",
           "~": r"\textasciitilde{}", "^": r"\textasciicircum{}"}
    return "".join(rep.get(c, c) for c in s)


# ------------------------------------------------------------------ facts: the build's own reading
def read_src(rel, pat, grp=1, occ=0):
    p = os.path.join(ROOT, rel)
    if not os.path.isfile(p):
        raise LookupError(f"{rel}: missing")
    m = list(re.finditer(pat, open(p, encoding="utf-8").read(), re.M))
    if len(m) <= occ:
        raise LookupError(f"{rel}: pattern {pat!r} found {len(m)} times (occurrence {occ} wanted)")
    return m[occ].group(grp)


def rule_ok(f, vals):
    pr = f["printed"]
    r = f["rule"]
    if r == "exact":
        return all(v == pr for v in vals)
    if r == "numeq":
        return all(Decimal(v) == Decimal(pr) for v in vals)
    if r == "round":
        q = Decimal(1).scaleb(Decimal(pr).as_tuple().exponent)
        return all(Decimal(v).quantize(q, rounding=ROUND_HALF_UP) == Decimal(pr) for v in vals)
    if r == "int":
        return all(int(v.replace(",", "")) == int(pr.replace(",", "")) for v in vals)
    if r == "derived":
        return bool(getattr(S, f["derive"])(vals, pr))
    raise ValueError(r)


def read_facts():
    out, bad = [], []
    for f in S.FACTS:
        vals = [read_src(*s) for s in f["srcs"]]
        ok = rule_ok(f, vals)
        out.append(dict(id=f["id"], printed=f["printed"], rule=f["rule"], sources=[s[0] for s in f["srcs"]], source_values=vals, ok=ok))
        if not ok:
            bad.append(f"{f['id']}: printed {f['printed']!r}, source values {vals} (rule {f['rule']})")
    return out, bad


# ------------------------------------------------------------------ Lean
LEAN_HEAD = """/-
{kit}{what}
Every literal marked /- fact ID -/ is a value of {kit}_facts.json (read from its committed source at build time by
{kit}_build.py); {kit}_audit.py checks each against its fact. This file certifies only the arithmetic that the deposited
text prints (exact rationals; a printed rounding is a half-open interval of half a unit in the last printed digit).
It certifies nothing about the physics or the data. kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
-/
import Mathlib

namespace {ns}

"""


def write_lean(path, mutate):
    ns = KIT + ("M" if mutate else "")
    what = (" MUTATE twin: every theorem below is the negation of the certified one, with the same proof; each must fail."
            if mutate else ": Lean certificate for the printed arithmetic of the deposited text, and nothing else.")
    body = ""
    for name, stmt, proof in S.LEAN:
        st = f"¬ ({stmt})" if mutate else stmt
        body += f"theorem {name} :\n    {st} := {proof}\n\n"
    open(path, "w", encoding="utf-8").write(LEAN_HEAD.format(kit=KIT, what=what, ns=ns) + body + f"end {ns}\n")


def compile_lean(fn, outn):
    rel = os.path.relpath(os.path.join(HERE, fn), LEAN_DIR)
    r = subprocess.run(SANDBOX + [tool("lake") or "lake", "env", "lean", rel], cwd=LEAN_DIR, capture_output=True, text=True)
    txt = (r.stdout + r.stderr).replace(ROOT + "/", "").replace(os.path.expanduser("~"), "<home>")
    open(os.path.join(HERE, outn), "w").write(f"lake env lean {os.path.relpath(os.path.join(HERE, fn), ROOT)}  (sha256 {sha(os.path.join(HERE, fn))})\n" + txt + f"exit {r.returncode}\n")
    return r.returncode


# ------------------------------------------------------------------ PDF
PREAMBLE = r"""%% {kit}: deposit PDF. GENERATED by {kit}_build.py from the committed markdown; do not edit by hand.
\documentclass[10pt]{{article}}
\usepackage[margin=0.9in]{{geometry}}
\usepackage[T1]{{fontenc}}
\usepackage[utf8]{{inputenc}}
\usepackage{{lmodern}}
\usepackage{{xcolor}}
\usepackage[hidelinks]{{hyperref}}
\hypersetup{{pdftitle={{{title}}},pdfauthor={{{author}}}}}
\providecommand{{\tightlist}}{{\setlength{{\itemsep}}{{0pt}}\setlength{{\parskip}}{{0pt}}}}
\setcounter{{secnumdepth}}{{0}}
\setlength{{\parskip}}{{4pt}}\setlength{{\parindent}}{{0pt}}
\hyphenpenalty=10000 \exhyphenpenalty=10000
\pagestyle{{empty}}
\begin{{document}}
\raggedright
"""


def normalise(t):
    t = unicodedata.normalize("NFKC", t)
    for a, b in (("“", '"'), ("”", '"'), ("‘", "'"), ("’", "'"), ("–", "-"), ("—", "-"), ("\f", " ")):
        t = t.replace(a, b)
    return re.sub(r"\s+", " ", t).strip()


def header_lines(meta_c):
    author = meta_c["name"] + " (" + meta_c["affiliation"] + ")"
    return [S.TITLE, author, DATE, KAPPA_LINE, f"Source: {S.MD} (sha256 {sha(os.path.join(ROOT, S.MD))})", MARKER], author


def main():
    try:
        os.nice(15)
    except OSError:
        pass
    utc = datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%MZ")
    P(f"{KIT} deposit-kit build {utc}; source {S.MD}; {KAPPA_LINE}. Nothing is published; Zenodo is not contacted.")
    mdp = os.path.join(ROOT, S.MD)
    if not os.path.isfile(mdp):
        return finish(f"REFUSED ({S.MD} missing)", 3)
    if open(mdp, "rb").read() != git_show(S.MD):
        return finish(f"REFUSED ({S.MD} differs from its copy at HEAD; the deposit carries committed text only)", 3)
    P(f"source equals HEAD: {S.MD} sha256 {sha(mdp)}")
    # facts
    try:
        facts, bad = read_facts()
    except LookupError as e:
        return finish(f"REFUSED (a traced source is missing or does not match its recipe: {e})", 3)
    for b in bad:
        P("MISMATCH " + b)
    if bad:
        return finish(f"REFUSED ({len(bad)} printed numbers differ from their committed sources; the statement is not changed here)", 3)
    P(f"facts: {len(facts)} traced numbers, each equal to its committed source by its rule")
    tm = json.load(open(os.path.join(ROOT, TEMPLATE_META)))["metadata"]
    hl, author = header_lines(tm["creators"][0])
    # tex
    pandoc, tectonic, pdftotext = tool("pandoc"), tool("tectonic"), tool("pdftotext")
    if not (pandoc and tectonic and pdftotext):
        return finish("FAILED (pandoc, tectonic or pdftotext not found)", 1)
    r = subprocess.run([pandoc, "-f", "markdown", "-t", "latex", "--wrap=preserve", mdp], capture_output=True, text=True)
    if r.returncode != 0:
        return finish("FAILED (pandoc)", 1)
    frag = r.stdout
    head = (r"\begin{center}" + "\n" + r"{\large\bfseries " + tex_escape(hl[0]) + r"}\\[6pt]" + "\n" + tex_escape(hl[1]) + r"\\" + "\n" +
            tex_escape(hl[2]) + r"\\" + "\n" + tex_escape(hl[3]) + r"\\[4pt]" + "\n" + r"{\small " + tex_escape(hl[4]) + r"}" + "\n" +
            r"\end{center}" + "\n" + r"\noindent{\small\itshape " + tex_escape(hl[5]) + r"}\par\medskip\hrule\medskip" + "\n")
    tex = PREAMBLE.format(kit=KIT, title=tex_escape(S.TITLE), author=tex_escape(author)) + head + frag + "\n\\end{document}\n"
    texn = S.PDFNAME[:-4] + ".tex"
    open(os.path.join(HERE, texn), "w", encoding="utf-8").write(tex)
    pdf = os.path.join(HERE, S.PDFNAME)
    if os.path.exists(pdf):
        os.remove(pdf)
    r = subprocess.run(SANDBOX + [tectonic, "--only-cached", texn], cwd=HERE, capture_output=True, text=True)
    open(os.path.join(HERE, f"{KIT}_tex_build.txt"), "w").write((r.stdout + r.stderr).replace(ROOT + "/", "").replace(os.path.expanduser("~"), "<home>") + f"exit {r.returncode}\n")
    if r.returncode != 0 or not os.path.isfile(pdf):
        return finish("FAILED (tectonic; see the tex build log)", 1)
    txt = subprocess.run([pdftotext, pdf, "-"], capture_output=True, text=True).stdout
    open(os.path.join(HERE, f"{KIT}_pdf_text.txt"), "w", encoding="utf-8").write(txt)
    P(f"PDF {S.PDFNAME}: {os.path.getsize(pdf)} bytes; text extracted ({len(normalise(txt))} characters)")
    # lean
    write_lean(os.path.join(HERE, f"{KIT}.lean"), False)
    write_lean(os.path.join(HERE, f"{KIT}_MUTATE.lean"), True)
    cv = compile_lean(f"{KIT}.lean", f"{KIT}_lean.out")
    cm = compile_lean(f"{KIT}_MUTATE.lean", f"{KIT}_lean_MUTATE.out")
    P(f"Lean: {len(S.LEAN)} theorems; {KIT}.lean exit {cv} (must be 0); {KIT}_MUTATE.lean exit {cm} (must not be 0)")
    # metadata
    meta = dict(upload_type="publication", publication_type="workingpaper", language="eng", title=S.TITLE, version=S.VERSION,
                creators=tm["creators"], description=S.DESCRIPTION, keywords=S.KEYWORDS, license=tm["license"],
                related_identifiers=S.RELATED)
    json.dump({"metadata": meta, "built_from": {"creators_license": TEMPLATE_META, "source": S.MD,
                                                "decision": "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02q_DEPOSIT_CLOSURE_AND_DR5_PREREG.md"}},
              open(os.path.join(HERE, f"{KIT}.zenodo.json"), "w"), indent=1, ensure_ascii=False)
    json.dump(dict(kit=KIT, build_utc=utc, source=S.MD, source_sha256=sha(mdp), facts=facts), open(os.path.join(HERE, f"{KIT}_facts.json"), "w"), indent=1, ensure_ascii=False)
    status = "BUILT"
    if cv != 0 or cm == 0:
        status = "FAILED (Lean)"
    json.dump(dict(kit=KIT, status=status, build_utc=utc, source=S.MD, source_sha256=sha(mdp), tex=texn, tex_sha256=sha(os.path.join(HERE, texn)),
                   pdf=S.PDFNAME, pdf_sha256=sha(pdf), pdf_bytes=os.path.getsize(pdf), lean_sha256=sha(os.path.join(HERE, f"{KIT}.lean")),
                   lean_mutate_sha256=sha(os.path.join(HERE, f"{KIT}_MUTATE.lean")), lean_exit=cv, lean_mutate_exit=cm,
                   header=hl), open(os.path.join(HERE, f"{KIT}_manifest.json"), "w"), indent=1, ensure_ascii=False)
    return finish(status, 0 if status == "BUILT" else 1)


if __name__ == "__main__":
    sys.exit(main())
