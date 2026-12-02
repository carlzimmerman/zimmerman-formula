#!/usr/bin/env python3
"""DR4RES1 EARLY NOTE audit (decision 2026-12-02j), run as DR4RES1_audit.py --early-note [--rehearsal-dr3] [--tex P]
and its twin as DR4RES1_audit.py --early-note [--rehearsal-dr3] --twin. Re-reads with DR4RES1_audit.py's own reading
code (not the generator's). Checks:
  E1 every fact re-read from its source equals its value
  E2 every \\src and \\vbline value in the note equals its escaped source value; both footings' fit lines present,
     each fit line followed by its [7(e)] lines in source order
  E3 no number outside the fact macros (identifiers and dates only)
  E4 no label or verdict word, in either direction, outside the verbatim block, except the one sentence (\\tocome) that
     says the labels are still to come; no pooled footing; no comparison sentence of the note's own
  E5 every release-day decision file on disk (except the two deposit permissions) is named, and only those
  E6 no home path, e-mail or token in the note, facts, metadata, compile outputs
  E7 Lean: every marked literal equals its fact; only tolerance and structural numbers unmarked; compiled exit 0, the
     file compiled is this file; every twin theorem fails
  E8 the PDF is built from this .tex
  E9 the watermark is present exactly in a DR3 rehearsal (note, PDF background command and Zenodo title), and a real
     build reads only the release folder
  E10 Zenodo metadata: title and version as fixed; creators, licence, keywords as DR4OC1 v1.2; registrations cited;
     every number in the description is a fact value
Last line: EARLY AUDIT: PASS (...) or EARLY AUDIT: FAIL (...).
"""
import socket


def _no_network(*a, **k):
    raise RuntimeError("network disabled")


socket.socket = _no_network
socket.create_connection = _no_network
socket.getaddrinfo = _no_network

import argparse, hashlib, importlib.util, json, os, re, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
_s = importlib.util.spec_from_file_location("dr4res1audit", os.path.join(HERE, "DR4RES1_audit.py"))
A = importlib.util.module_from_spec(_s)
_s.loader.exec_module(A)
WATERMARK = "FORMAT REHEARSAL ON DR3, NOT A RESULT, NOT FOR DEPOSIT"
TITLE = "Gaia DR4 wide binaries: the registered primary fit (statistical error only; labels to follow)"
REL = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"
FORBIDDEN = re.compile(r"(?i)\b(consistent|inconsistent|favou?rs?|favou?red|disfavou?r\w*|survives?|surviving|exclude[sd]?|excluding|exclusion|"
                       r"confirm\w*|rules? out|ruled out|supports?|supported|newtonian result|boost detected|detects?|detected|falsif\w*|kill\w*|"
                       r"verdict|preferred|prefers?|wins?|loses|refut\w*|validat\w*|vindicat\w*|agree\w*|disagree\w*|tension|"
                       r"higher than|lower than|larger than|smaller than|above|below|exceeds?)\b")
TOCOME = "every registered label may read UNDECIDED"
RES = []


def check(name, problems, detail=""):
    RES.append((name, not problems))
    print(f"{'PASS' if not problems else 'FAIL'} {name}{(': ' + detail) if detail else ''}")
    for p in problems[:20]:
        print(f"     - {p}")


def audit(out, tex_path, reh):
    facts = json.load(open(os.path.join(out, "DR4RES1_early_facts.json"), encoding="utf-8"))
    man = json.load(open(os.path.join(out, "DR4RES1_early_manifest.json")))
    zen = json.load(open(os.path.join(out, "DR4RES1.zenodo.json"), encoding="utf-8"))
    tex = open(tex_path, encoding="utf-8").read()
    body = tex.split("\\begin{document}", 1)[1]
    print(f"DR4RES1 early-note audit ({'DR3 FORMAT REHEARSAL' if reh else 'release folder'}); {len(facts['facts'])} facts")
    fresh, pr = {}, []
    for f in facts["facts"]:
        try:
            v = A.reread(f, fresh, None, [])
        except Exception as e:
            v = None
            pr.append(f"{f['id']}: cannot re-read ({type(e).__name__} {e})")
        fresh[f["id"]] = v
        if v is not None and v != f["value"]:
            pr.append(f"{f['id']}: facts {f['value']!r}, source now {v!r}")
    check("E1 every fact re-read from its source", pr, f"{len(facts['facts'])} facts")

    ms = A.macros(body, names=("src", "vbline"))
    pr = []
    for name, fid, val, s, e in ms:
        if fid not in fresh or fresh[fid] is None or val != A.esc(fresh[fid]):
            pr.append(f"\\{name}{{{fid}}}: note {val!r}, source {fresh.get(fid)!r}")
    for foot in ("canonical", "alt"):
        seq = [fid for name, fid, *_ in ms if name == "vbline" and (fid == f"fit.{foot}.line" or fid.startswith(f"e7.{foot}."))]
        want = [f"fit.{foot}.line"] + [f"e7.{foot}.{i}" for i in range(len(seq) - 1)]
        if not seq or seq != want:
            pr.append(f"{foot}: the verbatim block is not the fit line followed by its [7(e)] lines in order")
    check("E2 every value and verbatim line equals its source; both footings present", pr, f"{len(ms)} values")

    own = body
    for name, fid, val, s0, e0 in sorted(ms, key=lambda x: -x[3]):
        own = own[:s0] + " FACT " + own[e0:]
    own = re.sub(r"(?m)(?<!\\)%.*$", "", own)
    own = own.replace("[7(e)]", " AMDT-SEVEN-E ")          # the amendment's name, not a number
    own = re.sub(r"\^\{?\d+\}?", "^", own)
    pr = []
    for m in re.finditer(r"[A-Za-z0-9_./:+\-\\]*\d[A-Za-z0-9_./:+\-\\]*", own):
        t = m.group(0).strip(".:-\\")
        if not (re.search(r"[A-Za-z]", t) or re.fullmatch(r"\d{4}-\d{2}-\d{2}", t) or t == "1/2"):
            pr.append(f"bare number {t!r}")
    check("E3 no number outside the fact macros", pr)

    pr = []
    outside = body
    for name, fid, val, s, e in sorted(ms, key=lambda x: -x[3]):
        if name == "vbline":
            outside = outside[:s] + " VERBATIM " + outside[e:]
    tc = [m for m in re.finditer(r"\\tocome\{", outside)]
    if len(tc) != 1:
        pr.append(f"the still-to-come sentence occurs {len(tc)} times (one required)")
    else:
        inner, end = A.group_after(outside, tc[0].end() - 1)
        if inner != TOCOME:
            pr.append("the still-to-come sentence is not the fixed one")
        outside = outside[:tc[0].start()] + " TOCOME " + outside[end:]
    rendered = A.strip_macros(outside, keep_values=True)
    for m in FORBIDDEN.finditer(rendered):
        pr.append(f"forbidden word {m.group(0)!r}: ...{rendered[max(0, m.start() - 40):m.end() + 20]!r}")
    spec = json.load(open(os.path.join(ROOT, "closure_2026_12_02/DR4LED1_result_ledger/ledger_spec.json"), encoding="utf-8"))
    for w in sorted(set(x for v in spec["vocab"].values() for x in v["words"]) | {"UNDECIDED", "LEVEL", "NOT DIAGNOSTIC"}):
        if len(w) > 3 and re.fullmatch(r"[A-Z][A-Z _()-]+[A-Z)]", w) and re.search(r"(?<![A-Za-z_])" + re.escape(w) + r"(?![A-Za-z_])", rendered):
            pr.append(f"label word {w!r} outside the still-to-come sentence")
    if re.search(r"(?i)\bpool", rendered.replace("never pooled", "")):
        pr.append("a pooled footing")
    for m in FORBIDDEN.finditer(re.sub(r"<code>.*?</code>", " ", zen["metadata"]["description"])):
        pr.append(f"Zenodo description: forbidden word {m.group(0)!r}")
    check("E4 no label, verdict, interpretation or comparison word outside the verbatim block and the fixed sentence", pr)

    pr = []
    import glob as _g
    ondisk = sorted(os.path.basename(p) for p in _g.glob(os.path.join(ROOT, "prep_2026/gaia_dr4_prep/OWNER_DECISION_2026-12-02*.md"))
                    if "RESULTS_DEPOSIT" not in p and "EARLY_NOTE_DEPOSIT" not in p)
    named = sorted(set(x.replace("\\_", "_") for x in re.findall(r"\\texttt\{(OWNER\\_DECISION[^}]*)\}", body)))
    if named != ondisk:
        pr.append(f"named {named} but on disk {ondisk}")
    check("E5 every release-day decision file on disk is named (the two deposit permissions apart)", pr, f"{len(ondisk)} files")

    pr = []
    for nm, txt in (("note", tex), ("facts", open(os.path.join(out, "DR4RES1_early_facts.json")).read()), ("metadata", json.dumps(zen)),
                    ("compile_early.txt", open(os.path.join(out, "compile_early.txt")).read()),
                    ("compile_early_MUTATE.txt", open(os.path.join(out, "compile_early_MUTATE.txt")).read())):
        pr += A.leak_problems(nm, txt)
    check("E6 no home path, e-mail or token", pr)

    pr = []
    lean = open(os.path.join(out, "DR4RES1_early.lean"), encoding="utf-8").read()
    leanm = open(os.path.join(out, "DR4RES1_early_MUTATE.lean"), encoding="utf-8").read()
    lits = re.findall(r"/- fact (\S+) -/ \((\S+) : ℝ\)", lean)
    for fid, lit in lits:
        if fresh.get(fid) is None or float(lit) != float(fresh[fid].lstrip("+")):
            pr.append(f"Lean literal {lit} for {fid}, source {fresh.get(fid)!r}")
    stmts = re.findall(r"(?m)^    (.*) := by", lean)
    for st in stmts:
        for t in re.findall(r"(?<![A-Za-z_.])\d+(?:\.\d+)?(?![A-Za-z_])", re.sub(r"/- fact \S+ -/ \(\S+ : ℝ\)", "F", st)):
            if not re.fullmatch(r"0\.0*5|0|1|2", t):
                pr.append(f"unmarked number {t} in a Lean statement")
    names = re.findall(r"(?m)^theorem (\S+) :", lean)
    if names != facts["lean_theorems"] or re.findall(r"(?m)^theorem (\S+) :", leanm) != names:
        pr.append("theorem lists differ")
    for st, stm in zip(stmts, re.findall(r"(?m)^    (.*) := by", leanm)):
        if stm != f"¬ ({st})":
            pr.append("a twin statement is not the negation"); break
    c = open(os.path.join(out, "compile_early.txt")).read().strip().splitlines()
    if not c or c[-1] != "exit 0" or any("error" in l for l in c):
        pr.append("compile_early.txt does not end with exit 0")
    if hashlib.sha256(lean.encode()).hexdigest() != man["lean_sha256"] or hashlib.sha256(leanm.encode()).hexdigest() != man["lean_mutate_sha256"]:
        pr.append("the Lean files are not the ones compiled")
    cm = open(os.path.join(out, "compile_early_MUTATE.txt")).read()
    lines = leanm.splitlines()
    starts = [i + 1 for i, l in enumerate(lines) if l.startswith("theorem ")]
    errs = [int(x) for x in re.findall(r"DR4RES1_early_MUTATE\.lean:(\d+):\d+: error", cm)]
    for i, s in enumerate(starts):
        e = starts[i + 1] if i + 1 < len(starts) else len(lines) + 1
        if not any(s <= x < e for x in errs):
            pr.append(f"twin theorem {names[i]} has no error")
    if cm.strip().splitlines()[-1] == "exit 0":
        pr.append("the twin compiled")
    check("E7 Lean: literals = facts; compiled; every twin theorem fails", pr, f"{len(names)} theorems")

    pr = []
    pdf = os.path.join(out, man["pdf"])
    if hashlib.sha256(tex.encode()).hexdigest() != man["tex_sha256"] or not os.path.isfile(pdf) or hashlib.sha256(open(pdf, "rb").read()).hexdigest() != man["pdf_sha256"]:
        pr.append("the PDF is not the one built from this .tex")
    check("E8 the PDF is built from this .tex", pr)

    pr = []
    has_w = WATERMARK in tex and "\\rehearsalbanner" in body and zen["metadata"]["title"].startswith(f"[{WATERMARK}]")
    if reh and not has_w:
        pr.append("rehearsal without the full watermark")
    if not reh:
        if WATERMARK in tex or "rehearsal" in zen["metadata"]["title"].lower():
            pr.append("a release build carries the rehearsal watermark")
        for k, v in facts["sources"].items():
            if v and k != "nm" and not v.startswith(REL):
                pr.append(f"a release build reads {k} from outside the release folder: {v}")
        if "REHEARSAL" in out:
            pr.append("a release build in the rehearsal folder")
    check("E9 watermark exactly on a DR3 rehearsal; a release build reads the release folder only", pr)

    pr = []
    md = zen["metadata"]
    if md["title"].replace(f"[{WATERMARK}] ", "") != TITLE or md["version"] != "1.0 (primary fit, labels to follow)":
        pr.append("title or version not as fixed")
    base = json.load(open(os.path.join(ROOT, "closure_2026_11_28/LFL1_like_for_like_milky_way/DR4OC1_v1_2.zenodo.json")))["metadata"]
    for k in ("creators", "license", "keywords"):
        if md[k] != base[k]:
            pr.append(f"{k} differs from DR4OC1 v1.2's")
    dois = {x["identifier"] for x in md["related_identifiers"]}
    for fid, v in fresh.items():
        if fid.startswith("reg.") and fid.endswith(".doi") and v not in dois:
            pr.append(f"{v} not cited")
    vals = set(v for v in fresh.values() if v)
    vals |= set(t for v in fresh.values() if v for t in re.findall(r"[-+]?\d+(?:\.\d+)?", v))
    dtext = re.sub(r"\d{4}-\d{2}-\d{2}", " ", re.sub(r"<[^>]+>", " ", md["description"])).replace("1/2", " ")
    for t in re.findall(r"(?<![A-Za-z0-9.+-])[-+]?\d+(?:\.\d+)?(?![A-Za-z0-9])", dtext):
        if t not in vals:
            pr.append(f"number {t} in the description is not in a source file")
    check("E10 Zenodo metadata: fixed title and version; creators, licence, keywords; registrations; numbers from sources", pr)
    bad = [n for n, ok in RES if not ok]
    print(f"EARLY AUDIT: {'PASS' if not bad else 'FAIL'} ({len(RES) - len(bad)} of {len(RES)} checks pass" +
          (f"; failed: {', '.join(b.split(' ')[0] for b in bad)}" if bad else "") + (f"; {WATERMARK}" if reh else "") + ")")
    return 1 if bad else 0


def twin(out, reh):
    tex_path = os.path.join(out, "DR4RES1_early_note.tex")
    tex = open(tex_path, encoding="utf-8").read()
    i = tex.index("\\begin{document}")
    m = re.search(r"\\vbline\{fit\.canonical\.line\}\{[^}]*?gamma\\_inf = (\d+\.\d+)", tex[i:])
    s, e = i + m.start(1), i + m.end(1)
    v = m.group(1)
    t1 = tex[:s] + v[:-1] + str((int(v[-1]) + 1) % 10) + tex[e:]
    j = tex.index("\\end{document}")
    t2 = tex[:j] + "The canonical fit is consistent with the prediction.\n" + tex[j:]
    t3 = tex.replace("\\tocome{every registered label may read UNDECIDED}", "every registered label may read UNDECIDED")
    cases = [("T1 one number of the canonical fit line altered", t1, "E2"), ("T2 a verdict sentence planted", t2, "E4"),
             ("T3 the label word moved out of the fixed sentence", t3, "E4")]
    lines, ok = [f"DR4RES1 early-note audit twins ({'DR3 FORMAT REHEARSAL' if reh else 'release build'}; scratch copies, the note itself untouched)"], True
    T = tempfile.mkdtemp(prefix="dr4res1_early_twin_")
    try:
        for name, text, must in cases:
            p = os.path.join(T, "DR4RES1_early_note.tex")
            open(p, "w", encoding="utf-8").write(text)
            r = subprocess.run([sys.executable, "-I", "-B", os.path.abspath(__file__), "--tex", p] + (["--rehearsal-dr3"] if reh else []),
                               cwd=ROOT, capture_output=True, text=True)
            fails = [l.split(" ")[1] for l in r.stdout.splitlines() if l.startswith("FAIL ")]
            b = r.returncode == 1 and must in fails
            ok &= b
            lines.append(f"{'BITES' if b else 'DOES NOT BITE'} {name}: exit {r.returncode}; failing {', '.join(fails) or 'none'}; {must} must fail")
    finally:
        shutil.rmtree(T, ignore_errors=True)
    lines.append(f"EARLY MUTATE: {sum(1 for l in lines if l.startswith('BITES'))} of {len(cases)} twins bite (all must)")
    open(os.path.join(out, "DR4RES1_early_audit_MUTATE.out"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))
    return 0 if ok else 1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rehearsal-dr3", action="store_true")
    ap.add_argument("--tex")
    ap.add_argument("--twin", action="store_true")
    a = ap.parse_args()
    out = os.path.join(HERE, "early_note_REHEARSAL_DR3_NOT_A_RESULT" if a.rehearsal_dr3 else "early_note")
    if a.twin:
        return twin(out, a.rehearsal_dr3)
    return audit(out, a.tex or os.path.join(out, "DR4RES1_early_note.tex"), a.rehearsal_dr3)


if __name__ == "__main__":
    sys.exit(main())
