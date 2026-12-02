#!/usr/bin/env python3
"""Deposit-kit AUDIT (owner decision 2026-12-02q). The same file serves both kits; the kit is the file-name prefix and
the kit-specific facts are in <KIT>_spec.py. Its reading code is its own (it does not call the build's).

  python3 -I -B closure_2026_12_02/<kit folder>/<KIT>_audit.py          writes <KIT>_audit.out

Checks (last line "AUDIT: PASS (n of n checks pass)" or "AUDIT: FAIL (...)"):
  A1 every traced number re-read from its committed source satisfies its rule against the printed value
  A2 every traced number is printed in the PDF text, in its own context, the stated number of times
  A3 every number in the PDF text is a traced number or a listed structural item (dates, list numbers, the law's 1/2,
     a definition of the registration itself), each with its reason; nothing else
  A4 the PDF text is the committed markdown's text: same words and characters (letters and digits, in order) and the
     same multiset of numbers; the header is exactly title, author, 2026-12-02, "kappa = 1/2 FITTED; footings never
     pooled", the source path and the sha256 of the committed file
  A5 every quoted word (registered labels, lane words) is found in its source
  A6 no home path (the Users directory), e-mail address or token-like string in the PDF text, TeX, metadata, facts, manifest,
     build and compile outputs
  A7 Lean: every marked literal equals its fact (source value or printed value); the certificate compiled with exit 0
     and its compile output names this file's sha256; the twin compiled with exit != 0 and every twin theorem has an error
  A8 the PDF is the manifest's, built from this TeX; the markdown equals its copy at HEAD
  A9 Zenodo metadata: title as fixed (record-specific phrase present), creators and licence equal to DR4RES1.zenodo.json,
     no "negative results" keyword, related identifiers as fixed, every number in the description printed in the markdown
kappa = 1/2 FITTED; footings never pooled. Adopts nothing.
"""
import socket


def _no_network(*a, **k):
    raise RuntimeError("network disabled")


socket.socket = _no_network
socket.create_connection = _no_network
socket.getaddrinfo = _no_network

import collections, hashlib, importlib.util, json, os, re, shutil, subprocess, sys, unicodedata
from decimal import Decimal, ROUND_HALF_UP

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
KIT = os.path.basename(os.path.abspath(__file__)).split("_")[0]
_s = importlib.util.spec_from_file_location(f"{KIT.lower()}spec_a", os.path.join(HERE, f"{KIT}_spec.py"))
S = importlib.util.module_from_spec(_s)
_s.loader.exec_module(S)
TEMPLATE_META = "closure_2026_12_02/DR4RES1_results_deposit/DR4RES1.zenodo.json"
MARKER = "Text of the committed file follows."
NUM = re.compile(r"(?<![A-Za-z0-9_.])[+-]?\d(?:\d|,(?=\d))*(?:\.\d+)?(?:e[+-]?\d+)?(?![A-Za-z0-9_])")
HOME_RE = re.compile(r"/(?:Users|home)/[A-Za-z0-9._-]+")
MAIL_RE = re.compile(r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+\.[A-Za-z0-9.-]*[A-Za-z]{2,}")
TOK_RE = re.compile(r"(?<![A-Za-z0-9])(?=[A-Za-z0-9]*[A-Z])(?=[A-Za-z0-9]*[a-z])(?=[A-Za-z0-9]*[0-9])[A-Za-z0-9]{30,}(?![A-Za-z0-9])")


def norm(t):
    t = unicodedata.normalize("NFKC", t)
    for a, b in (("“", '"'), ("”", '"'), ("‘", "'"), ("’", "'"), ("–", "-"), ("—", "-"), ("\f", " ")):
        t = t.replace(a, b)
    return re.sub(r"\s+", " ", t).strip()


def alnum(t):
    return re.sub(r"[^A-Za-z0-9]", "", unicodedata.normalize("NFKC", t))


def sha_b(b):
    return hashlib.sha256(b).hexdigest()


def tool(name):
    for p in (shutil.which(name), f"/opt/homebrew/bin/{name}", f"/opt/homebrew/Caskroom/miniconda/base/bin/{name}"):
        if p and os.path.isfile(p):
            return p
    return None


def src_value(rel, pat, grp=1, occ=0):
    p = os.path.join(ROOT, rel)
    if not os.path.isfile(p):
        return None, f"{rel} missing"
    ms = list(re.finditer(pat, open(p, encoding="utf-8").read(), re.M))
    if len(ms) <= occ:
        return None, f"{rel}: {pat!r} found {len(ms)} times"
    return ms[occ].group(grp), None


def rule_holds(rule, printed, vals, derive=None):
    try:
        if rule == "exact":
            return all(v == printed for v in vals)
        if rule == "numeq":
            return all(Decimal(v) == Decimal(printed) for v in vals)
        if rule == "int":
            return all(int(v.replace(",", "")) == int(printed.replace(",", "")) for v in vals)
        if rule == "round":
            e = Decimal(printed).as_tuple().exponent
            return all(Decimal(v).quantize(Decimal(1).scaleb(e), rounding=ROUND_HALF_UP) == Decimal(printed) for v in vals)
        if rule == "derived":
            return bool(getattr(S, derive)(vals, printed))
    except Exception:
        return False
    return False


def leak_problems(name, text):
    p = []
    if ("/" + "Users/") in text or HOME_RE.search(text) or ROOT in text or os.path.expanduser("~") in text:
        p.append(f"{name}: home-directory path")
    m = MAIL_RE.search(text)
    if m:
        p.append(f"{name}: e-mail address {m.group(0)!r}")
    if TOK_RE.search(text) or ("ZENODO_ACCESS_" + "TOKEN") in text or re.search(r"Bearer [A-Za-z0-9]{8,}", text):
        p.append(f"{name}: token-like string")
    return p


def git_show(rel):
    return subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{rel}"], capture_output=True).stdout


def md_plain():
    r = subprocess.run([tool("pandoc"), "-f", "markdown", "-t", "plain", "--wrap=none", os.path.join(ROOT, S.MD)], capture_output=True, text=True)
    return r.stdout


def split_pdf_text(text):
    t = norm(text)
    if MARKER not in t:
        return None, t
    h, b = t.split(MARKER, 1)
    return h.strip(), b.strip()


def audit(pdf_text=None, facts=None, extra_leak=None, lean_text=None, quiet=False):
    """Returns (results, lines). Arguments override what is read from disk (used by the planted-error twins only)."""
    R, L = [], []

    def check(name, problems, info=""):
        ok = not problems
        R.append((name, ok))
        L.append(("PASS " if ok else "FAIL ") + name + (f": {info}" if info and ok else ""))
        for p in problems[:25]:
            L.append("     - " + p)

    facts = facts if facts is not None else S.FACTS
    man = json.load(open(os.path.join(HERE, f"{KIT}_manifest.json")))
    pdf = os.path.join(HERE, man["pdf"])
    if pdf_text is None:
        pdf_text = subprocess.run([tool("pdftotext"), pdf, "-"], capture_output=True, text=True).stdout
    head, body = split_pdf_text(pdf_text)

    # A1
    pr = []
    for f in facts:
        vals = []
        for s in f["srcs"]:
            v, err = src_value(*s)
            if err:
                pr.append(f"{f['id']}: {err}")
            vals.append(v)
        if None in vals:
            continue
        if not rule_holds(f["rule"], f["printed"], vals, f.get("derive")):
            pr.append(f"{f['id']}: printed {f['printed']!r} vs source {vals} (rule {f['rule']})")
    check("A1 every traced number equals its committed source", pr, f"{len(facts)} numbers")

    # A2 / A3
    pr, spans = [], []
    for f in facts:
        if not f.get("ctx"):
            continue
        ms = list(re.finditer(f["ctx"], body))
        if len(ms) != f.get("n", 1):
            pr.append(f"{f['id']}: context found {len(ms)} times, expected {f.get('n', 1)}")
        for m in ms:
            if m.group("v") != f["printed"]:
                pr.append(f"{f['id']}: printed {m.group('v')!r}, fact {f['printed']!r}")
            spans.append((m.start("v"), m.end("v"), f["id"]))
    check("A2 every traced number is printed in its context", pr, f"{sum(1 for f in facts if f.get('ctx'))} contexts")
    pr = []
    for a in S.ALLOW:
        ms = list(re.finditer(a["ctx"], body))
        if len(ms) != a.get("n", 1):
            pr.append(f"structural item {a['id']}: found {len(ms)} times, expected {a.get('n', 1)}")
        spans += [(m.start("v"), m.end("v"), a["id"]) for m in ms]
    toks = list(NUM.finditer(body))
    for m in toks:
        if not any(s <= m.start() and m.end() <= e for s, e, _ in spans):
            pr.append(f"number {m.group(0)!r} at ...{body[max(0, m.start() - 40):m.end() + 20]}... is neither traced nor listed")
    check("A3 every number in the PDF text is traced or a listed structural item", pr, f"{len(toks)} numbers in the text")

    # A4
    pr = []
    mdp = md_plain()
    if alnum(body) != alnum(mdp):
        a, b = alnum(body), alnum(mdp)
        i = next((k for k in range(min(len(a), len(b))) if a[k] != b[k]), min(len(a), len(b)))
        pr.append(f"PDF text differs from the markdown at character {i}: PDF ...{a[max(0, i - 30):i + 30]}... vs markdown ...{b[max(0, i - 30):i + 30]}...")
    cb, cm = collections.Counter(x.group(0) for x in NUM.finditer(body)), collections.Counter(x.group(0) for x in NUM.finditer(norm(mdp)))
    if cb != cm:
        pr.append(f"numbers differ: only in PDF {dict(cb - cm)}, only in markdown {dict(cm - cb)}")
    tm = json.load(open(os.path.join(ROOT, TEMPLATE_META)))["metadata"]["creators"][0]
    want = norm(" ".join([S.TITLE, tm["name"] + " (" + tm["affiliation"] + ")", "2026-12-02", "kappa = 1/2 FITTED; footings never pooled",
                          f"Source: {S.MD} (sha256 {sha_b(git_show(S.MD))})"]))
    if head != want:
        pr.append(f"header {head!r} is not {want!r}")
    check("A4 the PDF text is the committed markdown's text; header as fixed", pr, f"{len(alnum(body))} letters and digits, {sum(cb.values())} numbers")

    # A5
    pr = []
    for q in S.QUOTES:
        if not re.search(q["ctx"], body):
            pr.append(f"{q['id']}: {q['ctx']!r} not in the PDF text")
        for s in q["srcs"]:
            v, err = src_value(s[0], s[1], 0)
            if err:
                pr.append(f"{q['id']}: {err}")
    check("A5 every quoted word is found in its source", pr, f"{len(S.QUOTES)} quotes")

    # A6
    pr = []
    leakset = [("PDF text", pdf_text)]
    for fn in (man["tex"], f"{KIT}.zenodo.json", f"{KIT}_facts.json", f"{KIT}_manifest.json", f"{KIT}_build.out", f"{KIT}_lean.out",
               f"{KIT}_lean_MUTATE.out", f"{KIT}_tex_build.txt", f"{KIT}.lean", f"{KIT}_MUTATE.lean"):
        leakset.append((fn, open(os.path.join(HERE, fn), encoding="utf-8").read()))
    raw = open(pdf, "rb").read()
    if (b"/" + b"Users/") in raw or os.path.expanduser("~").encode() in raw:
        pr.append("PDF bytes: home-directory path")
    if extra_leak:
        leakset.append(("planted", extra_leak))
    for nm, txt in leakset:
        pr += leak_problems(nm, txt)
    check("A6 no home path, e-mail or token", pr, f"{len(leakset)} files")

    # A7
    pr = []
    lean = lean_text if lean_text is not None else open(os.path.join(HERE, f"{KIT}.lean"), encoding="utf-8").read()
    leanm = open(os.path.join(HERE, f"{KIT}_MUTATE.lean"), encoding="utf-8").read()
    fx = {f["id"]: f for f in facts}
    lits = re.findall(r"/- (fact|printed) (\S+) -/ \(([^ ]+) : ℚ\)", lean)
    for kind, fid, lit in lits:
        if fid not in fx:
            pr.append(f"Lean literal {fid} has no fact")
            continue
        f = fx[fid]
        if kind == "printed":
            ok = Decimal(lit) == Decimal(f["printed"].replace(",", ""))
        else:
            v, err = src_value(*f["srcs"][0])
            ok = v is not None and Decimal(lit) == Decimal(v.replace(",", ""))
        if not ok:
            pr.append(f"Lean literal {kind} {fid} = {lit} does not equal its fact")
    names = re.findall(r"^theorem (\S+) :", lean, re.M)
    if names != [n for n, _, _ in S.LEAN]:
        pr.append("the Lean theorems are not the spec's")
    co = open(os.path.join(HERE, f"{KIT}_lean.out"), encoding="utf-8").read()
    if not co.rstrip().endswith("exit 0") or sha_b(open(os.path.join(HERE, f"{KIT}.lean"), "rb").read()) not in co.splitlines()[0]:
        pr.append(f"{KIT}_lean.out: not exit 0 or not this file")
    if re.search(r"(?m)^\S+\.lean:\d+:\d+: error", co):
        pr.append(f"{KIT}_lean.out holds an error")
    cm = open(os.path.join(HERE, f"{KIT}_lean_MUTATE.out"), encoding="utf-8").read()
    if cm.rstrip().endswith("exit 0") or sha_b(open(os.path.join(HERE, f"{KIT}_MUTATE.lean"), "rb").read()) not in cm.splitlines()[0]:
        pr.append(f"{KIT}_lean_MUTATE.out: exit 0 or not this file")
    err_lines = {int(x) for x in re.findall(r"(?m)^\S+_MUTATE\.lean:(\d+):\d+: error", cm)}
    mlines = leanm.splitlines()
    for n, _, _ in S.LEAN:
        i = next(k for k, l in enumerate(mlines) if l.startswith(f"theorem {n} :"))
        if not ({i + 1, i + 2} & err_lines):
            pr.append(f"twin theorem {n} has no error")
    check("A7 Lean: literals = facts; certificate exit 0; every twin theorem fails", pr, f"{len(names)} theorems, {len(lits)} marked literals")

    # A8
    pr = []
    if sha_b(raw) != man["pdf_sha256"]:
        pr.append("PDF is not the manifest's")
    if sha_b(open(os.path.join(HERE, man["tex"]), "rb").read()) != man["tex_sha256"]:
        pr.append("TeX is not the manifest's")
    mdb = open(os.path.join(ROOT, S.MD), "rb").read()
    if mdb != git_show(S.MD) or sha_b(mdb) != man["source_sha256"]:
        pr.append("the markdown differs from HEAD or from the manifest")
    if man.get("status") != "BUILT":
        pr.append(f"manifest status {man.get('status')}")
    check("A8 PDF, TeX and markdown are the built and committed ones", pr)

    # A9
    pr = []
    zen = json.load(open(os.path.join(HERE, f"{KIT}.zenodo.json")))["metadata"]
    tmeta = json.load(open(os.path.join(ROOT, TEMPLATE_META)))["metadata"]
    if zen["title"] != S.TITLE or S.TITLE_MUST not in zen["title"]:
        pr.append("title not as fixed")
    if zen["creators"] != tmeta["creators"] or zen["license"] != tmeta["license"]:
        pr.append("creators or licence differ from DR4RES1.zenodo.json")
    if any("negative" in k.lower() for k in zen["keywords"]) or zen["keywords"] != S.KEYWORDS:
        pr.append("keywords not as fixed or include negative results")
    if zen["related_identifiers"] != S.RELATED:
        pr.append("related identifiers not as fixed")
    mdnums = set(x.group(0) for x in NUM.finditer(norm(mdp))) | set(re.findall(r"10\.5281/zenodo\.\d+", mdp))
    dtext = re.sub(r"<[^>]+>", " ", zen["description"])
    for d in re.findall(r"10\.5281/zenodo\.\d+", dtext):
        if d not in mdnums:
            pr.append(f"description DOI {d} not in the markdown")
    for x in NUM.finditer(re.sub(r"10\.5281/zenodo\.\d+", " ", dtext)):
        if x.group(0) not in mdnums:
            pr.append(f"description number {x.group(0)!r} not printed in the markdown")
    for r in zen["related_identifiers"]:
        if r["identifier"] not in mdp and r["identifier"] not in S.RELATED_EXTRA_OK:
            pr.append(f"related identifier {r['identifier']} not cited in the markdown")
    check("A9 Zenodo metadata as fixed", pr, f"title {zen['title']!r}")
    npass = sum(ok for _, ok in R)
    L.insert(0, f"{KIT} deposit-kit audit; source {S.MD}; kappa = 1/2 FITTED; footings never pooled")
    L.append(f"AUDIT: {'PASS' if npass == len(R) else 'FAIL'} ({npass} of {len(R)} checks pass)")
    return R, L


if __name__ == "__main__":
    R, L = audit()
    out = "\n".join(L) + "\n"
    print(out, end="")
    if "--no-write" not in sys.argv:
        open(os.path.join(HERE, f"{KIT}_audit.out"), "w").write(out.replace(ROOT + "/", ""))
    sys.exit(0 if all(ok for _, ok in R) else 1)
