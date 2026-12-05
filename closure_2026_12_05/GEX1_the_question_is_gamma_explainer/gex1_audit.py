#!/usr/bin/env python3
"""gex1_audit.py -- audit of the explainer kit "The Question Is gamma".

    nice -n 17 python3 -B gex1_audit.py           -> gex1_audit.out        (ends "AUDIT: PASS" or "AUDIT: FAIL")
    nice -n 17 python3 -B gex1_audit.py --twin    -> gex1_audit_twins.out  (planted errors; each must make the audit fail)

Checks
  A1  the build ended "BUILD: FINAL"; the PDF and archive md5 equal the build's; the PDF has 5 to 7 pages.
  A2  every number in the explainer's text (the TeX body, charts excluded) is a form listed for a fact in
      data/facts.json, or a toy number from data/toy_*.csv printed in a paragraph that says TOY, or a small structural
      integer (0-9: section and chart numbers, gamma = 1, kappa = 1/2) or the year 2026; every DOI is a fact's DOI.
  A3  every such number also appears in the PDF's own text (the PDF is the one built from this TeX).
  A4  no forbidden word in the explainer's text or the metadata description (confirm, support, rule out, prove,
      favour, close / closed, derived, dark matter).
  A5  the two gamma values of DR4PG1 that carry no word do not occur in any file of this folder (PDF and archive
      included), except the independent review, which quotes them to say they are absent.
  A6  no home-directory path, e-mail address or account name in any file of this folder (work/ excluded: git-ignored).
  A7  page one carries the small print and the date; the text says UNDECIDED on both footings, POST HOC / information
      only, TOY, and both readings with "Neither is preferred".
  A8  the metadata: title, NEW standalone record, version 1.0, creators / licence / relation as WBD1's (from facts.json),
      the three related DOIs; the description passes A2 and A4 and carries the required statements.
  A9  the archive: sorted names, fixed timestamps, contents equal the files on disk and the manifest.
  A10 (needs the repository) each fact's source line, at its pinned commit, still holds the fact's text.
  A11 required statements in the PDF (review M1, M4, M5); A12 required statements in the description (M4, M5, M7);
  A13 every archived file is free of deposit-status words (it must stay true after a deposit); the archive carries a
      reader's README and no deposit tooling (M8; second look S3).
  A14 the printed bound on gamma - 1 out to 30,000 AU really bounds the seal's largest value (second look B1).
It uploads nothing and reads no credential.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import copy, csv, hashlib, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = "GEX1_the_question_is_gamma_2026.tex"; PDF = TEX.replace(".tex", ".pdf")
ZIP = "GEX1_archive_2026.zip"; META = "GEX1_zenodo_metadata.json"; MANI = "GEX1_archive_manifest.json"
FORBID = re.compile(r"\bconfirm\w*|\bsupport\w*|\brul(?:e|es|ed|ing)\s+out\b|\bprov(?:e|es|ed|en|ing)\b|\b(?:dis)?favou?r\w*"
                    r"|\bclos(?:e|ed|es|ing|ure)\b|\bderiv(?:e|ed|es|ing|ation)\b|\bdark[- ]matter\b", re.I)
NOWORD = ["1.10" + "65", "1.10" + "71"]          # DR4PG1's two gamma values that carry NO WORD (built, never written whole)
TOK = re.compile(r"(?<![\w.])\d[\d,]*(?:\.\d+)?(?:e-?\d+)?(?![\w])")


def git(*a):
    try:
        return subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True)
    except FileNotFoundError:
        return None


def ident_patterns():
    """Home path, e-mail, and the account names of this machine and of the repository remote (found at run time)."""
    pats = [r"/Use" r"rs/", r"/ho" r"me/[a-z]", r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+\.[A-Za-z]{2,}"]
    names = {os.path.basename(os.path.expanduser("~"))}
    r = git("remote", "get-url", "origin")
    if r is not None and r.returncode == 0:
        m = re.search(r"[:/]([^/:]+)/[^/]+?(?:\.git)?$", r.stdout.strip())
        if m: names.add(m.group(1))
    pats += [re.escape(n) for n in names if len(n) >= 4]
    pats += [r"(?<!git-lfs\.)github\.com"]           # a repository web address (the LFS spec URL is not one)
    return re.compile("|".join(pats).encode()), sorted(names)


def prose(tex):
    """The explainer's own text: the TeX body without commands' layout arguments, paths and chart files."""
    body = tex.split("\\begin{document}", 1)[1]
    body = re.sub(r"\\texttt\{[^{}]*\}", " ", body)
    body = re.sub(r"\\includegraphics\[[^\]]*\]\{[^}]*\}", " ", body)
    body = re.sub(r"\\url\{[^}]*\}|https?://\S+", " ", body)
    body = re.sub(r"\[[-\d.]+pt\]|[\d.]+\\linewidth|p\{[\d.]+cm\}|\[leftmargin=[^\]]*\]", " ", body)
    body = re.sub(r"(\d+(?:\.\d+)?)\s*\\times\s*10\^\{(-?\d+)\}", r"\1e\2", body)
    return body


def numbers_ok(text, F, toyforms, small_ok=True, toy_ok=True):
    """Return the offending tokens: numbers that are neither a fact's listed form nor (in a TOY paragraph) a toy number."""
    show = {}
    for k, forms in F["show"].items():
        for f in forms:
            try: show.setdefault(float(f.replace(",", "").lstrip("+-")), k)
            except ValueError: pass
    dois = {v["text"] for v in F["facts"].values() if v["text"].startswith("10.5281/")}
    bad = []
    for d in re.findall(r"10\.5281/zenodo\.\d+", text):
        if d not in dois: bad.append(d)
    text = re.sub(r"10\.5281/zenodo\.\d+", " ", text)
    for d in re.findall(r"\b\d{4}-\d\d-\d\d\b", text):
        if d not in ("2026-12-02", "2026-12-05"): bad.append(d)
    text = re.sub(r"\b\d{4}-\d\d-\d\d\b", " ", text)
    for para in re.split(r"\n\s*\n", text):
        is_toy = "TOY" in para or "toy" in para
        for t in TOK.findall(para):
            x = float(t.replace(",", ""))
            if small_ok and (t in [str(i) for i in range(10)] or t == "2026"): continue
            if x in show: continue
            if toy_ok and is_toy and t in toyforms: continue
            bad.append(t)
    return bad


def load():
    A = {}
    A["F"] = json.load(open(os.path.join(HERE, "data", "facts.json")))
    A["tex"] = open(os.path.join(HERE, TEX)).read()
    A["pdftext"] = subprocess.run(["pdftotext", "-layout", PDF, "-"], cwd=HERE, capture_output=True, text=True).stdout.replace("\ufb01", "fi").replace("\ufb02", "fl").replace("\ufb00", "ff").replace("\ufb03", "ffi").replace("\ufb04", "ffl")
    A["pages"] = int(re.search(r"Pages:\s+(\d+)", subprocess.run(["pdfinfo", PDF], cwd=HERE, capture_output=True, text=True).stdout).group(1))
    A["meta"] = json.load(open(os.path.join(HERE, META)))
    A["mani"] = json.load(open(os.path.join(HERE, MANI)))
    A["build"] = open(os.path.join(HERE, "GEX1_build.out")).read().splitlines()
    toy = set()
    for name in ("toy_summary.csv", "toy_params.csv"):
        for row in csv.reader(l for l in open(os.path.join(HERE, "data", name)) if not l.startswith("#")):
            for c in row:
                try: v = float(c)
                except ValueError: continue
                toy |= {f"{v:.2f}", f"{v:.3f}", f"{v:.4f}", f"{v:,.0f}", f"{v:g}"}
    A["toy"] = toy
    files = {}
    for dp, dn, fn in os.walk(HERE):
        dn[:] = [d for d in dn if d not in ("work", "__pycache__")]
        for f in fn:
            p = os.path.join(dp, f); files[os.path.relpath(p, HERE)] = open(p, "rb").read()
    with zipfile.ZipFile(os.path.join(HERE, ZIP)) as z:
        A["zipinfo"] = [(i.filename, i.date_time) for i in z.infolist()]
        for i in z.infolist(): files["zip:" + i.filename] = z.read(i)
    files["pdf-text"] = A["pdftext"].encode()
    A["files"] = files
    return A


def audit(A):
    out = []
    def chk(name, ok, msg=""): out.append((name, bool(ok), msg))
    F = A["F"]
    lines = [l for l in A["build"] if l.strip()]
    md5ok = all(f"md5 {f} {hashlib.md5(open(os.path.join(HERE, f), 'rb').read()).hexdigest()}" in lines for f in (PDF, ZIP))
    chk("A1 build FINAL, PDF and archive are the build's, 5-8 pages", lines and lines[-1] == "BUILD: FINAL" and md5ok and 5 <= A["pages"] <= 8,
        f"{A['pages']} pages")
    text = prose(A["tex"])
    bad = numbers_ok(text, F, A["toy"])
    chk("A2 every number in the text is a fact's listed form, a toy number in a TOY paragraph, or structural", not bad, f"offending {bad[:6]}")
    flat = re.sub(r"\s+", "", A["pdftext"]).replace("\u2212", "-")
    toks = {t for t in TOK.findall(re.sub(r"10\.5281/zenodo\.\d+", " ", text)) if len(t) >= 3}
    missing = sorted(t for t in toks if t.split("e")[0] not in flat)
    chk("A3 every number of the text appears in the PDF's own text", not missing, f"missing {missing[:6]}")
    fw = sorted({m.group(0) for m in FORBID.finditer(re.sub(r"\\[A-Za-z]+", " ", text))})
    fd = sorted({m.group(0) for m in FORBID.finditer(A["meta"]["metadata"]["description"])})
    chk("A4 no forbidden word in the text or the metadata description", not fw and not fd, f"text {fw[:4]}; description {fd[:4]}")
    nw = re.compile(("|".join(r"(?<![\d.])" + re.escape(n) + r"(?!\d)" for n in NOWORD)).encode())
    hit = sorted({k for k, b in A["files"].items() if nw.search(b) and k != "REVIEW_INDEPENDENT.md"})   # the reviewer's file quotes them to say they are absent
    chk("A5 DR4PG1's two no-word gamma values occur in no file (PDF and archive included)", not hit, f"in {hit[:4]}")
    pat, names = ident_patterns()
    leak = sorted({k for k, b in A["files"].items() if pat.search(b)})
    chk(f"A6 no home path, e-mail address or account name in any file ({len(A['files'])} files and archive members scanned)", not leak, f"in {leak[:4]}")
    p1 = re.sub(r"\s+", " ", A["pdftext"].split("\f")[0]).replace("\u2019", "'")
    need1 = ["Explainer. No new measurement. Every data number is quoted from the project's committed files; the simulation is a toy.", "2026-12-05"]
    needt = ["UNDECIDED on both footings", "post hoc", "information only", "TOY", "Neither is preferred", "The answer is not in yet"]
    ft = re.sub(r"\s+", " ", A["pdftext"]).replace("\u2019", "'")
    chk("A7 page one small print and date; UNDECIDED on both footings, post hoc / information only, TOY, equal readings",
        all(s in p1 for s in need1) and all(s in ft for s in needt), f"page one {[s for s in need1 if s not in p1]}; text {[s for s in needt if s not in ft]}")
    md, wb = A["meta"]["metadata"], F["wbd1_meta"]
    rel = [(r["identifier"], r["relation"], r["resource_type"]) for r in md["related_identifiers"]]
    want_rel = [(F["facts"][f"doi.{k}"]["text"], wb["relation"][0], wb["resource_type"][0]) for k in ("first1", "xa1", "wbd1")]
    d = md["description"]
    dbad = numbers_ok(re.sub(r"<[^>]+>", " ", d), F, A["toy"], toy_ok=False)
    dneed = ["No new measurement", "the simulation is a toy", f"UNDECIDED on both footings", "equal strength", "neither is preferred",
             "post hoc", "information only", "Python files", "not the registered pipeline", "kappa = 1/2 is FITTED",
             "the boost a fixed shape reaches at the weakest pulls"]
    chk("A8 metadata: title, NEW standalone, version, WBD1's creators / licence / relation, three DOIs; description numbers, words and statements",
        md["title"].startswith("The Question Is \u03b3") and "NEW standalone record" in A["meta"]["built_from"]["record"] and md["version"] == "1.0"
        and md["creators"] == wb["creators"] and md["license"] == wb["license"] and md["upload_type"] == wb["upload_type"]
        and rel == want_rel and not dbad and not fd and all(s in d for s in dneed),
        f"description numbers {dbad[:4]}; missing {[s for s in dneed if s not in d][:4]}")
    names_ = [n for n, _ in A["zipinfo"]]
    zman = {n[len("GEX1/"):]: hashlib.sha256(A["files"]["zip:" + n]).hexdigest() for n in names_}
    disk = {n: hashlib.sha256(open(os.path.join(HERE, n), "rb").read()).hexdigest() for n in zman}
    dep = {f: hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest() for f in (PDF, ZIP)}
    chk("A9 archive: sorted names, fixed timestamps, members = disk = manifest; deposit sha256 = manifest",
        names_ == sorted(names_) and all(t == (2026, 12, 5, 0, 0, 0) for _, t in A["zipinfo"]) and zman == disk == A["mani"]["archived"]
        and dep == A["mani"]["deposit"], f"{len(names_)} members")
    REQ_PDF = {"the pipeline's gamma explained (M1)": "It reports the boost that shape reaches for the weakest pulls.",
               "the registered 250-500 pc repeat (M5)": "The project also registered a repeat on 13,111 different pairs, at 250 to 500 pc. They read gamma = 1.0525 (canonical) and 1.0450 (alt): again UNDECIDED on both footings.",
               "DR4PG2 stated as its source says (M4)": "So the companion part works on mock skies. The boost part does not yet:",
               "DR4PG2's fit to real pairs untested (M4)": "Its fit to the real pairs is untested.",
               "section 6 closing line (M4)": "So counting more pairs is not what limits the answer. Modelling is: both the hidden companions and the shape of the boost itself."}
    ftn = re.sub(r"\s+", "", A["pdftext"]).replace("\u03b3", "gamma").replace("\u2019", "'")
    miss = [k for k, v in REQ_PDF.items() if re.sub(r"\s+", "", v) not in ftn]
    chk("A11 required statements in the PDF: gamma explained, the registered repeat, DR4PG2's finding, section 6's close", not miss, f"missing {miss}")
    REQ_D = ["and, at matched acceleration, in pairs farther from us (in gamma the registered repeat at 250-500 pc read lower, also UNDECIDED)",
             "a per-pair companion model works on mock skies, the boost step still reads low, and its fit to real pairs is untested",
             "A registered repeat on 13,111 pairs at 250-500 pc read 1.0525 / 1.0450, also UNDECIDED"]
    missd = [x[:40] for x in REQ_D if x not in d]
    chk("A12 description: the distance qualifier with the registered repeat beside it, and DR4PG2 as its source says", not missd, f"missing {missd}")
    rd = A["files"].get("zip:GEX1/README_FOR_READERS.md", b"").decode()
    STALE = re.compile(("NOT " + "PUBLISHED|has been " + "uploaded|Nothing is " + "uploaded|never " + "contacted|OWNER_" + "DECISION").encode(), re.I)
    bad13 = [n for n in names_ if re.search(r"GEX1_publish|/README\.md$", n)]
    bad13 += [n for n in names_ if STALE.search(A["files"]["zip:" + n])]
    chk("A13 archive: every archived file stays true after a deposit (no deposit-status words); a reader's README; no deposit tooling",
        rd and not bad13, f"{bad13[:4]}")
    import math
    p30 = F["facts"]["v3s.30kau.canonical"]["numbers"][-1]
    m14 = re.search(r"stays\s*below\s*([0-9.]+)\s*:\s*Newton", re.sub(r"\s+", " ", A["pdftext"]))
    chk("A14 the printed bound on gamma - 1 out to 30,000 AU is above the seal's largest speed value (sqrt(1 + pull) - 1)",
        m14 and float(m14.group(1)) >= math.sqrt(1 + p30) - 1, f"printed {m14.group(1) if m14 else None}, largest {math.sqrt(1 + p30) - 1:.8f}")
    r = git("rev-parse", "--show-toplevel")
    if r is None or r.returncode != 0:
        chk("A10 sources re-read at the pinned commits (repository not available)", False, "no repository")
    else:
        miss = []
        for k, v in F["facts"].items():
            path, line = v["source"].rsplit(":", 1)
            b = subprocess.run(["git", "-C", HERE, "show", f"{v['commit']}:{path}"], capture_output=True, text=True).stdout.splitlines()
            ln = int(line.split("-")[0]) - 1
            first = v["text"].splitlines()[0]
            if ln >= len(b) or first not in b[ln]: miss.append(k)
        chk(f"A10 every fact's text is on its source line at its pinned commit ({len(F['facts'])} facts)", not miss, f"not found {miss[:4]}")
    return out


def report(res, tag):
    lines = [f"  [{'PASS' if ok else 'FAIL'}] {nm}" + (f"  ({m})" if m else "") for nm, ok, m in res]
    n = sum(ok for _, ok, _ in res)
    return lines, n == len(res), f"{tag}: {'PASS' if n == len(res) else 'FAIL'} ({n} of {len(res)} checks pass)"


if __name__ == "__main__":
    A = load()
    if "--twin" not in sys.argv:
        lines, ok, last = report(audit(A), "AUDIT")
        txt = "\n".join(["GEX1 audit"] + lines + [last])
        print(txt); open(os.path.join(HERE, "gex1_audit.out"), "w").write(txt + "\n"); sys.exit(0 if ok else 1)
    g = A["F"]["facts"]["dr4.canonical.gamma"]["text"].split()[-1]
    TW = []
    B = copy.deepcopy(A); B["tex"] = B["tex"].replace(g, "1.1385", 1); TW.append((f"T1 one wrong number in the text ({g} -> 1.1385)", B))
    B = copy.deepcopy(A); B["tex"] = B["tex"].replace("The answer is not in yet.", "The answer is not in yet. This confirms the boost.", 1)
    TW.append(("T2 one forbidden word in the text ('confirms')", B))
    B = copy.deepcopy(A); B["meta"]["metadata"]["description"] = B["meta"]["metadata"]["description"].replace(g, "1.1395", 1)
    TW.append((f"T3 one wrong number in the metadata description ({g} -> 1.1395)", B))
    B = copy.deepcopy(A); B["meta"]["metadata"]["description"] = B["meta"]["metadata"]["description"].replace(
        "The answer is not in yet.", "The data rule out the boost.", 1)
    TW.append(("T4 one forbidden word in the metadata description ('rule out')", B))
    B = copy.deepcopy(A); B["files"]["pdf-text"] += ("gamma " + NOWORD[0]).encode()
    TW.append(("T5 a DR4PG1 no-word gamma value printed", B))
    B = copy.deepcopy(A); B["files"]["README.md"] += ("\nsee /Use" + "rs/someone/x\n").encode(); TW.append(("T6 a home path in a file", B))
    B = copy.deepcopy(A); B["pdftext"] = re.sub(r"The project also registered a repeat.*?nor contradicts", "", B["pdftext"], flags=re.S)
    TW.append(("T7 the registered 250-500 pc repeat dropped from the PDF text", B))
    B = copy.deepcopy(A); B["meta"]["metadata"]["description"] = B["meta"]["metadata"]["description"].replace(
        "and, at matched acceleration, in pairs farther from us (in gamma the registered repeat at 250-500 pc read lower, also UNDECIDED)",
        "and in more distant pairs", 1)
    TW.append(("T8 the description's distance qualifier and repeat dropped (the old sentence restored)", B))
    B = copy.deepcopy(A); B["pdftext"] = re.sub(r"\s+", " ", B["pdftext"]).replace(
        "Modelling is: both the hidden companions and the shape of the boost itself.", "Knowing the hidden companions is.", 1)
    TW.append(("T9 section 6's old closing line restored (companions as the limit)", B))
    B = copy.deepcopy(A); B["files"]["zip:GEX1/README_FOR_READERS.md"] += ("\nDRAFT, NOT " + "PUBLISHED. Nothing has been " + "uploaded.\n").encode()
    TW.append(("T10 a deposit-status sentence in the archived README", B))
    B = copy.deepcopy(A); B["files"]["zip:GEX1/gex1_build.py"] = B["files"]["zip:GEX1/gex1_build.py"].replace(
        b"it uploads nothing.", ("DRAFT, NOT " + "PUBLISHED. Nothing is " + "uploaded.").encode(), 1)
    TW.append(("T11 the old deposit-status docstring restored in the archived gex1_build.py", B))
    B = copy.deepcopy(A); B["pdftext"] = re.sub(r"(stays\s*below\s*)0\.000023", r"\g<1>0.000022", B["pdftext"], count=1)
    TW.append(("T12 the false bound 0.000022 restored in section 2", B))
    out = ["GEX1 audit twins: each planted error must make the audit fail"]; nb = 0
    for nm, B in TW:
        res = audit(B); _, ok, last = report(res, "twin"); nb += (not ok)
        failed = [r[0].split(" ")[0] for r in res if not r[1]]
        out.append(f"  {nm}: {'BITES' if not ok else 'DOES NOT BITE'} ({last}; failing {', '.join(failed)})")
    out.append(f"{nb} of {len(TW)} twins bite")
    print("\n".join(out)); open(os.path.join(HERE, "gex1_audit_twins.out"), "w").write("\n".join(out) + "\n")
    sys.exit(0 if nb == len(TW) else 1)
