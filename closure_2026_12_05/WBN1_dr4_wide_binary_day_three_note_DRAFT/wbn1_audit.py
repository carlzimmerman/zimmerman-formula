#!/usr/bin/env python3
"""wbn1_audit.py -- audit of the WBN1 results note kit.

    nice -n 17 python3 -B wbn1_audit.py          -> wbn1_audit.out        (ends "AUDIT: PASS" or "AUDIT: FAIL")
    nice -n 17 python3 -B wbn1_audit.py --twin   -> wbn1_audit_twins.out  (planted errors; each must make the audit fail)

Checks
  A1  the build ended "BUILD: FINAL"; the PDF's and archive's md5 equal the build's; the PDF has 8 to 10 pages.
  A2  every number in the note's text is a generated macro whose form facts.json lists for its fact (the macro file is
      parsed); the text holds no other number (only 0-9, the year 2026 and the two dates); every DOI is a fact's DOI.
  A3  every macro used in the text has its value in the PDF's own text.
  A4  no forbidden word (confirm, support, rule out, prove, closes / closed, favour, in favour of, breakthrough,
      discovery, dark matter, cold dark energy) in the note's text, the PDF text, the reader's README or the description.
  A5  required statements: UNDECIDED on both footings in the abstract and in the last section; every numbered section
      header carries a status (REGISTERED, POST HOC (information only), PRE-REGISTERED (no data read)); both readings in
      every numbered section; the D4 statement; NOT REPRODUCED; no per-pair gamma; 5 sigma out of reach; UNVERIFIED;
      noticed after the data were seen; the theory named in one sentence at most; kappa and 5.41 only as FITTED.
  A6  no home-directory path, e-mail address, account name or repository address in any file of this folder (work/
      excluded: git-ignored), in any archive member or in the PDF text.
  A7  the metadata: title elements, NEW standalone record, version 1.0, creators / upload type / publication type /
      licence and relation type as GEX1's (from facts.json), exactly the four related DOIs; the description's numbers are
      fact forms, its words pass A4, and it carries the required statements. The description is printed in full.
  A8  the archive: sorted names, fixed timestamps, members = disk = manifest; deposit sha256 = manifest; each verbatim
      pre-registration file's git blob hash (of the archived bytes) equals the blob at the pinned commit.
  A9  the archive carries the reader's README, no deposit tooling, no kit README, no file of another lane, and no
      deposit-status words in the files written for it (the verbatim pre-registration files are exempt: they are copies).
  A10 (needs the repository) each fact's text is on its source line at the pinned commit; each quoted commit is an
      ancestor of the pin with the quoted hash and time.
It uploads nothing and reads no credential.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import copy, hashlib, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = "WBN1_dr4_wide_binaries_day_three_2026.tex"; PDF = TEX.replace(".tex", ".pdf"); MAC = "WBN1_facts_macros.tex"
ZIP = "WBN1_archive_2026.zip"; META = "WBN1_zenodo_metadata.json"; MANI = "WBN1_archive_manifest.json"
FORBID = re.compile(r"\bconfirm\w*|\bsupport\w*|\brul(?:e|es|ed|ing)\s+out\b|\bprov(?:e|es|ed|en|ing)\b|\bfavou?r\w*"
                    r"|\bcloses\b|\bclosed\b|\bclosing\b|\bclosure\b|\bbreakthrough\w*|\bdiscover\w*|\bdark[- ]matter\b"
                    r"|\bcold dark energy\b", re.I)
TOK = re.compile(r"(?<![\w.\\])\d(?:[\d,]*\d)?(?:\.\d+)?(?:e-?\d+)?(?![\w])")
MACRO = re.compile(r"\\Q[a-p]{8}\{\}")
STATUS = ("[REGISTERED]", "[POST HOC (information only)]", "[PRE-REGISTERED (no data read)]", "[REGISTERED label unchanged: UNDECIDED]")
DOIS4 = ("10.5281/zenodo.24863666", "10.5281/zenodo.24808043", "10.5281/zenodo.24798824", "10.5281/zenodo.24848142")


def git(*a):
    try: return subprocess.run(["git", "-C", HERE, *a], capture_output=True, text=True)
    except FileNotFoundError: return None


def ident_patterns():
    pats = [r"/Use" r"rs/", r"/ho" r"me/[a-z]", r"[A-Za-z0-9._%+-]+@[A-Za-z0-9-]+\.[A-Za-z]{2,}"]
    names = {os.path.basename(os.path.expanduser("~"))}
    r = git("remote", "get-url", "origin")
    if r is not None and r.returncode == 0:
        m = re.search(r"[:/]([^/:]+)/[^/]+?(?:\.git)?$", r.stdout.strip())
        if m: names.add(m.group(1))
    pats += [re.escape(n) for n in names if len(n) >= 4]
    pats += [r"(?<!git-lfs\.)github\.com", r"particle" r"_path"]   # a repository web address (the LFS spec URL is not one)
    return re.compile("|".join(pats).encode(), re.I)


def body(tex):
    return tex.split("\\begin{document}", 1)[1]


def prose(tex):
    """The note's own text without macros, layout arguments, file names, URLs and DOIs."""
    b = body(tex)
    b = MACRO.sub(" ", b)
    b = re.sub(r"\\texttt\{[^{}]*\}", " ", b)
    b = re.sub(r"\\includegraphics\[[^\]]*\]\{[^}]*\}", " ", b)
    b = re.sub(r"\\url\{[^}]*\}|https?://\S+", " ", b)
    b = re.sub(r"\\log_\{10\}", " log ", b)
    b = re.sub(r"cc-by-4\.0|Attribution 4\.0", " licence ", b)     # the licence's name
    b = re.sub(r"\[[-\d.]+pt\]|[\d.]+\\linewidth|\[leftmargin=[^\]]*\]|itemsep=\d+pt|\{\d+(?:\.\d+)?(?:pt|in|cm|em)\}", " ", b)
    return b


def raw_numbers(text):
    bad = []
    text = re.sub(r"10\.5281/zenodo\.\d+", " ", text)
    for d in re.findall(r"\b\d{4}-\d\d-\d\d\b", text):
        if d not in ("2026-12-02", "2026-12-05"): bad.append(("date", d))
    text = re.sub(r"\b\d{4}-\d\d-\d\d\b", " ", text)
    for t in TOK.findall(text):
        if t in [str(i) for i in range(10)] or t == "2026": continue
        bad.append(("number", t))
    return bad


def load():
    A = {}
    A["F"] = json.load(open(os.path.join(HERE, "data", "facts.json")))
    A["tex"] = open(os.path.join(HERE, TEX)).read()
    A["mac"] = open(os.path.join(HERE, MAC)).read()
    t = subprocess.run(["pdftotext", "-layout", PDF, "-"], cwd=HERE, capture_output=True, text=True).stdout
    for a, b in (("\ufb01", "fi"), ("\ufb02", "fl"), ("\ufb00", "ff"), ("\ufb03", "ffi"), ("\ufb04", "ffl"), ("\u2212", "-"), ("\u2019", "'")):
        t = t.replace(a, b)
    A["pdftext"] = t
    A["pages"] = int(re.search(r"Pages:\s+(\d+)", subprocess.run(["pdfinfo", PDF], cwd=HERE, capture_output=True, text=True).stdout).group(1))
    A["meta"] = json.load(open(os.path.join(HERE, META)))
    A["mani"] = json.load(open(os.path.join(HERE, MANI)))
    A["build"] = open(os.path.join(HERE, "WBN1_build.out")).read().splitlines()
    files = {}
    for dp, dn, fn in os.walk(HERE):
        dn[:] = [d for d in dn if d not in ("work", "__pycache__")]
        for f in fn:
            p = os.path.join(dp, f); files[os.path.relpath(p, HERE)] = open(p, "rb").read()
    with zipfile.ZipFile(os.path.join(HERE, ZIP)) as z:
        A["zipinfo"] = [(i.filename, i.date_time) for i in z.infolist()]
        for i in z.infolist(): files["zip:" + i.filename] = z.read(i)
    files["pdf-text"] = t.encode()
    A["files"] = files
    return A


def audit(A):
    out = []
    def chk(name, ok, msg=""): out.append((name, bool(ok), msg))
    F = A["F"]; show = F["show"]
    lines = [l for l in A["build"] if l.strip()]
    md5ok = all(f"md5 {f} {hashlib.md5(open(os.path.join(HERE, f), 'rb').read()).hexdigest()}" in lines for f in (PDF, ZIP))
    chk("A1 build FINAL, the PDF and archive are the build's, 8-10 pages", lines and lines[-1] == "BUILD: FINAL" and md5ok
        and 8 <= A["pages"] <= 10, f"{A['pages']} pages")
    # A2: the macro file and the text
    defs = {}
    badm = []
    for m in re.finditer(r"^\\newcommand\{(\\Q[a-p]{8})\}\{([^}]*)\} % (\S+) <- ", A["mac"], re.M):
        name, form, key = m.groups(); defs[name] = (key, form)
        if form not in show.get(key, []): badm.append(f"{key}={form}")
    used = set(re.findall(r"\\Q[a-p]{8}", body(A["tex"])))
    undefined = sorted(used - set(defs))
    raw = raw_numbers(prose(A["tex"]))
    dois = {v["text"] for v in F["facts"].values() if v["text"].startswith("10.5281/")}
    baddoi = sorted(set(re.findall(r"10\.5281/zenodo\.\d+", A["tex"])) - dois)
    chk(f"A2 every number in the text is a generated macro of a listed fact form ({len(used)} macros); no other number; DOIs are facts'",
        not badm and not undefined and not raw and not baddoi, f"bad forms {badm[:4]}; undefined {undefined[:3]}; raw {raw[:6]}; dois {baddoi}")
    flat = re.sub(r"\s+", "", A["pdftext"])
    missing = sorted({defs[n][1] for n in used if n in defs and re.sub(r"\s+", "", defs[n][1]) not in flat})
    chk("A3 every macro value used in the text appears in the PDF's own text", not missing, f"missing {missing[:6]}")
    txt = re.sub(r"\\[A-Za-z]+", " ", prose(A["tex"]))
    rd = A["files"].get("README_FOR_READERS.md", b"").decode()
    d = A["meta"]["metadata"]["description"]
    fw = {nm: sorted({m.group(0) for m in FORBID.finditer(x)}) for nm, x in
          (("text", txt), ("pdf", A["pdftext"]), ("reader README", rd), ("description", d))}
    chk("A4 no forbidden word in the text, the PDF, the reader's README or the description", not any(fw.values()),
        "; ".join(f"{k} {v[:3]}" for k, v in fw.items() if v))
    # A5: required statements
    B = body(A["tex"])
    secs = re.split(r"\\section\*\{", B)
    numbered = [s for s in secs if re.match(r"\d\\quad", s)]
    heads = [s.split("\n", 1)[0] for s in numbered]
    nostatus = [h[:40] for h in heads if not any(t in h for t in STATUS)]
    abstract = B.split("\\begin{abstract}", 1)[1].split("\\end{abstract}", 1)[0] if "\\begin{abstract}" in B else ""
    last = numbered[-1] if numbered else ""
    noreadings = [s.split("\\quad", 1)[0] for s in numbered if not re.search(r"[Tt]wo\s+readings", s)]
    fl = re.sub(r"\s+", " ", A["pdftext"])
    need = {"D4 statement": "D4 loosened this control after mock numbers were seen and before any epoch-RV value existed",
            "NOT REPRODUCED": "NOT REPRODUCED", "no per-pair gamma": "No per-pair",
            "5 sigma out of reach": "is out of reach", "UNVERIFIED inputs": "UNVERIFIED",
            "noticed after the data": "was noticed after the data were seen",
            "the lane's own limits quoted": "It cannot say what the true population is."}
    miss5 = [k for k, v in need.items() if v not in fl]
    theory = [s for s in re.split(r"(?<=[.!?])\s+", re.sub(r"\s+", " ", prose(A["tex"]))) if re.search(r"acceleration law|theory", s)]
    kap = [m.group(0) for m in re.finditer(r"\$\\kappa = 1/2\$[^.]*", B) if "FITTED" not in m.group(0)]
    ok5 = ("UNDECIDED on both footings" in abstract and "UNDECIDED on both footings" in last and len(numbered) == 8 and not nostatus
           and not noreadings and not miss5 and len(theory) <= 1 and not kap)
    chk("A5 UNDECIDED on both footings in abstract and last section; status in every header; both readings in every section; "
        "required statements; theory in at most one sentence; kappa FITTED", ok5,
        f"sections {len(numbered)}; no status {nostatus}; no readings {noreadings}; missing {miss5}; theory sentences {len(theory)}; kappa {kap[:2]}")
    pat = ident_patterns()
    leak = sorted({k for k, b in A["files"].items() if k != ZIP and pat.search(b)})   # the archive's members are scanned one by one
    chk(f"A6 no home path, e-mail address, account name or repository address ({len(A['files'])} files, archive members and the PDF text)",
        not leak, f"in {leak[:4]}")
    md, gm = A["meta"]["metadata"], F["gex1_meta"]
    title_need = ["Gaia DR4 wide binaries", "day three", "injection audit", "companion fingerprints", "missing-RUWE population",
                  "pre-registered epoch-RV veto"]
    rel = md["related_identifiers"]
    dtext = re.sub(r"<[^>]+>", " ", d)
    allforms = {f for fs in show.values() for f in fs}
    dbad = [t for t in TOK.findall(re.sub(r"10\.5281/zenodo\.\d+", " ", dtext)) if t not in allforms and t not in [str(i) for i in range(10)]]
    dneed = ["UNDECIDED on both footings", "nothing in this note changes it", "information only", "equal strength",
             "No new registered measurement", "no per-pair gamma exists", "out of reach", "provisional", "NOT REPRODUCED",
             "noticed after the data were seen", "before any epoch radial velocity was read", "kappa = 1/2 and 5.41 are FITTED"]
    ok7 = (all(s in md["title"] for s in title_need) and "NEW standalone record" in A["meta"]["built_from"]["record"]
           and md["version"] == "1.0" and md["creators"] == gm["creators"] and md["license"] == gm["license"]
           and md["upload_type"] == gm["upload_type"] and md["publication_type"] == gm["publication_type"]
           and sorted(r["identifier"] for r in rel) == sorted(DOIS4) and all(r["relation"] == gm["relation"][0] and
           r["resource_type"] == gm["resource_type"][0] for r in rel) and not dbad and not fw["description"]
           and all(s in d for s in dneed))
    chk("A7 metadata: title, NEW standalone, 1.0, GEX1's creators / types / licence / relation, the four DOIs; description numbers, words, statements",
        ok7, f"description numbers {dbad[:4]}; missing {[s for s in dneed if s not in d][:4]}")
    names_ = [n for n, _ in A["zipinfo"]]
    zman = {n[len("WBN1/"):]: hashlib.sha256(A["files"]["zip:" + n]).hexdigest() for n in names_}
    disk = {n: hashlib.sha256(open(os.path.join(HERE, n), "rb").read()).hexdigest() for n in zman}
    dep = {f: hashlib.sha256(open(os.path.join(HERE, f), "rb").read()).hexdigest() for f in (PDF, ZIP)}
    pv = A["mani"].get("prereg_verbatim", {})
    def blobhash(b): return hashlib.sha1(b"blob %d\0" % len(b) + b).hexdigest()
    badpre = [n for n, v in pv.items() if blobhash(A["files"].get("zip:WBN1/" + n, b"")) != v["git_blob"]]
    r = git("rev-parse", "--show-toplevel")
    if r is not None and r.returncode == 0:
        badpre += [n for n, v in pv.items() if git("rev-parse", f"{F['pin']}:{v['path']}").stdout.strip() != v["git_blob"]]
    chk(f"A8 archive: sorted, fixed timestamps, members = disk = manifest; deposit sha256 = manifest; {len(pv)} verbatim pre-registration blobs = the pin's",
        names_ == sorted(names_) and all(t == (2026, 12, 5, 0, 0, 0) for _, t in A["zipinfo"]) and zman == disk == A["mani"]["archived"]
        and dep == A["mani"]["deposit"] and len(pv) == 6 and not badpre, f"{len(names_)} members; prereg mismatch {badpre}")
    STALE = re.compile(("NOT " + "PUBLISHED|has been " + "uploaded|Nothing is " + "uploaded|not yet " + "published|\\bDR" + "AFT\\b").encode())
    bad9 = [n for n in names_ if re.search(r"publish|/README\.md$|particle" r"_path", n, re.I)]
    bad9 += [n for n in names_ if not n.startswith("WBN1/prereg/") and STALE.search(A["files"]["zip:" + n])]
    chk("A9 archive: a reader's README; no deposit tooling, kit README or other lane's file; no deposit-status words outside the verbatim copies",
        "WBN1/README_FOR_READERS.md" in names_ and not bad9, f"{bad9[:4]}")
    if r is None or r.returncode != 0:
        chk("A10 sources re-read at the pinned commit (repository not available)", False, "no repository")
    else:
        miss = []
        for k, v in F["facts"].items():
            path, line = v["source"].rsplit(":", 1)
            b = subprocess.run(["git", "-C", HERE, "show", f"{F['pin']}:{path}"], capture_output=True, text=True).stdout.splitlines()
            ln = int(line.split("-")[0]) - 1
            if ln >= len(b) or v["text"].splitlines()[0] not in b[ln]: miss.append(k)
        for k, gv in F["git"].items():
            full = git("rev-parse", gv["commit"] + "^{commit}").stdout.strip()
            if not full or git("merge-base", "--is-ancestor", full, F["pin"]).returncode != 0 or \
               git("show", "-s", "--format=%cI", full).stdout.strip() != gv["time"]: miss.append(k)
        chk(f"A10 every fact's text is on its source line at the pin ({len(F['facts'])} facts); {len(F['git'])} quoted commits are the pin's ancestors with their times",
            not miss, f"not found {miss[:4]}")
    return out


def report(res, tag):
    lines = [f"  [{'PASS' if ok else 'FAIL'}] {nm}" + (f"  ({m})" if m and not ok else "") for nm, ok, m in res]
    n = sum(ok for _, ok, _ in res)
    return lines, n == len(res), f"{tag}: {'PASS' if n == len(res) else 'FAIL'} ({n} of {len(res)} checks pass)"


if __name__ == "__main__":
    A = load()
    if "--twin" not in sys.argv:
        lines, ok, last = report(audit(A), "AUDIT")
        d = A["meta"]["metadata"]["description"]
        txt = "\n".join(["WBN1 audit (pinned commit " + A["F"]["pin_short"] + ")"] + lines +
                        ["", "The Zenodo description, in full:", d, "", last])
        print(txt); open(os.path.join(HERE, "wbn1_audit.out"), "w").write(txt + "\n"); sys.exit(0 if ok else 1)
    TW = []
    def twin(name, fn):
        B = copy.deepcopy(A); fn(B); TW.append((name, B))
    twin("T1 a wrong number typed into the text (1.1385 beside the registered reading)",
         lambda B: B.__setitem__("tex", B["tex"].replace("\\section*{1\\quad", "The reading was 1.1385. \\section*{1\\quad", 1)))
    def t2(B):
        m = re.search(r"(\\newcommand\{\\Q[a-p]{8}\}\{)1\.1375(\} % dr4\.canonical\.gamma)", B["mac"])
        B["mac"] = B["mac"][:m.start()] + m.group(1) + "1.1385" + m.group(2) + B["mac"][m.end():]
    twin("T2 a wrong value in a generated macro (1.1375 -> 1.1385)", t2)
    twin("T3 a forbidden word in the text ('confirms')",
         lambda B: B.__setitem__("tex", B["tex"].replace("Neither reading reproduces every statistic.", "This confirms a boost.", 1)))
    twin("T4 a wrong number in the description (1.1375 -> 1.1395)",
         lambda B: B["meta"]["metadata"].__setitem__("description", B["meta"]["metadata"]["description"].replace("1.1375", "1.1395", 1)))
    twin("T5 a forbidden word in the description ('rules out')",
         lambda B: B["meta"]["metadata"].__setitem__("description", B["meta"]["metadata"]["description"].replace(
             "and nothing in this note changes it.", "and the audit rules out companions.", 1)))
    twin("T6 a home path in a file", lambda B: B["files"].__setitem__("README.md", B["files"].get("README.md", b"") + ("\n/Use" + "rs/someone/x\n").encode()))
    def t7(B):
        i = B["tex"].rfind("\\section*{8\\quad")
        B["tex"] = B["tex"][:i] + B["tex"][i:].replace("UNDECIDED on both footings", "undecided", 1)
    twin("T7 'UNDECIDED on both footings' dropped from the last section", t7)
    twin("T8 a section header's status removed", lambda B: B.__setitem__("tex", B["tex"].replace(" [POST HOC (information only)]}", "}", 1)))
    def t9(B):
        k = "zip:WBN1/prereg/FROZEN_CRITERIA.md"; B["files"][k] = B["files"][k].replace(b"N_MIN = 5", b"N_MIN = 4", 1)
    twin("T9 one byte of a verbatim pre-registration file changed in the archive", t9)
    twin("T10 a deposit-status sentence in the archived reader's README",
         lambda B: B["files"].__setitem__("zip:WBN1/README_FOR_READERS.md", B["files"]["zip:WBN1/README_FOR_READERS.md"] + ("\nDR" + "AFT, NOT " + "PUBLISHED.\n").encode()))
    def t11(B):
        B["F"]["facts"]["tia.pdr4"]["text"] = B["F"]["facts"]["tia.pdr4"]["text"].replace("1.027 (0.046)", "1.017 (0.046)")
    twin("T11 a fact's source text altered in facts.json (DR4TIA1 P-DR4 mean)", t11)
    twin("T12 the D4 statement dropped from the PDF text", lambda B: B.__setitem__("pdftext", re.sub(r"D4\s+loosened\s+this", "D4 changed this", B["pdftext"])))
    out = ["WBN1 audit twins: each planted error must make the audit fail"]; nb = 0
    for nm, B in TW:
        res = audit(B); _, ok, last = report(res, "twin"); nb += (not ok)
        failed = [r_[0].split(" ")[0] for r_ in res if not r_[1]]
        out.append(f"  {nm}: {'BITES' if not ok else 'DOES NOT BITE'} ({last}; failing {', '.join(failed)})")
    out.append(f"{nb} of {len(TW)} twins bite")
    print("\n".join(out)); open(os.path.join(HERE, "wbn1_audit_twins.out"), "w").write("\n".join(out) + "\n")
    sys.exit(0 if nb == len(TW) else 1)
