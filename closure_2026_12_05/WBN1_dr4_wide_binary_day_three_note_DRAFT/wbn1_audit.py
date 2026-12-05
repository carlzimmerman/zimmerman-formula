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
      noticed after the data were seen; the theory in two sentences at most (its origin of the templates, and what the
      adopted form predicts, review S10); kappa and 5.41 only as FITTED.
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
  A11 (review M1) the title's day count equals the days from the release date (facts: the outcome map's "DR4 2026-12-02")
      to the note's date, in the record's usage (DR4LIT4 "day three" scanned on 2026-12-04, so the release day is day one).
  A12 (review M2) every (earlier, later) pair of the stated order of events is an ancestry at the pin; every owner decision
      file at the pin that names the epoch-RV fetch is named in the PDF by the commit that added it; the approval-first
      sentence is present; if any quoted commit's recorded date is earlier than its parent's, the note says replayed commits
      keep their originals' dates.
  A13 (review M3, S5) each sentence that prints a number measured on the project's extracts says "extract"; none begins
      "In DR4"; the note gives DR4's data-model cause ("any module other than AGIS", all_source_astrometry) and not the old
      extract-artefact cause.
  A14 (review S7) every DOI printed in the PDF is among the metadata's related identifiers.
  A15 (DR4TIA2 revision) the abstract and the description both say the injection audit's detector model was later found not
      to fit DR4's pair-velocity-free observables.
  A17 (second look W1) DR4TIA2's counts are recomputed here from its own check output (tia2v_checks.json: the names list,
      |z| > 3 in the held-out and twin arrays) and its parameter table, and must equal the computed facts; the note prints
      them, and the lane's misprinted 25 / 18 / 29 only in the erratum sentence.
  A16 (DR4TIA2 revision) a fitted parameter of DR4TIA2 is printed only in a sentence that calls it a misfitting model's
      preferences; no parameter table (posterior mean, muP, sdP, lgain, lDN, eps_ipd) is printed.
It uploads nothing and reads no credential.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import copy, hashlib, json, os, re, subprocess, sys, zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
TEX = "WBN1_dr4_wide_binaries_three_days_after_release_2026.tex"; PDF = TEX.replace(".tex", ".pdf"); MAC = "WBN1_facts_macros.tex"
ZIP = "WBN1_archive_2026.zip"; META = "WBN1_zenodo_metadata.json"; MANI = "WBN1_archive_manifest.json"
FORBID = re.compile(r"\bconfirm\w*|\bsupport\w*|\brul(?:e|es|ed|ing)\s+out\b|\bprov(?:e|es|ed|en|ing)\b|\bfavou?r\w*"
                    r"|\bcloses\b|\bclosed\b|\bclosing\b|\bclosure\b|\bbreakthrough\w*|\bdiscover\w*|\bdark[- ]matter\b"
                    r"|\bcold dark energy\b", re.I)
TOK = re.compile(r"(?<![\w.\\])\d(?:[\d,]*\d)?(?:\.\d+)?(?:e-?\d+)?(?![\w])")
MACRO = re.compile(r"\\Q[a-p]{8}\{\}")
STATUS = ("[REGISTERED]", "[POST HOC (information only)]", "[PRE-REGISTERED (no epoch-RV value read)]", "[REGISTERED label unchanged: UNDECIDED]")
DOIS4 = ("10.5281/zenodo.24863666", "10.5281/zenodo.24808043", "10.5281/zenodo.24798824", "10.5281/zenodo.24848142",
         "10.5281/zenodo.24763220")
WORDS = {1: "one", 2: "two", 3: "three", 4: "four", 5: "five"}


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
    chk("A1 build FINAL, the PDF and archive are the build's, 8-11 pages", lines and lines[-1] == "BUILD: FINAL" and md5ok
        and 8 <= A["pages"] <= 11, f"{A['pages']} pages")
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
    theory = [s for s in re.split(r"(?<=[.!?])\s+", re.sub(r"\s+", " ", prose(A["tex"]))) if re.search(r"acceleration law|theory|adopted form|form B", s)]
    kap = [m.group(0) for m in re.finditer(r"\$\\kappa = 1/2\$[^.]*", B) if "FITTED" not in m.group(0)]
    ok5 = ("UNDECIDED on both footings" in abstract and "UNDECIDED on both footings" in last and len(numbered) == 9 and not nostatus
           and not noreadings and not miss5 and len(theory) <= 2 and not kap)
    chk("A5 UNDECIDED on both footings in abstract and last section; status in every header; both readings in every section; "
        "required statements; theory in at most two sentences; kappa FITTED", ok5,
        f"sections {len(numbered)}; no status {nostatus}; no readings {noreadings}; missing {miss5}; theory sentences {len(theory)}; kappa {kap[:2]}")
    pat = ident_patterns()
    leak = sorted({k for k, b in A["files"].items() if k != ZIP and pat.search(b)})   # the archive's members are scanned one by one
    chk("A6 no home path, e-mail address, account name or repository address in any kit file, archive member or the PDF text",
        not leak, f"in {leak[:4]} ({len(A['files'])} scanned)")
    md, gm = A["meta"]["metadata"], F["gex1_meta"]
    title_need = ["Gaia DR4 wide binaries", "three days after release", "injection audit", "a companion fit without pair velocities",
                  "companion fingerprints",
                  "what a missing RUWE means", "pre-registered epoch-RV veto"]
    rel = md["related_identifiers"]
    dtext = re.sub(r"<[^>]+>", " ", d)
    allforms = {f for fs in show.values() for f in fs}
    dbad = [t for t in TOK.findall(re.sub(r"10\.5281/zenodo\.\d+", " ", dtext)) if t not in allforms and t not in [str(i) for i in range(10)]]
    dneed = ["UNDECIDED on both footings", "nothing in this note changes it", "information only", "equal strength",
             "No new registered measurement", "no per-pair gamma exists", "out of reach", "provisional", "NOT REPRODUCED",
             "noticed after the data were seen", "before any epoch radial velocity was fetched or read",
             "approval to fetch preceded the criteria", "kappa = 1/2 and 5.41 are FITTED", "data model prescribes",
             "all_source_astrometry", "no power against the high companion corner", "not a new property of DR4"]
    ok7 = (all(s in md["title"] for s in title_need) and "NEW standalone record" in A["meta"]["built_from"]["record"]
           and md["version"] == "1.0" and md["creators"] == gm["creators"] and md["license"] == gm["license"]
           and md["upload_type"] == gm["upload_type"] and md["publication_type"] == gm["publication_type"]
           and sorted(r["identifier"] for r in rel) == sorted(DOIS4) and all(r["relation"] == gm["relation"][0] and
           r["resource_type"] == gm["resource_type"][0] for r in rel) and not dbad and not fw["description"]
           and all(s in d for s in dneed))
    chk("A7 metadata: title, NEW standalone, 1.0, GEX1's creators / types / licence / relation, the five DOIs; description numbers, words, statements",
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
    # A11: the day count in the title
    import datetime
    rel = datetime.date.fromisoformat(F["facts"]["rel.date"]["text"].split()[-1])
    note = datetime.date.fromisoformat(re.search(r"Date (\d{4}-\d\d-\d\d)", A["tex"]).group(1))
    lit = F["facts"]["lit4.day3"]["text"]; lit_day = datetime.date.fromisoformat(F["facts"]["lit4.time"]["text"].split()[-1])
    usage_ok = "day three" in lit and (lit_day - rel).days + 1 == 3            # the record counts the release day as day one
    ndays = (note - rel).days
    want = f"{WORDS.get(ndays, str(ndays))} days after release"
    tt = re.search(r"\\Large\\bfseries ([^}]*)\}", A["tex"]).group(1)
    chk(f"A11 the title's day count matches the release date ({rel}) and the note's date ({note}): '{want}'",
        usage_ok and want in tt and want in A["meta"]["metadata"]["title"] and not re.search(r"\bday (?:one|two|three|four|five)\b", tt + A["meta"]["metadata"]["title"]),
        f"title {tt!r}")
    # A12: order of events, the sweep of owner decisions on the epoch-RV fetch, replayed dates
    bad12 = []
    if r is not None and r.returncode == 0:
        for a_, b_ in F["order"]:
            if git("merge-base", "--is-ancestor", F["git"][a_]["commit"], F["git"][b_]["commit"]).returncode != 0: bad12.append(f"{a_}<{b_}")
        top = r.stdout.strip()
        gtop = lambda *a_: subprocess.run(["git", "-C", top, *a_], capture_output=True, text=True)
        files_ = gtop("grep", "-l", "-I", "-E", "epoch-RV|EPOCH_PARAMETERS_RVS|epoch RV", F["pin"], "--", "**/OWNER_DECISION_*").stdout.split()
        for fl_ in files_:
            path_ = fl_.split(":", 1)[1]
            add_ = gtop("log", "--diff-filter=A", "--format=%h", "--abbrev=10", F["pin"], "--", path_).stdout.split()
            if not add_ or add_[-1][:10] not in A["pdftext"]: bad12.append(f"unnamed decision {os.path.basename(path_)}")
        if not files_: bad12.append("no decision files found")
    else:
        bad12.append("no repository")
    flat12 = re.sub(r"\s+", " ", A["pdftext"])
    if "The approval to fetch therefore preceded the criteria by five minutes." not in flat12: bad12.append("approval-first sentence")
    if any(g_.get("replayed_date") for g_ in F["git"].values()) and "replayed commits keep" not in flat12: bad12.append("replayed-date statement")
    chk("A12 the stated order of events is the history's; every owner decision on the epoch-RV fetch is named; approval first; replayed dates labelled",
        not bad12, f"{bad12[:4]}")
    # A13: scope words for extract-measured facts; the data-model cause
    sc = set(F["extract_scope"])
    rev = {n: k for n, (k, f_) in defs.items()}
    bad13 = []
    for sent in re.split(r"(?<=[.!?])\s+(?=[A-Z(\\])", re.sub(r"\s+", " ", B)):
        keys = {rev.get(m_) for m_ in re.findall(r"\\Q[a-p]{8}", sent)}
        if keys & sc:
            if "extract" not in sent: bad13.append(sent[:50])
            if re.search(r"\bIn DR4\b", sent): bad13.append("In DR4: " + sent[:40])
    if "any module other than AGIS" not in flat12 or "all_source_astrometry" not in flat12: bad13.append("data-model cause missing")
    if re.search(r"because the integer column has no null marker|null read as 0", flat12): bad13.append("old extract-artefact cause")
    chk("A13 extract-measured numbers carry the word extract; DR4's data-model cause given, the old cause absent", not bad13, f"{bad13[:3]}")
    pdois = set(re.findall(r"10\.5281/zenodo\.\d+", A["pdftext"]))
    relids = {r_["identifier"] for r_ in A["meta"]["metadata"]["related_identifiers"]}
    chk(f"A14 every DOI printed in the PDF ({len(pdois)}) is a related identifier of the metadata", pdois and pdois <= relids, f"missing {sorted(pdois - relids)}")
    SOFT = ("the orbit-to-RUWE response and threshold listing rule behind these populations were later found not to fit DR4's "
            "pair-velocity-free observables")
    abs15 = re.sub(r"\s+", " ", abstract)
    chk("A15 the abstract and the description both carry the injection audit's softening sentence",
        SOFT in abs15 and SOFT in d, f"abstract {SOFT in abs15}; description {SOFT in d}")
    pk = set(F.get("param_keys", []))
    bad16 = []
    for sent in re.split(r"(?<=[.!?])\s+(?=[A-Z(\\])", re.sub(r"\s+", " ", B)):
        keys = {rev.get(m_) for m_ in re.findall(r"\\Q[a-p]{8}", sent)}
        if keys & pk and "misfitting model's preferences" not in sent: bad16.append(sent[:60])
    for w in ("posterior mean", "muP", "sdP", "lgain", "lDN", "eps_ipd", "eps\\_ipd"):
        if w in B or w in A["pdftext"]: bad16.append("parameter word " + w)
    chk("A16 DR4TIA2's fitted parameters appear only as a misfitting model's preferences; no parameter table", not bad16, f"{bad16[:3]}")
    bad17 = []
    if r is not None and r.returncode == 0:
        top17 = r.stdout.strip()
        T2 = "closure_2026_12_05/DR4TIA2_velocity_free_companion_fit_then_blind_gamma/"
        J = json.loads(subprocess.run(["git", "-C", top17, "show", f"{F['pin']}:{T2}tia2v_checks.json"], capture_output=True, text=True).stdout)
        nfl = sum(1 for n_ in J["names"] if n_.startswith("pair_"))
        res_ = subprocess.run(["git", "-C", top17, "show", f"{F['pin']}:{T2}RESULT.md"], capture_output=True, text=True).stdout.splitlines()
        i0 = next(i for i, l_ in enumerate(res_) if l_.startswith("| parameter | posterior mean"))
        npar = 0
        for l_ in res_[i0 + 2:]:
            if not l_.startswith("|"): break
            npar += 1
        want17 = {"tia2.nshares": len(J["names"]) - nfl, "tia2.nchecked": len(J["names"]), "tia2.npar": npar,
                  "tia2.ppc3": sum(1 for z_ in J["ppc"]["z"] if abs(z_) > 3), "tia2.df3": sum(1 for z_ in J["df"]["z"] if abs(z_) > 3)}
        want17["tia2.dof"] = want17["tia2.nshares"] - npar
        for k_, v_ in want17.items():
            if F["facts"].get(k_, {}).get("text") != str(v_): bad17.append(f"{k_} fact")
        used_vals = {}
        for n_ in used:
            if n_ in defs: used_vals.setdefault(defs[n_][0], set()).add(defs[n_][1])
        for k_, v_ in want17.items():
            if k_ in ("tia2.npar",): continue
            if used_vals.get(k_) and used_vals[k_] != {str(v_)}: bad17.append(f"{k_} printed {used_vals[k_]}")
        for k_ in ("tia2.nshares", "tia2.nchecked", "tia2.ppc3", "tia2.df3", "tia2.dof"):
            if not used_vals.get(k_): bad17.append(f"{k_} not printed")
    else:
        bad17.append("no repository")
    for k_, f_ in (("tia2.n25", "25"), ("tia2.nine", "29"), ("tia2.chi2", "18"), ("tia2.df", "29")):
        if any(defs[n_] == (k_, f_) for n_ in used if n_ in defs): bad17.append(f"misprint {f_} from {k_}")
    if re.search(r"\bof\s+29\b|\b25\s+shares\s+that|for\s+18\s+degrees", flat12): bad17.append("old count in the PDF text")
    chk("A17 DR4TIA2's counts recomputed from its check output (22 shares, 26 checked, 9 and 20 beyond 3 sigma, 15 dof) and printed so",
        not bad17, f"{bad17[:4]}")
    if r is None or r.returncode != 0:
        chk("A10 sources re-read at the pinned commit (repository not available)", False, "no repository")
    else:
        miss = []
        for k, v in F["facts"].items():
            if v.get("computed"): continue          # computed from a file, not quoted from a line: re-done in A17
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
         lambda B: B.__setitem__("tex", B["tex"].replace("Neither reading reproduces every statistic", "This confirms a boost. Neither reading reproduces every statistic", 1)))
    twin("T4 a wrong number in the description (1.1375 -> 1.1395)",
         lambda B: B["meta"]["metadata"].__setitem__("description", B["meta"]["metadata"]["description"].replace("1.1375", "1.1395", 1)))
    twin("T5 a forbidden word in the description ('rules out')",
         lambda B: B["meta"]["metadata"].__setitem__("description", B["meta"]["metadata"]["description"].replace(
             "and nothing in this note changes it.", "and the audit rules out companions.", 1)))
    twin("T6 a home path in a file", lambda B: B["files"].__setitem__("README.md", B["files"].get("README.md", b"") + ("\n/Use" + "rs/someone/x\n").encode()))
    def t7(B):
        i = B["tex"].rfind("\\section*{9\\quad")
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
    def t13(B):
        B["tex"] = B["tex"].replace("Gaia DR4 wide binaries, three days after release}", "Gaia DR4 wide binaries, day three}", 1)
        B["meta"]["metadata"]["title"] = B["meta"]["metadata"]["title"].replace("three days after release", "day three")
    twin("T13 the old title 'day three' restored (review M1)", t13)
    twin("T14 the correction decision c65bbedea6 left unnamed in the PDF (review M2)", lambda B: B.__setitem__("pdftext", B["pdftext"].replace("c65bbedea6", "a correction")))
    twin("T15 a stated order that the history does not show (the scorer before the criteria)",
         lambda B: B["F"].__setitem__("order", B["F"]["order"] + [["git.scorer", "git.crit"]]))
    twin("T16 the approval-first sentence dropped (review M2)", lambda B: B.__setitem__("pdftext", re.sub(r"The\s+approval\s+to\s+fetch\s+therefore", "Then", B["pdftext"])))
    twin("T17 an extract-measured number stated as a DR4 property (review M3, S5)",
         lambda B: B.__setitem__("tex", B["tex"].replace("In the project's extracts a RUWE is missing", "In DR4 a RUWE is missing", 1)))
    twin("T18 the old extract-artefact cause restored (review M3)",
         lambda B: B.__setitem__("pdftext", B["pdftext"].replace("any module other than AGIS", "a module", 2) + " because the integer column has no null marker"))
    twin("T19 a DOI printed in the PDF missing from the related identifiers (review S7)",
         lambda B: B["meta"]["metadata"].__setitem__("related_identifiers", [x for x in B["meta"]["metadata"]["related_identifiers"] if x["identifier"] != "10.5281/zenodo.24763220"]))
    twin("T20 the softening sentence dropped from the abstract (DR4TIA2 revision)",
         lambda B: B.__setitem__("tex", B["tex"].replace("the orbit-to-RUWE response and threshold listing rule behind these populations were later found not to fit DR4's pair-velocity-free observables", "x", 1)))
    twin("T21 the softening sentence dropped from the description (DR4TIA2 revision)",
         lambda B: B["meta"]["metadata"].__setitem__("description", B["meta"]["metadata"]["description"].replace("were later found not to fit", "were found to fit", 1)))
    twin("T22 DR4TIA2's fitted fraction printed as a measured population (DR4TIA2 revision)",
         lambda B: B.__setitem__("tex", B["tex"].replace("but these are a\nmisfitting model's preferences, not a measured population", "and this is the measured companion population", 1)))
    twin("T23 a DR4TIA2 parameter table printed (posterior mean, muP)",
         lambda B: B.__setitem__("pdftext", B["pdftext"] + " posterior mean muP 4.32 "))
    def t24(B):
        m = re.search(r"(\\newcommand\{\\Q[a-p]{8}\}\{)26(\} % tia2\.nchecked)", B["mac"])
        B["mac"] = B["mac"][:m.start()] + m.group(1) + "29" + m.group(2) + B["mac"][m.end():]
    twin("T24 the lane's misprinted 29 planted as the checked count (second look W1)", t24)
    def t25(B):
        B["F"]["facts"]["tia2.nshares"]["text"] = "25"
    twin("T25 the computed share count replaced by the lane's printed 25 in facts.json (second look W1)", t25)
    twin("T26 '9 of 29' restored in the PDF text (second look W1)", lambda B: B.__setitem__("pdftext", B["pdftext"] + " 9 of 29 shares "))
    out = ["WBN1 audit twins: each planted error must make the audit fail"]; nb = 0
    for nm, B in TW:
        res = audit(B); _, ok, last = report(res, "twin"); nb += (not ok)
        failed = [r_[0].split(" ")[0] for r_ in res if not r_[1]]
        out.append(f"  {nm}: {'BITES' if not ok else 'DOES NOT BITE'} ({last}; failing {', '.join(failed)})")
    out.append(f"{nb} of {len(TW)} twins bite")
    print("\n".join(out)); open(os.path.join(HERE, "wbn1_audit_twins.out"), "w").write("\n".join(out) + "\n")
    sys.exit(0 if nb == len(TW) else 1)
