#!/usr/bin/env python3
"""SBN1 audit (DRAFT, NOT PUBLISHED). Checks every fact of the note against its committed source at the origin pin,
re-computes the deciding item-1 numbers with its own exact arithmetic, re-reads the word logic, checks the macros, the
TeX, the PDF text and the Zenodo description (word rules, required words, numbers), the metadata, the graded and mutant
runs, the Lean runs, the kit's files (no home paths, e-mail addresses or web address of the repository) and the archive.
Prints the Zenodo description in full.

  nice -n 17 python3 -I -B SBN1_audit.py           -> SBN1_audit.out, last line "AUDIT: PASS (n checks)" or "AUDIT: FAIL"
  nice -n 17 python3 -I -B SBN1_audit.py --twin    -> SBN1_audit_twins.out: planted errors, each must make a check fail

Pattern copied from closure_2026_12_06/EQN1_one_postulate_and_the_32pi_DRAFT/EQN1_audit.py (checks rewritten for SBN1).
Needs the research record's git history (for A1) and pdftotext. Never publishes anything.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import copy, hashlib, html, importlib.util, json, os, re, subprocess, sys, zipfile
from fractions import Fraction as Fr

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = "SBN1_smooth_screen_note_2026.tex"; PDF = TEX[:-4] + ".pdf"
LANE = "closure_2026_12_07/SBC1_smooth_convex_screen"
FORBIDDEN = [r"\bconfirm\w*", r"\bsupport(s|ed|ing)?\b", r"\brules? out\b", r"\bruled out\b", r"\bprove[sdn]?\b", r"\bproof\b",
             r"\bfavou?r\w*", r"\bcloses\b", r"cold dark matter", r"\bCDM-like\b", r"theory is complete", r"\bcomplete theory\b",
             r"\bbreakthrough\b", r"new route to closure(?! we)"]
REQUIRED = ["FAILS AT 1", "not a new route", "FITTED", "frozen", "Hadamard", "adopts nothing"]
KIT_TEXT = ["SBN1_sources.py", "SBN1_build.py", "SBN1_audit.py", TEX, "SBN1_facts_macros.tex", "SBN1_zenodo_metadata.json",
            "README_FOR_READERS.md", "README.md", "SBN1_publish.py", "SBN1_publish_refusal_test.py", "SBN1_facts.json", "SBN1_pin.txt"]


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, path)); m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m); return m


def git_show(pin, path):
    r = subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{path}"], capture_output=True, text=True)
    return r.stdout if r.returncode == 0 else ""


def context():
    S = load("sbn1_sources", "SBN1_sources.py"); B = load("sbn1_build", "SBN1_build.py")
    rd = lambda n: open(os.path.join(HERE, n), encoding="utf-8").read() if os.path.exists(os.path.join(HERE, n)) else ""
    pdftext = subprocess.run(["pdftotext", "-layout", os.path.join(HERE, PDF), "-"], capture_output=True, text=True).stdout
    pages = int(re.search(r"Pages:\s+(\d+)", subprocess.run(["pdfinfo", os.path.join(HERE, PDF)], capture_output=True, text=True).stdout).group(1))
    F = json.load(open(os.path.join(HERE, "SBN1_facts.json")))
    pin = F["pin"]
    return dict(S=S, B=B, facts=F, macros=rd("SBN1_facts_macros.tex"), tex=rd(TEX), pdf=pdftext, pages=pages,
                meta=json.load(open(os.path.join(HERE, "SBN1_zenodo_metadata.json"))),
                run=git_show(pin, f"{LANE}/sbc1.out"), run_mut=git_show(pin, f"{LANE}/sbc1_MUTATE.out"),
                lean=git_show(pin, f"{LANE}/SBC1.lean"), lean_mut=git_show(pin, f"{LANE}/SBC1_MUTATE.lean"),
                lean_out=git_show(pin, f"{LANE}/SBC1_lean.out"), lean_mut_out=git_show(pin, f"{LANE}/SBC1_MUTATE_lean.out"),
                kit={n: rd(n) for n in KIT_TEXT}, mani=json.load(open(os.path.join(HERE, "SBN1_archive_manifest.json"))))


def plain(desc): return html.unescape(re.sub(r"<[^>]+>", " ", desc))


def sentences(text):
    t = " ".join(text.replace("-\n", "").split())
    return re.split(r"(?<=[.!?])\s+", t)


def word_rules(text, label, required=REQUIRED):
    errs = []
    for pat in FORBIDDEN:
        for m in re.finditer(pat, text, re.I):
            errs.append(f"{label}: forbidden {m.group(0)!r}")
    flat = " ".join(text.split())
    for w in required:
        if w.lower() not in flat.lower(): errs.append(f"{label}: required words {w!r} missing")
    return errs


def V(C): return {k: d["value"] for k, d in C["facts"]["read"].items()}


# ---------------------------------------------------------------- checks: each returns a list of error strings
def A1_facts_reread(C):
    """Every fact re-read at the pin equals SBN1_facts.json (value, source, pin); the pin is SBN1_pin.txt's."""
    S = C["S"]; F = C["facts"]; errs = []
    if F["pin"] != S.PIN: errs.append("pin differs from SBN1_pin.txt")
    try:
        R = S.read_facts(F["pin"])
    except BaseException as e:
        return [f"re-read failed: {e}"]
    for k, d in R.items():
        g = F["read"].get(k)
        if g is None: errs.append(f"{k} missing from facts.json"); continue
        if g["value"] != d["value"] or g["source"] != d["source"] or g.get("pin") != d["pin"]:
            errs.append(f"{k}: facts.json {g['value']!r} @ {g['source']} differs from source {d['value']!r} @ {d['source']}")
    for k in F["read"]:
        if k not in R: errs.append(f"{k} in facts.json is not a read fact")
    return errs


def g2(q):
    """d^2/dq^2 [q^6 / (1 + q^4)] = q^4 (30 + 2 q^8) / (1 + q^4)^3, exact."""
    return q ** 4 * (30 + 2 * q ** 8) / (1 + q ** 4) ** 3


def A2_recompute(C):
    """Own exact arithmetic: c^2/(gamma_L b) = (s0/b) 2 c_G g2(|s0|/b) at c_G = 1/4, rho_d = 0; word logic of items 1, 5, final."""
    v = V(C); errs = []
    cg = Fr(1, 4)
    for key, x in (("c2_half", Fr(1, 2)), ("c2_one", Fr(1)), ("c2_two", Fr(2))):
        want = -x * 2 * cg * g2(x)
        if Fr(str(v[key])) != want: errs.append(f"{key}: record {v[key]} vs audit {want}")
    if v["w1a"] != "HOLDS": errs.append("1a word")
    neg = all(Fr(str(v[k])) < 0 for k in ("c2_half", "c2_one", "c2_two"))
    if neg != (v["w1b"] == "SOFT-SIDE HADAMARD"): errs.append("1b word does not follow from the sign of c^2")
    line = float(re.search(r"\d+(?:\.\d+)?e-?\d+", v["cassini_line"]).group(0))
    if not (max(v["q2b1_can"], v["q2b1_alt"]) <= line) or not v["w5_b1"].startswith("PASSES"): errs.append("5 b1 word vs Q2")
    if not (max(v["q2hi_can"], v["q2hi_alt"]) <= line) or v["w5_b2"] != "PASSES (BRACKET)": errs.append("5 b2 word vs Q2_hi")
    if not (v["q2lo_can"] <= v["q2hi_can"] and v["q2lo_alt"] <= v["q2hi_alt"]): errs.append("bracket order")
    if not (0 < v["mars"] < 1 and 0 < v["saturn"] < 1): errs.append("planet fractions")
    for b in ("b1", "b2"):
        if not v[f"final_{b}"].startswith("FAILS AT 1") or v["w1b"] != "SOFT-SIDE HADAMARD": errs.append(f"final {b} word")
        if (v[f"n6_{b}"] > 0) != v[f"w6_{b}"].startswith("FAILS AT 6"): errs.append(f"item 6 {b} word vs Newtonian points")
    if v["n6_rts1"] != v["n6_b1"]: errs.append("RTS1 blend points differ from b1's (the note says they are the same)")
    if not (v["dv_can"] < 7e-16 and v["dv_alt"] < 7e-16): errs.append("item 2 speed shift vs GW170817 line")
    if v["rstarrm_can"] < 1 or v["rstarrm_alt"] < 1: errs.append("r* inside r_M")
    if not (v["q10_b2_can"] > 1 > v["qrm_b2_can"]): errs.append("'outside about 25 AU' statement: q(10 AU) > 1 > q(r_M) fails")
    if v["crit_hash"] != "e4e085940e (origin cba882a998)": errs.append("criteria hash")
    if "GRADER FAILED" not in v["d3_word"]: errs.append("D3's item-6 word")
    return errs


def A3_runs(C):
    """The graded run at the pin fails exactly K5 on both footings (D3) and no other control; the MUTATE run's controls catch K1; run 1 differs only at K5."""
    errs = []; r = C["run"]; m = C["run_mut"]
    fails = re.findall(r"\[FAIL\] (\w+)", r)
    if "controls failed: ['K5_canonical', 'K5_alt']" not in r or sorted(fails) != ["K5_alt", "K5_canonical"]:
        errs.append(f"graded run's failed controls are {fails}, not exactly K5 on both footings (D3)")
    if not re.search(r"controls failed: \[[^\]]*'K1'", m) or "[FAIL] K1" not in m: errs.append("MUTATE: K1 (c_G = 1/2) not caught")
    run1 = open(os.path.join(ROOT, LANE, "sbc1_run1.out")).read()
    strip = lambda t: [l for l in t.splitlines() if "K5" not in l and "controls failed" not in l and "EXIT" not in l and not re.search(r"\d+\.\d s$", l)]
    if strip(run1) != strip(r): errs.append("graded run differs from run 1 outside K5 / the exit line")
    return errs


def A4_macros(C):
    """The macros file equals what the build makes from the facts; every macro carries source and origin."""
    B = C["B"]; F = C["facts"]; errs = []
    lines = [l for l in C["macros"].splitlines() if l.startswith("\\newcommand")]
    if len(lines) != len(B.MACROS): errs.append(f"{len(lines)} macro lines, build defines {len(B.MACROS)}")
    for (name, key, fmt), line in zip(B.MACROS, lines):
        v, src, pin = B.macro_value(F, key)
        if not line.startswith(f"\\newcommand{{\\{name}}}{{{fmt(v)}}} % {key} | "): errs.append(f"macro {name} differs from fact {key}")
        if f"origin {F['pin'][:10]}" not in line or f"| {src} |" not in line: errs.append(f"macro {name} lacks source / origin")
    return errs


ALLOWED_TEX_NUMS = {"2.2cm", "2.1cm", "2.9cm", "5.8cm", "0.4em", "0.6em", "5.41", "1.0"}


def A5_no_typed_numbers(C):
    """No decimal number is typed into the TeX body: each comes from a macro."""
    body = C["tex"].split("\\begin{document}", 1)[1]
    return [f"typed number {n!r} in TeX" for n in re.findall(r"(?<![\w.])\d+\.\d+(?:cm|pt|em)?", body) if n not in ALLOWED_TEX_NUMS]


def A6_pdf(C):
    """PDF text: word rules, required words, 3 to 5 pages, title, deciding numbers and DOIs rendered."""
    t = " ".join(C["pdf"].split()); v = V(C); errs = word_rules(t, "PDF")
    if not 3 <= C["pages"] <= 5: errs.append(f"{C['pages']} pages")
    for s in ("A Smooth, Convex Screen for the Relativistic", "Fails at Well-Posedness", "It is not a new route",
              "−3841/9826", "−8672/4913", "FAILS AT 1 (also fails / not passed: 6)", "SOFT-SIDE HADAMARD", "outside AI model",
              "does not present that model’s claims as results", "No number or word moved between the runs", "never pooled",
              f"{v['mars']:.3f}", f"{v['saturn']:.3f}", "e4e085940e", v["eqn1_doi"], v["ara2_doi"], v["cls1_doi"], "C5 , not C∞",
              "Cold dark energy", "not the same property as hyperbolicity", "GRADER FAILED", "tuning a control to pass"):
        if s not in t: errs.append(f"PDF lacks {s!r}")
    if re.search(r"/U[s]ers/|@[\w-]+\.\w|github\.com", t): errs.append("PDF carries a home path, e-mail or repository address")
    return errs


def A7_metadata(C):
    """Metadata: first sentence, word rules, numbers from facts, creators / types / licence as EQN1, related DOIs."""
    v = V(C); m = C["meta"]["metadata"]; d = plain(m["description"]); errs = word_rules(d, "description")
    first = sentences(d)[0]
    if "FAILS AT 1" not in first or "not a new route" not in first: errs.append(f"first sentence: {first[:120]!r}")
    if m["title"] != "A Smooth, Convex Screen for the Relativistic a0 Law Fails at Well-Posedness: a Graded Negative Result": errs.append("title")
    if m["creators"] != [dict(name=v["creator"], affiliation=v["affil"])]: errs.append("creators differ from EQN1")
    if (m["upload_type"], m["publication_type"], m["license"]) != (v["upload_type"], v["pub_type"], v["license"]): errs.append("types / licence differ from EQN1")
    rel = {r["identifier"] for r in m["related_identifiers"]}
    need = {v["ara2_doi"], v["cls1_doi"], v["eqn1_doi"]}
    if rel != need: errs.append(f"related identifiers {sorted(rel)} are not {sorted(need)}")
    for doi in set(re.findall(r"10\.5281/zenodo\.\d+", C["pdf"] + d)):
        if doi not in rel: errs.append(f"DOI {doi} printed but not related")
    for need_s in ("outside AI model", "criteria frozen", "-3841/9826", "Lean 4", "never pooled", "no number or word moved",
                   "adopts nothing", "not a new route", "Cold dark energy", "GRADER FAILED", "left as frozen"):
        if need_s.lower() not in d.lower(): errs.append(f"description lacks {need_s!r}")
    allowed = {f"{v['q2b1_can']:.2e}", f"{v['q2b1_alt']:.2e}", f"{v['q2hi_can']:.2e}", f"{v['q2hi_alt']:.2e}", f"{v['mars']:.3f}",
               f"{v['saturn']:.3f}", f"{v['rate_b1_can']:.2f}", f"{v['rate_b1_alt']:.2f}", f"{v['dv_alt']:.1e}",
               "9.0e-28", "5.41", "1.0"}
    for n in re.findall(r"(?<![\w./])\d+\.\d+(?:e-?\d+)?", d):
        if n not in allowed and n != "10.5281": errs.append(f"description number {n!r} not from a fact")
    if "NEW standalone record" not in C["meta"]["built_from"]["record"]: errs.append("built_from record")
    return errs


def A8_lean(C):
    """SBC1.lean at the pin: exit 0, no sorry; SBC1_MUTATE.lean: exit 1 on its planted claims."""
    errs = []
    if "sorry" in C["lean"] or "sorry" in C["lean_mut"]: errs.append("sorry present")
    if C["lean_out"].strip() != "exit 0": errs.append("SBC1.lean does not compile cleanly")
    if not C["lean_mut_out"].rstrip().endswith("exit 1") or "error" not in C["lean_mut_out"]: errs.append("SBC1_MUTATE.lean did not fail")
    for t in ("final_fails_at_1",):
        if t not in C["lean"]: errs.append(f"SBC1.lean lacks {t!r}")
    return errs


def A9_kit_hygiene(C):
    """No home path, e-mail address or repository web address in any kit text file."""
    errs = []
    for n, t in C["kit"].items():
        if not t: continue
        if re.search(r"/U[s]ers/|/home/\w|/priv" r"ate/tmp", t): errs.append(f"{n}: home or scratch path")
        if re.search(r"[\w.+-]+@[\w-]+\.[a-z]{2,}", t): errs.append(f"{n}: e-mail address")
        if re.search(r"(?<!git-lfs\.)github\.com", t): errs.append(f"{n}: repository address")   # the Git LFS spec URL is not the repository
    return errs


def A10_archive(C):
    """Manifest sha256 equals the files on disk; the zip holds exactly the archived files with those bytes."""
    B = C["B"]; errs = []; M = C["mani"]
    if list(M["archived"]) != B.ARCHIVED: errs.append("manifest member list differs from the build's")
    for n, h in M["archived"].items():
        if hashlib.sha256(open(B.path_of(n), "rb").read()).hexdigest() != h: errs.append(f"{n} differs from manifest")
    for n, h in M["deposit"].items():
        if hashlib.sha256(open(os.path.join(HERE, n), "rb").read()).hexdigest() != h: errs.append(f"{n} (deposit) differs from manifest")
    with zipfile.ZipFile(os.path.join(HERE, "SBN1_archive_2026.zip")) as z:
        names = {i.filename.split("/", 1)[1]: hashlib.sha256(z.read(i)).hexdigest() for i in z.infolist()}
    if names != M["archived"]: errs.append("zip members differ from the manifest")
    return errs


CHECKS = [A1_facts_reread, A2_recompute, A3_runs, A4_macros, A5_no_typed_numbers, A6_pdf, A7_metadata, A8_lean, A9_kit_hygiene, A10_archive]


def twins(C0):
    """Planted errors; each must make the named check fail."""
    def T(name, check, mut):
        C = copy.copy(C0); C["facts"] = copy.deepcopy(C0["facts"]); C["meta"] = copy.deepcopy(C0["meta"]); C["kit"] = dict(C0["kit"])
        C["mani"] = copy.deepcopy(C0["mani"]); mut(C)
        e = dict((g.__name__, g) for g in CHECKS)[check](C); return name, check, bool(e), (e[0] if e else "no error")
    def setr(k, val): return lambda C: C["facts"]["read"][k].__setitem__("value", val)
    def desc(f): return lambda C: C["meta"]["metadata"].__setitem__("description", f(C["meta"]["metadata"]["description"]))
    def pdf(f): return lambda C: C.__setitem__("pdf", f(C["pdf"]))
    def tex(f): return lambda C: C.__setitem__("tex", f(C["tex"]))
    def put(k, f): return lambda C: C.__setitem__(k, f(C[k]))
    return [
        T("a read fact altered (Q2 b1 canonical x10)", "A1_facts_reread", setr("q2b1_can", C0["facts"]["read"]["q2b1_can"]["value"] * 10)),
        T("a quote's source line moved", "A1_facts_reread", lambda C: C["facts"]["read"]["x3_any"].__setitem__("source", "x:1")),
        T("c^2 at s0 = -b read as -1", "A2_recompute", setr("c2_one", "-1")),
        T("c^2 at s0 = -b/2 read as positive", "A2_recompute", setr("c2_half", "3841/9826")),
        T("1b word planted HYPERBOLIC with negative c^2", "A2_recompute", setr("w1b", "HYPERBOLIC ON BOTH SIDES")),
        T("final word planted PASSES", "A2_recompute", setr("final_b2", "PASSES")),
        T("Q2_hi b2 above the pass line", "A2_recompute", setr("q2hi_alt", 2e-27)),
        T("item 6 word without Newtonian points", "A2_recompute", setr("n6_b2", 0)),
        T("graded run lists K5 passing", "A3_runs", put("run", lambda r: r.replace("controls failed: ['K5_canonical', 'K5_alt']", "controls failed: none"))),
        T("graded run carries a failed control", "A3_runs", put("run", lambda r: r + "  [FAIL] KX: planted\n")),
        T("a number moved between the runs", "A3_runs", put("run", lambda r: r.replace("2.2307e-16", "2.2308e-16", 1))),
        T("MUTATE run's K1 passes", "A3_runs", put("run_mut", lambda r: r.replace("[FAIL] K1", "[PASS] K1"))),
        T("a macro edited by hand", "A4_macros", put("macros", lambda m: m.replace("{0.159}", "{0.158}", 1))),
        T("a macro loses its source", "A4_macros", put("macros", lambda m: re.sub(r"\| origin [0-9a-f]+", "", m, count=1))),
        T("a number typed into the TeX", "A5_no_typed_numbers", tex(lambda t: t.replace("\\section{Checks}", "\\section{Checks} 1.65"))),
        T("PDF says 'supports'", "A6_pdf", pdf(lambda t: t + "\nThis supports form B.\n")),
        T("PDF calls it a breakthrough", "A6_pdf", pdf(lambda t: t + "\na breakthrough\n")),
        T("PDF says cold dark matter", "A6_pdf", pdf(lambda t: t + "\nthe cold dark matter component\n")),
        T("PDF drops 'not a new route'", "A6_pdf", pdf(lambda t: " ".join(t.split()).replace("not a new route", "a route"))),
        T("PDF drops the outside-model disclaimer", "A6_pdf", pdf(lambda t: " ".join(t.split()).replace("outside AI model", "model"))),
        T("PDF grows to 6 pages", "A6_pdf", lambda C: C.__setitem__("pages", 6)),
        T("description first sentence drops the word", "A7_metadata", desc(lambda d: d.replace("FAILS AT 1", "fails", 1))),
        T("description says 'confirms'", "A7_metadata", desc(lambda d: d.replace("</p><p>Files", " The data confirms it.</p><p>Files"))),
        T("description number not from a fact", "A7_metadata", desc(lambda d: d.replace("0.159", "0.150"))),
        T("related identifiers lose EQN1", "A7_metadata", lambda C: C["meta"]["metadata"].__setitem__("related_identifiers", [r for r in C["meta"]["metadata"]["related_identifiers"] if r["identifier"] != "10.5281/zenodo.24900125"])),
        T("creators changed", "A7_metadata", lambda C: C["meta"]["metadata"].__setitem__("creators", [dict(name="Someone", affiliation="Briar Creek Tech")])),
        T("licence changed", "A7_metadata", lambda C: C["meta"]["metadata"].__setitem__("license", "cc0-1.0")),
        T("record declared a new version", "A7_metadata", lambda C: C["meta"]["built_from"].__setitem__("record", "new version of EQN1")),
        T("Lean: sorry planted", "A8_lean", put("lean", lambda t: t + "\ntheorem x : True := by sorry\n")),
        T("Lean: the mutant compiles", "A8_lean", lambda C: C.__setitem__("lean_mut_out", "exit 0\n")),
        T("a home path in a kit file", "A9_kit_hygiene", lambda C: C["kit"].__setitem__("README.md", C["kit"]["README.md"] + "/Us" + "ers/someone/x")),
        T("the repository's address in a kit file", "A9_kit_hygiene", lambda C: C["kit"].__setitem__("README.md", C["kit"]["README.md"] + "# git" + "hub.com/x/y")),
        T("an e-mail address in a kit file", "A9_kit_hygiene", lambda C: C["kit"].__setitem__("SBN1_build.py", C["kit"]["SBN1_build.py"] + "# someone" + "@" + "example.org")),
        T("manifest hash of the PDF altered", "A10_archive", lambda C: C["mani"]["deposit"].__setitem__(PDF, "0" * 64)),
        T("manifest lists a file the zip lacks", "A10_archive", lambda C: C["mani"]["archived"].__setitem__("SBN1_build.out", C["mani"]["deposit"][PDF])),
    ]


def main():
    C = context()
    if "--twin" in sys.argv:
        rows = twins(C); ok = all(b for _, _, b, _ in rows)
        out = ["SBN1 audit twins (DRAFT, NOT PUBLISHED): each planted error must make its check fail"]
        out += [f"  [{'BITES' if b else 'MISSED'}] {n} -> {c}: {e[:150]}" for n, c, b, e in rows]
        out.append(f"TWINS: {'PASS' if ok else 'FAIL'} ({sum(b for _, _, b, _ in rows)} of {len(rows)} bite)")
        print("\n".join(out)); open(os.path.join(HERE, "SBN1_audit_twins.out"), "w").write("\n".join(out) + "\n")
        sys.exit(0 if ok else 1)
    res = [(f.__name__, f(C)) for f in CHECKS]; ok = all(not e for _, e in res)
    out = [f"SBN1 audit (DRAFT, NOT PUBLISHED); facts pinned at origin {C['facts']['pin']}"]
    for name, e in res:
        doc = dict((f.__name__, f.__doc__) for f in CHECKS)[name].strip().splitlines()[0]
        out.append(f"  [{'PASS' if not e else 'FAIL'}] {name}: {doc}")
        out += [f"      {x}" for x in e]
    out.append("Zenodo title: " + C["meta"]["metadata"]["title"])
    out.append("Zenodo description, in full (HTML tags removed):")
    out += ["  " + s for s in sentences(plain(C["meta"]["metadata"]["description"]))]
    out.append(f"AUDIT: {'PASS' if ok else 'FAIL'} ({len(res)} checks)")
    print("\n".join(out)); open(os.path.join(HERE, "SBN1_audit.out"), "w").write("\n".join(out) + "\n")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
