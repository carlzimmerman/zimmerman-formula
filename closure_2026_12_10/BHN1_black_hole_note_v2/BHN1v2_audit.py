#!/usr/bin/env python3
"""BHN1 version 2 audit (NOT PUBLISHED; copied from ../BHN1_black_hole_note_DRAFT/BHN1_audit.py, left untouched, and
extended). Checks:
 A1 facts re-read from git at the pin (and from the kit's Lean rebuild outputs) equal BHN1v2_facts.json;
 A2 every \\fact{key} in the .tex exists, and every fact is used (report);
 A3 no decimal number typed in the body outside \\fact{}, \\path{}, \\url{}, \\texttt{}, \\lean{};
 A4 every other number typed in the body is a structural token on a stated allow-list or equals a fact's value;
    integers inside inline math (A4m) and display math (A4d) are in a structural set; display math has no decimal; the
    action and Hilbert's variation as typed are fixed strings, and the record's own forms are present at the pin (A4e);
 A5 the build log ends BUILD: FINAL with 0 warnings and both md5 equal;
 A6 hygiene: no home path, e-mail address or repository URL in any kit file, archive member or the PDF text; the word
    for a repository's proprietor is absent from the kit's prose files;
 A7 the record's words, the decision words and the gate tally are in the PDF text;
 A8 every commit hash typed in the .tex or read as a fact is an ancestor of the pin;
 A9 the Zenodo description: required phrases; every number equals a fact; title equals the note's; related identifiers
    are FCN1's DOI ("continues") and version 1's DOI ("isNewVersionOf"), version "2.0";
 A10 every archived record member equals the copy committed at local HEAD; the needed members are present; no PDF;
 A11 Lean: the kit's rebuild at the pin is OK, made at this pin, every cited name printed with the standard axioms or
    none, every twin fails and every control compiles; the lanes' own outputs are standard and sorry-free;
 A12 every Lean name the note types with \\lean{} resolves to exactly one declaration rebuilt by the kit (full name, or
    a last component that is unique among the cited names); a declaration of version 1's zero class appears only
    inside the correction block;
 A13 the limits are in the abstract (PDF page 1) and in the Zenodo description;
 A14 the citation: the disclaimer on Carroll is in the PDF, the abstract and the description; "endorse" only negated;
    D52 stated; no decision file in the kit folder;
 A15 sentence-to-declaration map (BHN1v2_claims.json): every entry PNF1 graded STRONGER IN PROSE (first and second
    reading, read from git at the pin) is covered; each corrected sentence is in the .tex outside the correction block;
    each of its declarations and witnesses is a cited name rebuilt with the standard axioms, and none is of the zero
    class;
 A16 the correction block: before the first section, names version 1's DOI, says the class held only the zero variation
    and that the stated result is true as written, and cites the vacuity theorems and a non-zero witness.
  --twin          copies the facts, changes Carroll's equation number to 4.67, and checks A1 catches it (exit 0 if caught);
  --twin-claims   maps the abstract's sentence to version 1's zero-class theorem and checks A15 catches it.
Writes BHN1v2_audit.out (or BHN1v2_audit_twin.out). Reads no network. Carl's decision (2026-12-11). kappa = 1/2 FITTED,
5.41 FITTED, L* FITTED. Footings never pooled. Adopts nothing; changes no gate word."""
import hashlib, json, os, re, shutil, subprocess, sys, tempfile, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = os.path.join(HERE, "BHN1v2_black_hole_note_2026.tex"); PDF = TEX[:-4] + ".pdf"
ZIPP = os.path.join(HERE, "BHN1v2_archive_2026.zip"); FACTS = os.path.join(HERE, "BHN1v2_facts.json")
PNF = "closure_2026_12_11/PNF1_published_note_fidelity/"
STD = "[propext, Classical.choice, Quot.sound]"
out = []
def P(s): print(s, flush=True); out.append(s)


def reread(pin, dest):
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "BHN1v2_sources.py"), pin], capture_output=True, text=True)
    if r.returncode: sys.exit("sources failed: " + r.stdout + r.stderr)
    shutil.copy(FACTS, dest)


def a1(facts_path):
    F = json.load(open(facts_path)); pin = F["pin"]
    tmp = tempfile.mkdtemp(); keep = os.path.join(tmp, "keep.json"); shutil.copy(FACTS, keep)
    fresh = os.path.join(tmp, "fresh.json"); reread(pin, fresh); shutil.copy(keep, FACTS)
    G = json.load(open(fresh))["facts"]; bad = [k for k in F["facts"] if F["facts"][k]["value"] != G.get(k, {}).get("value")]
    bad += [k for k in G if k not in F["facts"]]
    return bad, pin


ALLOW = [
    (r"\\begin\{equation\}.*?\\end\{equation\}", "display math, checked in A4d and A4e"),
    (r"\\\[.*?\\\]", "display math, checked in A4d"),
    (r"\$[^$]*\$", "inline math (symbols); its integers are checked in A4m"),
    (r"\b[0-9a-f]{10}\b", "commit hash, checked in A8"),
    (r"\b\d{4}-\d\d-\d\d[a-z]?\b", "decision date"),
    (r"Lean~4", "software name"),
    (r"[Vv]ersion[~ ]\d", "the note's version names (version 1, version 2)"),
    (r"[Rr]ules?~\d", "the record's rule names (rule 6)"),
    (r"\b[A-Z][A-Za-z_\\]*\d+[A-Za-z0-9_]*\b", "lane, addendum, departure, row or gate id (BHS1, A11, D41, S18, G0b)"),
    (r"(?<=[A-Za-z.}] )(?:19|20)\d\d\b|\((?:19|20)\d\d\)", "literature year"),
    (r"\[\d+pt\]|\\itemsep\d+pt|p\{\d+(?:\.\d+)?cm\}|\{\d+pt\}|\{0\.\d+\\textwidth\}|\{-?\d+pt\}", "layout lengths"),
]
MATH_INTS = {"0", "1", "2", "3", "4"}
ACTION_EQ = (r"S_A=\int d^4x\,\sqrt{-g}\,\Big[\frac{R-2\Lambda}{4K}+\frac{\mu_K^2\,(Q-1)^2}{2K}+P\!\cdot\!A-W(K|P|)"
             r"-\gamma_L\,F(\Pi)+\lambda\,n\!\cdot\!P\Big],")
HILB_EQ = (r"\begin{gathered} \frac{d}{d\epsilon}\Big|_{0}\,\mathrm{dS}(\epsilon)=\int d^4x\,\sum_{m,n}\frac{\sqrt{-g}\,\big(R_{mn}-\tfrac12Rg_{mn}+\Lambda g_{mn}\big)}{4K}\,\delta g^{mn},\\"
           r" \mathrm{dS}(\epsilon)=\int d^4x\,\big[L_{\rm EH}(g+\epsilon\,\delta g)-L_{\rm EH}(g)\big],\quad L_{\rm EH}=\sqrt{-g}\,\frac{R-2\Lambda}{4K}. \end{gathered}")
REC_DENSITY = "L_m = sqrt(-g) [ mu^2 (Q-1)^2/(2K) + P.A - W(K|P|) - gam F(Pi) + lambda n.P ]"
REC_GRAV = "gravity action int sqrt(-g)(R - 2 Lam)/(4K)"
REC_LEH = "def LEH (Lam K : ℝ) (Gf : Field) (x : X) : ℝ := sq Gf x * (RsG Gf x - 2 * Lam) / (4 * K)"
REC_DS = "def dS (Lam K : ℝ) (Gf dG : Field) (ε : ℝ) : ℝ := ∫ x, (LEH Lam K (vary Gf dG ε) x - LEH Lam K Gf x)"


def strip_body(body):
    body = re.sub(r"\\t?frac(\d)(\d)", r"\\frac{\1}{\2}", body)
    return re.sub(r"\\(fact|path|url|texttt|lean|ref|label|eqref)\{[^}]*\}", "", body)


def pdf_text(first=None, last=None, raw=False):
    a = ["pdftotext"] + (["-raw"] if raw else []) + (["-f", str(first), "-l", str(last)] if first else []) + [PDF, "-"]
    txt = subprocess.run(a, capture_output=True, text=True).stdout
    txt = re.sub(r"\n\d+\n+\f", "\n", txt)
    return " ".join(txt.split()).replace("- ", "-").replace("\u2019", "'").replace("\u201c", '"').replace("\u201d", '"') \
        .replace("\ufb03", "ffi").replace("\ufb01", "fi").replace("\ufb00", "ff").replace("\ufb02", "fl")


def norm(w):
    return " ".join(w.replace("\u2019", "'").replace("<=", "\u2264").replace(">=", "\u2265").replace("!=", "6=")
                    .replace("^", "").replace("->", "\u2192").split())


def sq(t): return re.sub(r"[\s\-\u2013\u2014\u2212\u00d7'\"`\u2018\u2019\u201c\u201d]", "", t)
def present_in(text, w): return norm(w) in text or sq(norm(w)) in sq(text)
def ws(t): return " ".join(t.split())


def cited_names():
    return re.findall(r"^#print axioms (\S+)$", open(os.path.join(HERE, "BHN1v2_Cited.lean")).read(), re.M)


def axiom_map():
    m = {}
    for l in open(os.path.join(HERE, "BHN1v2_lean_axioms.out")).read().splitlines():
        g = re.match(r"^'(.+)' (depends on axioms: (\[.*\])|does not depend on any axioms)$", l)
        if g: m[g.group(1)] = g.group(3) or "none"
    return m


def split_correction(tex):
    m = re.search(r"% BEGIN-CORRECTION\n(.*?)% END-CORRECTION\n", tex, re.S)
    return (m.group(1) if m else ""), (tex.replace(m.group(0), "") if m else tex), m


def a15(claims, tex, pin):
    corr, rest, _ = split_correction(tex)
    restw = ws(rest); cited = set(cited_names()); ax = axiom_map(); zero = set(claims["zero_class"])
    def show(p):
        r = subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{p}"], capture_output=True, text=True); return r.stdout
    t1 = show(PNF + "PNF1_BHN1.md"); t2 = show(PNF + "PNF1_BHN1_PASS2.md")
    first = {int(m.group(1)) for m in re.finditer(r"^\| (\d+) \| [^\n]*\| STRONGER IN PROSE \|", t1, re.M)}
    second = {int(m.group(1)) for m in re.finditer(r"^\| (\d+) \| [^\n]*\| RE-GRADE STRONGER IN PROSE \|", t2, re.M)}
    need = first | second
    have = {e["pnf"] for e in claims["entries"]}
    bad = []
    for e in claims["entries"]:
        if ws(e["v2"]) not in restw: bad.append(f"entry {e['pnf']}: corrected sentence not in the .tex outside the correction")
        for d in e["decls"] + e["witness"]:
            if d in zero: bad.append(f"entry {e['pnf']}: {d} is of version 1's zero class")
            elif d not in cited: bad.append(f"entry {e['pnf']}: {d} not among the cited names")
            elif ax.get(d) not in (STD, "none"): bad.append(f"entry {e['pnf']}: {d} not rebuilt with the standard axioms ({ax.get(d)})")
        if any(d.endswith(("stationary", "_zero", "hasDeriv", "variation", "_sds")) for d in e["decls"]) and not e["witness"]:
            bad.append(f"entry {e['pnf']}: a class-quantified statement without a witness")
    miss = sorted(need - have)
    return bad, miss, need, first, second


def main():
    F = json.load(open(FACTS))["facts"]
    claims = json.load(open(os.path.join(HERE, "BHN1v2_claims.json")))
    if "--twin" in sys.argv:
        tmp = tempfile.mkdtemp(); t = os.path.join(tmp, "twin.json"); D = json.load(open(FACTS))
        D["facts"]["eq_hilb"]["value"] = "4.67"; json.dump(D, open(t, "w"))
        bad, _ = a1(t); caught = "eq_hilb" in bad
        P(f"TWIN: Carroll's equation number for Hilbert's variation changed to 4.67 -> A1 {'CAUGHT' if caught else 'NOT CAUGHT'} ({bad})")
        open(os.path.join(HERE, "BHN1v2_audit_twin.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if caught else 1)
    if "--twin-claims" in sys.argv:
        tw = json.loads(json.dumps(claims))
        tw["entries"][0]["decls"] = ["BHS1.A7.stealth_action_stationary"]
        bad, miss, *_ = a15(tw, open(TEX).read(), json.load(open(FACTS))["pin"])
        caught = any("zero class" in b and "entry 2:" in b for b in bad)
        P(f"TWIN-CLAIMS: the abstract's sentence mapped to version 1's BHS1.A7.stealth_action_stationary -> A15 "
          f"{'CAUGHT' if caught else 'NOT CAUGHT'} ({[b for b in bad if 'entry 2:' in b]})")
        open(os.path.join(HERE, "BHN1v2_audit_twin_claims.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if caught else 1)
    ok = True; V = lambda k: F[k]["value"]
    bad, pin = a1(FACTS)
    P(f"A1 {len(F)} facts re-read at {pin}: {'PASS' if not bad else 'FAIL ' + str(bad)}"); ok &= not bad
    tex = open(TEX).read()
    used = set(re.findall(r"\\fact\{([^}]+)\}", tex)); missing = used - set(F); unused = sorted(set(F) - used)
    P(f"A2 macros: {len(used)} used, missing {sorted(missing) or 'none'} -> {'PASS' if not missing else 'FAIL'}; "
      f"unused facts (information, read for the audit): {unused or 'none'}")
    ok &= not missing
    body = tex.split(r"\section*{References}")[0].split(r"\begin{document}")[1]
    stripped = re.sub(r"p\{\d+(?:\.\d+)?cm\}|@\{\}", "", strip_body(body))
    nodisp = re.sub(r"\\begin\{equation\}.*?\\end\{equation\}|\\\[.*?\\\]", "", stripped, flags=re.S)
    dec = re.findall(r"(?<![\w.])\d+\.\d+", re.sub(r"\{0\.\d+\\textwidth\}", "", nodisp))
    P(f"A3 typed decimals in the body: {dec or 'none'} -> {'PASS' if not dec else 'FAIL'}"); ok &= not dec
    s = stripped
    for rx, _ in ALLOW: s = re.sub(rx, " ", s, flags=re.S)
    left = re.findall(r"\d+", s)
    vals = {str(v["value"]) for v in F.values()}
    stray = [n for n in left if n not in vals]
    P(f"A4 other typed numbers outside the allow-list: {left or 'none'}; not equal to any fact: {stray or 'none'} -> {'PASS' if not stray else 'FAIL'}")
    ok &= not stray
    mints = [n for m in re.findall(r"\$[^$]*\$", nodisp) for n in re.findall(r"\d+", m)]
    badm = sorted({n for n in mints if n not in MATH_INTS})
    P(f"A4m integers inside inline math: {len(mints)}, outside the structural set {sorted(MATH_INTS)}: {badm or 'none'} -> {'PASS' if not badm else 'FAIL'}")
    ok &= not badm
    disp = re.findall(r"\\begin\{equation\}(.*?)\\end\{equation\}|\\\[(.*?)\\\]", strip_body(body), re.S)
    disp = [a or b for a, b in disp]
    dints = [n for d in disp for n in re.findall(r"\d+", d)]; ddec = [n for d in disp for n in re.findall(r"\d+\.\d+", d)]
    badd = sorted({n for n in dints if n not in MATH_INTS})
    P(f"A4d {len(disp)} display equations: integers {len(dints)}, outside the structural set: {badd or 'none'}; decimals: {ddec or 'none'} "
      f"-> {'PASS' if not badd and not ddec else 'FAIL'}"); ok &= not badd and not ddec
    eqa = " ".join(re.search(r"\\begin\{equation\}\\label\{eq:action\}(.*?)\\end\{equation\}", body, re.S).group(1).split())
    eqh = " ".join(re.search(r"\\begin\{equation\}\\label\{eq:hilbert\}(.*?)\\end\{equation\}", body, re.S).group(1).split())
    def at_pin(path): return subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{path}"], capture_output=True, text=True).stdout.replace("`", "")
    var_src = at_pin("fable_independent_2026/lean_2026/BHS1/Variations.lean")
    r8 = " ".join(at_pin("closure_2026_12_10/BHS1_black_hole_solution/RESULT_A8.md").split())
    cov = at_pin("fable_independent_2026/lean_2026/BHS1/Covariant.lean")
    hdefs = at_pin("closure_2026_12_11/HIL1_hilbert_variation/HIL1_Defs.lean")
    rec_ok = (REC_DENSITY in var_src and REC_GRAV in r8 and REC_LEH in hdefs and REC_DS in hdefs and
              "R_bc = d_a Gam^a_bc - d_c Gam^a_ba + Gam^a_ae Gam^e_bc - Gam^a_ce Gam^e_ba" in cov)
    a4e = eqa == " ".join(ACTION_EQ.split()) and eqh == " ".join(HILB_EQ.split()) and rec_ok
    P(f"A4e the action and Hilbert's variation as typed equal the fixed forms ({eqa == ' '.join(ACTION_EQ.split())}, {eqh == ' '.join(HILB_EQ.split())}); "
      f"the record's matter density, gravity action, Ricci formula and HIL1's LEH and dS definitions present at the pin ({rec_ok}): {'PASS' if a4e else 'FAIL'}")
    ok &= a4e
    b = open(os.path.join(HERE, "BHN1v2_build.out")).read()
    m = re.findall(r"md5 (\w+); warnings (\d+)", b); a5 = b.strip().endswith("BUILD: FINAL") and len({x for x, _ in m}) == 1 and all(w == "0" for _, w in m)
    P(f"A5 build: {'PASS' if a5 else 'FAIL'} ({m})"); ok &= a5
    def dirty(s):
        return ("/" + "Users/" in s or "/" + "private/" in s or re.search("carl" + "z", s, re.I) or "zimmerman" + "-formula" in s.lower()
                or "git" + "hub.com/" in s.lower().replace("git" + "hub.com/leanprover", "") or re.search(r"[\w.]+@[\w-]+\.[a-z]{2,}", s.replace("noreply@anthropic.com", "")))
    hits = []
    for dp, _, fn in os.walk(HERE):
        for n in sorted(fn):
            if n.endswith((".py", ".tex", ".json", ".md", ".txt", ".out", ".lean")) and dirty(open(os.path.join(dp, n), errors="ignore").read()):
                hits.append(os.path.relpath(os.path.join(dp, n), HERE))
    with zipfile.ZipFile(ZIPP) as z:
        for n in z.namelist():
            if dirty(z.read(n).decode("utf-8", "ignore")): hits.append("archive:" + n)
    if dirty(pdf_text()): hits.append("PDF text")
    word = "own" + "er"
    prose = [n for n in sorted(os.listdir(HERE)) if n.endswith((".tex", ".md", ".py", ".json", ".txt")) and n != "BHN1v2_publish.py"
             and re.search(r"\b" + word + r"\b", open(os.path.join(HERE, n), errors="ignore").read().replace("--" + word + "-permission-recorded", ""), re.I)]
    P(f"A6 hygiene (kit files, archive members, PDF text): {hits or 'clean'}; proprietor word in kit prose: {prose or 'none'} -> "
      f"{'PASS' if not hits and not prose else 'FAIL'}"); ok &= not hits and not prose
    flat = pdf_text()
    keys = ["bh_exact", "bh_5c", "bh_4d", "bh_law", "w_a5", "a5_dom", "a5_no_palais", "w_a6", "a6_novc", "w_a7", "w_a8",
            "w_a10", "cr_arxiv", "cr_date", "cr_pages", "a8_lam", "a8_norm", "a8_sign", "d52", "d52_fetch", "w_hil", "w_feq",
            "w_bhw", "pnf_word", "drv_r1", "drv_r2", "drv22_word", "drv22_flag", "drv_counts", "s_open_names", "t_fails",
            "t_nd_names", "t_letter", "kappa", "share", "a0_can", "a0_alt", "lean_tc", "mathlib_rev", "fcn_doi", "v1_doi",
            "v1_pin", "k_ok"]
    words = [V(k) for k in keys] + [f"({V(k)})" for k in ("eq_sh", "eq_sh2", "eq_split", "eq_riem", "eq_stokes", "eq_detg", "eq_hilb", "eq_fd", "eq_typo")]
    words += [f"{V('t_pass')} PASSES / {V('t_fail')} FAILS ({V('t_fails')}) / {V('t_nd')} NOT DECIDED ({V('t_nd_names')}) / {V('t_nogo')} NO-GO (G0b)"]
    words += ["adopts nothing and changes no gate word", "not peer reviewed", "never pooled", "gravitating field component",
              "No statement is cited as a premise", "Correction to version 1", "held only the zero variation"]
    rawt = pdf_text(raw=True)   # reading order of the content stream: the layout mode can move a word past a tall inline formula
    def present(w): return any(norm(w) in t or sq(norm(w).replace("e-1", "10-1")) in sq(t) for t in (flat, rawt))
    miss = [w for w in words if not present(w)]
    P(f"A7 {len(words)} record words, equation numbers, decision words and the tally present in the PDF text: {'PASS' if not miss else 'FAIL ' + str(miss)}")
    ok &= not miss
    hashes = sorted(set(re.findall(r"\b[0-9a-f]{10}\b", tex)) | {V(k) for k in F if k.startswith("c_")} | {pin, V("v1_pin")})
    badh = [h for h in hashes if subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", h, pin], capture_output=True).returncode]
    P(f"A8 {len(hashes)} commit hashes (typed and read) ancestors of the pin: {'PASS' if not badh else 'FAIL ' + str(badh)}"); ok &= not badh
    meta = json.load(open(os.path.join(HERE, "BHN1v2_zenodo_metadata.json")))["metadata"]; desc = meta["description"]
    want = [V("a0_can"), V("a0_alt"), f"kappa = {V('kappa')}", V("share"), V("cr_arxiv"), f"({V('eq_hilb')})", V("drv22_word"),
            V("drv_counts"), V("fcn_doi"), V("v1_doi"), V("t_letter"),
            f"{V('t_pass')} PASSES / {V('t_fail')} FAILS ({V('t_fails')}) / {V('t_nd')} NOT DECIDED / {V('t_nogo')} NO-GO",
            "HIL1.total_action_stationary", "HIL1.hilbert_variation", "BHW1.wide_total_stationary", "HIL1.varOK_trivial",
            "sds_einstein", "stealth_covariant", "Sg_line", "W_abs", "No statement is cited as a premise",
            "not peer reviewed", "adopts nothing and changes no gate word", "Footings never pooled"]
    a9 = [w for w in want if w not in desc]
    nums = re.findall(r"(?<![\w.])[+-]?\d+(?:\.\d+)?(?:e-\d+)?",
                      re.sub(r"10\.5281/zenodo\.\d+|\b[A-Z][A-Za-z_]*\d+[A-Za-z0-9_.]*\b|\b\d{4}-\d\d-\d\d\b|s\^-2|Lean 4|Hilbert 1915|"
                             r"gr-qc/\d+v\d|1/\(4K\)|P = 0|[Vv]ersion \d|r > 0|f < 1|0 < f|r = 0|derivative 0", "", desc))
    known = set()
    for k, v in F.items():
        known.add(str(v["value"])); known.update(re.findall(r"[+-]?\d+(?:\.\d+)?(?:e-\d+)?", str(v["value"])))
    strayd = [n for n in nums if n not in known and n.lstrip("+") not in known]
    title_tex = " ".join(re.search(r"\\title\{(.*?)\}\n\\author", tex, re.S).group(1).replace(r"\\[2pt]", " ").split())
    t_ok = title_tex == meta["title"]
    rel = meta.get("related_identifiers", [])
    r_ok = rel == [{"identifier": V("fcn_doi"), "relation": "continues", "scheme": "doi"},
                   {"identifier": V("v1_doi"), "relation": "isNewVersionOf", "scheme": "doi"}] and meta.get("version") == "2.0"
    P(f"A9 description: phrases vs facts {'PASS' if not a9 else 'FAIL ' + str(a9)}; numbers not in any fact: {strayd or 'none'}; "
      f"title equals the note's: {'PASS' if t_ok else 'FAIL ' + repr(title_tex)}; related identifiers (FCN1 continues, version 1 isNewVersionOf) "
      f"and version 2.0: {'PASS' if r_ok else 'FAIL ' + str(rel)}")
    ok &= not a9 and not strayd and t_ok and r_ok
    man = json.load(open(os.path.join(HERE, "BHN1v2_archive_manifest.json")))
    diff = []
    for n, src in man["sources"].items():
        if src.startswith(os.path.relpath(HERE, ROOT) + "/"): continue
        r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{src}"], capture_output=True)
        if r.returncode or hashlib.sha256(r.stdout).hexdigest() != man["archived"][n]: diff.append(src)
    need = ["lean/BHS1/Covariant.lean", "lean/BHS1/Variations.lean", "lean/BHS1/Stationary.lean", "lean/BHS1/R/Stationary.lean",
            "lean/BHS1/R/Witness.lean", "lean/BHS1/RH/Interior.lean", "lean/BHS1_A7_MUTATE.lean", "lean/BHS1_A11_MUTATE.lean",
            "lean/lean-toolchain", "lean/lake-manifest.json", "HIL1_hilbert_variation/HIL1_SdS.lean", "HIL1_hilbert_variation/HIL1_Main.lean",
            "HIL1_hilbert_variation/VERDICT.md", "FEQ1_field_equations/FEQ1_Hole.lean", "BHW1_hole_wide_chart/BHW1.lean",
            "BHW1_hole_wide_chart/VERDICT.md", "BHS1_black_hole_solution/RESULT_A11.md", "PNF1_published_note_fidelity/PNF1_BHN1.md",
            "PNF1_published_note_fidelity/VERDICT.md", "DRV1_derivation_spine/RESULT.md", "BHN1_version_1/BHN1_record.json",
            "BHN1_version_1/BHN1_black_hole_note_2026.tex", "BHN1v2_Cited.lean", "BHN1v2_lean_axioms.out", "BHN1v2_claims.json"]
    need_in = [n for n in need if n not in man["archived"]]
    pdfs = [n for n in zipfile.ZipFile(ZIPP).namelist() if n.lower().endswith(".pdf")]
    P(f"A10 {len(man['archived'])} archive members; record members equal local HEAD's copies: {'PASS' if not diff else 'FAIL ' + str(diff[:8])}; "
      f"needed members: {'PASS' if not need_in else 'FAIL ' + str(need_in)}; PDF members: {pdfs or 'none'}")
    ok &= not diff and not need_in and not pdfs
    I = lambda k: int(V(k))
    cited = cited_names(); ax = axiom_map()
    notstd = [n for n in cited if ax.get(n) not in (STD, "none")]
    tw_a, tw_b = map(int, V("k_twins").split("/")); c_a, c_b = map(int, V("k_ctrls").split("/"))
    a11 = (V("k_ok") == "BHN1v2 LEAN BUILD OK" and V("k_pin") == pin and I("k_cited") == len(cited) and I("k_std") + I("k_none") == len(cited)
           and not notstd and tw_a == tw_b and tw_b >= 3 and c_a == c_b and c_b >= 1 and I("k_modok") == I("k_mods")
           and I("n11_std") == I("n11_lines") and I("n11_sorry") == 0 and I("n11_mut_err") >= 1
           and I("hil_std") == I("hil_ax") and I("bhw_ax") == I("bhw_ax_lines"))
    P(f"A11 Lean rebuild at {V('k_pin')}: {V('k_ok')}; {V('k_modok')}/{V('k_mods')} modules exit 0; cited {len(cited)}: standard {V('k_std')}, "
      f"none {V('k_none')}, other {notstd or 'none'}; twins {V('k_twins')} fail, controls {V('k_ctrls')} compile; lanes: A11 "
      f"{V('n11_std')}/{V('n11_lines')} standard, sorryAx {V('n11_sorry')}, twin errors {V('n11_mut_err')}; HIL1 {V('hil_std')}/{V('hil_ax')}; "
      f"BHW1 {V('bhw_ax')}/{V('bhw_ax_lines')} -> {'PASS' if a11 else 'FAIL'}")
    ok &= a11
    names = [n.replace(r"\_", "_") for n in re.findall(r"\\lean\{([^}]+)\}", tex)]
    corr, rest, cm = split_correction(tex)
    in_rest = {n.replace(r"\_", "_") for n in re.findall(r"\\lean\{([^}]+)\}", rest)}
    last = {}
    for c in cited: last.setdefault(c.split(".")[-1], []).append(c)
    unres = []
    for n in sorted(set(names)):
        if n in cited: continue
        if n in ("BHS1.A5", "BHS1.A6", "BHS1.A7"): continue                      # namespace names
        if len(last.get(n, [])) != 1: unres.append(f"{n} ({'ambiguous: ' + str(last[n]) if n in last else 'not cited'})")
    zero = set(claims["zero_class"])
    def full(n): return n if n in cited else (last[n][0] if len(last.get(n, [])) == 1 else n)
    zero_out = sorted({n for n in in_rest if full(n) in zero})
    P(f"A12 {len(set(names))} Lean names typed with \\lean{{}}: unresolved or ambiguous {unres or 'none'}; zero-class names outside the "
      f"correction: {zero_out or 'none'} -> {'PASS' if not unres and not zero_out else 'FAIL'}")
    ok &= not unres and not zero_out
    page1 = pdf_text(1, 1)
    abstract = page1.split("Abstract", 1)[-1].split("Correction to version", 1)[0]
    limits_pdf = {"chart domains only": "Chart domains only: r > 0 with 0 < f < 1, off the axis" in abstract,
                  "wide chart": "wider chart r > 0 with f < 1, off the axis" in abstract,
                  "r = 0, axis, bifurcation sphere": "nothing is proved at r = 0, on the axis or at the bifurcation sphere" in abstract,
                  "stealth = GR metric, no new observable": "no new black-hole observable is claimed" in abstract,
                  "P = 0 only, no perturbations or stability": "no perturbations and no stability" in abstract,
                  "fitted": all(present_in(abstract, w) for w in (V("kappa"), V("share"), "FITTED")),
                  "spine and S18": present_in(abstract, V("drv22_word")) and "S18 stays OPEN in the counts" in abstract,
                  "four failing gates": present_in(abstract, V("t_fails")),
                  "version 1 named": present_in(abstract, V("v1_doi")) and "held only the zero variation" in abstract}
    d = " ".join(desc.split())
    limits_desc = {"chart domains only": "Chart domains only: r > 0 with 0 < f < 1, off the axis, and the wider chart r > 0 with f < 1, off the axis; nothing is proved at r = 0, on the axis or at the bifurcation sphere" in d,
                   "no new observable": "no new black-hole observable is claimed" in d, "no perturbations": "no perturbations and no stability" in d,
                   "fitted": "FITTED, not derived" in d, "counts": V("drv_counts") in d, "failing gates": V("t_fails") in d}
    a13 = all(limits_pdf.values()) and all(limits_desc.values())
    P(f"A13 limits in the abstract (page 1): {[k for k, v in limits_pdf.items() if not v] or 'all'} present; in the description: "
      f"{[k for k, v in limits_desc.items() if not v] or 'all'} present -> {'PASS' if a13 else 'FAIL'}"); ok &= a13
    disc_pdf = "Carroll has no connection to this work" in flat and "cited for this textbook result of general relativity only" in flat
    disc_abs = "Carroll is cited for that textbook result of general relativity only; he has no connection to this work" in abstract
    disc_desc = "Carroll is cited for that textbook result of general relativity only and has no connection to this work" in d
    endorse = [m.group(0) for m in re.finditer(r".{0,40}endors.{0,20}", flat + " " + d, re.I) if not re.search(r"\b(not|nothing|no)\b", m.group(0), re.I)]
    d52 = present(V("d52")) and "the equation numbers come from the lead's reading of a copy of the PDF" in flat and "lead's reading" in d
    decfiles = [n for n in os.listdir(HERE) if "DECISION" in n.upper()]
    a14 = disc_pdf and disc_abs and disc_desc and not endorse and d52 and not decfiles
    P(f"A14 Carroll disclaimer in the PDF {disc_pdf}, the abstract {disc_abs} and the description {disc_desc}; 'endorse' not negated: "
      f"{endorse or 'none'}; D52 stated {d52}; decision files in the kit folder: {decfiles or 'none'} -> {'PASS' if a14 else 'FAIL'}")
    ok &= a14
    bad15, miss15, need, first, second = a15(claims, tex, pin)
    P(f"A15 PNF1's STRONGER IN PROSE entries for version 1 read at the pin: {len(first)} first reading + {len(second)} second reading "
      f"= {len(need)}; covered by the map: {'all' if not miss15 else 'MISSING ' + str(miss15)}; {len(claims['entries'])} map entries, "
      f"problems: {bad15 or 'none'} -> {'PASS' if not bad15 and not miss15 else 'FAIL'}")
    ok &= not bad15 and not miss15
    first_sec = tex.find(r"\section{")
    corr_ok = (cm is not None and cm.start() < first_sec and r"\fact{v1_doi}" in corr and "held only the zero variation" in ws(corr)
               and "true as written" in ws(corr) and r"HIL1.varOK\_trivial" in corr and r"BHS1.A11.varOK\_nonvacuous" in corr
               and r"HIL1.total\_action\_stationary" in corr)
    P(f"A16 correction block before the first section, naming version 1, the zero class, 'true as written', the vacuity theorem and a "
      f"non-zero witness: {'PASS' if corr_ok else 'FAIL'}")
    ok &= corr_ok
    P(f"\nAUDIT: {'PASS' if ok else 'FAIL'}")
    open(os.path.join(HERE, "BHN1v2_audit.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
