#!/usr/bin/env python3
"""BHN1 audit (DRAFT, NOT PUBLISHED; adapted from FCN1_audit.py). Checks:
 A1 facts re-read from git at the pin equal BHN1_facts.json (every value);
 A2 every \\fact{key} in the .tex exists, and every fact is used (report);
 A3 no decimal number typed in the body (before the References) outside \\fact{}, \\path{}, \\url{}, \\texttt{}, \\lean{};
 A4 every other number typed in the body is a structural token on a stated allow-list (ids, dates, years, layout),
    or equals a fact's value; integers inside inline math (A4m) and display math (A4d) are in a structural set and
    display math has no decimal; the action and the cited premise as typed are fixed strings, and the record's own
    ASCII forms of the matter density and the gravity action are present at the pin (A4e);
 A5 the build log ends BUILD: FINAL with 0 warnings and both md5 equal;
 A6 hygiene: no home path, e-mail address or repository URL in any kit file or archive member; the word for a
    repository's proprietor is absent from the kit's prose files (the publish script's flag name is exempt);
 A7 the record's words, the decision words and the gate tally are in the PDF text;
 A8 every commit hash typed in the .tex or read as a fact exists and is an ancestor of the pin;
 A9 the Zenodo description: required phrases equal facts; every number in it equals a fact; its title equals the
    note's; its related identifier is FCN1's DOI read as a fact, relation "continues";
 A10 every archived record member equals the copy committed at local HEAD (what the publish gate checks), and the
    Lean sources, the axiom output, the MUTATE twin and its output, BHS1's A5-A8 results and DRV1's result are members;
    no PDF is a member;
 A11 the spine's counts sum to its rows and equal A19's compact count; every axiom line is standard and sorryAx is
    absent; the build exited 0 and the twin exited 1 with errors; every key theorem named in the note is printed in
    the axiom output;
 A12 every Lean name the note types with \\lean{} is declared in a Lean source archived at the pin;
 A13 the limits are in the abstract (PDF page 1) and in the Zenodo description;
 A14 the citation: the disclaimer on Carroll is in the PDF and the description, "endorse" appears only negated, D52 is
    stated, and no decision file sits in the kit folder.
  --twin: copies the facts, changes one value, and checks A1 catches it (exit 0 if caught).
Writes BHN1_audit.out (or BHN1_audit_twin.out). Reads no network. kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED.
Footings never pooled. Adopts nothing; changes no gate word."""
import hashlib, json, os, re, shutil, subprocess, sys, tempfile, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = os.path.join(HERE, "BHN1_black_hole_note_2026.tex"); PDF = TEX[:-4] + ".pdf"
ZIPP = os.path.join(HERE, "BHN1_archive_2026.zip")
out = []
def P(s): print(s, flush=True); out.append(s)


def reread(pin, dest):
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "BHN1_sources.py"), pin], capture_output=True, text=True)
    if r.returncode: sys.exit("sources failed: " + r.stdout + r.stderr)
    shutil.copy(os.path.join(HERE, "BHN1_facts.json"), dest)


def a1(facts_path):
    F = json.load(open(facts_path)); pin = F["pin"]
    tmp = tempfile.mkdtemp(); keep = os.path.join(tmp, "keep.json"); shutil.copy(os.path.join(HERE, "BHN1_facts.json"), keep)
    fresh = os.path.join(tmp, "fresh.json"); reread(pin, fresh); shutil.copy(keep, os.path.join(HERE, "BHN1_facts.json"))
    G = json.load(open(fresh))["facts"]; bad = [k for k in F["facts"] if F["facts"][k]["value"] != G.get(k, {}).get("value")]
    bad += [k for k in G if k not in F["facts"]]
    return bad, pin


# A4: structural tokens that may carry digits in the body, each with its reason
ALLOW = [
    (r"\\begin\{equation\}.*?\\end\{equation\}", "display math, checked in A4d and A4e"),
    (r"\\\[.*?\\\]", "display math, checked in A4d"),
    (r"\$[^$]*\$", "inline math (symbols); its integers are checked in A4m"),
    (r"\b[0-9a-f]{10}\b", "commit hash, checked in A8"),
    (r"\b\d{4}-\d\d-\d\d[a-z]?\b", "decision date"),
    (r"Lean~4", "software name"),
    (r"Reading[~ ]\d", "the record's reading names (Reading 1, Reading 2)"),
    (r"[Rr]ules?~\d", "the record's rule names (rule 6)"),
    (r"\b[A-Z][A-Za-z_\\]*\d+[A-Za-z0-9_]*\b", "lane, addendum, departure, row or gate id (BHS1, A8, D41, S18, G0b)"),
    (r"(?<=[A-Za-z.}] )(?:19|20)\d\d\b|\((?:19|20)\d\d\)", "literature year"),
    (r"\[\d+pt\]|\\itemsep\d+pt|p\{\d+(?:\.\d+)?cm\}|\{\d+pt\}|\{0\.\d+\\textwidth\}|\{-?\d+pt\}", "layout lengths"),
]
MATH_INTS = {"0", "1", "2", "3", "4"}   # exponents and structural factors (d^4x, r^2, 1/(4K), Lambda r^2/3, 1/2)
ACTION_EQ = (r"S_A=\int d^4x\,\sqrt{-g}\,\Big[\frac{R-2\Lambda}{4K}+\frac{\mu_K^2\,(Q-1)^2}{2K}+P\!\cdot\!A-W(K|P|)"
             r"-\gamma_L\,F(\Pi)+\lambda\,n\!\cdot\!P\Big],")
HILB_EQ = (r"\delta S_{\rm grav}=\int d^4x\,\sum_{m,n}\frac{\sqrt{-g}\,\big(R_{mn}-\tfrac12Rg_{mn}+\Lambda g_{mn}\big)}{4K}\,\delta g^{mn},"
           r" \qquad S_{\rm grav}=\int d^4x\,\sqrt{-g}\,\frac{R-2\Lambda}{4K}.")
REC_DENSITY = "L_m = sqrt(-g) [ mu^2 (Q-1)^2/(2K) + P.A - W(K|P|) - gam F(Pi) + lambda n.P ]"
REC_GRAV = "gravity action int sqrt(-g)(R - 2 Lam)/(4K)"
REC_RICCI = "Ric b c = d_a Gam^a_bc - d_c Gam^a_ba + Gam^a_ae Gam^e_bc - Gam^a_ce Gam^e_ba"
KEY_THMS = ["sds_einstein", "stealth_covariant", "Q_one", "Acc_zero", "sds_free_fall", "Sg_line", "det_line", "W_abs",
            "ELg_value", "ELP_zero", "ELT_zero", "ELlam_zero", "div_identity", "stealth_solves_A_hilbert",
            "first_var_line", "chart_identity", "div_integral_zero", "matter_first_variation_zero", "action_hasDeriv",
            "stealth_action_stationary"]


def strip_body(body):
    body = re.sub(r"\\t?frac(\d)(\d)", r"\\frac{\1}{\2}", body)     # \tfrac12 is 1/2, two structural digits
    return re.sub(r"\\(fact|path|url|texttt|lean|ref|label|eqref)\{[^}]*\}", "", body)


def pdf_text(first=None, last=None):
    a = ["pdftotext"] + (["-f", str(first), "-l", str(last)] if first else []) + [PDF, "-"]
    txt = subprocess.run(a, capture_output=True, text=True).stdout
    txt = re.sub(r"\n\d+\n+\f", "\n", txt)
    return " ".join(txt.split()).replace("- ", "-").replace("\u2019", "'").replace("\u201c", '"').replace("\u201d", '"') \
        .replace("\ufb03", "ffi").replace("\ufb01", "fi").replace("\ufb00", "ff").replace("\ufb02", "fl")


def norm(w):
    return " ".join(w.replace("\u2019", "'").replace("<=", "\u2264").replace(">=", "\u2265").replace("!=", "6=")
                    .replace("^", "").replace("->", "\u2192").split())


def sq(t): return re.sub(r"[\s\-\u2013\u2212\u00d7'\"`\u2018\u2019\u201c\u201d]", "", t)


def names_zip(p):
    with zipfile.ZipFile(p) as z: return z.namelist()


def main():
    F = json.load(open(os.path.join(HERE, "BHN1_facts.json")))["facts"]
    if "--twin" in sys.argv:
        tmp = tempfile.mkdtemp(); t = os.path.join(tmp, "twin.json"); D = json.load(open(os.path.join(HERE, "BHN1_facts.json")))
        D["facts"]["eq_hilb"]["value"] = "4.67"; json.dump(D, open(t, "w"))
        bad, _ = a1(t); caught = "eq_hilb" in bad
        P(f"TWIN: Carroll's equation number for Hilbert's variation changed to 4.67 -> A1 {'CAUGHT' if caught else 'NOT CAUGHT'} ({bad})")
        open(os.path.join(HERE, "BHN1_audit_twin.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if caught else 1)
    ok = True; V = lambda k: F[k]["value"]
    bad, pin = a1(os.path.join(HERE, "BHN1_facts.json"))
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
    rec_ok = REC_DENSITY in var_src and REC_GRAV in r8 and "R_bc = d_a Gam^a_bc - d_c Gam^a_ba + Gam^a_ae Gam^e_bc - Gam^a_ce Gam^e_ba" in cov
    a4e = eqa == " ".join(ACTION_EQ.split()) and eqh == " ".join(HILB_EQ.split()) and rec_ok
    P(f"A4e the action and the cited premise as typed equal the fixed forms ({eqa == ' '.join(ACTION_EQ.split())}, {eqh == ' '.join(HILB_EQ.split())}); "
      f"the record's density {REC_DENSITY!r}, gravity action {REC_GRAV!r} and Ricci formula present at the pin ({rec_ok}): {'PASS' if a4e else 'FAIL'}")
    ok &= a4e
    b = open(os.path.join(HERE, "BHN1_build.out")).read()
    m = re.findall(r"md5 (\w+); warnings (\d+)", b); a5 = b.strip().endswith("BUILD: FINAL") and len({x for x, _ in m}) == 1 and all(w == "0" for _, w in m)
    P(f"A5 build: {'PASS' if a5 else 'FAIL'} ({m})"); ok &= a5
    def dirty(s):
        return ("/" + "Users/" in s or "/" + "private/" in s or re.search("carl" + "z", s, re.I) or "zimmerman" + "-formula" in s.lower()
                or "git" + "hub.com/" in s.lower() or re.search(r"[\w.]+@[\w-]+\.[a-z]{2,}", s.replace("noreply@anthropic.com", "")))
    hits = []
    for n in sorted(os.listdir(HERE)):
        if n.endswith((".py", ".tex", ".json", ".md", ".txt", ".out")) and dirty(open(os.path.join(HERE, n), errors="ignore").read()): hits.append(n)
    with zipfile.ZipFile(ZIPP) as z:
        for n in z.namelist():
            if dirty(z.read(n).decode("utf-8", "ignore")): hits.append("archive:" + n)
    if dirty(pdf_text()): hits.append("PDF text")
    word = "own" + "er"
    prose = [n for n in sorted(os.listdir(HERE)) if n.endswith((".tex", ".md", ".py", ".json", ".txt")) and n != "BHN1_publish.py"
             and re.search(r"\b" + word + r"\b", open(os.path.join(HERE, n), errors="ignore").read().replace("--" + word + "-permission-recorded", ""), re.I)]
    P(f"A6 hygiene (kit files, archive members, PDF text): {hits or 'clean'}; proprietor word in kit prose: {prose or 'none'} -> "
      f"{'PASS' if not hits and not prose else 'FAIL'}"); ok &= not hits and not prose
    flat = pdf_text()
    keys = ["bh_exact", "bh_5c", "bh_4d", "bh_law", "w_a5", "a5_dom", "a5_no_palais", "w_a6", "a6_novc", "w_a7", "a7_guess",
            "w_a8", "a8_s18", "a8_ext", "a8_guess", "cr_arxiv", "cr_date", "cr_pages", "a8_var", "a8_ident", "a8_lam", "a8_norm",
            "a8_sign", "a8_nothing", "a8_matter", "d52", "d52_fetch", "d52_ch3", "drv_word", "drv_counts", "drv_r1", "drv_r1_why",
            "drv_r2", "drv_r2_loc", "drv_cond", "drv_scope", "drv_hor", "drv_check", "s_open_names", "t_fails", "t_nd_names",
            "t_letter", "kappa", "share", "a0_can", "a0_alt", "lean_tc", "mathlib_rev", "fcn_doi", "bld_ok"]
    words = [V(k) for k in keys] + [f"({V(k)})" for k in ("eq_sh", "eq_sh2", "eq_split", "eq_riem", "eq_stokes", "eq_detg", "eq_hilb", "eq_fd", "eq_typo")]
    words += [f"{V('t_pass')} PASSES / {V('t_fail')} FAILS ({V('t_fails')}) / {V('t_nd')} NOT DECIDED ({V('t_nd_names')}) / {V('t_nogo')} NO-GO (G0b)"]
    words += ["adopts nothing and changes no gate word", "not peer reviewed", "never pooled", "gravitating field component"]
    def present(w): return norm(w) in flat or sq(norm(w).replace("e-1", "10-1")) in sq(flat)
    miss = [w for w in words if not present(w)]
    P(f"A7 {len(words)} record words, equation numbers, decision words and the tally present in the PDF text: {'PASS' if not miss else 'FAIL ' + str(miss)}")
    ok &= not miss
    hashes = sorted(set(re.findall(r"\b[0-9a-f]{10}\b", tex)) | {V(k) for k in F if k.startswith("c_")} | {pin})
    badh = [h for h in hashes if subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", h, pin], capture_output=True).returncode]
    P(f"A8 {len(hashes)} commit hashes (typed and read) ancestors of the pin: {'PASS' if not badh else 'FAIL ' + str(badh)}"); ok &= not badh
    meta = json.load(open(os.path.join(HERE, "BHN1_zenodo_metadata.json")))["metadata"]; desc = meta["description"]
    want = [V("a0_can"), V("a0_alt"), f"kappa = {V('kappa')}", V("share"), V("w_a8"), V("cr_arxiv"), f"({V('eq_hilb')})", V("drv_word"),
            V("drv_counts"), V("drv_r1"), V("drv_r2"), V("fcn_doi"), V("t_letter"),
            f"{V('t_pass')} PASSES / {V('t_fail')} FAILS ({V('t_fails')}) / {V('t_nd')} NOT DECIDED / {V('t_nogo')} NO-GO",
            "stealth_action_stationary", "sds_einstein", "stealth_covariant", "Sg_line", "W_abs", "HilbertIntegrated",
            "not peer reviewed", "adopts nothing and changes no gate word", "Footings never pooled"]
    a9 = [w for w in want if w not in desc]
    nums = re.findall(r"(?<![\w.])[+-]?\d+(?:\.\d+)?(?:e-\d+)?",
                      re.sub(r"10\.5281/zenodo\.\d+|\b[A-Z][A-Za-z_]*\d+[A-Za-z0-9_]*\b|\b\d{4}-\d\d-\d\d\b|s\^-2|Lean 4|Hilbert 1915|"
                             r"gr-qc/\d+v\d|1/\(4K\)|P = 0|\(Reading \d[,)]", "", desc))
    known = set()
    for k, v in F.items():
        known.add(str(v["value"])); known.update(re.findall(r"[+-]?\d+(?:\.\d+)?(?:e-\d+)?", str(v["value"])))
    strayd = [n for n in nums if n not in known and n.lstrip("+") not in known]
    title_tex = " ".join(re.search(r"\\title\{(.*?)\}\n\\author", tex, re.S).group(1).replace(r"\\[2pt]", " ").split())
    t_ok = title_tex == meta["title"]
    rel = meta.get("related_identifiers", [])
    r_ok = rel == [{"identifier": V("fcn_doi"), "relation": "continues", "scheme": "doi"}]
    P(f"A9 description: phrases vs facts {'PASS' if not a9 else 'FAIL ' + str(a9)}; numbers not in any fact: {strayd or 'none'}; "
      f"title equals the note's: {'PASS' if t_ok else 'FAIL ' + repr(title_tex)}; related identifier FCN1 continues: {'PASS' if r_ok else 'FAIL ' + str(rel)}")
    ok &= not a9 and not strayd and t_ok and r_ok
    man = json.load(open(os.path.join(HERE, "BHN1_archive_manifest.json")))
    diff = []
    for n, src in man["sources"].items():
        if src.startswith(os.path.relpath(HERE, ROOT) + "/"): continue
        r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{src}"], capture_output=True)
        if r.returncode or hashlib.sha256(r.stdout).hexdigest() != man["archived"][n]: diff.append(src)
    need = ["lean/BHS1.lean", "lean/BHS1/Covariant.lean", "lean/BHS1/Variations.lean", "lean/BHS1/Stationary.lean", "lean/BHS1_Axioms.lean",
            "lean/BHS1_A7_MUTATE.lean", "lean/lean-toolchain", "BHS1_black_hole_solution/bhs1_axioms.out",
            "BHS1_black_hole_solution/bhs1_a8_mutate_lean.out", "BHS1_black_hole_solution/bhs1_a8_build.out",
            "BHS1_black_hole_solution/RESULT.md", "BHS1_black_hole_solution/RESULT_A5.md", "BHS1_black_hole_solution/RESULT_A6.md",
            "BHS1_black_hole_solution/RESULT_A7.md", "BHS1_black_hole_solution/RESULT_A8.md", "BHS1_black_hole_solution/FROZEN_CRITERIA_A8.md",
            "BHS1_black_hole_solution/DEPARTURES.md", "DRV1_derivation_spine/RESULT.md", "DRV1_derivation_spine/FROZEN_CRITERIA_A19.md",
            "decisions/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md", "FCN1_published_note/FCN1_record.json"]
    need_in = all(n in man["archived"] for n in need)
    pdfs = [n for n in names_zip(ZIPP) if n.lower().endswith(".pdf")]
    P(f"A10 {len(man['archived'])} archive members; record members equal local HEAD's copies: {'PASS' if not diff else 'FAIL ' + str(diff)}; "
      f"Lean sources, axiom output, twin, results, DRV1 and decision archived: {'PASS' if need_in else 'FAIL'}; PDF members: {pdfs or 'none'}")
    ok &= not diff and need_in and not pdfs
    I = lambda k: int(V(k))
    ssum = sum(I(k) for k in ("s_proved", "s_disc", "s_cwn", "s_post", "s_fit", "s_open"))
    a11s = ssum == I("s_rows") and V("drv_counts") == f"{V('s_proved')} / {V('s_disc')} / {V('s_cwn')} / {V('s_post')} / {V('s_fit')} / {V('s_open')} OPEN; S18 OPEN"
    a11l = I("n_std") == I("n_axlines") and I("n_sorry") == 0 and I("bld_exit") == 0 and I("mut_exit") == 1 and I("n_mut_err") >= 1
    axo = at_pin("closure_2026_12_10/BHS1_black_hole_solution/bhs1_axioms.out")
    noprint = [t for t in KEY_THMS if not re.search(r"^'BHS1\.A\d\." + re.escape(t) + r"' depends on axioms: \[propext, Classical\.choice, Quot\.sound\]$", axo, re.M)]
    P(f"A11 spine {ssum} = {V('s_rows')} rows and A19's count {V('drv_counts')!r}: {'PASS' if a11s else 'FAIL'}; axiom lines {V('n_std')} standard of "
      f"{V('n_axlines')}, sorryAx {V('n_sorry')}, build exit {V('bld_exit')}, twin exit {V('mut_exit')} with {V('n_mut_err')} errors: "
      f"{'PASS' if a11l else 'FAIL'}; {len(KEY_THMS)} key theorems printed with standard axioms: {'PASS' if not noprint else 'FAIL ' + str(noprint)}")
    ok &= a11s and a11l and not noprint
    names = sorted(set(n.replace(r"\_", "_") for n in re.findall(r"\\lean\{([^}]+)\}", tex)))
    src = ""
    with zipfile.ZipFile(ZIPP) as z:
        for n in z.namelist():
            if n.endswith(".lean") and "MUTATE" not in n: src += z.read(n).decode("utf-8", "ignore") + "\n"
    decl = r"(?m)^\s*(?:@\[[^\]]*\]\s*)?(?:private\s+|protected\s+|noncomputable\s+)*(?:theorem|lemma|def|structure|abbrev|class|instance)\s+(?:[\w.']*\.)?"
    nolean = [n for n in names if not (re.search(decl + re.escape(n.split(".")[-1]) + r"(?![\w'])", src) or
                                       (n.startswith("BHS1.") and re.search(r"(?m)^namespace " + re.escape(n) + r"$", src)) or
                                       (n == "hsym" and re.search(r"\(hsym : ∀ a b x, δ\.G a b x = δ\.G b a x\)", src)))]
    P(f"A12 {len(names)} Lean names typed with \\lean{{}} declared in the archived Lean sources: {'PASS' if not nolean else 'FAIL ' + str(nolean)}")
    ok &= not nolean
    page1 = pdf_text(1, 1)
    abstract = page1.split("Abstract", 1)[-1].split("What is claimed", 1)[0]
    limits_pdf = {"chart domain only": "chart domain only, r > 0 with 0 < f < 1, off the axis" in abstract, "between the horizons, off the axis": "between the horizons, off the axis" in abstract,
                  "horizon and interior not covered": "the horizon and the interior are not covered" in abstract,
                  "stealth = GR metric, no new observable": "no new black-hole observable is claimed" in abstract,
                  "P = 0 only, no perturbations or stability": "no perturbations and no stability" in abstract,
                  "fitted": all(present_in(abstract, w) for w in (V("kappa"), V("share"), "FITTED")),
                  "counts and S18": present_in(abstract, V("drv_counts")) and present_in(abstract, V("drv_r1")),
                  "four failing gates": present_in(abstract, V("t_fails"))}
    d = " ".join(desc.split())
    limits_desc = {"chart domain only": "Chart domain only: r > 0 with 0 < f < 1, off the axis (for Lambda > 0 with both horizons present: between the horizons, off the axis); the horizon and the interior are not covered" in d,
                   "no new observable": "no new black-hole observable is claimed" in d, "no perturbations": "no perturbations and no stability" in d,
                   "fitted": "FITTED, not derived" in d, "counts": V("drv_counts") in d, "failing gates": V("t_fails") in d}
    a13 = all(limits_pdf.values()) and all(limits_desc.values())
    P(f"A13 limits in the abstract (page 1): {[k for k, v in limits_pdf.items() if not v] or 'all'} present; in the description: "
      f"{[k for k, v in limits_desc.items() if not v] or 'all'} present -> {'PASS' if a13 else 'FAIL'}"); ok &= a13
    disc_pdf = "Carroll has no connection to this work" in flat and "cited for that textbook result of general relativity only" in flat
    disc_abs = "Carroll is cited for that textbook result of general relativity only; he has no connection to this work" in abstract
    disc_desc = "Carroll is cited for that textbook result of general relativity only and has no connection to this work" in d
    endorse = [m.group(0) for m in re.finditer(r".{0,40}endors.{0,20}", flat + " " + d, re.I) if not re.search(r"\b(not|nothing|no)\b", m.group(0), re.I)]
    d52 = present(V("d52")) and "the equation numbers come from the lead's reading of a copy of the PDF" in flat and "lead's reading" in d
    decfiles = [n for n in os.listdir(HERE) if "DECISION" in n.upper()]
    a14 = disc_pdf and disc_abs and disc_desc and not endorse and d52 and not decfiles
    P(f"A14 Carroll disclaimer in the PDF {disc_pdf}, the abstract {disc_abs} and the description {disc_desc}; 'endorse' not negated: "
      f"{endorse or 'none'}; D52 stated {d52}; decision files in the kit folder: {decfiles or 'none'} -> {'PASS' if a14 else 'FAIL'}")
    ok &= a14
    P(f"\nAUDIT: {'PASS' if ok else 'FAIL'}")
    open(os.path.join(HERE, "BHN1_audit.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)


def present_in(text, w):
    return norm(w) in text or sq(norm(w)) in sq(text)


if __name__ == "__main__":
    main()
