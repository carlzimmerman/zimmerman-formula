#!/usr/bin/env python3
"""FCN1 audit (DRAFT, NOT PUBLISHED; adapted from SPN1_audit.py). Checks:
 A1 facts re-read from git at the pin equal FCN1_facts.json (every value);
 A2 every \\fact{key} in the .tex exists (EGR1 keys exempt only while the flag is 0), and every fact is used (report);
 A3 no decimal number typed in the body (before the References) outside \\fact{}, \\path{}, \\url{}, \\texttt{}, \\lean{};
 A4 every other number typed in the body is a structural token on a stated allow-list (ids, dates, years, layout),
    or equals a fact's value; integers inside inline math (A4m) and display math (A4d) are in a structural set and
    display math has no decimal; the law's equation as typed is checked against the law read from the record (A4e);
 A5 the build log ends BUILD: FINAL with 0 warnings and both md5 equal;
 A6 hygiene: no home path, e-mail address or repository URL in any kit file or archive member; the word for a
    repository's proprietor is absent from the kit's prose files (the publish script's flag name is exempt, wherever cited);
 A7 the record's words, the decision words and the gate tally (as the decision file states it) are in the PDF text;
 A8 every commit hash typed in the .tex or read as a fact exists and is an ancestor of the pin;
 A9 the Zenodo description: required phrases equal facts; every number in it equals a fact; its title equals the
    note's; its related identifier is SPN1's DOI read as a fact, relation "continues";
 A10 every archived record member equals the copy committed at local HEAD (what the publish gate checks), and the
    chain's files, the decision file and the reader's document are members;
 A11 the premise counts by type sum to the total and equal the record's total, and the printed structure's field
    lines equal the record's top-level and own counts; the spine's counts sum to its rows; the axiom and twin lines
    equal the declarations and twins;
 A12 every Lean name the note types with \\lean{} is declared in a Lean source archived at the pin;
 A13 the EGR1 flag: the PDF carries the EGR1 row and sentence (with its words) exactly when the flag is 1, and the
    archive holds EGR1's folder exactly when the flag is 1.
  --twin: copies the facts, changes one value, and checks A1 catches it (exit 0 if caught).
Writes FCN1_audit.out (or FCN1_audit_twin.out). Reads no network. kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED.
Footings never pooled. Adopts nothing; changes no gate word."""
import collections, hashlib, json, os, re, shutil, subprocess, sys, tempfile, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = os.path.join(HERE, "FCN1_full_chain_note_2026.tex"); PDF = TEX[:-4] + ".pdf"
out = []
def P(s): print(s, flush=True); out.append(s)


def reread(pin, dest):
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "FCN1_sources.py"), pin], capture_output=True, text=True)
    if r.returncode: sys.exit("sources failed: " + r.stdout + r.stderr)
    shutil.copy(os.path.join(HERE, "FCN1_facts.json"), dest)


def a1(facts_path):
    F = json.load(open(facts_path)); pin = F["pin"]
    tmp = tempfile.mkdtemp(); keep = os.path.join(tmp, "keep.json"); shutil.copy(os.path.join(HERE, "FCN1_facts.json"), keep)
    fresh = os.path.join(tmp, "fresh.json"); reread(pin, fresh); shutil.copy(keep, os.path.join(HERE, "FCN1_facts.json"))
    G = json.load(open(fresh))["facts"]; bad = [k for k in F["facts"] if F["facts"][k]["value"] != G.get(k, {}).get("value")]
    bad += [k for k in G if k not in F["facts"]]
    return bad, pin


# A4: structural tokens that may carry digits in the body, each with its reason
ALLOW = [
    (r"\\begin\{equation\}.*?\\end\{equation\}", "display math, checked in A4d and A4e"),
    (r"\$[^$]*\$", "inline math (symbols); its integers are checked in A4m"),
    (r"\b[0-9a-f]{10}\b", "commit hash, checked in A8"),
    (r"\b\d{4}-\d\d-\d\d[a-z]?\b", "decision date"),
    (r"Lean~4", "software name"),
    (r"\\ifnum\\factEGR=1", "the EGR1 flag test"),
    (r"\b[A-Z][A-Za-z_\\]*\d+[A-Za-z0-9_]*\b", "gate, lane, addendum, step, postulate or row id (G10c, FPC1, A16, S2b, P14, R11)"),
    (r"[Rr]ules?~\d(?:~and~\d)?|and~6\b", "the record's rule names (rule 5, rule 6)"),
    (r"(?<=[A-Za-z.}] )(?:19|20)\d\d\b|\((?:19|20)\d\d\)", "literature year"),
    (r"\[\d+pt\]|\\itemsep\d+pt|p\{\d+(?:\.\d+)?cm\}|\{\d+pt\}|\{0\.\d+\\textwidth\}|\{-?\d+pt\}|\\addlinespace\[\d+pt\]", "layout lengths"),
]
MATH_INTS = {"0", "1", "2", "3", "4", "6", "8"}   # exponents and structural factors (a^-6, 8 pi G/3, 4 pi s^2, m = 2/3)
LAW_EQ = (r"g_N=\frac{g^2}{a_0+g}\iff g=\nu\Big(\frac{g_N}{a_0}\Big)g_N,\qquad \nu(y)=\frac{1}{2}+\sqrt{\frac{1}{4}+\frac{1}{y}},"
          r"\qquad a_0=\kappa\,c\,\sqrt{G\rho_{\rm DE}} .")


def strip_body(body):
    return re.sub(r"\\(fact|path|url|texttt|lean|ref|label|eqref)\{[^}]*\}", "", body)


def pdf_text():
    txt = subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout
    txt = re.sub(r"\n\d+\n+\f", "\n", txt)          # page numbers at page breaks
    return " ".join(txt.split()).replace("- ", "-").replace("\u2019", "'").replace("\u201c", '"').replace("\u201d", '"') \
        .replace("\ufb03", "ffi").replace("\ufb01", "fi").replace("\ufb00", "ff").replace("\ufb02", "fl")


def norm(w):   # pdftotext prints <= and >= as symbols, superscripts inline
    return " ".join(w.replace("\u2019", "'").replace("<=", "\u2264").replace(">=", "\u2265").replace("^", "").replace("->", "\u2192").split())


def main():
    F = json.load(open(os.path.join(HERE, "FCN1_facts.json")))["facts"]
    if "--twin" in sys.argv:
        tmp = tempfile.mkdtemp(); t = os.path.join(tmp, "twin.json"); D = json.load(open(os.path.join(HERE, "FCN1_facts.json")))
        D["facts"]["p_principle"]["value"] = "13"; json.dump(D, open(t, "w"))
        bad, _ = a1(t); caught = "p_principle" in bad
        P(f"TWIN: the premise count PRINCIPLE changed to 13 -> A1 {'CAUGHT' if caught else 'NOT CAUGHT'} ({bad})")
        open(os.path.join(HERE, "FCN1_audit_twin.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if caught else 1)
    ok = True; V = lambda k: F[k]["value"]; egr = V("egr_present") == "1"
    bad, pin = a1(os.path.join(HERE, "FCN1_facts.json"))
    P(f"A1 {len(F)} facts re-read at {pin}: {'PASS' if not bad else 'FAIL ' + str(bad)}"); ok &= not bad
    tex = open(TEX).read()
    used = set(re.findall(r"\\fact\{([^}]+)\}", tex)); missing = used - set(F)
    exempt = {k for k in missing if k.startswith(("egr_", "c_egr"))} if not egr else set()
    missing -= exempt; unused = sorted(set(F) - used)
    P(f"A2 macros: {len(used)} used, missing {sorted(missing) or 'none'} (EGR1 keys exempt while the flag is 0: {sorted(exempt) or 'none'}) "
      f"-> {'PASS' if not missing else 'FAIL'}; unused facts (information, read for the audit): {unused or 'none'}")
    ok &= not missing
    body = tex.split(r"\section*{References}")[0].split(r"\begin{document}")[1]
    stripped = re.sub(r"p\{\d+(?:\.\d+)?cm\}|@\{\}", "", strip_body(body))
    nodisp = re.sub(r"\\begin\{equation\}.*?\\end\{equation\}", "", stripped, flags=re.S)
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
    disp = re.findall(r"\\begin\{equation\}(.*?)\\end\{equation\}", strip_body(body), re.S)
    dints = [n for d in disp for n in re.findall(r"\d+", d)]; ddec = [n for d in disp for n in re.findall(r"\d+\.\d+", d)]
    badd = sorted({n for n in dints if n not in MATH_INTS})
    P(f"A4d {len(disp)} display equations: integers {len(dints)}, outside the structural set: {badd or 'none'}; decimals: {ddec or 'none'} "
      f"-> {'PASS' if not badd and not ddec else 'FAIL'}"); ok &= not badd and not ddec
    eq = re.search(r"\\begin\{equation\}\\label\{eq:law\}(.*?)\\end\{equation\}", body, re.S).group(1)
    law_ok = (" ".join(eq.split()) == " ".join(LAW_EQ.split()) and V("law") == "nu(y) = 1/2 + sqrt(1/4 + 1/y)"
              and V("law_g") == "g^2/(a0 + g) = g_N" and V("a0_law") == "a0 = kappa c sqrt(G rho)" and V("mu_def") == "F'(x^2) = x/(1 + x)")
    P(f"A4e the law's equation as typed renders the record's law {V('law_g')!r}, {V('law')!r}, tie {V('a0_law')!r}, mu {V('mu_def')!r}: "
      f"{'PASS' if law_ok else 'FAIL'}"); ok &= law_ok
    b = open(os.path.join(HERE, "FCN1_build.out")).read()
    m = re.findall(r"md5 (\w+); warnings (\d+)", b); a5 = b.strip().endswith("BUILD: FINAL") and len({x for x, _ in m}) == 1 and all(w == "0" for _, w in m)
    P(f"A5 build: {'PASS' if a5 else 'FAIL'} ({m})"); ok &= a5
    def dirty(s):
        return ("/" + "Users/" in s or "/" + "private/" in s or re.search("carl" + "z", s, re.I) or "zimmerman" + "-formula" in s.lower()
                or "git" + "hub.com/" in s.lower() or re.search(r"[\w.]+@[\w-]+\.[a-z]{2,}", s.replace("noreply@anthropic.com", "")))
    hits = []
    for n in sorted(os.listdir(HERE)):
        if n.endswith((".py", ".tex", ".json", ".md", ".txt", ".out")) and dirty(open(os.path.join(HERE, n), errors="ignore").read()): hits.append(n)
    with zipfile.ZipFile(os.path.join(HERE, "FCN1_archive_2026.zip")) as z:
        names = z.namelist()
        for n in names:
            if dirty(z.read(n).decode("utf-8", "ignore")): hits.append("archive:" + n)
    word = "own" + "er"
    prose = [n for n in sorted(os.listdir(HERE)) if n.endswith((".tex", ".md", ".py", ".json", ".txt")) and n != "FCN1_publish.py"
             and re.search(r"\b" + word + r"\b", open(os.path.join(HERE, n), errors="ignore").read().replace("--" + word + "-permission-recorded", ""), re.I)]
    P(f"A6 hygiene (kit files and archive members): {hits or 'clean'}; proprietor word in kit prose: {prose or 'none'} -> "
      f"{'PASS' if not hits and not prose else 'FAIL'}"); ok &= not hits and not prose
    flat = pdf_text()
    keys = ["chain_word", "cond_def", "fix_impl", "fix_gate", "fix_rules", "fix_meas", "fix_vac", "fix_fitted", "seam_text", "out_join",
            "out_stiff", "out_witness", "djn_reading", "w_a9", "w_a10", "a10_scope", "a10_share", "w_a11", "w_a12", "w_a13", "w_a14",
            "w_bh", "w_closed", "ch_link", "ch_cap", "w_bhs_a1", "w_bhs_a4", "s18_word", "drv1_word", "fc_stale", "fitted_list",
            "dec_choice", "dec_541", "dec_g0b", "dec_g0b_why", "dec_g0b_letter", "g0a", "osp1_word", "osp2_word", "djn1_word",
            "djn1_join", "djn1a1_w1", "djn1a1_w2", "djn1_add", "cts_lean", "cts_r11", "cts_capped", "cts_win_can", "cts_win_alt",
            "cts_uncapped", "shl_lean", "shl_rc", "shl_lens", "shl_fold", "shl_member", "tks_lean", "tks_num", "tks_lane", "flk_lean",
            "flk_sym", "flk_fin", "flk_lane", "p1_choice", "shl_ne", "tks_ne", "osp1_door", "osp1_close",
            "osp1_scope", "djn_K", "w_bhs_a5", "a5_prem", "a5_limit", "s18_only", "s18_r2", "s14b_t3", "s14b_r3", "drv1_last", "a11_scope", "s2b_word", "t_letter", "spn_doi", "rdr_title", "mathlib_rev", "lean_tc", "a0_can", "a0_alt", "share", "kappa"]
    words = [V(k) for k in keys]
    words += [f"{V('t_pass')} PASSES / {V('t_fail')} FAILS ({V('t_fails')}) / {V('t_nd')} NOT DECIDED ({V('t_nd_names')}) / {V('t_nogo')} NO-GO (G0b)"]
    words += ["adopts nothing and changes no gate word", "not peer reviewed", "never pooled", "does not say the data favour form B",
              "gravitating field component", "not a derivation of those premises", "closed implication from listed premises"]
    def present(w): return norm(w) in flat or norm(w).replace("e-1", "10-1") in flat
    sq = lambda t: re.sub(r"[\s-]", "", t.replace("\u00d7", "").replace("\u2212", ""))
    miss = [w for w in words if not present(w) and sq(norm(w).replace("e-1", "10-1")) not in sq(flat)]
    P(f"A7 {len(words)} record words, decision words and the tally present in the PDF text: {'PASS' if not miss else 'FAIL ' + str(miss)}")
    ok &= not miss
    hashes = sorted(set(re.findall(r"\b[0-9a-f]{10}\b", tex)) | {V(k) for k in F if k.startswith("c_")})
    badh = [h for h in hashes if subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", h, pin], capture_output=True).returncode]
    P(f"A8 {len(hashes)} commit hashes (typed and read) ancestors of the pin: {'PASS' if not badh else 'FAIL ' + str(badh)}"); ok &= not badh
    meta = json.load(open(os.path.join(HERE, "FCN1_zenodo_metadata.json")))["metadata"]; desc = meta["description"]
    want = [V("chain_word"), V("cond_def"), f"{V('n_fields')} premises", f"{V('n_concl')} conclusions", V("law"), V("a0_can"), V("a0_alt"),
            f"kappa = {V('kappa')}", V("share"), V("seam_text"), V("drv1_word"), V("spn_doi"), V("dec_g0b"),
            f"{V('t_pass')} PASSES / {V('t_fail')} FAILS ({V('t_fails')}) / {V('t_nd')} NOT DECIDED / {V('t_nogo')} NO-GO",
            f"on the letter, {V('t_letter')}", "is the record's", "not part of the Lean chain", f"{V('p_measured')} inputs typed MEASURED",
            "false or unsupported", "the two numbers of rule 6", "written into the static action by definition",
            "hypothesis of one conjunct", "cited, not proved", "in spherical symmetry",
            V("fix_impl"), "not peer reviewed", "adopts nothing and changes no gate word", "Footings never pooled", "does not say the data favour"]
    a9 = [w for w in want if w not in desc]
    nums = re.findall(r"(?<![\w.])[+-]?\d+(?:\.\d+)?(?:e-\d+)?",
                      re.sub(r"\(file [A-Z0-9_.-]+\.md\)|10\.5281/zenodo\.\d+|\b[A-Z][A-Za-z_]*\d+[A-Za-z0-9_]*\b|\b\d{4}-\d\d-\d\d\b|s\^-2|1/2 \+ sqrt\(1/4 \+ 1/y\)|Lean 4|[Rr]ules? \d( and \d)?",
                             "", desc))
    known = set()
    for k, v in F.items():
        known.add(str(v["value"])); known.update(re.findall(r"[+-]?\d+(?:\.\d+)?(?:e-\d+)?", str(v["value"])))
    strayd = [n for n in nums if n not in known and n.lstrip("+") not in known]
    title_tex = " ".join(re.search(r"\\title\{(.*?)\}\n\\author", tex, re.S).group(1).replace(r"\\[2pt]", " ").split())
    t_ok = title_tex == meta["title"]
    rel = meta.get("related_identifiers", [])
    r_ok = rel == [{"identifier": V("spn_doi"), "relation": "continues", "scheme": "doi"}]
    P(f"A9 description: phrases vs facts {'PASS' if not a9 else 'FAIL ' + str(a9)}; numbers not in any fact: {strayd or 'none'}; "
      f"title equals the note's: {'PASS' if t_ok else 'FAIL ' + repr(title_tex)}; related identifier SPN1 continues: {'PASS' if r_ok else 'FAIL ' + str(rel)}")
    ok &= not a9 and not strayd and t_ok and r_ok
    man = json.load(open(os.path.join(HERE, "FCN1_archive_manifest.json")))
    diff = []
    for n, src in man["sources"].items():
        if src.startswith(os.path.relpath(HERE, ROOT) + "/"): continue
        r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{src}"], capture_output=True)
        if r.returncode or hashlib.sha256(r.stdout).hexdigest() != man["archived"][n]: diff.append(src)
    need = ["FPC1_first_principles_chain/FULL_CHAIN.md", "FPC1_first_principles_chain/FPC1_FULL.lean", "FPC1_first_principles_chain/build_full.sh",
            "FPC1_first_principles_chain/fpc1_full_axioms.out", "FPC1_first_principles_chain/fpc1_full_mutate.out",
            "FPC1_first_principles_chain/mutate/FPC1_FULL_MUTATE_M1.lean", "decisions/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md",
            "RDR1_chain_reader/THE_CHAIN_FOR_PHYSICISTS.md", "lean/lean-toolchain", "lean/BHS1/Stealth.lean", "lean/BHS1/Covariant.lean",
            "BHS1_black_hole_solution/RESULT_A5.md", "BHS1_black_hole_solution/BHS1_A5_S18_PATCH.md"]
    need_in = all(n in man["archived"] for n in need)
    P(f"A10 {len(man['archived'])} archive members; record members equal local HEAD's copies: {'PASS' if not diff else 'FAIL ' + str(diff)}; "
      f"chain, twins, decision, reader's document and Lean toolchain archived: {'PASS' if need_in else 'FAIL'}")
    ok &= not diff and need_in
    I = lambda k: int(V(k))
    psum = sum(I(k) for k in ("p_principle", "p_rule", "p_measured", "p_cited", "p_exist"))
    a11p = psum == I("p_total") == I("n_fields") and I("n_top") + I("n_nested") == I("n_fields") and I("n_own") + I("n_inh") == I("n_top") \
        and I("n_top_printed") == I("n_top") and I("n_own_printed") == I("n_own")
    ssum = sum(I(k) for k in ("s_proved", "s_disc", "s_cwn", "s_post", "s_fit", "s_open"))
    a11s = ssum == I("s_rows") and I("s_open") + 1 == I("s_open18") and I("s_rows") + 1 == I("s_rows18") and \
        V("s15_compact") == f"{V('s_proved')} / {V('s_disc')} / {V('s_cwn')} / {V('s_post')} / {V('s_fit')} / {V('s_open')} OPEN; S18 OPEN"
    a11l = I("n_std") == I("n_axlines") == I("n_decl") and I("n_sorry") == 0 and I("n_errwarn") == 0 and I("n_srcbad") == 0 \
        and I("n_twins_fail") == I("n_twins") and V("ax_full_chain") == "propext, Classical.choice, Quot.sound"
    P(f"A11 premise counts {psum} by type = total {V('p_total')} = {V('n_fields')} fields = {V('n_top')} top-level + {V('n_nested')} nested; "
      f"printed field lines {V('n_top_printed')} / own {V('n_own_printed')} = record's {V('n_top')} / {V('n_own')}: {'PASS' if a11p else 'FAIL'}; "
      f"spine {ssum} = {V('s_rows')} rows, with S18 {V('s_open18')} OPEN over {V('s_rows18')}: {'PASS' if a11s else 'FAIL'}; "
      f"axiom lines {V('n_std')} = {V('n_decl')} declarations, sorryAx {V('n_sorry')}, twins failing {V('n_twins_fail')} / {V('n_twins')}: {'PASS' if a11l else 'FAIL'}")
    ok &= a11p and a11s and a11l
    names = sorted(set(n.replace(r"\_", "_") for n in re.findall(r"\\lean\{([^}]+)\}", tex)))
    src = ""
    with zipfile.ZipFile(os.path.join(HERE, "FCN1_archive_2026.zip")) as z:
        for n in z.namelist():
            if n.endswith(".lean") and "MUTATE" not in n: src += z.read(n).decode("utf-8", "ignore") + "\n"
    decl = r"(?m)^\s*(?:@\[[^\]]*\]\s*)?(?:private\s+|protected\s+|noncomputable\s+)*(?:theorem|lemma|def|structure|abbrev|class|instance)\s+(?:[\w.']*\.)?"
    nolean = [n for n in names if not re.search(decl + re.escape(n) + r"(?![\w'])", src)]
    P(f"A12 {len(names)} Lean names typed with \\lean{{}} declared in the archived Lean sources: {'PASS' if not nolean else 'FAIL ' + str(nolean)}")
    ok &= not nolean
    egr_pdf = "EGR1" in flat
    egr_words = egr and all(norm(V(k)) in flat or sq(norm(V(k))) in sq(flat) for k in ("egr_word", "egr_limit", "egr_key", "egr_const", "egr_lawkey", "egr_notused", "egr_nogo"))
    egr_zip = any(n.startswith("FCN1_archive_2026/EGR1_") for n in names_zip(os.path.join(HERE, "FCN1_archive_2026.zip")))
    a13 = (egr_pdf == egr and egr_zip == egr and (egr_words or not egr))
    P(f"A13 EGR1 flag {V('egr_present')}: EGR1 in the PDF {egr_pdf}, its words in the PDF {egr_words}, EGR1 folder in the archive {egr_zip} "
      f"-> {'PASS' if a13 else 'FAIL'}"); ok &= a13
    bh = re.search(r"at \u039b ?= ?0 the horizon, photon sphere and shadow follow by algebra", flat) is not None
    bh_eq = re.search(r"\\text\{at \}\\Lambda=0:\\ r_h=2m_\\bullet,\\quad r_\{\\rm ph\}=3m_\\bullet", tex) is not None
    page1 = " ".join(subprocess.run(["pdftotext", "-f", "1", "-l", "1", PDF, "-"], capture_output=True, text=True).stdout.split())
    box = tex.split("\\fbox", 1)[1].split("\\section", 1)[0]
    let_box = "\\fact{t_letter}" in box and f"on the letter, {V('t_letter')}" in page1
    let_desc = f"on the letter, {V('t_letter')}" in desc
    banned = [n for n in names_zip(os.path.join(HERE, "FCN1_archive_2026.zip")) if n.endswith(("/FREEZE.md", "/SPN1_zenodo_metadata.json"))]
    a5w = present(V("w_bhs_a5"))
    a16 = all(present(V(k)) for k in ("s18_word", "s18_only", "s18_r2")) and "has not been re-graded" not in flat
    a14 = bh and bh_eq and let_box and let_desc and not banned and a5w and a16
    P(f"A14 black-hole optics stated at Lambda = 0 (PDF sentence {bh}, equation {bh_eq}); letter tally {V('t_letter')} in the box on page 1 "
      f"{let_box} and in the description {let_desc}; FREEZE.md / SPN1_zenodo_metadata.json archived: {banned or 'none'}; BHS1 A5 word {V('w_bhs_a5')!r} in the PDF {a5w}; DRV1 A16's S18 wording present and 'has not been re-graded' absent {a16} -> {'PASS' if a14 else 'FAIL'}")
    ok &= a14
    P(f"\nAUDIT: {'PASS' if ok else 'FAIL'}")
    open(os.path.join(HERE, "FCN1_audit.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)


def names_zip(p):
    with zipfile.ZipFile(p) as z: return z.namelist()


if __name__ == "__main__":
    main()
