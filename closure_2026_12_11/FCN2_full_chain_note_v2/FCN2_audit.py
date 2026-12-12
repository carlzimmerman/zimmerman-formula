#!/usr/bin/env python3
"""FCN2 audit (version 2 of the FCN1 note; DRAFT, NOT PUBLISHED; adapted from FCN1_audit.py, same checks). Checks:
 A1 facts re-read from git at the pin equal FCN2_facts.json (every value);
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
 A10 the pin is an ancestor of origin/main, and every archived record member equals the file read with
    `git show <pin>:<path>` (pin from FCN2_pin.txt); differences from the working copy and from HEAD are printed as
    information only (other sessions edit the working tree); the chain's files, the decision file, the reader's
    document, the later lanes' verdicts and the version-1 receipt are members;
 A11 the premise counts by type sum to the total and equal the record's total, and the printed structure's field
    lines equal the record's top-level and own counts; the spine's counts sum to its rows; the axiom and twin lines
    equal the declarations and twins;
 A12 every Lean name the note types with \\lean{} is declared in a Lean source archived at the pin (a dotted name
    A.b must be declared as b, or as a dotted tail of it, in an archived file that opens namespace A or a namespace
    ending in A);
 A13 the EGR1 flag: the PDF carries the EGR1 row and sentence (with its words) exactly when the flag is 1, and the
    archive holds EGR1's folder exactly when the flag is 1;
 A14 black-hole optics at Lambda = 0, the letter tally, banned members, the spine's S18 readings (A16 and A20-A22);
 A15 version 2: the abstract's correction sentence (with version 1's DOI read from its receipt) and the section
    "Changes from version 1" are in the TeX and the PDF; the version-1 sentences PNF1 graded STRONGER IN PROSE are
    absent; the Lean names of each corrected gap are typed; CHANGES_FROM_V1.md lists every PNF1 entry that was not
    FAITHFUL (and entries 6, 44) and carries the fixed line, as README.md does; the Zenodo metadata is a new version
    of version 1's record, version 2.0.
 A16 the phrase "every Jeans conjunct" is absent from the TeX, the PDF text, the Zenodo description and
    CHANGES_FROM_V1.md (only the first Jeans conjunct, jeans_derived, carries the subtraction hsub);
  --twin: (1) copies the facts, changes one value, and checks A1 catches it; (2) puts "every Jeans conjunct" back into
    a copy of the TeX and checks A16 catches it (exit 0 if both are caught).
Writes FCN2_audit.out (or FCN2_audit_twin.out). Reads no network. kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED.
Footings never pooled. Adopts nothing; changes no gate word."""
import collections, hashlib, json, os, re, shutil, subprocess, sys, tempfile, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = os.path.join(HERE, "FCN2_full_chain_note_2026.tex"); PDF = TEX[:-4] + ".pdf"
out = []
def P(s): print(s, flush=True); out.append(s)


def reread(pin, dest):
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "FCN2_sources.py"), pin], capture_output=True, text=True)
    if r.returncode: sys.exit("sources failed: " + r.stdout + r.stderr)
    shutil.copy(os.path.join(HERE, "FCN2_facts.json"), dest)


def a1(facts_path):
    F = json.load(open(facts_path)); pin = F["pin"]
    tmp = tempfile.mkdtemp(); keep = os.path.join(tmp, "keep.json"); shutil.copy(os.path.join(HERE, "FCN2_facts.json"), keep)
    fresh = os.path.join(tmp, "fresh.json"); reread(pin, fresh); shutil.copy(keep, os.path.join(HERE, "FCN2_facts.json"))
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
    (r"entries~\d+ and~\d+", "PNF1's entry numbers (the sentence to add)"),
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
    F = json.load(open(os.path.join(HERE, "FCN2_facts.json")))["facts"]
    if "--twin" in sys.argv:
        tmp = tempfile.mkdtemp(); t = os.path.join(tmp, "twin.json"); D = json.load(open(os.path.join(HERE, "FCN2_facts.json")))
        D["facts"]["p_principle"]["value"] = "13"; json.dump(D, open(t, "w"))
        bad, _ = a1(t); caught = "p_principle" in bad
        P(f"TWIN 1: the premise count PRINCIPLE changed to 13 -> A1 {'CAUGHT' if caught else 'NOT CAUGHT'} ({bad})")
        tex = open(TEX).read()
        mut = tex.replace("The first Jeans\nconjunct (\\lean{jeans\\_derived}), which states",
                          "Every Jeans conjunct\n(\\lean{jeans\\_derived}), which states", 1)
        ok_clean = jeans_check(tex, "", "", "")[0]
        hit, where = jeans_check(mut, "", "", "")
        caught2 = mut != tex and ok_clean and not hit
        P(f"TWIN 2: 'every Jeans conjunct' put back into a copy of the TeX (changed {mut != tex}) -> A16 "
          f"{'CAUGHT' if caught2 else 'NOT CAUGHT'} ({where})")
        open(os.path.join(HERE, "FCN2_audit_twin.out"), "w").write("\n".join(out) + "\n")
        sys.exit(0 if caught and caught2 else 1)
    ok = True; V = lambda k: F[k]["value"]; egr = V("egr_present") == "1"
    bad, pin = a1(os.path.join(HERE, "FCN2_facts.json"))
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
    b = open(os.path.join(HERE, "FCN2_build.out")).read()
    m = re.findall(r"md5 (\w+); warnings (\d+)", b); a5 = b.strip().endswith("BUILD: FINAL") and len({x for x, _ in m}) == 1 and all(w == "0" for _, w in m)
    P(f"A5 build: {'PASS' if a5 else 'FAIL'} ({m})"); ok &= a5
    def dirty(s):
        return ("/" + "Users/" in s or "/" + "private/" in s or re.search("carl" + "z", s, re.I) or "zimmerman" + "-formula" in s.lower()
                or "git" + "hub.com/" in s.lower() or re.search(r"[\w.]+@[\w-]+\.[a-z]{2,}", s.replace("noreply@anthropic.com", "")))
    hits = []
    for n in sorted(os.listdir(HERE)):
        if n.endswith((".py", ".tex", ".json", ".md", ".txt", ".out")) and dirty(open(os.path.join(HERE, n), errors="ignore").read()): hits.append(n)
    with zipfile.ZipFile(os.path.join(HERE, "FCN2_archive_2026.zip")) as z:
        names = z.namelist()
        for n in names:
            if dirty(z.read(n).decode("utf-8", "ignore")): hits.append("archive:" + n)
    word = "own" + "er"
    prose = [n for n in sorted(os.listdir(HERE)) if n.endswith((".tex", ".md", ".py", ".json", ".txt")) and n != "FCN2_publish.py"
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
    keys += ["v1_doi", "pnf_word", "hil_word", "hil_zero", "feq_word", "feq_efe", "feq_clock", "feq_cond", "feq_baryon",
             "bhw_word", "sra_word", "sra_why", "sra_lead", "tps_word", "tps_cited", "tps_c", "tps_c0", "nva_word", "nva_bg",
             "rcm_word", "khl_word", "frs1_word", "frs2_word", "sky_word", "sky_cas", "closed_scope", "closed_cited",
             "a12_sub", "s18_a20", "s18_a20_dom", "s18_a21", "s18_a22", "a22_counts", "v1_concept",
             "tps_gauge", "v1_drv1_last", "c_v1_drv1", "c_v1_pin"]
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
    meta = json.load(open(os.path.join(HERE, "FCN2_zenodo_metadata.json")))["metadata"]; desc = meta["description"]
    want = [V("chain_word"), V("cond_def"), f"{V('n_fields')} premises", f"{V('n_concl')} conclusions", V("law"), V("a0_can"), V("a0_alt"),
            f"kappa = {V('kappa')}", V("share"), V("seam_text"), V("drv1_word"), V("spn_doi"), V("dec_g0b"),
            f"{V('t_pass')} PASSES / {V('t_fail')} FAILS ({V('t_fails')}) / {V('t_nd')} NOT DECIDED / {V('t_nogo')} NO-GO",
            f"on the letter, {V('t_letter')}", "is the record's", "not part of the Lean chain", f"{V('p_measured')} inputs typed MEASURED",
            "false or unsupported", "the two numbers of rule 6", "written into the static action by definition",
            "hypothesis of one conjunct", "cited, not proved", "in spherical symmetry",
            V("fix_impl"), "not peer reviewed", "adopts nothing and changes no gate word", "Footings never pooled", "does not say the data favour",
            "Version 2 of this note. It corrects version 1 (doi:" + V("v1_doi") + ")", V("pnf_word"), "uniform source subtracted",
            "Jeans carrier's identification", "the screen's kernel are cited, not proved in the chain", "A section lists every change"]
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
    full = json.load(open(os.path.join(HERE, "FCN2_zenodo_metadata.json")))
    rec = full.get("built_from", {}).get("record", "")
    v_ok = meta.get("version") == "2.0" and rec.startswith(f"NEW VERSION of record {V('v1_depo')} (concept DOI {V('v1_concept')}") and V("v1_doi") in rec
    P(f"A9v version {meta.get('version')!r}; built_from record a new version of {V('v1_depo')} with concept DOI {V('v1_concept')}: {'PASS' if v_ok else 'FAIL ' + repr(rec)}")
    ok &= not a9 and not strayd and t_ok and r_ok and v_ok
    man = json.load(open(os.path.join(HERE, "FCN2_archive_manifest.json")))
    kpin = open(os.path.join(HERE, "FCN2_pin.txt")).read().split()[0]
    anc = subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", kpin, "origin/main"], capture_output=True).returncode == 0
    def at(rev, path):
        r = subprocess.run(["git", "-C", ROOT, "show", f"{rev}:{path}"], capture_output=True)
        return None if r.returncode else hashlib.sha256(r.stdout).hexdigest()
    diff = []; wt_diff = []; head_diff = []
    for n, src in man["sources"].items():
        if src.startswith(os.path.relpath(HERE, ROOT) + "/"): continue
        if at(kpin, src) != man["archived"][n]: diff.append(src)
        wt = os.path.join(ROOT, src)
        if not os.path.isfile(wt) or hashlib.sha256(open(wt, "rb").read()).hexdigest() != man["archived"][n]: wt_diff.append(src)
        if at("HEAD", src) != man["archived"][n]: head_diff.append(src)
    need = ["FPC1_first_principles_chain/FULL_CHAIN.md", "FPC1_first_principles_chain/FPC1_FULL.lean", "FPC1_first_principles_chain/build_full.sh",
            "FPC1_first_principles_chain/fpc1_full_axioms.out", "FPC1_first_principles_chain/fpc1_full_mutate.out",
            "FPC1_first_principles_chain/mutate/FPC1_FULL_MUTATE_M1.lean", "decisions/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md",
            "RDR1_chain_reader/THE_CHAIN_FOR_PHYSICISTS.md", "lean/lean-toolchain", "lean/BHS1/Stealth.lean", "lean/BHS1/Covariant.lean",
            "BHS1_black_hole_solution/RESULT_A5.md", "BHS1_black_hole_solution/BHS1_A5_S18_PATCH.md",
            "FCN1_version1/FCN1_record.json", "PNF1_published_note_fidelity/VERDICT.md", "PNF1_published_note_fidelity/PNF1_FCN1.md",
            "PNF1_published_note_fidelity/PNF1_FCN1_PASS2.md", "FEQ1_field_equations/FEQ1_Link.lean", "FEQ1_field_equations/VERDICT.md",
            "HIL1_hilbert_variation/VERDICT.md", "BHW1_hole_wide_chart/BHW1.lean", "SRA1_static_reduction_from_action/VERDICT.md",
            "TPS1_two_potential_static/VERDICT.md", "NVA1_nonvacuity_audit/NVA1_A2.lean", "SKY1_screen_from_the_action/RESULT.md",
            "lean/SKY1.lean", "RCM1_retained_cold_mass/VERDICT.md", "KHL1_kids_host_line/VERDICT.md",
            "FRS1_forest_row_split_law/VERDICT.md", "FRS1_forest_row_split_law/VERDICT_STAGE2.md", "CHANGES_FROM_V1.md"]
    need_in = all(n in man["archived"] for n in need)
    P(f"A10 {len(man['archived'])} archive members; pin {kpin} (FCN2_pin.txt) an ancestor of origin/main: {'PASS' if anc else 'FAIL'}; "
      f"pin of the facts {pin} = pin file: {'PASS' if pin == kpin else 'FAIL'}; record members equal git show <pin>:<path>: "
      f"{'PASS' if not diff else 'FAIL ' + str(diff)}; chain, twins, decision, reader's document, Lean toolchain, later lanes "
      f"and version-1 receipt archived: {'PASS' if need_in else 'FAIL'}")
    P(f"A10 information only: members that differ from the working copy: {wt_diff or 'none'}; from HEAD: {head_diff or 'none'}")
    ok &= anc and pin == kpin and not diff and need_in
    I = lambda k: int(V(k))
    psum = sum(I(k) for k in ("p_principle", "p_rule", "p_measured", "p_cited", "p_exist"))
    a11p = psum == I("p_total") == I("n_fields") and I("n_top") + I("n_nested") == I("n_fields") and I("n_own") + I("n_inh") == I("n_top") \
        and I("n_top_printed") == I("n_top") and I("n_own_printed") == I("n_own")
    ssum = sum(I(k) for k in ("s_proved", "s_disc", "s_cwn", "s_post", "s_fit", "s_open"))
    a11s = ssum == I("s_rows") and I("s_open") + 1 == I("s_open18") and I("s_rows") + 1 == I("s_rows18") and \
        V("s15_compact") == f"{V('s_proved')} / {V('s_disc')} / {V('s_cwn')} / {V('s_post')} / {V('s_fit')} / {V('s_open')} OPEN; S18 OPEN" and \
        V("a22_counts") == (f"{V('s_proved')} PROVED / {V('s_disc')} PROVED-DISCRETE / {V('s_cwn')} COMPLETE-WITH-NUMERICS / {V('s_post')} POSTULATE (P14, P16) / "
                            f"{V('s_fit')} FITTED / {V('s_open')} OPEN ({V('s_open_names')}), plus S18 OPEN") and V("drv1_last") == "A22"
    a11l = I("n_std") == I("n_axlines") == I("n_decl") and I("n_sorry") == 0 and I("n_errwarn") == 0 and I("n_srcbad") == 0 \
        and I("n_twins_fail") == I("n_twins") and V("ax_full_chain") == "propext, Classical.choice, Quot.sound"
    P(f"A11 premise counts {psum} by type = total {V('p_total')} = {V('n_fields')} fields = {V('n_top')} top-level + {V('n_nested')} nested; "
      f"printed field lines {V('n_top_printed')} / own {V('n_own_printed')} = record's {V('n_top')} / {V('n_own')}: {'PASS' if a11p else 'FAIL'}; "
      f"spine {ssum} = {V('s_rows')} rows, with S18 {V('s_open18')} OPEN over {V('s_rows18')}: {'PASS' if a11s else 'FAIL'}; "
      f"axiom lines {V('n_std')} = {V('n_decl')} declarations, sorryAx {V('n_sorry')}, twins failing {V('n_twins_fail')} / {V('n_twins')}: {'PASS' if a11l else 'FAIL'}")
    ok &= a11p and a11s and a11l
    names = sorted(set(n.replace(r"\_", "_") for n in re.findall(r"\\lean\{([^}]+)\}", tex)))
    src = ""
    with zipfile.ZipFile(os.path.join(HERE, "FCN2_archive_2026.zip")) as z:
        for n in z.namelist():
            if n.endswith(".lean") and "MUTATE" not in n: src += z.read(n).decode("utf-8", "ignore") + "\n"
    decl = r"(?m)^\s*(?:@\[[^\]]*\]\s*)?(?:private\s+|protected\s+|noncomputable\s+)*(?:theorem|lemma|def|structure|abbrev|class|instance)\s+(?:[\w.']*\.)?"
    files = []
    with zipfile.ZipFile(os.path.join(HERE, "FCN2_archive_2026.zip")) as z:
        files = [z.read(n).decode("utf-8", "ignore") for n in z.namelist() if n.endswith(".lean") and "MUTATE" not in n]
    def declared(n):
        if re.search(decl + re.escape(n) + r"(?![\w'])", src): return True
        parts = n.split(".")
        for i in range(1, len(parts)):
            ns, rest = ".".join(parts[:i]), ".".join(parts[i:])
            for f in files:
                if re.search(r"(?m)^namespace\s+(?:[\w.]*\.)?" + re.escape(ns) + r"\s*$", f) and \
                        re.search(decl + re.escape(rest) + r"(?![\w'])", f):
                    return True
        return False
    nolean = [n for n in names if not declared(n)]
    P(f"A12 {len(names)} Lean names typed with \\lean{{}} declared in the archived Lean sources: {'PASS' if not nolean else 'FAIL ' + str(nolean)}")
    ok &= not nolean
    egr_pdf = "EGR1" in flat
    egr_words = egr and all(norm(V(k)) in flat or sq(norm(V(k))) in sq(flat) for k in ("egr_word", "egr_limit", "egr_key", "egr_const", "egr_lawkey", "egr_notused", "egr_nogo"))
    egr_zip = any(n.startswith("FCN2_archive_2026/EGR1_") for n in names_zip(os.path.join(HERE, "FCN2_archive_2026.zip")))
    a13 = (egr_pdf == egr and egr_zip == egr and (egr_words or not egr))
    P(f"A13 EGR1 flag {V('egr_present')}: EGR1 in the PDF {egr_pdf}, its words in the PDF {egr_words}, EGR1 folder in the archive {egr_zip} "
      f"-> {'PASS' if a13 else 'FAIL'}"); ok &= a13
    bh = re.search(r"at \u039b ?= ?0 the horizon, photon sphere and shadow follow by algebra", flat) is not None
    bh_eq = re.search(r"\\text\{at \}\\Lambda=0:\\ r_h=2m_\\bullet,\\quad r_\{\\rm ph\}=3m_\\bullet", tex) is not None
    # version 2: the longer abstract (its correction sentence) moves the box to page 2; the box is read on pages 1-2
    page1 = " ".join(subprocess.run(["pdftotext", "-f", "1", "-l", "2", PDF, "-"], capture_output=True, text=True).stdout.split())
    box = tex.split("\\fbox", 1)[1].split("\\section", 1)[0]
    let_box = "\\fact{t_letter}" in box and f"on the letter, {V('t_letter')}" in page1
    let_desc = f"on the letter, {V('t_letter')}" in desc
    banned = [n for n in names_zip(os.path.join(HERE, "FCN2_archive_2026.zip")) if n.endswith(("/FREEZE.md", "/SPN1_zenodo_metadata.json"))]
    a5w = present(V("w_bhs_a5"))
    a16 = all(present(V(k)) for k in ("s18_word", "s18_only", "s18_r2", "s18_a20", "s18_a21", "s18_a22")) and "has not been re-graded" not in flat
    a14 = bh and bh_eq and let_box and let_desc and not banned and a5w and a16
    P(f"A14 black-hole optics stated at Lambda = 0 (PDF sentence {bh}, equation {bh_eq}); letter tally {V('t_letter')} in the box on pages 1-2 "
      f"{let_box} and in the description {let_desc}; FREEZE.md / SPN1_zenodo_metadata.json archived: {banned or 'none'}; BHS1 A5 word {V('w_bhs_a5')!r} in the PDF {a5w}; DRV1 A16's S18 wording present and 'has not been re-graded' absent {a16} -> {'PASS' if a14 else 'FAIL'}")
    ok &= a14
    ok &= a15(tex, flat, V, desc)
    clean, where = jeans_check(tex, flat, desc, open(os.path.join(HERE, "CHANGES_FROM_V1.md")).read())
    P(f"A16 the phrase 'every Jeans conjunct' (only jeans_derived carries hsub) absent from TeX, PDF, description and "
      f"CHANGES_FROM_V1.md: {'PASS' if clean else 'FAIL ' + str(where)}"); ok &= clean
    P(f"\nAUDIT: {'PASS' if ok else 'FAIL'}")
    open(os.path.join(HERE, "FCN2_audit.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)


FIXED_LINE = "Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
# version-1 sentences that PNF1 graded STRONGER IN PROSE (or whose replacement the brief names); none may stay
GONE = ["a model of every other premise", "satisfy all the principles", "The form of the screen comes from the action's stiffness term",
        "It starts from three reductions of it.", "all three (computer algebra and the record's reading, not Lean)",
        "conditional on that regime and on the cited 1+1 reduction", "The first-order residuals of the 1+1 equations",
        "the screen's linear kernel; the Jeans relation;", "Schwarzschild-de Sitter chart, with no symmetry reduction",
        "the three reductions of the covariant action are cited, not proved, and the law"]
# the Lean names each corrected gap must type
GAP_NAMES = {"Jeans carrier": ["LagG", "jeans_derived"], "screen kernel": ["kernel_lorentzian"],
             "independence": ["T7a_kappa_free", "T7b_X_Lstar_free", "Core", "pointMass", "empty_bg_matter_lambda"],
             "vacuum density": ["T8BackgroundOn"], "hole's chart": ["US", "stealth_covariant"],
             "Einstein premise": ["premise_link", "frw_field_equations", "frw_Etau_reduced"],
             "static reduction": ["pvar_equations", "static_weak_link", "Rem_bound", "Rem_ne", "two_iff_one", "slip_value", "c_free"],
             "background slot": ["FPC1.EinsteinFRW", "FPC1FS.carrier_exists", "FPC1A13.no_global_matter",
                                 "FPC1FS.static_indep", "FPC1FS.pot_eq"],
             "conditions (C)": ["Wlaw", "Wlaw_zero", "lg_W0", "SData", "UW"],
             "hole": ["hilbert_variation", "total_action_stationary", "varOK_trivial", "hole_total_stationary", "wide_total_stationary"]}
PNF_ENTRIES = ["2", "3", "6", "13", "14", "17", "36", "41", "44", "57", "58", "60", "64", "65", "71", "89"]


def a15(tex, flat, V, desc):
    ab = tex.split(r"\begin{abstract}", 1)[1].split(r"\end{abstract}", 1)[0]
    ab_ok = r"This version corrects version~1 (doi:\fact{v1_doi})" in ab and "lane PNF1" in ab
    ch_tex = r"\section{Changes from version 1}\label{sec:changes}" in tex
    ch_pdf = "Changes from version 1" in flat and V("v1_doi") in flat and "This version corrects version 1" in flat
    # the section "Changes from version 1" quotes version 1 on purpose; it is left out of this check
    tex_wo = tex.split(r"\section{Changes from version 1}")[0] + tex.split("Unchanged from version~1")[1]
    flat_wo = flat.split("Changes from version 1")[0] + flat.split("Unchanged from version 1")[1]
    gone = [g for g in GONE if norm(g) in flat_wo or g in tex_wo]
    typed = set(n.replace(r"\_", "_") for n in re.findall(r"\\lean\{([^}]+)\}", tex))
    miss = {k: [n for n in v if n not in typed] for k, v in GAP_NAMES.items()}
    miss = {k: v for k, v in miss.items() if v}
    hsub = r"\texttt{hsub}" in tex
    chg = open(os.path.join(HERE, "CHANGES_FROM_V1.md")).read()
    rows = re.findall(r"^\| (\d+) \(", chg, re.M)
    ch_md = sorted(rows, key=int) == sorted(PNF_ENTRIES, key=int) and FIXED_LINE in chg
    rd = open(os.path.join(HERE, "README.md")).read() if os.path.exists(os.path.join(HERE, "README.md")) else ""
    rd_ok = FIXED_LINE in rd and "NOT PUBLISHED" in rd
    a15 = ab_ok and ch_tex and ch_pdf and not gone and not miss and hsub and ch_md and rd_ok
    P(f"A15 version 2: abstract's correction sentence {ab_ok}; section 'Changes from version 1' in TeX {ch_tex} and PDF {ch_pdf}; "
      f"version-1 sentences left: {gone or 'none'}; gap Lean names missing: {miss or 'none'}; hsub typed {hsub}; "
      f"CHANGES_FROM_V1.md rows {rows} = PNF1 entries {PNF_ENTRIES} with the fixed line: {ch_md}; README.md fixed line and DRAFT state: {rd_ok} "
      f"-> {'PASS' if a15 else 'FAIL'}")
    return a15


JEANS_RX = re.compile(r"every\s+jeans\s+conjunct", re.I)


def jeans_check(tex, flat, desc, chg):
    where = [k for k, t in (("TeX", tex), ("PDF", flat), ("description", desc), ("CHANGES_FROM_V1.md", chg)) if JEANS_RX.search(t)]
    return not where, where


def names_zip(p):
    with zipfile.ZipFile(p) as z: return z.namelist()


if __name__ == "__main__":
    main()
