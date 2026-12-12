#!/usr/bin/env python3
"""BHN2 audit (version 2 of the BHN1 note; DRAFT, NOT PUBLISHED; adapted from BHN1_audit.py, checks A1-A14 kept,
A10-A14 extended, A15-A16 added). Checks:
 A1 facts re-read from git at the pin equal BHN2_facts.json (every value);
 A2 every \\fact{key} in the .tex exists, and every fact is used (report);
 A3 no decimal number typed in the body (before the References) outside \\fact{}, \\path{}, \\url{}, \\texttt{}, \\lean{};
 A4 every other number typed in the body is a structural token on a stated allow-list (ids, dates, years, layout,
    the note's version numbers, PNF1 entry numbers), or equals a fact's value; integers inside inline math (A4m) and
    display math (A4d) are in a structural set and display math has no decimal; the action and Hilbert's variation as
    typed are fixed strings, and the record's own forms (matter density, gravity action, Ricci formula, HIL1's
    Einstein-Hilbert density) are present at the pin (A4e);
 A5 the build log ends BUILD: FINAL with 0 warnings and both md5 equal;
 A6 hygiene: no home path, e-mail address or repository URL in any kit file or archive member; the word for a
    repository's proprietor is absent from the kit's prose files;
 A7 the record's words, the later lanes' words, the decision words and the gate tally are in the PDF text;
 A8 every commit hash typed in the .tex or read as a fact exists and is an ancestor of the pin;
 A9 the Zenodo description: required phrases equal facts; every number in it equals a fact; its title equals the
    note's; version 2.0; built_from names a NEW VERSION of the version-1 deposition and its concept DOI (facts read
    from the version-1 receipt); related identifier FCN1's DOI, relation "continues";
 A10 every archived record member equals, byte for byte, `git show <pin>:path`, and the pin is an ancestor of
    origin/main (`git merge-base --is-ancestor <pin> origin/main`); the differences from HEAD and from the working copy
    are printed as information only (A10i: HEAD and the working tree move after the pin); the Lean sources, the outputs,
    the lanes' verdicts, PNF1's files and the version-1 receipt are members; no PDF is a member;
 A11 the spine's counts sum to its rows and equal A19's compact count; every axiom line of BHS1 is standard and
    sorryAx is absent; build exit 0, twin exit 1 with errors; the key BHS1 theorems are printed; the lanes' runs:
    HIL1 all axiom lines standard and no sorryAx, FEQ1 and BHW1 0 non-standard, BHS1 A11 all standard, every
    twin count k of k;
 A12 every Lean name the note types with \\lean{} is declared in a Lean source archived at the pin, in the namespace
    its prefix names;
 A13 the limits are in the abstract (PDF pages 1-2, before the box) and in the Zenodo description;
 A14 the citation: the disclaimer on Carroll and "no longer a premise" are in the PDF and the description, "endorse"
    appears only negated, D52 is stated; no decision file or referee report in the kit folder, no publish script but the gated BHN2_publish.py;
 A15 the correction: the abstract carries the correction sentence; the section "Changes from version 1" is in the
    .tex and the PDF; every PNF1 entry of version 1 not graded FAITHFUL (read from PNF1's files at the pin: first
    reading's STRONGER and WEAKER rows, second reading's re-grades) is named in that section's table and has a row in
    CHANGES_FROM_V1.md;
 A16 every later-lane theorem the note relies on is typed in the note and printed with standard axioms (or fewer)
    in its lane's axiom output at the pin.
 A18 the set of Lean names the .tex prints with \\lean{} equals the set listed in BHN2_Cited.lean (a `#print axioms
    <full name>` line, or its `-- as: <short>` form, or an `open <namespace>` line), so no printed name escapes the
    from-zero compile; every short form maps to a full name in the namespace BHS1.A5, BHS1.A6 or BHS1.A7.
 A19 BHN2_lean_build.out ends "BHN2 LEAN BUILD OK", its logged SHA-256 of BHN2_Cited.lean equals the file's, every
    line of BHN2_lean_axioms.out is on [propext, Classical.choice, Quot.sound] or a subset (or no axiom) and their
    number equals the print lines; the twins file reports every twin failing and every control compiling; the three
    outputs, BHN2_Cited.lean, BHN2_lean_build.py and the twins are archive members.
 A17 the standing scope on W and F covers every theorem: the fixed form "with $W(0)=W'(0)=F(0)=0$ in every theorem
    below, pointwise or integrated" is in the .tex once and no narrower form ("every integrated theorem", "every
    pointwise theorem") is; and every version-1 sentence of an entry PNF1 graded FAITHFUL that is not in the version-2
    .tex word for word (sentences of 26 characters or more) belongs to an entry named in the section "Changes from
    version 1" and with a row in CHANGES_FROM_V1.md's table of FAITHFUL entries edited.
  --twin: (1) copies the facts, changes one value, and checks A1 catches it; (2) removes the section "Changes from
    version 1" from a copy of the .tex and checks A15 catches it; (3) narrows the standing scope to "every integrated
    theorem below" in a copy of the .tex and checks A17 catches it; (4) prints one more Lean name in a copy of the
    .tex and checks A18 catches it (exit 0 if all four caught).
Writes BHN2_audit.out (or BHN2_audit_twin.out). Reads no network. kappa = 1/2 FITTED, 5.41 FITTED, L* FITTED.
Footings never pooled. Adopts nothing; changes no gate word."""
import hashlib, json, os, re, shutil, subprocess, sys, tempfile, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = os.path.join(HERE, "BHN2_black_hole_note_2026.tex"); PDF = TEX[:-4] + ".pdf"
ZIPP = os.path.join(HERE, "BHN2_archive_2026.zip")
out = []
def P(s): print(s, flush=True); out.append(s)


def reread(pin, dest):
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "BHN2_sources.py"), pin], capture_output=True, text=True)
    if r.returncode: sys.exit("sources failed: " + r.stdout + r.stderr)
    shutil.copy(os.path.join(HERE, "BHN2_facts.json"), dest)


def a1(facts_path):
    F = json.load(open(facts_path)); pin = F["pin"]
    tmp = tempfile.mkdtemp(); keep = os.path.join(tmp, "keep.json"); shutil.copy(os.path.join(HERE, "BHN2_facts.json"), keep)
    fresh = os.path.join(tmp, "fresh.json"); reread(pin, fresh); shutil.copy(keep, os.path.join(HERE, "BHN2_facts.json"))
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
    (r"[Vv]ersion~[12]\b", "the note's version numbers (version 1, version 2)"),
    (r"entr(?:y|ies) \d+(?:, \d+)*(?:; [^)]*)?(?=[),])", "PNF1 entry numbers (the fidelity file's own numbering)"),
    (r"\b[A-Z][A-Za-z_\\]*\d+[A-Za-z0-9_]*\b", "lane, addendum, departure, row or gate id (BHS1, A8, D41, S18, G0b)"),
    (r"(?<=[A-Za-z.}] )(?:19|20)\d\d\b|\((?:19|20)\d\d\)", "literature year"),
    (r"\[\d+pt\]|\\itemsep\d+pt|p\{\d+(?:\.\d+)?cm\}|\{\d+pt\}|\{0\.\d+\\textwidth\}|\{-?\d+pt\}", "layout lengths"),
]
MATH_INTS = {"0", "1", "2", "3", "4", "00"}   # exponents and structural factors (d^4x, r^2, 1/(4K), Lambda r^2/3, 1/2); 00 = the index pair of delta g^00
ACTION_EQ = (r"S_A=\int d^4x\,\sqrt{-g}\,\Big[\frac{R-2\Lambda}{4K}+\frac{\mu_K^2\,(Q-1)^2}{2K}+P\!\cdot\!A-W(K|P|)"
             r"-\gamma_L\,F(\Pi)+\lambda\,n\!\cdot\!P\Big],")
HILB_EQ = (r"\begin{gathered} \frac{d}{d\epsilon}\Delta S_{\rm grav}(\epsilon)\Big|_{\epsilon=0}=\int d^4x\,\sum_{m,n}"
           r"\frac{\sqrt{-g}\,\big(R_{mn}-\tfrac12Rg_{mn}+\Lambda g_{mn}\big)}{4K}\,\delta g^{mn},\\ \Delta S_{\rm grav}(\epsilon)="
           r"\int d^4x\,\Big[\sqrt{-g}\,\frac{R-2\Lambda}{4K}\Big]_{g^{\cdot\cdot}}^{g^{\cdot\cdot}+\epsilon\,\delta g^{\cdot\cdot}}."
           r" \end{gathered}")
REC_HIL = "def LEH (Lam K : ℝ) (Gf : Field) (x : X) : ℝ := sq Gf x * (RsG Gf x - 2 * Lam) / (4 * K)"
REC_HILV = "HasDerivAt (dS Lam K Gf dG) (∫ x, ∑ m, ∑ n, sq Gf x * EinG Gf Lam m n x / (4 * K) * dG m n x) 0"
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
        .replace("\u02c6", "").replace("^", "").replace("\ufb03", "ffi").replace("\ufb01", "fi").replace("\ufb00", "ff").replace("\ufb02", "fl")


def norm(w):
    return " ".join(w.replace("\u2019", "'").replace("<=", "\u2264").replace(">=", "\u2265").replace("!=", "6=")
                    .replace("^", "").replace("->", "\u2192").split())


def sq(t): return re.sub(r"[\s\-\u2013\u2212\u00d7'\"`\u2018\u2019\u201c\u201d]", "", t)


def names_zip(p):
    with zipfile.ZipFile(p) as z: return z.namelist()


def main():
    F = json.load(open(os.path.join(HERE, "BHN2_facts.json")))["facts"]
    if "--twin" in sys.argv:
        tmp = tempfile.mkdtemp(); t = os.path.join(tmp, "twin.json"); D = json.load(open(os.path.join(HERE, "BHN2_facts.json")))
        D["facts"]["hil_word"]["value"] = D["facts"]["hil_word"]["value"].replace("PROVED ON THE CHART", "PROVED ON EVERY MANIFOLD")
        json.dump(D, open(t, "w"))
        bad, pin = a1(t); caught = "hil_word" in bad
        P(f"TWIN 1: HIL1's word changed to 'PROVED ON EVERY MANIFOLD' in a copy of the facts -> A1 {'CAUGHT' if caught else 'NOT CAUGHT'} ({bad})")
        tex = open(TEX).read()
        cut = re.sub(r"\\section\{Changes from version~1\}.*?(?=\\section\*\{References\})", "", tex, flags=re.S)
        abstract = pdf_text(1, 2).split("Abstract", 1)[-1].split("What is claimed", 1)[0]
        ok2, msg = a15_check(cut, pin, pdf_text().replace("Changes from version 1", ""), abstract)
        caught2 = not ok2 and cut != tex
        P(f"TWIN 2: the section 'Changes from version 1' removed from a copy of the .tex (and its title from the PDF text) -> A15 "
          f"{'CAUGHT' if caught2 else 'NOT CAUGHT'} ({msg})")
        narrow = tex.replace("in every theorem below, pointwise or integrated", "in every integrated theorem below")
        ok3, msg3 = a17_check(narrow, pin)
        caught3 = not ok3 and narrow != tex
        P(f"TWIN 3: the standing scope narrowed to 'every integrated theorem below' in a copy of the .tex -> A17 "
          f"{'CAUGHT' if caught3 else 'NOT CAUGHT'} ({msg3})")
        more = tex.replace(r"\section{Limits}", r"\section{Limits} \lean{HIL1.flux}", 1)
        ok4, msg4 = a18_check(more)
        caught4 = not ok4 and more != tex
        P(f"TWIN 4: one more Lean name (HIL1.flux) printed in a copy of the .tex -> A18 {'CAUGHT' if caught4 else 'NOT CAUGHT'} ({msg4})")
        open(os.path.join(HERE, "BHN2_audit_twin.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if caught and caught2 and caught3 and caught4 else 1)
    ok = True; V = lambda k: F[k]["value"]
    bad, pin = a1(os.path.join(HERE, "BHN2_facts.json"))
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
    hil_defs = at_pin("closure_2026_12_11/HIL1_hilbert_variation/HIL1_Defs.lean")
    hil_main = " ".join(at_pin("closure_2026_12_11/HIL1_hilbert_variation/HIL1_Main.lean").split())
    rec_ok = (REC_DENSITY in var_src and REC_GRAV in r8 and "R_bc = d_a Gam^a_bc - d_c Gam^a_ba + Gam^a_ae Gam^e_bc - Gam^a_ce Gam^e_ba" in cov
              and REC_HIL in hil_defs and REC_HILV in hil_main)
    a4e = eqa == " ".join(ACTION_EQ.split()) and eqh == " ".join(HILB_EQ.split()) and rec_ok
    P(f"A4e the action and the cited premise as typed equal the fixed forms ({eqa == ' '.join(ACTION_EQ.split())}, {eqh == ' '.join(HILB_EQ.split())}); "
      f"the record's density {REC_DENSITY!r}, gravity action {REC_GRAV!r}, Ricci formula, HIL1's LEH and H2's conclusion present at the pin ({rec_ok}): {'PASS' if a4e else 'FAIL'}")
    ok &= a4e
    b = open(os.path.join(HERE, "BHN2_build.out")).read()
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
    prose = [n for n in sorted(os.listdir(HERE)) if n.endswith((".tex", ".md", ".py", ".json", ".txt"))
             and re.search(r"\b" + word + r"\b", open(os.path.join(HERE, n), errors="ignore").read(), re.I)]
    P(f"A6 hygiene (kit files, archive members, PDF text): {hits or 'clean'}; proprietor word in kit prose: {prose or 'none'} -> "
      f"{'PASS' if not hits and not prose else 'FAIL'}"); ok &= not hits and not prose
    flat = pdf_text()
    keys = ["bh_exact", "bh_5c", "bh_4d", "bh_law", "w_a5", "a5_dom", "a5_no_palais", "w_a6", "a6_novc", "w_a7", "a7_guess",
            "w_a8", "a8_s18", "a8_ext", "a8_guess", "cr_arxiv", "cr_date", "cr_pages", "a8_var", "a8_ident", "a8_lam", "a8_norm",
            "a8_sign", "a8_nothing", "a8_matter", "d52", "d52_fetch", "d52_ch3", "drv_word", "drv_counts", "drv_r1", "drv_r1_why",
            "drv_r2", "drv_r2_loc", "drv_cond", "drv_scope", "drv_hor", "drv_check", "s_open_names", "t_fails", "t_nd_names",
            "t_letter", "kappa", "share", "a0_can", "a0_alt", "lean_tc", "mathlib_rev", "fcn_doi", "bld_ok",
            "v1_doi", "hil_word", "hil_factv", "hil_lim", "hil_lim2", "feq_word", "bhw_word", "bhw_lim", "bhw_lim2", "nva_word",
            "nva_h", "a11_word", "pnf_bhn", "drv22_word", "drv22_counts", "drv20_s18", "drv20_r2", "drv20_nc", "drv21_keep",
            "drv21_bif", "drv22_flag", "hil_twins", "feq_twins", "feq_ctrl", "bhw_twins", "bhw_ctrl", "a11_ax"]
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
    meta = json.load(open(os.path.join(HERE, "BHN2_zenodo_metadata.json")))["metadata"]; desc = meta["description"]
    want = [V("a0_can"), V("a0_alt"), f"kappa = {V('kappa')}", V("share"), V("cr_arxiv"), f"({V('eq_hilb')})", V("drv22_word"),
            V("drv_counts"), V("drv21_s18"), V("drv_r2"), V("fcn_doi"), V("t_letter"), V("v1_doi"),
            f"{V('t_pass')} PASSES / {V('t_fail')} FAILS ({V('t_fails')}) / {V('t_nd')} NOT DECIDED / {V('t_nogo')} NO-GO",
            "HIL1.total_action_stationary", "FEQ1.hole_total_stationary", "BHW1.wide_total_stationary", "HIL1.hilbert_variation",
            "HIL1.varOK_trivial", "BHS1.A11.old_premise_zero", "stealth_action_stationary", "sds_einstein", "stealth_covariant",
            "Sg_line", "W_abs", "HilbertIntegrated", "Correction to version 1", "Changes from version 1",
            "not peer reviewed", "adopts nothing and changes no gate word", "Footings never pooled"]
    a9 = [w for w in want if w not in desc]
    nums = re.findall(r"(?<![\w.])[+-]?\d+(?:\.\d+)?(?:e-\d+)?",
                      re.sub(r"10\.5281/zenodo\.\d+|\b[A-Z][A-Za-z_]*\d+[A-Za-z0-9_.]*\b|\b\d{4}-\d\d-\d\d\b|s\^-2|Lean 4|Hilbert 1915|"
                             r"gr-qc/\d+v\d|1/\(4K\)|P = 0|\(Reading \d[,)]|version [12](?:\.0)?\b|r = 0|r > 0|f < 1|"
                             r"multiplier 0|derivative 0|g < 0|Q > 0", "", desc))
    known = set()
    for k, v in F.items():
        known.add(str(v["value"])); known.update(re.findall(r"[+-]?\d+(?:\.\d+)?(?:e-\d+)?", str(v["value"])))
    strayd = [n for n in nums if n not in known and n.lstrip("+") not in known]
    title_tex = " ".join(re.search(r"\\title\{(.*?)\}\n\\author", tex, re.S).group(1).replace(r"\\[2pt]", " ").split())
    t_ok = title_tex == meta["title"]
    rel = meta.get("related_identifiers", [])
    r_ok = rel == [{"identifier": V("fcn_doi"), "relation": "continues", "scheme": "doi"}]
    full = json.load(open(os.path.join(HERE, "BHN2_zenodo_metadata.json")))
    rec = full["built_from"]["record"]
    v_ok = (meta["version"] == "2.0" and rec.startswith(f"NEW VERSION of record {V('v1_dep')} (concept DOI {V('v1_concept')}")
            and V("v1_doi") in rec and V("v1_doi").endswith(str(V("v1_dep"))))
    P(f"A9 description: phrases vs facts {'PASS' if not a9 else 'FAIL ' + str(a9)}; numbers not in any fact: {strayd or 'none'}; "
      f"title equals the note's: {'PASS' if t_ok else 'FAIL ' + repr(title_tex)}; related identifier FCN1 continues: {'PASS' if r_ok else 'FAIL ' + str(rel)}; "
      f"version 2.0, NEW VERSION of {V('v1_dep')} / concept {V('v1_concept')}: {'PASS' if v_ok else 'FAIL ' + repr(rec)}")
    ok &= not a9 and not strayd and t_ok and r_ok and v_ok
    man = json.load(open(os.path.join(HERE, "BHN2_archive_manifest.json")))
    diff, diffh, wdiff, nrec = [], [], [], 0
    def gbytes(rev, path):
        r = subprocess.run(["git", "-C", ROOT, "show", f"{rev}:{path}"], capture_output=True)
        return r.stdout if r.returncode == 0 else None
    for n, src in man["sources"].items():
        if src.startswith(os.path.relpath(HERE, ROOT) + "/"): continue
        nrec += 1
        sha = man["archived"][n]
        bp, bh = gbytes(pin, src), gbytes("HEAD", src)
        if bp is None or hashlib.sha256(bp).hexdigest() != sha: diff.append(src)
        if bh is None or hashlib.sha256(bh).hexdigest() != sha: diffh.append(src)   # information only
        wp = os.path.join(ROOT, src)
        if not os.path.isfile(wp) or hashlib.sha256(open(wp, "rb").read()).hexdigest() != sha: wdiff.append(src)
    anc = subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", pin, "origin/main"], capture_output=True).returncode == 0
    P(f"A10i (information only, not a gate: HEAD and the working tree move after the pin) record members whose copy at HEAD differs from the archive: "
      f"{diffh or 'none'}; whose working copy differs: {wdiff or 'none'}")
    need = ["lean/BHS1.lean", "lean/BHS1/Covariant.lean", "lean/BHS1/Variations.lean", "lean/BHS1/Stationary.lean", "lean/BHS1_Axioms.lean",
            "lean/BHS1_A7_MUTATE.lean", "lean/lean-toolchain", "BHS1_black_hole_solution/bhs1_axioms.out",
            "BHS1_black_hole_solution/bhs1_a8_mutate_lean.out", "BHS1_black_hole_solution/bhs1_a8_build.out",
            "BHS1_black_hole_solution/RESULT.md", "BHS1_black_hole_solution/RESULT_A5.md", "BHS1_black_hole_solution/RESULT_A6.md",
            "BHS1_black_hole_solution/RESULT_A7.md", "BHS1_black_hole_solution/RESULT_A8.md", "BHS1_black_hole_solution/FROZEN_CRITERIA_A8.md",
            "BHS1_black_hole_solution/DEPARTURES.md", "DRV1_derivation_spine/RESULT.md", "DRV1_derivation_spine/FROZEN_CRITERIA_A19.md",
            "decisions/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md", "FCN1_published_note/FCN1_record.json",
            "BHN1_version_1/BHN1_record.json", "lean/BHS1/R/Stationary.lean", "lean/BHS1/R/Witness.lean", "lean/BHS1/RH/Stationary.lean",
            "lean/BHS1/RH/Interior.lean", "lean/BHS1/H/Stationary.lean", "lean/BHS1/H/Interior.lean",
            "BHS1_black_hole_solution/RESULT_A11.md", "BHS1_black_hole_solution/bhs1_a11_axioms.out", "BHS1_black_hole_solution/BHS1_A11_S18_PATCH.md",
            "HIL1_hilbert_variation/VERDICT.md", "HIL1_hilbert_variation/HIL1_Defs.lean", "HIL1_hilbert_variation/HIL1_Main.lean",
            "HIL1_hilbert_variation/HIL1_SdS.lean", "HIL1_hilbert_variation/HIL1_Matter.lean", "HIL1_hilbert_variation/HIL1_Vacuity.lean",
            "HIL1_hilbert_variation/hil1_axioms.out", "HIL1_hilbert_variation/hil1_twins.out", "HIL1_hilbert_variation/HIL1_SPINE_PATCH.md",
            "FEQ1_field_equations/VERDICT.md", "FEQ1_field_equations/FEQ1_Defs.lean", "FEQ1_field_equations/FEQ1_Hole.lean",
            "FEQ1_field_equations/FEQ1_Main.lean", "FEQ1_field_equations/feq1_axioms.out", "FEQ1_field_equations/feq1_twins.out",
            "FEQ1_field_equations/FEQ1_SPINE_PATCH.md", "BHW1_hole_wide_chart/VERDICT.md", "BHW1_hole_wide_chart/BHW1.lean",
            "BHW1_hole_wide_chart/bhw1_axioms.out", "BHW1_hole_wide_chart/bhw1_twins.out", "NVA1_nonvacuity_audit/VERDICT.md",
            "NVA1_nonvacuity_audit/NVA1_D_Ctrl.lean", "NVA1_nonvacuity_audit/NVA1_SPINE_PATCH.md",
            "PNF1_published_note_fidelity/VERDICT.md", "PNF1_published_note_fidelity/PNF1_BHN1.md",
            "PNF1_published_note_fidelity/PNF1_BHN1_PASS2.md", "CHANGES_FROM_V1.md", "SRA1_static_reduction_from_action/SRA1_Defs.lean",
            "SRA1_static_reduction_from_action/SRA1_Legendre.lean", "BHN2_Cited.lean", "BHN2_lean_build.py", "BHN2_lean_build.out",
            "BHN2_lean_axioms.out", "BHN2_lean_twins.out"]
    need_in = all(n in man["archived"] for n in need)
    pdfs = [n for n in names_zip(ZIPP) if n.lower().endswith(".pdf")]
    P(f"A10 {len(man['archived'])} archive members (read from origin at the pin); {nrec} record members equal git show <pin>:path: {'PASS' if not diff else 'FAIL ' + str(diff)}; pin {pin} an ancestor of origin/main: {'PASS' if anc else 'FAIL'}; "
      f"Lean sources, outputs, results, verdicts, PNF1, version-1 receipt, DRV1 and decision archived: {'PASS' if need_in else 'FAIL ' + str([n for n in need if n not in man['archived']])}; PDF members: {pdfs or 'none'}")
    ok &= not diff and anc and need_in and not pdfs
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
    kk = lambda v: bool(re.fullmatch(r"(\d+) of \1", v))
    a11n = (I("n_hil_std") == I("n_hil_lines") == int(V("hil_ax")) and I("n_hil_sorry") == 0 and V("feq_ax_ns") == "0" and V("bhw_ax_ns") == "0"
            and I("n_a11_std") == I("n_a11_lines") and V("a11_ax") == f"{V('n_a11_std')} of {V('n_a11_lines')}" and V("a11_mut") == "1"
            and all(kk(V(k)) for k in ("hil_twins", "feq_twins", "feq_ctrl", "bhw_twins", "bhw_ctrl")))
    P(f"A11n lanes' runs: HIL1 {V('n_hil_std')}/{V('n_hil_lines')} standard, sorryAx {V('n_hil_sorry')}; FEQ1 {V('feq_ax_thm')} theorems, "
      f"{V('feq_ax_ns')} non-standard; BHW1 {V('bhw_ax_thm')} theorems, {V('bhw_ax_ns')} non-standard; BHS1 A11 {V('a11_ax')}, MUTATE exit {V('a11_mut')}; "
      f"twins {V('hil_twins')}, {V('feq_twins')} (controls {V('feq_ctrl')}), {V('bhw_twins')} (controls {V('bhw_ctrl')}): {'PASS' if a11n else 'FAIL'}")
    ok &= a11n
    names = sorted(set(n.replace(r"\_", "_") for n in re.findall(r"\\lean\{([^}]+)\}", tex)))
    files = []
    with zipfile.ZipFile(ZIPP) as z:
        for n in z.namelist():
            if n.endswith(".lean") and "MUTATE" not in n: files.append(z.read(n).decode("utf-8", "ignore"))
    src = "\n".join(files)
    decl = r"(?m)^\s*(?:@\[[^\]]*\]\s*)?(?:private\s+|protected\s+|noncomputable\s+)*(?:theorem|lemma|def|structure|abbrev|class|instance)\s+(?:[\w.']*\.)?"
    def declared(n):
        last = n.split(".")[-1]
        if n == "hsym": return bool(re.search(r"\(hsym : ∀ a b x, δ\.G a b x = δ\.G b a x\)", src))
        if "." not in n: return bool(re.search(decl + re.escape(last) + r"(?![\w'])", src))
        if any(re.search(r"(?m)^namespace " + re.escape(n) + r"$", f) for f in files): return True       # a namespace itself
        pre = n.rsplit(".", 1)[0]
        return any(re.search(r"(?m)^namespace " + re.escape(pre) + r"$", f) and re.search(decl + re.escape(last) + r"(?![\w'])", f) for f in files)
    nolean = [n for n in names if not declared(n)]
    P(f"A12 {len(names)} Lean names typed with \\lean{{}} declared in the archived Lean sources (dotted names: in a file opening the namespace of their prefix): "
      f"{'PASS' if not nolean else 'FAIL ' + str(nolean)}")
    ok &= not nolean
    page1 = pdf_text(1, 2)
    abstract = page1.split("Abstract", 1)[-1].split("What is claimed", 1)[0]
    limits_pdf = {"one chart, not an atlas": "One chart, not an atlas" in abstract,
                  "r = 0, axis, bifurcation sphere": "r = 0, the axis and the bifurcation sphere are not covered" in abstract,
                  "no boundary term": "no boundary term" in abstract, "action differences": "action differences only" in abstract,
                  "P = 0 sector": "the P = 0 sector only" in abstract, "no stability or uniqueness": "no stability or uniqueness claim" in abstract,
                  "stealth = GR metric, no new observable": "no new black-hole observable is claimed" in abstract,
                  "Lean shows the implication only": "A Lean proof shows the stated implication from its stated hypotheses only" in abstract,
                  "fitted": all(present_in(abstract, w) for w in (V("kappa"), V("share"), "FITTED")),
                  "counts and S18": present_in(abstract, V("drv_counts")) and present_in(abstract, V("drv21_s18")) and present_in(abstract, V("drv_r2")),
                  "four failing gates": present_in(abstract, V("t_fails")),
                  "law's potential not covered": "the law's own potential meets these zeros but is not continuous on the whole line, so it is not covered as stated" in abstract}
    d = " ".join(desc.split())
    limits_desc = {"one chart": "One chart, not an atlas; r = 0, the axis and the bifurcation sphere are not covered; the law's own potential is not covered as stated (above); no boundary term; action differences only; the P = 0 sector only; no stability or uniqueness claim" in d,
                   "law's potential": "meets W(0) = W'(0) = 0 but is not continuous on the whole real line, so these theorems do not cover it as stated" in d,
                   "Lean implication": "A Lean proof shows the stated implication from its stated hypotheses only" in d,
                   "no new observable": "no new black-hole observable is claimed" in d,
                   "fitted": "FITTED, not derived" in d, "counts": V("drv_counts") in d, "failing gates": V("t_fails") in d,
                   "correction": "Version 2 states each such sentence on the smooth class" in d}
    a13 = all(limits_pdf.values()) and all(limits_desc.values())
    P(f"A13 limits in the abstract (pages 1-2, before the box): {[k for k, v in limits_pdf.items() if not v] or 'all'} present; in the description: "
      f"{[k for k, v in limits_desc.items() if not v] or 'all'} present -> {'PASS' if a13 else 'FAIL'}"); ok &= a13
    disc_pdf = "Carroll has no connection to this work" in flat and "cited for that textbook result of general relativity only" in flat
    disc_abs = "Carroll is cited for that textbook result of general relativity only; he has no connection to this work" in abstract
    disc_desc = ("Carroll is cited for that textbook result of general relativity only and has no connection to this work" in d
                 and "is no longer a premise of the Lean result" in d)
    notprem = "it is no longer a premise of the Lean result" in flat and "it is no longer a premise of the Lean result" in abstract
    endorse = [m.group(0) for m in re.finditer(r".{0,40}endors.{0,20}", flat + " " + d, re.I) if not re.search(r"\b(not|nothing|no)\b", m.group(0), re.I)]
    d52 = present(V("d52")) and "the equation numbers come from the lead's reading of a copy of the PDF" in flat and "lead's reading" in d
    decfiles = [n for n in os.listdir(HERE) if "DECISION" in n.upper() or "REFEREE" in n.upper()
                or ("publish" in n.lower() and n != "BHN2_publish.py")]   # the gated publish script BHN2_publish.py and, after publication, its receipt are allowed
    a14 = disc_pdf and disc_abs and disc_desc and notprem and not endorse and d52 and not decfiles
    P(f"A14 Carroll disclaimer in the PDF {disc_pdf}, the abstract {disc_abs} and the description {disc_desc}; 'no longer a premise' in the PDF "
      f"and the abstract {notprem}; 'endorse' not negated: {endorse or 'none'}; D52 stated {d52}; decision or referee files, or a publish script other than the gated one, in "
      f"the kit folder: {decfiles or 'none'} -> {'PASS' if a14 else 'FAIL'}")
    ok &= a14
    a15, msg = a15_check(tex, pin, flat, abstract)
    P(f"A15 {msg} -> {'PASS' if a15 else 'FAIL'}"); ok &= a15
    ax = {k: at_pin(p) for k, p in AXOUT.items()}
    a16 = [t for t, k in NEW_THMS if t not in names or not re.search(
        r"^(?:'" + re.escape(t) + r"' depends on axioms|" + re.escape(t) + r" :) ?:?\s*\[(?:propext|Classical\.choice|Quot\.sound|, )*\]$", ax[k], re.M)]
    P(f"A16 {len(NEW_THMS)} later-lane theorems typed in the note and printed with standard axioms in their lane's output: "
      f"{'PASS' if not a16 else 'FAIL ' + str(a16)}"); ok &= not a16
    a17, msg17 = a17_check(tex, pin)
    P(f"A17 {msg17} -> {'PASS' if a17 else 'FAIL'}"); ok &= a17
    a18, msg18 = a18_check(tex)
    P(f"A18 {msg18} -> {'PASS' if a18 else 'FAIL'}"); ok &= a18
    a19, msg19 = a19_check(man)
    P(f"A19 {msg19} -> {'PASS' if a19 else 'FAIL'}"); ok &= a19
    P(f"\nAUDIT: {'PASS' if ok else 'FAIL'}")
    open(os.path.join(HERE, "BHN2_audit.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)


AXOUT = {"hil": "closure_2026_12_11/HIL1_hilbert_variation/hil1_axioms.out", "feq": "closure_2026_12_11/FEQ1_field_equations/feq1_axioms.out",
         "bhw": "closure_2026_12_11/BHW1_hole_wide_chart/bhw1_axioms.out", "a11": "closure_2026_12_10/BHS1_black_hole_solution/bhs1_a11_axioms.out",
         "nva": "closure_2026_12_11/NVA1_nonvacuity_audit/nva1_axioms.out"}
NEW_THMS = [(t, "hil") for t in ("HIL1.hilbert_variation", "HIL1.total_action_stationary", "HIL1.hilbert_sds", "HIL1.gravity_first_variation_zero",
                                 "HIL1.sds_background", "HIL1.EinG_sds", "HIL1.varOKs_nontrivial", "HIL1.varOK_trivial",
                                 "HIL1.A7s.div_integral_zero", "HIL1.A7s.matter_first_variation_zero", "HIL1.A7s.action_hasDeriv")] + \
           [(t, "feq") for t in ("FEQ1.hole_total_stationary", "FEQ1.total_variation")] + \
           [(t, "bhw") for t in ("BHW1.wide_total_stationary", "BHW1.wide_value_ne_zero", "BHW1.wide_background", "BHW1.horizon_variation",
                                 "BHW1.interior_variation")] + \
           [(t, "a11") for t in ("BHS1.A11.old_varOK_zero", "BHS1.A11.oldH_varOK_zero", "BHS1.A11.old_premise_zero", "BHS1.A11.varOK_nonvacuous",
                                 "BHS1.A11.new_premise_rejects_eval", "BHS1.A11.a7r_hypotheses_inhabited", "BHS1.A11.a9r_hypotheses_inhabited",
                                 "BHS1R.A7.stealth_action_stationary", "BHS1RH.A9.stationary_on_wide_domain")] + \
           [("NVA1.D.varOKH_trivial", "nva")]


CITED = os.path.join(HERE, "BHN2_Cited.lean")
STDSET = {"propext", "Classical.choice", "Quot.sound"}


def a18_check(tex):
    tn = set(n.replace(r"\_", "_") for n in re.findall(r"\\lean\{([^}]+)\}", tex))
    c = open(CITED, encoding="utf-8").read()
    cs, bad_alias = set(), []
    for m in re.finditer(r"(?m)^#print axioms (\S+)(?: -- as: (\S+))?$", c):
        if m.group(2):
            cs.add(m.group(2))
            if m.group(1).rsplit(".", 1) != [m.group(1).rsplit(".", 1)[0], m.group(2)] or m.group(1).rsplit(".", 1)[0] not in ("BHS1.A5", "BHS1.A6", "BHS1.A7"):
                bad_alias.append(m.group(0))
        else: cs.add(m.group(1))
    ns = set(re.findall(r"(?m)^open (\S+)$", c)); cs |= ns
    miss, extra = sorted(tn - cs), sorted(cs - tn)
    ok = not miss and not extra and not bad_alias and len(tn) > 0
    return ok, (f"names printed in the .tex {len(tn)}, listed in BHN2_Cited.lean {len(cs)} ({len(ns)} namespaces); printed but not compiled: "
                f"{miss or 'none'}; listed but not printed: {extra or 'none'}; short forms not in BHS1.A5/A6/A7: {bad_alias or 'none'}")


def a19_check(man):
    def rd(n):
        p = os.path.join(HERE, n)
        return open(p, encoding="utf-8").read() if os.path.exists(p) else ""
    b, ax, tw = rd("BHN2_lean_build.out"), rd("BHN2_lean_axioms.out"), rd("BHN2_lean_twins.out")
    end_ok = b.strip().endswith("BHN2 LEAN BUILD OK")
    m = re.search(r"BHN2_Cited\.lean sha256 ([0-9a-f]{64})", b)
    sha_now = hashlib.sha256(open(CITED, "rb").read()).hexdigest()
    sha_ok = bool(m) and m.group(1) == sha_now
    lines = [l for l in ax.splitlines() if l and not l.startswith("#")]
    def std(l):
        if l.endswith("does not depend on any axioms"): return True
        mm = re.search(r"depends on axioms: \[(.*)\]$", l)
        return bool(mm) and {a.strip() for a in mm.group(1).split(",")} <= STDSET
    nonstd = [l for l in lines if not std(l)]
    nprint = len(re.findall(r"(?m)^#print axioms ", open(CITED, encoding="utf-8").read()))
    mt = re.search(r"twins failing as required: (\d+)/(\d+); controls compiling as required: (\d+)/(\d+)", tw)
    tw_ok = bool(mt) and mt.group(1) == mt.group(2) and mt.group(3) == mt.group(4) and int(mt.group(2)) >= 4
    members = ["BHN2_Cited.lean", "BHN2_lean_build.py", "BHN2_lean_build.out", "BHN2_lean_axioms.out", "BHN2_lean_twins.out"]
    twins = [n for n in man["archived"] if n.startswith("lean_twins/")]
    arch_ok = all(n in man["archived"] for n in members) and len(twins) >= 4
    ok = end_ok and sha_ok and lines and not nonstd and len(lines) == nprint and tw_ok and arch_ok
    return ok, (f"build log ends 'BHN2 LEAN BUILD OK' {end_ok}; logged sha256 of BHN2_Cited.lean equals the file's {sha_ok}; axiom lines "
                f"{len(lines)} for {nprint} print lines, not on the standard axioms: {nonstd[:3] or 'none'}; twins "
                f"{mt.group(0) if mt else 'missing'}; outputs, Cited, build script and {len(twins)} twin files archived {arch_ok}")


def git_show(pin, path):
    return subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{path}"], capture_output=True, text=True).stdout.replace("`", "")


def pnf_entries(pin):
    """Entries of PNF1's reading of version 1 that are not FAITHFUL, from the two files at the pin."""
    first = git_show(pin, "closure_2026_12_11/PNF1_published_note_fidelity/PNF1_BHN1.md")
    second = git_show(pin, "closure_2026_12_11/PNF1_published_note_fidelity/PNF1_BHN1_PASS2.md")
    got = set()
    for line in first.splitlines():
        m = re.match(r"^\| (STRONGER IN PROSE|WEAKER IN PROSE|NOT DECIDED) \| \d+ \| ([\d, ]+?)(?: \(| \||$)", line)
        if m: got |= {int(x) for x in m.group(2).split(",") if x.strip()}
    for line in second.splitlines():
        m = re.match(r"^\| (\d+) \|[^|]*\|[^|]*\|[^|]*\| RE-GRADE (STRONGER|WEAKER)", line)
        if m: got.add(int(m.group(1)))
    return sorted(got)


def a15_check(tex, pin, flat, abstract):
    want = pnf_entries(pin)
    sec = re.search(r"\\section\{Changes from version~1\}\\label\{sec:changes\}(.*?)\\section\*\{References\}", tex, re.S)
    named = set()
    if sec:
        for m in re.finditer(r"entr(?:y|ies) ([\d, ]+)", sec.group(1)): named |= {int(x) for x in m.group(1).split(",") if x.strip()}
    ch = os.path.join(HERE, "CHANGES_FROM_V1.md")
    rows = set(int(m.group(1)) for m in re.finditer(r"(?m)^\| (\d+) \|", open(ch).read())) if os.path.exists(ch) else set()
    corr = "This version corrects version 1" in abstract and "only the zero variation" in abstract
    in_pdf = "Changes from version 1" in flat
    miss_t = [e for e in want if e not in named]; miss_c = [e for e in want if e not in rows]
    ok = bool(sec) and in_pdf and corr and len(want) >= 20 and not miss_t and not miss_c
    return ok, (f"correction sentence in the abstract {corr}; section 'Changes from version 1' in the .tex {bool(sec)} and the PDF {in_pdf}; "
                f"{len(want)} PNF1 entries not FAITHFUL {want}; not named in the section's table: {miss_t or 'none'}; "
                f"without a row in CHANGES_FROM_V1.md: {miss_c or 'none'}")


SCOPE_FIXED = "with $W(0)=W'(0)=F(0)=0$ in every theorem below, pointwise or integrated"
V1_TEX = "closure_2026_12_10/BHN1_black_hole_note_DRAFT/BHN1_black_hole_note_2026.tex"


def faithful_entries(pin):
    """(entry, version-1 line spec) of every first-reading entry graded FAITHFUL and not re-graded by the second."""
    first = git_show(pin, "closure_2026_12_11/PNF1_published_note_fidelity/PNF1_BHN1.md")
    regr = set(pnf_entries(pin)); rows, seen = [], set()
    for line in first.splitlines():
        m = re.match(r"^\| *(\d+) *\| *([\d ,\-]+) *\|", line)
        if not m: continue
        cells = [c.strip() for c in line.split("|")]
        g = [c for c in cells if c in ("FAITHFUL", "STRONGER IN PROSE", "WEAKER IN PROSE", "NOT A LEAN CLAIM", "NOT DECIDED")]
        e = int(m.group(1))
        if not g or e in seen: continue
        seen.add(e)
        if g[0] == "FAITHFUL" and e not in regr: rows.append((e, m.group(2)))
    return rows


def a17_check(tex, pin):
    n_fixed = tex.count(SCOPE_FIXED)
    narrow = re.findall(r"every (?:integrated|pointwise) theorem", tex)
    v1 = subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{V1_TEX}"], capture_output=True, text=True).stdout.split("\n")
    v2 = " ".join(tex.split())
    edited = []
    for e, spec in faithful_entries(pin):
        idx = set()
        for part in spec.split(","):
            part = part.strip()
            if "-" in part: a, b = part.split("-"); idx |= set(range(int(a), int(b) + 1))
            elif part: idx.add(int(part))
        txt = " ".join(" ".join(v1[i - 1] for i in sorted(idx) if 0 < i <= len(v1)).split())
        if any(s.strip() not in v2 for s in re.split(r"(?<=[.;:])\s+", txt) if len(s.strip()) > 25): edited.append(e)
    sec = re.search(r"\\section\{Changes from version~1\}\\label\{sec:changes\}(.*?)\\section\*\{References\}", tex, re.S)
    named = set()
    if sec:
        for m in re.finditer(r"entr(?:y|ies) ([\d, ]+)", sec.group(1)): named |= {int(x) for x in m.group(1).split(",") if x.strip()}
    ch = open(os.path.join(HERE, "CHANGES_FROM_V1.md")).read()
    part = ch.split("## FAITHFUL entries edited", 1)
    frows = set(int(m.group(1)) for m in re.finditer(r"(?m)^\| (\d+) \|", part[1])) if len(part) == 2 else set()
    miss_s = [e for e in edited if e not in named]; miss_c = [e for e in edited if e not in frows]
    ok = n_fixed == 1 and not narrow and edited and not miss_s and not miss_c
    return ok, (f"standing-scope fixed form present {n_fixed} time(s), narrower forms {narrow or 'none'}; FAITHFUL entries whose "
                f"version-1 sentences are edited {edited}; not named in the section: {miss_s or 'none'}; without a row in the "
                f"FAITHFUL table of CHANGES_FROM_V1.md: {miss_c or 'none'}")


def present_in(text, w):
    return norm(w) in text or sq(norm(w)) in sq(text)


if __name__ == "__main__":
    main()
