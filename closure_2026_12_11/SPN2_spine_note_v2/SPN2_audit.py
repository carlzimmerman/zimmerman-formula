#!/usr/bin/env python3
r"""SPN2 audit (version 2 of the SPN1 note; DRAFT, NOT PUBLISHED; adapted from SPN1_audit.py). Checks:
 A1 facts re-read from git at the pin equal SPN2_facts.json (every value);
 A2 every \\fact{key} in the .tex exists, and every fact is used at least once (report unused);
 A3 no decimal number typed in the body (before the References) outside \\fact{}, \\path{}, \\url{}, \\texttt{};
 A4 every other number typed in the body is a structural token on a stated allow-list (ids, dates, hashes, units),
    or equals a fact's value; the equation's typed law is checked against the law read from the record (A4e);
 A5 the build log ends BUILD: FINAL with 0 warnings and both md5 equal;
 A6 hygiene: no home path, no e-mail address, no repository URL, in any kit file and any archive member;
 A7 the record's words, the decision words and the gate tally (as the decision file states it) are in the PDF text;
 A8 every commit hash typed in the .tex exists and is an ancestor of the pin;
 A9 every number typed in the Zenodo description equals a fact, written as the note writes it; the title equals the
    note's title; the description carries the required limits phrases;
 A10 every archived record member equals `git show <pin>:<path>`, the pin is an ancestor of origin/main
    (`git merge-base --is-ancestor`), and the spine, the postulates, Carl's decision file, the fidelity check, version
    1's text, PNC1's Lean and run of record, ELV1 A6's result and KM1's script are members; members whose working copy
    differs from the pin are listed as information only (the archive and the note use the pin's copy, never the
    working copy);
 A11 the spine's row words at the pin (final table) count to the record's stated counts, version 1's words (step
    table) count to the second addendum's counts, and every row is in the note's table with both words;
 A12 every Lean name printed in the note (\lean{...}) is declared in the archived Lean sources (last component
    declared in a file that also carries the name's first component); PNC1's seven theorems are printed and each is
    in PNC1's archived axiom report with propext, Classical.choice and Quot.sound;
 A13 the abstract carries the sentence that this version 2 corrects version 1, the section "Changes from version 1"
    is present with one row per distinct gap (each gap's key present), and CHANGES_FROM_V1.md and README.md carry
    the fixed decision line;
 A14 wording: no "confirm", no "cold dark matter", no "owner" in the note, the kit's Markdown and the description;
    the withdrawn sentence "every open gap is named" is not asserted;
 A15 fixed forms: the S14b sentence (the action's constants placed at eps = alpha = 0 by the record's computer
    algebra, not Lean; the hypotheses of kin_entries and alpha2_clock), the PNC1 citations in rows S9, S13a, S13c,
    Section 4.1, Section 5, Open gaps and the changes table, "k is the coupling", and no "not a Lean lemma".
  --twin: (1) copies the facts, changes one value, and checks A1 catches it; (2) restores version 1's withdrawn
    abstract sentence and removes the changes section in a copy of the note, and checks A13 and A14 catch it
    (3) restores in Section 4.1 the first pin's sentence "For this route that argument is not a Lean lemma." and
    checks A15 catches it (exit 0 if all three caught).
Writes SPN2_audit.out (or SPN2_audit_twin.out). Reads no network. Adopts nothing."""
import hashlib, json, os, re, shutil, subprocess, sys, tempfile, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = os.path.join(HERE, "SPN2_spine_note_2026.tex"); PDF = TEX[:-4] + ".pdf"
out = []
def P(s): print(s, flush=True); out.append(s)


def reread(pin, dest):
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "SPN2_sources.py"), pin], capture_output=True, text=True)
    if r.returncode: sys.exit("sources failed: " + r.stdout + r.stderr)
    shutil.copy(os.path.join(HERE, "SPN2_facts.json"), dest)


def a1(facts_path):
    F = json.load(open(facts_path)); pin = F["pin"]
    tmp = tempfile.mkdtemp(); keep = os.path.join(tmp, "keep.json"); shutil.copy(os.path.join(HERE, "SPN2_facts.json"), keep)
    fresh = os.path.join(tmp, "fresh.json"); reread(pin, fresh); shutil.copy(keep, os.path.join(HERE, "SPN2_facts.json"))
    G = json.load(open(fresh))["facts"]; bad = [k for k in F["facts"] if F["facts"][k]["value"] != G.get(k, {}).get("value")]
    bad += [k for k in G if k not in F["facts"]]
    return bad, pin


# A4: structural tokens that may carry digits in the body, each with its reason
ALLOW = [
    (r"\\begin\{equation\}.*?\\end\{equation\}", "the law, checked in A4e"),
    (r"\$[^$]*\$", "inline math (symbols); its integers are checked in A4m"),
    (r"\b[0-9a-f]{10}\b", "commit hash, checked in A8"),
    (r"\b\d{4}-\d\d-\d\d[a-z]?\b", "decision date"),
    (r"December 2026", "calendar date"),
    (r"Lean~4", "software name"),
    (r"\b[A-Z][A-Za-z_\\]*\d+[A-Za-z0-9_]*\b", "gate, lane, step, postulate or rule id (G10c, DRV1, S10c, P14)"),
    (r"rule~[56]", "the record's rule names"),
    (r"version~?\s?[12]\b", "version of this note"),
    (r"\bAGC[~ ]\d+\b", "galaxy name"),
    (r"(?<=[A-Za-z.}][ \n])(?:19|20)\d\d\b|\((?:19|20)\d\d\)|et al\.\\ (?:19|20)\d\d\b", "literature year"),
    (r"\[\d+pt\]|\\itemsep\d+pt|p\{\d+\.\d+cm\}|\{\d+pt\}|\\small", "layout lengths"),
]
MATH_INTS = {"0", "1", "2", "3", "4", "8", "12", "14"}   # integers allowed inside inline math (exponents, 4 pi G, 8 pi G, bounds; 12: the literal of the kinetic coefficient (8 + 12 eps)/eps; 14: the aether constant c_14's index)


def strip_body(body):
    return re.sub(r"\\(fact|path|url|texttt|ref|label|lean)\{[^}]*\}", "", body)


DECL = re.compile(r"^\s*(?:@\[[^\]]*\]\s*)?(?:private\s+|protected\s+)?(?:noncomputable\s+)?(?:theorem|lemma|def|structure|abbrev|class|inductive|instance)\s+([^\s:({\[]+)", re.M)


PNC1_NAMES = ["PNC1.bianchi_route_no_dust", "PNC1.bianchi_route_nonempty", "PNC1.background_no_matter",
              "PNC1.interval_matter_member", "PNC1.comoving_member", "PNC1.comoving_member_nontrivial", "PNC1.no_global_lower"]


def a12(tex, zp):
    names = sorted(set(n.replace("\\_", "_") for n in re.findall(r"\\lean\{([^}]*)\}", tex)))
    decl = {}
    with zipfile.ZipFile(zp) as z:
        ax = z.read("SPN2_archive_2026/PNC1_published_note_corrections/pnc1_axioms.out").decode()
        for n in PNC1_NAMES:
            if n not in names: decl.setdefault("__missing__", []).append(n)
            if f"{n} : [propext, Classical.choice, Quot.sound]" not in ax: decl.setdefault("__axioms__", []).append(n)
        for m in z.namelist():
            if not m.endswith(".lean"): continue
            t = z.read(m).decode("utf-8", "ignore")
            for d in DECL.findall(t): decl.setdefault(d.split(".")[-1], []).append(t)
    undecl = ["not printed: " + n for n in decl.pop("__missing__", [])] + ["not in the axiom report: " + n for n in decl.pop("__axioms__", [])]
    for n in names:
        parts = n.split(".")
        hits = decl.get(parts[-1], [])
        if not any(parts[0] in t for t in hits): undecl.append(n)
    return names, undecl


GAP_KEYS = ["all-time classes", "S15 &", "S13b &", "S13d &", "S14a &", "null no-go", "stationary points", "slab, cylinder",
            "the tie &", "$\\kappa$ free", "premises &", "S12c (not decided)", "S14b (not decided)", "abstract count",
            "``every open gap is named''", "instances &", "record words"]
FIXED_LINE = "Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."


def a13(tex):
    bad = []
    ab = re.search(r"\\begin\{abstract\}(.*?)\\end\{abstract\}", tex, re.S)
    if not ab or "This version 2 corrects version 1" not in " ".join(ab.group(1).split()): bad.append("abstract sentence")
    if r"\section{Changes from version 1}" not in tex: bad.append("changes section")
    else:
        sec = tex.split(r"\section{Changes from version 1}")[1].split(r"\section{")[0]
        bad += ["row " + k for k in GAP_KEYS if k not in sec]
    for f in ("CHANGES_FROM_V1.md", "README.md"):
        p = os.path.join(HERE, f)
        if not os.path.exists(p) or FIXED_LINE not in open(p).read(): bad.append(f + " fixed line")
    return bad


def a14(tex, desc):
    bad = []
    texts = {"note": tex, "description": desc}
    for f in ("README.md", "README_FOR_READERS.md", "CHANGES_FROM_V1.md"):
        p = os.path.join(HERE, f)
        if os.path.exists(p): texts[f] = open(p).read()
    for k, t in texts.items():
        if re.search(r"confirm", t, re.I): bad.append(k + ": confirm")
        if re.search(r"cold\s+dark\s+matter", t, re.I): bad.append(k + ": cold dark matter")
        if re.search(r"\bowner", t, re.I): bad.append(k + ": owner")
    if re.search(r"(?<!``)[Ee]very\s+open\s+gap\s+is\s+named(?!'')", tex): bad.append("note: the withdrawn sentence is asserted")
    return bad


def sections(tex):
    """the note's pieces A15 reads: table rows by step, and sections / subsections by label"""
    tab = tex.split(r"\label{tab:spine}")[1].split(r"\end{longtable}")[0]
    rows = {l.split(" & ")[0].strip(): l for l in tab.splitlines() if " & " in l}
    def sec(label):
        t = tex.split(r"\label{" + label + "}")[1]
        return re.split(r"\\(?:sub)?section\*?\{", t)[0]
    cover = sec("sec:cover")
    return rows, cover, sec("sec:3d"), sec("sec:gaps"), sec("sec:changes"), sec("sec:notproved")


A15_S14B = [r"The Lean does not place action (A) in $(\varepsilon,\alpha)$.",
            r"KM1's script sets \texttt{\fact{km1_map}}",
            r"put the action's constants at $\varepsilon=\alpha=0$, outside this range",
            r"The scalar sector's health at the action's own constants is therefore not a statement of the spine; the placement at $\varepsilon=\alpha=0$ is the record's computer algebra, not Lean.",
            r"\lean{DRV1.kin\_entries} at $\eta=0$",
            r"\lean{DRV1.alpha2\_clock} asks $K_B\ne 0$, $c_2\ne 0$ and $c_{14}\ne 2$"]


def a15(tex):
    """fixed forms: the S14b sentence (computer algebra, not Lean) and the PNC1 citations where version 2 must carry
    them; the withdrawn sentence 'that argument is not a Lean lemma' absent"""
    bad = []; flat = lambda t: " ".join(t.split())
    rows, cover, s3d, gaps, chg, notp = sections(tex)
    L = lambda n: r"\lean{PNC1." + n.replace("_", r"\_") + "}"
    need = {"row S9": (rows.get("S9", ""), ["bianchi_route_no_dust"]),
            "row S13a": (rows.get("S13a", ""), ["comoving_member", "background_no_matter"]),
            "row S13c": (rows.get("S13c", ""), ["background_no_matter"]),
            "Section 4.1": (cover, ["bianchi_route_no_dust", "bianchi_route_nonempty", "background_no_matter",
                                    "interval_matter_member", "comoving_member", "comoving_member_nontrivial"]),
            "Section 5": (s3d, ["bianchi_route_no_dust"]),
            "Open gaps": (gaps, ["bianchi_route_no_dust", "background_no_matter"]),
            "changes table": (chg, ["bianchi_route_no_dust"])}
    for k, (t, ns) in need.items():
        bad += [f"{k}: {n}" for n in ns if L(n) not in t]
    bad += ["S14b: " + w[:50] for w in A15_S14B if flat(w) not in flat(cover)]
    if r"$\varepsilon=\alpha=0$" not in rows.get("S14b", ""): bad.append("row S14b: the action's constants")
    if "Here $k$ is the coupling" not in cover: bad.append("Section 4.1: k is the coupling")
    if re.search(r"not\s+a\s+Lean\s+lemma", tex): bad.append("note: 'not a Lean lemma' restored")
    return bad


def main():
    F = json.load(open(os.path.join(HERE, "SPN2_facts.json")))["facts"]
    if "--twin" in sys.argv:
        tmp = tempfile.mkdtemp(); t = os.path.join(tmp, "twin.json"); D = json.load(open(os.path.join(HERE, "SPN2_facts.json")))
        D["facts"]["c_proved"]["value"] = "27"; json.dump(D, open(t, "w"))
        bad, _ = a1(t); c1 = "c_proved" in bad
        P(f"TWIN 1: the PROVED count at the pin changed to 27 -> A1 {'CAUGHT' if c1 else 'NOT CAUGHT'} ({bad})")
        tex = open(TEX).read()
        mut = tex.replace("certifies formulas, not grades; this note\nadopts nothing", "certifies formulas, not grades. Every\nopen gap is named. This note adopts nothing")
        mut = mut.replace(r"\section{Changes from version 1}", r"\section{Notes}")
        desc = json.load(open(os.path.join(HERE, "SPN2_zenodo_metadata.json")))["metadata"]["description"]
        b13, b14 = a13(mut), a14(mut, desc); c2 = mut != tex and bool(b13) and bool(b14)
        P(f"TWIN 2: version 1's sentence 'Every open gap is named.' restored and the changes section renamed -> A13 "
          f"{'CAUGHT' if b13 else 'NOT CAUGHT'} ({b13}), A14 {'CAUGHT' if b14 else 'NOT CAUGHT'} ({b14})")
        mut3 = tex.replace("Since version 1 the record proves that the Bianchi route's class holds no universe with dust",
                           "For this route that argument is not a Lean lemma. Since version 1 the record proves that the Bianchi route's class holds no universe with dust")
        b15 = a15(mut3); c3 = mut3 != tex and bool(b15)
        P(f"TWIN 3: the first draft's sentence 'For this route that argument is not a Lean lemma.' restored in Section 4.1 -> A15 "
          f"{'CAUGHT' if b15 else 'NOT CAUGHT'} ({b15})")
        open(os.path.join(HERE, "SPN2_audit_twin.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if c1 and c2 and c3 else 1)
    ok = True
    bad, pin = a1(os.path.join(HERE, "SPN2_facts.json"))
    P(f"A1 {len(F)} facts re-read at {pin}: {'PASS' if not bad else 'FAIL ' + str(bad)}"); ok &= not bad
    tex = open(TEX).read()
    used = set(re.findall(r"\\fact\{([^}]+)\}", tex)); missing = used - set(F); unused = sorted(set(F) - used)
    P(f"A2 macros: {len(used)} used, missing {sorted(missing) or 'none'} -> {'PASS' if not missing else 'FAIL'}; unused facts (information): {unused or 'none'}")
    ok &= not missing
    body = tex.split(r"\section*{References}")[0].split(r"\begin{document}")[1]
    stripped = re.sub(r"p\{\d+\.\d+cm\}|@\{\}", "", strip_body(body))
    dec = re.findall(r"(?<![\w.])\d+\.\d+", re.sub(r"\\begin\{equation\}.*?\\end\{equation\}", "", stripped, flags=re.S))
    P(f"A3 typed decimals in the body: {dec or 'none'} -> {'PASS' if not dec else 'FAIL'}"); ok &= not dec
    s = stripped
    for rx, _ in ALLOW: s = re.sub(rx, " ", s, flags=re.S)
    left = re.findall(r"\d+", s)
    vals = {str(v["value"]) for v in F.values()}
    stray = [n for n in left if n not in vals]
    P(f"A4 other typed numbers outside the allow-list: {left or 'none'}; not equal to any fact: {stray or 'none'} -> {'PASS' if not stray else 'FAIL'}")
    ok &= not stray
    mints = [n for m in re.findall(r"\$[^$]*\$", stripped) for n in re.findall(r"\d+", m.replace(r"\log_{10}", ""))]
    badm = sorted({n for n in mints if n not in MATH_INTS})
    P(f"A4m integers inside inline math: {len(mints)}, outside the structural set {sorted(MATH_INTS)}: {badm or 'none'} -> {'PASS' if not badm else 'FAIL'}")
    ok &= not badm
    eqs = re.findall(r"\\begin\{equation\}(.*?)\\end\{equation\}", body, re.S)
    want_eq = (r"\begin{gathered} \mu(x)=F'(x^2)=\frac{x}{1+x},\qquad \nabla\cdot\Big[\mu\Big(\frac{|\nabla\phi|}{a_0}\Big)\nabla\phi\Big]=4\pi G\rho,"
               r"\\ \frac{g^2}{a_0+g}=g_N,\qquad \nu(y)=\frac{1}{2}+\sqrt{\frac{1}{4}+\frac{1}{y}} . \end{gathered}")
    want_tie = r"a_0=\kappa\,c\,\sqrt{G\rho_{\rm DE}}"
    law_ok = (len(eqs) == 2 and " ".join(eqs[0].split()) == " ".join(want_eq.split()) and " ".join(eqs[1].split()) == want_tie
              and F["law"]["value"] == "nu(y) = 1/2 + sqrt(1/4 + 1/y)"
              and F["law_g"]["value"] == "g^2 / (a0 + g) = g_N" and F["a0_law"]["value"] == "a0 = kappa c sqrt(G rho_DE)"
              and F["mu_def"]["value"] == "F'(x^2) = x/(1 + x)" and F["field_eq"]["value"] == "div(mu(abs(grad phi)/a0) grad phi) = 4 pi G rho")
    P(f"A4e the two equations as typed render the record's mu {F['mu_def']['value']!r}, field equation {F['field_eq']['value']!r}, "
      f"law {F['law_g']['value']!r}, {F['law']['value']!r} (theorems) and, apart, the tie {F['a0_law']['value']!r} (postulates): {'PASS' if law_ok else 'FAIL'}")
    ok &= law_ok
    b = open(os.path.join(HERE, "SPN2_build.out")).read()
    m = re.findall(r"md5 (\w+); warnings (\d+)", b); a5 = b.strip().endswith("BUILD: FINAL") and len({x for x, _ in m}) == 1 and all(w == "0" for _, w in m)
    P(f"A5 build: {'PASS' if a5 else 'FAIL'} ({m})"); ok &= a5
    def dirty(s):
        return ("/" + "Users/" in s or re.search("carl" + "z", s, re.I) or "zimmerman" + "-formula" in s.lower()
                or "git" + "hub.com/" in s.lower() or re.search(r"[\w.]+@[\w-]+\.[a-z]{2,}", s.replace("noreply@anthropic.com", "")))
    hits = []
    for n in sorted(os.listdir(HERE)):
        if n.endswith((".py", ".tex", ".json", ".md", ".txt", ".out")) and dirty(open(os.path.join(HERE, n), errors="ignore").read()): hits.append(n)
    zp = os.path.join(HERE, "SPN2_archive_2026.zip")
    with zipfile.ZipFile(zp) as z:
        names = z.namelist()
        for n in names:
            if dirty(z.read(n).decode("utf-8", "ignore")): hits.append("archive:" + n)
    P(f"A6 hygiene (kit files and archive members): {hits or 'clean'} -> {'PASS' if not hits else 'FAIL'}"); ok &= not hits
    txt = subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout
    txt = re.sub(r"\n\d+\n+\f", "\n", txt)          # page numbers at page breaks
    flat = " ".join(txt.split()).replace("- ", "-").replace("\u2019", "'").replace("\ufb03", "ffi").replace("\ufb01", "fi").replace("\ufb00", "ff").replace("\ufb02", "fl")
    words = [F[k]["value"] for k in ("spine_word", "nu_derived", "p1_status", "e1_s2b", "e1_s9", "e2_word", "e2_c", "pn_a2w",
                                     "pn_hold", "pn_einstein", "dec_541", "dec_g0b", "dec_g0b_letter", "bst_title", "bst_kw",
                                     "bst_xw", "kappa_word", "a1_mut_why", "cln_doi", "mathlib_rev", "lean_tc",
                                     "a3_word", "a5_weak", "hl_plain", "hl_hud", "hl_sparc", "hl_m4", "res_s2b", "res_s14b", "e1a5_word",
                                     "w2_nva1", "w2_pnf1", "w2_gcw1", "w2_tps1_tail", "e1a6_u", "e1a6_b", "pnc_build", "pnc_axioms", "pnc_twins", "nva_bg_none", "s9_scope", "s15_v1", "s13b_v1", "v1_doi", "fcn_doi")]
    words += [f"{F['t_pass']['value']} PASSES / {F['t_fail']['value']} FAILS ({F['t_fails']['value']}) / {F['t_nd']['value']} NOT DECIDED / {F['t_nogo']['value']} NO-GO"]
    words += [f"{F['c_proved']['value']} PROVED, {F['c_pdisc']['value']} PROVED-DISCRETE, {F['c_cwn']['value']} COMPLETE-WITH-NUMERICS"]
    words += ["adopts nothing and changes no gate word", "not peer reviewed", "never pooled", "does not say the data favour form B",
              "gravitating field component", "certifies formulas, not grades"]
    def norm(w): return " ".join(w.replace("\u2019", "'").replace("<=", "\u2264").replace(">=", "\u2265").replace("^", "").split())   # pdftotext prints superscripts inline
    acks = []
    miss = [w for w in words if norm(w) not in flat]
    squash = lambda t: re.sub(r"[\s-]", "", t)        # line-end hyphenation inside ids (2014B-0404) is not text
    am = [a[:40] for a in acks if squash(a) not in squash(flat)]
    P(f"A7 {len(words)} record words, decision words and the tally present in the PDF text: "
      f"{'PASS' if not miss and not am else 'FAIL ' + str(miss + am)}"); ok &= not miss and not am
    hashes = sorted(set(re.findall(r"\b[0-9a-f]{10}\b", tex)))
    badh = [h for h in hashes if subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", h, pin], capture_output=True).returncode]
    P(f"A8 {len(hashes)} commit hashes ancestors of the pin: {'PASS' if not badh else 'FAIL ' + str(badh)}"); ok &= not badh
    meta = json.load(open(os.path.join(HERE, "SPN2_zenodo_metadata.json")))["metadata"]; desc = meta["description"]
    V = lambda k: F[k]["value"]
    want = [f"{V('n_rows9')} steps", f"{V('c_proved')} PROVED", f"{V('c_pdisc')} PROVED-DISCRETE", f"{V('c_cwn')} COMPLETE-WITH-NUMERICS",
            f"{V('c_post')} POSTULATE", f"{V('c_fit')} FITTED", f"{V('c_open')} OPEN", f"{V('n_partial')} PROVED (PARTIAL)",
            V("law"), V("a0_can"), V("a0_alt"), f"kappa = {V('kappa')}", V("share"), f"{V('bst_n')} self-consistency closures",
            V("pn_a2w"), V("t_letter"), f"{V('t_pass')} PASSES / {V('t_fail')} FAILS / {V('t_nd')} NOT DECIDED / {V('t_nogo')} NO-GO",
            V("cln_doi"), V("v1_doi"), "This version 2 corrects version 1", "not peer reviewed",
            "adopts nothing and changes no gate word", "Footings never pooled", "does not say the data favour"]
    a9 = [w for w in want if w not in desc]
    nums = re.findall(r"(?<![\w.])[+-]?\d+(?:\.\d+)?(?:e-\d+)?",
                      re.sub(r"10\.5281/zenodo\.\d+|version [12]|\b[A-Z][A-Za-z_]*\d+[A-Za-z0-9_]*\b|\b\d{4}-\d\d-\d\d\b|s\^-2|1/2 \+ sqrt\(1/4 \+ 1/y\)|Lean 4|rule 6|AGC \d+", "", desc))
    known = set()
    for k, v in F.items():
        known.add(str(v["value"]))
        if v.get("fmt"): known.add(format(v["value"], v["fmt"]))
        known.update(re.findall(r"[+-]?\d+(?:\.\d+)?(?:e-\d+)?", str(v["value"])))
    strayd = [n for n in nums if n not in known and n.lstrip("+") not in known]
    title_tex = " ".join(re.search(r"\\title\{(.*?)\}\n\\author", tex, re.S).group(1).replace(r"\\[2pt]", " ").split())
    full = json.load(open(os.path.join(HERE, "SPN2_zenodo_metadata.json")))
    t_ok = (title_tex == meta["title"] and meta["version"] == "2.0" and meta["related_identifiers"] == []
            and full["built_from"]["record"].startswith(f"NEW VERSION of record {V('v1_dep')} (concept DOI {V('v1_concept')})"))
    P(f"A9 description: phrases vs facts {'PASS' if not a9 else 'FAIL ' + str(a9)}; numbers not in any fact: {strayd or 'none'}; "
      f"title equals the note's, version 2.0, new version of record {V('v1_dep')}: {'PASS' if t_ok else 'FAIL ' + repr(title_tex)}")
    ok &= not a9 and not strayd and t_ok
    man = json.load(open(os.path.join(HERE, "SPN2_archive_manifest.json")))
    diff = []; wdiff = []
    for n, src in man["sources"].items():
        if src.startswith(os.path.relpath(HERE, ROOT) + "/"): continue
        r = subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{src}"], capture_output=True)
        if r.returncode or hashlib.sha256(r.stdout).hexdigest() != man["archived"][n]: diff.append(src)
        wp = os.path.join(ROOT, src)
        if not os.path.exists(wp) or hashlib.sha256(open(wp, "rb").read()).hexdigest() != man["archived"][n]: wdiff.append(src)
    need = ["DRV1_derivation_spine/SPINE.md", "DRV1_derivation_spine/POSTULATES.md", "DRV1_derivation_spine/RESULT.md",
            "DRV1_derivation_spine/FROZEN_CRITERIA_A9.md", "decisions/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md",
            "lean/DRV1.lean", "lean/lean-toolchain", "PNF1_published_note_fidelity/VERDICT.md",
            "PNF1_published_note_fidelity/PNF1_SPN1.md", "PNF1_published_note_fidelity/PNF1_SPN1_PASS2.md",
            "SPN1_version1/SPN1_spine_note_2026.tex", "SPN1_version1/SPN1_record.json", "CHANGES_FROM_V1.md",
            "PNC1_published_note_corrections/PNC1_NonVacuity.lean", "PNC1_published_note_corrections/pnc1_axioms.out",
            "PNC1_published_note_corrections/pnc1_twins.out", "PNC1_published_note_corrections/pnc1_lane_build.out",
            "ELV1_variation_and_bianchi/RESULT_A6.md", "KM1_khronon_momentum/KM1_khronon_carries_phantom.py",
            "NVA1_nonvacuity_audit/NVA1_C1.lean", "NVA1_nonvacuity_audit/NVA1_A2.lean"]
    ack_in = all(n in man["archived"] for n in need) and man["pin"] == pin
    anc = subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", pin, "origin/main"], capture_output=True).returncode == 0
    P(f"A10 {len(man['archived'])} archive members; record members equal the pin's copies: {'PASS' if not diff else 'FAIL ' + str(diff)}; "
      f"working copies differing from the pin (information; the pin's copy is archived): {wdiff or 'none'}; spine, postulates, result, A9 rules, decision, fidelity check, "
      f"version 1, PNC1, ELV1 A6, KM1 and Lean sources archived: {'PASS' if ack_in else 'FAIL'}; pin {pin} an ancestor of origin/main: {'PASS' if anc else 'FAIL'}")
    ok &= not diff and ack_in and anc
    import collections
    cnt = collections.Counter(v["value"] for k, v in F.items() if k.startswith("w_"))
    a11 = (sum(cnt.values()) == int(V("n_rows")) and cnt["PROVED"] == int(V("n_proved")) and cnt["PROVED (PARTIAL)"] == int(V("n_partial"))
           and cnt["POSTULATE"] == int(V("n_postrow")) and cnt["POSTULATE-FITTED"] == int(V("n_fitrow")))
    fc = collections.Counter(v["value"] for k, v in F.items() if k.startswith("fw_") and k != "fw_S18")
    a11f = (sum(fc.values()) == int(V("n_rows9")) and fc["PROVED"] == int(V("c_proved")) and fc["PROVED-DISCRETE"] == int(V("c_pdisc"))
            and fc["COMPLETE-WITH-NUMERICS"] == int(V("c_cwn")) and fc["POSTULATE"] == int(V("c_post")) and fc["FITTED"] == int(V("c_fit"))
            and fc["OPEN"] == int(V("c_open")) and F["fw_S18"]["value"] == "OPEN" and int(V("c_open18")) == 1
            and int(V("n_rows18")) == int(V("n_rows9")) + 1)
    tab = tex.split(r"\label{tab:spine}")[1].split(r"\end{longtable}")[0]
    rows_in = (len(re.findall(r"\\fact\{w_S", tab)) == int(V("n_rows")) and len(re.findall(r"\\fact\{fw_S", tab)) == int(V("n_rows18"))
               and all(f"\\fact{{w_{r}}}" in tab for r in [k[2:] for k in F if k.startswith("w_S")])
               and all(f"\\fact{{fw_{r}}}" in tab for r in [k[3:] for k in F if k.startswith("fw_S")]))
    P(f"A11 words at the pin (final table) {dict(fc)} + S18 {F['fw_S18']['value']} equal the record's counts {V('c_proved')} / {V('c_pdisc')} / "
      f"{V('c_cwn')} / {V('c_post')} / {V('c_fit')} / {V('c_open')} + {V('c_open18')}: {'PASS' if a11f else 'FAIL'}; version 1's words {dict(cnt)} "
      f"equal the second addendum's counts: {'PASS' if a11 else 'FAIL'}; every row in the note's table with both words: {'PASS' if rows_in else 'FAIL'}")
    ok &= a11 and a11f and rows_in
    names, undecl = a12(tex, zp)
    P(f"A12 {len(names)} Lean names printed; not declared in the archived Lean sources: {undecl or 'none'} -> {'PASS' if not undecl else 'FAIL'}")
    ok &= not undecl
    bad13 = a13(tex)
    P(f"A13 abstract's correction sentence, changes section with every gap's row, fixed lines: {'PASS' if not bad13 else 'FAIL ' + str(bad13)}")
    ok &= not bad13
    bad14 = a14(tex, desc)
    P(f"A14 wording (no confirm / cold dark matter / owner; the withdrawn sentence not asserted): {'PASS' if not bad14 else 'FAIL ' + str(bad14)}")
    ok &= not bad14
    bad15 = a15(tex)
    P(f"A15 S14b sentence (record's computer algebra, not Lean) and the PNC1 citations in rows S9, S13a, S13c, Section 4.1, Section 5, Open gaps and the changes table; 'not a Lean lemma' absent: {'PASS' if not bad15 else 'FAIL ' + str(bad15)}")
    ok &= not bad15
    P(f"\nAUDIT: {'PASS' if ok else 'FAIL'}")
    open(os.path.join(HERE, "SPN2_audit.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
