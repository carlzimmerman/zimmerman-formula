#!/usr/bin/env python3
"""SPN1 audit (DRAFT, NOT PUBLISHED; adapted from HUDN1_audit.py). Checks:
 A1 facts re-read from git at the pin equal SPN1_facts.json (every value);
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
 A10 every archived record member equals the copy committed at local HEAD (what the publish gate checks), and the
    spine, the postulates and Carl's decision file are members;
 A11 the spine's row words (read from SPINE.md) count to the record's stated counts, and every row is in the
    note's table.
  --twin: copies the facts, changes one value, and checks A1 catches it (exit 0 if caught).
Writes SPN1_audit.out (or SPN1_audit_twin.out). Reads no network. Adopts nothing."""
import hashlib, json, os, re, shutil, subprocess, sys, tempfile, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = os.path.join(HERE, "SPN1_spine_note_2026.tex"); PDF = TEX[:-4] + ".pdf"
out = []
def P(s): print(s, flush=True); out.append(s)


def reread(pin, dest):
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "SPN1_sources.py"), pin], capture_output=True, text=True)
    if r.returncode: sys.exit("sources failed: " + r.stdout + r.stderr)
    shutil.copy(os.path.join(HERE, "SPN1_facts.json"), dest)


def a1(facts_path):
    F = json.load(open(facts_path)); pin = F["pin"]
    tmp = tempfile.mkdtemp(); keep = os.path.join(tmp, "keep.json"); shutil.copy(os.path.join(HERE, "SPN1_facts.json"), keep)
    fresh = os.path.join(tmp, "fresh.json"); reread(pin, fresh); shutil.copy(keep, os.path.join(HERE, "SPN1_facts.json"))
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
    (r"rule~6", "the record's rule name"),
    (r"\bAGC[~ ]\d+\b", "galaxy name"),
    (r"(?<=[A-Za-z.}] )(?:19|20)\d\d\b|\((?:19|20)\d\d\)|et al\.\\ (?:19|20)\d\d\b", "literature year"),
    (r"\[\d+pt\]|\\itemsep\d+pt|p\{\d+\.\d+cm\}|\{\d+pt\}|\\small", "layout lengths"),
]
MATH_INTS = {"0", "1", "2", "3", "4", "8"}   # integers allowed inside inline math (exponents, 4 pi G, 8 pi G, bounds)


def strip_body(body):
    return re.sub(r"\\(fact|path|url|texttt|ref|label)\{[^}]*\}", "", body)


def main():
    F = json.load(open(os.path.join(HERE, "SPN1_facts.json")))["facts"]
    if "--twin" in sys.argv:
        tmp = tempfile.mkdtemp(); t = os.path.join(tmp, "twin.json"); D = json.load(open(os.path.join(HERE, "SPN1_facts.json")))
        D["facts"]["n_proved"]["value"] = "27"; json.dump(D, open(t, "w"))
        bad, _ = a1(t); caught = "n_proved" in bad
        P(f"TWIN: the spine's PROVED count changed to 27 -> A1 {'CAUGHT' if caught else 'NOT CAUGHT'} ({bad})")
        open(os.path.join(HERE, "SPN1_audit_twin.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if caught else 1)
    ok = True
    bad, pin = a1(os.path.join(HERE, "SPN1_facts.json"))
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
    eq = re.search(r"\\begin\{equation\}(.*?)\\end\{equation\}", body, re.S).group(1)
    want_eq = (r"\begin{gathered} \mu(x)=F'(x^2)=\frac{x}{1+x},\qquad \nabla\cdot\Big[\mu\Big(\frac{|\nabla\phi|}{a_0}\Big)\nabla\phi\Big]=4\pi G\rho,"
               r"\\ \frac{g^2}{a_0+g}=g_N,\qquad \nu(y)=\frac{1}{2}+\sqrt{\frac{1}{4}+\frac{1}{y}},\qquad a_0=\kappa\,c\,\sqrt{G\rho_{\rm DE}} . \end{gathered}")
    law_ok = (" ".join(eq.split()) == " ".join(want_eq.split()) and F["law"]["value"] == "nu(y) = 1/2 + sqrt(1/4 + 1/y)"
              and F["law_g"]["value"] == "g^2 / (a0 + g) = g_N" and F["a0_law"]["value"] == "a0 = kappa c sqrt(G rho_DE)"
              and F["mu_def"]["value"] == "F'(x^2) = x/(1 + x)" and F["field_eq"]["value"] == "div(mu(abs(grad phi)/a0) grad phi) = 4 pi G rho")
    P(f"A4e the equation as typed renders the record's mu {F['mu_def']['value']!r}, field equation {F['field_eq']['value']!r}, "
      f"law {F['law_g']['value']!r}, {F['law']['value']!r}, tie {F['a0_law']['value']!r}: {'PASS' if law_ok else 'FAIL'}")
    ok &= law_ok
    b = open(os.path.join(HERE, "SPN1_build.out")).read()
    m = re.findall(r"md5 (\w+); warnings (\d+)", b); a5 = b.strip().endswith("BUILD: FINAL") and len({x for x, _ in m}) == 1 and all(w == "0" for _, w in m)
    P(f"A5 build: {'PASS' if a5 else 'FAIL'} ({m})"); ok &= a5
    def dirty(s):
        return ("/" + "Users/" in s or re.search("carl" + "z", s, re.I) or "zimmerman" + "-formula" in s.lower()
                or "git" + "hub.com/" in s.lower() or re.search(r"[\w.]+@[\w-]+\.[a-z]{2,}", s.replace("noreply@anthropic.com", "")))
    hits = []
    for n in sorted(os.listdir(HERE)):
        if n.endswith((".py", ".tex", ".json", ".md", ".txt", ".out")) and dirty(open(os.path.join(HERE, n), errors="ignore").read()): hits.append(n)
    zp = os.path.join(HERE, "SPN1_archive_2026.zip")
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
                                     "a3_word", "a5_weak", "hl_plain", "hl_hud", "hl_sparc", "hl_m4")]
    words += [f"{F['t_pass']['value']} PASSES / {F['t_fail']['value']} FAILS ({F['t_fails']['value']}) / {F['t_nd']['value']} NOT DECIDED / {F['t_nogo']['value']} NO-GO"]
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
    meta = json.load(open(os.path.join(HERE, "SPN1_zenodo_metadata.json")))["metadata"]; desc = meta["description"]
    V = lambda k: F[k]["value"]
    want = [f"{V('n_rows')} steps", f"{V('n_proved')} PROVED", f"{V('n_partial')} PROVED (PARTIAL)", V("law"), V("a0_can"), V("a0_alt"),
            f"kappa = {V('kappa')}", V("share"), f"{V('bst_n')} self-consistency closures", V("pn_a2w"), V("t_letter"),
            f"{V('t_pass')} PASSES / {V('t_fail')} FAILS / {V('t_nd')} NOT DECIDED / {V('t_nogo')} NO-GO", V("cln_doi"),
            "not peer reviewed", "adopts nothing and changes no gate word", "Footings never pooled", "does not say the data favour"]
    a9 = [w for w in want if w not in desc]
    nums = re.findall(r"(?<![\w.])[+-]?\d+(?:\.\d+)?(?:e-\d+)?",
                      re.sub(r"10\.5281/zenodo\.\d+|\b[A-Z][A-Za-z_]*\d+[A-Za-z0-9_]*\b|\b\d{4}-\d\d-\d\d\b|s\^-2|1/2 \+ sqrt\(1/4 \+ 1/y\)|Lean 4|rule 6|AGC \d+", "", desc))
    known = set()
    for k, v in F.items():
        known.add(str(v["value"]))
        if v.get("fmt"): known.add(format(v["value"], v["fmt"]))
        known.update(re.findall(r"[+-]?\d+(?:\.\d+)?(?:e-\d+)?", str(v["value"])))
    strayd = [n for n in nums if n not in known and n.lstrip("+") not in known]
    title_tex = " ".join(re.search(r"\\title\{(.*?)\}\n\\author", tex, re.S).group(1).replace(r"\\[2pt]", " ").split())
    t_ok = title_tex == meta["title"]
    P(f"A9 description: phrases vs facts {'PASS' if not a9 else 'FAIL ' + str(a9)}; numbers not in any fact: {strayd or 'none'}; "
      f"title equals the note's: {'PASS' if t_ok else 'FAIL ' + repr(title_tex)}")
    ok &= not a9 and not strayd and t_ok
    man = json.load(open(os.path.join(HERE, "SPN1_archive_manifest.json")))
    diff = []
    for n, src in man["sources"].items():
        if src.startswith(os.path.relpath(HERE, ROOT) + "/"): continue
        r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{src}"], capture_output=True)
        if r.returncode or hashlib.sha256(r.stdout).hexdigest() != man["archived"][n]: diff.append(src)
    need = ["DRV1_derivation_spine/SPINE.md", "DRV1_derivation_spine/POSTULATES.md", "DRV1_derivation_spine/RESULT.md",
            "decisions/CARLS_DECISION_2026-12-10_5P41_READ_AS_FREE.md", "lean/DRV1.lean", "lean/lean-toolchain"]
    ack_in = all(n in man["archived"] for n in need)
    P(f"A10 {len(man['archived'])} archive members; record members equal local HEAD's copies: {'PASS' if not diff else 'FAIL ' + str(diff)}; "
      f"spine, postulates, result, decision and Lean sources archived: {'PASS' if ack_in else 'FAIL'}")
    ok &= not diff and ack_in
    import collections
    cnt = collections.Counter(v["value"] for k, v in F.items() if k.startswith("w_"))
    a11 = (sum(cnt.values()) == int(V("n_rows")) and cnt["PROVED"] == int(V("n_proved")) and cnt["PROVED (PARTIAL)"] == int(V("n_partial"))
           and cnt["POSTULATE"] == int(V("n_postrow")) and cnt["POSTULATE-FITTED"] == int(V("n_fitrow")))
    rows_in = len(re.findall(r"\\fact\{w_S", tex)) == int(V("n_rows"))
    P(f"A11 spine words from SPINE.md {dict(cnt)} equal the record's counts {V('n_rows')} / {V('n_proved')} / {V('n_partial')} / "
      f"{V('n_postrow')} / {V('n_fitrow')}: {'PASS' if a11 else 'FAIL'}; every row in the note's table: {'PASS' if rows_in else 'FAIL'}")
    ok &= a11 and rows_in
    P(f"\nAUDIT: {'PASS' if ok else 'FAIL'}")
    open(os.path.join(HERE, "SPN1_audit.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
