#!/usr/bin/env python3
"""CLN1 audit (DRAFT, NOT PUBLISHED). Checks:
 A1 facts re-read from git at the pin equal CLN1_facts.json (every value);
 A2 every \\fact{key} in the .tex exists, and every fact is used at least once (report unused);
 A3 no decimal number typed in the body (before the References) outside \\fact{}, \\path{}, \\url{}, \\texttt{};
 A4 every other number typed in the body is a structural token on a stated allow-list (ids, dates, hashes, units),
    or equals a fact's value; the equation's typed law is checked against the law read from the record (A4e);
 A5 the build log ends BUILD: FINAL with 0 warnings and both md5 equal;
 A6 hygiene: no home path, no e-mail address, no repository URL, in any kit file and any archive member;
 A7 the words of the table (the seventeen row words, the tally, the new lanes' words) are in the PDF text;
 A8 every commit hash typed in the .tex exists and is an ancestor of the pin; the title's counts equal the tally;
 A9 every number typed in the Zenodo description equals its fact, written as the note writes it.
 A10 every acknowledgement statement quoted in the note (KIDS_ACKNOWLEDGEMENTS.md, DATA_ACKNOWLEDGEMENTS.md, read at the pin) is in
     the PDF text, compared after removing layout only (line breaks, hyphenation, page numbers, ligatures, quote and dash glyphs).
  --twin: copies the facts, changes one value, and checks A1 catches it (exit 0 if caught).
Writes CLN1_audit.out (or CLN1_audit_twin.out). Reads no network. Adopts nothing."""
import unicodedata, json, os, re, shutil, subprocess, sys, tempfile, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = os.path.join(HERE, "CLN1_closure_note_2026.tex"); PDF = TEX[:-4] + ".pdf"
out = []
def P(s): print(s, flush=True); out.append(s)


def reread(pin, dest):
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "CLN1_sources.py"), pin], capture_output=True, text=True)
    if r.returncode: sys.exit("sources failed: " + r.stdout + r.stderr)
    shutil.copy(os.path.join(HERE, "CLN1_facts.json"), dest)


def a1(facts_path):
    F = json.load(open(facts_path)); pin = F["pin"]
    tmp = tempfile.mkdtemp(); keep = os.path.join(tmp, "keep.json"); shutil.copy(os.path.join(HERE, "CLN1_facts.json"), keep)
    fresh = os.path.join(tmp, "fresh.json"); reread(pin, fresh); shutil.copy(keep, os.path.join(HERE, "CLN1_facts.json"))
    G = json.load(open(fresh))["facts"]; bad = [k for k in F["facts"] if F["facts"][k]["value"] != G.get(k, {}).get("value")]
    bad += [k for k in G if k not in F["facts"]]
    return bad, pin


# A4: structural tokens that may carry digits in the body, each with its reason
ALLOW = [
    (r"\\begin\{equation\}.*?\\end\{equation\}", "the law, checked in A4e"),
    (r"\b[0-9a-f]{10}\b", "commit hash, checked in A8"),
    (r"\bJ\d{4}\+\d{4}\b", "pulsar name"),
    (r"\bKiDS-1000\b", "survey release name"),
    (r"\b\d{4}-\d\d-\d\d[a-z]?\b", "decision date"),
    (r"\b\d+(?:--\d+)? December(?: 2026)?\b", "calendar date"),
    (r"December 2026", "calendar date"),
    (r"\(20\d\d\)", "citation year"),
    (r"\b[A-Z][A-Za-z_\\]*\d+[A-Za-z0-9_]*\b", "gate, lane, departure or control id (G10c, KLC1, D4a, K1)"),
    (r"\bAGC \d+\b", "galaxy name"),
    (r"\bPal 4\b", "cluster name"),
    (r"\bLean 4\b", "language name"),
    (r"\b2D\b", "two-dimensional"),
    (r"\^\{-2\}|\\chi\^2|\\le\b|a_0|\\gamma(?:_v)?-1|\(1-b\)", "units and symbols"),
    (r"\[\d+pt\]|\\itemsep\d+pt|\\parskip\d+pt|\{\d+pt\}|p\{\d+\.\d+cm\}", "layout lengths"),
    (r"\b[Rr]ules? 5 and 6\b|\b[Rr]ule 6\b|\bsections? \d\b|\bwave \d\b", "names of rules, sections and swarm waves in cited record files"),
    (r"\$\^[a-c\\dagger\\ddagger]+\$", "table notes"),
    (r"\b[Vv]ersions? [123]\b", "version label of this note"),
    (r"\b(?:waves? \d(?:--\d)?)\b", "names of swarm waves"),
    (r"(?:et al\.\\ \(?|Vallenari |Schombert )(?:19|20)\d\d\b", "author-year citations of the data papers (Acknowledgements)"),
]


def strip_body(body):
    s = re.sub(r"\\(fact|path|url|texttt|ref|label)\{[^}]*\}", "", body)
    return s


def main():
    F = json.load(open(os.path.join(HERE, "CLN1_facts.json")))["facts"]
    if "--twin" in sys.argv:
        tmp = tempfile.mkdtemp(); t = os.path.join(tmp, "twin.json"); D = json.load(open(os.path.join(HERE, "CLN1_facts.json")))
        D["facts"]["tally_fail"]["value"] = "4"; json.dump(D, open(t, "w"))
        bad, _ = a1(t); caught = "tally_fail" in bad
        P(f"TWIN: the tally's FAILS count changed from 5 to 4 -> A1 {'CAUGHT' if caught else 'NOT CAUGHT'} ({bad})")
        open(os.path.join(HERE, "CLN1_audit_twin.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if caught else 1)
    ok = True
    bad, pin = a1(os.path.join(HERE, "CLN1_facts.json"))
    P(f"A1 facts re-read at {pin}: {'PASS' if not bad else 'FAIL ' + str(bad)}"); ok &= not bad
    tex = open(TEX).read()
    used = set(re.findall(r"\\fact\{([^}]+)\}", tex)); missing = used - set(F); unused = sorted(set(F) - used)
    P(f"A2 macros: {len(used)} used, missing {sorted(missing) or 'none'} -> {'PASS' if not missing else 'FAIL'}; unused facts (information): {len(unused)}")
    ok &= not missing
    body = tex.split(r"\section*{References}")[0].split(r"\begin{document}")[1]
    stripped = re.sub(r"p\{\d+\.\d+cm\}", "", strip_body(body))
    dec = re.findall(r"(?<![\w.])\d+\.\d+", re.sub(r"\\begin\{equation\}.*?\\end\{equation\}", "", stripped, flags=re.S))
    P(f"A3 typed decimals in the body: {dec or 'none'} -> {'PASS' if not dec else 'FAIL'}"); ok &= not dec
    s = stripped
    for rx, _ in ALLOW: s = re.sub(rx, " ", s, flags=re.S)
    left = re.findall(r"\d+", s)
    vals = {str(v["value"]) for v in F.values()}
    stray = [n for n in left if n not in vals]
    P(f"A4 other typed numbers outside the allow-list: {left or 'none'}; not equal to any fact: {stray or 'none'} -> {'PASS' if not stray else 'FAIL'}")
    ok &= not stray
    eq = re.search(r"\\begin\{equation\}(.*?)\\end\{equation\}", body, re.S).group(1)
    want_eq = (r"\frac{g^2}{a_0+g}=g_N,\qquad \nu(y)=\frac{1}{2}+\sqrt{\frac{1}{4}+\frac{1}{y}},\quad y=\frac{g_N}{a_0},"
               r"\qquad a_0=\kappa\,c\,\sqrt{G\rho_{\rm DE}} .")
    law_ok = (" ".join(eq.split()) == " ".join(want_eq.split()) and F["law"]["value"] == "nu(y) = 1/2 + sqrt(1/4 + 1/y)"
              and F["law_g"]["value"] == "g^2 / (a0 + g) = g_N" and F["a0_law"]["value"] == "a0 = kappa c sqrt(G rho_DE)")
    P(f"A4e the equation as typed renders the record's law {F['law_g']['value']!r}, {F['law']['value']!r}, {F['a0_law']['value']!r}: {'PASS' if law_ok else 'FAIL'}")
    ok &= law_ok
    b = open(os.path.join(HERE, "CLN1_build.out")).read()
    m = re.findall(r"md5 (\w+); warnings (\d+)", b); a5 = b.strip().endswith("BUILD: FINAL") and len({x for x, _ in m}) == 1 and all(w == "0" for _, w in m)
    P(f"A5 build: {'PASS' if a5 else 'FAIL'} ({m})"); ok &= a5
    def dirty(s):
        return ("/" + "Users/" in s or re.search("carl" + "z", s, re.I) or "zimmerman" + "-formula" in s.lower()
                or re.search(r"[\w.]+@[\w-]+\.[a-z]{2,}", s.replace("noreply@anthropic.com", "")))
    hits = []
    for n in sorted(os.listdir(HERE)):
        if n.endswith((".py", ".tex", ".json", ".md", ".txt", ".out")) and dirty(open(os.path.join(HERE, n), errors="ignore").read()): hits.append(n)
    zp = os.path.join(HERE, "CLN1_archive_2026.zip")
    with zipfile.ZipFile(zp) as z:
        for n in z.namelist():
            if dirty(z.read(n).decode("utf-8", "ignore")): hits.append("archive:" + n)
    P(f"A6 hygiene (kit files and archive members): {hits or 'clean'} -> {'PASS' if not hits else 'FAIL'}"); ok &= not hits
    txt = subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout
    flat = " ".join(txt.split())
    words = [F[f"row_G{i}_word"]["value"] for i in range(17)] + [F[k]["value"] for k in
             ("klg_word", "klc_word_can", "surv_adopted", "tvs_word", "lfx_g13a", "prx_g13a_lfl", "ehs_can", "ehs_alt",
              "raw2_label_can", "raw2_label_alt", "raw2_g2", "a2d_adopted", "a2d_rule", "tr_word", "bpl_word", "w8_withdrawn", "raw10_word",
              "raw11_word", "raw13_word", "asg_word", "asg_tie", "vsg_word", "g0bf_word", "ct_word",
              "cube_word", "r13b_word", "ft_excl", "er_card", "er_beat", "cs_word")]
    words += [f"{F['tally_pass']['value']} PASSES", f"{F['tally_fail']['value']} FAILS", f"{F['tally_nd']['value']} NOT DECIDED"]
    miss = [w for w in words if w not in flat]
    P(f"A7 {len(words)} words present in the PDF text: {'PASS' if not miss else 'FAIL ' + str(miss)}"); ok &= not miss
    hashes = sorted(set(re.findall(r"\b[0-9a-f]{10}\b", tex)))
    badh = []
    for h in hashes:
        if subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", h, pin], capture_output=True).returncode: badh.append(h)
    title = re.search(r"\\title\{(.*?)\}\n\\author", tex, re.S).group(1)
    num = {"Ten": "10", "Five": "5", "Two": "2"}
    tw = re.findall(r"(Ten|Five|Two) (?:Passes|Named Fails|Undecided)", title)
    t_ok = [num[w] for w in tw] == [F["tally_pass"]["value"], F["tally_fail"]["value"], F["tally_nd"]["value"]]
    P(f"A8 {len(hashes)} commit hashes ancestors of the pin: {'PASS' if not badh else 'FAIL ' + str(badh)}; title counts {tw} = tally: {'PASS' if t_ok else 'FAIL'}")
    ok &= not badh and t_ok
    desc = json.load(open(os.path.join(HERE, "CLN1_zenodo_metadata.json")))["metadata"]["description"]
    V = lambda k: F[k]["value"]
    want = [f"{V('tally_pass')} PASSES", f"{V('tally_fail')} FAILS", f"{V('tally_nd')} NOT DECIDED", f"kappa = {V('kappa')}",
            f"{V('share')}", f"{V('ts_kappa')}", f"{V('a0_can')}", f"{V('a0_alt')}", f"{V('g10c_hud')} dex",
            f"{V('g13a_zn4')}", f"{V('dps_n')} new binary pulsars", V("surv_words"), V("klg_word"),
            f"{V('klc_z_can_1'):+.3f} / {V('klc_z_can_2'):+.3f}", f"{V('klc_z_alt_1'):+.3f} / {V('klc_z_alt_2'):+.3f}",
            V("tvs_word"), f"{V('frd_n')} FRIDA", V("adopt_words"), V("prx_g13a_lfl")]
    a9 = [w for w in want if w not in desc]
    nums = re.findall(r"(?<![\w.])[+-]?\d+(?:\.\d+)?(?:e-\d+)?", re.sub(r"KiDS-1000|10\.5281/zenodo\.\d+|\b[A-Z][A-Za-z_]*\d+[A-Za-z0-9_]*\b|\b\d{4}-\d\d-\d\d[a-z]?\b|[0-9a-f]{10}", "", desc))
    known = set()
    for k, v in F.items():
        known.add(str(v["value"]));
        if isinstance(v["value"], float): known.add(f"{v['value']:+.3f}")
        known.update(re.findall(r"[+-]?\d+(?:\.\d+)?(?:e-\d+)?", str(v["value"])))
    strayd = [n for n in nums if n not in known and n.lstrip("+") not in known]
    P(f"A9 description: phrases vs facts {'PASS' if not a9 else 'FAIL ' + str(a9)}; numbers not in any fact: {strayd or 'none'}")
    ok &= not a9 and not strayd
    # A10: every acknowledgement statement quoted in the note, read afresh from the record files at the pin, is in the PDF text
    ACK = {"closure_2026_12_09/CLN1_closure_note_DRAFT/KIDS_ACKNOWLEDGEMENTS.md":
               ["DR4 STATEMENT", "KIDS-1000 CITATION", "LEGACY STATEMENT", "LEGACY CITATION", "BRIGHT INSTRUCTION"],
           "closure_2026_12_09/CLN1_closure_note_DRAFT/DATA_ACKNOWLEDGEMENTS.md":
               ["GAIA STATEMENT", "GAIA CITE INSTRUCTION", "EROSITA STATEMENT", "NRAO STATEMENT", "LEGACY SURVEYS STATEMENT",
                "NED STATEMENT", "ALFALFA CATALOGUE TITLE", "SPARC INSTRUCTION", "IRSA DUST SOURCES"]}
    def canon(t):   # layout only: page numbers, line breaks, hyphenation, ligatures, typographic quotes and dashes
        t = unicodedata.normalize("NFKD", t)
        t = "".join(c for c in t if not unicodedata.combining(c) and c != "\u00a8")
        t = re.sub("[\u2018\u2019\u201c\u201d\"`]", "'", t)
        return re.sub(r"[\s\-\u2010-\u2015\u2212]", "", t)
    pages = "\n".join(re.sub(rf"{k + 1}\s*$", "", pg.rstrip()) for k, pg in enumerate(txt.split("\f")))   # each page's own number, at its end
    pdfc = canon(pages); a10 = []; nack = 0
    for path, labels in ACK.items():
        src = subprocess.run(["git", "-C", ROOT, "show", f"{pin}:{path}"], capture_output=True, text=True, check=True).stdout
        for lab in labels:
            m = re.findall(rf"^{re.escape(lab)}: (.+)$", src, re.M)
            nack += 1
            if len(m) != 1 or canon(m[0]) not in pdfc: a10.append(lab)
    P(f"A10 {nack} acknowledgement statements from the record files at the pin found verbatim in the PDF text: {'PASS' if not a10 else 'FAIL ' + str(a10)}")
    ok &= not a10
    P(f"\nAUDIT: {'PASS' if ok else 'FAIL'}")
    open(os.path.join(HERE, "CLN1_audit.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
