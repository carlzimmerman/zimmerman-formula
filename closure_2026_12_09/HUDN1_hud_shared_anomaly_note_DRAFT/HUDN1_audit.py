#!/usr/bin/env python3
"""HUDN1 audit (DRAFT, NOT PUBLISHED; adapted from HIP1_audit.py). Checks:
 A1 facts re-read from git at the pin equal HUDN1_facts.json (every value);
 A2 every \\fact{key} in the .tex exists, and every fact is used at least once (report unused);
 A3 no decimal number typed in the body (before the References) outside \\fact{}, \\path{}, \\url{}, \\texttt{};
 A4 every other number typed in the body is a structural token on a stated allow-list (ids, dates, hashes, units),
    or equals a fact's value; the equation's typed law is checked against the law read from the record (A4e);
 A5 the build log ends BUILD: FINAL with 0 warnings and both md5 equal;
 A6 hygiene: no home path, no e-mail address, no repository URL, in any kit file and any archive member;
 A7 the record's words, the decision words quoted and the data providers' statements are in the PDF text;
 A8 every commit hash typed in the .tex exists and is an ancestor of the pin;
 A9 every number typed in the Zenodo description equals a fact, written as the note writes it; the title equals the
    note's title; the description carries the required limits phrases;
 A10 every archived record member equals the copy committed at local HEAD (what the publish gate checks), and the
    acknowledgements file is a member.
  --twin: copies the facts, changes one value, and checks A1 catches it (exit 0 if caught).
Writes HUDN1_audit.out (or HUDN1_audit_twin.out). Reads no network. Adopts nothing."""
import hashlib, json, os, re, shutil, subprocess, sys, tempfile, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = os.path.join(HERE, "HUDN1_hud_note_2026.tex"); PDF = TEX[:-4] + ".pdf"
out = []
def P(s): print(s, flush=True); out.append(s)


def reread(pin, dest):
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "HUDN1_sources.py"), pin], capture_output=True, text=True)
    if r.returncode: sys.exit("sources failed: " + r.stdout + r.stderr)
    shutil.copy(os.path.join(HERE, "HUDN1_facts.json"), dest)


def a1(facts_path):
    F = json.load(open(facts_path)); pin = F["pin"]
    tmp = tempfile.mkdtemp(); keep = os.path.join(tmp, "keep.json"); shutil.copy(os.path.join(HERE, "HUDN1_facts.json"), keep)
    fresh = os.path.join(tmp, "fresh.json"); reread(pin, fresh); shutil.copy(keep, os.path.join(HERE, "HUDN1_facts.json"))
    G = json.load(open(fresh))["facts"]; bad = [k for k in F["facts"] if F["facts"][k]["value"] != G.get(k, {}).get("value")]
    bad += [k for k in G if k not in F["facts"]]
    return bad, pin


# A4: structural tokens that may carry digits in the body, each with its reason
ALLOW = [
    (r"\\begin\{equation\}.*?\\end\{equation\}", "the law, checked in A4e"),
    (r"\b[0-9a-f]{10}\b", "commit hash, checked in A8"),
    (r"\b\d{4}-\d\d-\d\d[a-z]?\b", "decision date"),
    (r"December 2026", "calendar date"),
    (r"\b[A-Z][A-Za-z_\\]*\d+[A-Za-z0-9_]*\b", "gate, lane, rule or survey id (G10c, RAW10, D10c, DR10)"),
    (r"\bAGC[~ ]\d+\b", "galaxy name"),
    (r"95\\,\\%", "the 95 per cent interval the record uses"),
    (r"lower 5\\,\\% tail", "LCU1's tail definition"),
    (r"\((?:19|20)\d\d\)|(?:et al\.\\ |Amara |Schombert )(?:19|20)\d\d", "literature year"),
    (r"a_0|\\log_\{10\}|\^\{-1\}|\^\{-2\}|g_\{\\rm obs\}/g_\{\\rm pred\}", "units and symbols"),
    (r"\[\d+pt\]|\\itemsep\d+pt|\{\d+pt\}|\\\\\[\d+pt\]|p\{\d+\.\d+cm\}|\{\d+em\}|\{\d+pt\}", "layout lengths"),
]


def strip_body(body):
    return re.sub(r"\\(fact|path|url|texttt|ref|label)\{[^}]*\}", "", body)


def main():
    F = json.load(open(os.path.join(HERE, "HUDN1_facts.json")))["facts"]
    if "--twin" in sys.argv:
        tmp = tempfile.mkdtemp(); t = os.path.join(tmp, "twin.json"); D = json.load(open(os.path.join(HERE, "HUDN1_facts.json")))
        D["facts"]["raw10_can"]["value"] = "-0.207 [-0.269, -0.079]"; json.dump(D, open(t, "w"))
        bad, _ = a1(t); caught = "raw10_can" in bad
        P(f"TWIN: RAW10's canonical HUD median changed to -0.207 -> A1 {'CAUGHT' if caught else 'NOT CAUGHT'} ({bad})")
        open(os.path.join(HERE, "HUDN1_audit_twin.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if caught else 1)
    ok = True
    bad, pin = a1(os.path.join(HERE, "HUDN1_facts.json"))
    P(f"A1 {len(F)} facts re-read at {pin}: {'PASS' if not bad else 'FAIL ' + str(bad)}"); ok &= not bad
    tex = open(TEX).read()
    used = set(re.findall(r"\\fact\{([^}]+)\}", tex)); missing = used - set(F); unused = sorted(set(F) - used)
    P(f"A2 macros: {len(used)} used, missing {sorted(missing) or 'none'} -> {'PASS' if not missing else 'FAIL'}; unused facts (information): {unused or 'none'}")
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
    b = open(os.path.join(HERE, "HUDN1_build.out")).read()
    m = re.findall(r"md5 (\w+); warnings (\d+)", b); a5 = b.strip().endswith("BUILD: FINAL") and len({x for x, _ in m}) == 1 and all(w == "0" for _, w in m)
    P(f"A5 build: {'PASS' if a5 else 'FAIL'} ({m})"); ok &= a5
    def dirty(s):
        return ("/" + "Users/" in s or re.search("carl" + "z", s, re.I) or "zimmerman" + "-formula" in s.lower()
                or "git" + "hub.com/" in s.lower() or re.search(r"[\w.]+@[\w-]+\.[a-z]{2,}", s.replace("noreply@anthropic.com", "")))
    hits = []
    for n in sorted(os.listdir(HERE)):
        if n.endswith((".py", ".tex", ".json", ".md", ".txt", ".out")) and dirty(open(os.path.join(HERE, n), errors="ignore").read()): hits.append(n)
    zp = os.path.join(HERE, "HUDN1_archive_2026.zip")
    with zipfile.ZipFile(zp) as z:
        names = z.namelist()
        for n in names:
            if dirty(z.read(n).decode("utf-8", "ignore")): hits.append("archive:" + n)
    P(f"A6 hygiene (kit files and archive members): {hits or 'clean'} -> {'PASS' if not hits else 'FAIL'}"); ok &= not hits
    txt = subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout
    txt = re.sub(r"\n\d+\n+\f", "\n", txt)          # page numbers at page breaks
    flat = " ".join(txt.split()).replace("- ", "-").replace("\u2019", "'").replace("\ufb03", "ffi").replace("\ufb01", "fi").replace("\ufb00", "ff").replace("\ufb02", "fl")
    words = [F[k]["value"] for k in ("g10c_word", "lfx_word", "raw10_word", "raw10_sym_word", "rc_word", "d7_words", "bias_word",
                                     "disp_word", "key_word", "bpl_word", "smrs_word", "l1_word", "l2_word", "ori_word", "ori_letter",
                                     "l2_agc_word", "adopt_words", "prx_pass_rule", "efe_why", "hip_doi")]
    words += [f"{F['tally_pass']['value']} PASSES", f"{F['tally_fail']['value']} FAILS", f"{F['tally_nd']['value']} NOT DECIDED"]
    words += ["adopts nothing and changes no gate word", "not peer reviewed", "Carl's separate decision", "cited here as sealed only",
              "never pooled", "does not say the data favour either model"]
    def norm(w): return " ".join(w.replace("\u2019", "'").split())
    acks = [norm(F[k]["value"]) for k in ("ned_ack", "leg_ack", "nrao_ack", "sparc_ask", "dust_src", "alf_title")]
    miss = [w for w in words if norm(w) not in flat]
    squash = lambda t: re.sub(r"[\s-]", "", t)        # line-end hyphenation inside ids (2014B-0404) is not text
    am = [a[:40] for a in acks if squash(a) not in squash(flat)]
    P(f"A7 {len(words)} words and {len(acks)} provider statements present in the PDF text: "
      f"{'PASS' if not miss and not am else 'FAIL ' + str(miss + am)}"); ok &= not miss and not am
    hashes = sorted(set(re.findall(r"\b[0-9a-f]{10}\b", tex)) | {F["hip_frz"]["value"]})
    badh = [h for h in hashes if subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", h, pin], capture_output=True).returncode]
    P(f"A8 {len(hashes)} commit hashes ancestors of the pin: {'PASS' if not badh else 'FAIL ' + str(badh)}"); ok &= not badh
    meta = json.load(open(os.path.join(HERE, "HUDN1_zenodo_metadata.json")))["metadata"]; desc = meta["description"]
    V = lambda k: F[k]["value"]
    want = [f"{V('n105')} gas-rich", V("g10c_hud"), V("a0_can"), V("a0_alt"), V("lfx_lcdm"), f"all {V('n_comb')} combinations",
            V("lfx_word"), f"{V('lfx_below')} of the galaxies", f"{V('raw10_n')} galaxies", V("raw10_can"), V("raw10_alt"), V("prx_line"),
            V("l2_raw_lcdm"), V("nrao_proj"), V("rc_i"), f"V = {V('rc_v')} km/s", f"{V('rc_r')} kpc", f"{V('rc_can')} / {V('rc_alt')}",
            V("ori_t1"), V("ori_mix"), f"at least {V('prx_count')}", f"test of {V('hip_sub')}", V("hip_doi"), f"kappa = {V('kappa')}",
            V("share"), "not peer reviewed", "adopts nothing and changes no gate word", "Footings never pooled", "claims no data favour"]
    a9 = [w for w in want if w not in desc]
    nums = re.findall(r"(?<![\w.])[+-]?\d+(?:\.\d+)?(?:e-\d+)?",
                      re.sub(r"10\.5281/zenodo\.\d+|\b[A-Z][A-Za-z_]*\d+[A-Za-z0-9_]*\b|\b\d\dA-\d{3}\b|AGC \d+|s\^-2|1/2 \+ sqrt\(1/4 \+ 1/y\)", "", desc))
    known = set()
    for k, v in F.items():
        known.add(str(v["value"]))
        if v.get("fmt"): known.add(format(v["value"], v["fmt"]))
        known.update(re.findall(r"[+-]?\d+(?:\.\d+)?(?:e-\d+)?", str(v["value"])))
    strayd = [n for n in nums if n not in known and n.lstrip("+") not in known]
    title_tex = " ".join(re.search(r"\\title\{(.*?)\}\n\\author", tex, re.S).group(1).replace(r"\\[2pt]", " ").replace("$\\Lambda$", "L").split())
    t_ok = title_tex == meta["title"]
    P(f"A9 description: phrases vs facts {'PASS' if not a9 else 'FAIL ' + str(a9)}; numbers not in any fact: {strayd or 'none'}; "
      f"title equals the note's: {'PASS' if t_ok else 'FAIL ' + repr(title_tex)}")
    ok &= not a9 and not strayd and t_ok
    man = json.load(open(os.path.join(HERE, "HUDN1_archive_manifest.json")))
    diff = []
    for n, src in man["sources"].items():
        if src.startswith(os.path.relpath(HERE, ROOT) + "/"): continue
        r = subprocess.run(["git", "-C", ROOT, "show", f"HEAD:{src}"], capture_output=True)
        if r.returncode or hashlib.sha256(r.stdout).hexdigest() != man["archived"][n]: diff.append(src)
    ack_in = "acknowledgements/DATA_ACKNOWLEDGEMENTS.md" in man["archived"]
    P(f"A10 {len(man['archived'])} archive members; record members equal local HEAD's copies: {'PASS' if not diff else 'FAIL ' + str(diff)}; "
      f"acknowledgements file archived: {'PASS' if ack_in else 'FAIL'}")
    ok &= not diff and ack_in
    P(f"\nAUDIT: {'PASS' if ok else 'FAIL'}")
    open(os.path.join(HERE, "HUDN1_audit.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
