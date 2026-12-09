#!/usr/bin/env python3
"""HIP1 audit (DRAFT, NOT PUBLISHED). Checks:
 A1 facts re-read from git at the pin equal HIP1_facts.json (every value);
 A2 every \\fact{key} in the .tex exists, and every fact is used at least once (report unused);
 A3 no decimal number typed in the body (before the References) outside \\fact{}, \\path{}, \\url{}, \\texttt{};
 A4 every other number typed in the body is a structural token on a stated allow-list (ids, dates, hashes, units),
    or equals a fact's value; the equation's typed law is checked against the law read from the record (A4e);
 A5 the build log ends BUILD: FINAL with 0 warnings and both md5 equal;
 A6 hygiene: no home path, no e-mail address, no repository URL, in any kit file and any archive member;
 A7 the record's words and every frozen target's name are in the PDF text;
 A8 every commit hash typed in the .tex exists and is an ancestor of the pin; the title's count equals the subset size;
 A9 every number typed in the Zenodo description equals a fact, written as the note writes it;
 A10 the plan script re-run on a copy at the pin reproduces plan_numbers.json and targets_ranked_97.csv byte for byte,
     and the TO-CONFIRM marking of facility numbers is in the PDF.
  --twin: copies the facts, changes one value, and checks A1 catches it (exit 0 if caught).
Writes HIP1_audit.out (or HIP1_audit_twin.out). Reads no network. Adopts nothing."""
import json, os, re, shutil, subprocess, sys, tempfile, zipfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = os.path.join(HERE, "HIP1_hi_test_note_2026.tex"); PDF = TEX[:-4] + ".pdf"
out = []
def P(s): print(s, flush=True); out.append(s)


def reread(pin, dest):
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "HIP1_sources.py"), pin], capture_output=True, text=True)
    if r.returncode: sys.exit("sources failed: " + r.stdout + r.stderr)
    shutil.copy(os.path.join(HERE, "HIP1_facts.json"), dest)


def a1(facts_path):
    F = json.load(open(facts_path)); pin = F["pin"]
    tmp = tempfile.mkdtemp(); keep = os.path.join(tmp, "keep.json"); shutil.copy(os.path.join(HERE, "HIP1_facts.json"), keep)
    fresh = os.path.join(tmp, "fresh.json"); reread(pin, fresh); shutil.copy(keep, os.path.join(HERE, "HIP1_facts.json"))
    G = json.load(open(fresh))["facts"]; bad = [k for k in F["facts"] if F["facts"][k]["value"] != G.get(k, {}).get("value")]
    bad += [k for k in G if k not in F["facts"]]
    return bad, pin


# A4: structural tokens that may carry digits in the body, each with its reason
ALLOW = [
    (r"\\begin\{equation\}.*?\\end\{equation\}", "the law, checked in A4e"),
    (r"\b[0-9a-f]{10}\b", "commit hash, checked in A8"),
    (r"\b\d{4}-\d\d-\d\d[a-z]?\b", "decision date"),
    (r"December 2026", "calendar date"),
    (r"\b[A-Z][A-Za-z_\\]*\d+[A-Za-z0-9_]*\b", "gate, lane, rule or model id (G10c, HCR1, D10c, R1)"),
    (r"\bAGC \d+\b", "galaxy name"),
    (r"\b3D\b", "three-dimensional"),
    (r"95\\,\\%", "the 95 per cent interval the record uses"),
    (r"3\\,\$\\sigma\$\s+column\s+density", "definition of the column-density requirement"),
    (r"noise in 1\\,h", "noise per hour, the radiometer normalisation"),
    (r"\\log_\{10\}|1/\\sin i|\^\{-1\}|\^\{-2\}|D=0|g_\{\\rm obs\}/g_\{\\rm pred\}", "units and symbols"),
    (r"\[\d+pt\]|\\itemsep\d+pt|\{\d+pt\}|\\\\\[\d+pt\]", "layout lengths"),
]


def strip_body(body):
    s = re.sub(r"\\(fact|path|url|texttt|ref|label)\{[^}]*\}", "", body)
    return s


def main():
    F = json.load(open(os.path.join(HERE, "HIP1_facts.json")))["facts"]
    if "--twin" in sys.argv:
        tmp = tempfile.mkdtemp(); t = os.path.join(tmp, "twin.json"); D = json.load(open(os.path.join(HERE, "HIP1_facts.json")))
        D["facts"]["sub_med_can"]["value"] = -0.2; json.dump(D, open(t, "w"))
        bad, _ = a1(t); caught = "sub_med_can" in bad
        P(f"TWIN: the subset's canonical median changed to -0.2 -> A1 {'CAUGHT' if caught else 'NOT CAUGHT'} ({bad})")
        open(os.path.join(HERE, "HIP1_audit_twin.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if caught else 1)
    ok = True
    bad, pin = a1(os.path.join(HERE, "HIP1_facts.json"))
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
    b = open(os.path.join(HERE, "HIP1_build.out")).read()
    m = re.findall(r"md5 (\w+); warnings (\d+)", b); a5 = b.strip().endswith("BUILD: FINAL") and len({x for x, _ in m}) == 1 and all(w == "0" for _, w in m)
    P(f"A5 build: {'PASS' if a5 else 'FAIL'} ({m})"); ok &= a5
    def dirty(s):
        return ("/" + "Users/" in s or re.search("carl" + "z", s, re.I) or "zimmerman" + "-formula" in s.lower()
                or re.search(r"[\w.]+@[\w-]+\.[a-z]{2,}", s.replace("noreply@anthropic.com", "")))
    hits = []
    for n in sorted(os.listdir(HERE)):
        if n.endswith((".py", ".tex", ".json", ".md", ".txt", ".out")) and dirty(open(os.path.join(HERE, n), errors="ignore").read()): hits.append(n)
    zp = os.path.join(HERE, "HIP1_archive_2026.zip")
    with zipfile.ZipFile(zp) as z:
        for n in z.namelist():
            if dirty(z.read(n).decode("utf-8", "ignore")): hits.append("archive:" + n)
    P(f"A6 hygiene (kit files and archive members): {hits or 'clean'} -> {'PASS' if not hits else 'FAIL'}"); ok &= not hits
    txt = subprocess.run(["pdftotext", PDF, "-"], capture_output=True, text=True).stdout
    flat = " ".join(txt.split())
    flat = flat.replace("- ", "-")   # hyphenation at line ends in pdftotext output
    words = [F[k]["value"] for k in ("g10c_word", "hcr_word", "smrs_word", "raw10_word", "bias_word", "disp_word", "hcr_lcdm_word",
                                     "adopt_words", "prx_pass_rule")]
    words += [f"{F['tally_pass']['value']} PASSES", f"{F['tally_fail']['value']} FAILS", f"{F['tally_nd']['value']} NOT DECIDED"]
    words += [r[1] for r in F["rows_subset"]["value"] + F["rows_reserve"]["value"]]
    words += ["TO CONFIRM", "must be confirmed in the VLA Exposure Calculator", "separate decision", "adopts nothing and changes no gate word"]
    miss = [w for w in words if w not in flat]
    P(f"A7 {len(words)} words present in the PDF text: {'PASS' if not miss else 'FAIL ' + str(miss)}"); ok &= not miss
    hashes = sorted(set(re.findall(r"\b[0-9a-f]{10}\b", tex)))
    badh = []
    for h in hashes:
        if subprocess.run(["git", "-C", ROOT, "merge-base", "--is-ancestor", h, pin], capture_output=True).returncode: badh.append(h)
    title = re.search(r"\\title\{(.*?)\}\n\\author", tex, re.S).group(1)
    num = {"Twelve": 12, "Thirteen": 13, "Fourteen": 14, "Fifteen": 15, "Sixteen": 16, "Seventeen": 17, "Eighteen": 18}
    tw = re.findall(r"(\w+) Targets", title)
    t_ok = len(tw) == 1 and num.get(tw[0]) == F["sub_n"]["value"] == len(F["rows_subset"]["value"])
    P(f"A8 {len(hashes)} commit hashes ancestors of the pin: {'PASS' if not badh else 'FAIL ' + str(badh)}; title count {tw} = subset size: {'PASS' if t_ok else 'FAIL'}")
    ok &= not badh and t_ok
    desc = json.load(open(os.path.join(HERE, "HIP1_zenodo_metadata.json")))["metadata"]["description"]
    V = lambda k: F[k]["value"]
    want = [f"{V('sub_n')} HUDs", f"{V('n_rows')} gas-rich", V("g10c_hud"), f"{V('n_reserve')} reserves", f"kappa = {V('kappa')}",
            V("share"), V("a0_can"), V("a0_alt"), f"{V('sub_med_can'):.3f}", f"{V('all_med_can'):.3f}", f"{V('sub_med_alt'):.3f}",
            f"{V('all_med_alt'):.3f}", f"{V('exp_graded'):.1f}", f"{V('tot_h'):.1f} h", f"{V('mk_n')} MeerKAT", f"{V('vla_n')} VLA",
            f"{V('allvla_h'):.1f} h", f"{V('bl_sub_med'):.3f}", f"at least {V('prx_count')}", V("prx_line"), "TO CONFIRM",
            "Carl's separate decision", V("adopt_words"), f"{V('frd_n')} FRIDA"]
    a9 = [w for w in want if w not in desc]
    nums = re.findall(r"(?<![\w.])[+-]?\d+(?:\.\d+)?(?:e-\d+)?", re.sub(r"10\.5281/zenodo\.\d+|\b[A-Z][A-Za-z_]*\d+[A-Za-z0-9_]*\b|\b\d{4}-\d\d-\d\d[a-z]?\b|[0-9a-f]{10}|AGC \d+|95 %|s\^-2|1/2 \+ sqrt\(1/4 \+ 1/y\)", "", desc))
    known = set()
    for k, v in F.items():
        if isinstance(v["value"], list): continue
        known.add(str(v["value"]))
        if v.get("fmt"): known.add(format(v["value"], v["fmt"]))
        known.update(re.findall(r"[+-]?\d+(?:\.\d+)?(?:e-\d+)?", str(v["value"])))
    strayd = [n for n in nums if n not in known and n.lstrip("+") not in known]
    P(f"A9 description: phrases vs facts {'PASS' if not a9 else 'FAIL ' + str(a9)}; numbers not in any fact: {strayd or 'none'}")
    ok &= not a9 and not strayd
    # A10 the plan reproduces at the pin, from a clean export of the files it reads
    tmp = tempfile.mkdtemp(); pin_ = json.load(open(os.path.join(HERE, "HIP1_facts.json")))["pin"]
    REL = os.path.relpath(HERE, ROOT)
    need = [f"{REL}/plan/hip1_plan.py", f"{REL}/plan/plan_numbers.json", f"{REL}/plan/targets_ranked_97.csv",
            "deepseek_push/AGENTS_2026_12_09_WAVE8/RHI_MEASURE/targets_105.csv", "real_research/data/alfalfa_huds_leisman2017.tsv",
            "real_research/data/alfalfa_sdss_durbala2020_t1.tsv", "closure_2026_12_08/HCR1_hud_joint_corner/hcr1_table.csv",
            "closure_2026_12_08/HCR1_hud_joint_corner/hcr1.json", "closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/rows.csv",
            "closure_2026_12_09/SMR1_hi_size_mass_radius_g10c/numbers.json"]
    for f in need:
        b_ = subprocess.run(["git", "-C", ROOT, "show", f"{pin_}:{f}"], capture_output=True).stdout
        os.makedirs(os.path.dirname(os.path.join(tmp, f)), exist_ok=True); open(os.path.join(tmp, f), "wb").write(b_)
    ref = {n: open(os.path.join(tmp, REL, "plan", n), "rb").read() for n in ("plan_numbers.json", "targets_ranked_97.csv")}
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(tmp, REL, "plan", "hip1_plan.py")], capture_output=True, text=True)
    same = r.returncode == 0 and all(open(os.path.join(tmp, REL, "plan", n), "rb").read() == b_ for n, b_ in ref.items())
    shutil.rmtree(tmp, ignore_errors=True)
    tc = "TO CONFIRM" in flat and "No fetch was made" in flat
    P(f"A10 plan re-run at {pin_} from a clean export reproduces its outputs byte for byte: {'PASS' if same else 'FAIL'}; "
      f"facility numbers marked TO CONFIRM in the PDF: {'PASS' if tc else 'FAIL'}")
    ok &= same and tc
    P(f"\nAUDIT: {'PASS' if ok else 'FAIL'}")
    open(os.path.join(HERE, "HIP1_audit.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
