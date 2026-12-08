#!/usr/bin/env python3
"""DLN1 audit (DRAFT, NOT PUBLISHED). Checks:
 A1 facts re-read from git at the pin equal DLN1_facts.json (every value);
 A2 every \\fact{key} in the .tex exists, and every fact is used at least once (report unused);
 A3 no decimal number typed in the body (before the References) outside \\fact{}, \\path{}, \\url{}, \\texttt{};
 A4 the build log ends BUILD: FINAL with 0 warnings and both md5 equal;
 A5 hygiene: no home path, no e-mail address, in any kit file;
 A6 the words in the PDF text match the lanes' words (pdftotext if present, else the macros file).
  --twin: copies the facts, changes one value, and checks A1 catches it (exit 0 if caught).
Writes DLN1_audit.out (or DLN1_audit_twin.out). Reads no network. Adopts nothing."""
import json, os, re, subprocess, sys, shutil, tempfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = os.path.join(HERE, "DLN1_devine_like_for_like_note_2026.tex")
out = []
def P(s): print(s, flush=True); out.append(s)


def reread(pin, dest):
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "DLN1_sources.py"), pin], capture_output=True, text=True)
    if r.returncode: sys.exit("sources failed: " + r.stderr)
    shutil.copy(os.path.join(HERE, "DLN1_facts.json"), dest)


def a1(facts_path):
    F = json.load(open(facts_path)); pin = F["pin"]
    tmp = tempfile.mkdtemp(); keep = os.path.join(tmp, "keep.json"); shutil.copy(os.path.join(HERE, "DLN1_facts.json"), keep)
    fresh = os.path.join(tmp, "fresh.json"); reread(pin, fresh); shutil.copy(keep, os.path.join(HERE, "DLN1_facts.json"))
    G = json.load(open(fresh))["facts"]; bad = [k for k in F["facts"] if F["facts"][k]["value"] != G.get(k, {}).get("value")]
    bad += [k for k in G if k not in F["facts"]]
    return bad, pin


def main():
    if "--twin" in sys.argv:
        tmp = tempfile.mkdtemp(); t = os.path.join(tmp, "twin.json"); D = json.load(open(os.path.join(HERE, "DLN1_facts.json")))
        D["facts"]["D1_canonical_g"]["value"] = 1.0; json.dump(D, open(t, "w"))
        bad, _ = a1(t); caught = "D1_canonical_g" in bad
        P(f"TWIN: D1 canonical gamma-hat changed to 1.0 -> A1 {'CAUGHT' if caught else 'NOT CAUGHT'} ({bad})")
        open(os.path.join(HERE, "DLN1_audit_twin.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if caught else 1)
    ok = True
    bad, pin = a1(os.path.join(HERE, "DLN1_facts.json"))
    P(f"A1 facts re-read at {pin}: {'PASS' if not bad else 'FAIL ' + str(bad)}"); ok &= not bad
    tex = open(TEX).read(); F = json.load(open(os.path.join(HERE, "DLN1_facts.json")))["facts"]
    used = set(re.findall(r"\\fact\{([^}]+)\}", tex)); missing = used - set(F); unused = sorted(set(F) - used)
    P(f"A2 macros: {len(used)} used, missing {sorted(missing) or 'none'} -> {'PASS' if not missing else 'FAIL'}; unused facts (information): {len(unused)}")
    ok &= not missing
    body = tex.split(r"\section*{References}")[0].split(r"\begin{document}")[1]
    stripped = re.sub(r"\\(fact|path|url|texttt)\{[^}]*\}", "", body)
    dec = re.findall(r"(?<![\w.])\d+\.\d+", stripped)
    P(f"A3 typed decimals in the body: {dec or 'none'} -> {'PASS' if not dec else 'FAIL'}"); ok &= not dec
    b = open(os.path.join(HERE, "DLN1_build.out")).read()
    m = re.findall(r"md5 (\w+); warnings (\d+)", b); a4 = b.strip().endswith("BUILD: FINAL") and len({x for x, _ in m}) == 1 and all(w == "0" for _, w in m)
    P(f"A4 build: {'PASS' if a4 else 'FAIL'} ({m})"); ok &= a4
    hits = []
    for n in os.listdir(HERE):
        if n.endswith((".py", ".tex", ".json", ".md", ".txt", ".out")):
            s = open(os.path.join(HERE, n), errors="ignore").read()
            if "/" + "Users/" in s or re.search("carl" + "z", s, re.I) or re.search(r"[\w.]+@[\w-]+\.[a-z]{2,}", s.replace("noreply@anthropic.com", "")): hits.append(n)
    P(f"A5 hygiene: {hits or 'clean'} -> {'PASS' if not hits else 'FAIL'}"); ok &= not hits
    txt = ""
    if shutil.which("pdftotext"):
        txt = subprocess.run(["pdftotext", os.path.join(HERE, "DLN1_devine_like_for_like_note_2026.pdf"), "-"], capture_output=True, text=True).stdout
    src = "PDF text" if txt else "macros file"; txt = txt or open(os.path.join(HERE, "DLN1_facts_macros.tex")).read()
    words = [F[k]["value"] for k in ("word_canonical", "word_alt")]
    a6 = all(w in txt for w in words)
    P(f"A6 words {words} present in the {src}: {'PASS' if a6 else 'FAIL'}"); ok &= a6
    # A7: every number typed in the Zenodo description equals its fact, rounded as written
    desc = json.load(open(os.path.join(HERE, "DLN1_zenodo_metadata.json")))["metadata"]["description"]
    V = lambda k: F[k]["value"]
    want = [f"{V('K1_ours_all_canonical_g'):.4f} +- {V('K1_ours_all_canonical_s'):.4f}", f"{V('K1_ours_all_alt_g'):.4f} +- {V('K1_ours_all_alt_s'):.4f}",
            f"{V('K1_ours_all_canonical_n'):,} pairs", f"{V('D1_canonical_n'):,} pairs", f"{V('pct_overlap')} %",
            f"{V('D1_canonical_g'):.4f} +- {V('D1_canonical_s'):.4f}", f"{V('D1_alt_g'):.4f} +- {V('D1_alt_s'):.4f}",
            f"alpha_grav = {V('dev_alpha')}", f"{V('dev_n1')} pairs", f"{V('pct_out_sep')} %", V("word_canonical"),
            f"{V('K2b_canonical_g'):.3f}", f"{V('znewt_canonical'):.1f} and {V('znewt_alt'):.1f}"]
    a7 = [w for w in want if w not in desc]
    P(f"A7 description numbers vs facts: {'PASS' if not a7 else 'FAIL ' + str(a7)}"); ok &= not a7
    P(f"\nAUDIT: {'PASS' if ok else 'FAIL'}")
    open(os.path.join(HERE, "DLN1_audit.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
