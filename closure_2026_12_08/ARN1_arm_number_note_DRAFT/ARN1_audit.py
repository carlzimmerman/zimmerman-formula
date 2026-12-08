#!/usr/bin/env python3
"""ARN1 audit (DRAFT, NOT PUBLISHED). Checks:
 A1 facts re-read from git at the pin equal ARN1_facts.json (every value);
 A2 every \\fact{key} in the .tex exists, and every fact is used at least once (report unused);
 A3 no decimal number typed in the body (before the References) outside \\fact{}, \\path{}, \\url{}, \\texttt{};
 A4 the build log ends BUILD: FINAL with 0 warnings and both md5 equal;
 A5 hygiene: no home path, no e-mail address, in any kit file;
 A6 the words in the PDF text match the lanes' words (pdftotext if present, else the macros file).
  --twin: copies the facts, changes one value, and checks A1 catches it (exit 0 if caught).
Writes ARN1_audit.out (or ARN1_audit_twin.out). Reads no network. Adopts nothing."""
import json, os, re, subprocess, sys, shutil, tempfile

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = os.path.join(HERE, "ARN1_arm_number_note_2026.tex")
out = []
def P(s): print(s, flush=True); out.append(s)


def reread(pin, dest):
    r = subprocess.run([sys.executable, "-I", "-B", os.path.join(HERE, "ARN1_sources.py"), pin], capture_output=True, text=True)
    if r.returncode: sys.exit("sources failed: " + r.stderr)
    shutil.copy(os.path.join(HERE, "ARN1_facts.json"), dest)


def a1(facts_path):
    F = json.load(open(facts_path)); pin = F["pin"]
    tmp = tempfile.mkdtemp(); keep = os.path.join(tmp, "keep.json"); shutil.copy(os.path.join(HERE, "ARN1_facts.json"), keep)
    fresh = os.path.join(tmp, "fresh.json"); reread(pin, fresh); shutil.copy(keep, os.path.join(HERE, "ARN1_facts.json"))
    G = json.load(open(fresh))["facts"]; bad = [k for k in F["facts"] if F["facts"][k]["value"] != G.get(k, {}).get("value")]
    bad += [k for k in G if k not in F["facts"]]
    return bad, pin


def main():
    if "--twin" in sys.argv:
        tmp = tempfile.mkdtemp(); t = os.path.join(tmp, "twin.json"); D = json.load(open(os.path.join(HERE, "ARN1_facts.json")))
        D["facts"]["a3_ss_B_canonical"]["value"] = 0.34; json.dump(D, open(t, "w"))
        bad, _ = a1(t); caught = "a3_ss_B_canonical" in bad
        P(f"TWIN: sigma_s(B, canonical) changed to 0.34 -> A1 {'CAUGHT' if caught else 'NOT CAUGHT'} ({bad})")
        open(os.path.join(HERE, "ARN1_audit_twin.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if caught else 1)
    ok = True
    bad, pin = a1(os.path.join(HERE, "ARN1_facts.json"))
    P(f"A1 facts re-read at {pin}: {'PASS' if not bad else 'FAIL ' + str(bad)}"); ok &= not bad
    tex = open(TEX).read(); F = json.load(open(os.path.join(HERE, "ARN1_facts.json")))["facts"]
    used = set(re.findall(r"\\fact\{([^}]+)\}", tex)); missing = used - set(F); unused = sorted(set(F) - used)
    P(f"A2 macros: {len(used)} used, missing {sorted(missing) or 'none'} -> {'PASS' if not missing else 'FAIL'}; unused facts (information): {len(unused)}")
    ok &= not missing
    body = tex.split(r"\section*{References}")[0].split(r"\begin{document}")[1]
    stripped = re.sub(r"\\(fact|path|url|texttt)\{[^}]*\}", "", body).replace(r"3.6\,$\mu$m", "")   # band name allowed
    dec = re.findall(r"(?<![\w.])\d+\.\d+", stripped)
    P(f"A3 typed decimals in the body: {dec or 'none'} -> {'PASS' if not dec else 'FAIL'}"); ok &= not dec
    b = open(os.path.join(HERE, "ARN1_build.out")).read()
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
        txt = subprocess.run(["pdftotext", os.path.join(HERE, "ARN1_arm_number_note_2026.pdf"), "-"], capture_output=True, text=True).stdout
    src = "PDF text" if txt else "macros file"; txt = txt or open(os.path.join(HERE, "ARN1_facts_macros.tex")).read()
    words = [F[k]["value"] for k in ("a1_word", "a2_word", "a3_wA", "a3_wB")]
    a6 = all(w in txt for w in words)
    P(f"A6 words {words} present in the {src}: {'PASS' if a6 else 'FAIL'}"); ok &= a6
    # A7: every number typed in the Zenodo description equals its fact, rounded as written
    desc = json.load(open(os.path.join(HERE, "ARN1_zenodo_metadata.json")))["metadata"]["description"]
    V = lambda k: F[k]["value"]
    want = {"17.6 %": f"{100 * V('a1_P_canonical'):.1f} %", "23.5 %": f"{100 * V('a1_P_alt'):.1f} %", "30 %": f"{100 * V('c_p1'):.0f} %",
            "34 SPARC": f"{V('a1_n')} SPARC", "155 SDSS": f"{V('a2_n1')} SDSS", "+0.96": f"{V('a2_corr_canonical'):+.2f}",
            "-0.27": f"{V('a3_corr_B_canonical'):+.2f}", "1.06 to 1.36": f"{V('a3_bmin_B_canonical'):.2f} to {V('a3_bmax_B_canonical'):.2f}",
            "is 0.80": f"is {V('a3_ss_B_canonical'):.2f}", "against 0.35": f"against {V('c_ss'):.2f}",
            "about 150": "about 150" if 140 <= V("a3_need_B_canonical") <= 160 else "MISMATCH"}
    a7 = [k for k, v in want.items() if k != v or k not in desc]
    P(f"A7 description numbers vs facts: {'PASS' if not a7 else 'FAIL ' + str(a7)}"); ok &= not a7
    P(f"\nAUDIT: {'PASS' if ok else 'FAIL'}")
    open(os.path.join(HERE, "ARN1_audit.out"), "w").write("\n".join(out) + "\n"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
