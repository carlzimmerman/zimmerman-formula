#!/usr/bin/env python3
"""ARA2 paper audit (FROZEN_CRITERIA section 6). The Gaia DR4 wide-binary fit carried NO registered label when this
was written.

  U1 build: the PDF exists and the TeX build log has no error.
  U2 key numbers, re-derived here independently of ara2_paper.py (Q2 recomputed from q_zz and a0 in SI; fit numbers
     re-parsed from the frozen pipeline's lines with a different reader), each present in the TeX as printed.
  U3 every decimal number in the TeX traces to a fact of this lane, a fit line, or a registered constant listed in REG.
  U4 page one carries the required sentences.
  U5 no forbidden wording (no claim that data confirm or favour; no claim stronger than its table cell), no home path,
     no e-mail address, no personal name.
  U6 the title or the first sentence says the construction fails, since rows S3, H3, C and B read FAILS.
  U7 the constraint table in the TeX carries exactly the words of constraint_table.json, and S3's word equals the
     solver's own verdict line.
Usage: python3 ara2_audit.py [--tex PATH]   (exit 0 iff U1-U7 pass)
"""
import json
import math
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = sys.argv[sys.argv.index("--tex") + 1] if "--tex" in sys.argv else os.path.join(HERE, "paper", "ARA2_paper.tex")
FITLINES = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out")
tex = open(TEX, encoding="utf-8").read()
flat = re.sub(r"\s+", " ", tex)
res = []


def chk(lab, ok, det=""):
    res.append((lab, bool(ok), det))
    print(f"  [{'PASS' if ok else 'FAIL'}] {lab}   {det}")


# U1
log = open(os.path.join(HERE, "paper", "ARA2_paper_build.txt")).read()
chk("U1 PDF built, no TeX error", os.path.exists(os.path.join(HERE, "paper", "ARA2_paper.pdf")) and "error:" not in log.lower())

# U2 independent re-derivation
Q = json.load(open(os.path.join(HERE, "q2_aqual_new.json")))
V = json.load(open(os.path.join(HERE, "ara2_verify_si.json")))
D = json.load(open(os.path.join(HERE, "ara2_derive.json")))["facts"]
GM = 6.67430e-11 * 1.98892e30
want = []
for r in Q["rows"]:
    Q2 = 1.5 * abs(r["qzz"]) * r["a0"] ** 1.5 / math.sqrt(GM)
    want.append(f"{Q2/5.2e-27:.2f}")
    if r["g_ext"] == 1.778e-10:
        m, e = (f"{Q2:.2e}").split("e")
        want.append(f"{m}\\times10^{{{int(e)}}}")
        want.append(f"{Q2/9.0e-27:.2f}")
lines = open(FITLINES).read().splitlines()
for tag in ("a0 canonical", "a0 alt footing"):
    i = [k for k, l in enumerate(lines) if f"catalog [{tag}]" in l][0]
    toks = lines[i].split()
    g, s = toks[toks.index("gamma_inf") + 2], toks[toks.index("gamma_inf") + 4]
    want += [g, s]
    band = re.findall(r"= ([+-]\d\.\d\d)", lines[i + 2])     # [can floor, can top, alt floor, alt top]
    want += band[:2] if tag == "a0 canonical" else band[2:]        # each footing against its own anchors only
want += [f"{D['Lambda_in_over_Lambda']:.3f}", f"{D['C_Finf']:.3f}", f"{-D['tail_log10_canonical_Earth (1 AU)']:.0f}",
         f"{D['a0_canonical']:.4e}".split("e")[0]]
missing = [w for w in want if w not in tex]
chk("U2 key numbers re-derived independently and present as printed", not missing, f"{len(want)} numbers; missing {missing}")

# U3 every decimal traces
F = json.load(open(os.path.join(HERE, "ara2_facts.json")))
allowed = set()
for v in F.values():
    allowed.update(re.findall(r"\d+\.\d+", str(v)))
for l in lines:
    if "catalog [" in l or "[7(e)]" in l:
        allowed.update(re.findall(r"\d+\.\d+", l))
REG = {   # registered constants used in the paper, with their source
    "1.1614": "Amendment 10 band", "1.1814": "Amendment 10 band", "1.1917": "Amendment 10 band", "1.2267": "Amendment 10 band",
    "5.2": "Park et al. 2026 two-sigma, BOUNDS.md line 18", "9.0": "Hees et al. 2014 two-sigma, BOUNDS.md line 17",
    "1.65": "STANDING.md line 355", "2.0": "STANDING.md line 355", "5.41": "the fitted CMB share",
    "1.778": "prereg primary external field", "1.4": "BOUNDS.md Mars bound", "7.0": "BOUNDS.md Saturn bound",
    "21.7": "v3s screen floor, V3S_FINAL_VERDICT line 17", "1.000": "Newton", "10.5281": "DOI prefix",
    "0.33": "ARA3 family N clock response", "0.35": "ARA3 family N clock response",
}
allowed.update(REG)
allowed.update(re.findall(r"\d+\.\d+", json.dumps(V["values"])))
body = tex.split("\\begin{document}", 1)[1]
body = re.sub(r"p\{\d\.\d+\\linewidth\}", "", body)          # table column widths are layout, not numbers
found = set(re.findall(r"(?<![\w.])\d+\.\d+", body))
stray = [t for t in sorted(found) if t not in allowed]
chk("U3 every decimal number in the paper traces to a lane output, a fit line or a listed registered constant", not stray,
    f"{len(found)} distinct decimals; untraced {stray}")

# U4 page one
p1 = flat.split("\\newpage", 1)[0]
need = ["The registered label is UNDECIDED on both footings", "A construction written the night the first number came in",
        "remains form B", "This paper adopts nothing", "does not say that the data support",
        "statistical errors", "can only push the ratio up", "close to Newton"]
miss = [n for n in need if n not in p1]
chk("U4 page one carries every required sentence", not miss, f"missing {miss}")

# U5 forbidden wording
low = flat.lower()
names = []
for c in json.load(open(os.path.join(ROOT, "closure_2026_11_28/LFL1_like_for_like_milky_way/DR4OC1_v1_2.zenodo.json")))["metadata"]["creators"]:
    names += [t.lower() for t in re.split(r"[ ,.]+", c["name"]) if len(t) > 2]      # the creators' names, read, never written here
bad = [w for w in ("confirm", "favour", "favor", "evidence for", "proves", "vindicat", "fits the rotation", "fits sparc",
                   "passes the milky way", "/" + "users" + "/", "@gmail") + tuple(names) if w in low]
chk("U5 no forbidden wording, home path, e-mail or personal name", not bad, f"found {bad}")

# U6 failure in title or first sentence
title = re.search(r"\\begin\{center\}(.*?)\\end\{center\}", tex, re.S).group(1)
first = p1.split("In plain words (page one)}", 1)[1].strip()[:200]
chk("U6 the title or the first sentence says it fails", "Fails" in title or "fails" in first.lower())

# U7 table words
T = json.load(open(os.path.join(HERE, "constraint_table.json")))
okt = all(f"{t['row']} & " in tex and f"\\textbf{{{t['word']}}}" in tex.split(f"\n{t['row']} & ", 1)[1].split("\\\\", 1)[0] for t in T)
s3 = [t for t in T if t["row"] == "S3"][0]["word"] == Q["S3_word_primary_field"]
chk("U7 constraint-table words equal constraint_table.json, and S3 equals the solver's verdict line", okt and s3)

allok = all(o for _, o, _ in res)
print("RESULT:", "AUDIT PASS" if allok else "AUDIT FAIL")
sys.exit(0 if allok else 1)
