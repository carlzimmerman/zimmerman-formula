#!/usr/bin/env python3
"""Audit for the NED negative-results note (lanes NED2-NED5). Adapted from closure_2026_11_20/deposit/cn_audit.py.
Checks, all must pass (exit 0):
  S  every lane's FROZEN_CRITERIA.md hashes to the value its SEAL.md states (SLR1: REQUIREMENTS.md);
  L  every lane has <LANE>.lean and <LANE>_MUTATE.lean; compile.txt ends "exit 0" with no error and no sorry;
     compile_MUTATE.txt ends "exit 1" and every twin theorem has an error line inside its own line range;
  H  no file in the supplement holds an absolute home path or the author's name (tokens built from pieces);
  N  every number the note quotes appears in its lane's own output file and in the built PDF's text;
  M  the supplement zip equals its manifest, and every listed file equals the working tree (sha256);
  P  no pend marker in the note's source.
kappa = 1/2 FITTED; not theory closed. Adopts nothing. Certifies bookkeeping, not physics.
"""
import hashlib, json, os, re, subprocess, sys, zipfile

H = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(H, "..", ".."))
C = "closure_2026_11_20/"
LANES = {"NED2": C + "NED2_second_law_mutation_search", "NED3": C + "NED3_native_layout_audit",
         "NED4": C + "NED4_overdensity_reaudit", "NED5": C + "NED5_formation_test", "SLR1": C + "SLR1_second_law_requirements"}
CERTIFIED = ["NED2", "NED3", "NED4", "NED5"]
NUMBERS = [  # (lane, file, token): each number the note quotes, in its source
    ("NED2", "RESULT.md", "23,806"), ("NED2", "RESULT.md", "15,536"), ("NED2", "RESULT.md", "8,270"), ("NED2", "RESULT.md", "1,855"),
    ("NED2", "RESULT.md", "181 of 273"), ("NED2", "RESULT.md", "51.4 million"), ("NED2", "RESULT.md", "130 do so on both footings"),
    ("NED2", "RESULT.md", "3,253 / 3,254"), ("NED2", "RESULT.md", "1,199 / 1,204"), ("NED2", "RESULT.md", "3,090 / 3,089"),
    ("NED2", "RESULT.md", "36.3 / 34.6"), ("NED2", "RESULT.md", "376 / 347"), ("NED2", "RESULT.md", "62 of the 130"),
    ("NED2", "RESULT.md", "byte-identical"), ("NED2", "calibration.out", "rows 17 of 17"), ("NED2", "calibration.out", "[-2.1, 0.4]"),
    ("NED2", "FROZEN_CRITERIA.md", "12,000 distinct formulas"),
    ("NED3", "RESULT.md", "14 of 23"), ("NED3", "RESULT.md", "9 / 8"), ("NED3", "RESULT.md", "4.6 %"),
    ("NED3", "ned3.out", "identical to NED2's 62: True"),
    ("NED4", "RESULT.md", "FRAGILE / FRAGILE"), ("NED4", "RESULT.md", "UNDECIDED / UNDECIDED"), ("NED4", "RESULT.md", "5.38 %"),
    ("NED4", "RESULT.md", "3.98 %"), ("NED4", "RESULT.md", "4.9 %"), ("NED4", "RESULT.md", "+0.011 [0.046]"),
    ("NED4", "RESULT.md", "-0.167 [0.005]"), ("NED4", "RESULT.md", "[-1.261, -1.121] / [-1.091, -0.951]"),
    ("NED5", "RESULT.md", "5.6 % / 7.0 %"), ("NED5", "RESULT.md", "1.4e-5"), ("NED5", "RESULT.md", "1.2 to 2.1"),
    ("NED5", "RESULT.md", "0.1 to 4.4 %"), ("NED5", "RESULT.md", "1.9 to 3.2 M_b"), ("NED5", "RESULT.md", "0.82 to 1.09"),
    ("NED5", "RESULT.md", "+27.27"), ("NED5", "RESULT.md", "30-300 kpc"), ("NED5", "RESULT.md", "1/20 to 1/30"),
    ("NED5", "ned5_results.json", "\"C_OFF\""), ("NED5", "ned5.out", "D_vir(59.5) = 27.2731"),
]
PDF_TOKENS = ["23,806", "15,536", "8,270", "1,855", "181 of 273", "51.4 million", "3,253 / 3,254", "1,199 / 1,204", "3,090 / 3,089",
              "36.3 / 34.6", "376 / 347", "17 of 17", "14 of 23", "9 / 8", "5.38", "3.98", "4.9", "0.011", "0.046", "0.167",
              "1.261", "1.121", "1.091", "0.951", "1.2 to 2.1", "0.1 to 4.4", "1.9 to 3.2", "0.82 to 1.09", "27.27", "1/20 to 1/30",
              "NOT EVALUABLE", "DOES NOT FORM", "FRAGILE", "UNDECIDED", "24249046", "24406486", "24378652", "33 theorems",
              "not peer reviewed", "fitted", "not closed", "never a particle", "No registered prediction has come true",
              "data favour", "owner's and is undecided"]
HOME = "/" + "Users" + "/"                          # built from parts: never write the literal token in a checker
NAME = ("zim" + "merman").encode()                  # the author's surname, lower case, matched case-insensitively
fails, n = [], 0


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def check(ok, msg):
    global n
    n += 1
    if not ok:
        fails.append(msg)


for lane, d in LANES.items():
    D = os.path.join(REPO, d)
    target = "REQUIREMENTS.md" if lane == "SLR1" else "FROZEN_CRITERIA.md"
    check(sha(os.path.join(D, target)) in open(os.path.join(D, "SEAL.md")).read(), f"S {lane}: {target} hash not in SEAL.md")


def ranges(path):
    L = open(path).read().splitlines()
    st = [(i + 1, re.match(r"theorem (\S+)", l).group(1)) for i, l in enumerate(L) if l.startswith("theorem ")]
    return [(nm, s, (st[k + 1][0] - 1 if k + 1 < len(st) else len(L))) for k, (s, nm) in enumerate(st)]


nthm = 0
for lane in CERTIFIED:
    D = os.path.join(REPO, LANES[lane])
    for f in (f"{lane}.lean", f"{lane}_MUTATE.lean", "compile.txt", "compile_MUTATE.txt", "LEAN_NOTE.md"):
        check(os.path.exists(os.path.join(D, f)), f"L {lane}: {f} missing")
    try:
        c = open(os.path.join(D, "compile.txt")).read().strip().splitlines()
        body = "\n".join(c)
        check(c[-1].strip() == "exit 0" and "error" not in body.lower() and "sorry" not in body, f"L {lane}: compile.txt not a clean exit 0")
        m = open(os.path.join(D, "compile_MUTATE.txt")).read()
        check(m.strip().splitlines()[-1].strip() == "exit 1", f"L {lane}: compile_MUTATE.txt not exit 1")
        errs = [int(x) for x in re.findall(r"_MUTATE\.lean:(\d+):\d+: error", m)]
        rg = ranges(os.path.join(D, f"{lane}_MUTATE.lean"))
        check(len(rg) == len(ranges(os.path.join(D, f"{lane}.lean"))), f"L {lane}: twin and certificate differ in theorem count")
        for nm, s, e in rg:
            check(any(s <= x <= e for x in errs), f"L {lane}: twin theorem {nm} does not fail")
        nthm += len(rg)
    except (FileNotFoundError, IndexError):
        check(False, f"L {lane}: compile output missing")

MAN = os.path.join(H, "ned_mutation_search_supplement_manifest.json")
SUPP = os.path.join(H, "ned_mutation_search_supplement_2026.zip")
man = json.load(open(MAN))
blob = open(SUPP, "rb").read()
check(hashlib.sha256(blob).hexdigest() == man["sha256"] and len(blob) == man["zip_bytes"], "M zip does not match its manifest")
zf = zipfile.ZipFile(SUPP)
names = [x for x in zf.namelist() if not x.endswith("/")]
check(len(names) == man["count"], "M zip file count differs from the manifest")
for row in man["files"]:
    p = os.path.join(REPO, row["path"])
    check(os.path.exists(p) and sha(p) == row["sha256"], f"M {row['path']} differs from the working tree")
    data = zf.read("ned_mutation_search_supplement/" + row["path"])
    check(hashlib.sha256(data).hexdigest() == row["sha256"], f"M {row['path']} in the zip differs from the manifest")
    check(HOME.encode() not in data, f"H {row['path']} holds a home path")
    check(NAME not in data.lower(), f"H {row['path']} holds the author's name")
for x in names:
    check(not x.startswith("/") and HOME not in x, f"H zip entry {x} is absolute")

for lane, f, tok in NUMBERS:
    check(tok in open(os.path.join(REPO, LANES[lane], f)).read(), f"N {lane}/{f} lacks {tok}")
pdf = os.path.join(H, "ned_mutation_search_note_2026.pdf")
tex = os.path.join(H, "ned_mutation_search_note_2026.tex")
if os.path.exists(pdf):
    t = subprocess.run(["pdftotext", pdf, "-"], capture_output=True, text=True).stdout
    t = re.sub(r"\s+", " ", t).replace("\ufb01", "fi").replace("\ufb02", "fl").replace("\u2019", "'")   # ligatures, curly quote
    for tok in PDF_TOKENS:
        check(tok in t, f"N PDF lacks {tok}")
    check(os.path.getmtime(pdf) >= os.path.getmtime(tex), "N PDF older than its TeX")
else:
    check(False, "N PDF not built")
check("\\pend{" not in open(tex).read().split("\\begin{document}", 1)[-1], "P the note still holds a pend marker")

for f in fails:
    print("FAIL", f)
print(f"Lean: {nthm} theorems in {len(CERTIFIED)} certificates; every twin theorem must fail")
print(f"ned_audit: {n - len(fails)} of {n} checks pass")
sys.exit(1 if fails else 0)
