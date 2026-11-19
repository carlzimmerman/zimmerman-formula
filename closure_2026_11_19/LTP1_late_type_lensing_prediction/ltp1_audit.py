#!/usr/bin/env python3
"""LTP1 audit: every number quoted in PREDICTION.md against the committed outputs; certificates; reproduction; no home paths."""
import hashlib, os, re, sys
H = os.path.dirname(os.path.abspath(__file__)); E = os.path.join(H, "evidence")
rd = lambda *p: open(os.path.join(*p)).read()
P = rd(H, "PREDICTION.md"); B = rd(E, "ltp1_bins.out"); X = rd(E, "ilc1_extra.out")
n = ok = 0
def chk(name, cond):
    global n, ok
    n += 1; ok += bool(cond); print(f"[{'PASS' if cond else 'FAIL'}] {name}")
for s in ("late  canonical bins 1-14: law A 1.270 +- 0.207", "late  alt       bins 1-14: law A 1.161 +- 0.189",
          "late  canonical bins 0-14: law A 1.019 +- 0.197", "late  alt       bins 0-14: law A 0.931 +- 0.180",
          "late  canonical bins 4-14: law A 1.344 +- 0.206", "late  alt       bins 4-14: law A 1.229 +- 0.188",
          "(+1.3 sigma from 1)", "(+0.9 sigma from 1)", "chi2 24.4", "chi2 12.5"):
    chk(f"ltp1_bins.out has '{s}'", s in B)
for s in ("1.270 +- 0.207 (+1.3 sigma from 1)", "1.161 +- 0.189 (+0.9 sigma)", "1.019 +- 0.197", "0.931 +- 0.180",
          "1.344 +- 0.206", "1.229 +- 0.188", "10,282", "chi2 24.4 with it, 12.5 without"):
    chk(f"PREDICTION.md quotes '{s}'", s in P)
late = {l.split("|")[1].strip(): l for l in X.splitlines() if l.startswith("host-free, late")}
chk("LCDM reference A 0.67 (bins 1-14)", "Mos+0.00/1 A 0.67" in late["bins 1-14 (outermost dropped)"])
chk("LCDM reference A 0.58 (all bins)", "Mos+0.00/1 A 0.58" in late["all 15 bins"])
chk("LCDM reference A 0.67 (bins 4-14)", "Mos+0.00/1 A 0.67" in late["bins 4-14 (g_bar > 9.7e-15 only)"])
chk("PREDICTION.md table has the LCDM reference values", "| 0.67 |" in P and "| 0.58 |" in P)
chk("power arithmetic (0.207 / 0.06)^2 rounds to 12", round((0.207 / 0.06) ** 2) == 12 and "about (0.207 / 0.06)^2 = 12 times" in P)
chk("window 10^-0.05, 10^0.05 = 0.891, 1.122", f"{10 ** -0.05:.3f}" == "0.891" and f"{10 ** 0.05:.3f}" == "1.122")
sha = lambda f: hashlib.sha256(open(os.path.join(E, f), "rb").read()).hexdigest()
chk("ILC1 criteria sha256 as printed in ilc1.out", sha("FROZEN_CRITERIA.md") in rd(E, "ilc1.out") and sha("FROZEN_CRITERIA.md").startswith("7206862250b47e4e"))
chk("HGE1 criteria sha256 as printed in hge1.out", sha("HGE1_FROZEN_CRITERIA.md") in rd(E, "hge1.out") and sha("HGE1_FROZEN_CRITERIA.md").startswith("9638aaf28465f42c"))
for f in ("ilc1.out", "ilc1_extra.out", "hge1.out"):
    chk(f"{f} reproduces the scratch run byte for byte", rd(E, f) == rd(E, "scratch_outputs", f))
c = rd(H, "compile.txt"); m = rd(H, "compile_MUTATE.txt")
chk("LTP1.lean compiles: exit 0, no error, no sorry", c.strip().endswith("exit 0") and "error" not in c and "sorry" not in rd(H, "LTP1.lean"))
src = rd(H, "LTP1_MUTATE.lean").splitlines()
starts = [i + 1 for i, l in enumerate(src) if l.startswith("theorem ")] + [len(src) + 1]
errs = [int(x) for x in re.findall(r"LTP1_MUTATE\.lean:(\d+):\d+: error", m)]
chk("twin: exit 1 and every one of the 6 theorems has an error in its own range",
    m.strip().endswith("exit 1") and len(starts) == 7 and all(any(a <= e < b for e in errs) for a, b in zip(starts, starts[1:])))
TOK = "/" + "Us" + "ers/|" + "carl" + "zimmerman"
leak = [f for r, _, fs in os.walk(H) for f in fs if not f.endswith(".npz") and re.search(TOK, open(os.path.join(r, f), errors="ignore").read())]
chk("no home path or user name in any file of the lane", not leak)
if leak: print("   leaks:", leak)
print(f"\n{ok} of {n} checks pass"); sys.exit(0 if ok == n else 1)
