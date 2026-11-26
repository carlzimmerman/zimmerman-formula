#!/usr/bin/env python3
"""SBP1 v1.1 audit: v1.0's 24 checks run unchanged on the v1.1 note, plus checks of section 3a against
SBP1_dr3_compare.json (recomputed here from the committed sources and compared).
    python3 -B SBP1_v1_1_audit.py              exit 0 only if every check passes
    SBP1_MUTATE=1 python3 -B SBP1_v1_1_audit.py  one expected value changes; must exit 1
kappa = 1/2 FITTED; not theory closed."""
import json, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEXF = "SBP1_milky_way_seal_2026_v1_1.tex"; TEX = open(os.path.join(HERE, TEXF)).read()
MUT = os.environ.get("SBP1_MUTATE") == "1"
src = open(os.path.join(HERE, "SBP1_audit.py")).read().replace('"SBP1_milky_way_seal_2026.tex"', f'"{TEXF}"')
r = subprocess.run([sys.executable, "-B", "-c", src.replace("HERE = os.path.dirname(os.path.abspath(__file__))", f"HERE = {HERE!r}")],
                   capture_output=True, text=True, env={k: v for k, v in os.environ.items() if k != "SBP1_MUTATE"})
print(r.stdout.strip()); ok = [r.returncode == 0]
def need(name, cond, info=""):
    ok.append(bool(cond)); print(f"[{'PASS' if cond else 'FAIL'}] {name} {info}")
J = json.load(open(os.path.join(HERE, "SBP1_dr3_compare.json")))
fresh = subprocess.run([sys.executable, "-B", os.path.join(HERE, "SBP1_dr3_compare.py")], capture_output=True, text=True, cwd=ROOT)
J2 = json.load(open(os.path.join(HERE, "SBP1_dr3_compare.json")))
need("comparison reproduces from committed sources", fresh.returncode == 0 and J == J2)
rows = J["rows"]
need("halo AIC quoted", f"{rows['NFW fitted to DR3']['aic_floor_central']:.1f}" == "28.9" and "(28.9 after" in TEX and f"{rows['NFW fitted to DR3']['central']['chi2_floor']:.1f}" == "24.9" and "$\\chi^2 = 24.9$" in TEX)
need("form B (a) comparators", f"{rows['form B alt']['central']['chi2_floor']:.1f}" == "33.3" and f"{rows['form B canonical']['central']['chi2_floor']:.1f}" == "134.1" and f"{rows['form B canonical']['best']['chi2_floor']:.1f}" == "32.4" and "reaches 32.4 only at the heaviest" in TEX)
need("stat-only halo 286", f"{rows['NFW fitted to DR3']['central']['chi2_stat']:.0f}" == "286" and "286 for the fitted halo" in TEX)
need("stat-only form B 558 or more", round(min(rows['form B alt']['central']['chi2_stat'], rows['form B canonical']['central']['chi2_stat'])) == 558 and "558 or more" in TEX)
fr = subprocess.run([sys.executable, "-B", os.path.join(HERE, "SBP1_lcdm_predicted.py")], capture_output=True, text=True, cwd=ROOT, env={k: v for k, v in os.environ.items() if k != "SBP1_MUTATE"})
L = json.load(open(os.path.join(HERE, "SBP1_lcdm_predicted.json")))
need("predicted-halo script reproduces", fr.returncode == 0)
def X(var, M, con): return [r["chi2"] for r in L["rows"] if r["baryons"] == var and abs(r["M200"] - M) < 1e9 and r["contraction"] == con][0]
c085, c101, c117, c138 = (X("B1_s1", m, "cautun20") for m in (0.85e12, 1.01e12, 1.17e12, 1.38e12))
if MUT: c117 += 1.0
need("table (b) contracted rows", f"{c085:.1f}--{c101:.1f}" == "37.4--40.2" and "& 37.4--40.2" in TEX and f"& {c117:.1f}\\\\" in TEX and f"& {c138:.1f}\\\\" in TEX, f"{c085:.1f} {c101:.1f} {c117:.1f} {c138:.1f}")
nn = [X("B1_s1", m, "none") for m in (0.85e12, 1.01e12, 1.17e12, 1.38e12)]
need("table (b) uncontracted range", f"{min(nn):.1f}--{max(nn):.1f}" == "393.5--1144.0" and "393.5--1144.0" in TEX)
lo = [X("B1_s-", m, "cautun20") for m in (0.85e12, 1.01e12, 1.17e12, 1.38e12)]
need("lightest-baryon contracted range", round(min(lo)) == 32 and round(max(lo)) == 119 and "spans $\\chi^2$ 32 to 119" in TEX)
need("verdict stated", "Verdict: close to a tie." in TEX and "neither follows the steep fall" in TEX)
need("inputs verified flag", L["inputs"]["status"].startswith("VERIFIED"))
need("version 1.0 DOI cited", "10.5281/zenodo.24547878" in TEX)
need("no home path", "/Users/" not in TEX)
print(f"SBP1 v1.1 audit: {sum(ok)} of {len(ok)} checks pass (the first is v1.0's 24-check audit as a whole)")
sys.exit(0 if all(ok) else 1)
