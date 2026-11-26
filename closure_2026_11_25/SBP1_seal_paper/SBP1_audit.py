#!/usr/bin/env python3
"""SBP1 audit: every number the plain-English seal note quotes is checked against its committed source.
    python3 -B SBP1_audit.py            exit 0 only if every check passes
    SBP1_MUTATE=1 python3 -B SBP1_audit.py   one expected value is changed; the audit must fail (exit 1)
kappa = 1/2 FITTED; not theory closed."""
import hashlib, json, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEX = open(os.path.join(HERE, "SBP1_milky_way_seal_2026.tex")).read()
MUT = os.environ.get("SBP1_MUTATE") == "1"
P = lambda *a: os.path.join(ROOT, *a)
CFG = P("campaign_fresh_gravity", "CFG553_sealed_gaia_dr4_predictions", "cfg553_predictions.json")
D = json.load(open(CFG)); B = D["bands"]
SB = json.load(open(P("closure_2026_11_25", "SB1_self_built_dr4_curve", "sb1_dr3.json")))
DEC24 = open(P("prep_2026", "gaia_dr4_prep", "OWNER_DECISION_2026-11-24b_DR4_MILKY_WAY_SEAL.md")).read()
A1 = open(P("closure_2026_11_25", "SB1_self_built_dr4_curve", "AMENDMENT_A1.md")).read()
ok = []
def need(name, cond, info=""):
    ok.append(bool(cond)); print(f"[{'PASS' if cond else 'FAIL'}] {name} {info}")

# table rows (central values, 1 decimal for speeds, 3 for slopes)
rows = [("P2_Vc_R0", "Speed at the Sun", 1), ("P2_V20", "Speed at 20 kpc", 1), ("P2_slope_15_27.5", "Outer slope", 3), ("P5_V60", "Speed at 60 kpc", 1)]
for key, label, nd in rows:
    vals = [B["canonical"]["RMv"][key]["central"], B["alt"]["RMv"][key]["central"], B["canonical"]["NFW"][key]["central"]]
    if MUT and key == "P5_V60": vals[0] += 0.1
    fm = (lambda v: f"{v:.1f} km/s") if nd == 1 else (lambda v: f"${v:.3f}$".replace("$-", "$-"))
    want = " & ".join(fm(v) for v in vals)
    need(f"table row '{label}'", want in TEX, want)
need("CFG553 predictions sha256", hashlib.sha256(open(CFG, "rb").read()).hexdigest() == "f8bea44f44c8117ddd395c08e476315a774aabce7289a36c4e506c6f11ccf4b9")
need("CFG553 sha256 quoted in full", "f8bea44f44c8117ddd395c08e476315a774aabce7289a36c4e506c6f11ccf4b9" in TEX)
g = SB["gate"]
need("SB1 gate PASS in its result", g["PASS"] is True)
need("SB1 chi2/N quoted", f"{g['chi2N']:.2f}" == "0.72" and "average squared deviation of 0.72" in TEX)
need("SB1 worst bin quoted", f"{g['worst']:.1f}" == "2.3" and "beyond 2.3 standard deviations" in TEX)
need("SB1 slope quoted", f"{SB['slope_15_27p5']:.3f}" == "-0.354" and f"{SB['slope_err']:.3f}" == "0.162" and "$-0.354\\pm0.162$" in TEX)
need("Ou slope quoted", f"{g['slope_ou']:.3f}" == "-0.343" and "their $-0.343$" in TEX)
need("radii present 37", g["present"] == 37)
need("separation precisions match decision 11-24b", all(s in DEC24 for s in ("2.6 km/s", "2.5 km/s", "0.005")) and all(s in TEX for s in ("2.6 km/s", "2.5 km/s", "0.005")))
need("DR3 slope tension quoted from decision 11-24b", "Z -3.63 / -3.90" in DEC24 and "3.6 to 3.9" in TEX)
need("window dates match decision 11-24b", "2026-12-02 and 2027-12-31" in DEC24 and "2 December 2026 and 31 December 2027" in TEX)
need("Ou supplement sha256 prefix", "1beab4d52dbc762071249ae192c706d2187b9d3ce85f1dd2f4c17e3465ebfe4a" in A1 and "1beab4d5" in TEX)
for c in ("8c5637703b", "db5e9c5bc8", "76de9a3cd8", "3004ed1287", "83fca56e6f", "43fb64612"):
    t = subprocess.run(["git", "-C", ROOT, "cat-file", "-t", c], capture_output=True, text=True).stdout.strip()
    need(f"commit {c} exists and is quoted", t == "commit" and c in TEX)
need("no home path in the note", "/Users/" not in TEX)
need("kappa stated as fitted", "fitted, not derived" in TEX)
print(f"SBP1 audit: {sum(ok)} of {len(ok)} checks pass")
sys.exit(0 if all(ok) else 1)
