#!/usr/bin/env python3
"""SBP1 v1.2 audit: the v1.1 audit (which includes v1.0's 24 checks) runs unchanged on the v1.2 note, plus checks of
what v1.2 changes: the figure (both footings, the predicted halo) and the 60 kpc wording.
    python3 -B SBP1_v1_2_audit.py              exit 0 only if every check passes
    SBP1_MUTATE=1 python3 -B SBP1_v1_2_audit.py  one expected value changes; must exit 1
kappa = 1/2 FITTED; not theory closed."""
import json, os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
TEXF = "SBP1_milky_way_seal_2026_v1_2.tex"; TEX = open(os.path.join(HERE, TEXF)).read()
MUT = os.environ.get("SBP1_MUTATE") == "1"
src = open(os.path.join(HERE, "SBP1_v1_1_audit.py")).read().replace('TEXF = "SBP1_milky_way_seal_2026_v1_1.tex"', f'TEXF = "{TEXF}"')
src = src.replace("HERE = os.path.dirname(os.path.abspath(__file__))", f"HERE = {HERE!r}", 1)   # first occurrence only: the v1.1 audit uses the same text to wrap v1.0
r = subprocess.run([sys.executable, "-B", "-c", src], capture_output=True, text=True, cwd=ROOT,
                   env={k: v for k, v in os.environ.items() if k != "SBP1_MUTATE"})
print(r.stdout.strip().splitlines()[-1]); ok = [r.returncode == 0]
def need(name, cond, info=""):
    ok.append(bool(cond)); print(f"[{'PASS' if cond else 'FAIL'}] {name} {info}")
need("figure v1.2 included", "fig_curves_v1_2.png" in TEX and os.path.exists(os.path.join(HERE, "fig_curves_v1_2.png")))
FS = open(os.path.join(HERE, "SBP1_fig_v1_2.py")).read()
need("figure draws both footings", "('canonical', '-'" in FS and "('alt', '--'" in FS)
fr = subprocess.run([sys.executable, "-I", os.path.join(HERE, "SBP1_fig_v1_2.py")], capture_output=True, text=True, cwd=ROOT)
need("figure script reruns", fr.returncode == 0, fr.stdout.strip())
F = json.load(open(os.path.join(HERE, "fig_curves_v1_2_predicted.json")))
import numpy as np
v60 = float(np.interp(60.0, F["R"], F["predicted_contracted_1p17e12"]))
if MUT: v60 += 2.0
need("predicted halo at 60 kpc is about 179", round(v60) == 179 and "gives about 179" in TEX, f"{v60:.1f}")
L = json.load(open(os.path.join(HERE, "SBP1_lcdm_predicted.json")))
x = [r for r in L["rows"] if r["baryons"] == "B1_s1" and abs(r["M200"] - 1.17e12) < 1e9 and r["contraction"] == "cautun20"][0]
vf = float(np.interp(8.178, F["R"], F["predicted_contracted_1p17e12"]))
need("figure's predicted curve equals the scored one at R0 (different radius grids: 0.2 km/s)", abs(vf - x["V_R0"]) < 0.2, f"{vf:.2f} vs {x['V_R0']:.2f}")
d = json.load(open(os.path.join(ROOT, "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json")))
c60, a60 = d["bands"]["canonical"]["RMv"]["P5_V60"]["central"], d["bands"]["alt"]["RMv"]["P5_V60"]["central"]
need("canonical 178 ~ predicted 179; alt 186 above", round(c60) == 178 and round(a60) == 186 and "the same as form B canonical" in TEX and "alternative footing (186)" in TEX)
need("figure correction stated against interest", "broke our own rule that both footings are always shown" in TEX)
need("v1.1 DOI cited", "10.5281/zenodo.24548133" in TEX)
need("no home path", "/Users/" not in TEX)
print(f"SBP1 v1.2 audit: {sum(ok)} of {len(ok)} checks pass (the first is the v1.1 audit as a whole)")
sys.exit(0 if all(ok) else 1)
