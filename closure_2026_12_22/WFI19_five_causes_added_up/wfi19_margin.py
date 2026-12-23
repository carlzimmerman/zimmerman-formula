"""WFI19, after the word (no vote): how near the line is it, and is the fit good because the causes fit or because the errors grew? python3 -W ignore -B wfi19_margin.py"""
from wfi19_sum import *
OUT = []
def P_(s): print(s, flush=True); OUT.append(s)
np.seterr(all="ignore")
for c in (.155, .152, .149): e = np.hypot(.10, c * .67 * 1.05); P_(f"light over motion {.67 * 1.05:.4f} at all orphans kept, WFI17's error {c}: {(1 - .67 * 1.05) / e:.3f} errors from 1 (line 2)")
P_("WFI19's shifts put in, the added errors left out (star-mass error, WFI17's factor and the gas at their middles, no ranges):")
for br in ("LOW", "MID", "HIGH"):
    X = []
    for k, nm in PAIRS: C17["bare"] = dict(f=[1.14, 1.04, .97], own=[0., 0., 0.], common=0.); X.append(joint(k, nm, br, c17="bare", ranges=False).best()[0])
    P_(f"   {br}: chi-square for 5 {f(X, 1)} (chances {' '.join(f'{chi2.sf(x, 5):.2g}' for x in X)})")
P_("the added errors alone, no shift (star-mass error LOW):"); X = []
for k, nm in PAIRS: C17["wide"] = dict(f=[1., 1., 1.], own=[0., 0., 0.], common=.155); X.append(joint(k, nm, "LOW", c17="wide", move=False).best()[0])
P_(f"   chi-square for 5 {f(X, 1)} (chances {' '.join(f'{chi2.sf(x, 5):.2g}' for x in X)})")
P_("share of the orphans held at the sky's own 0.28 (WFI16) instead of free, 6 degrees:")
for br in ("LOW", "HIGH"):
    b = [joint(k, nm, br).best(qs=[.3]) for k, nm in PAIRS]; X = [x[0] for x in b]; F = F16(.28) * 1.05; P_(f"   {br}: chi-square {f(X, 1)} (chances {' '.join(f'{chi2.sf(x, 6):.2g}' for x in X)}); light over motion {F:.2f}, {(1 - F) / np.hypot(.10, .155 * F):.1f} errors from 1")
open(os.path.join(H19, "wfi19_margin.out"), "w").write("\n".join(OUT) + "\n")
P_("is the fresh sky's pass only bigger errors? own errors by class, ln pull and ln numbers, box with star-mass error LOW:")
for nm in ("desi", "fresh"): v = sv("LOW" if nm == "desi" else "FLOW", nm); P_(f"   {nm}: pull of the sky over the box {f(np.exp(v['P'][k0, -1]))} +- {f(v['ep'], 3)}; companions {f(np.exp(v['M'][k0, -1]))} +- {f(v['en'], 3)}")
X, Y = [], []
for k in ("kids", "new"):
    for br in ("LOW", "HIGH"):
        J = joint(k, "desi", br); w = sv("F" + br, "fresh"); v = dict(J.v, ep=np.maximum(J.v["ep"], w["ep"]), en=np.maximum(J.v["en"], w["en"])); use = [x for x in RG["desi"]["one_error"] if not x["scatter"] and not x["name"].startswith(("orphans", "concentrations"))]; l = lt(br, k); m = Z3 + sum(np.array(x["light"]) for x in RG["desi"]["middle"]); G = J19(dict(l, a=l["a"] * np.exp(-m), s=l["s"] * np.exp(-m)), v, dict(light=C17["frozen"], sim=use)); X.append(G.best()[0]); Y.append(G.best(qs=[.3])[0])
P_(f"   DESI's numbers with the fresh sky's errors (KiDS LOW, KiDS HIGH, DECADE LOW, DECADE HIGH): chi-square for 5 {f(X, 1)} (chances {' '.join(f'{chi2.sf(x, 5):.2g}' for x in X)}); orphans held at 0.3, for 6 {f(Y, 1)} (chances {' '.join(f'{chi2.sf(x, 6):.2g}' for x in Y)})")
open(os.path.join(H19, "wfi19_margin.out"), "w").write("\n".join(OUT) + "\n")
